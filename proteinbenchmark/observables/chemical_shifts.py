"""Experimental chemical shifts, in ppm."""

from pathlib import Path
from typing import Literal

import pandas

from ._utils import (
    ShiftBlock,
    dispatch_from_file,
    load_peptide,
    measurement_value,
    require_block,
    residue_names,
)


def from_csv(path: str | Path) -> pandas.DataFrame:
    """Chemical shifts have no legacy file format."""
    raise NotImplementedError(f"chemical shifts have no legacy CSV format: {path}")


def from_json(observable_path: str | Path) -> pandas.DataFrame:
    """Load chemical shifts for a peptide from an NMR schema file given as
    ``<path>:<peptide name>``.

    Columns are ``Resid``, ``Resname``, ``Atom``, and ``Chemical Shift``, as in
    the computed chemical shift time series, plus ``Nucleus`` (``1H``, ``13C``,
    or ``15N``), as pseudo-atom names like ``HG##`` do not always identify the
    nucleus.
    """
    peptide = load_peptide(observable_path)
    data = require_block(peptide["chemical_shifts"], "chemical_shifts", peptide)
    names = residue_names(peptide)

    blocks: list[tuple[Literal["1H", "13C", "15N"], ShiftBlock | None]] = [
        ("1H", data["proton_shifts"]),
        ("13C", data["carbon_shifts"]),
        ("15N", data["nitrogen_shifts"]),
    ]

    rows = [
        {
            "Resid": residue_index,
            "Resname": names[residue_index],
            "Atom": atom_name,
            "Chemical Shift": measurement_value(shift, "ppm"),
            "Nucleus": nucleus,
        }
        for nucleus, block in blocks
        if block is not None
        for residue_index, atom_name, shift in zip(
            block["residue_index"],
            block["atom_name"],
            block["shift"],
            strict=True,
        )
    ]

    return pandas.DataFrame(
        rows,
        columns=["Resid", "Resname", "Atom", "Chemical Shift", "Nucleus"],
    )


def temperature_coefficients_from_json(observable_path: str | Path) -> pandas.DataFrame:
    """Load amide proton chemical shift temperature coefficients for a peptide
    from an NMR schema file given as ``<path>:<peptide name>``, with columns
    ``Resid``, ``Resname``, and ``Temperature Coefficient`` in ppb per degree
    Celsius."""
    peptide = load_peptide(observable_path)
    data = require_block(peptide["chemical_shifts"], "chemical_shifts", peptide)
    coefficients = require_block(
        data["amide_proton_temperature_coefficients"],
        "amide_proton_temperature_coefficients",
        peptide,
    )
    names = residue_names(peptide)

    rows = [
        {
            "Resid": residue_index,
            "Resname": names[residue_index],
            "Temperature Coefficient": measurement_value(
                coefficient,
                "ppb / delta_degC",
            ),
        }
        for residue_index, coefficient in zip(
            coefficients["residue_index"],
            coefficients["coefficient"],
            strict=True,
        )
    ]

    return pandas.DataFrame(
        rows,
        columns=["Resid", "Resname", "Temperature Coefficient"],
    )


def from_file(observable_path: str | Path) -> pandas.DataFrame:
    """Load chemical shifts from an NMR schema file given as
    ``<path>:<peptide name>``."""
    return dispatch_from_file(observable_path, from_csv, from_json)
