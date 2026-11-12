"""Experimental observed NOE cross-peaks."""

from pathlib import Path

import pandas

from ._utils import (
    dispatch_from_file,
    load_peptide,
    measurement_value,
    require_block,
    residue_names,
)


def from_csv(path: str | Path) -> pandas.DataFrame:
    """Observed NOEs have no legacy file format."""
    raise NotImplementedError(f"observed NOEs have no legacy CSV format: {path}")


def from_json(observable_path: str | Path) -> pandas.DataFrame:
    """Load observed NOE cross-peaks for a peptide from an NMR schema file given
    as ``<path>:<peptide name>``.

    Columns are ``Resid_i``, ``Resname_i``, ``Atom_i``, ``Chemical Shift_i``,
    ``Resid_j``, ``Resname_j``, ``Atom_j``, and ``Chemical Shift_j``, with
    shifts in ppm giving the position of the cross-peak, plus ``Strength``
    (``strong``, ``weak``, or ``None`` if not reported).
    """
    peptide = load_peptide(observable_path)
    data = require_block(peptide["observed_noes"], "observed_noes", peptide)
    names = residue_names(peptide)

    rows = [
        {
            "Resid_i": residue_index_1,
            "Resname_i": names[residue_index_1],
            "Atom_i": atom_name_1,
            "Chemical Shift_i": measurement_value(chemical_shift_1, "ppm"),
            "Resid_j": residue_index_2,
            "Resname_j": names[residue_index_2],
            "Atom_j": atom_name_2,
            "Chemical Shift_j": measurement_value(chemical_shift_2, "ppm"),
            "Strength": strength,
        }
        for (
            residue_index_1,
            atom_name_1,
            chemical_shift_1,
            residue_index_2,
            atom_name_2,
            chemical_shift_2,
            strength,
        ) in zip(
            data["residue_index_1"],
            data["atom_name_1"],
            data["chemical_shift_1"],
            data["residue_index_2"],
            data["atom_name_2"],
            data["chemical_shift_2"],
            data["strength"],
            strict=True,
        )
    ]

    return pandas.DataFrame(
        rows,
        columns=[
            "Resid_i",
            "Resname_i",
            "Atom_i",
            "Chemical Shift_i",
            "Resid_j",
            "Resname_j",
            "Atom_j",
            "Chemical Shift_j",
            "Strength",
        ],
    )


def from_file(observable_path: str | Path) -> pandas.DataFrame:
    """Load observed NOEs from an NMR schema file given as
    ``<path>:<peptide name>``."""
    return dispatch_from_file(observable_path, from_csv, from_json)
