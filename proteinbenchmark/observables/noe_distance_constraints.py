"""Experimental NOE upper distance restraints, in angstrom."""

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
    """Load NOE upper distances from a legacy whitespace-separated file, with
    columns ``Observable``, ``Resid_i``, ``Resname_i``, ``Atom_i``,
    ``Resid_j``, ``Resname_j``, ``Atom_j``, and ``Experiment``."""
    return pandas.read_csv(path, sep=r"\s+")


def from_json(observable_path: str | Path) -> pandas.DataFrame:
    """Load NOE derived distance restraints for a peptide from an NMR schema
    file given as ``<path>:<peptide name>``.

    Columns are as in :func:`from_csv`, with ``Experiment`` the upper bound,
    plus ``Lower Bound``. Bounds follow the CNSsolve convention of a target
    distance minus or plus a delta.
    """
    peptide = load_peptide(observable_path)
    data = require_block(
        peptide["noe_derived_distance_restraints"],
        "noe_derived_distance_restraints",
        peptide,
    )
    names = residue_names(peptide)

    rows = list()
    for (
        residue_index_1,
        atom_name_1,
        residue_index_2,
        atom_name_2,
        target_distance,
        lower_bound_delta,
        upper_bound_delta,
    ) in zip(
        data["residue_index_1"],
        data["atom_name_1"],
        data["residue_index_2"],
        data["atom_name_2"],
        data["target_distance"],
        data["lower_bound_delta"],
        data["upper_bound_delta"],
        strict=True,
    ):
        target = measurement_value(target_distance, "angstrom")
        rows.append(
            {
                "Observable": "NOE_upper_distance",
                "Resid_i": residue_index_1,
                "Resname_i": names[residue_index_1],
                "Atom_i": atom_name_1,
                "Resid_j": residue_index_2,
                "Resname_j": names[residue_index_2],
                "Atom_j": atom_name_2,
                "Experiment": target + measurement_value(upper_bound_delta, "angstrom"),
                "Lower Bound": target - measurement_value(lower_bound_delta, "angstrom"),
            },
        )

    return pandas.DataFrame(
        rows,
        columns=[
            "Observable",
            "Resid_i",
            "Resname_i",
            "Atom_i",
            "Resid_j",
            "Resname_j",
            "Atom_j",
            "Experiment",
            "Lower Bound",
        ],
    )


def from_file(observable_path: str | Path) -> pandas.DataFrame:
    """Load NOE upper distances from a legacy file or from an NMR schema file
    given as ``<path>:<peptide name>``."""
    return dispatch_from_file(observable_path, from_csv, from_json)
