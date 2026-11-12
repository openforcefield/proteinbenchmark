"""Experimental scalar couplings, in hertz."""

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
    """Load scalar couplings from a legacy whitespace-separated file.

    Interresidue couplings, e.g. 3J(N, CO) across hydrogen bonds, have columns
    ``Observable``, ``Resid N``, ``Resname N``, ``Resid CO``, ``Resname CO``,
    and ``Experiment``. Other couplings have columns ``Observable``,
    ``Resid``, ``Resname``, and ``Experiment``. Uncertainties are dropped, as
    they are taken from the Karplus model.
    """
    columns = pandas.read_csv(path, sep=r"\s+", nrows=0).columns

    if "Resid_N" in columns:
        return pandas.read_csv(
            path,
            sep=r"\s+",
            skiprows=1,
            names=[
                "Observable",
                "Resid N",
                "Resname N",
                "Resid CO",
                "Resname CO",
                "Experiment",
                "Uncertainty",
            ],
            usecols=[
                "Observable",
                "Resid N",
                "Resname N",
                "Resid CO",
                "Resname CO",
                "Experiment",
            ],
        )

    return pandas.read_csv(
        path,
        sep=r"\s+",
        usecols=["Observable", "Resid", "Resname", "Experiment"],
    )


def from_json(observable_path: str | Path) -> pandas.DataFrame:
    """Load 3J(HN, HA) couplings for a peptide from an NMR schema file given as
    ``<path>:<peptide name>``, with columns ``Observable``, ``Resid``,
    ``Resname``, and ``Experiment``. Null couplings are skipped, as they carry
    only a torsional restraint."""
    peptide = load_peptide(observable_path)
    data = require_block(
        peptide["j_couplings_and_torsional_restraints"],
        "j_couplings_and_torsional_restraints",
        peptide,
    )
    names = residue_names(peptide)

    rows = [
        {
            "Observable": f"3J_H_{ha_atom_name}",
            "Resid": residue_index,
            "Resname": names[residue_index],
            "Experiment": measurement_value(j_coupling, "hertz"),
        }
        for residue_index, ha_atom_name, j_coupling in zip(
            data["residue_index"],
            data["ha_atom_name"],
            data["j_coupling"],
            strict=True,
        )
        if j_coupling is not None
    ]

    return pandas.DataFrame(
        rows,
        columns=["Observable", "Resid", "Resname", "Experiment"],
    )


def from_file(observable_path: str | Path) -> pandas.DataFrame:
    """Load scalar couplings from a legacy file or from an NMR schema file given
    as ``<path>:<peptide name>``."""
    return dispatch_from_file(observable_path, from_csv, from_json)
