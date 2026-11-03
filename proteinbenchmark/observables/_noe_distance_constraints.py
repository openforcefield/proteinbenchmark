import dataclasses
from collections.abc import Iterable, Iterator
from pathlib import Path
from typing import Self

from openff.units import Quantity, unit
from pandas import pandas

from ._utils import (
    load_peptide,
    parse_measurement,
    require_block,
    residue_names,
    split_observable_path,
)


@dataclasses.dataclass(frozen=True, kw_only=True)
class NoeDistancesRow:
    residue_index_1: int
    residue_name_1: str | None = None
    atom_name_1: str
    residue_index_2: int
    residue_name_2: str | None = None
    atom_name_2: str
    upper_bound: Quantity
    lower_bound: Quantity | None = None

    def __getitem__(self, key: str) -> int | str | None | float:
        """For backwards compatibility; distances are floats in angstrom"""
        match key.lower():
            case "resid_i":
                return self.residue_index_1
            case "resname_i":
                return self.residue_name_1
            case "atom_i":
                return self.atom_name_1
            case "resid_j":
                return self.residue_index_2
            case "resname_j":
                return self.residue_name_2
            case "atom_j":
                return self.atom_name_2
            case "experiment":
                return float(self.upper_bound.m_as("angstrom"))
            case _:
                raise KeyError(f"unknown CSV column '{key}'")


@dataclasses.dataclass(frozen=True, kw_only=True)
class NoeDistances:
    rows: list[NoeDistancesRow]

    def iterrows(self) -> Iterator[tuple[int, NoeDistancesRow]]:
        yield from enumerate(self.rows)

    @property
    def shape(self) -> tuple[int, int]:
        """Number of rows and number of fields per row, like ``DataFrame.shape``"""
        return len(self.rows), len(dataclasses.fields(NoeDistancesRow))

    def drop(self, index: Iterable[int]) -> Self:
        """Copy without the rows at the given positions, like
        ``DataFrame.drop`` followed by ``reset_index(drop=True)``"""
        dropped = set(index)
        return dataclasses.replace(
            self,
            rows=[row for i, row in enumerate(self.rows) if i not in dropped],
        )

    def concat(self, other: pandas.DataFrame, columns: list[str]) -> pandas.DataFrame:
        """Put the given CSV ``columns`` side by side with ``other``, like
        ``pandas.concat([df[columns], other], axis=1)``"""
        df = pandas.DataFrame(
            {column: [row[column] for row in self.rows] for column in columns},
        )
        return pandas.concat([df, other], axis=1)

    @classmethod
    def from_csv(cls, filename: Path) -> Self:
        df = pandas.read_csv(filename, sep=r"\s+")

        rows: list[NoeDistancesRow] = []
        for _index, row in df.iterrows():
            rows.append(
                NoeDistancesRow(
                    residue_index_1=int(row["Resid_i"]),
                    residue_name_1=str(row["Resname_i"]),
                    atom_name_1=str(row["Atom_i"]),
                    residue_index_2=int(row["Resid_j"]),
                    residue_name_2=str(row["Resname_j"]),
                    atom_name_2=str(row["Atom_j"]),
                    upper_bound=float(row["Experiment"]) * unit.angstrom,
                ),
            )

        return cls(rows=rows)

    @classmethod
    def from_json(cls, filename: Path, target_name: str) -> Self:
        peptide = load_peptide(filename, target_name)
        data = require_block(
            peptide["noe_derived_distance_restraints"],
            "noe_derived_distance_restraints",
            filename,
            target_name,
        )
        names = residue_names(peptide)

        rows: list[NoeDistancesRow] = []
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
            # Type checkers cannot see Quantity arithmetic, so combine
            # magnitudes in a common unit
            target = parse_measurement(target_distance, "angstrom").m_as("angstrom")
            lower_delta = parse_measurement(lower_bound_delta, "angstrom").m_as(
                "angstrom",
            )
            upper_delta = parse_measurement(upper_bound_delta, "angstrom").m_as(
                "angstrom",
            )

            rows.append(
                NoeDistancesRow(
                    residue_index_1=residue_index_1,
                    residue_name_1=names[residue_index_1],
                    atom_name_1=atom_name_1,
                    residue_index_2=residue_index_2,
                    residue_name_2=names[residue_index_2],
                    atom_name_2=atom_name_2,
                    lower_bound=Quantity(target - lower_delta, "angstrom"),
                    upper_bound=Quantity(target + upper_delta, "angstrom"),
                ),
            )

        return cls(rows=rows)

    @classmethod
    def from_file(cls, filename: str | Path) -> Self:
        """Load from a legacy whitespace-separated file, or from a peptide in
        an NMR schema JSON file given as ``<path>:<peptide name>``."""
        filename, target_name = split_observable_path(filename)
        if filename.suffix.lower() == ".json":
            if target_name is None:
                raise ValueError(
                    f"{filename} needs a peptide name, as <path>:<peptide name>",
                )
            return cls.from_json(filename, target_name)
        elif filename.suffix.lower() in {".dat", ".csv"}:
            return cls.from_csv(filename)
        else:
            raise ValueError(f"Unknown suffix '{filename.suffix}'")
