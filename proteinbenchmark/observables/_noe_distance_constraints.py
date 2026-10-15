import dataclasses
import json
from collections.abc import Iterator
from pathlib import Path
from typing import Self

from openff.units import Quantity
from pandas import pandas

from ._utils import unwrap


@dataclasses.dataclass(frozen=True, kw_only=True)
class NoeDistancesRow:
    residue_index_1: int
    residue_name_1: str | None = None
    atom_name_1: str
    residue_index_2: int
    residue_name_2: str | None = None
    atom_name_2: str
    upper_bound: float
    lower_bound: float | None = None

    def __getitem__(self, key: str) -> int | str | None | float:
        """For backwards compatibility"""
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
                return self.upper_bound
            case _:
                raise KeyError(f"unknown CSV column '{key}'")


@dataclasses.dataclass(frozen=True, kw_only=True)
class NoeDistances:
    rows: list[NoeDistancesRow]

    def iterrows(self) -> Iterator[tuple[int, NoeDistancesRow]]:
        yield from enumerate(self.rows)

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
                    upper_bound=float(row["Experiment"]),
                ),
            )

        return cls(rows=rows)

    @classmethod
    def from_json(cls, filename: Path, target_name: str) -> Self:
        with open(filename) as f:
            data = json.load(f)

        data = unwrap(p for p in data["peptides"] if p["name"] == target_name)[
            "noe_derived_distance_restraints"
        ]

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
            target_distance = Quantity(
                target_distance["value"],
                target_distance["unit"],
            ).to("angstrom") # type: ignore
            lower_bound_delta = Quantity(
                lower_bound_delta["value"],
                lower_bound_delta["unit"],
            ).to("angstrom") # type: ignore
            upper_bound_delta = Quantity(
                upper_bound_delta["value"],
                upper_bound_delta["unit"],
            ).to("angstrom") # type: ignore

            rows.append(
                NoeDistancesRow(
                    residue_index_1=residue_index_1,
                    atom_name_1=atom_name_1,
                    residue_index_2=residue_index_2,
                    atom_name_2=atom_name_2,
                    lower_bound=target_distance - lower_bound_delta,
                    upper_bound=target_distance + upper_bound_delta,
                ),
            )

        return cls(rows=rows)

    @classmethod
    def from_file(cls, filename: Path, target_name: str) -> Self:
        if filename.suffix.lower() == ".json":
            return cls.from_json(filename, target_name)
        elif filename.suffix.lower() in {".dat", ".csv"}:
            return cls.from_csv(filename)
        else:
            raise ValueError(f"Unknown suffix '{filename.suffix}'")
