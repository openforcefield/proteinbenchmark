import dataclasses
import json
from collections.abc import Iterator
from pathlib import Path
from typing import Self

from openff.units import Quantity
from pandas import pandas

from ._utils import unwrap


@dataclasses.dataclass(frozen=True, kw_only=True)
class ScalarCouplingRow:
    """Represents a single scalar coupling value.

    ``residue_index_1`` and ``residue_index_2`` are usually identical, except in
    cases like crosslinks, hydrogen bond coupling, and across-residue couplings.
    Similarly, ``residue_name_1`` and ``residue_name_2``. The residue name
    values are optional as the residue index is sufficient in most cases. The
    atom name values are optional and perhaps redundant with the ``observable``
    attribue as different data sources identify these differently.
    """
    observable: str
    residue_index_1: int
    residue_name_1: str | None = None
    atom_name_1: str | None = None
    residue_index_2: int
    residue_name_2: str | None = None
    atom_name_2: str | None = None
    experiment: float
    uncertainty: float | None = None

    def __getitem__(self, key: str) -> int | str | None | float:
        """For backwards compatibility"""
        match key.lower():
            case "observable":
                return self.observable
            case "resid":
                assert self.residue_index_1 == self.residue_index_2
                return self.residue_index_1
            case "resname":
                assert self.residue_name_1 == self.residue_name_2
                return self.residue_name_1
            case "resid_n":
                return self.residue_index_1
            case "resid_co":
                return self.residue_index_2
            case "resname_n":
                return self.residue_name_1
            case "resname_co":
                return self.residue_name_2
            case "experiment":
                return self.experiment
            case "uncertainty":
                return self.uncertainty
            case _:
                raise KeyError(f"unknown CSV column '{key}'")


@dataclasses.dataclass(frozen=True, kw_only=True)
class ScalarCouplings:
    rows: list[ScalarCouplingRow]

    def iterrows(self) -> Iterator[tuple[int, ScalarCouplingRow]]:
        yield from enumerate(self.rows)

    @classmethod
    def from_csv(cls, filename: Path) -> Self:
        df = pandas.read_csv(filename, sep=r"\s+")

        rows: list[ScalarCouplingRow] = []
        match set(df.columns):
            case s if s == {"Observable", "Resid", "Resname", "Experiment", "Uncertainty"}:
                for _index, row in df.iterrows():
                    rows.append(
                        ScalarCouplingRow(
                            observable=str(row["Observable"]),
                            residue_index_1=int(row["Resid"]),
                            residue_name_1=str(row["Resname"]),
                            residue_index_2=int(row["Resid"]),
                            residue_name_2=str(row["Resname"]),
                            experiment=float(row["Experiment"]),
                            uncertainty=float(row["Uncertainty"]),
                        ),
                    )
            case s if s == {"Observable", "Resid_N", "Resname_N", "Resid_CO", "Resname_CO", "Experiment", "Uncertainty"}:
                for _index, row in df.iterrows():
                    rows.append(
                        ScalarCouplingRow(
                            observable=str(row["Observable"]),
                            residue_index_1=int(row["Resid_N"]),
                            residue_name_1=str(row["Resname_N"]),
                            residue_index_2=int(row["Resid_CO"]),
                            residue_name_2=str(row["Resname_CO"]),
                            experiment=float(row["Experiment"]),
                            uncertainty=float(row["Uncertainty"]),
                        ),
                    )
            case _:
                raise ValueError(f"unknown CSV column name set in {filename}")

        return cls(rows=rows)

    @classmethod
    def from_json(cls, filename: Path, target_name: str) -> Self:
        with open(filename) as f:
            data = json.load(f)

        data = unwrap(p for p in data["peptides"] if p["name"] == target_name)[
            "j_couplings_and_torsional_restraints"
        ]

        rows: list[ScalarCouplingRow] = []
        for (
            residue_index,
            atom_name_2,
            experiment,
        ) in zip(
            data["residue_index"],
            data["ha_atom_name"],
            data["j_coupling"],
            strict=True,
        ):
            experiment = Quantity(
                experiment["value"],
                experiment["unit"],
            ).to("hertz") # type: ignore

            rows.append(
                ScalarCouplingRow(
                    observable=f"3J_H_{atom_name_2}",
                    residue_index_1=residue_index,
                    residue_index_2=residue_index,
                    atom_name_1="H",
                    atom_name_2=atom_name_2,
                    experiment=experiment,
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
