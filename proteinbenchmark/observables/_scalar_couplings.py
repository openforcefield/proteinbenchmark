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
    experiment: Quantity
    uncertainty: Quantity | None = None

    def __getitem__(self, key: str) -> int | str | None | float:
        """For backwards compatibility; couplings are floats in hertz"""
        match key.lower():
            case "observable":
                return self.observable
            case "resid":
                assert self.residue_index_1 == self.residue_index_2
                return self.residue_index_1
            case "resname":
                assert self.residue_name_1 == self.residue_name_2
                return self.residue_name_1
            case "resid_n" | "resid n":
                return self.residue_index_1
            case "resid_co" | "resid co":
                return self.residue_index_2
            case "resname_n" | "resname n":
                return self.residue_name_1
            case "resname_co" | "resname co":
                return self.residue_name_2
            case "experiment":
                return float(self.experiment.m_as("hertz"))
            case "uncertainty":
                if self.uncertainty is None:
                    return None
                return float(self.uncertainty.m_as("hertz"))
            case _:
                raise KeyError(f"unknown CSV column '{key}'")


@dataclasses.dataclass(frozen=True, kw_only=True)
class ScalarCouplings:
    rows: list[ScalarCouplingRow]

    def iterrows(self) -> Iterator[tuple[int, ScalarCouplingRow]]:
        yield from enumerate(self.rows)

    @property
    def shape(self) -> tuple[int, int]:
        """Number of rows and number of fields per row, like ``DataFrame.shape``"""
        return len(self.rows), len(dataclasses.fields(ScalarCouplingRow))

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
                            experiment=float(row["Experiment"]) * unit.hertz,
                            uncertainty=float(row["Uncertainty"]) * unit.hertz,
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
                            experiment=float(row["Experiment"]) * unit.hertz,
                            uncertainty=float(row["Uncertainty"]) * unit.hertz,
                        ),
                    )
            case _:
                raise ValueError(f"unknown CSV column name set in {filename}")

        return cls(rows=rows)

    @classmethod
    def from_json(cls, filename: Path, target_name: str) -> Self:
        peptide = load_peptide(filename, target_name)
        data = require_block(
            peptide["j_couplings_and_torsional_restraints"],
            "j_couplings_and_torsional_restraints",
            filename,
            target_name,
        )
        names = residue_names(peptide)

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
            # A null coupling carries only a torsional restraint, which this
            # class does not model
            if experiment is None:
                continue

            rows.append(
                ScalarCouplingRow(
                    observable=f"3J_H_{atom_name_2}",
                    residue_index_1=residue_index,
                    residue_name_1=names[residue_index],
                    residue_index_2=residue_index,
                    residue_name_2=names[residue_index],
                    atom_name_1="H",
                    atom_name_2=atom_name_2,
                    experiment=parse_measurement(experiment, "hertz"),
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
