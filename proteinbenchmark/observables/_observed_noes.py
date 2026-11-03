import dataclasses
from collections.abc import Iterator
from pathlib import Path
from typing import Literal, Self

from openff.units import Quantity

from ._utils import (
    load_peptide,
    parse_measurement,
    require_block,
    residue_names,
    split_observable_path,
)

NoeStrength = Literal["strong", "weak"]


@dataclasses.dataclass(frozen=True, kw_only=True)
class ObservedNoeRow:
    """Represents a single observed NOE cross-peak.

    ``chemical_shift_1`` and ``chemical_shift_2`` are the coordinates of the
    cross-peak in the 2D NOE spectrum. ``strength`` is a qualitative intensity
    classification, and is ``None`` when the source does not report one.
    """

    residue_index_1: int
    residue_name_1: str | None = None
    atom_name_1: str
    chemical_shift_1: Quantity
    residue_index_2: int
    residue_name_2: str | None = None
    atom_name_2: str
    chemical_shift_2: Quantity
    strength: NoeStrength | None = None

    def __getitem__(self, key: str) -> int | str | None:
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
            case _:
                raise KeyError(f"unknown CSV column '{key}'")


@dataclasses.dataclass(frozen=True, kw_only=True)
class ObservedNoes:
    rows: list[ObservedNoeRow]

    def iterrows(self) -> Iterator[tuple[int, ObservedNoeRow]]:
        yield from enumerate(self.rows)

    @classmethod
    def from_json(cls, filename: Path, target_name: str) -> Self:
        peptide = load_peptide(filename, target_name)
        data = require_block(
            peptide["observed_noes"],
            "observed_noes",
            filename,
            target_name,
        )
        names = residue_names(peptide)

        rows: list[ObservedNoeRow] = []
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
        ):
            rows.append(
                ObservedNoeRow(
                    residue_index_1=residue_index_1,
                    residue_name_1=names[residue_index_1],
                    atom_name_1=atom_name_1,
                    chemical_shift_1=parse_measurement(chemical_shift_1, "ppm"),
                    residue_index_2=residue_index_2,
                    residue_name_2=names[residue_index_2],
                    atom_name_2=atom_name_2,
                    chemical_shift_2=parse_measurement(chemical_shift_2, "ppm"),
                    strength=strength,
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
            raise ValueError("observed NOEs have no legacy CSV format")
        else:
            raise ValueError(f"Unknown suffix '{filename.suffix}'")
