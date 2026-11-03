import dataclasses
from collections.abc import Iterator
from pathlib import Path
from typing import Literal, Self

from openff.units import Quantity

from ._utils import (
    ShiftBlock,
    load_peptide,
    parse_measurement,
    require_block,
    residue_names,
    split_observable_path,
)

Nucleus = Literal["1H", "13C", "15N"]


@dataclasses.dataclass(frozen=True, kw_only=True)
class ChemicalShiftRow:
    """Represents a single experimental chemical shift.

    ``nucleus`` records which block of the source data the shift came from, as
    the nucleus is not reliably recoverable from pseudo-atom names like
    ``HG##``.
    """

    nucleus: Nucleus
    residue_index: int
    residue_name: str | None = None
    atom_name: str
    shift: Quantity

    def __getitem__(self, key: str) -> int | str | None | float:
        """For compatibility with the chemical shift timeseries columns; shifts
        are floats in ppm"""
        match key.lower():
            case "resid":
                return self.residue_index
            case "resname":
                return self.residue_name
            case "atom":
                return self.atom_name
            case "chemical shift":
                return float(self.shift.m_as("ppm"))
            case _:
                raise KeyError(f"unknown CSV column '{key}'")


@dataclasses.dataclass(frozen=True, kw_only=True)
class AmideProtonTemperatureCoefficientRow:
    """Temperature coefficient of a single amide proton chemical shift."""

    residue_index: int
    coefficient: Quantity


@dataclasses.dataclass(frozen=True, kw_only=True)
class ChemicalShifts:
    rows: list[ChemicalShiftRow]
    amide_proton_temperature_coefficients: list[
        AmideProtonTemperatureCoefficientRow
    ] = dataclasses.field(default_factory=list)

    def iterrows(self) -> Iterator[tuple[int, ChemicalShiftRow]]:
        yield from enumerate(self.rows)

    def by_nucleus(self, nucleus: Nucleus) -> Iterator[ChemicalShiftRow]:
        """Iterate over the shifts of a single nucleus."""
        return (row for row in self.rows if row.nucleus == nucleus)

    @classmethod
    def from_json(cls, filename: Path, target_name: str) -> Self:
        peptide = load_peptide(filename, target_name)
        data = require_block(
            peptide["chemical_shifts"],
            "chemical_shifts",
            filename,
            target_name,
        )
        names = residue_names(peptide)

        blocks: list[tuple[Nucleus, ShiftBlock | None]] = [
            ("1H", data["proton_shifts"]),
            ("13C", data["carbon_shifts"]),
            ("15N", data["nitrogen_shifts"]),
        ]

        rows: list[ChemicalShiftRow] = []
        for nucleus, block in blocks:
            if block is None:
                continue

            for residue_index, atom_name, shift in zip(
                block["residue_index"],
                block["atom_name"],
                block["shift"],
                strict=True,
            ):
                rows.append(
                    ChemicalShiftRow(
                        nucleus=nucleus,
                        residue_index=residue_index,
                        residue_name=names[residue_index],
                        atom_name=atom_name,
                        shift=parse_measurement(shift, "ppm"),
                    ),
                )

        coefficients: list[AmideProtonTemperatureCoefficientRow] = []
        coefficient_block = data["amide_proton_temperature_coefficients"]
        if coefficient_block is not None:
            for residue_index, coefficient in zip(
                coefficient_block["residue_index"],
                coefficient_block["coefficient"],
                strict=True,
            ):
                coefficients.append(
                    AmideProtonTemperatureCoefficientRow(
                        residue_index=residue_index,
                        coefficient=parse_measurement(coefficient, "ppb / delta_degC"),
                    ),
                )

        return cls(rows=rows, amide_proton_temperature_coefficients=coefficients)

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
            raise ValueError("chemical shifts have no legacy CSV format")
        else:
            raise ValueError(f"Unknown suffix '{filename.suffix}'")
