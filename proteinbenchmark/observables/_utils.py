import json
from collections.abc import Iterable
from pathlib import Path
from typing import Literal, NotRequired, TypedDict, TypeVar

from openff.units import Quantity, unit

_T = TypeVar("_T")

# openff-units' registry does not define these, and chemical shifts need them
unit.define("ppm = 1e-6")
unit.define("ppb = 1e-9")

_SCHEMA_UNIT_ALIASES: dict[str, str] = {
    # A coefficient per degree needs the delta unit, not the offset unit
    "ppb per degree Celsius": "ppb / delta_degC",
}
"""Map unit strings used in the NMR schema to spellings the registry can parse."""


class Measurement(TypedDict):
    """A numeric measurement with its unit, as in the NMR schema."""

    value: float
    unit: str
    comment: NotRequired[str]


class SourceReference(TypedDict):
    paper: str
    doi: str | None
    table: str


class Residue(TypedDict):
    position: int
    three_letter_code: str
    chirality: Literal["L", "D"]


class ExperimentalConditions(TypedDict):
    solvent: str
    ph: Measurement | None
    temperature: Measurement
    concentration: Measurement
    spectrometer_frequency: Measurement


class ShiftBlock(TypedDict):
    """Struct-of-arrays for proton, carbon or nitrogen chemical shifts."""

    residue_index: list[int]
    atom_name: list[str]
    shift: list[Measurement]
    comment: NotRequired[str]


class AmideProtonTemperatureCoefficientsBlock(TypedDict):
    residue_index: list[int]
    coefficient: list[Measurement]
    comment: NotRequired[str]


class ChemicalShiftsBlock(TypedDict):
    source: SourceReference
    proton_shifts: ShiftBlock
    carbon_shifts: ShiftBlock | None
    nitrogen_shifts: ShiftBlock | None
    amide_proton_temperature_coefficients: (
        AmideProtonTemperatureCoefficientsBlock | None
    )
    comment: NotRequired[str]


class JCouplingsAndTorsionalRestraintsBlock(TypedDict):
    source: SourceReference
    residue_index: list[int]
    ha_atom_name: list[str]
    j_coupling: list[Measurement | None]
    phi_center: list[Measurement | None]
    phi_half_range: list[Measurement | None]
    comment: NotRequired[str]


class ObservedNoesBlock(TypedDict):
    source: SourceReference
    residue_index_1: list[int]
    atom_name_1: list[str]
    chemical_shift_1: list[Measurement]
    residue_index_2: list[int]
    atom_name_2: list[str]
    chemical_shift_2: list[Measurement]
    strength: list[Literal["strong", "weak"] | None]
    comment: NotRequired[str]


class NoeDerivedDistanceRestraintsBlock(TypedDict):
    source: SourceReference
    residue_index_1: list[int]
    atom_name_1: list[str]
    residue_index_2: list[int]
    atom_name_2: list[str]
    target_distance: list[Measurement]
    lower_bound_delta: list[Measurement]
    upper_bound_delta: list[Measurement]
    comment: NotRequired[str]


class Peptide(TypedDict):
    """A single peptide entry in a file conforming to the NMR schema."""

    name: str
    sequence: list[Residue]
    experimental_conditions: ExperimentalConditions
    chemical_shifts: ChemicalShiftsBlock | None
    j_couplings_and_torsional_restraints: JCouplingsAndTorsionalRestraintsBlock | None
    observed_noes: ObservedNoesBlock | None
    noe_derived_distance_restraints: NoeDerivedDistanceRestraintsBlock | None
    comment: NotRequired[str]


def unwrap(it: Iterable[_T]) -> _T:
    iterable = iter(it)
    try:
        result = next(iterable)
    except StopIteration:
        raise ValueError("_unwrap() on empty iterable")

    try:
        next(iterable)
    except StopIteration:
        return result

    raise ValueError("_unwrap() on iterable with more than one element")


def split_observable_path(observable_path: str | Path) -> tuple[Path, str | None]:
    """Split ``<path>:<peptide name>`` into the path and the peptide name,
    which is ``None`` if there is no ``:``."""
    path, separator, target_name = str(observable_path).rpartition(":")
    if not separator:
        return Path(observable_path), None
    return Path(path), target_name


def load_peptide(filename: Path, target_name: str) -> Peptide:
    """Load the peptide named ``target_name`` from a file in the NMR schema."""
    with open(filename) as f:
        peptides: list[Peptide] = json.load(f)["peptides"]

    return unwrap(p for p in peptides if p["name"] == target_name)


def require_block(block: _T | None, block_name: str, filename: Path, target_name: str) -> _T:
    """Return a data block, raising if the peptide does not report it."""
    if block is None:
        raise ValueError(
            f"peptide '{target_name}' in {filename} has no '{block_name}' data",
        )
    return block


def residue_names(peptide: Peptide) -> dict[int, str]:
    """Map residue position to three letter code for a peptide from the NMR schema."""
    return {
        residue["position"]: residue["three_letter_code"]
        for residue in peptide["sequence"]
    }


def parse_measurement(measurement: Measurement, expected_unit: str) -> Quantity:
    """Construct a ``Quantity`` from a schema measurement in ``expected_unit``."""
    unit_string = _SCHEMA_UNIT_ALIASES.get(measurement["unit"], measurement["unit"])
    return Quantity(measurement["value"], unit_string).to(expected_unit)
