from __future__ import annotations

from typing import Iterable, List

import numpy as np


class HoppingParseError(Exception):
    """Raised when a hoppings file cannot be parsed."""


def import_hoppings_file(
    file_content: str,
    unit_vectors: Iterable[np.ndarray],
    orbitals: Iterable[dict],
) -> List[dict]:
    """Parse hoppings from file content and compute distances."""

    lines = [line.strip() for line in file_content.strip().split('\n') if line.strip()]
    if not lines:
        raise HoppingParseError("Empty hopping file")

    try:
        num_hoppings = int(lines[0])
    except ValueError as exc:
        raise HoppingParseError("First line must specify number of hoppings") from exc

    if num_hoppings != len(lines) - 1:
        if len(lines) - 1 < num_hoppings:
            raise HoppingParseError("Hopping file does not contain the declared number of entries")

    parsed: List[dict] = []
    a1, a2, a3 = (np.array(vec, dtype=float) for vec in unit_vectors)

    orbital_lookup = {orb['label']: np.array(orb['coord'], dtype=float) for orb in orbitals}
    for idx, line in enumerate(lines[1:num_hoppings + 1], start=1):
        parts = line.split()
        if len(parts) < 9:
            raise HoppingParseError(f"Line {idx} has too few columns")

        try:
            label = int(parts[0])
            mu1 = int(parts[1])
            sigma1 = int(parts[2])
            shift_dx = int(parts[3])
            shift_dy = int(parts[4])
            mu2 = int(parts[5])
            sigma2 = int(parts[6])
            real = float(parts[7])
            imag = float(parts[8])
        except ValueError as exc:
            raise HoppingParseError(f"Failed to parse numeric values on line {idx}") from exc

        if mu1 not in orbital_lookup or mu2 not in orbital_lookup:
            raise HoppingParseError(f"Unknown orbital label in line {idx}")

        pos1 = _absolute_position(orbital_lookup[mu1], a1, a2, a3)
        pos2 = _absolute_position(orbital_lookup[mu2], a1, a2, a3) + shift_dx * a1 + shift_dy * a2
        distance = float(np.linalg.norm(pos2 - pos1))

        parsed.append({
            'label': label,
            'mu1': mu1,
            'sigma1': sigma1,
            'shift_dx': shift_dx,
            'shift_dy': shift_dy,
            'mu2': mu2,
            'sigma2': sigma2,
            'real': real,
            'imag': imag,
            'distance': distance,
        })

    return parsed


def export_regular_hoppings(hoppings: Iterable[dict]) -> str:
    """Serialize hoppings into the expected plain-text export format."""
    hoppings = list(hoppings)
    lines = [str(len(hoppings))]
    for hop in hoppings:
        if hop['chem_pot']:
            line = (
                f"{hop['label']} {hop['mu1']} {hop['sigma1']} "
                f"{hop['shift_dx']} {hop['shift_dy']} {hop['mu2']} {hop['sigma2']} "
                f"{hop['real']} {hop['imag']}"
            )
        else:
            line = (
                f"{hop['label']} {hop['mu1']} {hop['sigma1']} "
                f"{hop['shift_dx']} {hop['shift_dy']} {hop['mu2']} {hop['sigma2']} "
                f"{-hop['real']} {-hop['imag']}"
            )       
        lines.append(line)
    return '\n'.join(lines)


def _absolute_position(coord: np.ndarray, a1: np.ndarray, a2: np.ndarray, a3: np.ndarray) -> np.ndarray:
    """Return cartesian position for an orbital fractional coordinate."""
    return coord[0] * a1 + coord[1] * a2 + coord[2] * a3
