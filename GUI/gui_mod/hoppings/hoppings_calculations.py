from __future__ import annotations

from dataclasses import dataclass
from typing import Iterable, List, Mapping, Optional, Sequence, Tuple

import numpy as np


@dataclass(frozen=True)
class Displacement:
    dx: int
    dy: int
    distance: float
    vector: np.ndarray


@dataclass(frozen=True)
class OrbitalDisplacement:
    mu1: int
    mu2: int
    shift_dx: int
    shift_dy: int
    distance: float
    source_cart: Tuple[float, float, float]
    target_cart: Tuple[float, float, float]
    vector: Tuple[float, float, float]


def enumerate_unique_displacements(
    L1: int,
    L2: int,
    unit_vectors: Sequence[Sequence[float]],
) -> List[Displacement]:
    """Return unique lattice displacements using a minimal-image convention."""

    if L1 <= 0 or L2 <= 0:
        return []

    a1 = np.array(unit_vectors[0], dtype=float)
    a2 = np.array(unit_vectors[1], dtype=float)

    center_i = L1 // 2
    center_j = L2 // 2

    seen = {}
    for i in range(L1):
        dx = i - center_i
        if dx > L1 / 2:
            dx -= L1
        if dx < -L1 / 2:
            dx += L1

        for j in range(L2):
            dy = j - center_j
            if dy > L2 / 2:
                dy -= L2
            if dy < -L2 / 2:
                dy += L2

            if dx == 0 and dy == 0:
                continue

            key = (int(dx), int(dy))
            if key in seen:
                continue

            vec = dx * a1 + dy * a2
            distance = float(np.linalg.norm(vec))
            seen[key] = Displacement(dx=key[0], dy=key[1], distance=distance, vector=vec)

    return sorted(seen.values(), key=lambda disp: disp.distance)


def enumerate_orbital_displacements(
    L1: int,
    L2: int,
    unit_vectors: Sequence[Sequence[float]],
    orbitals: Sequence[dict],
) -> List[OrbitalDisplacement]:
    """Return all orbital-to-orbital displacements across lattice translations."""

    if not orbitals:
        return []

    displacements = enumerate_unique_displacements(L1, L2, unit_vectors)

    a1 = np.array(unit_vectors[0], dtype=float)
    a2 = np.array(unit_vectors[1], dtype=float)
    a3 = np.array(unit_vectors[2], dtype=float) if len(unit_vectors) > 2 else np.array([0.0, 0.0, 1.0])

    zero_disp = Displacement(dx=0, dy=0, distance=0.0, vector=np.zeros(3))
    translations = [zero_disp] + displacements

    base_positions = {}
    for orb in orbitals:
        label = orb['label']
        coord = np.array(orb.get('coord', [0.0, 0.0, 0.0]), dtype=float)
        base_positions[label] = coord

    candidates: List[OrbitalDisplacement] = []
    for mu1, source_coord in base_positions.items():
        source_cart = source_coord[0] * a1 + source_coord[1] * a2 + source_coord[2] * a3

        for disp in translations:
            shift_vec = disp.vector
            dx = disp.dx
            dy = disp.dy

            for mu2, target_coord in base_positions.items():
                target_cart = (
                    target_coord[0] * a1 + target_coord[1] * a2 + target_coord[2] * a3 + shift_vec
                )

                vector = target_cart - source_cart
                distance = float(np.linalg.norm(vector))

                if distance < 1e-9:
                    continue

                candidates.append(
                    OrbitalDisplacement(
                        mu1=mu1,
                        mu2=mu2,
                        shift_dx=dx,
                        shift_dy=dy,
                        distance=distance,
                        source_cart=tuple(map(float, source_cart)),
                        target_cart=tuple(map(float, target_cart)),
                        vector=tuple(map(float, vector)),
                    )
                )

    candidates.sort(key=lambda item: item.distance)
    return candidates


def generate_hoppings_for_radius(
    orbital_displacements: Iterable[OrbitalDisplacement],
    radius: float,
    default_real: float,
    default_imag: float,
    spin_mode: str = 'su2',
    radius_map: Optional[Mapping[int, float]] = None,
) -> List[dict]:
    """Create hopping entries for all displacements within ``radius``.

    If ``radius_map`` is provided, the entry keyed by ``mu₁`` overrides the
    global radius for hoppings originating at that orbital.
    """

    hoppings: List[dict] = []
    label = 0
    for disp in orbital_displacements:
        local_radius = radius
        if radius_map is not None:
            mapped = radius_map.get(disp.mu1)
            if mapped is None:
                mapped = radius
            local_radius = float(mapped)
        local_radius = max(0.0, float(local_radius))

        if disp.distance > local_radius + 1e-9:
            continue

        spin_pairs = _spin_pairs(spin_mode)
        for sigma1, sigma2 in spin_pairs:
            hoppings.append({
                'label': label,
                'mu1': disp.mu1,
                'sigma1': sigma1,
                'shift_dx': disp.shift_dx,
                'shift_dy': disp.shift_dy,
                'mu2': disp.mu2,
                'sigma2': sigma2,
                'distance': disp.distance,
                'real': default_real,
                'imag': default_imag,
                'source_cart': disp.source_cart,
                'target_cart': disp.target_cart,
                'vector': disp.vector,
            })
            label += 1

    return hoppings


def _spin_pairs(mode: str) -> List[tuple[int, int]]:
    """Return (sigma1, sigma2) pairs for the requested spin handling."""

    if mode == 'spin_flip':
        return [(0, 0), (0, 1), (1, 0), (1, 1)]
    # default SU(2): a single flavour suffices because coefficients are identical by symmetry
    return [(0, 0)]
