from __future__ import annotations

from typing import Iterable, Mapping, Optional, Sequence

import matplotlib.pyplot as plt
import numpy as np

from .hoppings_calculations import OrbitalDisplacement


def plot_lattice_with_radius(
    *,
    unit_vectors: Sequence[Sequence[float]],
    orbitals: Sequence[dict],
    radius: float,
    radius_map: Optional[Mapping[int, float]] = None,
    orbital_displacements: Iterable[OrbitalDisplacement],
    generated_hoppings: Iterable[dict],
    manual_hoppings: Iterable[dict],
):
    """Visualize the lattice and highlight displacements inside the radius.

    ``active_displacements`` correspond to hoppings generated automatically by the
    radius-based helper, ``manual_displacements`` marks additional offsets the
    user entered by hand.
    """

    a1 = np.array(unit_vectors[0], dtype=float) if unit_vectors else np.array([1.0, 0.0, 0.0])
    a2 = np.array(unit_vectors[1], dtype=float) if unit_vectors else np.array([0.0, 1.0, 0.0])
    a3 = np.array(unit_vectors[2], dtype=float) if len(unit_vectors) > 2 else np.array([0.0, 0.0, 1.0])

    base_positions: dict[int, np.ndarray] = {}
    for orb in orbitals:
        label = orb.get('label')
        coord = np.array(orb.get('coord', [0.0, 0.0, 0.0]), dtype=float)
        base_positions[label] = coord[0] * a1 + coord[1] * a2 + coord[2] * a3

    fig, ax = plt.subplots(figsize=(6, 6))

    xs_all: list[float] = []
    ys_all: list[float] = []

    # draw orbitals and search circles
    effective_radii = []
    for label, pos in base_positions.items():
        x0, y0 = pos[:2]
        xs_all.append(x0)
        ys_all.append(y0)
        ax.plot(
            x0,
            y0,
            'o',
            color='black',
            markersize=8,
            label='Orbitale' if 'Orbitale' not in ax.get_legend_handles_labels()[1] else "",
        )
        local_radius = radius
        if radius_map is not None:
            mapped = radius_map.get(label)
            if mapped is not None:
                local_radius = float(mapped)
        local_radius = max(0.0, float(local_radius))
        effective_radii.append(local_radius)
        if local_radius <= 0.0:
            continue
        circle = plt.Circle(
            (x0, y0),
            local_radius,
            color='tab:blue',
            fill=False,
            linestyle='--',
            alpha=0.35,
        )
        ax.add_patch(circle)

    auto_keys = {
        (hop['mu1'], hop['mu2'], hop['shift_dx'], hop['shift_dy'])
        for hop in generated_hoppings
    }
    manual_keys = {
        (hop['mu1'], hop['mu2'], hop['shift_dx'], hop['shift_dy'])
        for hop in manual_hoppings
    }

    plotted_candidates: set[tuple[int, int, int, int]] = set()

    for disp in orbital_displacements:
        local_radius = radius
        if radius_map is not None:
            mapped = radius_map.get(disp.mu1)
            if mapped is not None:
                local_radius = float(mapped)
        local_radius = max(0.0, float(local_radius))

        if disp.distance > local_radius + 1e-9:
            continue

        key = (disp.mu1, disp.mu2, disp.shift_dx, disp.shift_dy)
        if key in plotted_candidates:
            continue
        plotted_candidates.add(key)

        source = np.array(disp.source_cart)
        target = np.array(disp.target_cart)

        x, y = target[:2]
        xs_all.append(x)
        ys_all.append(y)

        if key in manual_keys:
            color = 'tab:orange'
            marker = 's'
            label = 'Manuell'
        elif key in auto_keys:
            color = 'tab:blue'
            marker = 'o'
            label = 'Automatisch'
        else:
            color = 'lightgrey'
            marker = 'o'
            label = 'Kandidaten'

        handles = ax.get_legend_handles_labels()[1]
        ax.plot(
            [source[0], target[0]],
            [source[1], target[1]],
            color=color,
            linestyle='-',
            linewidth=1,
            alpha=0.4,
        )
        ax.plot(
            x,
            y,
            marker,
            color=color,
            markersize=7 if color != 'lightgrey' else 5,
            label=label if label not in handles else "",
        )

    if xs_all and ys_all:
        max_radius = radius
        if effective_radii:
            max_radius = max(max(effective_radii), radius)
        padding = max(max_radius * 0.25, 0.2)
        ax.set_xlim(min(xs_all) - padding, max(xs_all) + padding)
        ax.set_ylim(min(ys_all) - padding, max(ys_all) + padding)
    else:
        ax.set_xlim(-1, 1)
        ax.set_ylim(-1, 1)

    ax.set_aspect('equal', adjustable='box')
    ax.set_xlabel('x')
    ax.set_ylabel('y')
    ax.set_title(f'Hoppings innerhalb Radius r = {radius:.2f}')
    ax.grid(True, linestyle=':', linewidth=0.5)

    handles, labels = ax.get_legend_handles_labels()
    if labels:
        ax.legend(loc='upper right')

    fig.tight_layout()
    return fig