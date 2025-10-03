from __future__ import annotations

from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np
import streamlit as st

from gui_mod.hoppings.hoppings_calculations import (
    OrbitalDisplacement,
    enumerate_orbital_displacements,
    enumerate_unique_displacements,
    generate_hoppings_for_radius,
)
from gui_mod.hoppings.plt_hoppings import plot_lattice_with_radius
from .import_export_hoppings import export_regular_hoppings


def render_step_regular_hoppings() -> None:
    """Minimal hopping builder: radius slider + manual overrides."""

    if not st.session_state.imported_geometry:
        st.error("Bitte importiere zuerst eine Geometrie!")
        if st.button("Zurück zum Import", use_container_width=True):
            st.session_state.hopping_step = 0
            st.rerun()
        return

    _ensure_displacements()

    st.write("## Reguläre Hoppings (minimal)")

    radius_step = 0.05
    if 'radius' not in st.session_state:
        st.session_state.radius = 0.5

    orbitals = sorted(st.session_state.get('orbitals', []), key=lambda orb: orb.get('label', 0))
    max_by_orbital: Dict[int, float] = st.session_state.get('max_radius_by_orbital', {}) or {}

    per_orbital_radius: Dict[int, float] = st.session_state.setdefault('per_orbital_radius', {})
    cleaned_radii: Dict[int, float] = {}
    for orb in orbitals:
        mu = int(orb.get('label'))
        max_allowed = float(max_by_orbital.get(mu, st.session_state.max_radius))
        widget_key = f"radius_mu_{mu}"
        if widget_key in st.session_state:
            value = float(st.session_state[widget_key])
        else:
            value = float(per_orbital_radius.get(mu, st.session_state.radius))
        value = max(0.0, value)
        if max_allowed > 0.0:
            value = min(value, max_allowed)
        cleaned_radii[mu] = value
        st.session_state[widget_key] = value

    per_orbital_radius.clear()
    per_orbital_radius.update(cleaned_radii)

    available_mus = list(cleaned_radii.keys())
    if available_mus:
        default_preview = st.session_state.get('radius_preview_mu')
        if default_preview not in cleaned_radii:
            default_preview = available_mus[0]
            st.session_state.radius_preview_mu = default_preview
    else:
        st.session_state.radius_preview_mu = None

    col_controls, col_plot = st.columns([1, 1])

    with col_controls:
        st.subheader("Radius-Einstellungen")

        st.session_state.radius = st.number_input(
            "Standardradius",
            min_value=0.0,
            step=radius_step,
            value=float(st.session_state.radius),
            help="Basiswert, der für neue Orbitale übernommen wird.",
        )

        if available_mus and st.button("Auf alle Orbitale anwenden", key="radius_apply_all"):
            for mu in available_mus:
                max_allowed = float(max_by_orbital.get(mu, st.session_state.max_radius))
                candidate = float(st.session_state.radius)
                if max_allowed > 0.0:
                    candidate = min(candidate, max_allowed)
                st.session_state.per_orbital_radius[mu] = candidate
                widget_key = f"radius_mu_{mu}"
                if widget_key in st.session_state:
                    st.session_state[widget_key] = candidate

        if not orbitals:
            st.info("Keine Orbitale vorhanden.")
        else:
            for start in range(0, len(orbitals), 2):
                cols = st.columns(min(2, len(orbitals) - start))
                for offset, col in enumerate(cols):
                    orb = orbitals[start + offset]
                    mu = int(orb.get('label'))
                    coord = orb.get('coord', [0.0, 0.0, 0.0])
                    max_allowed = float(max_by_orbital.get(mu, st.session_state.max_radius))
                    current_value = float(st.session_state.per_orbital_radius.get(mu, st.session_state.radius))
                    with col:
                        label = f"μ={mu}"
                        help_text = (
                            f"Maximaler erreichbarer Abstand: {max_allowed:.3f}"
                            if max_allowed > 0.0
                            else ""
                        )
                        new_value = st.number_input(
                            label,
                            min_value=0.0,
                            step=radius_step,
                            key=f"radius_mu_{mu}",
                            value=current_value,
                            help=help_text or None,
                        )
                        if max_allowed > 0.0 and new_value > max_allowed + 1e-9:
                            new_value = max_allowed
                        new_value = float(new_value)
                        st.session_state.per_orbital_radius[mu] = new_value
                        st.caption(
                            f"Position ({coord[0]:.2f}, {coord[1]:.2f}, {coord[2]:.2f})",
                        )

        spin_mode = st.selectbox(
            "Spin-Kanäle",
            options=("su2", "spin_flip"),
            format_func=lambda mode: "SU(2)" if mode == "su2" else "Mit Spin-Flip",
            index=0 if st.session_state.spin_mode == 'su2' else 1,
        )
        st.session_state.spin_mode = spin_mode

        st.session_state.default_real = st.number_input(
            "Standard Re(c)",
            value=float(st.session_state.default_real),
            step=0.1,
        )
        st.session_state.default_imag = st.number_input(
            "Standard Im(c)",
            value=float(st.session_state.default_imag),
            step=0.1,
        )
        st.info("Feinabstimmung der Hoppingstärken erfolgt im nächsten Schritt.")

    _sync_generated_hoppings()

    with col_plot:
        if available_mus:
            preview_options = []
            label_map = {}
            for orb in orbitals:
                mu = int(orb.get('label'))
                if mu not in st.session_state.per_orbital_radius:
                    continue
                coord = orb.get('coord', [0.0, 0.0, 0.0])
                preview_options.append(mu)
                label_map[mu] = (
                    f"μ={mu} — r={st.session_state.per_orbital_radius[mu]:.3f}"
                    f" @ ({coord[0]:.2f}, {coord[1]:.2f})"
                )

            if preview_options:
                default_index = 0
                if st.session_state.get('radius_preview_mu') in preview_options:
                    default_index = preview_options.index(st.session_state.radius_preview_mu)
                selected_preview = st.selectbox(
                    "Orbitalselektion für die Vorschau",
                    options=preview_options,
                    index=default_index,
                    format_func=lambda mu: label_map.get(mu, f"μ={mu}"),
                    key="radius_preview_select",
                )
                st.session_state.radius_preview_mu = selected_preview

        preview_mu = st.session_state.get('radius_preview_mu')
        if preview_mu is None and available_mus:
            preview_mu = available_mus[0]
            st.session_state.radius_preview_mu = preview_mu

        if preview_mu in st.session_state.per_orbital_radius:
            preview_radius = float(st.session_state.per_orbital_radius[preview_mu])
        else:
            preview_radius = float(st.session_state.radius)

        st.session_state.radius_snapshot = preview_radius

        fig = plot_lattice_with_radius(
            unit_vectors=st.session_state.unit_vectors,
            orbitals=st.session_state.orbitals,
            radius=preview_radius,
            radius_map=st.session_state.per_orbital_radius,
            orbital_displacements=st.session_state.get('all_orbital_displacements', []),
            generated_hoppings=st.session_state.generated_hoppings,
            manual_hoppings=st.session_state.manual_hoppings,
        )
        st.pyplot(fig)

    st.write("---")
    st.subheader("Automatisch generierte Hoppings")
    _render_generated_overview()

    st.write("---")
    st.subheader("Manuelle Overrides")
    _render_manual_table()

    st.session_state.touched_hopping_steps[st.session_state.hopping_step] = True


def render_step_set_hopping_strength() -> None:
    if not st.session_state.imported_geometry:
        st.error("Bitte importiere zuerst eine Geometrie!")
        if st.button("Zurück zum Import", use_container_width=True):
            st.session_state.hopping_step = 0
            st.rerun()
        return

    st.write("## Hoppingstärken festlegen")

    hoppings = collect_current_hoppings(include_chemical=False)
    if not hoppings:
        st.info("Keine Hoppings vorhanden – bitte zuerst Hoppings generieren.")
        return

    option_keys: List[Tuple[int, int, int, int, int, int]] = [
        _key_for_hopping(hop) for hop in hoppings
    ]

    unique_mu1 = sorted({int(hop['mu1']) for hop in hoppings})
    unique_mu2 = sorted({int(hop['mu2']) for hop in hoppings})

    filter_cols = st.columns(3)
    with filter_cols[0]:
        default_mu1 = [
            mu for mu in st.session_state.get('strength_filter_mu1', [])
            if mu in unique_mu1
        ]
        selected_mu1 = st.multiselect(
            "Filter μ₁",
            options=unique_mu1,
            default=default_mu1,
            key="strength_filter_mu1",
        )
    with filter_cols[1]:
        default_mu2 = [
            mu for mu in st.session_state.get('strength_filter_mu2', [])
            if mu in unique_mu2
        ]
        selected_mu2 = st.multiselect(
            "Filter μ₂",
            options=unique_mu2,
            default=default_mu2,
            key="strength_filter_mu2",
        )
    with filter_cols[2]:
        only_overrides = st.checkbox(
            "Nur Overrides",
            value=st.session_state.get('strength_filter_only_override', False),
            key="strength_filter_only_override",
        )

    filtered_keys: List[Tuple[int, int, int, int, int, int]] = []
    filtered_hoppings: List[dict] = []
    for key, hop in zip(option_keys, hoppings):
        if selected_mu1 and hop['mu1'] not in selected_mu1:
            continue
        if selected_mu2 and hop['mu2'] not in selected_mu2:
            continue
        if only_overrides and not _is_manual_key(key):
            continue
        filtered_keys.append(key)
        filtered_hoppings.append(hop)

    if not filtered_keys:
        st.info("Keine Hoppings für die aktuelle Filterauswahl.")
        return

    current_key = st.session_state.get('selected_hopping_key')
    if current_key not in filtered_keys:
        current_key = filtered_keys[0]
        st.session_state.selected_hopping_key = current_key

    key_labels = {}
    for key, hop in zip(filtered_keys, filtered_hoppings):
        key_labels[key] = (
            f"μ₁={hop['mu1']} → μ₂={hop['mu2']} | Δ=({hop['shift_dx']}, {hop['shift_dy']}) | "
            f"σ₁={hop['sigma1']} → σ₂={hop['sigma2']} | d={hop['distance']:.3f}"
            f" | {('Override' if _is_manual_key(key) else 'Auto')}"
        )

    selected_key = st.selectbox(
        "Wähle ein Hopping",
        options=filtered_keys,
        format_func=lambda key: key_labels[key],
        index=filtered_keys.index(current_key),
        key="hopping_edit_selector",
    )
    st.session_state.selected_hopping_key = selected_key

    selected_index = filtered_keys.index(selected_key)
    selected_hop = filtered_hoppings[selected_index]

    st.caption(
        f"Hopping {selected_index + 1} von {len(filtered_keys)} (Filter: {len(filtered_keys)} / {len(option_keys)})"
    )

    col_controls, col_plot = st.columns([1, 1])

    with col_controls:
        st.subheader("Ausgewähltes Hopping")
        if selected_hop is not None:
            metric_cols = st.columns(2)
            metric_cols[0].metric("Aktuelle Re(c)", f"{selected_hop['real']:.4f}")
            metric_cols[1].metric("Aktuelle Im(c)", f"{selected_hop['imag']:.4f}")
            st.caption(
                "Typ: Override" if _is_manual_key(selected_key) else "Typ: Automatisch"
            )

        st.subheader("Stärke anpassen")
        key_suffix = _key_to_str(selected_key)
        initial_real = float(selected_hop['real']) if selected_hop is not None else 0.0
        initial_imag = float(selected_hop['imag']) if selected_hop is not None else 0.0
        new_real = st.number_input(
            "Re(c)",
            value=initial_real,
            step=0.1,
            key=f"strength_real_{key_suffix}",
        )
        new_imag = st.number_input(
            "Im(c)",
            value=initial_imag,
            step=0.1,
            key=f"strength_imag_{key_suffix}",
        )

        nav_cols = st.columns([1, 1, 1, 1])
        with nav_cols[0]:
            if st.button("◀︎ Vorheriges", key="strength_prev", disabled=len(filtered_keys) <= 1):
                prev_index = (selected_index - 1) % len(filtered_keys)
                st.session_state.selected_hopping_key = filtered_keys[prev_index]
                st.rerun()
        with nav_cols[1]:
            if st.button("Nur übernehmen", key="strength_apply_hold"):
                _apply_strength_to_hopping(selected_key, float(new_real), float(new_imag))
                st.session_state.selected_hopping_key = selected_key
                st.rerun()
        with nav_cols[2]:
            if st.button("Übernehmen & nächstes", key="strength_apply_next"):
                _apply_strength_to_hopping(selected_key, float(new_real), float(new_imag))
                next_index = (selected_index + 1) % len(filtered_keys)
                st.session_state.selected_hopping_key = filtered_keys[next_index]
                st.rerun()
        with nav_cols[3]:
            if st.button("Nächstes ▶︎", key="strength_next", disabled=len(filtered_keys) <= 1):
                next_index = (selected_index + 1) % len(filtered_keys)
                st.session_state.selected_hopping_key = filtered_keys[next_index]
                st.rerun()

        st.write("---")
        st.subheader("Alle Hoppings angleichen")
        if 'global_strength_real' not in st.session_state:
            st.session_state.global_strength_real = float(st.session_state.default_real)
        if 'global_strength_imag' not in st.session_state:
            st.session_state.global_strength_imag = float(st.session_state.default_imag)
        global_real = st.number_input(
            "Gemeinsamer Re(c)",
            value=float(st.session_state.global_strength_real),
            step=0.1,
            key="global_strength_real",
        )
        global_imag = st.number_input(
            "Gemeinsamer Im(c)",
            value=float(st.session_state.global_strength_imag),
            step=0.1,
            key="global_strength_imag",
        )
        if st.button("Alle auf diese Werte setzen", key="apply_strength_all"):
            _apply_strength_to_all(float(global_real), float(global_imag))
            st.rerun()

        with st.expander("Gefilterte Hopping-Liste", expanded=False):
            table_rows = [
                {
                    "μ₁": hop['mu1'],
                    "μ₂": hop['mu2'],
                    "Δx": hop['shift_dx'],
                    "Δy": hop['shift_dy'],
                    "σ₁": hop['sigma1'],
                    "σ₂": hop['sigma2'],
                    "d": round(hop['distance'], 6),
                    "Stärke Re(c)": round(hop['real'], 6),
                    "Stärke Im(c)": round(hop['imag'], 6),
                    "Typ": "Override" if _is_manual_key(_key_for_hopping(hop)) else "Automatisch",
                }
                for hop in filtered_hoppings
            ]
            st.dataframe(table_rows, use_container_width=True)

    with col_plot:
        radius_for_plot = st.session_state.get('radius_snapshot', st.session_state.radius)
        fig = plot_lattice_with_radius(
            unit_vectors=st.session_state.unit_vectors,
            orbitals=st.session_state.orbitals,
            radius=radius_for_plot,
            radius_map=st.session_state.get('per_orbital_radius'),
            orbital_displacements=st.session_state.get('all_orbital_displacements', []),
            generated_hoppings=st.session_state.generated_hoppings,
            manual_hoppings=st.session_state.manual_hoppings,
        )

        if selected_hop is not None:
            _highlight_selected_hoppings(fig.axes[0], [selected_hop])

        st.pyplot(fig)

    st.session_state.touched_hopping_steps[st.session_state.hopping_step] = True


def render_step_chemical_potentials() -> None:
    if not st.session_state.imported_geometry:
        st.error("Bitte importiere zuerst eine Geometrie!")
        if st.button("Zurück zum Import", use_container_width=True):
            st.session_state.hopping_step = 0
            st.rerun()
        return

    st.write("## Chemisches Potential")

    use_potentials = st.checkbox(
        "Chemisches Potential definieren",
        value=st.session_state.get('use_chemical_potentials', False),
        key="chemical_potential_toggle",
    )
    st.session_state.use_chemical_potentials = use_potentials

    if not use_potentials:
        st.info("Aktuell werden keine on-site Hoppings exportiert.")
        return

    orbitals = sorted(st.session_state.get('orbitals', []), key=lambda orb: orb.get('label', 0))
    if not orbitals:
        st.info("Keine Orbitale vorhanden.")
        return

    potentials = st.session_state.setdefault('chemical_potentials', {})
    spin_mode = st.session_state.get('spin_mode', 'su2')

    for orb in orbitals:
        mu = orb.get('label')
        coord = orb.get('coord', [0.0, 0.0, 0.0])
        st.markdown(f"**Orbital μ={mu}** – Position ({coord[0]:.2f}, {coord[1]:.2f}, {coord[2]:.2f})")

        if spin_mode == 'su2':
            base_value = float(potentials.get((mu, 0), potentials.get((mu, 1), 0.0)))
            new_value = st.number_input(
                "Re(c)",
                value=base_value,
                step=0.1,
                key=f"chem_su2_{mu}",
            )
            potentials[(mu, 0)] = float(new_value)
            potentials[(mu, 1)] = float(new_value)
        else:
            cols = st.columns(2)
            for idx, sigma in enumerate((0, 1)):
                with cols[idx]:
                    value = float(potentials.get((mu, sigma), 0.0))
                    new_value = st.number_input(
                        f"Re(c) für σ={sigma}",
                        value=value,
                        step=0.1,
                        key=f"chem_{mu}_{sigma}",
                    )
                    potentials[(mu, sigma)] = float(new_value)

        st.write("")

    st.caption("Hinweis: Nur nicht-null Werte werden dem Export hinzugefügt.")

    st.session_state.touched_hopping_steps[st.session_state.hopping_step] = True


# ---------------------------------------------------------------------------
# Helper logic
# ---------------------------------------------------------------------------


def _key_for_hopping(hop: dict) -> Tuple[int, int, int, int, int, int]:
    return (
        int(hop['mu1']),
        int(hop['mu2']),
        int(hop['shift_dx']),
        int(hop['shift_dy']),
        int(hop['sigma1']),
        int(hop['sigma2']),
    )


def _key_to_str(key: Tuple[int, int, int, int, int, int]) -> str:
    return "_".join(map(str, key))


def _is_manual_key(key: Tuple[int, int, int, int, int, int]) -> bool:
    return any(_key_for_hopping(item) == key for item in st.session_state.manual_hoppings)


def _highlight_selected_hoppings(ax, hoppings: List[dict]) -> None:
    handles = set(ax.get_legend_handles_labels()[1])
    label = "Selektiert"

    for hop in hoppings:
        source = np.array(hop.get('source_cart', (0.0, 0.0, 0.0)), dtype=float)
        target = np.array(hop.get('target_cart', (0.0, 0.0, 0.0)), dtype=float)

        ax.plot(
            [source[0], target[0]],
            [source[1], target[1]],
            color='crimson',
            linewidth=2.5,
            alpha=0.85,
        )
        ax.scatter(
            [target[0]],
            [target[1]],
            color='crimson',
            s=70,
            marker='D',
            label=label if label not in handles else "",
        )
        handles.add(label)
        ax.scatter(
            [source[0]],
            [source[1]],
            color='crimson',
            s=50,
            marker='x',
        )


def _ensure_spatial_metadata(hop: dict) -> None:
    if hop.get('source_cart') is not None and hop.get('target_cart') is not None:
        return

    disp = _lookup_orbital_displacement(hop['mu1'], hop['mu2'], hop['shift_dx'], hop['shift_dy'])
    if disp is None:
        return

    hop['source_cart'] = disp.source_cart
    hop['target_cart'] = disp.target_cart
    hop['vector'] = disp.vector


def _apply_strength_to_hopping(
    key: Tuple[int, int, int, int, int, int],
    real_value: float,
    imag_value: float,
) -> None:
    real_value = float(real_value)
    imag_value = float(imag_value)
    for collection in (st.session_state.generated_hoppings, st.session_state.manual_hoppings):
        for hop in collection:
            if _key_for_hopping(hop) == key:
                hop['real'] = real_value
                hop['imag'] = imag_value
                _ensure_spatial_metadata(hop)
                return


def _apply_strength_to_all(real_value: float, imag_value: float) -> None:
    real_value = float(real_value)
    imag_value = float(imag_value)
    for hop in st.session_state.generated_hoppings:
        hop['real'] = real_value
        hop['imag'] = imag_value
        _ensure_spatial_metadata(hop)
    for hop in st.session_state.manual_hoppings:
        hop['real'] = real_value
        hop['imag'] = imag_value
        _ensure_spatial_metadata(hop)


def _get_orbital_position(mu: int) -> np.ndarray:
    orbitals = st.session_state.get('orbitals', [])
    target = next((orb for orb in orbitals if int(orb.get('label')) == int(mu)), None)
    if not target:
        return np.zeros(3)

    coord = np.array(target.get('coord', [0.0, 0.0, 0.0]), dtype=float)
    vectors = st.session_state.unit_vectors
    a1 = np.array(vectors[0], dtype=float) if vectors else np.array([1.0, 0.0, 0.0])
    a2 = np.array(vectors[1], dtype=float) if len(vectors) > 1 else np.array([0.0, 1.0, 0.0])
    a3 = np.array(vectors[2], dtype=float) if len(vectors) > 2 else np.array([0.0, 0.0, 1.0])

    return coord[0] * a1 + coord[1] * a2 + coord[2] * a3

def _ensure_displacements() -> None:
    orbitals = st.session_state.get('orbitals', [])
    orbital_signature = tuple(
        (orb.get('label'), tuple(map(lambda value: round(float(value), 8), orb.get('coord', [0.0, 0.0, 0.0]))))
        for orb in sorted(orbitals, key=lambda item: item.get('label', 0))
    )

    signature = (
        st.session_state.L1,
        st.session_state.L2,
        tuple(tuple(float(x) for x in vec) for vec in st.session_state.unit_vectors[:3]),
        orbital_signature,
    )

    if (
        st.session_state.geometry_signature == signature
        and st.session_state.get('all_orbital_displacements')
    ):
        return

    translations = enumerate_unique_displacements(
        st.session_state.L1,
        st.session_state.L2,
        st.session_state.unit_vectors,
    )
    orbital_displacements = enumerate_orbital_displacements(
        st.session_state.L1,
        st.session_state.L2,
        st.session_state.unit_vectors,
        orbitals,
    )

    lookup: dict[tuple[int, int, int, int], OrbitalDisplacement] = {}
    max_by_mu1: Dict[int, float] = {}
    for disp in orbital_displacements:
        key = (disp.mu1, disp.mu2, disp.shift_dx, disp.shift_dy)
        if key not in lookup or disp.distance < lookup[key].distance:
            lookup[key] = disp
        max_by_mu1[disp.mu1] = max(max_by_mu1.get(disp.mu1, 0.0), disp.distance)

    st.session_state.all_displacements = translations
    st.session_state.all_orbital_displacements = orbital_displacements
    st.session_state.orbital_displacement_lookup = lookup
    st.session_state.geometry_signature = signature
    if orbitals:
        for orb in orbitals:
            mu = int(orb.get('label'))
            max_by_mu1.setdefault(mu, st.session_state.max_radius)

    st.session_state.max_radius_by_orbital = max_by_mu1

    if orbital_displacements:
        st.session_state.max_radius = max(d.distance for d in orbital_displacements)
        st.session_state.radius = min(st.session_state.radius, st.session_state.max_radius)
    else:
        st.session_state.max_radius = 0.0
        st.session_state.radius = 0.0

    per_orbital_radius = st.session_state.setdefault('per_orbital_radius', {})
    sanitized: Dict[int, float] = {}
    default_radius = float(st.session_state.get('radius', 0.5))
    for mu in max_by_mu1:
        max_allowed = max_by_mu1[mu]
        value = float(per_orbital_radius.get(mu, default_radius))
        value = max(0.0, value)
        if max_allowed > 0.0:
            value = min(value, max_allowed)
        sanitized[mu] = value
    st.session_state.per_orbital_radius = sanitized


def _sync_generated_hoppings() -> None:
    manual_keys = {
        (hop['mu1'], hop['mu2'], hop['shift_dx'], hop['shift_dy'], hop['sigma1'], hop['sigma2'])
        for hop in st.session_state.manual_hoppings
    }

    radius_map = st.session_state.get('per_orbital_radius', {})

    generated_raw = generate_hoppings_for_radius(
        st.session_state.get('all_orbital_displacements', []),
        st.session_state.radius,
        st.session_state.default_real,
        st.session_state.default_imag,
        spin_mode=st.session_state.spin_mode,
        radius_map=radius_map,
    )

    filtered: List[dict] = []
    label = 0
    for hop in generated_raw:
        key = (hop['mu1'], hop['mu2'], hop['shift_dx'], hop['shift_dy'], hop['sigma1'], hop['sigma2'])
        if key in manual_keys:
            continue
        hop['label'] = label
        filtered.append(hop)
        label += 1

    st.session_state.generated_hoppings = filtered


def _render_generated_overview() -> None:
    if not st.session_state.generated_hoppings:
        st.info("Keine automatischen Hoppings innerhalb der gewählten Radien.")
        return

    for idx, hop in enumerate(st.session_state.generated_hoppings):
        cols = st.columns([2, 2, 2, 2, 2])
        with cols[0]:
            st.markdown(
                f"**#{idx}** μ₁={hop['mu1']} → μ₂={hop['mu2']} Δ=({hop['shift_dx']}, {hop['shift_dy']})"
            )
            st.caption(f"d = {hop['distance']:.3f}")
        with cols[1]:
            st.write(f"σ₁={hop['sigma1']} → σ₂={hop['sigma2']}")
        with cols[2]:
            st.write(f"Re={hop['real']:.3f}")
        with cols[3]:
            st.write(f"Im={hop['imag']:.3f}")
        with cols[4]:
            if st.button("Als Override", key=f"promote_{idx}"):
                _add_manual_hopping(hop)
                st.rerun()


def _render_manual_table() -> None:
    manual = st.session_state.manual_hoppings
    if not manual:
        st.info("Noch keine manuellen Overrides vorhanden.")
        return

    for entry in manual:
        cols = st.columns([3, 1, 1, 1])
        with cols[0]:
            st.markdown(
                "**μ₁={mu1} → μ₂={mu2}** – Δ=({dx}, {dy})".format(
                    mu1=entry['mu1'],
                    mu2=entry['mu2'],
                    dx=entry['shift_dx'],
                    dy=entry['shift_dy'],
                )
            )
            st.caption(
                f"d = {entry['distance']:.3f}; σ₁={entry['sigma1']} → σ₂={entry['sigma2']}"
            )
        with cols[1]:
            entry['real'] = st.number_input(
                "Re",
                value=float(entry['real']),
                step=0.1,
                key=f"manual_real_{entry['id']}"
            )
        with cols[2]:
            entry['imag'] = st.number_input(
                "Im",
                value=float(entry['imag']),
                step=0.1,
                key=f"manual_imag_{entry['id']}"
            )
        with cols[3]:
            if st.button("Entfernen", key=f"manual_del_{entry['id']}"):
                manual.remove(entry)
                st.rerun()


def _add_manual_hopping(hop: dict) -> None:
    key = (hop['mu1'], hop['mu2'], hop['shift_dx'], hop['shift_dy'], hop['sigma1'], hop['sigma2'])
    existing_keys = {
        (item['mu1'], item['mu2'], item['shift_dx'], item['shift_dy'], item['sigma1'], item['sigma2'])
        for item in st.session_state.manual_hoppings
    }
    if key in existing_keys:
        return

    candidate = _lookup_orbital_displacement(hop['mu1'], hop['mu2'], hop['shift_dx'], hop['shift_dy'])
    if candidate is None:
        st.warning("Für diese Auswahl konnte kein gültiges Displacement gefunden werden.")
        return

    st.session_state.manual_hoppings.append({
        'id': st.session_state.manual_counter,
        'mu1': hop['mu1'],
        'mu2': hop['mu2'],
        'shift_dx': hop['shift_dx'],
        'shift_dy': hop['shift_dy'],
        'sigma1': hop['sigma1'],
        'sigma2': hop['sigma2'],
        'real': hop['real'],
        'imag': hop['imag'],
        'distance': candidate.distance,
        'source_cart': candidate.source_cart,
        'target_cart': candidate.target_cart,
        'vector': candidate.vector,
    })
    st.session_state.manual_counter += 1


def _lookup_orbital_displacement(
    mu1: int,
    mu2: int,
    shift_dx: int,
    shift_dy: int,
) -> OrbitalDisplacement | None:
    lookup = st.session_state.get('orbital_displacement_lookup', {})
    return lookup.get((mu1, mu2, shift_dx, shift_dy))


def collect_current_hoppings(include_chemical: bool = True) -> List[dict]:
    """Return combined auto + manual hoppings with fresh labels."""

    combined: List[dict] = []
    label = 0

    for hop in st.session_state.generated_hoppings:
        item = hop.copy()
        item['label'] = label
        combined.append(item)
        label += 1

    for hop in st.session_state.manual_hoppings:
        item = hop.copy()
        item['label'] = label
        combined.append(item)
        label += 1

    if include_chemical and st.session_state.get('use_chemical_potentials'):
        potentials = st.session_state.get('chemical_potentials', {})
        spin_mode = st.session_state.get('spin_mode', 'su2')
        orbitals = sorted(st.session_state.get('orbitals', []), key=lambda orb: orb.get('label', 0))

        for orb in orbitals:
            mu = orb.get('label')
            position = _get_orbital_position(mu)

            if spin_mode == 'su2':
                value = float(potentials.get((mu, 0), potentials.get((mu, 1), 0.0)))
                if abs(value) < 1e-12:
                    continue
                for sigma in (0, 1):
                    combined.append({
                        'label': label,
                        'mu1': mu,
                        'sigma1': sigma,
                        'shift_dx': 0,
                        'shift_dy': 0,
                        'mu2': mu,
                        'sigma2': sigma,
                        'distance': 0.0,
                        'real': value,
                        'imag': 0.0,
                        'source_cart': tuple(position),
                        'target_cart': tuple(position),
                        'vector': (0.0, 0.0, 0.0),
                        'is_chemical_potential': True,
                    })
                    label += 1
            else:
                for sigma in (0, 1):
                    value = float(potentials.get((mu, sigma), 0.0))
                    if abs(value) < 1e-12:
                        continue
                    combined.append({
                        'label': label,
                        'mu1': mu,
                        'sigma1': sigma,
                        'shift_dx': 0,
                        'shift_dy': 0,
                        'mu2': mu,
                        'sigma2': sigma,
                        'distance': 0.0,
                        'real': value,
                        'imag': 0.0,
                        'source_cart': tuple(position),
                        'target_cart': tuple(position),
                        'vector': (0.0, 0.0, 0.0),
                        'is_chemical_potential': True,
                    })
                    label += 1

    return combined


def render_step_export_hoppings() -> None:
    if not st.session_state.imported_geometry:
        st.error("Bitte importiere zuerst eine Geometrie!")
        if st.button("Zurück zum Import", use_container_width=True):
            st.session_state.hopping_step = 0
            st.rerun()
        return

    hoppings = collect_current_hoppings()
    st.session_state.regular_hoppings = hoppings
    st.write("## Export der Hoppings")

    if not hoppings:
        st.info("Keine Hoppings vorhanden. Bitte generiere oder erstelle manuelle Einträge.")
        return

    st.write(f"Aktuelle Anzahl: **{len(hoppings)}**")

    preview_lines = export_regular_hoppings(hoppings)
    st.code(preview_lines, language="text")

    st.download_button(
        "Hoppings als Datei herunterladen",
        data=preview_lines,
        file_name="regular_hoppings.txt",
        mime="text/plain",
    )

