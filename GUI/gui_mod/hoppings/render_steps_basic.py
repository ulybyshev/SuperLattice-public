from __future__ import annotations

import hashlib

import streamlit as st

from gui_mod.geometry.import_export_geometry import import_geometry_file
from gui_mod.geometry.session_state import initialize_session_state as init_geometry
from gui_mod.hoppings.hoppings_session import initialize_hopping_session_state as init_hoppings


def render_step_import_geometry(step_labels) -> None:
    """Minimal geometry import front-end."""

    st.write("**Geometriestatus:**")
    uploaded = st.file_uploader("Wähle eine Geometrie-Datei", key="geometry_uploader")

    if uploaded is not None:
        file_bytes = uploaded.getvalue()

        try:
            file_content = file_bytes.decode('utf-8')
        except UnicodeDecodeError:
            st.error("Die Datei konnte nicht als UTF-8 gelesen werden.")
        else:
            token = hashlib.sha256(file_bytes).hexdigest()
            already_loaded = (
                st.session_state.get('imported_geometry')
                and st.session_state.get('geometry_file_token') == token
            )

            if not already_loaded:
                if import_geometry_file(file_content, ALF=False):
                    st.session_state.file_name = uploaded.name
                    st.session_state.geometry_file_token = token
                    st.session_state.imported_geometry = True
                    _reset_minimal_hopping_state()
                    st.rerun()

    if st.session_state.imported_geometry:
        st.success(f"Geometrie importiert: **{st.session_state.file_name}**")
        if st.button("Geometrie entfernen", use_container_width=True):
            st.session_state.imported_geometry = False
            st.session_state.geometry_signature = None
            st.session_state.file_name = None
            st.session_state.clear()
            init_geometry(step_labels)
            init_hoppings(step_labels)
            st.rerun()
    else:
        st.info("Bitte lade zuerst eine Geometrie-Datei hoch.")


def _reset_minimal_hopping_state() -> None:
    """Reset cached hopping data once the geometry changes."""

    st.session_state.generated_hoppings = []
    st.session_state.manual_hoppings = []
    st.session_state.all_displacements = []
    st.session_state.all_orbital_displacements = []
    st.session_state.orbital_displacement_lookup = {}
    st.session_state.radius = 0.5
    st.session_state.radius_snapshot = 0.5
    st.session_state.per_orbital_radius = {}
    st.session_state.max_radius_by_orbital = {}
    st.session_state.radius_preview_mu = None
    st.session_state.pop('radius_preview_select', None)
    st.session_state.max_radius = 1.0
    st.session_state.spin_mode = 'su2'
    st.session_state.default_real = 1.0
    st.session_state.default_imag = 0.0
    st.session_state.global_strength_real = 1.0
    st.session_state.global_strength_imag = 0.0
    st.session_state.strength_filter_mu1 = []
    st.session_state.strength_filter_mu2 = []
    st.session_state.strength_filter_only_override = False
    st.session_state.manual_counter = 0
    st.session_state.selected_hopping_key = None
    st.session_state.use_chemical_potentials = False
    st.session_state.chemical_potentials = {}