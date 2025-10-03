from __future__ import annotations

from typing import Sequence

import streamlit as st

from .render_steps_basic import render_step_import_geometry
from .render_steps_complex import (
    render_step_regular_hoppings,
    render_step_set_hopping_strength,
    render_step_chemical_potentials,
    render_step_export_hoppings,
)


def render_hopping_controls(step_labels: Sequence[str]) -> None:
    """Minimal navigation for the simplified hopping workflow."""

    step_count = len(step_labels)
    st.session_state.hopping_step = int(st.session_state.get('hopping_step', 0))
    if st.session_state.hopping_step >= step_count:
        st.session_state.hopping_step = step_count - 1

    st.header("Hoppings Builder (minimal)")

    cols = st.columns([1, 4, 1])
    with cols[0]:
        if st.session_state.hopping_step > 0:
            if st.button("← Zurück", use_container_width=True):
                st.session_state.hopping_step -= 1
                st.rerun()

    with cols[2]:
        if st.session_state.hopping_step < step_count - 1:
            if _can_advance():
                if st.button("Weiter →", use_container_width=True):
                    st.session_state.hopping_step += 1
                    st.rerun()
            else:
                st.button("Weiter →", disabled=True, use_container_width=True)

    st.subheader(step_labels[st.session_state.hopping_step])

    step = st.session_state.hopping_step
    if step == 0:
        render_step_import_geometry(step_labels)
    elif step == 1:
        render_step_regular_hoppings()
    elif step == 2:
        render_step_set_hopping_strength()
    elif step == 3:
        render_step_chemical_potentials()
    elif step == 4:
        render_step_export_hoppings()
    else:
        st.info("Dieser Schritt ist (noch) nicht definiert.")


def _can_advance() -> bool:
    step = st.session_state.hopping_step
    if step == 0:
        return bool(st.session_state.imported_geometry)
    if step == 1:
        return bool(st.session_state.generated_hoppings or st.session_state.manual_hoppings)
    if step == 2:
        return True
    if step == 3:
        return True
    return True


