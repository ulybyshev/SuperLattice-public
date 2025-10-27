from __future__ import annotations

from typing import Sequence

import streamlit as st

from gui_mod.hoppings.render_steps_basic import (render_step_import_geometry,render_step_edit_geometry)
from .render_steps_complex import (
    render_regular_interactions,
    render_edit_interactions,
    render_adatom_interactions,
    render_export_interactions_with_adatoms,
)


def render_interaction_controls(step_labels: Sequence[str]) -> None:
    """Minimal navigation for interaction workflow."""

    steps_sorted = sorted(step_labels.keys())
    min_step = steps_sorted[0]
    max_step = steps_sorted[-1]

    st.session_state.int_step = int(st.session_state.get('int_step', 0))
    if st.session_state.int_step < min_step:
        st.session_state.int_step = min_step
    if st.session_state.int_step > max_step:
        st.session_state.int_step = max_step

    cols = st.columns([1, 4, 1])
    with cols[0]:
        if st.session_state.int_step > min_step:
            if st.button("<-", use_container_width=True):
                st.session_state.int_step -= 1
                st.rerun()

    with cols[2]:
        if st.session_state.int_step < max_step:
            if _can_advance():
                if st.button("->", use_container_width=True):
                    st.session_state.int_step += 1
                    st.rerun()
            else:
                st.button("->", disabled=True, use_container_width=True)
    if st.session_state.int_step == 0:
        st.header("interactions Builder")
    
    st.subheader(step_labels[st.session_state.int_step])

    step = st.session_state.int_step
    if step == -1:
        render_step_edit_geometry(ALF=False)
    elif step == 0:
        render_step_import_geometry(step_labels)
    elif step == 1:
        render_regular_interactions()
    elif step == 2:
        render_edit_interactions()
    elif step == 3:
        render_adatom_interactions()
    elif step == 4:
        render_export_interactions_with_adatoms()
    else:
        st.info("Feature not implemented.")


def _can_advance() -> bool:
    step = st.session_state.int_step
    if step == 0:
        return bool(st.session_state.imported_geometry)
    if step == 1:
        return True #bool(st.session_state.generated_interactions or st.session_state.manual_interactions)
    if step == 2:
        return True
    if step == 3:
        return True
    if step == 4:
        return True
    if step >= 5:
        return False
    return True


