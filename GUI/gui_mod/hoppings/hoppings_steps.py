from __future__ import annotations

from typing import Sequence

import streamlit as st

from .render_steps_basic import (render_step_import_geometry,
                                   render_step_edit_geometry)
from .render_steps_complex import (
    render_regular_hoppings,
    render_edit_hoppings,
    render_chemical_potential,
    render_adatom_hoppings,
    render_general_hopping,
    render_export_hoppings_with_adatoms,
)


def render_hopping_controls(step_labels: Sequence[str]) -> None:
    """Minimal navigation for hopping workflow."""

    steps_sorted = sorted(step_labels.keys())
    min_step = steps_sorted[0]
    max_step = steps_sorted[-1]

    st.session_state.hopping_step = int(st.session_state.get('hopping_step', 0))
    if st.session_state.hopping_step < min_step:
        st.session_state.hopping_step = min_step
    if st.session_state.hopping_step > max_step:
        st.session_state.hopping_step = max_step

    cols = st.columns([1, 4, 1])
    with cols[0]:
        if st.session_state.hopping_step > min_step:
            if st.button("<-", use_container_width=True):
                st.session_state.hopping_step -= 1
                st.rerun()

    with cols[2]:
        if st.session_state.hopping_step < max_step:
            if _can_advance():
                if st.button("->", use_container_width=True):
                    st.session_state.hopping_step += 1
                    st.rerun()
            else:
                st.button("->", disabled=True, use_container_width=True)
    if st.session_state.hopping_step == 0:
        st.header("Hoppings Builder")
    
    st.subheader(step_labels[st.session_state.hopping_step])

    step = st.session_state.hopping_step
    if step == -1:
        render_step_edit_geometry(ALF=False)
    elif step == 0:
        render_step_import_geometry(step_labels)
    elif step == 1:
        render_regular_hoppings()
    elif step == 2:
        render_edit_hoppings()
    elif step == 3:
        render_chemical_potential()
    # elif step == 4:
    #     render_adatom_hoppings()
    elif step == 4:
        render_general_hopping()
    elif step == 5:
        render_export_hoppings_with_adatoms()
    else:
        st.info("Feature not implemented.")


def _can_advance() -> bool:
    step = st.session_state.hopping_step
    if step == 0:
        return bool(st.session_state.imported_geometry)
    if step == 1:
        return True #bool(st.session_state.generated_hoppings or st.session_state.manual_hoppings)
    if step == 2:
        return True
    if step == 3:
        return True
    if step == 4:
        return True
    if step == 5:
        return True
    if step >= 6:
        return False
    return True


