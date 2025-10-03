import streamlit as st
from .render_steps_basic import (
    render_step_export,
    render_step_init,
    render_step_size,
    render_step_spin,
    render_step_vectors,
)
from .render_steps_complex import (
    render_step_adatoms,
    render_step_orbitals,
    render_step_vacancies,
)


def render_controls(STEPS, ALF=False):
    """Top left control panel for the lattice workflow.
    Provides step navigation and the active step's controls.
    """
    st.header("Lattice Builder")

    # Simple horizontal navigation
    #Define a horizontal navigation layout
    cols = st.columns([1,6,1])
    with cols[0]:
        if st.session_state.step > 0 and st.button("<-"):
            st.session_state.step -= 1
            st.rerun()

    with cols[2]:
        if st.session_state.step < len(STEPS)-1  and st.button("->"):
            st.session_state.step += 1
            st.rerun()


    # Show current step name
    st.subheader(STEPS[st.session_state.step])

    # Every webpage has it's own rendering! It is important.
    # Render step-specific controls
    if st.session_state.step == 0:
        render_step_init(STEPS, ALF)
    elif st.session_state.step == 1:
        render_step_size()
    elif st.session_state.step == 2:
        render_step_vectors()
    elif st.session_state.step == 3:
        if ALF:
            render_step_orbitals()
        else:
            render_step_spin()
    elif st.session_state.step == 4:
        if ALF:
            render_step_export(ALF)
        else:
            render_step_orbitals()
    elif st.session_state.step == 5:
        render_step_adatoms()
    elif st.session_state.step == 6:
        render_step_vacancies()
    elif st.session_state.step == 7:
        render_step_export(ALF)