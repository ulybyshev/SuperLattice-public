"""
Streamlit app for defining unit cells and visualizing lattice sites.
Clean step-by-step interface with a compact control panel and plot below.
"""

import streamlit as st
from gui_mod.geometry.plt_current_state import plot_current_state
from gui_mod.geometry.session_state import initialize_session_state
from gui_mod.geometry.navigation import render_controls


#TODO: There should be plot settings under advanced settings button.
#TODO: ADD option to change style
#TODO: ADD option to export fig as .pdf
#TODO: Todos abarbeiten!
#TODO: Implement Touched steps,
#TODO: reruns an den richtigen stellen platzieren
#TODO: Wenn ich orbitale remove, sollten die vacancies auch mit entfernt werden.

ALF = False

# Steps shown in the UI (kept for navigation)
if not ALF:
    STEPS = {
        0: "Initialize",
        1: "Lattice size", 
        2: "Unit vectors",
        3: "Spin",
        4: "Orbitals",
        5: "Ad-atoms",
        6: "Vacancies",
        7: "Export"
    }
else:
    STEPS = {
        0: "Initialize",
        1: "Lattice size",
        2: "Unit vectors", 
        3: "Orbitals",
        4: "Export"
    }


def main():
    st.set_page_config(page_title="Lattice Builder", layout="wide")
    initialize_session_state(STEPS)
    
    # Use two-column layout: controls on left, plot on right
    col1, col2 = st.columns([1, 2])
    
    # Left column: controls
    with col1:
        render_controls(STEPS, ALF)
    
    # Right column: plot
    with col2:
        st.markdown("### Lattice Preview")
        # capture previous states so we can detect changes after rendering the checkboxes
        prev_label = st.session_state.get('label', True)
        prev_3d = st.session_state.get('3d_view', False)

        # small control row: labels and 3D toggle
        c1, c2 = st.columns([1, 1])
        with c1:
            st.session_state.label = st.checkbox("Show labels (disable for large lattices)", value=st.session_state.get('label', True))
        with c2:
            # use dict-style access because the key starts with a digit
            st.session_state['3d_view'] = st.checkbox("3D view", value=st.session_state.get('3d_view', False))

        fig = plot_current_state()
        st.pyplot(fig)

        # trigger a rerun if either control changed so the plot updates immediately
        if st.session_state.label != prev_label or st.session_state.get('3d_view', False) != prev_3d:
            st.rerun()


if __name__ == '__main__':
    main()