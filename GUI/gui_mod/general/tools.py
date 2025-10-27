import streamlit as st

def geometry_not_imported_warning():
    """Warn user to import geometry before proceeding."""
    if not st.session_state.imported_geometry:
            st.error("Bitte importiere zuerst eine Geometrie!")
            if st.button("Zurück zum Import", use_container_width=True):
                st.session_state.hopping_step = 0
                st.rerun()
            return