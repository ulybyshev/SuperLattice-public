#TODO: implement for alf
#TODO: SU(2) Symmetry benutzen bzw. mehr erlauben! Also auch z.B. spin orbit coupling ==> For that also spin flip hoppings!
#-----KNOWN-ISSUES-----


# --- IGNORE ---

"""Streamlit entrypoint for the minimal hopping workflow."""

import streamlit as st

from gui_mod.geometry.session_state import initialize_session_state as init_geometry
from gui_mod.interactions.session import init_interactions
from gui_mod.interactions.navigation import render_interaction_controls


STEPS = {
    -1: "Edit geometry",
    0: "Import geometry",
    1: "Generating repeating interactions",
    2: "Adjust interaction strength of repeating interactions",
    3: "Generate adatom interactions",
    4: "Export",
}


def main() -> None:
    st.set_page_config(page_title="", layout="wide")
    init_geometry(STEPS)
    init_interactions(STEPS)
    render_interaction_controls(STEPS)


if __name__ == "__main__":
    main()
