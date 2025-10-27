#TODO: implement for alf
#TODO: SU(2) Symmetry benutzen bzw. mehr erlauben! Also auch z.B. spin orbit coupling ==> For that also spin flip hoppings!
#-----KNOWN-ISSUES-----


# --- IGNORE ---

"""Streamlit entrypoint for the minimal hopping workflow."""

import streamlit as st

from gui_mod.geometry.session_state import initialize_session_state as init_geometry
from gui_mod.hoppings.hoppings_session import initialize_hopping_session_state as init_hoppings
from gui_mod.hoppings.hoppings_steps import render_hopping_controls


STEPS = {
    -1: "Edit geometry",
    0: "Import geometry",
    1: "Generating repeating hoppings",
    2: "Adjust hopping strength of repeating Hoppings",
    3: "Chemical potential",
    4: "General hopping",
    5: "Export",
}


def main() -> None:
    st.set_page_config(page_title="", layout="wide")
    init_geometry(STEPS)
    init_hoppings(STEPS)
    render_hopping_controls(STEPS)


if __name__ == "__main__":
    main()
