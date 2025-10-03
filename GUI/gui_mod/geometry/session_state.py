import streamlit as st
import numpy as np


def initialize_session_state(STEPS):
    """Initialize session state with sane defaults.
    Stores init session state variables if not already present.
    """
    defaults = {
        'step': 0,
        'L1': 4,
        'L2': 4,
        'unit_vectors': [np.array([1.0, 0.0, 0.0]), np.array([0.0, 1.0, 0.0]), np.array([0.0, 0.0, 1.0])],
        'orbitals': [],
        'adatoms': {},
        'vacancies': [],
        'advanced_edit': False,
        'spin_N': 2,
        'editing_orbital': None,
        'editing_adatom': None,
        'editing_vacancy': None,
        'orbital_advanced': False,
        'adatoms_advanced': False,
        'label': True,
        '3d_view': False,
        'touched_steps': {i: False for i in range(len(STEPS))},
        'imported_geometry': False,
    }
    #initialize session state default variables
    for k, v in defaults.items():
        if k not in st.session_state:
            st.session_state[k] = v