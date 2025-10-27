from collections.abc import Sequence

import streamlit as st


def initialize_hopping_session_state(step_labels: Sequence[str]) -> None:
    """Seed all hopping-related session defaults for the minimal workflow."""

    defaults = {
        'hopping_step': 0,
        'radius': 0.5,
        'max_radius': 1.0,
        'radius_snapshot': 0.5,
        'per_orbital_radius': {},
        'max_radius_by_orbital': {},
        'radius_preview_mu': None,
        'spin_mode': 'su2',  # 'su2' or 'spin_flip'
        'default_real': 1.0,
        'default_imag': 0.0,
        'global_strength_real': 1.0,
        'global_strength_imag': 0.0,
        'generated_hoppings': [],
        'manual_hoppings': [],
        'all_displacements': [],
        'all_orbital_displacements': [],
        'orbital_displacement_lookup': {},
        'geometry_signature': None,
        'manual_counter': 0,
        'selected_hopping_key': None,
        'strength_filter_mu1': [],
        'strength_filter_mu2': [],
        'strength_filter_only_override': False,
        'use_chemical_potentials': False,
        'chemical_potentials': {},
        'touched_hopping_steps': {index: False for index in range(len(step_labels))},
        'ORBITAL_IDX':  0,
        'NXT_HOPP_INDEX':  0,
        'HOPPINGS':  [],
        'NN_LVL':  0,
        'show_circle':  False,
        'SU2': True,
        'duplicate_idx': [],
        'duplicate_hoppings': [],
        'PBC': "Open",
        'BC_BOOL': False,
        'EDITING_MODE': False,
        'EDIT_CHEMICAL_POTENTIAL': False,
    }

    for key, value in defaults.items():
        if key not in st.session_state:
            st.session_state[key] = value
