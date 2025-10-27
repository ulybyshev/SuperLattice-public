from __future__ import annotations

import hashlib

import streamlit as st

from gui_mod.geometry.import_export_geometry import import_geometry_file, export_geometry_file
from gui_mod.geometry.session_state import initialize_session_state as init_geometry
from gui_mod.hoppings.hoppings_session import initialize_hopping_session_state as init_hoppings
from gui_mod.geometry.plt_current_state import plot_current_state
from gui_mod.general.save_eval import safe_eval

def render_plot():
    c1, c2 = st.columns([1, 1])
    with c1:
        st.session_state.label = st.checkbox("Show labels (disable for large lattices)", value=st.session_state.get('label', True))
    with c2:
        # use dict-style access because the key starts with a digit
        st.session_state['3d_view'] = st.checkbox("3D view", value=st.session_state.get('3d_view', False))
    fig = plot_current_state()
    st.pyplot(fig)


def render_step_import_geometry(step_labels) -> None:
    """Minimal geometry import front-end."""

    def handle_file_upload():
        uploaded = st.file_uploader("Choose a geometry file", key="geometry_uploader")
        if uploaded is not None:
            file_bytes = uploaded.getvalue()
            try:
                file_content = file_bytes.decode('utf-8')
            except UnicodeDecodeError:
                st.error("Die Datei konnte nicht als UTF-8 gelesen werden.")
                return None, None
            else:
                return file_content, uploaded.name
        return None, None

    def check_and_import_geometry(file_content, file_name):
        if file_content:
            token = hashlib.sha256(file_content.encode('utf-8')).hexdigest()
            already_loaded = (
                st.session_state.get('imported_geometry')
                and st.session_state.get('geometry_file_token') == token
            )
            if not already_loaded:
                if import_geometry_file(file_content, ALF=False):
                    st.session_state.file_name = file_name
                    st.session_state.geometry_file_token = token
                    st.session_state.imported_geometry = True
                    _reset_minimal_hopping_state()
                    st.rerun()

    def display_imported_status():
        if st.session_state.imported_geometry:
            st.success(f"Geometrie importiert: **{st.session_state.file_name}**")
            if st.button("Geometrie entfernen", use_container_width=True):
                st.session_state.imported_geometry = False
                st.session_state.geometry_signature = None
                st.session_state.file_name = None
                st.session_state.clear()
                init_geometry(step_labels)
                init_hoppings(step_labels)
                st.rerun()
            st.write("---")
            st.write("**Export current geometry**")
            content = export_geometry_file(ALF=False)
            st.download_button(
                "Download geometry.txt",
                data=content,
                file_name="geometry.txt",
                mime="text/plain",
                use_container_width=True
            )
            st.write("---")
            st.write("**Import hoppings**")
            hopping_file = st.file_uploader("Choose a hopping file", key="hopping_uploader", type=['txt'])
            if hopping_file is not None:
                hopping_bytes = hopping_file.getvalue()
                try:
                    hopping_content = hopping_bytes.decode('utf-8')
                    from gui_mod.hoppings.render_steps_complex import import_hoppings_file
                    if import_hoppings_file(hopping_content):
                        st.success(f"Hoppings imported from **{hopping_file.name}**")
                        st.rerun()
                    else:
                        st.error("Failed to import hoppings file.")
                except UnicodeDecodeError:
                    st.error("The file could not be read as UTF-8.")
                except Exception as e:
                    st.error(f"Error importing hoppings: {str(e)}")
            st.write("---")
            st.write("Do you want to edit the geometry before proceeding to hoppings?")
            if st.button("Proceed to Edit"):
                st.session_state.hopping_step = -1
                st.rerun()
        else:
            st.info("Bitte lade zuerst eine Geometrie-Datei hoch.")


    col1, col2 = st.columns([1, 1])
    with col1:
        file_content, file_name = handle_file_upload()
        check_and_import_geometry(file_content, file_name)
        display_imported_status()
    with col2:
        render_plot()

def render_step_edit_geometry(ALF: bool) -> None:
    """Step 1: adjust geometry settings."""

    def check_imported_geometry():
        if not st.session_state.imported_geometry:
            st.error("Please import a geometry file first!")
            if st.button("Back to Import"):
                st.session_state.hopping_step = 0
                st.rerun()
            return False
        return True

    def format_float(value) -> str:
        try:
            return f"{float(value):.17f}"
        except (TypeError, ValueError):
            return str(value)

    def edit_lattice_size():
        st.subheader("Lattice Size")
        st.session_state.L1 = st.number_input("L1", min_value=1, max_value=100, value=st.session_state.L1, key="edit_L1")
        st.session_state.L2 = st.number_input("L2", min_value=1, max_value=100, value=st.session_state.L2, key="edit_L2")

    def edit_spin_n():
        if not ALF:
            st.subheader("Spin Symmetry")
            st.session_state.spin_N = st.number_input(
                "Spin N (SU(N))",
                min_value=2,
                max_value=4,
                value=st.session_state.get('spin_N', 2),
                key="edit_spin",
                disabled=True
            )

    def edit_unit_vectors():
        st.subheader("Unit Vectors")
        for i in range(3):
            vec = st.session_state.unit_vectors[i]
            col_x, col_y, col_z = st.columns([1, 1, 1])
            with col_x:
                x_str = st.text_input(
                    f"a{i+1}_x",
                    value=format_float(vec[0]),
                    key=f"edit_vec_{i}_x",
                )
                vec[0] = safe_eval(x_str)
            with col_y:
                y_str = st.text_input(
                    f"a{i+1}_y",
                    value=format_float(vec[1]),
                    key=f"edit_vec_{i}_y",
                )
                vec[1] = safe_eval(y_str)
            with col_z:
                z_str = st.text_input(
                    f"a{i+1}_z",
                    value=format_float(vec[2]),
                    key=f"edit_vec_{i}_z",
                )
                vec[2] = safe_eval(z_str)

    def edit_orbitals():
        st.subheader("Orbitals")
        for idx, orb in enumerate(st.session_state.orbitals):
            col_label, col_x, col_y, col_z, col_del = st.columns([1, 1, 1, 1, 1])
            with col_label:
                orb['label'] = st.number_input("Label", value=orb['label'], key=f"orb_label_{idx}")
            with col_x:
                x_str = st.text_input(
                    "X",
                    value=format_float(orb['coord'][0]),
                    key=f"orb_x_{idx}",
                )
                orb['coord'][0] = safe_eval(x_str)
            with col_y:
                y_str = st.text_input(
                    "Y",
                    value=format_float(orb['coord'][1]),
                    key=f"orb_y_{idx}",
                )
                orb['coord'][1] = safe_eval(y_str)
            with col_z:
                z_str = st.text_input(
                    "Z",
                    value=format_float(orb['coord'][2]),
                    key=f"orb_z_{idx}"
                )
                orb['coord'][2] = safe_eval(z_str)
                
            with col_del:
                if st.button("Remove", key=f"del_orb_{idx}"):
                    st.session_state.orbitals.pop(idx)
                    st.rerun()

        if st.button("+ Add Orbital", use_container_width=True):
            new_label = max([orb['label'] for orb in st.session_state.orbitals], default=-1) + 1
            st.session_state.orbitals.append({'label': new_label, 'coord': [0.0, 0.0, 0.0]})
            st.rerun()

    def edit_adatoms():
        st.subheader("Adatoms")
        adatoms = st.session_state.adatoms

        if adatoms:
            for cell_idx, (cell, group) in enumerate(sorted(adatoms.items())):
                cell_x, cell_y = cell
                cell_container = st.container()
                with cell_container:
                    header_col, remove_col = st.columns([3, 1])
                    with header_col:
                        st.markdown(f"**Unit cell ({cell_x}, {cell_y})**")
                    with remove_col:
                        if st.button(
                            "Remove cell",
                            key=f"remove_adatom_cell_{cell_x}_{cell_y}",
                        ):
                            adatoms.pop(cell)
                            st.rerun()

                    for idx, adatom in enumerate(group):
                        col_label, col_x, col_y, col_z, col_del = st.columns([1, 1, 1, 1, 1])
                        with col_label:
                            adatom['label'] = int(
                                st.number_input(
                                    "Label",
                                    value=int(adatom.get('label', 0)),
                                    step=1,
                                    key=f"adatom_label_{cell_x}_{cell_y}_{idx}"
                                )
                            )
                        with col_x:
                            x_str = st.text_input(
                                "X",
                                value=format_float(adatom['coord'][0]),
                                key=f"adatom_x_{cell_x}_{cell_y}_{idx}"
                            )
                            adatom['coord'][0] = safe_eval(x_str)
                        with col_y:
                            y_str = st.text_input(
                                "Y",
                                value=format_float(adatom['coord'][1]),
                                key=f"adatom_y_{cell_x}_{cell_y}_{idx}"
                            )
                            adatom['coord'][1] = safe_eval(y_str)
                        with col_z:
                            z_str = st.text_input(
                                "Z",
                                value=format_float(adatom['coord'][2]),
                                key=f"adatom_z_{cell_x}_{cell_y}_{idx}"
                            )
                            adatom['coord'][2] = safe_eval(z_str)
                        with col_del:
                            if st.button(
                                "Remove",
                                key=f"remove_adatom_{cell_x}_{cell_y}_{idx}"
                            ):
                                group.pop(idx)
                                if not group:
                                    adatoms.pop(cell, None)
                                st.rerun()
        else:
            st.info("No adatoms defined yet.")

        with st.form("add_adatom_form"):
            st.markdown("**Add new adatom**")
            col_cell_x, col_cell_y = st.columns(2)
            with col_cell_x:
                new_cell_x = st.number_input("Cell X", value=0, step=1, key="new_adatom_cell_x")
            with col_cell_y:
                new_cell_y = st.number_input("Cell Y", value=0, step=1, key="new_adatom_cell_y")

            col_label, col_x, col_y, col_z = st.columns(4)
            with col_label:
                new_label = st.number_input("Label", value=0, step=1, key="new_adatom_label")
            with col_x:
                new_x_str = st.text_input("X", value=format_float(0.0), key="new_adatom_x")
            with col_y:
                new_y_str = st.text_input("Y", value=format_float(0.0), key="new_adatom_y")
            with col_z:
                new_z_str = st.text_input("Z", value=format_float(0.0), key="new_adatom_z")

            if st.form_submit_button("Add Adatom"):
                cell = (int(new_cell_x), int(new_cell_y))
                adatoms.setdefault(cell, []).append(
                    {
                        'label': int(new_label),
                        'coord': [
                            safe_eval(new_x_str),
                            safe_eval(new_y_str),
                            safe_eval(new_z_str),
                        ],
                    }
                )
                st.rerun()

    def edit_vacancies():
        st.subheader("Vacancies")
        vacancies = st.session_state.vacancies

        if vacancies:
            for idx, vacancy in enumerate(vacancies):
                col_label, col_cell_x, col_cell_y, col_orb, col_del = st.columns([1, 1, 1, 1, 1])
                with col_label:
                    vacancy['label'] = int(
                        st.number_input(
                            "ID",
                            value=int(vacancy.get('label', idx)),
                            step=1,
                            key=f"vacancy_label_{idx}"
                        )
                    )
                with col_cell_x:
                    vacancy['unit_cell'][0] = int(
                        st.number_input(
                            "Cell X",
                            value=int(vacancy['unit_cell'][0]),
                            step=1,
                            key=f"vacancy_cell_x_{idx}"
                        )
                    )
                with col_cell_y:
                    vacancy['unit_cell'][1] = int(
                        st.number_input(
                            "Cell Y",
                            value=int(vacancy['unit_cell'][1]),
                            step=1,
                            key=f"vacancy_cell_y_{idx}"
                        )
                    )
                with col_orb:
                    vacancy['orbital_idx'] = int(
                        st.number_input(
                            "Orbital",
                            value=int(vacancy['orbital_idx']),
                            step=1,
                            key=f"vacancy_orb_{idx}"
                        )
                    )
                with col_del:
                    if st.button("Remove", key=f"remove_vacancy_{idx}"):
                        vacancies.pop(idx)
                        st.rerun()
        else:
            st.info("No vacancies defined yet.")

        with st.form("add_vacancy_form"):
            st.markdown("**Add new vacancy**")
            col_cell_x, col_cell_y, col_orb = st.columns(3)
            with col_cell_x:
                vac_cell_x = st.number_input("Cell X", value=0, step=1, key="new_vacancy_cell_x")
            with col_cell_y:
                vac_cell_y = st.number_input("Cell Y", value=0, step=1, key="new_vacancy_cell_y")
            with col_orb:
                vac_orbital = st.number_input("Orbital", value=0, step=1, key="new_vacancy_orb")

            if st.form_submit_button("Add Vacancy"):
                vacancies.append(
                    {
                        'label': len(vacancies),
                        'unit_cell': [int(vac_cell_x), int(vac_cell_y)],
                        'orbital_idx': int(vac_orbital),
                    }
                )
                st.rerun()

    def render_navigation_buttons():
        st.write("---")
        st.write("**Export modified geometry**")
        content = export_geometry_file(ALF=False)
        st.download_button(
            "Download geometry.txt",
            data=content,
            file_name="geometry.txt",
            mime="text/plain",
            use_container_width=True
        )
        st.write("---")
        col1, col2 = st.columns([1, 1])
        with col1:
            if st.button("Back to Import"):
                st.session_state.hopping_step = 0
                st.rerun()
        with col2:
            if st.button("Proceed to Hopping Setup"):
                st.session_state.hopping_step = 1
                st.rerun()

    column_1, column_2 = st.columns([1, 1])
    with column_1:
        st.write("Modify geometry parameters before defining hoppings.")

        if not check_imported_geometry():
            return

        st.write("---")

        st.session_state.setdefault('adatoms', {})
        st.session_state.setdefault('vacancies', [])

        lattice_tab, vectors_tab, orbitals_tab, adatoms_tab, vacancies_tab = st.tabs(
            ["Lattice", "Unit vectors", "Orbitals", "Adatoms", "Vacancies"]
        )

        with lattice_tab:
            edit_lattice_size()
            edit_spin_n()

        with vectors_tab:
            edit_unit_vectors()

        with orbitals_tab:
            edit_orbitals()

        with adatoms_tab:
            edit_adatoms()

        with vacancies_tab:
            edit_vacancies()

        render_navigation_buttons()

    with column_2:
        render_plot()

def _reset_minimal_hopping_state() -> None:
    """Reset cached hopping data once the geometry changes."""

    st.session_state.generated_hoppings = []
    st.session_state.manual_hoppings = []
    st.session_state.all_displacements = []
    st.session_state.all_orbital_displacements = []
    st.session_state.orbital_displacement_lookup = {}
    st.session_state.radius = 0.5
    st.session_state.radius_snapshot = 0.5
    st.session_state.per_orbital_radius = {}
    st.session_state.max_radius_by_orbital = {}
    st.session_state.radius_preview_mu = None
    st.session_state.pop('radius_preview_select', None)
    st.session_state.max_radius = 1.0
    st.session_state.spin_mode = 'su2'
    st.session_state.default_real = 1.0
    st.session_state.default_imag = 0.0
    st.session_state.global_strength_real = 1.0
    st.session_state.global_strength_imag = 0.0
    st.session_state.strength_filter_mu1 = []
    st.session_state.strength_filter_mu2 = []
    st.session_state.strength_filter_only_override = False
    st.session_state.manual_counter = 0
    st.session_state.selected_hopping_key = None
    st.session_state.use_chemical_potentials = False
    st.session_state.chemical_potentials = {}