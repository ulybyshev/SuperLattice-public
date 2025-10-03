import streamlit as st
from gui_mod.general.save_eval import safe_eval


def render_step_orbitals():
    if 'orbitals' not in st.session_state:
        st.session_state.orbitals = []
    if not st.session_state.orbitals:
        # Initialize with orbital 0 at origin when first accessing orbitals page
        st.session_state.orbitals = [{'label': 0, 'coord': [0.0, 0.0, 0.0]}]
    if 'editing_orbital' not in st.session_state:
        st.session_state.editing_orbital = None

    st.write("Manage orbitals. At least one orbital is required for export. Orbital 0 is automatically initialized at (0,0,0). Add new orbitals with the + button; labels are auto-numbered.")

    orbital_advanced = st.checkbox("Advanced orbital editing (enable z-component)", 
                                   value=st.session_state.get('orbital_advanced', True), 
                                   key='orbital_advanced')

    with st.form("add_orbital", clear_on_submit=True):
        next_label = max([o['label'] for o in st.session_state.orbitals]) + 1 if st.session_state.orbitals else 1
        add_cols = st.columns([1, 1, 1, 1, 1])
        add_cols[0].write(f"Next label: {next_label}")
        ox_str = add_cols[1].text_input("x", value="0.0", key='orb_x')
        oy_str = add_cols[2].text_input("y", value="0.0", key='orb_y')
        oz_str = add_cols[3].text_input("z", value="0.0", disabled=not st.session_state.get('orbital_advanced', False), key='orb_z')
        submitted = add_cols[4].form_submit_button("+ Add orbital")
        if submitted:
            try:
                ox = safe_eval(ox_str)
                oy = safe_eval(oy_str)
                oz = safe_eval(oz_str) if st.session_state.get('orbital_advanced', False) else 0.0
                st.session_state.orbitals.append({'label': next_label, 'coord': [float(ox), float(oy), float(oz)]})
            except Exception as e:
                st.error(f"Invalid expression in orbital coordinates: {str(e)}")

    st.write("Current orbitals:")
    for i, orb in enumerate(st.session_state.orbitals[:]):
        if st.session_state.editing_orbital == i:
            edit_cols = st.columns([1, 1, 1, 1, 1])
            edit_cols[0].write(f"Label: {orb['label']}")
            new_x_str = edit_cols[1].text_input("x", value=str(orb['coord'][0]), key=f"edit_orb_x_{i}")
            new_y_str = edit_cols[2].text_input("y", value=str(orb['coord'][1]), key=f"edit_orb_y_{i}")
            new_z_str = edit_cols[3].text_input("z", value=str(orb['coord'][2]), disabled=not st.session_state.get('orbital_advanced', False), key=f"edit_orb_z_{i}")
            if edit_cols[4].button("Save", key=f"save_orb_{i}"):
                try:
                    new_x = safe_eval(new_x_str)
                    new_y = safe_eval(new_y_str)
                    new_z = safe_eval(new_z_str) if st.session_state.get('orbital_advanced', False) else orb['coord'][2]
                    st.session_state.orbitals[i]['coord'] = [float(new_x), float(new_y), float(new_z)]
                    st.session_state.editing_orbital = None
                    st.rerun()
                except Exception as e:
                    st.error(f"Invalid expression in orbital coordinates: {str(e)}")
            if edit_cols[4].button("Cancel", key=f"cancel_orb_{i}"):
                st.session_state.editing_orbital = None
                st.rerun()
        else:
            cols = st.columns([1, 3, 1, 1])
            cols[0].write(f"{orb['label']}")
            cols[1].write(f"({orb['coord'][0]:.6f}, {orb['coord'][1]:.6f}, {orb['coord'][2]:.6f})")
            if cols[2].button("Edit", key=f"edit_orb_{i}"):
                st.session_state.editing_orbital = i
                st.rerun()
            show_remove = len(st.session_state.orbitals) > 1
            if show_remove and cols[3].button("Remove", key=f"del_orb_{i}"):
                removed_label = st.session_state.orbitals[i]['label']
                del st.session_state.orbitals[i]
                # Renumber labels after deletion to keep them sequential starting from 0
                for j in range(i, len(st.session_state.orbitals)):
                    st.session_state.orbitals[j]['label'] = j
                # Handle associated vacancies if 'vacancies' exists in session_state
                if 'vacancies' in st.session_state:
                    st.session_state.vacancies = [v for v in st.session_state.vacancies if v['orbital_idx'] != removed_label]
                    for v in st.session_state.vacancies:
                        if v['orbital_idx'] > removed_label:
                            v['orbital_idx'] -= 1
                st.session_state.editing_orbital = None
                st.rerun()


def render_step_adatoms():
    if 'adatoms' not in st.session_state:
        st.session_state.adatoms = {}
    elif isinstance(st.session_state.adatoms, list):
        # Migrate old list format to dict
        new_adatoms = {}
        for ad in st.session_state.adatoms:
            cell = tuple(ad['unit_cell'])
            group = new_adatoms.setdefault(cell, [])
            ad['label'] = len(group)  # Renumber per cell
            group.append(ad)
        st.session_state.adatoms = new_adatoms

    if 'editing_adatom' not in st.session_state:
        st.session_state.editing_adatom = None

    st.write("Add adatoms to specific unit cells (x,y,z in unit cell vectors).")
    adatoms_advanced = st.checkbox("Advanced adatom editing (enable z-component)", 
                                    value=st.session_state.get('adatoms_advanced', False),
                                    key='adatoms_advanced')

    # Add adatom form
    with st.form("add_adatom", clear_on_submit=True):
        add_cols = st.columns([1, 1, 1, 1, 1, 1])
        cell_x = add_cols[0].number_input("unit cell x", min_value=0, value=0, step=1)
        cell_y = add_cols[1].number_input("unit cell y", min_value=0, value=0, step=1)
        cell = (int(cell_x), int(cell_y))
        group = st.session_state.adatoms.get(cell, [])
        next_label = len(group)
        add_cols[2].write(f"Next index: {next_label}")
        x_str = add_cols[3].text_input("x", value="0.0")
        y_str = add_cols[4].text_input("y", value="0.0")
        z_str = add_cols[5].text_input("z", value="1.0", disabled=not st.session_state.get('adatoms_advanced', False))
        if add_cols[0].form_submit_button("Add adatom"):
            try:
                x = safe_eval(x_str)
                y = safe_eval(y_str)
                z = safe_eval(z_str) if st.session_state.get('adatoms_advanced', False) else 1.0
                new_ad = {'label': next_label, 'coord': [float(x), float(y), float(z)]}
                st.session_state.adatoms.setdefault(cell, []).append(new_ad)
            except Exception as e:
                st.error(f"Invalid expression in adatom coordinates: {str(e)}")

    # List adatoms
    if st.session_state.adatoms:
        st.write("Current adatoms:")
        # Flatten for enumeration, but track cell and index within group
        flat_list = []
        for cell, group in sorted(st.session_state.adatoms.items()):
            for idx_in_group, ad in enumerate(group):
                flat_list.append((cell, idx_in_group, ad))

        for flat_i, (cell, i, ad) in enumerate(flat_list):
            if st.session_state.editing_adatom == flat_i:
                edit_cols = st.columns([1, 1, 1, 1, 1, 1])
                edit_cols[0].write(f"Label (auto): {ad['label']}")
                new_cell_x = edit_cols[1].number_input("cell x", value=cell[0], min_value=0, step=1, key=f"edit_ad_cellx_{flat_i}")
                new_cell_y = edit_cols[2].number_input("cell y", value=cell[1], min_value=0, step=1, key=f"edit_ad_celly_{flat_i}")
                new_x_str = edit_cols[3].text_input("x", value=str(ad['coord'][0]), key=f"edit_ad_x_{flat_i}")
                new_y_str = edit_cols[4].text_input("y", value=str(ad['coord'][1]), key=f"edit_ad_y_{flat_i}")
                new_z_str = edit_cols[5].text_input("z", value=str(ad['coord'][2]), disabled=not st.session_state.get('adatoms_advanced', False), key=f"edit_ad_z_{flat_i}")
                c_save, c_cancel = st.columns([1, 1])
                if c_save.button("Save", key=f"save_ad_{flat_i}"):
                    try:
                        new_cell = (int(new_cell_x), int(new_cell_y))
                        new_x = safe_eval(new_x_str)
                        new_y = safe_eval(new_y_str)
                        new_z = safe_eval(new_z_str) if st.session_state.get('adatoms_advanced', False) else ad['coord'][2]
                        new_coord = [float(new_x), float(new_y), float(new_z)]
                        
                        if new_cell == cell:
                            # Same cell: update in place
                            st.session_state.adatoms[cell][i]['coord'] = new_coord
                        else:
                            # Different cell: remove from old, add to new
                            del st.session_state.adatoms[cell][i]
                            if not st.session_state.adatoms[cell]:
                                del st.session_state.adatoms[cell]
                            else:
                                # Renumber old group
                                for j in range(i, len(st.session_state.adatoms[cell])):
                                    st.session_state.adatoms[cell][j]['label'] = j
                            # Add to new cell
                            new_group = st.session_state.adatoms.setdefault(new_cell, [])
                            new_label = len(new_group)
                            new_ad = {'label': new_label, 'coord': new_coord}
                            new_group.append(new_ad)
                        st.session_state.editing_adatom = None
                        st.rerun()
                    except Exception as e:
                        st.error(f"Invalid expression in adatom coordinates: {str(e)}")
                if c_cancel.button("Cancel", key=f"cancel_ad_{flat_i}"):
                    st.session_state.editing_adatom = None
                    st.rerun()
            else:
                c1, c2, c3 = st.columns([4, 1, 1])
                c1.write(f"#{ad['label']} @ {list(cell)}: ({ad['coord'][0]:.3f}, {ad['coord'][1]:.3f}, {ad['coord'][2]:.3f})")
                if c2.button("Edit", key=f"edit_ad_{flat_i}"):
                    st.session_state.editing_adatom = flat_i
                    st.rerun()
                if c3.button("Remove", key=f"del_ad_{flat_i}"):
                    del st.session_state.adatoms[cell][i]
                    if not st.session_state.adatoms[cell]:
                        del st.session_state.adatoms[cell]
                    else:
                        # Renumber remaining
                        for j in range(i, len(st.session_state.adatoms[cell])):
                            st.session_state.adatoms[cell][j]['label'] = j
                    st.session_state.editing_adatom = None
                    st.rerun()


def render_step_vacancies():
    if 'vacancies' not in st.session_state:
        st.session_state.vacancies = []
    if 'editing_vacancy' not in st.session_state:
        st.session_state.editing_vacancy = None

    st.write("Define vacancies by choosing an orbital and the unit cell")
    if not st.session_state.orbitals:
        st.info("Define orbitals first")
        return

    options = [o['label'] for o in st.session_state.orbitals]
    orb = st.selectbox("orbital", options=options, key='vac_orb')
    cx = st.number_input("unit cell x", min_value=0, value=0, step=1, key='vac_cx')
    cy = st.number_input("unit cell y", min_value=0, value=0, step=1, key='vac_cy')
    # Check for duplicate
    is_duplicate = any(
        v['orbital_idx'] == orb and
        v['unit_cell'] == [cx, cy]
        for v in st.session_state.vacancies
    )
    if st.button("Add vacancy", disabled=is_duplicate):
        st.session_state.vacancies.append({'orbital_idx': int(orb), 'unit_cell': [int(cx), int(cy)]})
        # Reset inputs to defaults
        del st.session_state['vac_orb']
        del st.session_state['vac_cx']
        del st.session_state['vac_cy']
        st.rerun()

    if st.session_state.vacancies:
        st.write("Current vacancies:")
        for i, v in enumerate(st.session_state.vacancies):
            if st.session_state.editing_vacancy == i:
                edit_cols = st.columns([1, 1, 1, 1])
                options = [o['label'] for o in st.session_state.orbitals]
                new_orb = st.selectbox("orbital", options=options, index=options.index(v['orbital_idx']) if v['orbital_idx'] in options else 0, key=f"edit_vac_orb_{i}")
                new_cell_x = edit_cols[1].number_input("cell x", min_value=0, value=v['unit_cell'][0], step=1, key=f"edit_vac_cellx_{i}")
                new_cell_y = edit_cols[2].number_input("cell y", min_value=0, value=v['unit_cell'][1], step=1, key=f"edit_vac_celly_{i}")
                if edit_cols[3].button("Save", key=f"save_vac_{i}"):
                    st.session_state.vacancies[i] = {
                        'orbital_idx': int(new_orb),
                        'unit_cell': [int(new_cell_x), int(new_cell_y)]
                    }
                    st.session_state.editing_vacancy = None
                    st.rerun()
                if edit_cols[3].button("Cancel", key=f"cancel_vac_{i}"):
                    st.session_state.editing_vacancy = None
                    st.rerun()
            else:
                c1, c2, c3 = st.columns([4, 1, 1])
                c1.write(f"Orbital {v['orbital_idx']} @ {v['unit_cell']}")
                if c2.button("Edit", key=f"edit_vac_{i}"):
                    st.session_state.editing_vacancy = i
                    st.rerun()
                if c3.button("Remove", key=f"del_vac_{i}"):
                    del st.session_state.vacancies[i]
                    st.session_state.editing_vacancy = None
                    st.rerun()