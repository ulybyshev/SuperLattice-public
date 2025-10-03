import streamlit as st
import numpy as np
from .import_export_geometry import import_geometry_file, export_geometry_file
from gui_mod.general.save_eval import safe_eval
from gui_mod.geometry.session_state import initialize_session_state as init_geometry



def render_step_init(STEPS, ALF=False):
    """Step 0: Choose to start new lattice or load existing one"""
    st.write("Welcome to the Lattice Builder!")
    
    col1, col2 = st.columns(2)
    
    with col1:
        if st.button("Start New Lattice", use_container_width=True):
            # Reset to defaults
            st.session_state.clear()
            init_geometry(STEPS)
            st.session_state.step = 1
            st.rerun()
    
    with col2:
        st.write("**Load geometry file:**")
        uploaded_file = st.file_uploader("Choose a geometry file")
        if uploaded_file is not None:
            file_content = uploaded_file.read().decode('utf-8')
            if import_geometry_file(file_content, ALF):
                st.success("File imported successfully!")
                st.session_state.step = 1
                st.rerun()


def render_step_size():
    col1, col2 = st.columns(2)
    with col1:
        st.session_state.L1 = st.number_input("Number of unit cells (X)", min_value=1, max_value=100, value=st.session_state.L1, step=1, key="L1_input")
    with col2:
        st.session_state.L2 = st.number_input("Number of unit cells (Y)", min_value=1, max_value=100, value=st.session_state.L2, step=1, key="L2_input")
        

def render_step_spin():
    st.write("Select spin symmetry SU(N)")
    if 'spin_N' not in st.session_state:
        st.session_state.spin_N = 2
    st.number_input("N (for SU(N))", min_value=1, step=1, value=2, disabled=True, key='spin_N')
    st.info(f"Current selection: SU({st.session_state.spin_N})")


def render_step_vectors():
    st.write("Define unit cell vectors (components). By default z of a1/a2 is locked to 0 and a3 is [0,0,1].\\nEnable 'Advanced Editing' to edit those z components.")
    advanced = st.checkbox("Advanced editing of lattice vectors", value=st.session_state.advanced_edit)
    st.session_state.advanced_edit = advanced

    # a1
    st.markdown("**a1**")
    c1, c2, c3 = st.columns(3)
    with c1:
        ax_str = st.text_input("a1_x", value=str(st.session_state.unit_vectors[0][0]), key="a1x_input")
        ax = safe_eval(ax_str)
    with c2:
        ay_str = st.text_input("a1_y", value=str(st.session_state.unit_vectors[0][1]), key="a1y_input")
        ay = safe_eval(ay_str)
    with c3:
        if advanced:
            az_str = st.text_input("a1_z", value=str(st.session_state.unit_vectors[0][2]), key="a1z_input")
            az = safe_eval(az_str)
        else:
            st.text_input("a1_z", value="0.0", disabled=True, key="a1z_disabled")
            az = 0.0

    # a2
    st.markdown("**a2**")
    c1, c2, c3 = st.columns(3)
    with c1:
        bx_str = st.text_input("a2_x", value=str(st.session_state.unit_vectors[1][0]), key="a2x_input")
        bx = safe_eval(bx_str)
    with c2:
        by_str = st.text_input("a2_y", value=str(st.session_state.unit_vectors[1][1]), key="a2y_input")
        by = safe_eval(by_str)
    with c3:
        if advanced:
            bz_str = st.text_input("a2_z", value=str(st.session_state.unit_vectors[1][2]), key="a2z_input")
            bz = safe_eval(bz_str)
        else:
            st.text_input("a2_z", value="0.0", disabled=True, key="a2z_disabled")
            bz = 0.0

    # a3
    st.markdown("**a3**")
    c1, c2, c3 = st.columns(3)
    with c1:
        cx_str = st.text_input("a3_x", value=str(st.session_state.unit_vectors[2][0]), key="a3x_input")
        cx = safe_eval(cx_str)
    with c2:
        cy_str = st.text_input("a3_y", value=str(st.session_state.unit_vectors[2][1]), key="a3y_input")
        cy = safe_eval(cy_str)
    with c3:
        cz_str = st.text_input("a3_z", value=str(st.session_state.unit_vectors[2][2]), key="a3z_input")
        cz = safe_eval(cz_str)

    # Update session state
    st.session_state.unit_vectors[0] = np.array([ax, ay, az])
    st.session_state.unit_vectors[1] = np.array([bx, by, bz])
    st.session_state.unit_vectors[2] = np.array([cx, cy, cz])


def render_step_export(ALF=False):
    st.write("Export geometry file")
    st.write(f"Unit cells: {st.session_state.L1} × {st.session_state.L2}")
    st.write(f"Orbitals per cell: {len(st.session_state.orbitals)}")
    if not ALF:
        st.write(f"Spin symmetry: SU({st.session_state.get('spin_N', 2)})")
    if st.button("Export geometry.txt"):
        content = export_geometry_file(ALF)
        st.download_button("Download geometry.txt", data=content, file_name="geometry.txt", mime="text/plain")