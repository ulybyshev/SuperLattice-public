import io
import streamlit as st
import numpy as np

def export_geometry_file(ALF=False):
    """Export geometry in the documented format (3D vectors included)."""
    out = io.StringIO()

    # Use 17 significant digits to preserve IEEE-754 double precision
    def fmt(v: float) -> str:
        return format(float(v), '.17f')
    
    #Get L1 & L2 and write to output
    L1 = st.session_state.L1
    L2 = st.session_state.L2
    out.write(f"{L1}   {L2}\n")#          // 2D lattice size\n")

    # Get three unit vectors and write to output
    for _, vec in enumerate(st.session_state.unit_vectors):
        out.write(f"{fmt(vec[0])}   {fmt(vec[1])}   {fmt(vec[2])}\n")#         // unit cell vector a{i+1}\n")

    # if not ALF:
    #     spin = st.session_state.spin_N
    #     out.write(f"{spin}\n")#          // Number of spins per orbital\n")
    
    # Get orbitals and write to output
    orbitals = st.session_state.orbitals
    if orbitals:
        out.write(f"{len(orbitals)}\n")#          // Number of repeated orbitals (SU({st.session_state.get('spin_N', 2)}) spins are present at each orbital)\n")
    else:
        out.write("0\n")  # No orbitals present
    for orb in orbitals:
        c = orb['coord']
        out.write(f"{orb['label']}    {fmt(c[0])}    {fmt(c[1])}   {fmt(c[2])}\n")#         // orbital {orb['label']} coordinates (in unit cell vectors)\n")

    if not ALF:
        # Get adatoms and write to output (grouped by unit cell)
        adatoms = st.session_state.get('adatoms', {})
        out.write(f"{len(adatoms)}\n")
        if adatoms:
            for cell, group in sorted(adatoms.items()):
                cell_x, cell_y = cell
                out.write(f"{cell_x}   {cell_y}\n")  # Unit cell position
                out.write(f"{len(group)}\n")  # Number of adatoms in this unit cell
                for ad in group:
                    c = ad['coord']
                    out.write(f"{ad['label']}    {fmt(c[0])}    {fmt(c[1])}   {fmt(c[2])}\n")  # label and coordinates
        # No "0" for no adatoms? Assuming it's not needed, as per previous code, but add if required
        # else:
        #     out.write("0\n")  # No adatoms present - but previous code didn't have it, so omit

    if not ALF:
        # Get vacancies and write to output
        vacancies = st.session_state.get('vacancies', [])
        out.write(f"{len(vacancies)}\n")  # Number of vacancies
        for i, v in enumerate(vacancies):
            out.write(f"{i} {v['unit_cell'][0]} {v['unit_cell'][1]} {v['orbital_idx']}\n")  # label, Rx, Ry, μ

    return out.getvalue()


def import_geometry_file(file_content, ALF=False):
    """Import geometry from file content (reverse of export_geometry_file).
    Returns True if successful, False otherwise."""
    try:
        lines = file_content.strip().split('\n')
        line_idx = 0
        
        # Parse L1, L2 (lattice size)
        if line_idx < len(lines):
            L1, L2 = map(int, lines[line_idx].strip().split()[:2])
            st.session_state.L1 = L1
            st.session_state.L2 = L2
            line_idx += 1
        
        # Parse unit vectors (3 lines)
        unit_vectors = []
        for i in range(3):
            if line_idx < len(lines):
                coords = list(map(float, lines[line_idx].strip().split()[:3]))
                unit_vectors.append(np.array(coords))
                line_idx += 1
        st.session_state.unit_vectors = unit_vectors
        
        # Parse spin number (only if not ALF)
        # if not ALF:
        #     if line_idx < len(lines):
        #         spin_N = int(lines[line_idx].strip())
        #         st.session_state.spin_N = spin_N
        #         line_idx += 1
        
        # Parse orbitals
        if line_idx < len(lines):
            num_orbitals = int(lines[line_idx].strip())
            line_idx += 1
            
            orbitals = []
            for i in range(num_orbitals):
                if line_idx < len(lines):
                    parts = lines[line_idx].strip().split()
                    label = int(parts[0])
                    coords = list(map(float, parts[1:4]))
                    orbitals.append({
                        'label': label,
                        'coord': coords
                    })
                    line_idx += 1
            st.session_state.orbitals = orbitals
        
        # Parse adatoms (only if not ALF)
        if not ALF:
            try:
                num_uc_with_adatoms = int(lines[line_idx].strip())
                line_idx += 1
                
                adatoms = {}
                for _ in range(num_uc_with_adatoms):
                    if line_idx < len(lines):
                        cell_x, cell_y = map(int, lines[line_idx].strip().split()[:2])
                        line_idx += 1
                        
                        if line_idx < len(lines):
                            num_adatoms = int(lines[line_idx].strip())
                            line_idx += 1
                            
                            group = []
                            for _ in range(num_adatoms):
                                if line_idx < len(lines):
                                    parts = lines[line_idx].strip().split()
                                    label = int(parts[0])
                                    coords = list(map(float, parts[1:4]))
                                    group.append({
                                        'label': label,
                                        'coord': coords
                                    })
                                    line_idx += 1
                            adatoms[(cell_x, cell_y)] = group
                st.session_state.adatoms = adatoms
            except (ValueError, IndexError):
            # No adatoms found or invalid format
                st.session_state.adatoms = {}

        # Parse vacancies (only if not ALF)
        if not ALF and line_idx < len(lines):
            try:
                num_vacancies = int(lines[line_idx].strip())
                line_idx += 1
                
                vacancies = []
                for i in range(num_vacancies):
                    if line_idx < len(lines):
                        parts = lines[line_idx].strip().split()
                        if len(parts) >= 4:
                            label = int(parts[0])
                            unit_cell = [int(parts[1]), int(parts[2])]
                            orbital_idx = int(parts[3])
                            vacancies.append({
                                'label': label,
                                'unit_cell': unit_cell,
                                'orbital_idx': orbital_idx
                            })
                        line_idx += 1
                st.session_state.vacancies = vacancies
            except (ValueError, IndexError):
                # No vacancies or invalid format
                st.session_state.vacancies = []
        else:
            st.session_state.vacancies = []
        
        return True
        
    except Exception as e:
        st.error(f"Import error: {str(e)}")
        return False
