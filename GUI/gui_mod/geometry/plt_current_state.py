
import plotly.graph_objects as go
import streamlit as st
import matplotlib.pyplot as plt
import matplotlib as mpl
from matplotlib.patches import Circle
import numpy as np


def plot_current_state():
    """Plot the lattice (2D projection using x and y components) or a full 3D view
    if st.session_state['3d_view'] is enabled.
    Uses 3D unit vectors but displays x-y plane for 2D mode.
    """

    def set_plot_params():
        mpl.rcParams['mathtext.fontset'] = 'stix'
        mpl.rcParams['font.family'] = 'STIXGeneral'
        mpl.rcParams['font.size'] = 14
        mpl.rcParams['axes.labelsize'] = 14
        mpl.rcParams['legend.fontsize'] = 14
        mpl.rcParams['xtick.labelsize'] = 14
        mpl.rcParams['ytick.labelsize'] = 14
        plt.rcParams['legend.frameon'] = True
        plt.rcParams['legend.fancybox'] = False
        plt.rcParams['legend.framealpha'] = 0.9
        plt.rcParams['legend.edgecolor'] = 'black'

    def initialize_figure(is_3d):
        class Plotly3DAdapter:
            """Adapter that exposes a subset of the matplotlib 3D Axes API
            used later in this function, but accumulates traces into a Plotly fig.
            When set_title is called we render the interactive Plotly chart to Streamlit.
            """
            def __init__(self, fig):
                self.fig = fig

            def plot(self, *args, **kwargs):
                # Always expect 3 arguments (x, y, z)
                xs, ys, zs = map(np.asarray, args)
                line = dict(color=kwargs.get('color', 'black'),
                            width=kwargs.get('linewidth', 1))
                
                # Convert matplotlib linestyle to Plotly dash format
                linestyle = kwargs.get('linestyle', '-')
                if linestyle == '--':
                    line['dash'] = 'dash'
                elif linestyle == ':':
                    line['dash'] = 'dot'
                elif linestyle == '-.':
                    line['dash'] = 'dashdot'
                elif linestyle == '-':
                    line['dash'] = 'solid'
                # matplotlib also supports 'None' or '' for no line
                elif linestyle in ['None', '', ' ']:
                    line['dash'] = 'solid'  # fallback or you could skip adding the trace
                
                opacity = kwargs.get('alpha', 1.0)
                self.fig.add_trace(go.Scatter3d(
                    x=xs.tolist(), y=ys.tolist(), z=zs.tolist(),
                    mode='lines', line=line, opacity=opacity, showlegend=False
                ))

            def scatter(self, xs, ys, zs, *a, **kwargs):
                xs = np.asarray(xs)
                ys = np.asarray(ys)
                zs = np.asarray(zs)
                color = kwargs.get('color', 'blue')
                size = kwargs.get('s', kwargs.get('markersize', 6))
                marker = kwargs.get('marker', 'o')
                symbol = 'circle' if marker not in ('x', 'X') else 'x'
                self.fig.add_trace(go.Scatter3d(
                    x=xs.tolist(), y=ys.tolist(), z=zs.tolist(),
                    mode='markers',
                    marker=dict(size=size, color=color, symbol=symbol),
                    showlegend=False
                ))

            def text(self, x, y, z, txt, fontsize=8, zorder=10):
                self.fig.add_trace(go.Scatter3d(
                    x=[x], y=[y], z=[z],
                    mode='text',
                    text=[str(txt)],
                    textfont=dict(size=fontsize),
                    showlegend=False
                ))

            def quiver(self, x, y, z, ux, uy, uz, length=1.0, color='gray', arrow_length_ratio=0.08):
                # simple line arrow (Plotly 3D doesn't have native arrows); good enough for reference
                x0, y0, z0 = x, y, z
                x1, y1, z1 = x0 + ux * length, y0 + uy * length, z0 + uz * length
                self.fig.add_trace(go.Scatter3d(
                    x=[x0, x1], y=[y0, y1], z=[z0, z1],
                    mode='lines', line=dict(color=color, width=2), showlegend=False
                ))

            # Axis / layout helpers used later
            def set_xlabel(self, s): self.fig.update_layout(scene=dict(xaxis=dict(title=s)))
            def set_ylabel(self, s): self.fig.update_layout(scene=dict(yaxis=dict(title=s)))
            def set_zlabel(self, s): self.fig.update_layout(scene=dict(zaxis=dict(title=s)))
            def set_box_aspect(self, arr):
                # arr ~ [1,1,1] etc.
                try:
                    self.fig.update_layout(scene=dict(aspectmode='manual',
                                                      aspectratio=dict(x=float(arr[0]), y=float(arr[1]), z=float(arr[2]))))
                except Exception:
                    pass
            def set_title(self, title, fontsize=None):
                # finalize layout and render the interactive Plotly chart into Streamlit
                self.fig.update_layout(title=dict(text=title, x=0.5))
                st.plotly_chart(self.fig, use_container_width=True)

            # no-op for compatibility
            def set_aspect(self, *a, **k): pass

        if is_3d:
            try:
                fig3 = go.Figure()
                fig3.update_layout(scene=dict(aspectmode='cube'))
                # Increase the Plotly figure size and improve default camera/margins for a larger, clearer 3D view
                fig3.update_layout(
                    height=900,
                    margin=dict(l=20, r=20, t=40, b=20),
                    template="plotly_white",
                    scene=dict(
                        aspectmode="cube",
                        xaxis=dict(title="X"),
                        yaxis=dict(title="Y"),
                        zaxis=dict(title="Z"),
                        camera=dict(eye=dict(x=1.25, y=1.25, z=1.0))
                    )
                )
                ax = Plotly3DAdapter(fig3)
                # Return a small dummy matplotlib Figure so callers that expect a mpl.Figure can still call st.pyplot(fig).
                fig = plt.figure()
            except Exception:
                # Fallback: if Plotly is not available, use a normal mpl 3D Axes (non-interactive in Streamlit)
                fig = plt.figure(figsize=(8, 8))
                ax = fig.add_subplot(111, projection='3d')
        else:
            fig, ax = plt.subplots(figsize=(6, 6))
        return fig, ax

    def extract_session_state():
        unit_vectors = st.session_state['unit_vectors']
        orbitals = st.session_state['orbitals']
        adatoms = st.session_state['adatoms']
        vacancies = st.session_state['vacancies']
        L1 = st.session_state['L1']
        L2 = st.session_state['L2']
        label = st.session_state['label']
        return unit_vectors, orbitals, adatoms, vacancies, L1, L2, label

    def prepare_vectors_and_lookup(unit_vectors, vacancies):
        a1 = np.array(unit_vectors[0], dtype=float)
        a2 = np.array(unit_vectors[1], dtype=float)
        a3 = np.array(unit_vectors[2], dtype=float)
        vacancy_lookup = {(v['unit_cell'][0], v['unit_cell'][1], v['orbital_idx']) for v in vacancies}
        return a1, a2, a3, vacancy_lookup

    def plot_orbitals_3d(ax, a1, a2, a3, orbitals, vacancies, L1, L2, label):
        # Build vacancy boolean map per orbital label
        vacancy_map = {}
        for (ci, cj, lab) in vacancy_lookup:
            if lab not in vacancy_map:
                vacancy_map[lab] = np.zeros((L1, L2), dtype=bool)
            if 0 <= ci < L1 and 0 <= cj < L2:
                vacancy_map[lab][ci, cj] = True

        # Grid of unit-cell origins (L1, L2, 3)
        Ii, Jj = np.meshgrid(np.arange(L1), np.arange(L2), indexing='ij')
        origins = Ii[..., None] * a1 + Jj[..., None] * a2  # shape (L1, L2, 3)

        occ_positions = []
        vac_positions = []

        # Compute positions for each orbital label across the whole grid
        for orb in orbitals:
            L = orb['label']
            coord = np.array(orb['coord'], dtype=float)
            pos_grid = origins + coord[0] * a1 + coord[1] * a2 + coord[2] * a3  # (L1, L2, 3)
            flat = pos_grid.reshape(-1, 3)
            if L in vacancy_map:
                vac_mask = vacancy_map[L].reshape(-1)
            else:
                vac_mask = np.zeros(flat.shape[0], dtype=bool)

            if (~vac_mask).any():
                occ_positions.append(flat[~vac_mask])
            if vac_mask.any():
                vac_positions.append(flat[vac_mask])

        # Add single trace for all occupied orbitals
        if occ_positions:
            occ_all = np.vstack(occ_positions)
            ax.fig.add_trace(go.Scatter3d(
                x=occ_all[:, 0], y=occ_all[:, 1], z=occ_all[:, 2],
                mode='markers',
                marker=dict(size=3, color='blue', symbol='circle'),
                showlegend=False
            ))

        # Add single trace for all vacant orbitals
        if vac_positions:
            vac_all = np.vstack([v for v in vac_positions if v.size])
            if vac_all.size:
                ax.fig.add_trace(go.Scatter3d(
                    x=vac_all[:, 0], y=vac_all[:, 1], z=vac_all[:, 2],
                    mode='markers',
                    marker=dict(size=6, color='red', symbol='x'),
                    showlegend=False
                ))

        # Labels (keep limited to small grids)
        if label and L1 <= 6 and L2 <= 6:
            txt_x, txt_y, txt_z, txt_txt = [], [], [], []
            for i in range(L1):
                for j in range(L2):
                    origin = i * a1 + j * a2
                    for orb in orbitals:
                        coord = np.array(orb['coord'], dtype=float)
                        pos = origin + coord[0] * a1 + coord[1] * a2 + coord[2] * a3
                        txt_x.append(pos[0]); txt_y.append(pos[1]); txt_z.append(pos[2]); txt_txt.append(str(orb['label']))
            if txt_x:
                ax.fig.add_trace(go.Scatter3d(
                    x=txt_x, y=txt_y, z=txt_z, mode='text', text=txt_txt,
                    textfont=dict(size=8), showlegend=False
                ))

    def plot_unit_cells_3d(ax, a1, a2, L1, L2):
        # Unit cell outlines: small grids -> all cells; large -> outer border only
        if L1 * L2 <= 400:
            # Draw unit cell outlines: each cell as a rectangle (batched into single trace)
            lines_x, lines_y, lines_z = [], [], []
            for i in range(L1):
                for j in range(L2):
                    origin = i * a1 + j * a2
                    # Unit cell corners: closed rectangle
                    corners = np.array([origin, origin + a1, origin + a1 + a2, origin + a2, origin])
                    # Add all points for this cell
                    for k in range(len(corners)):
                        lines_x.append(corners[k, 0])
                        lines_y.append(corners[k, 1])
                        lines_z.append(corners[k, 2])
                    # Add separator to end this line segment
                    lines_x.append(None)
                    lines_y.append(None)
                    lines_z.append(None)
            ax.fig.add_trace(go.Scatter3d(
                x=lines_x, y=lines_y, z=lines_z, mode='lines',
                line=dict(color='black', width=2.0),
                opacity=0.35, showlegend=False
            ))
        else:
            origin = np.array([0.0, 0.0, 0.0])
            corners = np.array([origin, L1 * a1, L1 * a1 + L2 * a2, L2 * a2, origin])
            ax.fig.add_trace(go.Scatter3d(
                x=corners[:, 0], y=corners[:, 1], z=corners[:, 2],
                mode='lines', line=dict(color='black', dash='dash', width=0.8),
                opacity=0.35, showlegend=False
            ))

    def plot_orbitals_2d(ax, a1, a2, orbitals, vacancy_lookup, L1, L2, label):
        for i in range(L1):
            for j in range(L2):
                origin = i * a1 + j * a2
                corners = np.array([origin, origin + a1, origin + a1 + a2, origin + a2, origin])
                ax.plot(corners[:, 0], corners[:, 1], 'k--', alpha=0.35, linewidth=0.8)

                if orbitals:
                    for orb in orbitals:
                        coord = orb['coord']
                        pos = origin + coord[0] * a1 + coord[1] * a2
                        is_vacant = (i, j, orb['label']) in vacancy_lookup
                        if is_vacant:
                            ax.plot(pos[0], pos[1], 'x', color='red', markersize=8, markeredgewidth=2)
                        else:
                            ax.plot(pos[0], pos[1], 'o', color='blue', markersize=6)
                        if label:
                            ax.annotate(str(orb['label']), (pos[0], pos[1]), xytext=(3, 3), textcoords='offset points', fontsize=8)

    def plot_adatoms(ax, is_3d, a1, a2, a3, adatoms, L1, L2, label):
        if isinstance(adatoms, dict):
            for cell, group in adatoms.items():
                i, j = cell
                if i < L1 and j < L2:
                    origin = i * a1 + j * a2
                    for ad in group:
                        pos = origin + ad['coord'][0] * a1 + ad['coord'][1] * a2 + ad['coord'][2] * a3
                        if is_3d:
                            # vertical guide line from adatom down to z=0 plane
                            ax.plot([pos[0], pos[0]], [pos[1], pos[1]], [pos[2], 0.0], linestyle=":", color='gray', linewidth=1.5, alpha=0.6)
                            ax.scatter([pos[0]], [pos[1]], [pos[2]], marker='s', color='orange', s=4)
                            if label and L1 <= 6 and L2 <= 6:
                                ax.text(pos[0], pos[1], pos[2], f"Ad{ad['label']}", fontsize=8)
                        else:
                            ax.plot(pos[0], pos[1], 's', color='orange', markersize=7)
                            if L1 <= 6 and L2 <= 6 and label:
                                ax.annotate(f"Ad{ad['label']}", (pos[0], pos[1]), xytext=(3, -10), textcoords='offset points', fontsize=8)
        elif isinstance(adatoms, list):
            # Backward compatibility for old list format
            for ad in adatoms:
                i, j = ad['unit_cell']
                if i < L1 and j < L2:
                    origin = i * a1 + j * a2
                    pos = origin + ad['coord'][0] * a1 + ad['coord'][1] * a2 + ad['coord'][2] * a3
                    if is_3d:
                        # vertical guide line from adatom down to z=0 plane
                        ax.plot([pos[0], pos[0]], [pos[1], pos[1]], [pos[2], 0.0], linestyle=":", color='gray', linewidth=1.5, alpha=0.6)
                        ax.scatter([pos[0]], [pos[1]], [pos[2]], marker='s', color='orange', s=4)
                        if label and L1 <= 6 and L2 <= 6:
                            ax.text(pos[0], pos[1], pos[2], f"Ad{ad['label']}", fontsize=8)
                    else:
                        ax.plot(pos[0], pos[1], 's', color='orange', markersize=7)
                        if L1 <= 6 and L2 <= 6 and label:
                            ax.annotate(f"Ad{ad['label']}", (pos[0], pos[1]), xytext=(3, -10), textcoords='offset points', fontsize=8)

    def finalize_plot(ax, is_3d, L1, L2, a1, a2, a3):
        if is_3d:
            # show unit cell vectors at origin for reference
            ax.quiver(0, 0, 0, a1[0], a1[1], a1[2], length=1.0, color='red', arrow_length_ratio=0.08)    # a1 in red
            ax.quiver(0, 0, 0, a2[0], a2[1], a2[2], length=1.0, color='green', arrow_length_ratio=0.08)  # a2 in green  
            ax.quiver(0, 0, 0, a3[0], a3[1], a3[2], length=1.0, color='blue', arrow_length_ratio=0.08)   # a3 in blue
            ax.set_xlabel('X')
            ax.set_ylabel('Y')
            ax.set_zlabel('Z')
            # set equal aspect ratio if available
            try:
                ax.set_box_aspect([1, 1, 1])
            except Exception:
                pass
            ax.set_title(f"Lattice preview (3D) ({L1} × {L2})", fontsize=12)
        else:
            ax.set_title(f"Lattice preview ({L1} × {L2})", fontsize=12)
            ax.tick_params(axis='both', which='both', direction='in', top=True, right=True, bottom=True, left=True)
            plt.axis('equal')

    set_plot_params()
    is_3d = bool(st.session_state.get('3d_view', False))
    fig, ax = initialize_figure(is_3d)
    unit_vectors, orbitals, adatoms, vacancies, L1, L2, label = extract_session_state()
    a1, a2, a3, vacancy_lookup = prepare_vectors_and_lookup(unit_vectors, vacancies)

    if is_3d:
        plot_orbitals_3d(ax, a1, a2, a3, orbitals, vacancies, L1, L2, label)
        plot_unit_cells_3d(ax, a1, a2, L1, L2)
    else:
        plot_orbitals_2d(ax, a1, a2, orbitals, vacancy_lookup, L1, L2, label)

    plot_adatoms(ax, is_3d, a1, a2, a3, adatoms, L1, L2, label)
    finalize_plot(ax, is_3d, L1, L2, a1, a2, a3)

    return fig