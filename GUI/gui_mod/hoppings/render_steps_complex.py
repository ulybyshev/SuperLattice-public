#-----IMPORTS-----#
import io
import numpy as np
import warnings 
from itertools import groupby
import matplotlib.pyplot as plt
import streamlit as st
import matplotlib as mpl
#from gui_mod.general.save_eval import safe_eval
#-----END-----#



#%% ##-----GETTERS_SETTERS-----## #Introduces getters and setters for session state variables used in hoppings steps
def get_unit_vecs():
    uv = st.session_state.unit_vectors
    a = uv[0]
    b = uv[1]
    c = uv[2]
    return a, b, c

def get_orbitals():
    '''
    Example:
        >>> [{'label': 0, 'coord': [0.0, 0.0, 0.0]}, {'label': 1, 'coord': [0.6666666666666666, -0.3333333333333333, 0.0]}, {'label': 2, 'coord': [0.5, 0.5, 0.0]}]
    '''
    labels = []
    pos = []
    orbs = st.session_state.orbitals
    for orb in orbs:
        labels.append(orb["label"])
        pos.append(orb["coord"])
    return labels, pos, orbs

def get_lattice_size():
    return st.session_state.L1, st.session_state.L2

def get_hopping_index_max():
    return st.session_state.NXT_HOPP_INDEX

def set_hopping_index_max(idx):
    st.session_state.NXT_HOPP_INDEX = idx+1
#-----END_GETTERS_SETTERS-----#
#%% #-----GENERAL-----# #Introduces general functions used in hoppings steps
def calc_orb_pos(C1, C2, _a, _b, _c, _orbital, C3 = 1):
    """Calculates the position of an orbital in a 2D lattice relative to the origin.

    Args:
        C1 (int): Unit cell index along the first lattice dimension.
        C2 (int): Unit cell index along the second lattice dimension.
        C3 (int): Unit cell index along the second lattice dimension.
        _a (numpy.ndarray): First lattice vector (e.g., 2D or 3D vector).
        _b (numpy.ndarray): Second lattice vector (e.g., 2D or 3D vector).
        _orbital (list or numpy.ndarray): Position of the orbital within a unit cell
            (e.g., [x, y] or [x, y, z]).

    Returns:
        numpy.ndarray: The position of the orbital as a vector, calculated as
            `(orbital[0] + C1) * _a + (orbital[1] + C2) * _b`, relative to the
            lattice origin (0, 0).

    Notes:
        The orbital position is computed by combining the orbital's position within
        the unit cell with the lattice vectors scaled by the unit cell indices.
        
        
        THE ORB POSITION IS DEFINED ALREADY IN TERMS OF UC VECTORS, hence this might
        look weird in the beginning! latt_unit%Orb_pos_p(nc,:) = Orb_pos(no,1)*a_p(1,:) + Orb_pos(no,2)*a_p(2,:) + Orb_pos(no,3)*a_p(3,:)

    Example:
        >>> import numpy as np
        >>> C1, C2 = 1, 1
        >>> a = np.array([1.0, 0.0])
        >>> b = np.array([0.0, 1.0])
        >>> orbital = np.array([0.5, 0.5])
        >>> pos = calc_orb_pos(C1, C2, a, b, orbital)
        >>> print(pos)
        array([1.5, 1.5])
    """
    return (_orbital[0]+C1) * _a + (_orbital[1] + C2) * _b + (_orbital[2] + C3) * _c

def get_lattice_sites(L1, L2, _a, _b, _c, _orbitals):
    """Calculates the positions and labels of all lattice sites in a 2D lattice.

    Args:
        L1 (int): Number of unit cells along the first lattice dimension.
        L2 (int): Number of unit cells along the second lattice dimension.
        _a (numpy.ndarray): First lattice vector (e.g., 2D or 3D vector).
        _b (numpy.ndarray): Second lattice vector (e.g., 2D or 3D vector).
        _orbitals (list or numpy.ndarray): List of orbital positions within a unit cell,
            where each orbital is a vector (e.g., [x, y] or [x, y, z]).

    Returns:
        tuple: A tuple containing:
            - labels (list): List of tuples, each (orbital_idx, ix, iy), where
              `orbital_idx` is the index of the orbital in `_orbitals`, and `ix`, `iy`
              are the unit cell indices.
            - positions (list): List of numpy.ndarray vectors giving the 2D or 3D
              positions of each lattice site.

    Notes:
        The position of a lattice site is calculated as:
        `pos = (orbital[0] + ix) * _a + (orbital[1] + iy) * _b`, where `orbital` is
        the position of the orbital within the unit cell, and `ix`, `iy` are the unit
        cell indices. The `calc_orb_pos` function is used to compute positions.

    Example:
        >>> import numpy as np
        >>> L1, L2 = 2, 2
        >>> a = np.array([1.0, 0.0])
        >>> b = np.array([0.0, 1.0])
        >>> orbitals = [np.array([0.0, 0.0]), np.array([0.5, 0.5])]
        >>> labels, positions = get_lattice_sites(L1, L2, a, b, orbitals)
        >>> print(labels)
        [(0, 0, 0), (1, 0, 0), (0, 0, 1), (1, 0, 1), (0, 1, 0), (1, 1, 0), (0, 1, 1), (1, 1, 1)]
        >>> print(positions[0])
        array([0.0, 0.0])
    """
    pos = []
    lab = []
    
    for ix in range(L1):
        for iy in range(L2):
            for orb_idx, orb in enumerate(_orbitals):
                pos_temp = calc_orb_pos(ix, iy, _a, _b, _c, orb)
                lab.append((orb_idx, ix, iy)) #IF3D: Adjust here
                pos.append(pos_temp)
    return lab, np.array(pos)

def center_init(L1, L2, _a, _b, _c, uc_orbitals, orbital_idx):
    """Initializes the center orbital for calculating its neighbors in a lattice.

    Args:
        L1 (int): Number of unit cells along the first lattice dimension.
        L2 (int): Number of unit cells along the second lattice dimension.
        _a (numpy.ndarray): First lattice vector (e.g., 2D or 3D vector).
        _b (numpy.ndarray): Second lattice vector (e.g., 2D or 3D vector).
        uc_orbitals (list or numpy.ndarray): List of orbital positions within a unit cell.
        orbital_idx (int): Index of the orbital to use as the center.

    Returns:
        tuple: A tuple containing:
            - center_label (tuple): A tuple of (orbital_idx, unit_cell_idx1, unit_cell_idx2)
              identifying the center orbital and its unit cell.
            - center_pos (numpy.ndarray): A 3D vector representing the position of the center orbital.

    Notes:
        The center unit cell is determined by the indices L1//2 and L2//2.
        The position is calculated using the `calc_orb_pos` function, which takes
        the unit cell indices, lattice vectors, and orbital position within the unit cell.

    Example:
        >>> L1, L2 = 4, 4
        >>> a = np.array([1.0, 0.0])
        >>> b = np.array([0.0, 1.0])
        >>> orbitals = [np.array([0.0, 0.0, 0.0]), np.array([0.5, 0.5, 0.0])]
        >>> label, pos = center_init(L1, L2, a, b, orbitals, 0)
        >>> print(label, pos)
        (0, 2, 2), array([2.0, 2.0, 0.0])
    """
    
    def get_center_uc(L1, L2):
        return L1//2, L2//2

    uc_center_L1, uc_center_L2 = get_center_uc(L1, L2)
    
    _center_label = (orbital_idx, uc_center_L1, uc_center_L2)
    _center_pos = calc_orb_pos(uc_center_L1, uc_center_L2, _a, _b, _c, uc_orbitals[orbital_idx])
    
    return _center_label, _center_pos

def calc_distance(p1, p2, L1, L2, L3=1):
    """Calculates the Euclidean distance between two vectors under periodic boundary conditions (PBC).
    Args:
        vec1 (numpy.ndarray): First vector (2D coordinates).
        vec2 (numpy.ndarray): Second vector, with the same dimensionality as `vec1`.
        L1 (float): Box length in the first dimension (e.g., x-direction).
        L2 (float): Box length in the second dimension (e.g., y-direction).

    Returns:
        float: The minimum Euclidean distance between `vec1` and `vec2` under PBC,
            computed using the L2 norm of the shortest periodic image.

    Notes:
        This function assumes a 2D rectangular periodic box. For large L1 and L2
        (effectively no periodicity), it reduces to the standard Euclidean distance.
        Vectors should be within [0, L) for each dimension, but the calculation handles
        unwrapped coordinates as well.

    Example:
        >>> import numpy as np
        >>> v1 = np.array([0.5, 0.5])
        >>> v2 = np.array([2.5, 2.5])
        >>> dist = calc_distance(v1, v2, 3.0, 3.0)
        >>> print(dist)
        1.4142135623730951
        # Without PBC, this would be ~2.828, but PBC wraps to the nearest image.
    """

    def min_imag_coord(c1,c2, L):
        m = (c1 - c2)/L%1
        if m >= 0.5:
            return (m - 1) * L
        else:
            return m * L
    n_orbs = len(st.session_state.orbitals) 
    min_im_vec = np.array([min_imag_coord(p1[0],p2[0],L1*n_orbs), min_imag_coord(p1[1],p2[1],L2 * n_orbs), np.linalg.norm(p1[2] - p2[2])])# min_imag_coord(p1[2],p2[2],L3 * n_orbs)])
    print(min_im_vec)
    return np.linalg.norm(min_im_vec)

def calc_all_distances(L1, L2, center_label, center_pos, pos_labels, positions):
    """Calculates Euclidean distances from a center site to all other lattice sites.

    Args:
        L1 (int): Number of unit cells along the first lattice dimension.
        L2 (int): Number of unit cells along the second lattice dimension.
        center_label (tuple): Label/Superindex of the center site, typically (orbital_idx, ix, iy).
        center_pos (numpy.ndarray): Position vector of the center site (e.g., 2D or 3D).
        pos_labels (list): List of tuples, each (orbital_idx, ix, iy), labeling all lattice sites.
        positions (list): List of numpy.ndarray vectors, each giving the position of a lattice site. (3D).

    Returns:
        list: A list of tuples, each (distance, label, position), where:
            - distance (float): Euclidean distance from the center site to the lattice site.
            - label (tuple): The label of the lattice site (orbital_idx, ix, iy).
            - position (numpy.ndarray): The position vector of the lattice site.
            Sorted by distance in ascending order.

    Raises:
        ValueError: If a negative distance is calculated (indicating an error in vector inputs).
        ValueError: If `center_label` is not found in `pos_labels`.

    Notes:
        Distances are calculated using `calc_distance`, which uses the Euclidean norm and does not
        account for periodic boundary conditions (PBC). A warning is issued if two sites have
        identical positions (distance = 0), which may indicate duplicate sites or an error.

    Example:
        >>> import numpy as np
        >>> center_label = (0, 1, 1)
        >>> center_pos = np.array([1.0, 1.0])
        >>> pos_labels = [(0, 0, 0), (1, 0, 0), (0, 1, 1)]
        >>> positions = [np.array([0.0, 0.0]), np.array([0.5, 0.5]), np.array([1.0, 1.0])]
        >>> distances = calc_all_distances(center_label, center_pos, pos_labels, positions)
        >>> print(distances)
        [(1.4142135623730951, (0, 0, 0), array([0.0, 0.0])), (0.7071067811865476, (1, 0, 0), array([0.5, 0.5]))]
    """
    distances = []
    
    try:
        center_idx = pos_labels.index(center_label)
    except ValueError:
        raise ValueError(f"Center label {center_label} not found in pos_labels.")
    
    for i, (label, pos) in enumerate(zip(pos_labels, positions)):
        if i == center_idx:
            continue
        # #DEBUG
        # print(f"Debug: Center-POS:{center_pos}, Pos: {pos}")
        
        dist = calc_distance(center_pos, pos, L1, L2) #Define in top
        if dist < 0:
            raise ValueError(
                f"Negative distance calculated between center {center_label} at {center_pos} "
                f"and site {label} at {pos}. Distance: {dist}. "
                "Euclidean norm should not produce negative values."
            )
        if dist == 0:
            warnings.warn(
              f"Something might not work as expected. It seems like {center_label} with vector {center_pos}\
                          has exactly the same position as {label} with vector {pos}.\
                          Note, that z-component is not used for the distance at the moment.\
                          This is just a warning to make you aware of.\
                          If this is intentional, ignore this warning.")
        distances.append((dist, label, pos))
    distances.sort(key=lambda x: x[0])

    # #DEBUG
    # for el in distances:
    #     print(el)
        
    return distances

def group_by_distance(distances, tol=1e-8):
    """Groups lattice site distances by approximate equality within a tolerance.

    Args:
        distances (list): List of tuples, each (distance, label, position), where:
            - distance (float): Euclidean distance from a center site.
            - label (tuple): Site label (orbital_idx, ix, iy).
            - position (numpy.ndarray): Position vector of the site.
            Typically the output of `calc_all_distances`, sorted by distance.
        tol (float, optional): Tolerance for grouping similar distances. Defaults to 1e-8.

    Returns:
        tuple: A tuple containing:
            - keys (list): Sorted list of unique distance values (rounded to tolerance).
            - groups (dict): Dictionary mapping each unique distance to a list of
              (distance, label, position) tuples with distances within `tol` of the key.

    Notes:
        The input `distances` must be sorted by distance (first element of each tuple)
        for correct grouping, as provided by `calc_all_distances`. Distances are grouped
        by rounding to the nearest multiple of `tol` to handle floating-point precision.

    Example:
        >>> import numpy as np
        >>> distances = [
        ...     (1.4142135623730951, (0, 0, 0), np.array([0.0, 0.0])),
        ...     (1.4142135623730952, (1, 0, 0), np.array([0.5, 0.5])),
        ...     (2.0, (0, 1, 0), np.array([1.0, 0.0]))
        ... ]
        >>> keys, groups = group_by_distance(distances, tol=1e-6)
        >>> print(keys)
        [1.4142135623730951, 2.0]
        >>> print(groups[1.4142135623730951])
        [(1.4142135623730951, (0, 0, 0), array([0.0, 0.0])), (1.4142135623730952, (1, 0, 0), array([0.5, 0.5]))]
    """
    if not distances:
        return [], {}

    # Ensure distances is sorted by distance
    if not all(distances[i][0] <= distances[i + 1][0] for i in range(len(distances) - 1)):
        raise ValueError("Input 'distances' must be sorted by distance.")

    groups = {}
    keys = []
    for k, g in groupby(distances, key=lambda x: round(x[0] / tol) * tol):
        groups[k] = list(g)
        keys.append(k)
    
    return keys, groups

def get_level_positions(groups, keys, level=0):
    """Extracts labels and positions for a specific distance group (level) of lattice sites.

    Args:
        groups (dict): Dictionary mapping distance values to lists of (distance, label, position)
            tuples, typically from `group_by_distance`.
        keys (list): Sorted list of unique distance values, typically from `group_by_distance`.
        level (int, optional): Index of the distance group to select (e.g., 0 for nearest neighbors).
            Defaults to 0.

    Returns:
        tuple: A tuple containing:
            - group_labels (list): List of site labels, each a tuple (orbital_idx, ix, iy).
            - group_positions (numpy.ndarray): Array of position vectors, with shape (n, d) where
              n is the number of sites in the group and d is the vector dimension (e.g., 2 or 3).

    Raises:
        ValueError: If `level` is negative or if the selected group contains invalid tuples.
        IndexError: If `level` is out of range for `keys`.

    Notes:
        The input `groups` and `keys` are typically the outputs of `group_by_distance`. If `level`
        is out of range, a warning is issued, and empty lists/arrays are returned.

    Example:
        >>> import numpy as np
        >>> groups = {
        ...     1.4142135623730951: [
        ...         (1.4142135623730951, (0, 0, 0), np.array([0.0, 0.0])),
        ...         (1.4142135623730952, (1, 0, 0), np.array([0.5, 0.5]))
        ...     ],
        ...     2.0: [(2.0, (0, 1, 0), np.array([1.0, 0.0]))]
        ... }
        >>> keys = [1.4142135623730951, 2.0]
        >>> labels, positions = get_level_positions(groups, keys, level=0)
        >>> print(labels)
        [(0, 0, 0), (1, 0, 0)]
        >>> print(positions)
        [[0.  0. ]
         [0.5 0.5]]
    """
    if level < 0:
        raise ValueError(f"Level cannot be negative: {level}")
    
    try:
        selected_group = groups[keys[level]]
    except (IndexError, KeyError):
        warnings.warn(f"Level {level} is out of range for keys with length {len(keys)}.")
        return [], np.array([])
    
    if not selected_group:
        return [], np.array([])
    
    group_labels = []
    group_positions = []
    for el in selected_group:
        if not (isinstance(el, tuple) and len(el) >= 3):
            raise ValueError(f"Invalid tuple structure in group: {el}")
        group_labels.append(el[1])
        group_positions.append(el[2])
    
    return group_labels, np.array(group_positions)

##-----END_GENERAL-----##
#%% ##-----HOPPINGS_TOOLS-----## #Introduces functions specifically used in hoppings steps

def generate_hoppings(center_label, labels, next_hopping_idx, hopping_list, chem_pot=False):
    '''Generates a list of hoppings strings between a fixed orbital and several other orbitals.
    
    Args:
        center_label (list): A tuple of (orbital_idx, unit_cell_idx1, unit_cell_idx2)
                identifying the center orbital and its unit cell.
        labels (list): List of tuples, each (orbital_idx, ix, iy), where
                `orbital_idx` is the index of the orbital in a unit cell, and `ix`, `iy`
                are the unit cell indices.
        next_hopping_idx (int): The next hopping index.

    Returns:
        temp_list (list): List of dictionaries ...

    Notes:
        Should also: Maybe takes in: Starting spin, End Spin, Starting orbital, ending orbital,
        GENERATES ALL POSSIBLE HOPPINGS FROM A STARTING COORDINATE TO A END COORDINATE IN FORM OF A STRING
        APPENDS TO A LOCAL LIST
        RETURNS THIS LIST
    '''
    
    hopping_idx = next_hopping_idx
    center_orbital_idx = center_label[0]
    center_uc_vec = np.array([center_label[1], center_label[2]])
    
    def get_hop_dict(hopping_idx, mu1, mu2, sigma1, sigma2, delta, re_t, im_t):
        return {
            'ORB_IDX': st.session_state.ORBITAL_IDX,
            'LVL_IDX': st.session_state.NN_LVL,
            'index': hopping_idx,
            'initial_orb': mu1,
            'final_orb': mu2,
            'initial_spin': sigma1,
            'final_spin': sigma2,
            'delta': delta,
            'real_t': re_t,
            'imag_t': im_t,
            'edit': False,
            'chem_pot': bool(chem_pot),
            'plot_it': False,
        }
    if not chem_pot:
        for lab in labels:
            pos_orbital_idx = lab[0]
            pos_uc_vec = np.array([lab[1], lab[2]])
            

            delta = pos_uc_vec - center_uc_vec

            
            for spin_init in [0,1]: #TODO: For SU(N) we need to put here up to N
                for spin_final in [0,1]: #TODO: For SU(N) we need to put here up to N
                    hop_dict = get_hop_dict(hopping_idx, center_orbital_idx, pos_orbital_idx, spin_init, spin_final, delta, 1.0, 0.0) #Generate dict with: hoppingidx    \mu_1   \sigma_1    \vec \Delta    \mu_2   \sigma_2    \Re(t)   \Im(t)
                    hopping_list.append(hop_dict)
                    hopping_idx += 1
    else:
        for spin_init in [0,1]: #TODO: For SU(N) we need to put here up to N
            delta = np.array([0,0])
            hop_dict = get_hop_dict(
                hopping_idx,
                center_orbital_idx,
                center_orbital_idx,
                spin_init,
                spin_init,
                delta,
                0.0,
                0.0,
            )  #Generate dict with: hoppingidx    \mu_1   \sigma_1    \vec \Delta    \mu_2   \sigma_2    \Re(t)   \Im(t)
            hopping_list.append(hop_dict)
            hopping_idx += 1
    
    set_hopping_index_max(hopping_idx)
    return clean_hoppings(hopping_list, st.session_state.SU2)

def clean_hoppings(list_hopping_dicts, SU2):
    '''
    Deletes duplicate hoppings.
    
    A) If things are the same, but translated to the negative unit-cell, i.e. if the delta vector is the same, but with a different sign!
    B) IF SU(2) symmetry is enabled, don't allow spin-flip.

    
    Takes:
    - List of Hoppings-Strings
    
    Returns:
    - List of Hopping-Strings 
    '''
    
    def double_hopping(hop1, hop2):
        '''
        Should check, if hopping is double, in case of non periodic BC! Because that can indeed happen!
        usually this happens only if delta = [0,0], i.e. inside a uc...
        '''
        if np.shape(hop1["delta"])[0] == 3:
            raise SyntaxError("The double hopping comparison, works only for 2D! ATM.")
        
        delta_zero1 = int(hop1['delta'][0])== 0
        delta_zero2 = int(hop1['delta'][1])== 0
        
        same_orb_1 = int(hop1['initial_orb']) == int(hop2['final_orb'])
        same_orb_2 = int(hop1['final_orb']) == int(hop2['initial_orb'])
        same_spin_1 = int(hop1['initial_spin']) == int(hop2['final_spin'])
        same_spin_2 = int(hop1['final_spin']) == int(hop2['initial_spin'])
        delta_bool_x = -int(hop1['delta'][0]) == int(hop2['delta'][0])
        delta_bool_y = -int(hop1['delta'][1]) == int(hop2['delta'][1])
        re_t_bool = np.isclose(hop1['real_t'], hop2['real_t'], atol = 1e-8 )
        imag_t_bool = np.isclose(hop1['imag_t'], np.conjugate(hop2['imag_t']), atol = 1e-8)

        mega_bool = same_orb_1 * same_orb_2 * same_spin_1 * same_spin_2 * delta_bool_x * delta_bool_y * re_t_bool * imag_t_bool * delta_zero1 * delta_zero2

        if mega_bool:
            return True
        else:
            return False
    
    def exactly_same(hop1, hop2):
        '''
        Checks if hoppings are exactly the same. Hinders one to generate exactly the same hoppings, if add hoppings button is pressed twice.
        '''
        if np.shape(hop1["delta"])[0] == 3:
            raise SyntaxError("The double hopping comparison, works only for 2D! ATM.")

        same_orb_1 = int(hop1['initial_orb']) == int(hop2['initial_orb'])
        same_orb_2 = int(hop1['final_orb']) == int(hop2['final_orb'])
        same_spin_1 = int(hop1['initial_spin']) == int(hop2['initial_spin'])
        same_spin_2 = int(hop1['final_spin']) == int(hop2['final_spin'])
        delta_bool_x = int(hop1['delta'][0]) == int(hop2['delta'][0])
        delta_bool_y = int(hop1['delta'][1]) == int(hop2['delta'][1])
        re_t_bool = np.isclose(hop1['real_t'], hop2['real_t'], atol = 1e-8 )
        imag_t_bool = np.isclose(hop1['imag_t'], hop2['imag_t'], atol = 1e-8)

        mega_bool = same_orb_1 * same_orb_2 * same_spin_1 * same_spin_2 * delta_bool_x * delta_bool_y * re_t_bool * imag_t_bool 

        if mega_bool:
            return True
        else:
            return False

    def pbc_check(hop1, hop2):
        '''
        Takes two hoppings.
        Checks for the two hoppings: Are the final orbtials displaced only by a combination of two integer multiplications of lattice vectors., where one of the integers vanishes!
        If they are: Then they are unnecessary information!
        
        Megabool checks between unitcells
        babybool checks on a circle!
        '''
        
        def calc_m_n(hop1, hop2):
            '''
            a = {ax, ay};
            b = {bx, by};
            pos1 = {sx1, sy1};
            pos2 = {sx2, sy2};
            pos1 - pos2 == a*n + b*m
            
            Solves n, m.
            Since pos1 and pos2 are expressed as delta1 and delta2, it does only work, if initial orbitals, as well as final orbitals are the same in both hoppings.
            '''
            
            a =st.session_state.unit_vectors[0]
            b =st.session_state.unit_vectors[1]
            delta1 = hop1['delta']
            delta2 = hop2['delta']
            ax = a[0]; ay = a[1]; bx = b[0]; by = b[1]
            sx1 = delta1[0]; sy1 = delta1[1]; sx2 = delta2[0]; sy2 = delta2[1]
            m = (ay * sx1 - ay * sx2 - ax * sy1 + ax * sy2)/(ay * bx - ax * by)
            n = (by * (-sx1 + sx2) + bx * (sy1 - sy2))/(ay * bx - ax * by)
            return m,n
        
        same_lvl = int(hop1['LVL_IDX']) == int(hop2["LVL_IDX"])
        same_orb_1 = int(hop1['initial_orb']) == int(hop2['initial_orb'])
        same_orb_2 = int(hop1['final_orb']) == int(hop2['final_orb'])
        same_spin_1 = int(hop1['initial_spin']) == int(hop2['initial_spin'])
        same_spin_2 = int(hop1['final_spin']) == int(hop2['final_spin'])
        
        #With Periodic bc this is always true!
        re_t_bool = np.isclose(hop1['real_t'], hop2['real_t'], atol = 1e-8 )
        imag_t_bool = np.isclose(hop1['imag_t'], hop2['imag_t'], atol = 1e-8)
        
        baby_bool = same_orb_1 * same_orb_2 * same_spin_1 * same_spin_2 * re_t_bool * imag_t_bool * same_lvl
        
        delta_bool_x = int(hop1['delta'][0]) == int(hop2['delta'][0])
        delta_bool_y = int(hop1['delta'][1]) == int(hop2['delta'][1])
        mega_bool = same_orb_1 * same_orb_2 * same_spin_1 * same_spin_2 * delta_bool_x * delta_bool_y * re_t_bool * imag_t_bool 
        if baby_bool:
            m, n = calc_m_n(hop1, hop2)
            
            #Checks whether m and n are both ints, and if m or n is exclusively zero (XOR). Integer determination is done within some tol 1e-8, since both are floats.
            tol = 1e-8
            print(m, n)
            is_m_int = abs(m - round(m)) < tol; is_n_int = True #abs(n - round(n)) < tol
            is_zero_m = abs(m) < tol; is_zero_n = abs(n) < tol
            result = is_m_int and is_n_int and (is_zero_m != is_zero_n)
            return result
        if mega_bool:
            return True
        else:
            return False
        
    def renumber_hoppings(hop_list):
        num_hop = len(hop_list)
        for i in range(num_hop):
            hop_list[i]['index'] = i
        set_hopping_index_max(num_hop)



    idx_to_remove = []
    
    #A: If everything is the same between two hoppings, but delta has minus and final and initial are swapped
    for i, hopping_dict_i in enumerate(list_hopping_dicts):
        for j, hopping_dict_j in enumerate(list_hopping_dicts):
            if i > j:
                if double_hopping(hopping_dict_i, hopping_dict_j):
                    idx_to_remove.append(j)
                #C: Also remove exactly the same hoppings, if they are there twice!
                if exactly_same(hopping_dict_i, hopping_dict_j):
                    idx_to_remove.append(j)

    #B: IF SU(2), delete all dicts, where two different spins are inside!
    if SU2:
        for i, hopping_dict in enumerate(list_hopping_dicts):
            if hopping_dict["initial_spin"] != hopping_dict["final_spin"]:
                idx_to_remove.append(i)
    else:
        raise NotImplementedError("Currently only SU(2) is implemented.")

    #C: IF PBC, i.e. translation invariance:

    if st.session_state.BC_BOOL:
        for i, hopping_dict_i in enumerate(list_hopping_dicts):
            for j, hopping_dict_j in enumerate(list_hopping_dicts):
                if i > j:
                    if pbc_check(hopping_dict_i, hopping_dict_j):
                        idx_to_remove.append(j)


    
    
    list_hopping_dicts = np.array(list_hopping_dicts)
    
    filtered_hoppings = np.delete(list_hopping_dicts, idx_to_remove)
    filtered_hoppings = filtered_hoppings.tolist()  # Convert back to list
    renumber_hoppings(filtered_hoppings)
    return filtered_hoppings

def remove_hoppings(hoppings, lvl, orb_idx):
    '''
    Args: 
        hoppings (list): List of dictonaries containing hoppings.
        lvl (int): Integer of lvl to be removed.
    
    Returns:
        hoppings_cleared (list): List of dictionaries describing hoppings, where the ones with the lvl index are removed.
    '''
    hoppings_cleared = [el for el in hoppings if (el['LVL_IDX'] != lvl and el['initial_orb'] == orb_idx)]
    hoppings_cleared = clean_hoppings(hoppings_cleared, st.session_state.SU2)
    return hoppings_cleared     

def plot_hoppings(nn_lvl, orbital_idx, show_circle=True, show_all_hoppings=True, edit_mode = False):
    '''
    Plots the hoppings visualization using positions computed from the main_return function.
    Also plots dashed lines between the center orbital and its hopping partners.
    Optionally, shows all hoppings stored in st.session_state.HOPPINGS, independent of nn_lvl and orbital_idx.
    Additionally, plots the lattice vectors as a grid using dashed lines.

    Args:
        nn_lvl (int): The nearest neighbor level.
        orbital_idx (int): The orbital index.
        show_circle (bool): Whether to show the circle. Default is True.
        show_all_hoppings (bool): Whether to show all hoppings, ignoring nn_lvl and orbital_idx.
    '''
    labels, positions, center_label, center_pos, level_label, level_pos, distance = main_return(nn_lvl, orbital_idx)
    
    # Create a label-to-position lookup for efficiency
    label_to_pos = {label: pos for label, pos in zip(labels, positions)}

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
    
    def get_position(label):
        return label_to_pos.get(label)
    
    def plot_lattice_grid(ax):
        uc_vec_a, uc_vec_b, _ = get_unit_vecs()
        Lx, Ly = get_lattice_size()
        for ix in range(Lx + 1):
            for iy in range(Ly + 1):
                origin = ix * uc_vec_a + iy * uc_vec_b
                if ix < Lx:
                    end_a = (ix + 1) * uc_vec_a + iy * uc_vec_b
                    ax.plot([origin[0], end_a[0]], [origin[1], end_a[1]], linestyle=':', color='black', alpha=0.3, linewidth=0.5)
                if iy < Ly:
                    end_b = ix * uc_vec_a + (iy + 1) * uc_vec_b
                    ax.plot([origin[0], end_b[0]], [origin[1], end_b[1]], linestyle=':', color='black', alpha=0.3, linewidth=0.5)

    def plot_nn_dashed_lines(ax):
        if level_pos.size > 0:
            ax.scatter(level_pos[:, 0], level_pos[:, 1], label="Level Positions", color='white', s=10, marker='x', alpha=0.7 )
            for pos in level_pos:
                ax.plot([center_pos[0], pos[0]], [center_pos[1], pos[1]], linestyle='--', color='gray', linewidth=1)
    
    def plot_hopping_lines(ax, hoppings):
        # Collect unique LVL_IDX for color mapping
        relevant_hops = [hop for hop in hoppings if show_all_hoppings or (hop['initial_orb'] == orbital_idx and hop['LVL_IDX'] == nn_lvl)]
        if not relevant_hops:
            return
        unique_lvls = sorted(set(hop['LVL_IDX'] for hop in relevant_hops))
        lvl_colors = plt.cm.viridis(np.linspace(0, 1, max(len(unique_lvls), 1)))
        lvl_to_color = dict(zip(unique_lvls, lvl_colors))
        
        def get_hopping_color(lvl):
            return lvl_to_color.get(lvl)
        
        for hop in hoppings:
            if not show_all_hoppings and (hop['initial_orb'] != orbital_idx or hop['LVL_IDX'] != nn_lvl):
                continue
            if edit_mode and not hop.get('edit', False):
                continue
            init_label = (hop['initial_orb'], center_label[1], center_label[2])
            final_label = (hop['final_orb'], center_label[1] + hop['delta'][0], center_label[2] + hop['delta'][1])
            init_pos = get_position(init_label)
            final_pos = get_position(final_label)
            if init_pos is not None and final_pos is not None:
                color = get_hopping_color(hop['LVL_IDX'])
                ax.plot([init_pos[0], final_pos[0]], [init_pos[1], final_pos[1]], color=color, linewidth=1, alpha=0.7)
                
    def plot_orbitals(ax):
        unique_orbs = sorted(set(label[0] for label in labels))
        orb_colors = plt.cm.tab10(np.linspace(0, 1, len(unique_orbs)))
        orb_to_color = dict(zip(unique_orbs, orb_colors))
        
        def get_orbital_color(orb):
            return orb_to_color.get(orb)
        
        for orb in unique_orbs:
            col = get_orbital_color(orb)
            mask = np.array([label[0] == orb for label in labels])
            ax.scatter(positions[mask, 0], positions[mask, 1], color=col, label=f"Orbital {orb}")
    
    
    fig, ax = plt.subplots()
    set_plot_params()
    
    # Plot all lattice positions with different colors for different orbitals
    plot_orbitals(ax)
    
    if not edit_mode:
        ax.scatter(center_pos[0], center_pos[1], label="Center", s=50, marker='o', edgecolor='red', facecolor='none')
        plot_nn_dashed_lines(ax)
        
    plot_lattice_grid(ax)
    
    uc_orb_labels, uc_orb_pos, _ = get_orbitals()
    hoppings = st.session_state.get("HOPPINGS", [])
    # Filter out chemical potentials
    hoppings = [hop for hop in hoppings if not hop.get('chem_pot', False)]
    if edit_mode:
        show_all_hoppings = True
    plot_hopping_lines(ax, hoppings)
    
    if not edit_mode:
        if show_circle:
            circle1 = plt.Circle((center_pos[0], center_pos[1]), distance, color='r', fill=False, linestyle='--', alpha=0.5)
            ax.add_patch(circle1)
    
    ax.set_aspect("equal")
    ax.tick_params(axis='both', which='both', direction='in', top=True, right=True, bottom=True, left=True)
    st.pyplot(fig)
    plt.close(fig)

def print_hoppings(hoppings, show_hopping_t = False, chem_pot = False):
    '''
    Args:
        hoppings (list): List of dictionaries, describing hoppings. The following `keys` are available: `LVL_IDX`, `index`, `initial_orb`, `final_orb`, `initial_spin`, `final_spin`, `delta`, `real_t`, `imag_t`.
    '''
    def is_chem_pot_term(hop1):
        orb_check = hop1["initial_orb"] == hop1["final_orb"]
        spin_check = hop1["initial_spin"] == hop1["final_spin"]
        delta_check = hop1["delta"][0] == 0 and hop1["delta"][1] == 0

        return orb_check * spin_check * delta_check

    if not chem_pot:
        # Filter out chemical potentials based on the chem_pot flag
        non_chem_pot_hoppings = [el for el in hoppings if not el.get('chem_pot', False)]
        
        # Collect unique initial_orbs and sort them
        initial_orbs = sorted(set(el['initial_orb'] for el in non_chem_pot_hoppings if 'initial_orb' in el))
        
        for orb in initial_orbs:
            st.markdown(f"### Orbital {orb}")
            
            # Collect unique LVL_IDX for this orb and sort them
            lvls = sorted(set(el['LVL_IDX'] for el in non_chem_pot_hoppings if 'LVL_IDX' in el and el['initial_orb'] == orb))
            
            for lvl in lvls:
                with st.expander(f"NN Level {lvl}"):
                    # Filter hoppings for this orb and lvl
                    filtered_hoppings = [el for el in non_chem_pot_hoppings if el['initial_orb'] == orb and el['LVL_IDX'] == lvl]
                    
                    for el in filtered_hoppings:
                        if not is_chem_pot_term(el):
                            if show_hopping_t:
                                    st.write(
                                        f"idx={el['index']}| orb({el['initial_orb']},{el['final_orb']}) | spin({el['initial_spin']},{el['final_spin']}) | delta={el['delta']} | t={el['real_t']}+{el['imag_t']}j"
                                    )
                            else:
                                st.write(
                                    f"idx={el['index']}| orb({el['initial_orb']},{el['final_orb']}) | spin({el['initial_spin']},{el['final_spin']}) | delta={el['delta']}"
                                )
    else:
        for el in hoppings:
            if is_chem_pot_term(el):
                st.write(f"idx={el['index']}| orb({el['initial_orb']},{el['final_orb']}) | spin({el['initial_spin']},{el['final_spin']}) | delta={el['delta']} | t={el['real_t']}+{el['imag_t']}j")

def one_hopping_string(hop, show_hopping_t = False):
    if show_hopping_t:
            return f"idx={hop['index']}| orb({hop['initial_orb']},{hop['final_orb']}) | spin({hop['initial_spin']},{hop['final_spin']}) | delta={hop['delta']} | t={hop['real_t']}+{hop['imag_t']}j"
    else:
            return f"idx={hop['index']}| orb({hop['initial_orb']},{hop['final_orb']}) | spin({hop['initial_spin']},{hop['final_spin']}) | delta={hop['delta']}"


###-----END_HOPPING_TOOLS-----###
#%% ###-----HOPPINGS_MAIN-----### #Renders Hopping Step in Streamlit App


def set_pbc():
   #st.write("Do you want to consider periodic boundary or open boundary conditions?")
    
    bcs = ["Open", "Periodic"]
    current_index = bcs.index(st.session_state.PBC)
    
    pbc_selected = st.radio("Not Implemented yet:",options=bcs, index=current_index, disabled=True)
    st.session_state.PBC = pbc_selected
    
    match st.session_state.PBC:
        case("Open"):
            st.session_state.BC_BOOL = False
        case("Periodic"):
            st.session_state.BC_BOOL = True



def main_return(lvl, orb_idx):
    '''
    Returns:
        tuple: A tuple containing:
            - labels (list): List of tuples, each (orbital_idx, ix, iy), where
                `orbital_idx` is the index of an orbital in a unit cell, and `ix`, `iy`
                are the unit cell indices.
            - positions (list): List of numpy.ndarray vectors giving the 2D or 3D
                positions of each lattice site.
            - center_label (tuple): A tuple of (orbital_idx, unit_cell_idx1, unit_cell_idx2)
                identifying the center orbital and its unit cell.
            - center_pos (numpy.ndarray): A 3D vector representing the position of the center orbital.
            - group_labels (list): List of site labels, each a tuple (orbital_idx, ix, iy).
            - group_positions (numpy.ndarray): Array of position vectors, with shape (n, d) where
                n is the number of sites in the group and d is the vector dimension (e.g., 2 or 3).    
            - distance (float): Is equivalent to the distance.
    '''
    
    uc_vec_a , uc_vec_b, uc_vec_c = get_unit_vecs()
    uc_orb_labels, uc_orb_pos, list_orbital_dicts = get_orbitals()
    Lx, Ly = get_lattice_size()

    #Calculate all positions
    labels, positions = get_lattice_sites(Lx, Ly, uc_vec_a, uc_vec_b,uc_vec_c, uc_orb_pos)

    center_label, center_pos = center_init(Lx, Ly, uc_vec_a, uc_vec_b, uc_vec_c, uc_orb_pos, orb_idx)

    distances = calc_all_distances(Lx, Ly, center_label,center_pos, labels, positions)
    keys, groups = group_by_distance(distances)
    
    level_label, level_pos = get_level_positions(groups, keys, level = lvl)
    
    distance = keys[lvl]
    
    return labels, positions, center_label, center_pos, level_label, level_pos, distance 


def plot_hoppings_3D(nn_lvl, orbital_idx, show_circle=True, show_all_hoppings=True, edit_mode=False):
    """Render a 3D visualization of lattice hoppings using Plotly."""
    import plotly.graph_objects as go

    labels, positions, center_label, center_pos, level_label, level_pos, distance = main_return(nn_lvl, orbital_idx)
    uc_vec_a, uc_vec_b, uc_vec_c = get_unit_vecs()
    Lx, Ly = get_lattice_size()

    positions = np.asarray(positions, dtype=float)
    center_pos = np.asarray(center_pos, dtype=float)
    level_pos = np.asarray(level_pos, dtype=float)
    label_to_pos = {label: np.asarray(pos, dtype=float) for label, pos in zip(labels, positions)}

    fig = go.Figure()

    bounding_points: list[np.ndarray] = []

    def _collect_points(arr: np.ndarray | None):
        if arr is None:
            return
        arr = np.asarray(arr, dtype=float)
        if arr.size:
            bounding_points.append(arr.reshape(-1, 3))

    _collect_points(positions)
    _collect_points(center_pos)
    _collect_points(level_pos)
    _collect_points(np.vstack([np.zeros(3), uc_vec_a, uc_vec_b, uc_vec_c]))

    # Plot orbitals grouped by label
    unique_orbs = sorted({label[0] for label in labels})
    if unique_orbs:
        cmap_orb = mpl.cm.get_cmap('tab10', max(len(unique_orbs), 1))
        for idx, orb in enumerate(unique_orbs):
            orb_positions = np.array([pos for label, pos in zip(labels, positions) if label[0] == orb])
            if orb_positions.size == 0:
                continue
            fig.add_trace(go.Scatter3d(
                x=orb_positions[:, 0],
                y=orb_positions[:, 1],
                z=orb_positions[:, 2],
                mode='markers',
                marker=dict(size=4, color=mpl.colors.to_hex(cmap_orb(idx))),
                name=f"Orbital {orb}",
                opacity=0.85,
            ))

    # Highlight center orbital
    fig.add_trace(go.Scatter3d(
        x=[center_pos[0]],
        y=[center_pos[1]],
        z=[center_pos[2]],
        mode='markers',
        marker=dict(size=11, color='#E63946', symbol='circle-open'),
        name="Center site",
    ))

    # Plot nearest-neighbour markers and connections
    if not edit_mode and level_pos.size > 0:
        level_pos_arr = np.atleast_2d(level_pos)
        fig.add_trace(go.Scatter3d(
            x=level_pos_arr[:, 0],
            y=level_pos_arr[:, 1],
            z=level_pos_arr[:, 2],
            mode='markers',
            marker=dict(size=8, color='#F9C80E', symbol='diamond'),
            name=f"Level {nn_lvl} sites",
            opacity=0.95,
        ))
        conn_x, conn_y, conn_z = [], [], []
        for pos in level_pos_arr:
            conn_x.extend([center_pos[0], pos[0], None])
            conn_y.extend([center_pos[1], pos[1], None])
            conn_z.extend([center_pos[2], pos[2], None])
        fig.add_trace(go.Scatter3d(
            x=conn_x,
            y=conn_y,
            z=conn_z,
            mode='lines',
            line=dict(color='#F8961E', width=2.5, dash='dash'),
            name="Center → NN",
            opacity=0.7,
        ))

    # Lattice grid (projected from unit vectors)
    grid_x, grid_y, grid_z = [], [], []
    if Lx > 0 and Ly > 0:
        if Lx * Ly <= 400:
            for ix in range(Lx):
                for iy in range(Ly):
                    origin = ix * uc_vec_a + iy * uc_vec_b
                    corners = np.array([
                        origin,
                        origin + uc_vec_a,
                        origin + uc_vec_a + uc_vec_b,
                        origin + uc_vec_b,
                        origin
                    ])
                    grid_x.extend(np.concatenate([corners[:-1, 0], [None]]))
                    grid_y.extend(np.concatenate([corners[:-1, 1], [None]]))
                    grid_z.extend(np.concatenate([corners[:-1, 2], [None]]))
                    _collect_points(corners)
        else:
            origin = np.zeros(3)
            corners = np.array([
                origin,
                Lx * uc_vec_a,
                Lx * uc_vec_a + Ly * uc_vec_b,
                Ly * uc_vec_b,
                origin
            ])
            grid_x.extend(np.concatenate([corners[:-1, 0], [None]]))
            grid_y.extend(np.concatenate([corners[:-1, 1], [None]]))
            grid_z.extend(np.concatenate([corners[:-1, 2], [None]]))
            _collect_points(corners)
    if grid_x:
        fig.add_trace(go.Scatter3d(
            x=grid_x,
            y=grid_y,
            z=grid_z,
            mode='lines',
            line=dict(color='black', width=1, dash='dot'),
            opacity=0.25,
            showlegend=False,
        ))

    # Unit vectors for reference
    fig.add_trace(go.Scatter3d(
        x=[0, uc_vec_a[0]],
        y=[0, uc_vec_a[1]],
        z=[0, uc_vec_a[2]],
        mode='lines',
        line=dict(color='red', width=4),
        name='a-vector',
    ))
    fig.add_trace(go.Scatter3d(
        x=[0, uc_vec_b[0]],
        y=[0, uc_vec_b[1]],
        z=[0, uc_vec_b[2]],
        mode='lines',
        line=dict(color='green', width=4),
        name='b-vector',
    ))
    fig.add_trace(go.Scatter3d(
        x=[0, uc_vec_c[0]],
        y=[0, uc_vec_c[1]],
        z=[0, uc_vec_c[2]],
        mode='lines',
        line=dict(color='blue', width=4),
        name='c-vector',
    ))

    # Optional distance circle (drawn in plane spanned by a and b)
    try:
        level_distance = float(distance)
    except (TypeError, ValueError):
        level_distance = None
    if show_circle and not edit_mode and level_distance and level_distance > 0:
        u = uc_vec_a.astype(float)
        u_norm = np.linalg.norm(u)
        if u_norm > 1e-12:
            u /= u_norm
            v = uc_vec_b.astype(float) - np.dot(uc_vec_b, u) * u
            v_norm = np.linalg.norm(v)
            if v_norm < 1e-12:
                fallback = uc_vec_c if np.linalg.norm(uc_vec_c) > 1e-12 else np.array([0.0, 0.0, 1.0])
                v = np.cross(u, fallback)
                v_norm = np.linalg.norm(v)
            if v_norm > 1e-12:
                v /= v_norm
                theta = np.linspace(0, 2 * np.pi, 200)
                circle_pts = center_pos + level_distance * (np.outer(np.cos(theta), u) + np.outer(np.sin(theta), v))
                _collect_points(circle_pts)
                fig.add_trace(go.Scatter3d(
                    x=circle_pts[:, 0],
                    y=circle_pts[:, 1],
                    z=circle_pts[:, 2],
                    mode='lines',
                    line=dict(color='#E63946', width=2, dash='dash'),
                    name='Distance circle',
                    opacity=0.5,
                ))

    # Plot hoppings
    hoppings = st.session_state.get("HOPPINGS", [])
    # Filter out chemical potentials
    hoppings = [hop for hop in hoppings if not hop.get('chem_pot', False)]
    if edit_mode:
        show_all_hoppings = True
    relevant_hops = []
    for hop in hoppings:
        if edit_mode and not hop.get('edit', False):
            continue
        if not show_all_hoppings and (hop['initial_orb'] != orbital_idx or hop['LVL_IDX'] != nn_lvl):
            continue
        relevant_hops.append(hop)

    if relevant_hops:
        unique_lvls = sorted({hop['LVL_IDX'] for hop in relevant_hops})
        cmap_lvl = mpl.cm.get_cmap('viridis', max(len(unique_lvls), 1))
        for idx, lvl in enumerate(unique_lvls):
            lvl_hops = [hop for hop in relevant_hops if hop['LVL_IDX'] == lvl]
            xs, ys, zs = [], [], []
            segment_points = []
            for hop in lvl_hops:
                init_label = (hop['initial_orb'], center_label[1], center_label[2])
                delta_vec = np.asarray(hop.get('delta', [0, 0])).astype(int)
                dx = int(delta_vec[0]) if delta_vec.size > 0 else 0
                dy = int(delta_vec[1]) if delta_vec.size > 1 else 0
                final_label = (hop['final_orb'], center_label[1] - dx, center_label[2] - dy)

                init_pos = label_to_pos.get(init_label)
                final_pos = label_to_pos.get(final_label)
                if init_pos is None or final_pos is None:
                    continue

                xs.extend([init_pos[0], final_pos[0], None])
                ys.extend([init_pos[1], final_pos[1], None])
                zs.extend([init_pos[2], final_pos[2], None])
                segment_points.append(init_pos)
                segment_points.append(final_pos)

            if xs:
                if segment_points:
                    _collect_points(np.vstack(segment_points))
                fig.add_trace(go.Scatter3d(
                    x=xs,
                    y=ys,
                    z=zs,
                    mode='lines',
                    line=dict(color=mpl.colors.to_hex(cmap_lvl(idx)), width=4 if edit_mode else 3),
                    name=f"Hoppings lvl {lvl}",
                    opacity=0.9,
                ))

    scene_axis_template = dict(showgrid=True, zeroline=False, showbackground=False)
    axis_limits = None
    if bounding_points:
        all_pts = np.vstack(bounding_points)
        if all_pts.size:
            mins = np.min(all_pts, axis=0)
            maxs = np.max(all_pts, axis=0)
            max_range = float(np.max(maxs - mins))
            if not np.isfinite(max_range) or max_range < 1e-9:
                max_range = 1.0
            half_range = max_range / 2.0
            center_bounds = (maxs + mins) / 2.0
            axis_limits = [
                [center_bounds[0] - half_range, center_bounds[0] + half_range],
                [center_bounds[1] - half_range, center_bounds[1] + half_range],
                [center_bounds[2] - half_range, center_bounds[2] + half_range],
            ]

    xaxis = dict(scene_axis_template, title="X")
    yaxis = dict(scene_axis_template, title="Y")
    zaxis = dict(scene_axis_template, title="Z")
    if axis_limits is not None:
        xaxis['range'], yaxis['range'], zaxis['range'] = axis_limits

    fig.update_layout(
        template="plotly_white",
        title=f"Hoppings 3D view • orbital {orbital_idx} • level {nn_lvl}",
        height=820,
        margin=dict(l=30, r=30, t=80, b=60),
        legend=dict(orientation="h", yanchor="bottom", y=1.02, xanchor="center", x=0.5),
        scene=dict(
            xaxis=xaxis,
            yaxis=yaxis,
            zaxis=zaxis,
            aspectmode="cube",
            camera=dict(eye=dict(x=1.35, y=1.45, z=1.1)),
        ),
    )
    st.plotly_chart(fig, use_container_width=True)


def render_regular_hoppings():
    col1, col2 = st.columns([1,1])
    with col1:
        st.markdown("----")
        set_pbc()
        st.markdown("----")
        num_obs = len(st.session_state.orbitals)
        st.number_input("Orbital:", min_value=0, step=1, max_value= num_obs-1 , key="ORBITAL_IDX")
        st.number_input("Nearest-Neighbour Level:", min_value=0, step=1, key="NN_LVL") #TODO: hier fehlt noch ein Max Value!

        
        #For jedes orbtial: Mach szg ein fenster?

        if st.button(f"Add hoppings for NN-LVL {st.session_state.NN_LVL}"):
            labels, pos, cent_label, cent_pos, lvl_label, lvl_pos, distance = main_return(st.session_state.NN_LVL, st.session_state.ORBITAL_IDX)
            st.session_state.HOPPINGS = generate_hoppings(cent_label, lvl_label, st.session_state.NXT_HOPP_INDEX, st.session_state.HOPPINGS)
            #print(st.session_state)
        

        if st.button(f"Remove hoppings Orbital {st.session_state.ORBITAL_IDX}, NN_LVL {st.session_state.NN_LVL} "):
            st.session_state.HOPPINGS = remove_hoppings(st.session_state.HOPPINGS, st.session_state.NN_LVL, st.session_state.ORBITAL_IDX)

        if st.button("Reset hoppings"):
            st.session_state.HOPPINGS = []
            st.rerun()
            
        #TODO: REMOVE, this is for bugfixing only
        # if st.button("clean terminal"):
        #     print("\n\n\n\n\n")

        if st.session_state.HOPPINGS != None:
            print_hoppings(st.session_state.HOPPINGS, chem_pot=False)
        
        with col2:
            st.subheader("Hopping Visualization")
            col1, col2, col3 = st.columns([1,1,1])
            with col1:
                st.checkbox("Show all hoppings", key="SHOW_ALL_HOPPINGS", value=True)
            with col2:    
                st.checkbox("Show circle", key="SHOW_CIRCLE", value=True)
            with col3:
                # use dict-style access because the key starts with a digit
                st.session_state['3d_view'] = st.checkbox("3D view", value=st.session_state.get('3d_view', False))
                
            if st.session_state['3d_view']:
                plot_hoppings_3D(
                    st.session_state.NN_LVL,
                    st.session_state.ORBITAL_IDX,
                    show_circle=st.session_state.SHOW_CIRCLE,
                    show_all_hoppings=st.session_state.SHOW_ALL_HOPPINGS,
                    edit_mode=st.session_state.get("EDITING_MODE", False),
                )
            else:
                plot_hoppings( st.session_state.NN_LVL, st.session_state.ORBITAL_IDX, show_circle=st.session_state.SHOW_CIRCLE, show_all_hoppings=st.session_state.SHOW_ALL_HOPPINGS)



   
    
    
    # for ORBITAL_IDX in range(len(st.session_state.orbitals)):
    #     l
    #     
    
    # st.session_state.HOPPINGS = clean_hoppings(st.session_state.HOPPINGS, SU2)
    

    
    
   
    # with col1:
    #     


###-----END_HOPPINGS_MAIN-----###

#%% ###-----EDIT_HOPPINGS-----### #Renders the Hopping Strength Editing Step in Streamlit App

def edit_selected():
    def finish_editing():
        # This is a proper callback: only updates state, no rendering.
        st.session_state.EDITING_MODE = False

    hoppings = st.session_state.HOPPINGS
    selected_hoppings = [h for h in hoppings if h.get('edit', False)]

    if not selected_hoppings:
        st.info("No hoppings selected for editing.")
        if st.button("Back to Selection", on_click=finish_editing):
            st.rerun()
    else:
        cols = st.columns([1, 2])
        with cols[0]:
            st.subheader("Edit Selected Hoppings")
            initial_orbs = sorted(set(h['initial_orb'] for h in selected_hoppings))
            orb_tabs = st.tabs([f"Orbital {orb}" for orb in initial_orbs])
            for orb_idx, orb in enumerate(initial_orbs):
                with orb_tabs[orb_idx]:
                    lvls = sorted(set(h['LVL_IDX'] for h in selected_hoppings if h['initial_orb'] == orb))
                    lvl_tabs = st.tabs([f"Level {lvl}" for lvl in lvls])
                    for lvl_idx, lvl in enumerate(lvls):
                        with lvl_tabs[lvl_idx]:
                            spins = sorted(set(h['initial_spin'] for h in selected_hoppings if h['initial_orb'] == orb and h['LVL_IDX'] == lvl))
                            spin_tabs = st.tabs([f"Inital spin {spin}" for spin in spins])
                            for spin_idx, spin in enumerate(spins):
                                with spin_tabs[spin_idx]:
                                    for i, h in enumerate(hoppings):
                                        if h.get('edit', False) and h['initial_orb'] == orb and h['LVL_IDX'] == lvl and h['initial_spin'] == spin:
                                            with st.expander(f"{one_hopping_string(h, show_hopping_t=True)}", expanded=False):
                                                real_t = st.number_input("Real part of t", value=h.get('real_t', 0.0), key=f"real_t_{i}", format="%.4f")
                                                imag_t = st.number_input("Imag part of t", value=h.get('imag_t', 0.0), key=f"imag_t_{i}", format="%.4f")
                                                # Update the values in session state
                                                h['real_t'] = real_t
                                                h['imag_t'] = imag_t
            st.divider()
            if st.button("Finish EDITING HOPPINGS", on_click=finish_editing):
                st.rerun()
        with cols[1]:
            st.session_state.SHOW_CIRCLE = False
            st.session_state.SHOW_ALL_HOPPINGS = True
            plot_hoppings( st.session_state.NN_LVL, st.session_state.ORBITAL_IDX, show_circle=st.session_state.SHOW_CIRCLE, show_all_hoppings=st.session_state.SHOW_ALL_HOPPINGS)

def advanced_print_hoppings(hoppings, show_hopping_t = False):
    '''
    Args:
        hoppings (list): List of dictionaries, describing hoppings. The following `keys` are available: `LVL_IDX`, `index`, `initial_orb`, `final_orb`, `initial_spin`, `final_spin`, `delta`, `real_t`, `imag_t`, `edit`.
    '''

    # Filter out chemical potentials based on the chem_pot flag
    non_chem_pot_hoppings = [el for el in hoppings if not el.get('chem_pot', False)]

    def handle_batch_checkbox(key, hopping_list, button_text, orb=None, lvl=None):
        
        #A initialisiere checkbox
        all_checked = all(el['edit'] for el in hopping_list)
        match button_text:
            case("orb"):
                button_text = f"Select/Deselect all hoppings for orbital {orb}"
            case("lvl"):
                button_text = f"Select/Deselect all hoppings for Level {lvl}"
                
        if st.button(label=button_text, key=key):
            if all_checked:
                for el in hopping_list:
                    el['edit'] = False
            else:
                for el in hopping_list:
                    el['edit'] = True

    
    
    def print_single_hopping(lvl_hoppings, show_hopping_t):
        for el in lvl_hoppings:
            col1, col2 = st.columns([1, 5])
            with col1:
                checkbox_key = f"edit_hop_{el['index']}"
                # Read the checkbox value and update the state directly
                new_value = st.checkbox("EDIT", value=el.get('edit', False), key=checkbox_key)
                el['edit'] = new_value
            with col2:
                if show_hopping_t:
                    st.markdown(
                        f"**idx={el['index']}| orb({el['initial_orb']},{el['final_orb']}) | spin({el['initial_spin']},{el['final_spin']}) | delta={el['delta']} | t={el['real_t']}+{el['imag_t']}j**"
                    )
                else:
                    st.markdown(
                        f"**idx={el['index']}| orb({el['initial_orb']},{el['final_orb']}) | spin({el['initial_spin']},{el['final_spin']}) | delta={el['delta']}**"
                    )

    initial_orbs = sorted(set(el['initial_orb'] for el in non_chem_pot_hoppings))

    if not initial_orbs:
        st.info("No hoppings available to display.")
        return

    for orb in initial_orbs:
        orb_hoppings = [el for el in non_chem_pot_hoppings if el['initial_orb'] == orb]
        orb_batch_key = f"batch_orb_{orb}"


        container0 =st.container(border=True)
        with container0:
            container1= st.container(border=True)
            with container1:
                col1, col2 = st.columns([1, 1])
                with col1:
                    st.markdown(f"### Orbital {orb}")
                with col2:
                    handle_batch_checkbox(orb_batch_key, orb_hoppings, button_text="orb", orb=orb)
            
            # Collect unique LVL_IDX for this orb and sort them
            lvls = sorted(set(el['LVL_IDX'] for el in orb_hoppings))
            
            for lvl in lvls:
                container2= st.container(border=True)
                # Filter hoppings for this orb and lvl
                lvl_hoppings = [el for el in orb_hoppings if el['LVL_IDX'] == lvl]
                with container2:
                    lvl_batch_key = f"batch_orb_{orb}_lvl_{lvl}"
                    handle_batch_checkbox(lvl_batch_key, lvl_hoppings, button_text="lvl", orb=orb, lvl=lvl)
                    with st.expander(f"NN Level {lvl}"):
                        print_single_hopping(lvl_hoppings, show_hopping_t)

def render_edit_hoppings():
    '''
    New step, that enables editing of hoppings, to be precise hopping strength!
    
    Currently edited hopping is visualized in plot.
    Gives possibility to overwrite hoppings via some "edit" button, which will open st interface, which will on close store to correct value in set_hoppings (referenced, e.g. by some key or something else.)
    
    

    #Description of layout:
    On the right: Plot the hopping, which is currently edited!
    On the left: Panel for editing hoppings.
    
    How should the panel for editing hoppings look like?
    Well it should have a button for detecting double hoppings ==> It should then detect dobule hoppings and ask, if one wants to simplify them. (They should be plotted).
    
    It should be easy to edit the hopping strength of several hoppings at once:
    ==> (Checkbox, and all with the checkbox will be chosen!) ==> Plot which ones are checked!
        - a) choose on orbital level:
        - b) choose on nn-level
        "Advanced editor": einfach irgendwie so ein textfeld, wo man was reinschreiben kann? Also code... Eventuell schon some vorgefertigter code!
    
    It should be also possible to edit hoppings with just one click!
    ==> this should be second edit mode! 
    
    FOR ALL: It should be possible to use the save_eval for all text_inputs!
    '''
    if st.session_state.EDITING_MODE == False:
        col1, col2 = st.columns([1,2])
        with col1:
            if st.session_state.HOPPINGS != None:
                advanced_print_hoppings(st.session_state.HOPPINGS, show_hopping_t=True)
            st.markdown("----")
            if st.button("START EDITING HOPPINGS"):
                st.session_state.EDITING_MODE = True
                st.rerun()


            
        
        with col2:
            st.session_state.SHOW_ALL_HOPPINGS = True
            st.session_state.SHOW_CIRCLE = False
            plot_hoppings( st.session_state.NN_LVL, st.session_state.ORBITAL_IDX, show_circle=st.session_state.SHOW_CIRCLE, show_all_hoppings=st.session_state.SHOW_ALL_HOPPINGS, edit_mode=True)

    else:
        st.markdown("----")
        st.markdown("Welcome to editing mode!")
        edit_selected()


        
    return None

#%% #-----Chemical Potential-----# #Renders Chemical Potential Step in Streamlit App
def render_chemical_potential():
    """
    Renders the UI for managing chemical potentials for orbitals in a Streamlit app.
    Allows users to select an orbital, add a chemical potential, edit existing ones, and visualize them.
    """
    # Check if orbitals are available
    if not hasattr(st.session_state, 'orbitals') or not st.session_state.orbitals:
        st.error("No orbitals available. Please initialize orbitals first.")
        return

    num_obs = len(st.session_state.orbitals)
    col1, col2 = st.columns([1, 2])

    with col1:
        st.subheader("Chemical Potential Settings")
        # Orbital selection with validation
        orbital_idx = st.number_input(
            "Select Orbital",
            min_value=0,
            max_value=num_obs - 1,
            step=1,
            value=st.session_state.get("ORBITAL_IDX", 0),
            key="ORBITAL_IDX",
            help="Choose the orbital index for chemical potential configuration."
        )

        # Initialize session state variables if not present
        if not hasattr(st.session_state, 'HOPPINGS'):
            st.session_state.HOPPINGS = []
        if not hasattr(st.session_state, 'EDIT_CHEMICAL_POTENTIAL'):
            st.session_state.EDIT_CHEMICAL_POTENTIAL = False
        if not hasattr(st.session_state, 'NXT_HOPP_INDEX'):
            st.session_state.NXT_HOPP_INDEX = 0
        if not hasattr(st.session_state, 'NN_LVL'):
            st.session_state.NN_LVL = 0  # Default value, adjust as needed
        
        

        # Add chemical potential button
        if not st.session_state.EDIT_CHEMICAL_POTENTIAL:
            if st.button(f"Add Chemical Potential for Orbital {orbital_idx}", key="add_chem_pot"):
                try:
                    labels, pos, cent_label, cent_pos, lvl_label, lvl_pos, distance = main_return(
                        st.session_state.NN_LVL, orbital_idx
                    )
                    st.session_state.HOPPINGS = generate_hoppings(
                        cent_label,
                        cent_label,
                        st.session_state.NXT_HOPP_INDEX,
                        st.session_state.HOPPINGS,
                        chem_pot=True
                    )
                    st.rerun()
                except Exception as e:
                    st.error(f"Error adding chemical potential: {str(e)}")

            # Display existing chemical potentials
            chem_pots = [h for h in st.session_state.HOPPINGS if h.get('chem_pot', False)]
            if chem_pots:
                st.write("**Current Chemical Potentials**")
                for i, hop in enumerate(chem_pots):
                    st.write(f"Hopping #{i}: Orbital {hop['initial_orb']}, "
                            f"μ = {hop['real_t']:.4f} + {hop['imag_t']:.4f}i")
            else:
                st.info("No chemical potentials defined yet.")

            # Edit button
            cola, colb = st.columns([1, 1])
            with cola:
                if st.button("Reset Chemical Potentials"):
                    
                    #Remove all chemical potentials: Simply overwrite the hoppings list with only non-chem_pot entries
                    st.session_state.HOPPINGS = [h for h in st.session_state.HOPPINGS if not h.get('chem_pot', False)]
                    st.rerun()
            with colb:
                if st.button("Edit Chemical Potential", key="edit_chem_pot"):
                    st.session_state.EDIT_CHEMICAL_POTENTIAL = True
                    st.rerun()

        # Edit mode
        if st.session_state.EDIT_CHEMICAL_POTENTIAL:
            edit_chemical_potential()

    with col2:
        st.subheader("Chemical Potential Visualization")
        if st.session_state.HOPPINGS:
            max_lvl = max((h['LVL_IDX'] for h in st.session_state.HOPPINGS), default=st.session_state.NN_LVL)
            plot_hoppings(
                max_lvl,
                orbital_idx,
                show_circle=False,
                show_all_hoppings=True,
                edit_mode=st.session_state.EDIT_CHEMICAL_POTENTIAL,
            )
        else:
            st.info("No hoppings to visualize.")

def edit_chemical_potential():
    """
    Edits chemical potentials for selected hoppings marked with chem_pot=True.
    """
    hoppings = st.session_state.HOPPINGS
    chem_pots = [h for h in hoppings if h.get('chem_pot', False)]

    if not chem_pots:
        st.info("No chemical potentials available for editing.")
    else:
        st.subheader("Edit Chemical Potentials")
        initial_orbs = sorted(set(h['initial_orb'] for h in chem_pots))
        orb_tabs = st.tabs([f"Orbital {orb}" for orb in initial_orbs])
        for orb_idx, orb in enumerate(initial_orbs):
            with orb_tabs[orb_idx]:
                for i, h in enumerate(hoppings):
                    if h.get('chem_pot', False) and h['initial_orb'] == orb:
                        with st.expander(f"Editing Chemical Potential #{i}", expanded=True):
                            real_t = st.number_input(
                                "Real part of μ",
                                value=h.get('real_t', 0.0),
                                key=f"real_t_chem_{i}",
                                format="%.4f"
                            )
                            imag_t = st.number_input(
                                "Imag part of μ",
                                value=h.get('imag_t', 0.0),
                                key=f"imag_t_chem_{i}",
                                format="%.4f"
                            )
                            # Update the values in session state
                            h['real_t'] = real_t
                            h['imag_t'] = imag_t

    def finish_editing():
        st.session_state.EDIT_CHEMICAL_POTENTIAL = False

    if st.button("Finish Editing Chemical Potentials", on_click=finish_editing, key="finish_chem_edit"):
        st.rerun()

#-----END_CHEMICAL_POTENTIAL-----#
#%% ###-----ADATOM_HOPPINGS-----### #Renders Adatom Hopping Generation Step in Streamlit App

def _ensure_adatom_state_defaults():
    st.session_state.setdefault("ADATOM_HOPPINGS", [])
    st.session_state.setdefault("NXT_ADATOM_HOPP_INDEX", 0)
    st.session_state.setdefault("ADATOM_SELECTION", None)
    st.session_state.setdefault("ADATOM_NN_LVL", 0)


def _collect_adatom_entries():
    adatoms = st.session_state.get("adatoms", {}) or {}
    entries = []
    for cell in sorted(adatoms.keys()):
        group = adatoms[cell]
        for idx, adatom in enumerate(group):
            entries.append((cell, idx, adatom))
    return entries


def _adatom_neighbor_data(level, cell, coord):
    uc_vec_a, uc_vec_b = get_unit_vecs()
    uc_orb_labels, uc_orb_pos, _ = get_orbitals()
    Lx, Ly = get_lattice_size()

    labels, positions = get_lattice_sites(Lx, Ly, uc_vec_a, uc_vec_b, uc_orb_pos)
    center_pos = calc_orb_pos(cell[0], cell[1], uc_vec_a, uc_vec_b, coord)

    distances = []
    for label, pos in zip(labels, positions):
        dist = calc_distance(center_pos, pos, L1=Lx, L2=Ly)
        distances.append((dist, label, pos))
    distances.sort(key=lambda x: x[0])

    if not distances:
        return labels, positions, center_pos, [], np.array([])

    keys, groups = group_by_distance(distances)
    if not keys:
        return labels, positions, center_pos, [], np.array([])

    group_labels, group_positions = get_level_positions(groups, keys, level=level)
    return labels, positions, center_pos, group_labels, group_positions


def _plot_adatom_hopping_scene(center_pos, cell, adatom_label, labels, positions, group_positions, relevant_hoppings):
    fig, ax = plt.subplots()

    # Plot lattice orbitals grouped by index
    orb_to_points = {}
    for label, pos in zip(labels, positions):
        orb_to_points.setdefault(label[0], []).append(pos)
    color_map = plt.cm.tab10(np.linspace(0, 1, max(len(orb_to_points), 1)))
    for color, (orb, pts) in zip(color_map, sorted(orb_to_points.items())):
        pts_arr = np.vstack(pts)
        ax.scatter(pts_arr[:, 0], pts_arr[:, 1], color=color, alpha=0.4, label=f"Orbital {orb}")

    # Highlight selected adatom
    ax.scatter(center_pos[0], center_pos[1], marker="*", s=150, color="red", label=f"Adatom {adatom_label} @ {cell}")

    # Candidate neighbors for current level
    if group_positions is not None and group_positions.size > 0:
        ax.scatter(group_positions[:, 0], group_positions[:, 1], color="green", alpha=0.7, label="Level partners")
        for pos in group_positions:
            ax.plot([center_pos[0], pos[0]], [center_pos[1], pos[1]], linestyle="--", color="gray", linewidth=1)

    # Existing generated hoppings for this adatom
    if relevant_hoppings:
        label_to_pos = {label: pos for label, pos in zip(labels, positions)}
        for hop in relevant_hoppings:
            target_label = (hop['final_orb'], hop['target_cell'][0], hop['target_cell'][1])
            final_pos = label_to_pos.get(target_label)
            if final_pos is None:
                continue
            ax.plot(
                [center_pos[0], final_pos[0]],
                [center_pos[1], final_pos[1]],
                color="orange",
                linewidth=2,
                alpha=0.9,
            )

    ax.set_aspect("equal")
    ax.set_xlabel("x")
    ax.set_ylabel("y")
    ax.set_title("Adatom hopping neighbourhood")
    ax.legend(loc="upper right", fontsize="small")
    st.pyplot(fig)
    plt.close(fig)


def generate_adatom_hoppings(level, cell, adatom):
    _ensure_adatom_state_defaults()

    labels, positions, center_pos, group_labels, group_positions = _adatom_neighbor_data(
        level, cell, np.array(adatom['coord'])
    )

    if group_labels is None or len(group_labels) == 0:
        st.warning("Selected level has no lattice partners for this adatom.")
        return

    label_to_pos = {label: pos for label, pos in zip(labels, positions)}
    Lx, Ly = get_lattice_size()

    start_idx = st.session_state.NXT_ADATOM_HOPP_INDEX
    new_entries = []
    for lab in group_labels:
        target_pos = label_to_pos.get(lab)
        if target_pos is None:
            continue
        delta_vec = np.array([cell[0] - lab[1], cell[1] - lab[2]])
        distance = calc_distance(center_pos, target_pos, L1=Lx, L2=Ly)

        for spin_init in [0, 1]:
            for spin_final in [0, 1]:
                new_entries.append({
                    'index': start_idx,
                    'LVL_IDX': level,
                    'unit_cell': list(cell),
                    'adatom_label': adatom.get('label', 0),
                    'initial_orb': adatom.get('label', 0),
                    'final_orb': lab[0],
                    'initial_spin': spin_init,
                    'final_spin': spin_final,
                    'delta': delta_vec.astype(int),
                    'real_t': 1.0,
                    'imag_t': 0.0,
                    'distance': distance,
                    'target_cell': [lab[1], lab[2]],
                })
                start_idx += 1

    st.session_state.ADATOM_HOPPINGS.extend(new_entries)
    st.session_state.NXT_ADATOM_HOPP_INDEX = start_idx
    st.success(f"Generated {len(new_entries)} hoppings for adatom {adatom.get('label', 0)} at cell {cell}.")


def render_adatom_hoppings():
    """UI step for generating hoppings involving adatoms."""
    st.subheader("Generate Adatom Hoppings")
    _ensure_adatom_state_defaults()

    entries = _collect_adatom_entries()
    if not entries:
        st.info("No adatoms defined in the geometry. Add adatoms before generating hoppings.")
        return

    option_labels = [f"Cell ({cx}, {cy}) • Adatom {atom.get('label', idx)}" for (cx, cy), idx, atom in entries]
    selection = st.selectbox(
        "Select an adatom",
        options=list(range(len(entries))),
        format_func=lambda i: option_labels[i],
        index=st.session_state.get("ADATOM_SELECTION") or 0,
        key="adatom_selectbox",
    )
    st.session_state.ADATOM_SELECTION = selection

    _, _, adatom = entries[selection]
    cell = entries[selection][0]

    level = st.number_input(
        "Nearest-neighbour level",
        min_value=0,
        step=1,
        value=st.session_state.get("ADATOM_NN_LVL", 0),
        key="adatom_nn_level",
    )
    st.session_state.ADATOM_NN_LVL = level

    labels, positions, center_pos, group_labels, group_positions = _adatom_neighbor_data(
        level, cell, np.array(adatom['coord'])
    )
    relevant_hoppings = [
        hop for hop in st.session_state.ADATOM_HOPPINGS
        if hop.get('unit_cell') == list(cell) and hop.get('adatom_label') == adatom.get('label', 0)
    ]

    controls_col, plot_col = st.columns([1, 1])

    with controls_col:
        generate_col, reset_col = st.columns([2, 1])
        with generate_col:
            if st.button("Generate hoppings for selection", key="generate_adatom_hops"):
                generate_adatom_hoppings(level, cell, adatom)
                st.rerun()
        with reset_col:
            if st.button("Clear adatom hoppings", key="clear_adatom_hops"):
                st.session_state.ADATOM_HOPPINGS = []
                st.session_state.NXT_ADATOM_HOPP_INDEX = 0
                st.success("Cleared all adatom hoppings.")

        st.markdown("---")
        hoppings = st.session_state.ADATOM_HOPPINGS
        st.write(f"Stored adatom hoppings: {len(hoppings)}")
        if hoppings:
            max_preview = min(len(hoppings), 25)
            for hop in hoppings[:max_preview]:
                st.write(
                    f"idx={hop['index']} | cell={tuple(hop['unit_cell'])} | adatom={hop['adatom_label']}"
                    f" → orb {hop['final_orb']} | spins ({hop['initial_spin']},{hop['final_spin']})"
                    f" | delta={hop['delta']} | t={hop['real_t']}+{hop['imag_t']}j"
                )
            if len(hoppings) > max_preview:
                st.info(f"Showing first {max_preview} entries out of {len(hoppings)}.")

    with plot_col:
        if labels and positions.size:
            _plot_adatom_hopping_scene(
                center_pos,
                cell,
                adatom.get('label', 0),
                labels,
                positions,
                group_positions if group_positions is not None else np.array([]),
                relevant_hoppings,
            )
        else:
            st.info("No lattice positions available for plotting.")

#%% ###-----EXPORT_ADATOM_HOPPINGS-----### #Renders Export of Adatom Hoppings Step in Streamlit App


def fmt_float(value: float) -> str:
    return format(float(value), ".17f")

def fmt_int(value) -> str:
    return str(int(value))


def export_hoppings():
    """Return hoppings as a plain-text export string."""
    hoppings = st.session_state.get("HOPPINGS", []) or []
    out = io.StringIO()

    # First line: number of hoppings stored
    out.write(f"{len(hoppings)}\n")
    for hop in hoppings:
        idx = fmt_int(hop.get("index", 0))
        init_orb = fmt_int(hop.get("initial_orb", 0))
        init_spin = fmt_int(hop.get("initial_spin", 0))
        final_orb = fmt_int(hop.get("final_orb", 0))
        final_spin = fmt_int(hop.get("final_spin", 0))

        delta_raw = hop.get("delta", np.zeros(2))
        delta_x = fmt_int(delta_raw[0])
        delta_y = fmt_int(delta_raw[1])

        if hop.get("chem_pot", False):
            real_t = fmt_float(hop.get("real_t", 0.0))
            imag_t = fmt_float(hop.get("imag_t", 0.0))
        else:
            real_t = fmt_float(-hop.get("real_t", 0.0))
            imag_t = fmt_float(-hop.get("imag_t", 0.0))

        line = " ".join([
            idx,
            init_orb,
            init_spin,
            delta_x,
            delta_y,
            final_orb,
            final_spin,
            real_t,
            imag_t,
        ])
        out.write(line + "\n")

    return out.getvalue()


def export_hoppings_with_adatoms():
    """Export regular and general hoppings as a single text payload."""
    base_content = export_hoppings().rstrip("\n")
    general_hoppings = st.session_state.get("GENERAL_HOPPINGS", []) or []

    out = io.StringIO()
    if base_content:
        out.write(base_content + "\n")

    # Write general hoppings count
    out.write(f"{len(general_hoppings)}\n")

    # Write general hoppings with start and end unit cells
    for hop in general_hoppings:
        idx = fmt_int(hop.get("index", 0))
        # Use adatom label (integer) if source is 'adatom', else use initial_orb
        if hop.get('start_source') == 'adatom':
            init_orb = fmt_int(hop.get('initial_orb', 0))
        else:
            init_orb = fmt_int(hop.get('initial_orb', 0))
        init_spin = fmt_int(hop.get("initial_spin", 0))
        if hop.get('final_source') == 'adatom':
            final_orb = fmt_int(hop.get('final_orb', 0))
        else:
            final_orb = fmt_int(hop.get('final_orb', 0))
        final_spin = fmt_int(hop.get("final_spin", 0))

        # Start unit cell
        start_cell = hop.get("start_cell", (0, 0))
        start_cell_x = fmt_int(start_cell[0])
        start_cell_y = fmt_int(start_cell[1])

        # End unit cell
        final_cell = hop.get("final_cell", (0, 0))
        final_cell_x = fmt_int(final_cell[0])
        final_cell_y = fmt_int(final_cell[1])

        # Delta
        delta_raw = hop.get("delta", np.zeros(2))
        delta_x = fmt_int(delta_raw[0])
        delta_y = fmt_int(delta_raw[1])

        real_t = fmt_float(hop.get("real_t", 0.0))
        imag_t = fmt_float(hop.get("imag_t", 0.0))

        line = " ".join([
            idx,
            start_cell_x,
            start_cell_y,
            init_orb,
            init_spin,
            delta_x,
            delta_y,
            final_orb,
            final_spin,
            real_t,
            imag_t,
        ])

        out.write(line + "\n")

    return out.getvalue()

def render_export_hoppings_with_adatoms():
    """Download view for exporting hoppings."""
    st.subheader("Export Hoppings (including general hoppings)")
    _ensure_general_hopping_state()

    regular_count = len(st.session_state.get("HOPPINGS", []) or [])
    general_count = len(st.session_state.get("GENERAL_HOPPINGS", []) or [])

    st.write(f"Regular hoppings: {regular_count}")
    st.write(f"General hoppings: {general_count}")

    if regular_count == 0 and general_count == 0:
        st.info("No hoppings available to export.")
        return

    content = export_hoppings_with_adatoms()
    st.download_button(
        "Download hoppings.txt",
        data=content,
        file_name="hoppings.txt",
        mime="text/plain",
        key="download_hoppings_adatoms",
    )



# def render_export_hoppings():
#     """Simple UI to download current hoppings as a text file."""
#     st.subheader("Export Hoppings")
#     hoppings = st.session_state.get("HOPPINGS", []) or []
#     st.write(f"Stored hoppings: {len(hoppings)}")

#     if not hoppings:
#         st.info("No hoppings available to export.")
#         return

#     content = export_hoppings()
#     st.download_button(
#         "Download hoppings.txt",
#         data=content,
#         file_name="hoppings.txt",
#         mime="text/plain",
#         key="download_hoppings",
#     )

###-----END_EXPORT-----###
#%% #-----IMPORT-----#

def import_hoppings_file(content: str) -> bool:
    """Import hoppings from a text file (reverse of export_hoppings_with_adatoms).
    
    Format:
    - Line 1: number of regular hoppings
    - Next N lines: regular hopping rows (idx, init_orb, init_spin, delta_x, delta_y, final_orb, final_spin, real_t, imag_t)
    - Line N+2: number of general hoppings
    - Next M lines: general hopping rows (idx, start_cell_x, start_cell_y, init_orb, init_spin, delta_x, delta_y, final_orb, final_spin, real_t, imag_t)
    
    Returns:
        True if import succeeded, False otherwise.
    """
    try:
        lines = content.strip().split('\n')
        if not lines:
            return False
        
        line_idx = 0
        
        # Parse regular hoppings count
        regular_count = int(lines[line_idx].strip())
        line_idx += 1
        
        # Parse regular hoppings
        regular_hoppings = []
        for i in range(regular_count):
            if line_idx >= len(lines):
                return False
            parts = lines[line_idx].strip().split()
            if len(parts) < 9:
                return False
            
            hop = {
                'index': int(parts[0]),
                'initial_orb': int(parts[1]),
                'initial_spin': int(parts[2]),
                'delta': [int(parts[3]), int(parts[4])],
                'final_orb': int(parts[5]),
                'final_spin': int(parts[6]),
                'real_t': float(parts[7]),
                'imag_t': float(parts[8]),
                'edit': False,
                'chem_pot': False,
            }
            
            # Determine LVL_IDX based on delta (approximate, could be improved)
            # For now, set to 0 as placeholder
            hop['LVL_IDX'] = 0
            
            regular_hoppings.append(hop)
            line_idx += 1
        
        # Parse general hoppings count
        general_count = 0
        general_hoppings = []
        if line_idx < len(lines):
            general_count = int(lines[line_idx].strip())
            line_idx += 1
            
            # Parse general hoppings
            for i in range(general_count):
                if line_idx >= len(lines):
                    break
                parts = lines[line_idx].strip().split()
                if len(parts) < 11:
                    break
                
                hop = {
                    'index': int(parts[0]),
                    'start_cell': (int(parts[1]), int(parts[2])),
                    'initial_orb': int(parts[3]),
                    'initial_spin': int(parts[4]),
                    'delta': [int(parts[5]), int(parts[6])],
                    'final_orb': int(parts[7]),
                    'final_spin': int(parts[8]),
                    'real_t': float(parts[9]),
                    'imag_t': float(parts[10]),
                    'plot_it': True,
                    'general': True,
                }
                
                # Calculate final_cell from start_cell and delta
                hop['final_cell'] = (
                    hop['start_cell'][0] - hop['delta'][0],
                    hop['start_cell'][1] - hop['delta'][1]
                )
                
                # Set placeholder coords and labels (will need proper geometry info)
                hop['start_coord'] = [0.0, 0.0, 0.0]
                hop['final_coord'] = [0.0, 0.0, 0.0]
                hop['start_source'] = 'orbital'
                hop['final_source'] = 'orbital'
                hop['start_label'] = f"Orbital {hop['initial_orb']}"
                hop['final_label'] = f"Orbital {hop['final_orb']}"
                
                general_hoppings.append(hop)
                line_idx += 1
        
        # Update session state
        st.session_state.HOPPINGS = regular_hoppings
        st.session_state.NXT_HOPP_INDEX = len(regular_hoppings)
        
        _ensure_general_hopping_state()
        st.session_state.GENERAL_HOPPINGS = general_hoppings
        st.session_state.NXT_GENERAL_HOPP_INDEX = len(general_hoppings)
        
        return True
        
    except Exception as e:
        print(f"Error importing hoppings: {e}")
        return False

###-----END_IMPORT-----###
#%% #-----GENERAL_HOPPING-----#


def _ensure_general_hopping_state() -> None:
    st.session_state.setdefault("GENERAL_HOPPINGS", [])
    st.session_state.setdefault("NXT_GENERAL_HOPP_INDEX", 0)
    st.session_state.setdefault("GENERAL_HOPPING_SHOW_LATTICE", True)
    st.session_state.setdefault("GENERAL_HOPPING_SHOW_LABELS", False)
    st.session_state.setdefault("GENERAL_HOPPING_SHOW_3D", True)


def _next_general_hopping_index() -> int:
    idx = int(st.session_state.get("NXT_GENERAL_HOPP_INDEX", 0))
    st.session_state.NXT_GENERAL_HOPP_INDEX = idx + 1
    return idx


def _reindex_general_hoppings() -> None:
    """Reassign indices for GENERAL_HOPPINGS to be contiguous starting at 0,
    and sync the next-index counter accordingly."""
    hops = st.session_state.get("GENERAL_HOPPINGS", []) or []
    for new_idx, hop in enumerate(hops):
        try:
            hop['index'] = int(new_idx)
        except Exception:
            hop['index'] = new_idx
    st.session_state.NXT_GENERAL_HOPP_INDEX = len(hops)


def _general_orbital_lookup() -> dict[int, np.ndarray]:
    uc_orb_labels, uc_orb_pos, _ = get_orbitals()
    return {int(label): np.asarray(pos, dtype=float) for label, pos in zip(uc_orb_labels, uc_orb_pos)}


def _general_adatoms_by_cell() -> dict[tuple[int, int], list[dict]]:
    adatoms_raw = st.session_state.get("adatoms", {}) or {}
    uc_orb_labels, _, _ = get_orbitals()
    n_orb = len(uc_orb_labels)
    adatoms_map: dict[tuple[int, int], list[dict]] = {}
    for cell_key, items in adatoms_raw.items():
        if not isinstance(cell_key, (list, tuple)) or len(cell_key) < 2:
            continue
        cell = (int(cell_key[0]), int(cell_key[1]))
        bucket = adatoms_map.setdefault(cell, [])
        for idx, adatom in enumerate(items):
            coord = np.asarray(adatom.get('coord', [0.0, 0.0, 0.0]), dtype=float)
            label_val = n_orb + idx
            bucket.append({
                'label': label_val,
                'coord': coord,
                'display': f"Adatom {label_val} @ ({cell[0]}, {cell[1]})",
                'source': 'adatom',
            })
    return adatoms_map


def _general_cell_options(cell: tuple[int, int], adatoms_map: dict[tuple[int, int], list[dict]] | None = None) -> list[dict]:
    uc_orb_labels, uc_orb_pos, _ = get_orbitals()
    options: list[dict] = []
    for label, coord in zip(uc_orb_labels, uc_orb_pos):
        options.append({
            'label': int(label),
            'coord': np.asarray(coord, dtype=float),
            'display': f"Orbital {label} (base)",
            'source': 'orbital',
        })

    if adatoms_map is None:
        adatoms_map = _general_adatoms_by_cell()

    for entry in adatoms_map.get(tuple(cell), []):
        options.append(entry)

    return options


def _general_hopping_positions(hop: dict, orb_lookup: dict[int, np.ndarray],
                               uc_vec_a: np.ndarray, uc_vec_b: np.ndarray, uc_vec_c: np.ndarray) -> tuple[np.ndarray | None, np.ndarray | None]:
    start_cell_raw = hop.get("start_cell", (0, 0))
    final_cell_raw = hop.get("final_cell", (0, 0))
    start_cell = (int(start_cell_raw[0]), int(start_cell_raw[1])) if len(start_cell_raw) >= 2 else (0, 0)
    final_cell = (int(final_cell_raw[0]), int(final_cell_raw[1])) if len(final_cell_raw) >= 2 else (0, 0)

    start_coord = hop.get('start_coord')
    final_coord = hop.get('final_coord')
    if start_coord is None:
        start_coord = orb_lookup.get(int(hop.get("initial_orb", 0)))
    else:
        start_coord = np.asarray(start_coord, dtype=float)
    if final_coord is None:
        final_coord = orb_lookup.get(int(hop.get("final_orb", 0)))
    else:
        final_coord = np.asarray(final_coord, dtype=float)

    if start_coord is None or final_coord is None:
        return None, None

    start_pos = calc_orb_pos(start_cell[0], start_cell[1], uc_vec_a, uc_vec_b, uc_vec_c, start_coord)
    final_pos = calc_orb_pos(final_cell[0], final_cell[1], uc_vec_a, uc_vec_b, uc_vec_c, final_coord)
    return np.asarray(start_pos, dtype=float), np.asarray(final_pos, dtype=float)


def _plot_general_hoppings_2d(hoppings: list[dict], show_lattice: bool, show_labels: bool) -> None:
    uc_vec_a, uc_vec_b, uc_vec_c = get_unit_vecs()
    uc_vec_a = np.asarray(uc_vec_a, dtype=float)
    uc_vec_b = np.asarray(uc_vec_b, dtype=float)
    uc_vec_c = np.asarray(uc_vec_c, dtype=float)
    Lx, Ly = get_lattice_size()
    orb_lookup = _general_orbital_lookup()
    adatoms_map = _general_adatoms_by_cell()

    fig, ax = plt.subplots(figsize=(6.6, 6.2))

    bounds_xy: list[np.ndarray] = []
    if show_lattice and Lx > 0 and Ly > 0 and orb_lookup:
        labels, positions = get_lattice_sites(Lx, Ly, uc_vec_a, uc_vec_b, uc_vec_c, list(orb_lookup.values()))
        positions = np.asarray(positions, dtype=float)
        if positions.size:
            positions_xy = positions[:, :2]
            bounds_xy.append(positions_xy)
            groups: dict[int, list[np.ndarray]] = {}
            for (orb_idx, _, _), pos in zip(labels, positions_xy):
                groups.setdefault(int(orb_idx), []).append(pos)
            cmap_orb = mpl.cm.get_cmap('tab10', max(len(groups), 1))
            for idx, (orb_idx, pts) in enumerate(sorted(groups.items())):
                pts_arr = np.vstack(pts)
                ax.scatter(pts_arr[:, 0], pts_arr[:, 1], s=14, alpha=0.65,
                           color=mpl.colors.to_hex(cmap_orb(idx)), label=f"Orbital {orb_idx}")
            if show_labels and Lx * Ly <= 100:
                for (orb_idx, uc_i, uc_j), pos in zip(labels, positions_xy):
                    ax.annotate(f"{orb_idx}:{uc_i},{uc_j}", (pos[0], pos[1]), textcoords="offset points", xytext=(2, 2), fontsize=7, alpha=0.7)

    if show_lattice and adatoms_map:
        adatom_pts = []
        for cell, entries in adatoms_map.items():
            for entry in entries:
                pos3d = calc_orb_pos(cell[0], cell[1], uc_vec_a, uc_vec_b, uc_vec_c, entry['coord'])
                ax.scatter(pos3d[0], pos3d[1], s=24, marker='s', color='#F4A261', alpha=0.85, edgecolor='black', linewidths=0.6,
                           label="Adatom" if not adatom_pts else None)
                adatom_pts.append(np.asarray(pos3d[:2], dtype=float))
        if adatom_pts:
            bounds_xy.append(np.vstack(adatom_pts))

    colors = mpl.cm.plasma(np.linspace(0.1, 0.9, max(len(hoppings), 1)))
    for color, hop in zip(colors, hoppings):
        start_pos, final_pos = _general_hopping_positions(hop, orb_lookup, uc_vec_a, uc_vec_b, uc_vec_c)
        if start_pos is None or final_pos is None:
            continue
        start_xy = np.asarray(start_pos[:2], dtype=float)
        final_xy = np.asarray(final_pos[:2], dtype=float)
        bounds_xy.extend([start_xy[None, :], final_xy[None, :]])
        color_hex = mpl.colors.to_hex(color)
        ax.plot([start_xy[0], final_xy[0]], [start_xy[1], final_xy[1]],
                color=color_hex, linewidth=2.5, alpha=0.9)
        ax.scatter([start_xy[0]], [start_xy[1]], color=color_hex, s=55,
                   edgecolors='black', linewidths=0.8, zorder=5)
        ax.scatter([final_xy[0]], [final_xy[1]], color=color_hex, s=65,
                   marker='x', linewidths=2.2, zorder=6)

    if bounds_xy:
        all_pts = np.vstack(bounds_xy)
        min_xy = all_pts.min(axis=0)
        max_xy = all_pts.max(axis=0)
        span = float(np.max(max_xy - min_xy))
        if span < 1e-9:
            span = 1.0
        pad = span * 0.1
        center = (max_xy + min_xy) / 2.0
        half_span = span / 2.0 + pad
        ax.set_xlim(center[0] - half_span, center[0] + half_span)
        ax.set_ylim(center[1] - half_span, center[1] + half_span)

    ax.set_aspect('equal')
    ax.set_xlabel('X')
    ax.set_ylabel('Y')
    ax.grid(False)
    if show_lattice:
        ax.legend(loc='upper right', fontsize=8, ncol=2)
    st.pyplot(fig)
    plt.close(fig)


def _plot_general_hoppings_3d(hoppings: list[dict], show_lattice: bool) -> None:
    import plotly.graph_objects as go

    uc_vec_a, uc_vec_b, uc_vec_c = get_unit_vecs()
    uc_vec_a = np.asarray(uc_vec_a, dtype=float)
    uc_vec_b = np.asarray(uc_vec_b, dtype=float)
    uc_vec_c = np.asarray(uc_vec_c, dtype=float)
    Lx, Ly = get_lattice_size()
    orb_lookup = _general_orbital_lookup()
    adatoms_map = _general_adatoms_by_cell()

    fig = go.Figure()
    bounds: list[np.ndarray] = []

    if show_lattice and Lx > 0 and Ly > 0 and orb_lookup:
        labels, positions = get_lattice_sites(Lx, Ly, uc_vec_a, uc_vec_b, uc_vec_c, list(orb_lookup.values()))
        positions = np.asarray(positions, dtype=float)
        if positions.size:
            bounds.append(positions)
            groups: dict[int, list[np.ndarray]] = {}
            for (orb_idx, _, _), pos in zip(labels, positions):
                groups.setdefault(int(orb_idx), []).append(pos)
            cmap_orb = mpl.cm.get_cmap('tab10', max(len(groups), 1))
            for idx, (orb_idx, pts) in enumerate(sorted(groups.items())):
                pts_arr = np.vstack(pts)
                fig.add_trace(go.Scatter3d(
                    x=pts_arr[:, 0], y=pts_arr[:, 1], z=pts_arr[:, 2],
                    mode='markers',
                    marker=dict(size=4, color=mpl.colors.to_hex(cmap_orb(idx))),
                    name=f"Orbital {orb_idx}",
                    opacity=0.55,
                ))

    if show_lattice and adatoms_map:
        adatom_x, adatom_y, adatom_z = [], [], []
        for cell, entries in adatoms_map.items():
            for entry in entries:
                pos3d = calc_orb_pos(cell[0], cell[1], uc_vec_a, uc_vec_b, uc_vec_c, entry['coord'])
                adatom_x.append(pos3d[0])
                adatom_y.append(pos3d[1])
                adatom_z.append(pos3d[2])
        if adatom_x:
            bounds.append(np.vstack([adatom_x, adatom_y, adatom_z]).T)
            fig.add_trace(go.Scatter3d(
                x=adatom_x,
                y=adatom_y,
                z=adatom_z,
                mode='markers',
                marker=dict(size=6, color='#F4A261', symbol='square', line=dict(color='black', width=1)),
                name='Adatoms',
                opacity=0.85,
            ))

    colors = mpl.cm.plasma(np.linspace(0.1, 0.9, max(len(hoppings), 1)))
    for color, hop in zip(colors, hoppings):
        start_pos, final_pos = _general_hopping_positions(hop, orb_lookup, uc_vec_a, uc_vec_b, uc_vec_c)
        if start_pos is None or final_pos is None:
            continue
        bounds.extend([start_pos[None, :], final_pos[None, :]])

        color_hex = mpl.colors.to_hex(color)
        fig.add_trace(go.Scatter3d(
            x=[start_pos[0], final_pos[0]],
            y=[start_pos[1], final_pos[1]],
            z=[start_pos[2], final_pos[2]],
            mode='lines',
            line=dict(color=color_hex, width=5),
            name=f"Hop #{hop['index']}",
            opacity=0.9,
        ))
        fig.add_trace(go.Scatter3d(
            x=[start_pos[0], final_pos[0]],
            y=[start_pos[1], final_pos[1]],
            z=[start_pos[2], final_pos[2]],
            mode='markers',
            marker=dict(size=[8, 10], color=[color_hex, color_hex], symbol=['circle', 'x'], line=dict(width=2, color='black')),
            showlegend=False,
        ))

    axes_template = dict(showgrid=True, zeroline=False, showbackground=False)
    axis_ranges = None
    if bounds:
        all_pts = np.vstack(bounds)
        mins = np.min(all_pts, axis=0)
        maxs = np.max(all_pts, axis=0)
        span = float(np.max(maxs - mins))
        if not np.isfinite(span) or span < 1e-9:
            span = 1.0
        half_span = span / 2.0
        center = (maxs + mins) / 2.0
        axis_ranges = [
            [center[0] - half_span, center[0] + half_span],
            [center[1] - half_span, center[1] + half_span],
            [center[2] - half_span, center[2] + half_span],
        ]

    xaxis = dict(axes_template, title="X")
    yaxis = dict(axes_template, title="Y")
    zaxis = dict(axes_template, title="Z")
    if axis_ranges is not None:
        xaxis['range'], yaxis['range'], zaxis['range'] = axis_ranges

    fig.update_layout(
        template="plotly_white",
        height=820,
        margin=dict(l=30, r=30, t=60, b=50),
        legend=dict(orientation="h", yanchor="bottom", y=1.02, xanchor="center", x=0.5),
        scene=dict(
            xaxis=xaxis,
            yaxis=yaxis,
            zaxis=zaxis,
            aspectmode='cube',
            camera=dict(eye=dict(x=1.4, y=1.45, z=1.1)),
        ),
    )
    st.plotly_chart(fig, use_container_width=True)


def _create_general_hopping(start_cell: tuple[int, int], final_cell: tuple[int, int],
                            start_entry: dict, final_entry: dict,
                            init_spin: int, final_spin: int,
                            real_t: float, imag_t: float) -> dict:
    hop_idx = _next_general_hopping_index()
    delta = np.array([start_cell[0] - final_cell[0], start_cell[1] - final_cell[1]], dtype=int)
    start_coord = np.asarray(start_entry['coord'], dtype=float)
    final_coord = np.asarray(final_entry['coord'], dtype=float)
    return {
        'index': hop_idx,
        'start_cell': tuple(int(v) for v in start_cell),
        'final_cell': tuple(int(v) for v in final_cell),
        'initial_orb': int(start_entry['label']),
        'final_orb': int(final_entry['label']),
    'initial_spin': int(init_spin),
    'final_spin': int(final_spin),
        'delta': delta,
        'real_t': float(real_t),
        'imag_t': float(imag_t),
        'plot_it': True,
        'general': True,
        'start_coord': start_coord.tolist(),
        'final_coord': final_coord.tolist(),
        'start_source': start_entry.get('source', 'orbital'),
        'final_source': final_entry.get('source', 'orbital'),
        'start_label': start_entry.get('display', str(start_entry['label'])),
        'final_label': final_entry.get('display', str(final_entry['label'])),
    }


def render_general_hopping():
    _ensure_general_hopping_state()

    st.subheader("General Hopping")
    st.caption("Create targeted hoppings between arbitrary unit cells and orbitals.")

    uc_orb_labels, _, _ = get_orbitals()
    if not uc_orb_labels:
        st.warning("No orbitals available. Please import geometry first.")
        return

    Lx, Ly = get_lattice_size()
    Lx = int(max(Lx, 1))
    Ly = int(max(Ly, 1))
    max_i = max(Lx - 1, 0)
    max_j = max(Ly - 1, 0)

    adatoms_map = _general_adatoms_by_cell()
    
    # Display adatoms and vacancies info
    if adatoms_map:
        adatom_cells = sorted(adatoms_map.keys())
        adatom_str = ", ".join([f"({c[0]},{c[1]})" for c in adatom_cells])
        st.info(f"**Adatoms in unit cells:** {adatom_str}")
    
    vacancies = st.session_state.get("vacancies", {})
    if vacancies and isinstance(vacancies, dict):
        vacancy_cells = []
        for cell_key in vacancies.keys():
            if isinstance(cell_key, (list, tuple)) and len(cell_key) >= 2:
                vacancy_cells.append((int(cell_key[0]), int(cell_key[1])))
        if vacancy_cells:
            vacancy_cells = sorted(vacancy_cells)
            vacancy_str = ", ".join([f"({c[0]},{c[1]})" for c in vacancy_cells])
            st.info(f"**Vacancies in unit cells:** {vacancy_str}")

    controls_col, plot_col = st.columns([1, 1.3])

    with controls_col:
        st.markdown("### Generator")
        start_cell_i = int(st.number_input("Start unit-cell i", min_value=0, max_value=max_i, step=1, key="GH_START_I"))
        start_cell_j = int(st.number_input("Start unit-cell j", min_value=0, max_value=max_j, step=1, key="GH_START_J"))
        final_cell_i = int(st.number_input("Final unit-cell i", min_value=0, max_value=max_i, step=1, key="GH_FINAL_I"))
        final_cell_j = int(st.number_input("Final unit-cell j", min_value=0, max_value=max_j, step=1, key="GH_FINAL_J"))

        start_cell = (start_cell_i, start_cell_j)
        final_cell = (final_cell_i, final_cell_j)

        start_options = _general_cell_options(start_cell, adatoms_map)
        final_options = _general_cell_options(final_cell, adatoms_map)

        start_entry = None
        start_idx_key = "GH_START_OPTION_IDX"
        if not start_options:
            st.warning("No orbitals available in the selected start unit cell.")
        else:
            valid_indices = list(range(len(start_options)))
            current_choice = st.session_state.get(start_idx_key, valid_indices[0])
            if current_choice not in valid_indices:
                st.session_state[start_idx_key] = valid_indices[0]
            start_selection = st.selectbox(
                "Start orbital",
                options=valid_indices,
                key=start_idx_key,
                format_func=lambda idx: start_options[idx]['display'],
            )
            start_entry = start_options[start_selection]

        final_entry = None
        final_idx_key = "GH_FINAL_OPTION_IDX"
        if not final_options:
            st.warning("No orbitals available in the selected final unit cell.")
        else:
            valid_indices = list(range(len(final_options)))
            current_choice = st.session_state.get(final_idx_key, valid_indices[0])
            if current_choice not in valid_indices:
                st.session_state[final_idx_key] = valid_indices[0]
            final_selection = st.selectbox(
                "Final orbital",
                options=valid_indices,
                key=final_idx_key,
                format_func=lambda idx: final_options[idx]['display'],
            )
            final_entry = final_options[final_selection]

        # Spin selection
        st.markdown("#### Spin selection")
        spin_N = int(st.session_state.get('spin_N', 2))
        init_spin = st.number_input(
            "Initial spin",
            min_value=0,
            max_value=max(spin_N - 1, 0),
            step=1,
            value=int(st.session_state.get("GH_INIT_SPIN", 0)),
            key="GH_INIT_SPIN",
        )
        final_spin = st.number_input(
            "Final spin",
            min_value=0,
            max_value=max(spin_N - 1, 0),
            step=1,
            value=int(st.session_state.get("GH_FINAL_SPIN", 0)),
            key="GH_FINAL_SPIN",
        )

        st.markdown("#### Hopping strength")
        real_t = st.number_input("Re(t)", key="GH_REAL_T", value=1.0, step=0.1, format="%.4f")
        imag_t = st.number_input("Im(t)", key="GH_IMAG_T", value=0.0, step=0.1, format="%.4f")

        if st.button("Generate hopping", use_container_width=True, key="GH_ADD_BTN"):
            if start_entry is None or final_entry is None:
                st.error("Please choose valid start and final orbitals.")
            else:
                hop = _create_general_hopping(
                    start_cell,
                    final_cell,
                    start_entry,
                    final_entry,
                    int(init_spin),
                    int(final_spin),
                    float(real_t),
                    float(imag_t),
                )
                st.session_state.GENERAL_HOPPINGS.append(hop)
                st.success(f"Added hopping #{hop['index']}.")

        st.markdown("### Stored hoppings")
        general_hops = st.session_state.GENERAL_HOPPINGS
        if not general_hops:
            st.info("No general hoppings yet.")
        else:
            removals: list[int] = []
            for idx, hop in enumerate(general_hops):
                with st.container():
                    start_label = hop.get('start_label', f"Orbital {hop['initial_orb']}")
                    final_label = hop.get('final_label', f"Orbital {hop['final_orb']}")
                    init_spin = hop.get('initial_spin', 0)
                    final_spin = hop.get('final_spin', 0)
                    st.markdown(
                        f"**#{hop['index']}** | {start_label} @ {tuple(hop['start_cell'])} → "
                        f"{final_label} @ {tuple(hop['final_cell'])} | Δ={tuple(int(d) for d in hop['delta'])} | "
                        f"spin=({init_spin},{final_spin})"
                    )
                    row = st.columns([1, 1, 1, 0.6])
                    with row[0]:
                        hop['plot_it'] = st.checkbox("Plot", key=f"GH_PLOT_{hop['index']}", value=hop.get('plot_it', True))
                    with row[1]:
                        hop['real_t'] = st.number_input(
                            "Re(t)", key=f"GH_RE_{hop['index']}", value=float(hop.get('real_t', 0.0)), step=0.05, format="%.4f"
                        )
                    with row[2]:
                        hop['imag_t'] = st.number_input(
                            "Im(t)", key=f"GH_IM_{hop['index']}", value=float(hop.get('imag_t', 0.0)), step=0.05, format="%.4f"
                        )
                    with row[3]:
                        if st.button("Remove", key=f"GH_REMOVE_{hop['index']}"):
                            removals.append(idx)
            if removals:
                for idx in sorted(removals, reverse=True):
                    st.session_state.GENERAL_HOPPINGS.pop(idx)
                _reindex_general_hoppings()
                st.rerun()

    with plot_col:
        st.markdown("### Visualization")
        st.session_state.GENERAL_HOPPING_SHOW_LATTICE = st.checkbox(
            "Show lattice", value=bool(st.session_state.get("GENERAL_HOPPING_SHOW_LATTICE", True)), key="GENERAL_HOPPING_SHOW_LATTICE_CHECK"
        )
        st.session_state.GENERAL_HOPPING_SHOW_LABELS = st.checkbox(
            "Show orbital labels (2D)", value=bool(st.session_state.get("GENERAL_HOPPING_SHOW_LABELS", False)), key="GENERAL_HOPPING_SHOW_LABELS_CHECK"
        )
        st.session_state.GENERAL_HOPPING_SHOW_3D = st.checkbox(
            "3D view", value=bool(st.session_state.get("GENERAL_HOPPING_SHOW_3D", True)), key="GENERAL_HOPPING_SHOW_3D_CHECK"
        )

        plot_candidates = [hop for hop in st.session_state.GENERAL_HOPPINGS if hop.get('plot_it', False)]
        # If no hoppings are selected for plotting, show all
        if not plot_candidates and st.session_state.GENERAL_HOPPINGS:
            plot_candidates = st.session_state.GENERAL_HOPPINGS
        
        # Always show the plot (even if empty, to show the lattice)
        if st.session_state.GENERAL_HOPPING_SHOW_3D:
            _plot_general_hoppings_3d(plot_candidates, st.session_state.GENERAL_HOPPING_SHOW_LATTICE)
        else:
            _plot_general_hoppings_2d(plot_candidates, st.session_state.GENERAL_HOPPING_SHOW_LATTICE, st.session_state.GENERAL_HOPPING_SHOW_LABELS)

        if st.session_state.GENERAL_HOPPINGS:
            summary_lines = []
            for hop in st.session_state.GENERAL_HOPPINGS:
                start_label = hop.get('start_label', f"Orbital {hop['initial_orb']}")
                final_label = hop.get('final_label', f"Orbital {hop['final_orb']}")
                init_spin = hop.get('initial_spin', 0)
                final_spin = hop.get('final_spin', 0)
                summary_lines.append(
                    f"#{hop['index']:03d} | {start_label} @ {tuple(hop['start_cell'])} → {final_label} @ {tuple(hop['final_cell'])} | "
                    f"Δ={tuple(int(d) for d in hop['delta'])} | spin=({init_spin},{final_spin}) | t={hop['real_t']:.4f}+{hop['imag_t']:.4f}i | "
                    f"plot={hop.get('plot_it', False)}"
                )
            st.code("\n".join(summary_lines), language="text")

#%% #-----MAIN_TODOS/ISSUES-----#



#TODO: If save_eval is used, use string inside numberimput, to make it look nicer.
#TODO: Fix plot during editing of hoppings/Come up with anoter solution!
#TODO: Single Edit button does not work for now!


#TODO: Be able to save new geometry file!

#URGENT TODOS:
#TODO: PBC funktioniert nicht! in calc_distance oder calc all distnces
#TODO: Mach einen button mit open BC und PBC!!!
#TODO: Account for SU(2) symmetry in edit hoppings!


#TODO: Chemical potential
#TODO: Export hoppings
#TODO: ADATOMS
#TODO: NOT SU(2) mit spin flip hoppings!

#TODO: in Editin mode visualize hopping!
#-----ISSUES-----#
#TODO: ISSUE: Distances are not calculated with PBC in mind!
#-----END_ISSUES----#

    #-----Major_Step_Todos-----#
    #TODO: Adjust printing of hoppings
    #TODO: Be able to edit hoppings ==> With safe eval!
    #TODO: Get grafical feedback for editing hoppings.
    #TODO: Option to: generate all hoppings leq than the circle/or for specific level
    #TODO: Proper function for calculating the distance, if not in center!
    #TODO: Allow also for not PBC in Hopping! (just euclidean distance)

    #-----GUI_TODOS-----#
    #TODO: PBC enabled/disabled button
    
    #-----EDIT_HOPPINGS_TODOS-----#
    #TODO: Detect double Hoppings for different orbital_idx & lvl_idx ==> Ask: do you want to check for double hoppings? ==> If yes: These are detected, clear? ==>

    #-----PLOT_TODOS-----#
    #TODO: MEINE Plot tweaks anwenden, eventuell als decorator?
    #TODO Show labels of orbitals
    #TODO: Hoppings: Different colors for different lvl_idx as well as orbital_idx ==> Make different shades of base color! The further away, the lighter the color, the closer, the darker!
    #TODO: Change color of cricle, as well as thickness, as well as alpha, as well as line style
    #TODO: Don't make the orbtials green? mabye encricle them green or something??
    #TODO: Hoppings: hide/show specific lvl_idx; hide/show specific orbital_idx
    #TODO: Show Adatoms button
    #TODO: Show vacancies button
    #TODO: If PBC is enabled, the circle should be also "drawn" periodically... bascially, I should make "invisible UC in x and y directions, and just put 3 more circles there... and only plot them, after they are larger then some value..."

    #-----Docstring_Todos-----#
    #TODO: Distance function ==> Entscheide, wie ich berechne. Ich glaube ich brauche gar keine PBC, weil ich in der Mitte bin!
    #TODO: main_return function==> umbennen und doc string hinzufügen, eher sowas wie "main"?
    #TODO: Getter functions
    #TODO: Check all functions

    #-----Major_Step_Todos-----#
    #TODO: Be able to edit hoppings ==> With safe eval!
    #TODO: Get grafical feedback for editing hoppings.
    #TODO: Option to: generate all hoppings leq than the circle/or for specific level

    #-----Adatom_TODOS-----#
    #TODO: Enable z-component!
    #TODO: Write Hoppings also for adatoms!
    #TODO: In comparison of double hoppings, include z component!

    #-----Vacancies_TODOS-----#
    #TODO: NOTHING! Are automatically accounted for
    #TODO: Maybe in Plot, put x on hoppings to/from vacancies

    #-----TODO-----#
    #TODO: Be careful about comparison, tolerance!
    #TODO: Beyond SU(2) symmetry!
    #TODO: EWALD SUMMATION WILL BE NEEDED FOR REAL LONG RANGE COULOMB! I GUESS; IN ORDER TO HAVE PERIODIC BOUNDARY CONDITIONS.
    #TODO: TODOS IN THE CODE!
    #-----END-----#
