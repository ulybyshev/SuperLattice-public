import numpy as np
from itertools import repeat
import multiprocessing
from ana_tools import show_progress_bar


def read_files_parallel(files,  n_cores, line_count=None, equal_time=0):
    if line_count==None and equal_time==False:
        raise ValueError("Parameter 'line_count' cannot be empty for time_displaced observables.")
    number_of_files = len(files)
    all_data = []
    all_signs = []
    # ============================================================
    # TIME-DISPLACED OBSERVABLES
    # equal_time == 0
    # ============================================================
    if equal_time == 0:
        work_items = zip(files, repeat(line_count))
        idx_list = None
        data_idx = None
        with multiprocessing.Pool(processes=n_cores) as pool:
            count = 0
            for result in pool.imap(read_bin_td, work_items):

                if result is None:
                    continue # Skip files that failed to parse

                sign_vals, idx_list, data, data_idx = result
                
                all_signs.append(sign_vals)
                all_data.append(data)
                
                count += 1
                show_progress_bar(count, number_of_files, prefix='Reading Files')
            if not all_signs:
                raise ValueError("No valid time-displaced files parsed.")
            return all_signs, idx_list, all_data, data_idx

    # ============================================================
    # EQUAL-TIME OBSERVABLES
    # equal_time == 1
    # ============================================================
    elif equal_time == 1:
        work_items = files
        all_k_indices = []
        with multiprocessing.Pool(processes=n_cores) as pool:
            count = 0
            for result in pool.imap(read_bin_eq, work_items):

                if result is None:
                    continue # Skip files that failed to parse

                sign_val, data, k_indices = result
                
                all_signs.append(sign_val)
                all_data.append(data)
                all_k_indices.append(k_indices)
                
                count += 1
                show_progress_bar(count, number_of_files, prefix='Reading Files')
        return all_signs, all_k_indices, all_data, None
    
    # ============================================================
    # PARTICLE NUMBERS
    # equal_time == -1
    # ============================================================
    elif equal_time == -1:
        work_items = files
        all_sublat_spin = []
        with multiprocessing.Pool(processes=n_cores) as pool:
            count = 0
            for result in pool.imap(read_bin_part_number, work_items):

                if result is None:
                    continue # Skip files that failed to parse

                sign_val, data, sublat_spin = result
                
                all_signs.append(sign_val)
                all_data.append(data)
                all_sublat_spin.append(sublat_spin)
                
                count += 1
                show_progress_bar(count, number_of_files, prefix='Reading Files')
        return all_signs, all_sublat_spin, all_data, None
    else:
        raise Exception("Invalid value for equal_time parameter")

def read_bin_td(file_info):
    """
    Read signs and data from a QMC bin file in a single pass.
    
    QMC bin files contain per-bin sign-normalized observables, i.e.
    <O * sign>_bin / <sign>_bin.  Jackknife reweighting multiplies by the
    bin sign again to reconstruct the numerator before dividing by the
    jackknife average sign.

    This function parses a QMC txt data file to extract sign values and data blocks.

    Parameters
    ----------
    file_info : tuple
        A tuple containing (file_path, num_lines), where:
        - file_path (str): Path to the QMC bin file to read.
        - num_lines (int): Number of lines in each data block, where each block corresponds to all lines after a (k1, k2) index pair.

    Returns
    -------
    tuple or None
        If successful, returns a tuple (sign_val, idx_list, data_list, k_indices):
        - sign_val (numpy.ndarray): Array of two complex sign values (equilibrium and time-displaced). (eq: 0, td: 1)
        - idx_list (list of numpy.ndarray): List of index arrays for each data block.
        - data_list (list of numpy.ndarray): List of complex data arrays for each block.
        - k_indices (list of tuples): List of (k1, k2) indices for each block.
        Returns None if parsing fails.

    Notes
    -----
    The file format is expected to have:
    - Header lines with sign information at specific positions.
    - Data blocks starting after header_lines (7), each with k1, k2 indices
      followed by num_lines of data.
    """
    
    def translate_block_to_array(block_lines):
        data = np.loadtxt(block_lines, dtype=float)
        data = np.atleast_2d(data)
        if data.shape[1] < 8:
            raise ValueError(f"Expected at least 8 columns, got {data.shape[1]}")
        indices = data[:, 0:5].astype(int)
        complex_data = data[:, 5] + 1J * data[:, 7]
        return indices, complex_data

    
    
    file_path, num_lines = file_info
    with open(file_path, "r") as f:
        lines = f.readlines()

#------- INIT -----#
    k_indices = []
    idx_list = []
    data_list = []
    header_lines = 7
    total_lines = len(lines)
    i = header_lines

#------- PARSE HEADER -----#
    # Parse header. Each sign is printed as:
    # RE <mean real> <error real>
    # IM <mean imag> <error imag>
    try:
        eq_parts = lines[1].split() 
        eq_im_parts = lines[2].split()
        td_parts = lines[4].split()
        td_im_parts = lines[5].split()
        
        # Col 0 contains the label.
        sign_val = np.array([
            float(eq_parts[1]) + 1J * float(eq_im_parts[1]),
            float(td_parts[1]) + 1J * float(td_im_parts[1])
        ])
        
    except (IndexError, ValueError) as e:
        print(f"Error parsing header in {file_path}: {e}")
        return None


#------- PARSE DATA BLOCKS -----#
    while i < total_lines:
        try:
            #READ K-INDICES
            k1, k2 = map(int, lines[i].strip().split())
            k_indices.append((k1, k2))
            i += 2
            
            #EXTRACT DATA BLOCK
            block_lines = lines[i : i+num_lines]
            
            # Fast parsing:
            idx, data = translate_block_to_array(block_lines)
            
            idx_list.append(idx)
            #TODO: Check if sign should be applied here......
            data_list.append(data)
            
            i += num_lines
            
        except (IndexError, ValueError) as e:
            print(f"Error parsing data block in {file_path} at line {i}: {e}")
            return None
        
    return (sign_val, idx_list, data_list, k_indices)

def read_bin_eq(file_path):
    """
    Read signs and data from a QMC bin eq_time file.
    


    Parameters
    ----------
    file_path : str
        Path to the QMC bin eq_time file.

    Returns
    -------
    tuple or None
        If successful, returns (sign_val, data, k_indices):
        - sign_val (complex): The sign value.
        - data (list of complex): List of data values for each k.
        - k_indices (list of tuples): List of (k1, k2) for each data point.
        Returns None if parsing fails.
    """
    with open(file_path, "r") as f:
        lines = f.readlines()
    
    # Find av_sign_eq_time
    sign_start = None
    for i, line in enumerate(lines):
        if "av_sign_eq_time:" in line:
            sign_start = i
            break
    if sign_start is None:
        print(f"No av_sign_eq_time found in {file_path}")
        return None
    
    # Parse sign: RE real imag, IM real imag
    try:
        re_line = lines[sign_start + 1].strip()
        im_line = lines[sign_start + 2].strip()
        re_parts = re_line.split()
        im_parts = im_line.split()
        sign_val = complex(float(re_parts[1]), float(im_parts[1]))  # Assuming IM is imag part
    except (IndexError, ValueError) as e:
        print(f"Error parsing sign in {file_path}: {e}")
        return None
    
    # Find FormFactor
    data_start = None
    for i, line in enumerate(lines):
        if "FormFactor" in line:
            data_start = i + 1
            break
    if data_start is None:
        print(f"No FormFactor found in {file_path}")
        return None
    
    # Parse data lines: k1 k2 real err_real imag err_imag
    data_lines = lines[data_start:]
    data = []
    k_indices = []
    for line in data_lines:
        parts = line.strip().split()
        if len(parts) >= 6:
            try:
                k1 = int(parts[0])
                k2 = int(parts[1])
                real = float(parts[2])
                err_real = float(parts[3])
                imag = float(parts[4])
                err_imag = float(parts[5])
                data_val = complex(real, imag)
                data.append(data_val)
                k_indices.append((k1, k2))
            except ValueError as e:
                print(f"Error parsing data line in {file_path}: {line.strip()} - {e}")
                continue
    
    if not data:
        print(f"No data parsed in {file_path}")
        return None
    
    return sign_val, data, k_indices

def read_bin_part_number(file_path):
    """
    Read signs and data from a QMC bin part_numbers file.
    


    Parameters
    ----------
    file_path : str
        Path to the QMC bin part_numbers file.

    Returns
    -------
    tuple or None
        If successful, returns (sign_val, data, sublat_spin):
        - sign_val (complex): The sign value.
        - data (list of complex): List of data values for each k.
        - sublat_spin (list of tuples): List of (sublat, spin) for each data point, which separate data point (-1, -1) correponding to total_particle_number
        Returns None if parsing fails.
    """
    with open(file_path, "r") as f:
        lines = f.readlines()
    
    # Find av_sign_eq_time
    sign_start = None
    for i, line in enumerate(lines):
        if "av_sign_eq_time:" in line:
            sign_start = i
            break
    if sign_start is None:
        print(f"No av_sign_eq_time found in {file_path}")
        return None
    
    # Parse sign: RE real imag, IM real imag
    try:
        re_line = lines[sign_start + 1].strip()
        im_line = lines[sign_start + 2].strip()
        re_parts = re_line.split()
        im_parts = im_line.split()
        sign_val = complex(float(re_parts[1]), float(im_parts[1]))  # Assuming IM is imag part
    except (IndexError, ValueError) as e:
        print(f"Error parsing sign in {file_path}: {e}")
        return None
    
    # Find Particle numbers
    data_start = None
    for i, line in enumerate(lines):
        if "Particle numbers:" in line:
            data_start = i + 2
            break
    if data_start is None:
        print(f"No particle numbers found in {file_path}")
        return None
    
    # Parse data lines: k1 k2 real err_real imag err_imag
    data_lines = lines[data_start:]
    data = []
    sublat_spin = []
    for line in data_lines:
        parts = line.strip().split()
        if len(parts) >= 6:
            try:
                sublat = int(parts[0])
                spin = int(parts[1])
                real = float(parts[2])
                err_real = float(parts[3])
                imag = float(parts[4])
                err_imag = float(parts[5])
                data_val = complex(real, imag)
                data.append(data_val)
                sublat_spin.append((sublat, spin))
            except ValueError as e:
                print(f"Error parsing data line in {file_path}: {line.strip()} - {e}")
                return None
        elif parts[0] == "total_particle_number:" and len(parts) == 5:
            try:
                real = float(parts[1])
                err_real = float(parts[2])
                imag = float(parts[3])
                err_imag = float(parts[4])
                data_val = complex(real, imag)
                data.append(data_val) 
                # Special index identifying total particle number 
                sublat_spin.append((-1, -1)) 
            except ValueError as e: 
                print(f"Error parsing data line in {file_path}: {line.strip()} - {e}")
                return None
        else:
            print("Unrecognised error while parsing particle number file")
            return None

    if not data:
        print(f"No data parsed in {file_path}")
        return None
    
    return sign_val, data, sublat_spin
