#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Tue May 20 13:37:59 2025

@author: areingruber
"""

import numpy as np
import matplotlib.pyplot as plt
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from itertools import repeat
import os
from functools import partial
import time
import sys
import shutil
import argparse
import multiprocessing
import re
import warnings

# =============================================================================
# PROGRESS BAR FUNCTION
# =============================================================================

import time

def progress_bar(current, total, bar_length=50, prefix='Progress'):
    # Performance-Hack: Nur updaten, wenn nötig (z.B. alle 1% oder am Ende)
    # Das spart tausende Aufrufe von print() und time.time()
    if current % max(1, total // 100) != 0 and current != total:
        return

    percent = current / total
    filled = int(bar_length * percent)
    bar = '█' * filled + '-' * (bar_length - filled)
    print(f'\r{prefix}: [{bar}] {current}/{total} ({percent:.1%})', end='', flush=True)
    
    if current == total:
        print()

# =============================================================================
# ARGUMENT PARSING
# =============================================================================

def parse_arguments():
    parser = argparse.ArgumentParser(description='Analyze QMC bin data for current correlators')
    parser.add_argument('--superlattice_path', type=str, default=os.environ.get('SUPERLATTICE_PATH'), help='Base SuperLattice folder, default: Superlattice path from environment variable.')
    parser.add_argument('--maxent_binary', type=str, help='Path to MaxEnt binary (default: <superlattice-path>/build/bin/an_cont)')
    # parser.add_argument('--geometry_file', type=str, default=None, help='Path to geometry file (default: <main-folder-path>/geometry.txt)')
    parser.add_argument('--maxent_parameter', type=str, default=None, help='Full path to parameter file (default: <parameter-folder>/<parameter-file-name>)')
    
    
    parser.add_argument('--sim_path', type=str, help='Main simulation directory')
    parser.add_argument('--save_folder', type=str, help='Output folder for processed data. Analyzed correlator directories will be stored in <save-folder>.')
    parser.add_argument('--nt', type=int, default=None, help='Number of time slices (must match QMC)')
    parser.add_argument('--sim_folder_pattern', type=str, default='QMC_run*', help='Pattern to identify QMC simulation folders (default: QMC_run*)')
    

    parser.add_argument('--filestructure', type=str, default=None, help='File pattern for QMC bin averages files')
    parser.add_argument('--general_log', type=str, default=None, help='Path to general log file (e.g., QMC_run0/general_log) to extract Ntimeslices automatically.')
    parser.add_argument('--reanalyze', action='store_true', help='Reanalyze existing data in save folder')
    parser.add_argument('--rebin_size', type=int, default=1, help='Rebinning size for grouping files before computing statistics.')
    parser.add_argument('--n_cores', type=int, default=1, help='Number of CPU cores to use (default: all available cores)')
    return parser.parse_args()

# Parse arguments
args = parse_arguments()

# =============================================================================
# CONFIGURATION - SET FROM ARGS
# =============================================================================

# Debug mode
debug = False
max_cpus=args.n_cores
basic_folder = os.path.abspath(args.superlattice_path) if args.superlattice_path else None
MainFolderPath = os.path.abspath(args.sim_path)
SaveFolder = os.path.abspath(args.save_folder)
reanalyze = args.reanalyze
rebin_size = max(1, args.rebin_size)  # Ensure at least 1

# Validate required arguments

# 
# GeometryFilePath = os.path.abspath(args.geometry_file)
ParameterFilePath = os.path.abspath(args.maxent_parameter) 
ParameterFileName = os.path.basename(ParameterFilePath)
MaxEntBinary = os.path.abspath(args.maxent_binary) if args.maxent_binary else os.path.join(basic_folder, "build", "bin", "an_cont") if basic_folder else None

# Parameters
Ntimeslices = args.nt
Filestructure = args.filestructure

if "QMC_run0" not in MainFolderPath:
    general_log_path = os.path.abspath(args.general_log) if args.general_log else os.path.join(MainFolderPath,"QMC_run0", "general_log.txt")
else:
    general_log_path = os.path.abspath(args.general_log) if args.general_log else os.path.join(MainFolderPath, "general_log.txt")

if not Ntimeslices and general_log_path:
    with open(general_log_path, 'r') as f:
        content = f.read()
        match = re.search(r'Nt\s*=\s*(\d+)', content, re.IGNORECASE)
        if match:
            Ntimeslices = int(match.group(1))

if not basic_folder:
    raise ValueError("--superlattice_path cannot be empty, please set it or the environment variable 'SUPERLATTICE_PATH' by calling 'source configure.sh' in main.")
if not MainFolderPath:
    raise ValueError("--sim_path cannot be empty. Please provide the main simulation directory, containing QMC bindata.")
if not SaveFolder: 
    raise ValueError("--save_folder cannot be empty. Please provide the output folder for processed data.")
if not Ntimeslices and not general_log_path:
    raise ValueError("--nt cannot be empty. Please provide the number of time slices used in QMC.")
if not Filestructure:
    raise ValueError("--filestructure cannot be empty. Please provide the file pattern. Note, that the file pattern should be of the form: 'QMC_run*/qmc_bin_averages*_ED_corr0.txt'.")
# structure cannot be empty. Please provide the file pattern. Note, that the file pattern should be of the form: 'QMC_run*/qmc_bin_averages*_ED_corr0.txt'.")
# if not GeometryFilePath:
#     raise ValueError("--geometry_file_path cannot be empty. Please provide the path to the geometry file.")
if not ParameterFilePath:
    raise ValueError("--maxent_parameter_file cannot be empty. Please provide the full path to the MaxEnt parameter file.")

DoSaveData = True

# =============================================================================
# FUNCTIONS
# =============================================================================

def MakeDirectory(directoryName):
    if not os.path.exists(directoryName):
        os.makedirs(directoryName)
    elif reanalyze:
        shutil.rmtree(directoryName)
        os.makedirs(directoryName)
    else:
        sys.exit("Directory {} already exists! Program stopped".format(directoryName))
    return 0

# def read_geometry_file(filename):
#     with open(filename, 'r') as f:
#         lines = f.readlines()

#     # First line: maybe size info, often not needed
#     size_info = list(map(int, lines[0].split()))

#     # Next three lines: lattice vectors
#     lattice = np.array([list(map(float, lines[i].split())) for i in range(1, 4)])

#     # Fourth line after lattice vectors: number of orbitals
#     norb = int(lines[4].strip())

#     # Next `norb` lines: orbital info (id + position)
#     orbitals = []
#     for i in range(norb):
#         parts = lines[5 + i].split()
#         orb_id = int(parts[0])
#         position = list(map(float, parts[1:4]))
#         orbitals.append((orb_id, position))

#     # Remaining lines are context-dependent
#     remaining_lines = lines[5 + norb:]

#     return {
#         "size_info": size_info,
#         "lattice": lattice,
#         "orbitals": orbitals,
#         "remaining_lines": remaining_lines
#     }


def get_num_lines(file_path):
    pattern = re.compile(r'^\s*\d+\s+\d+\s*$')
    counting=False
    num_lines=0
    
    with open(file_path, 'r') as file:
        for line in file:
            stripped = line.strip()
            
            if counting and pattern.match(stripped):
                # Found the end of this block (start of next block)
                return num_lines - 2
            
            if stripped and pattern.match(stripped) and not counting:
                counting=True
                
            if counting:
                num_lines+=1
    
    # If still counting at EOF, we found the last (or only) block
    if counting:
        return num_lines - 2

    raise LookupError(f"No block was identified for {file_path}.")


def read_file_optimized(file_info):
    """
    Liest Signs UND Daten in einem Rutsch.
    Ersetzt np.genfromtxt durch schnelleres String-Parsing.
    """
    file_path, num_lines = file_info
    
    # 1. Alles in den RAM laden (wie im Original, aber nur 1x)
    with open(file_path, "r") as f:
        lines = f.readlines()
        
    # 2. Header / Signs manuell parsen (VIEL schneller als genfromtxt)
    # Zeilenindizes basierend auf deinem Skript:
    # Header skip=1 -> Zeile 1 (EqTime)
    # Header skip=4 -> Zeile 4 (TimeDisplaced)
    
    try:
        # Split zerlegt die Zeile in Strings, float wandelt um
        eq_parts = lines[1].split() 
        td_parts = lines[4].split()
        
        # Sign Values extrahieren
        sign_val = np.array([
            float(eq_parts[1]),  # Eq Real
            float(eq_parts[2]),  # Eq Imag (falls Spalte 2, prüf das kurz in deinen Daten, meist ist es col 1 & 2)
            float(td_parts[1]),  # TD Real
            float(td_parts[2])   # TD Imag
        ])
        
        # Nur für die Normalisierung später merken wir uns TD Real explizit
        sign_td_real = sign_val[2] 
        
    except (IndexError, ValueError) as e:
        print(f"Error parsing header in {file_path}: {e}")
        return None

    # 3. Datenblöcke parsen
    blocks = []
    index_list = []
    
    N = num_lines
    header_lines = 7
    total_lines = len(lines)
    
    i = header_lines
    while i < total_lines:
        try:
            # k1, k2 lesen
            n1, n2 = map(int, lines[i].strip().split())
            i += 2
            
            # Datenblock extrahieren
            # Schneller als ''.join(...) ist oft direkte Übergabe, aber
            # bei kleinen Blöcken ist dein Ansatz okay.
            # Optimierung: Generator nutzen oder pre-allocated array, 
            # aber hier bleiben wir bei deinem Logic-Flow für Stabilität.
            block_lines = lines[i : i+N]
            
            # Fast parsing:
            block_data = []
            for line in block_lines:
                # Manuelles parsen ist schneller als np.fromstring für viele kleine Zeilen
                block_data.append([float(x) for x in line.split()])
            
            np_block = np.array(block_data)
            
            blocks.append(np_block)
            index_list.append((n1, n2))
            
            i += N
        except Exception as e:
            # Falls am Ende der Datei Leerzeilen sind
            break

    return (sign_val, sign_td_real, blocks, index_list)




def main(files):
    
    # 1. SETUP & FIND FILES
    # -------------------------------------------------------------------------

    
    NumberOfFiles = len(files)
    print(f"Number of files found: {NumberOfFiles}")

    if NumberOfFiles == 0:
        sys.exit("No files found! Program stopped")
    # -------------------------------------------------------------------------
    # 2. READING FILES (SINGLE PASS - I/O INTENSIVE)
    # -------------------------------------------------------------------------
    
    # Zeilenanzahl aus der ersten Datei ermitteln (für Block-Größe)
    try:
        line_count = get_num_lines(files[0])
        print(line_count)
    except IndexError:
        sys.exit("Could not read first file to determine line count.")

    # Argumente für Parallelisierung vorbereiten
    work_items = zip(files, repeat(line_count))
    
    # Listen initialisieren (WICHTIG: Vor dem Pool!)
    all_signs = []
    all_data_raw = [] # Speichert temporär: (blocks, index_list, local_sign_td_real)
    
    print(f"Reading {NumberOfFiles} files...")
    start = time.time()
    
    with multiprocessing.Pool(processes=max_cpus) as pool:
        count = 0
        # TODO: imap_unordered ist oft schneller, wenn die Reihenfolge egal ist, 
        # TODO: aber wir nutzen imap für die Progressbar Reihenfolge
        for result in pool.imap(read_file_optimized, work_items):
            
            if result is None:
                continue # Fehlerhafte Datei überspringen
            
            sign_vals, sign_td_real, blocks, idx_list = result
            
            # Signs sammeln
            all_signs.append(sign_vals)
            
            # Rohdaten zwischenspeichern
            all_data_raw.append({
                'blocks': np.array(blocks),
                'indices': idx_list,
                'sign_td_real': sign_td_real
            })
            
            count += 1
            progress_bar(count, NumberOfFiles, prefix='Reading Files')

    # -------------------------------------------------------------------------
    # 3. PROCESS SIGNS (REBINNING & STATISTICS)
    # ----------------------------------------------------------------------

    # Apply rebinning to signs if rebin_size > 1
    if rebin_size > 1:
        num_groups = len(all_signs) // rebin_size
        if num_groups == 0:
            raise ValueError("Not enough files for the specified rebin_size.")
        rebinned_signs = []
        for g in range(num_groups):
            group = all_signs[g * rebin_size : (g + 1) * rebin_size]
            avg = np.mean(group, axis=0)
            rebinned_signs.append(avg)
        all_signs = rebinned_signs

    # Compute means and SEMs from (rebinned) signs
    if len(all_signs) > 0:
        Sign_means = np.mean(all_signs, axis=0)
        if len(all_signs) > 1:
            variance = np.var(all_signs, axis=0, ddof=1)
            Sign_sems = np.sqrt(variance / len(all_signs))
        else:
            Sign_sems = np.zeros(4)
            warnings.warn("Only one sign data point available after rebinning; SEM set to zero.")
    else:
        raise ValueError("No sign data available after rebinning.")
    # -------------------------------------------------------------------------
    # 4. PROCESS DATA (NORMALIZATION & REBINNING)
    # -------------------------------------------------------------------------
    all_data = []
    DataIndexing = None

    global_sign_mean = Sign_means[2] # TimeDisplaced Real Mean

    print("Normalizing Data...")

    # Dies ist sehr schnell, da nur RAM Operationen
    for i, item in enumerate(all_data_raw):
        # Correction Factor für dieses File berechnen
        correction_factor = item['sign_td_real'] / global_sign_mean
        
        if DataIndexing is None:
            DataIndexing = item['indices']
        
        # Korrektur: Normalisiere das gesamte Array und appende es als Ganzes
        item['blocks'][..., -4:] *= correction_factor  # Normalisiere alle Blöcke im Array
        all_data.append(item['blocks'])  # <-- Appende das Array (Shape: num_blocks_per_file, N, num_columns)
        
        # Optional: Kurze Progress-Info bei vielen Dateien
        # if i % 500 == 0 and i > 0:
        #     progress_bar(i, len(all_data_raw), prefix='Normalizing')

    # Speicher von Raw Data freigeben (Garbage Collector helfen)
    del all_data_raw 

    # Apply rebinning to data if rebin_size > 1
    if rebin_size > 1:
        num_groups = len(all_data) // rebin_size
        if num_groups == 0:
            raise ValueError("Not enough data blocks for the specified rebin_size.")
        rebinned_data = []
        for g in range(num_groups):
            group = all_data[g * rebin_size : (g + 1) * rebin_size]
            avg = np.mean(group, axis=0)
            rebinned_data.append(avg)
        all_data = rebinned_data

    # Compute mean and SEM from (rebinned) data
    if len(all_data) > 0:
        mean = np.mean(all_data, axis=0)
        if len(all_data) > 1:
            variance = np.var(all_data, axis=0, ddof=1)
            sem = np.sqrt(variance / len(all_data))
        else:
            sem = np.zeros_like(mean)
            warnings.warn("Only one data point available after rebinning; SEM set to zero.")
    else:
        raise ValueError("No data available after rebinning.")
    end = time.time()
    print(f"Total Analysis Time: {end - start:.2f} seconds")

    # =============================================================================
    # 5. SAVE DATA
    # =============================================================================

    if DoSaveData:
        print(f"Saving results to: {SaveFolder}")
        os.makedirs(SaveFolder, exist_ok=True)
        
        # Save Sign Statistics
        labels = [
            "Sign_EqTime_Real",
            "Sign_EqTime_Imag",
            "Sign_TimeDisplaced_Real",
            "Sign_TimeDisplaced_Imag"
        ]
        with open(os.path.join(SaveFolder, "sign_means_and_errors.txt"), "w") as f:
            f.write(f"{'Quantity':<20} {'Mean':>15} {'SEM':>15}\n")
            for label, signmean, signsem in zip(labels, Sign_means, Sign_sems):
                f.write(f"{label:<20} {signmean:15.6e} {signsem:15.6e}\n")

        for i, Kvec in enumerate(DataIndexing):
            # Sicherstellen, dass wir nicht out-of-bounds lesen
            if i >= len(mean): 
                break

            Data_avg = mean[i]
            Data_sem = sem[i]
            # Anzahl der physikalischen Blöcke innerhalb eines Bins
            # (Check if Data_avg shape is compatible with Ntimeslices)
            num_blocks = Data_avg.shape[0] // Ntimeslices
            
            K1, K2 = Kvec
        
            for blockindex in range(num_blocks):
                # Slicing Indices
                start_idx = blockindex * Ntimeslices
                end_idx = (blockindex + 1) * Ntimeslices
                
                DataAtBlock = Data_avg[start_idx:end_idx, :]
                SemAtBlock = Data_sem[start_idx:end_idx, :]
                Spin0 = int(DataAtBlock[0, 1])
                Spin1 = int(DataAtBlock[0, 2])
                Orbital0 = int(DataAtBlock[0, 3])
                Orbital1 = int(DataAtBlock[0, 4])
                
                # Spalte 5 ist normalerweise der Realteil der Green's Function
                G_Real_Avg = DataAtBlock[:, 5]
                G_Real_Avg_Err = SemAtBlock[:, 5]
                Timeslices = DataAtBlock[:, 0]
                
                GFName = f"K1_{K1}_K2_{K2}_S1_{Spin0}_S2_{Spin1}_L1_{Orbital0}_L2_{Orbital1}"
                
                # Ordnerstruktur erstellen
                CurrentFolder = os.path.join(SaveFolder, GFName)
                MakeDirectory(CurrentFolder)
                FileName = GFName + ".txt"
                FilePath = os.path.join(CurrentFolder, FileName)
                DataToSave = np.column_stack((Timeslices, G_Real_Avg, G_Real_Avg_Err))
                np.savetxt(FilePath, DataToSave, fmt="%.10f", delimiter="\t")
                
                #Create script to run MaxEnt 
                shutil.copy(ParameterFilePath, CurrentFolder)
                
                max_ent_dir = os.path.join(CurrentFolder, "logs_an_cont")
                max_ent_script = os.path.join(CurrentFolder, 'run_ana_cont_script.sh')
                MakeDirectory(max_ent_dir)
                
                
                with open (max_ent_script, 'w') as rsh:
                    rsh.write('''#!/bin/bash\n nohup {} {} {} {} {} {} {} '''.format(MaxEntBinary, "-AC_parameters",CurrentFolder + "/" + ParameterFileName,"-logs", CurrentFolder + "/" + "logs_an_cont/", "-AC_input_corr",CurrentFolder + "/" +FileName))
                permissioncommand = f"chmod +rwx {max_ent_script}"
                os.system(permissioncommand)
        print("Done!\n")
                




def detect_patterns():
    if "QMC_run0" not in MainFolderPath:
        find_patterns_in = Path(os.path.join(MainFolderPath, 'QMC_run0'))
    else:
        find_patterns_in = Path(MainFolderPath)
    
    all_files = list(find_patterns_in.glob('qmc_bin_averages1_*'))
    patterns=[]
    for file in all_files:
        filename=file.name
        if "sign" in filename or "part" in filename or "eq_time" in filename or "equal_time" in filename:
            continue
        else:
            filename=filename.replace('averages1','averages*')
            print(f"filename: {filename}")
            if "QMC_run0" not in MainFolderPath:
                patterns.append(f"QMC_run*/{filename}")
            else:
                patterns.append(f"{filename}")
    return patterns
    


# =============================================================================
# MAIN SCRIPT
# =============================================================================

if __name__ == '__main__':
    base_dir = Path(MainFolderPath)
    
    # patterns=detect_patterns()
    # print(f"Detected patterns: {patterns}")
    
    # if patterns:
    #     for pattern in patterns:
    #         print(f"Processing pattern: {pattern}")
    #         SaveFolder = os.path.join(os.path.abspath(args.save_folder), pattern.replace('*','all'))
    #         print(SaveFolder)
    #         files = list(base_dir.glob(pattern))
    #         main(files)
    # else:
    files = list(base_dir.glob(Filestructure))
    main(files)






#TODO: IMAGINARY PART

#TODO: Automatische detection der Namen der observables, und dann alle analysieren, außer es ist ein explizites pattern

#TODO: Add equal time analysis.
#TODO: implement qmc_folder path for "files? list(base_dir.glob(pattern))"
#TODO: FIx lookuperror
#TODO: TEST on Supermuc
#TODO: START SIMS FOR U6 U7 with old ...

