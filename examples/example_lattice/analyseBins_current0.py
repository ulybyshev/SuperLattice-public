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

debug = False


def MakeDirectory(directoryName):
    anwser = str
    if not os.path.exists(directoryName):
        os.makedirs(directoryName)
    else: 
        #warnings.warn(
        sys.exit("Directory {} already exists! Program stopped".format(directoryName))
    return 0



def read_geometry_file(filename):
    with open(filename, 'r') as f:
        lines = f.readlines()

    # First line: maybe size info, often not needed
    size_info = list(map(int, lines[0].split()))

    # Next three lines: lattice vectors
    lattice = np.array([list(map(float, lines[i].split())) for i in range(1, 4)])

    # Fourth line after lattice vectors: number of orbitals
    norb = int(lines[4].strip())

    # Next `norb` lines: orbital info (id + position)
    orbitals = []
    for i in range(norb):
        parts = lines[5 + i].split()
        orb_id = int(parts[0])
        position = list(map(float, parts[1:4]))
        orbitals.append((orb_id, position))

    # Remaining lines are context-dependent
    remaining_lines = lines[5 + norb:]

    return {
        "size_info": size_info,
        "lattice": lattice,
        "orbitals": orbitals,
        "remaining_lines": remaining_lines
    }





def read_QMC_file_onlySign(file_path):

    
    sign_eqTime = np.genfromtxt(file_path, skip_header=1, max_rows=2)

    sign_TimeDisplaced = np.genfromtxt(file_path, skip_header=4, max_rows=2)

    return sign_eqTime,sign_TimeDisplaced







def read_QMC_file(file_path,Norbitals,Ntimeslices):

    
    sign_eqTime = np.genfromtxt(file_path, skip_header=1, max_rows=2)

    sign_TimeDisplaced = np.genfromtxt(file_path, skip_header=4, max_rows=2)


    
    blocks = []
    
    N = 4 * Norbitals**2 * Ntimeslices  # lines per block
    
    
    header_lines = 7


    index_list = []
    with open(file_path, "r") as f:
        lines = f.readlines()
        
    i = header_lines
    while i < len(lines):
        # Parse and discard n1, n2
        n1, n2 = map(int, lines[i].strip().split())
        i += 2
        
        block_str = ''.join(lines[i:i+N])
        if debug: 
            print(f"block_str length: {len(block_str)}, N: {N}")
            print(f"np.fromstring(block_str, sep=' ', dtype=np.float64).shape: {np.fromstring(block_str, sep=' ', dtype=np.float64).shape}")
        data_block = np.fromstring(block_str, sep=' ', dtype=np.float64).reshape(N, -1)
        i += N

        blocks.append(data_block)  # only the data, no n1/n2
        index_list.append((n1, n2))
        
    return sign_eqTime,sign_TimeDisplaced,blocks,index_list

#%%

#QMC Simulation Infos

#FOR USER UPDATE Folder with the QMC bindata

# Read folder path from environment variable
basic_folder = os.environ.get("SUPERLATTICE_PATH")
if basic_folder is None:
    raise ValueError("Environment variable 'SUPERLATTICE_PATH' is not set. You need to run 'source configure.sh' in main.")

if debug:
    print("Basic folder: ", basic_folder)


MainFolderPath = basic_folder + "/examples/example_lattice/"
if debug:
    print("MainFolderPath: ", MainFolderPath)


#FOR USER UPDATE Number of steps in Euclidean time direction (must be the same as used in QMC)
Ntimeslices =  64


#FOR USER UPDATE QMC input file for the lattice geometry (it is assumed it is i the same folder as QMC bindata)
GeometryFilePath = MainFolderPath + "geometry.txt"
if debug:
    print("Geometry: ", GeometryFilePath)

GeometryFile = read_geometry_file(GeometryFilePath)
if debug:
    print("GeometryFile: ", GeometryFile)

Norbitals = len(GeometryFile['orbitals'])
if debug:
    print("Number of orbitals: ", Norbitals)




#%%

#FOR USER UPDATE structure of folders for QMC bindata: It is divided here in separate runs, each in the folder run0, run1, etc
Filestructure = "QMC_run*/qmc_bin_averages*_2el_irreg0.txt"

start = time.time()

base_dir = Path(MainFolderPath)

files = list(base_dir.glob(Filestructure))  # Adjust pattern as needed

if debug:
    for f in files:
        print(f)

Data_All = 0

full_data_arr = []
idx = 0
Counter = 0
RunBinCounter = []

print("Number of files: {}".format(len(files)))
NumberOfFiles = len(files)

if NumberOfFiles == 0:
    sys.exit("No files found! Program stopped")
    
mean = None
M2 = None
n = 0



#%%


values = np.zeros((len(files), 4))

#We assume the sign is only real!!

for i, filepath in enumerate(files):
    sign_eqTime, sign_TimeDisplaced = read_QMC_file_onlySign(filepath)
    
    values[i, 0] = sign_eqTime[0, 1]          # Eq time real
    values[i, 1] = sign_eqTime[1, 1]          # Eq time imag
    values[i, 2] = sign_TimeDisplaced[0, 1]   # TD real
    values[i, 3] = sign_TimeDisplaced[1, 1]   # TD imag

Sign_means = np.mean(values, axis=0)
Sign_sems = np.std(values, axis=0, ddof=1) / np.sqrt(len(files)) if len(files) > 1 else np.zeros(4)




#%%
for filepath in files:
    if Counter == 0:
        start2 = time.time()
    
    sign_eqTime,sign_TimeDisplaced,DataBin,DataIndexing = read_QMC_file(filepath,Norbitals,Ntimeslices)
    sign_eqTime_Real,sign_eqTime_Im = sign_eqTime[0,1],sign_eqTime[1,1]
    sign_TimeDisplaced_Real,sign_TimeDisplaced_Im = sign_TimeDisplaced[0,1],sign_TimeDisplaced[1,1]
    
    data = np.array(DataBin)
    
    
    #we assume the sign is real!
    data[..., -4:] *= sign_TimeDisplaced_Real / Sign_means[2]

    if Counter == 0:
        end2 = time.time()
        TimeOneFile = end2-start2
        print("Expected Runtime: ",TimeOneFile*NumberOfFiles)
    
    if (Counter+1) % (NumberOfFiles//10) == 0:
        print(f"Analyzed file nr. {Counter}/{NumberOfFiles} = { 100* Counter/NumberOfFiles }%")
    Counter += 1
    
    
    if mean is None:
        mean = np.zeros_like(data, dtype=np.float64)
        M2 = np.zeros_like(data, dtype=np.float64)

    n += 1
    delta = data - mean
    mean += delta / n
    delta2 = data - mean
    M2 += delta * delta2
    

if n > 1:
    variance = M2 / (n - 1)
    sem = np.sqrt(variance / n)
else:
    variance = np.zeros_like(mean)
    sem = np.zeros_like(mean)

end = time.time()
print(f"Elapsed time: {end - start:.6f} seconds")




#%%

DoSaveData =True



#FOR USER UPDATE  #Folder Where final correlators serving as a input data for MaxEnt Data will be stored
SaveFolder = basic_folder + "/examples/example_lattice/QMC_processing_current_correlator0/"


#FOR USER UPDATE  #Folder Where parameter file for MaxEnt is stored
ParameterFolder = basic_folder + "/examples/example_lattice/"
#FOR USER UPDATE  filename of the parameter file for MaxEt
ParameterFileName = "parameters_an_cont.txt"

ParameterFilePath = ParameterFolder + ParameterFileName
#FOR USER UPDATE  binary file for analytical continuation
MaxEntBinary =  basic_folder + "/build/bin/an_cont"




#%%

if DoSaveData ==True:
    labels = [
        "Sign_EqTime_Real",
        "Sign_EqTime_Imag",
        "Sign_TimeDisplaced_Real",
        "Sign_TimeDisplaced_Imag"
    ]

    with open(SaveFolder + "sign_means_and_errors.txt", "w") as f:
        f.write(f"{'Quantity':<20} {'Mean':>15} {'SEM':>15}\n")
        for label, signmean, signsem in zip(labels, Sign_means, Sign_sems):
            f.write(f"{label:<20} {signmean:15.6e} {signsem:15.6e}\n")

    for i, Kvec in enumerate(DataIndexing):
        Data_avg = mean[i]
        Data_sem = sem[i]
        num_blocks = Data_avg.shape[0]//Ntimeslices
        K1,K2 = Kvec
    
    
        for blockindex in range(num_blocks):
            DataAtBlock = Data_avg[blockindex*Ntimeslices:(blockindex+1)*Ntimeslices, :]
            SemAtBlock = Data_sem[blockindex*Ntimeslices:(blockindex+1)*Ntimeslices, :]
            Spin0 = int(DataAtBlock[0,1])
            Spin1 =  int(DataAtBlock[0,2])
            Orbital0 = int(DataAtBlock[0,3])
            Orbital1 = int(DataAtBlock[0,4])
            
            G_Real_Avg =  DataAtBlock[:,5]
            G_Real_Avg_Err = SemAtBlock[:,5]
            Timeslices =  DataAtBlock[:,0]
            

            
            GFName = f"GF_single_el_K1_{K1}_K2_{K2}_S1_{Spin0}_S2_{Spin1}_L1_{Orbital0}_L2_{Orbital1}"
            
            os.chdir(SaveFolder)
            MakeDirectory(GFName)
            
            CurrentFolder = SaveFolder +  GFName + "/"
            os.chdir(CurrentFolder)
            
            FileName = GFName + ".txt"
            print(FileName)
            shutil.copy(ParameterFilePath, CurrentFolder)
            MakeDirectory("logs_an_cont")
    
            DataToSave = np.column_stack((Timeslices, G_Real_Avg, G_Real_Avg_Err))

            # Save to text file
            np.savetxt( FileName, DataToSave, fmt="%.10f", delimiter="\t")
            
            
            
            with open ('run_ana_cont_script.sh', 'w') as rsh:
            #     rsh.write('''\
            # nohup /home/areingruber/Programs/SuperLattice/bin/superlat -test_geometry -only_spectrum  -observablesBeta {}  -observablesNt 10   -observables   ./current_D0.txt   -logs ./       -geometry_input ./geometry.txt -hoppings_input   ./hoppings.txt  -potentials_input ./potentials_dummy.txt & wait
            # '''.format(Beta))
                rsh.write('''nohup {} {} {} {}  '''.format(MaxEntBinary,CurrentFolder+ParameterFileName,CurrentFolder + "logs_an_cont/", CurrentFolder + FileName))
            permissioncommand = "chmod +rwx ./run_ana_cont_script.sh"
            os.system(permissioncommand)
            
            
            
            
            
            
#%%
















































