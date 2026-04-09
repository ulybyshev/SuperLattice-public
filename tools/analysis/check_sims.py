import numpy as np
import os
from ana_tools import pbr
import sys



def check_sims(general_log_path):
    
    def from_base_dir_get_qmc_bin_zero(general_log_path):
        base_dir = os.path.dirname(general_log_path)
        
        # Join the base directory with the target file name
        target_file = os.path.join(base_dir, "qmc_bin0.txt")
        
        # Check if the file exists and return the path
        if os.path.isfile(target_file):
            return target_file
        else:
            print(f"File not found: {target_file}")
            return None
     
    path = from_base_dir_get_qmc_bin_zero(general_log_path)
    data = np.loadtxt(path,skiprows=2)
#count_sweep	acceptance	max_inconsistency	current_phase.re	current_phase.im	number_of_blocks	number_of_skipped_blocks
    #0,1,2
    stats = np.mean(data,axis=0)
    if np.max(data[:,2])>10e-5:
        pbr(f"WARNING: your data seems to be numerically unstable with a max of \n {np.max(data[:,2])} \n for file {path}.\n Interrupting the analysis. Force analysis with '--force_ana'.")
        sys.exit(1)
    if stats[2]>10e-6:
        pbr(f"WARNING: your data seems to be numerically unstable with a mean of \n {stats[2]} \n for file {path}.\n Interrupting the analysis. Force analysis with '--force_ana'.")
        sys.exit(1)

if __name__=="__main__":
    general_log = "/Users/luis/Documents/_WORK/Coding/SL_COV_FINAL/SuperLattice/examples/example_lattice/QMC_run0/general_log.txt"
    check_sims(general_log)
