#!/bin/bash
cd   $SUPERLATTICE_PATH/examples/example_lattice

python3 analyseBins_current0.py  & wait
cd ./QMC_processing_current_correlator0 
rm -rf $(ls -d GF_single_el_K1_*_K2_*_S1_*_S2_*_L1_*_L2_* | grep -v 'GF_single_el_K1_0_K2_0_S1_0_S2_0_L1_0_L2_0') & wait
cd ..


python3 analyseBins_current1.py & wait
cd ./QMC_processing_current_correlator1 
rm -rf $(ls -d GF_single_el_K1_*_K2_*_S1_*_S2_*_L1_*_L2_* | grep -v 'GF_single_el_K1_0_K2_0_S1_0_S2_0_L1_0_L2_0') & wait
cd ..
