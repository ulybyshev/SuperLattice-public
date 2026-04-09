#!/bin/bash
cd   $SUPERLATTICE_PATH/examples/example_lattice

nohup   $SUPERLATTICE_PATH/build/bin/superlat	-test_geometry							\
						-compute_eigenvalues						\
						-dispersion							\
						-logs  ./QMC_run1						\
						-geometry_input  ./geometry.txt					\
						-hoppings_input  ./hoppings.txt					\
						-observablesNt  64						\
						-observablesBeta 4.0						\
						-QMC_openmp 4							\
						-QMC 10								\
						-QMC_Nsweeps 10							\
						-QMC_Nsweeps_therm 100						\
						-QMC_schur 5							\
						-QMC_potentialsD   ./hubbard_interaction_spin_channel.txt	\
						-QMC_corrI  current_correlator.txt				\
						-QMC_ED_obs 							\
						-QMC_corr1 							\
						-observables_k_values		./K_list.txt			\
						-QMC_corrR 	./plasmon_spinon_correlator.txt			\
						-QMC_eq_corr    ./D_wave_structure_factors.txt			
						