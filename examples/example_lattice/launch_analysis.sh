cd $SUPERLATTICE_PATH


python3 examples/example_lattice/analyseBins_general.py					\
 --sim_path "examples/example_lattice/" 							\
--save_folder "examples/example_lattice/QMC_processing_current_correlator0/" 			\
--general_log examples/example_lattice/QMC_run0/general_log.txt					\
--filestructure 'QMC_run*/qmc_bin_averages*_2el_irreg0.txt' 					\
--maxent_parameter "examples/example_lattice/parameters_an_cont_2el.txt" 			& wait


python3 examples/example_lattice/analyseBins_general.py					\
 --sim_path "examples/example_lattice/" 							\
--save_folder "examples/example_lattice/QMC_processing_current_correlator1/" 			\
--general_log examples/example_lattice/QMC_run0/general_log.txt					\
--filestructure 'QMC_run*/qmc_bin_averages*_2el_irreg1.txt' 					\
--maxent_parameter "examples/example_lattice/parameters_an_cont_2el.txt" 			& wait

python3 examples/example_lattice/analyseBins_general.py					\
 --sim_path "examples/example_lattice/" 							\
--save_folder "examples/example_lattice/QMC_processing_plasmon/" 				\
--general_log examples/example_lattice/QMC_run0/general_log.txt					\
--filestructure 'QMC_run*/qmc_bin_averages*_2el_reg0.txt' 					\
--maxent_parameter "examples/example_lattice/parameters_an_cont_2el.txt" 			& wait 


python3 examples/example_lattice/analyseBins_general.py					\
 --sim_path "examples/example_lattice/" 							\
--save_folder "examples/example_lattice/QMC_processing_spinon/"		 			\
--general_log examples/example_lattice/QMC_run0/general_log.txt					\
--filestructure 'QMC_run*/qmc_bin_averages*_2el_reg1.txt'					\
--maxent_parameter "examples/example_lattice/parameters_an_cont_2el.txt" 			& wait


python3 examples/example_lattice/analyseBins_general.py					\
 --sim_path "examples/example_lattice/" 							\
--save_folder "examples/example_lattice/QMC_processing_single_electron_GF" 			\
--general_log examples/example_lattice/QMC_run0/general_log.txt					\
--filestructure 'QMC_run*/qmc_bin_averages*_1el.txt' 					\
--maxent_parameter "examples/example_lattice/parameters_an_cont_1el.txt" 		& wait



