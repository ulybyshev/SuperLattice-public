#!/bin/bash
cd   $SUPERLATTICE_PATH/examples/example_lattice

nohup  $SUPERLATTICE_PATH/build/bin/superlat	 -test_geometry 			 \
						 -compute_eigenvalues 			 \
						 -dispersion 				 \
						 -logs  ./logs_TB_current_correlator	 \
						 -geometry_input  ./geometry.txt   	 \
						 -hoppings_input  ./hoppings.txt   	 \
						 -observablesNt  64  		   	 \
						 -observablesBeta 4.0  		   	 \
						 -observablesTB  		    	 \
						 -TB_corrI  current_correlator.txt  	  
