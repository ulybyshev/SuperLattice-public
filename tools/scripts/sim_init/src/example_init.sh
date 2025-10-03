#!/bin/bash
export sim_dir="/Users/luis/Documents/_WORK/Coding/SuperLattice/Square_Lattice/_SIMS"
for i in 4 6 8 10 12
do 
	mkdir "$i"_"$i" && cd "$i"_"$i"
	mkdir "$i"_"$i"_TB "$i"_"$i"_QMC "$i"_"$i"_QMC/"$i"_"$i"_bins "$i"_"$i"_QMC/"$i"_"$i"_ana
	#Change the geometry files
	cp -r ../../_src . &&  cd _src
	sed -i '' "1s/.*/$i $((i/2))/" geometry.txt
	cd ..
	#Change the script files
	cp -r ../../_scripts . &&  cd _scripts
	sed -i '' "1s|.*|cd $sim_dir/"$i"_"$i"/_src|" launch_TB.sh
	sed -i '' "1s|.*|cd $sim_dir/"$i"_"$i"/_src|" launch_QMC0.sh      
	sed -i '' "s|./logs_TB_current_correlator|$sim_dir/"$i"_"$i"/"$i"_"$i"_TB|g" launch_TB.sh
	sed -i '' "s|./QMC_run0|$sim_dir/"$i"_"$i"/"$i"_"$i"_QMC/"$i"_"$i"_bins|g" launch_QMC0.sh   
	sed -i '' "s|-observablesBeta [0-9][^ -]*|-observablesBeta ${i}.0|g" launch_TB.sh
	sed -i '' "s|-observablesBeta [0-9][^ -]*|-observablesBeta ${i}.0|g" launch_QMC0.sh
	#Change the QMC analysis script!
	sed -i '' "s|Square_Lattice|Square_Lattice/_SIMS/"$i"_"$i"/"$i"_"$i"_bins|" QMC_postprocessing.sh

	cd ../../
done	
