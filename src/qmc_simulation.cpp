#include "QMC/qmc_simulation.h"
#ifdef   __QMC_USAGE


const std::vector<field_type>& get_supported_fields(global_update_type type) {
	static const std::vector<field_type> no_fields;
	static const std::vector<field_type> empty  = {field_type::discrete_field, field_type::continuous_eigenvalues, field_type::continuous_matrix};
    static const std::vector<field_type> hmc  = {field_type::continuous_eigenvalues, field_type::continuous_matrix};
    static const std::vector<field_type> langevin     = {field_type::continuous_eigenvalues, field_type::continuous_matrix};
    switch (type) {
    	case global_update_type::empty: return empty;
        case global_update_type::global_HMC: return hmc;
        case global_update_type::global_Langevin: return langevin;
    }
    return no_fields;
}
const std::vector<field_type>& get_supported_fields(Tlocal_update_type type) {
	static const std::vector<field_type> no_fields;
	static const std::vector<field_type> empty  = {field_type::discrete_field, field_type::continuous_eigenvalues, field_type::continuous_matrix};
	static const std::vector<field_type> basic  = {field_type::continuous_eigenvalues, field_type::continuous_matrix};
    static const std::vector<field_type> hmc  = {field_type::continuous_eigenvalues, field_type::continuous_matrix};
    static const std::vector<field_type> langevin     = {field_type::continuous_eigenvalues, field_type::continuous_matrix};
    switch (type) {
    	case Tlocal_update_type::empty: return empty;
        case Tlocal_update_type::Tlocal_basic: return basic;
        case Tlocal_update_type::Tlocal_HMC: return hmc;
       case Tlocal_update_type::Tlocal_Langevin: return langevin;
    }
     return no_fields;
}
const std::vector<field_type>& get_supported_fields(STlocal_update_type type) {
	static const std::vector<field_type> no_fields;
	static const std::vector<field_type> empty  = {field_type::discrete_field, field_type::continuous_eigenvalues, field_type::continuous_matrix};
    static const std::vector<field_type> basic  = {field_type::discrete_field, field_type::continuous_eigenvalues, field_type::continuous_matrix};
    switch (type) {
        case STlocal_update_type::empty: return empty;
        case STlocal_update_type::STlocal_basic: return basic;
    }
     return no_fields;
}


bool contains_field(const std::vector<field_type>& vec, field_type target) {
    for (field_type f : vec) {
        if (f == target) {
            return true;
        }
    }
    return false;
}

int qmc_simulation::current_id = 0;

qmc_simulation::qmc_simulation(int N_sweeps_in, qmc_lattice_base* LAT_QMC_in, qmc_output_setup* current_output_setup_in)
{
	N_current_sweeps=N_sweeps_in;
	LAT_QMC_current=LAT_QMC_in;
	update_value=STlocal_update_type::empty;

	LAT_OBS_current=new qmc_observables(LAT_QMC_current);
	compute_observables=true;

	current_id++;

	char filename[1024];
	sprintf(filename, "qmc_bin%d.txt", current_id-1);//so that 0-th bin is always spent on thermalization
	log_file=fopen_my(filename, "w");

	if(_QMC_save_configurations)
	{
		char filename_conf[1024];
		sprintf(filename_conf, "qmc_bin%d_conf.txt", current_id-1);//so that 0-th bin is always spent on thermalization
		conf_file=fopen_my(filename_conf, "w");
	}

	if(LAT_QMC_current->get_number_fermionic_determinants()>1)
	{
		if(LAT_QMC_current->get_fermionic_det(0)->Nt!=LAT_QMC_current->get_fermionic_det(1)->Nt)
		{
			fprintf(log_file, "ERROR: different Euclidean time sizes of fermionic determinants\n");
			fflush(log_file);
		}
		if(LAT_QMC_current->get_fermionic_det(0)->number_schur_iterations!=LAT_QMC_current->get_fermionic_det(1)->number_schur_iterations)
		{
			fprintf(log_file, "ERROR: different number_schur_iterations in fermionic determinants\n");
			fflush(log_file);
		}
	}


	//for stabilization blocks
    maxrange=1;
    {
		int count_r=1;
		for(count_r=1;count_r<=LAT_QMC_current->get_fermionic_det(0)->number_schur_iterations;count_r++)
		{
	    	maxrange*=2;
		}
    }
    number_of_blocks=LAT_QMC_current->get_fermionic_det(0)->Nt/maxrange;
    maxrange/=2;

    initial_times=new int[number_of_blocks];
    initial_times[0]=LAT_QMC_current->get_fermionic_det(0)->Nt/2-1;
    for(int count_block=1; count_block<number_of_blocks; count_block++)
    {
        initial_times[count_block]=(initial_times[count_block-1]+maxrange)%(LAT_QMC_current->get_fermionic_det(0)->Nt/2);
    }
    /////////////


	if(_QMC_corr_skip_blocks<0)
		block_corr_measuring_interval= number_of_blocks;
	else if(_QMC_corr_skip_blocks+1> number_of_blocks)
		block_corr_measuring_interval= number_of_blocks;
	else
		block_corr_measuring_interval= _QMC_corr_skip_blocks+1;

	current_output_setup=current_output_setup_in;

	//initialization of data for stabilization
	STAB_current = new stabilization_schur<complex_square_dense_matrix, complex_vector_dense>[LAT_QMC_current->get_number_fermionic_determinants()];
	for(int count_det=0; count_det<LAT_QMC_current->get_number_fermionic_determinants(); count_det++)
	{
		STAB_current[count_det].format(LAT_QMC_current->get_fermionic_det(count_det));
	}

}


qmc_simulation::~qmc_simulation()
{
	delete[] initial_times;
	fclose(log_file);
	if(_QMC_save_configurations)
	{
		fclose(conf_file);
	}
	delete LAT_OBS_current;

	delete[] STAB_current;
}


//all sweeps for one bin
double qmc_simulation::one_bin()
{
	std::vector<field_type> all_fields = {
        field_type::discrete_field,
        field_type::continuous_eigenvalues,
        field_type::continuous_matrix
    };
    double acceptance_rate=0.0;
    
	if(compute_observables)
		LAT_OBS_current->memory_allocation_one_bin();

    std::visit([this, &all_fields, &acceptance_rate](auto&& arg) { 
        using T = std::decay_t<decltype(arg)>;
        if constexpr (std::is_same_v<T, global_update_type>)
        {
            std::vector<global_update_type> current_update_list = {arg, arg, arg};
            acceptance_rate=global_bin(current_update_list, all_fields);
        }
        else if constexpr (std::is_same_v<T, Tlocal_update_type>)
        {
            std::vector<Tlocal_update_type> current_update_list = {arg, arg, arg};
            acceptance_rate=Tlocal_bin(current_update_list, all_fields);
        }
        else if constexpr (std::is_same_v<T, STlocal_update_type>)
        {
            std::vector<STlocal_update_type> current_update_list = {arg, arg, arg};
            acceptance_rate=STlocal_bin(current_update_list, all_fields);
        }
    }, update_value);

	if(compute_observables)
		LAT_OBS_current->postprocessing_one_bin();

    return acceptance_rate;
}




double qmc_simulation::global_bin(std::vector<global_update_type> current_update_list, std::vector<field_type> current_field_list)
{
	return 0.0;
}
double qmc_simulation::Tlocal_bin(std::vector<Tlocal_update_type> current_update_list, std::vector<field_type> current_field_list)
{
	return 0.0;
}
double qmc_simulation::STlocal_bin(std::vector<STlocal_update_type> current_update_list, std::vector<field_type> current_field_list)
{
	double acceptance_rate=0.0;
	complex current_phase_from_file;//only used if configuraions are imported from file
	if(file_for_import!=NULL)
	{
		if(!LAT_QMC_current->import_configuration(file_for_import, &current_phase_from_file))
			return 0.0;
	}


	//computation of initial GF in the begining of the first stabilization block
	complex_square_dense_matrix** propagators=new complex_square_dense_matrix*[LAT_QMC_current->get_number_fermionic_determinants()];
	complex_square_dense_matrix* propagators_current=new complex_square_dense_matrix[LAT_QMC_current->get_number_fermionic_determinants()];
	for(int count_det=0; count_det<LAT_QMC_current->get_number_fermionic_determinants(); count_det++)
	{
		propagators[count_det]=new complex_square_dense_matrix[LAT_QMC_current->get_fermionic_det(count_det)->Nt/2];
       	propagators[count_det][initial_times[0]].format(LAT_QMC_current->get_fermionic_det(count_det)->Nxy2);
		STAB_current[count_det].schur_prepare_matrixes( -1, 1);
		int current_times[1];
		current_times[0]=initial_times[0];//count_block=0
        STAB_current[count_det].schur_propagators0_wrapper(propagators[count_det], current_times, 1);

        LAT_QMC_current->get_fermionic_det(count_det)->schur_kill_matrixes(1);
        propagators_current[count_det].format(LAT_QMC_current->get_fermionic_det(count_det)->Nxy2);
        propagators_current[count_det]=propagators[count_det][initial_times[0]];
	}
	


	////////////////////////////////
	STlocal_update_type  types_of_updates[3]; //0 - for discrete field, 1- for cont_sq field; 2- for cont_matrix field
	for(int count_field_type=0; count_field_type<3; count_field_type++)
	{
		types_of_updates[count_field_type]=STlocal_update_type::empty;
	}
	for(unsigned int count_field_type=0; count_field_type<current_field_list.size(); count_field_type++)
	{
		switch(current_field_list[count_field_type])
		{
			case field_type::discrete_field:
			{
				if(contains_field(get_supported_fields(current_update_list[count_field_type]), field_type::discrete_field))
					types_of_updates[0]=current_update_list[count_field_type];
				break;
			} 
			case field_type::continuous_eigenvalues:
			{
				if(contains_field(get_supported_fields(current_update_list[count_field_type]), field_type::continuous_eigenvalues))
					types_of_updates[1]=current_update_list[count_field_type];
				break;
			} 
			case field_type::continuous_matrix:
			{
				if(contains_field(get_supported_fields(current_update_list[count_field_type]), field_type::continuous_matrix))
					types_of_updates[2]=current_update_list[count_field_type];
				break;
			} 
		}
	}

	//actual sweeps
	if(compute_observables)
	{
		fprintf(log_file, "#time displacement measurements each %d-th block\n", block_corr_measuring_interval); fflush(log_file);
	}

	if(file_for_import==NULL)
	{
		fprintf(log_file, "Sweeps list: \ncount_sweep\tacceptance\tmax_inconsistency\tcurrent_phase.re\tcurrent_phase.im\tnumber_of_blocks\tnumber_of_skipped_blocks\n");fflush(log_file);
	}
	else
	{
		fprintf(log_file, "Sweeps list: \ncount_sweep\tacceptance\tmax_inconsistency\tcurrent_phase.re\tcurrent_phase.im\tnumber_of_blocks\tnumber_of_skipped_blocks\t phase_from_file.re\tphase_from_file.im\n");fflush(log_file);
	}
	for(int count_sweep=0; count_sweep<N_current_sweeps; count_sweep++)
	{
		double  maximum_inconsistency=0.0, local_acceptance_rate=0.0;
		int number_skipped_blocks=0;
		complex local_phase;
		local_acceptance_rate=STlocal_sweep(types_of_updates, propagators_current,  &maximum_inconsistency, &local_phase, &number_skipped_blocks);
		acceptance_rate+=local_acceptance_rate;
		fprintf(log_file, "%d\t%.15le\t%.15le\t%.15le\t%.15le\t%d\t%d\t", count_sweep, local_acceptance_rate, maximum_inconsistency, local_phase.re, local_phase.im, number_of_blocks, number_skipped_blocks);

		if(file_for_import!=NULL)
		{
			fprintf(log_file,"%.15le\t%.15le\n", current_phase_from_file.re, current_phase_from_file.im);
			if(!LAT_QMC_current->import_configuration(file_for_import, &current_phase_from_file))
				break;
		}
		else
			fprintf(log_file,"\n");

		fflush(log_file);
	}


	for(int count_det=0; count_det<LAT_QMC_current->get_number_fermionic_determinants(); count_det++)
	{
		delete[] propagators[count_det];
	}
	delete[] propagators;
	delete[] propagators_current;

	return acceptance_rate/(double)N_current_sweeps;
}


//update construction: GF from schur - evolution - get final evolved GF
//next update - compare final evolved GF (from the last update) with the initial one from Schur


double qmc_simulation::global_sweep(global_update_type*types_of_updates)
{
	return 0.0;
}
double qmc_simulation::Tlocal_sweep(Tlocal_update_type* types_of_updates)
{
	return 0.0;
}


double qmc_simulation::STlocal_sweep(STlocal_update_type* types_of_updates, complex_square_dense_matrix* initial_final_GF,  double* maximum_inconsistency, complex* last_phase, int* number_skipped_blocks)
{
	double accepted_count=0.0;
	double rejected_count=0.0;
	complex im1(0.0,1.0);

	//for calculation of time displaced observables
	complex_square_dense_matrix_float** propagators_time_displaced=new complex_square_dense_matrix_float*[LAT_QMC_current->get_number_fermionic_determinants()];
	complex_square_dense_matrix_float** propagators_time_displaced_inv=new complex_square_dense_matrix_float*[LAT_QMC_current->get_number_fermionic_determinants()];

	//////////

	complex_square_dense_matrix** propagators=new complex_square_dense_matrix*[LAT_QMC_current->get_number_fermionic_determinants()];
	complex_square_dense_matrix** propagators_for_update=new complex_square_dense_matrix*[LAT_QMC_current->get_number_fermionic_determinants()];
	complex_square_dense_matrix** propagators_before_update=new complex_square_dense_matrix*[LAT_QMC_current->get_number_fermionic_determinants()];
	for(int count_det=0; count_det<LAT_QMC_current->get_number_fermionic_determinants(); count_det++)
	{
		propagators_for_update[count_det]=new complex_square_dense_matrix;
		propagators_before_update[count_det]=new complex_square_dense_matrix;
		propagators_for_update[count_det]->format(LAT_QMC_current->get_fermionic_det(count_det)->Nxy2);
		propagators_before_update[count_det]->format(LAT_QMC_current->get_fermionic_det(count_det)->Nxy2);
	}
	for(int count_det=0; count_det<LAT_QMC_current->get_number_fermionic_determinants(); count_det++)
	{
		propagators[count_det]=new complex_square_dense_matrix[LAT_QMC_current->get_fermionic_det(count_det)->Nt/2];
		propagators_time_displaced[count_det]=new complex_square_dense_matrix_float[LAT_QMC_current->get_fermionic_det(count_det)->Nt/2];
       	propagators_time_displaced_inv[count_det]=new complex_square_dense_matrix_float[LAT_QMC_current->get_fermionic_det(count_det)->Nt/2];
		if(LAT_OBS_current->N_reg_corr!=0 || LAT_OBS_current->N_irreg_corr!=0 || LAT_OBS_current->N_ED_corr!=0)
		{
			for(int count_block=0; count_block<LAT_QMC_current->get_fermionic_det(count_det)->Nt/2; count_block++)
    		{
        		propagators[count_det][count_block].format(LAT_QMC_current->get_fermionic_det(count_det)->Nxy2);
    		}
		}
		else
		{
			for(int count_block=0; count_block<number_of_blocks; count_block++)
	   		{
	        		propagators[count_det][initial_times[count_block]].format(LAT_QMC_current->get_fermionic_det(count_det)->Nxy2);
	    	}
		}
		if((_QMC_corr1 || _QMC_corrR || _QMC_corrI || _QMC_ED_corr))	
		for(int count_d_t=0; count_d_t<LAT_QMC_current->get_fermionic_det(count_det)->Nt/2; count_d_t++)
		{
			propagators_time_displaced[count_det][count_d_t].format(LAT_QMC_current->get_fermionic_det(count_det)->Nxy2);
			if(LAT_OBS_current->N_reg_corr!=0 || LAT_OBS_current->N_irreg_corr!=0 || LAT_OBS_current->N_ED_corr!=0)
				propagators_time_displaced_inv[count_det][count_d_t].format(LAT_QMC_current->get_fermionic_det(count_det)->Nxy2);
		}
	}

    for(int count_block=0; count_block<number_of_blocks; count_block++)
    {
		//stabilization
		//full schur  solver
		int sector_index=0, init_container=1;
		if(file_for_import!=NULL)
		{
			if(count_block==0)
				sector_index=-1;//configuration was updated in qmc_bin function in between of seeps, so all matrixes must be computed from scratch
				//for TB runs we do not this update, because only one sweep is done, and initialiaztion for it is done in qmc_bin function initial schur decomposition
			else
				sector_index=count_block-1;
		}
		else
		{
 			if(count_block!=0)
			{
		    	sector_index=count_block-1;
			}
			else // the matrixes are already initialized previously, even for the first run 
			{    
				sector_index=number_of_blocks-1; 
			}
		}
		for(int count_det=0; count_det<LAT_QMC_current->get_number_fermionic_determinants(); count_det++)
		{;
		    STAB_current[count_det].schur_prepare_matrixes( sector_index, init_container);
		}


		//first propagator
		{
			int current_times[1];
			current_times[0]=initial_times[count_block];
   			for(int count_det=0; count_det<LAT_QMC_current->get_number_fermionic_determinants(); count_det++)
			{;
	       		STAB_current[count_det].schur_propagators0_wrapper(propagators[count_det], current_times, 1);
        	}
		}
	
		int start_time=initial_times[count_block];///we update field in the time slices start_time....end_time

		///////////////////
		//consistency check - skipped for the 0th block if configurations are imported
		bool flag_skip_block=false;
		if(!(file_for_import!=NULL && count_block==0))
		{
			for(int count_det=0; count_det<LAT_QMC_current->get_number_fermionic_determinants(); count_det++)
	    	{
	    		matrix_minus(propagators_for_update[0], &(initial_final_GF[count_det]), &(propagators[count_det][start_time]));
	    		double upper_limit=propagators_for_update[0]->largest_element();
	    		if( (*maximum_inconsistency<upper_limit))
				*maximum_inconsistency=upper_limit;
				if(upper_limit>_tolerance_GF_inconsystency)
				{
					flag_skip_block=true;
				}
			}	
		}
		if(flag_skip_block)
		{
			*number_skipped_blocks=*number_skipped_blocks+1;
		}
	//////////////////
		//current phase calculation
		double det_phase=0.0;
		for(int count_det=0; count_det<LAT_QMC_current->get_number_fermionic_determinants(); count_det++)
	    {
	    	double ln_det_modulus_current=0.0, det_phase_current=0.0;
			LAT_QMC_current->get_fermionic_det(count_det)->schur_log_el_determinant(&ln_det_modulus_current, &det_phase_current);
			det_phase+=det_phase_current;
		}
		if(LAT_QMC_current->flag_spin_symmetry==spin_structure::single_det_up_det_down)
		{
			if(LAT_QMC_current->get_number_fermionic_determinants()>1)
			{
				fprintf(log_file, "ERROR: inconsistency in number of fermionic determinants\n");fflush(log_file);
			}
			else
				det_phase*=2.0;
		}
		if(LAT_QMC_current->flag_spin_symmetry==spin_structure::single_det_up_det_down_conj)
		{
			if(LAT_QMC_current->get_number_fermionic_determinants()>1)
			{
				fprintf(log_file, "ERROR: inconsistency in number of fermionic determinants\n");fflush(log_file);
			}
			else
				det_phase=0.0;
		}
		complex bosonic_action=LAT_QMC_current->bosonic_action(false);
		complex phase_factor=exp(-im1*(-det_phase + bosonic_action.im));//will contain actual phase for observables
		for(int count_det=0; count_det<LAT_QMC_current->get_number_fermionic_determinants(); count_det++)
		{
			*propagators_for_update[count_det]=propagators[count_det][initial_times[count_block]];
		}
	//////////////////
		//calculation of time-displaced obsevables taking into account that allmatrixes and phase factor are ready
		if(compute_observables && count_block%block_corr_measuring_interval==0 && !flag_skip_block && (_QMC_corr1 || _QMC_corrR || _QMC_corrI || _QMC_ED_corr))
		{
			compute_time_displaced_GF(propagators_time_displaced, start_time, false);
			if(LAT_OBS_current->N_reg_corr!=0 || LAT_OBS_current->N_irreg_corr!=0 || LAT_OBS_current->N_ED_corr!=0)
			{
				compute_time_displaced_GF(propagators_time_displaced_inv,  start_time, true);
				for(int count_det=0; count_det<LAT_QMC_current->get_number_fermionic_determinants(); count_det++)
				{
					STAB_current[count_det].schur_propagators0_all( propagators[count_det] );
				}	
			}
			LAT_OBS_current->update_time_displaced_observables(phase_factor, start_time, propagators_time_displaced, propagators_time_displaced_inv,  propagators);
		}
		if(_QMC_save_configurations && count_block==0 && compute_observables && !flag_skip_block) //saving of configurations is done inside sweepnroutine to avoid saving of exceptional configurations (flaG_skip_block should be taken into account)
				LAT_QMC_current->print_configuration(conf_file, phase_factor);
	///////////////////
		for(int count_det=0; count_det<LAT_QMC_current->get_number_fermionic_determinants(); count_det++)
		{;
			LAT_QMC_current->get_fermionic_det(count_det)->schur_kill_matrixes(1);
		}

		//////////////////////
		for(int time_counter=0;time_counter<maxrange;time_counter++)
		{
	    	int count_t=(start_time+time_counter)%(LAT_QMC_current->get_fermionic_det(0)->Nt/2);
	    	/////////////////////////////


	    	constexpr field_type all_field_types[] = { field_type::discrete_field,field_type::continuous_eigenvalues,field_type:: continuous_matrix};
	    	int count_field_type=0;
	    	for (field_type current_field_type : all_field_types)
	    	{
	    	
	    	int exponent_count[2];
	    	exponent_count[0]=0;exponent_count[1]=0;
	    	//update of discrete field
	    	while(1)
	    	{	


#ifdef __DEBUG_OUTPUT
#include "QMC/qmc_simulation_debug/qmc_simulation_debug_part1.h"
#endif


	    		//identification of the regime, when update is finished:
				if(LAT_QMC_current->get_number_fermionic_determinants()==1 && 
					exponent_count[0]==LAT_QMC_current->get_fermionic_det(0)->get_number_exponents(current_field_type))
					break;
				else
				{
					if(exponent_count[0]==LAT_QMC_current->get_fermionic_det(0)->get_number_exponents(current_field_type)  &&  
	    				exponent_count[1]==LAT_QMC_current->get_fermionic_det(1)->get_number_exponents(current_field_type) )
						break;
				}

	    		//identification of single-determinant regime
	    		bool flag_single_determinant=false;
	    		int index_det_for_update=-1;
	    		if(LAT_QMC_current->get_number_fermionic_determinants()==1)
	    		{
	    			flag_single_determinant=true;
	    			index_det_for_update=0;
	    		}
	    		else
	    		{
	    			if(exponent_count[0]==LAT_QMC_current->get_fermionic_det(0)->get_number_exponents(current_field_type)  || 
	    				exponent_count[1]==LAT_QMC_current->get_fermionic_det(1)->get_number_exponents(current_field_type) )
	    			{
	    				flag_single_determinant=true;
	    				if(exponent_count[0]==LAT_QMC_current->get_fermionic_det(0)->get_number_exponents(current_field_type))
	    					index_det_for_update=1;
	    				else
	    					index_det_for_update=0;
	    			}
	    		}

	    		//choice of the field for proposal and which determinants to take into account in accept-reject
	    		int index_field_for_update=-1;
	    		bool two_det_selection=false;
	    		int index_det_for_selection=-1;
	    		if(flag_single_determinant)
	    		{//single determinant regime
	   				index_field_for_update=LAT_QMC_current->get_fermionic_det(index_det_for_update)->get_index_field(current_field_type, exponent_count[index_det_for_update]); 			
	    			index_det_for_selection=index_det_for_update;
	    		}
	    		else
	    		{//two-determinant regime
	    			int index_field0=LAT_QMC_current->get_fermionic_det(0)->get_index_field(current_field_type, exponent_count[0]); 			
	    			int index_field1=LAT_QMC_current->get_fermionic_det(1)->get_index_field(current_field_type, exponent_count[1]);
	    			if(index_field0==index_field1)
	    			{
	    				two_det_selection=true;
	    				index_field_for_update=index_field0; 
	    			}
	    			else if(index_field0<index_field1)
	    			{
	    				index_det_for_selection=0;
	    				index_field_for_update=index_field0; 
	    			}
	    			else
	    			{
	    				index_det_for_selection=1;
	    				index_field_for_update=index_field1; 
	    			}
	    		}

	    		//creation of the new field
	    		bool flag_update=false;
				double factor_update=0.0;
	    		if(types_of_updates[count_field_type]==STlocal_update_type::STlocal_basic)
	    		{
	    				factor_update=LAT_QMC_current->local_proposal_field (current_field_type, count_t, index_field_for_update);
	    				flag_update=true;
	    		}

				complex R_det_debug(0.0,0.0);
	    		bool flag_accepted=false;
	    		int indexes_GF_for_change[2];
	    		complex phase_factor_update_difference;
	    		if(two_det_selection)
	    		{
	    				indexes_GF_for_change[0]=0;indexes_GF_for_change[1]=1;
	    		}
	    		else
	    		{
	    				indexes_GF_for_change[0]=index_det_for_selection;
	    		}
	    		if(flag_update)
	    		{//update was made: we try to compute new det and new GF and accept-reject 
	    			
	    			complex R_det(1.0,0.0);//absolute value of ratio of determinants for accept-reject
	    			for(int count_det_for_selection=0; count_det_for_selection< (two_det_selection ? 2 :1) ;count_det_for_selection++ )
	    			{//change of green functions and calculation of the ratio of determinants for determinant indexes_GF_for_change[count_det_for_selection]
						*propagators_before_update[indexes_GF_for_change[count_det_for_selection]]=*propagators_for_update[indexes_GF_for_change[count_det_for_selection]];
	    				complex R_det_current(0.0,0.0);
	    				LAT_QMC_current->get_fermionic_det(indexes_GF_for_change[count_det_for_selection])->
	    						update_attempt (&R_det_current,current_field_type, count_t, exponent_count[indexes_GF_for_change[count_det_for_selection]], propagators_for_update[indexes_GF_for_change[count_det_for_selection]]);
	    				R_det=R_det*R_det_current;
	    			
						R_det_debug=R_det_current;
					}
	    			if(!two_det_selection)
	    			{
	    				if(LAT_QMC_current->flag_spin_symmetry==spin_structure::single_det_up_det_down)
							R_det=R_det*R_det;
						else if(LAT_QMC_current->flag_spin_symmetry==spin_structure::single_det_up_det_down_conj)
							R_det=R_det*~R_det;
	    			}
	    			complex gamma_relation=exp(-LAT_QMC_current->delta_bosonic_action(current_field_type, count_t, index_field_for_update));
		   			R_det=R_det*gamma_relation*factor_update;
		    		double lambda=gsl_rng_uniform(LAT_QMC_current->mtrand);
		    		phase_factor_update_difference=exp(im1*(phase(R_det)));
		    		if(fabs(R_det)>lambda)
		    		{
						flag_accepted=true;
						accepted_count+=1.0;
		    		}
		    		else
		    		{
						rejected_count+=1.0;
		    		}

	    		}
				else
				{//update was not made - either configuration was imported of we have defaulted to TB calculation
					rejected_count+=1.0;
		    		for(int count_det_for_selection=0; count_det_for_selection< (two_det_selection ? 2 :1) ;count_det_for_selection++ )
	    			{//change of green functions and calculation of the ratio of determinants for determinant indexes_GF_for_change[count_det_for_selection]
						*propagators_before_update[indexes_GF_for_change[count_det_for_selection]]=*propagators_for_update[indexes_GF_for_change[count_det_for_selection]];
					}
				}

	    		if(flag_accepted)
	    		{
	    			for(int count_det_for_selection=0; count_det_for_selection< (two_det_selection ? 2 :1) ;count_det_for_selection++ )
	    			{
						exponent_count[count_det_for_selection]++;
	    			}
	    			//new fields - to old fields
	    			LAT_QMC_current->new_field_to_old_field(current_field_type, count_t, index_field_for_update);
	    			phase_factor=phase_factor*phase_factor_update_difference;


#ifdef __DEBUG_OUTPUT
#include "QMC/qmc_simulation_debug/qmc_simulation_debug_part2.h"
#endif


	    		}
	    		else//simple evolution
	    		{
    				for(int count_det_for_selection=0; count_det_for_selection< (two_det_selection? 2 :1) ;count_det_for_selection++ )
	    			{
	    				LAT_QMC_current->get_fermionic_det(indexes_GF_for_change[count_det_for_selection])->
	    						GF_evolution (current_field_type, count_t, exponent_count[indexes_GF_for_change[count_det_for_selection]], propagators_before_update[indexes_GF_for_change[count_det_for_selection]]);
	    				*propagators_for_update[indexes_GF_for_change[count_det_for_selection]]=*propagators_before_update[indexes_GF_for_change[count_det_for_selection]];
	    				exponent_count[count_det_for_selection]++;
					}

#ifdef __DEBUG_OUTPUT
#include "QMC/qmc_simulation_debug/qmc_simulation_debug_part3.h"
#endif

	    		}

	    		
				*last_phase=phase_factor;

			}//end of update of one type of fields in current time slice 
			count_field_type++;
			}//end of update over all types of fields in current timeslice

			//calculation of equal-time observables after local update
			if(compute_observables && !flag_skip_block)
			{
	    			LAT_OBS_current->update_equal_time_observables( phase_factor, propagators_for_update);
			}


			//evolution of propagators with kinetic energy
			for(int count_det=0; count_det<LAT_QMC_current->get_number_fermionic_determinants(); count_det++)
			{
				matrix_mult_matrix_openmp( propagators_before_update[count_det], LAT_QMC_current->get_fermionic_det(count_det)->h_inv, propagators_for_update[count_det]);
				matrix_mult_matrix_openmp( propagators_for_update[count_det],  propagators_before_update[count_det], LAT_QMC_current->get_fermionic_det(count_det)->h_matrix_dense);
			}


	    	
	    }//end of update of current time slice


	    for(int count_det=0; count_det<LAT_QMC_current->get_number_fermionic_determinants(); count_det++)
		{
			initial_final_GF[count_det]=*propagators_for_update[count_det];
		}
	
    }//end of the loop for blocks





	for(int count_det=0; count_det<LAT_QMC_current->get_number_fermionic_determinants(); count_det++)
	{
		delete[] propagators[count_det];
		delete[] propagators_time_displaced[count_det];
		delete[] propagators_time_displaced_inv[count_det];
		delete propagators_for_update[count_det];
		delete propagators_before_update[count_det];
	}
	delete[] propagators;
	delete[] propagators_time_displaced;
	delete[] propagators_time_displaced_inv;
	delete[] propagators_for_update;
	delete[] propagators_before_update;


	return accepted_count/(accepted_count+rejected_count);
}



int qmc_simulation::compute_time_displaced_GF(complex_square_dense_matrix_float**propagators_time_displaced, int time0, bool flag_inverse)
{
	for(int count_det=0; count_det<LAT_QMC_current->get_number_fermionic_determinants(); count_det++)
	{
			if(time0>=LAT_QMC_current->get_fermionic_det(count_det)->Nt/2 || time0<0)
			return 0;


	int number_of_solutions_global=STAB_current[count_det].number_of_solutions_global;
	
	int number_parallel_threads_local=STAB_current[count_det].number_parallel_threads_local;
	
	int regular_number_of_solutions_omp_thread=STAB_current[count_det].regular_number_of_solutions_omp_thread;

	parallel_for(number_parallel_threads_local, number_parallel_threads_local, [&](int  count_omp_thread) {

	int number_of_solutions_current_thread;
	int first_solution_for_thread=regular_number_of_solutions_omp_thread*count_omp_thread;
	if(count_omp_thread!=number_parallel_threads_local-1)
	{
		number_of_solutions_current_thread=regular_number_of_solutions_omp_thread;
	}
	else
	{
		number_of_solutions_current_thread=number_of_solutions_global-count_omp_thread*regular_number_of_solutions_omp_thread;
	}

	for(int count_batch=0; count_batch<number_of_solutions_current_thread/_N_max_solutions_in_batch+1; count_batch++)
	{
//IMPORTANT NOTE: calculation of number_of_solutions_current should be compatible with the calculation of max_number_of_solutions_in_batch in stabilization class
	int number_of_solutions_current;
	int first_solution_index;
	int last_solution_index;
	if(count_batch!=number_of_solutions_current_thread/_N_max_solutions_in_batch)
	{
		number_of_solutions_current=_N_max_solutions_in_batch;
		first_solution_index=count_batch*_N_max_solutions_in_batch +  first_solution_for_thread;
		last_solution_index=(count_batch+1)*_N_max_solutions_in_batch +  first_solution_for_thread;
	}
	else
	{
		first_solution_index=count_batch*_N_max_solutions_in_batch +  first_solution_for_thread;
		last_solution_index=number_of_solutions_current_thread +  first_solution_for_thread;
		number_of_solutions_current=last_solution_index-first_solution_index;
	}

	if(first_solution_index>=last_solution_index)
		continue;

	{

		for(int count_solution=0; count_solution<number_of_solutions_current; count_solution++)
		{	
			STAB_current[count_det].x_vectors_th[count_omp_thread][count_solution][0].set_zero();
			
			int index_within_vector=count_solution+first_solution_index;
			
			STAB_current[count_det].x_vectors_th[count_omp_thread][count_solution][0].array[(2*time0+1)].set_element(index_within_vector, complex(1.0,0.0));

		}

	}

	if(!flag_inverse)
	{
		STAB_current[count_det].schur_solution_using_matrixes( number_of_solutions_current, count_omp_thread);
	}
	else
	{
		STAB_current[count_det].schur_solution_using_matrixes_Mplus (number_of_solutions_current, count_omp_thread);
	}
	for(int delta_time=0; delta_time<LAT_QMC_current->get_fermionic_det(count_det)->Nt/2; delta_time++)
	{
		for(int spatial_res_index=0; spatial_res_index<LAT_QMC_current->get_fermionic_det(count_det)->Nxy2; spatial_res_index++)
		{

			for(int count_solution=0; count_solution<number_of_solutions_current; count_solution++)
			{		
				
				complex solution_element=STAB_current[count_det].z_vectors_th[count_omp_thread][count_solution][0].array[(2*((time0+delta_time)%(LAT_QMC_current->get_fermionic_det(count_det)->Nt/2))+1)].get_element(spatial_res_index);
				if(flag_inverse)
					propagators_time_displaced[count_det][delta_time].set_element(count_solution +first_solution_index, spatial_res_index, 
						~solution_element   );
				else
					propagators_time_displaced[count_det][delta_time].set_element(spatial_res_index, count_solution +first_solution_index,
						solution_element   );			

			}

		}
	}



	}
	});

	}

	return 1;
}


void qmc_simulation::set_output_properties( qmc_output_setup* current_output_setup_in)
{
	current_output_setup=current_output_setup_in;
}


int qmc_simulation::output_text(int count_bins)//output of processed data in text files
{
	//output of current bin
				if(current_output_setup->local_output_regime!=output_regime::only_sign_less)
				{
					char filename[1024];
					this->current_output_setup->get_filename(filename, sign_processing::full, count_bins);						
					this->LAT_OBS_current->data_processing_output(filename, false);					
				}
				if(current_output_setup->local_output_regime==output_regime::full)
				{
				if(_QMC_plus_minus) //separate ouput of averages over positive and negative sign configurations
				{
					{
						char filename[1024];
						this->current_output_setup->get_filename(filename, sign_processing::only_positive, count_bins);								
						this->LAT_OBS_current->data_processing_output(filename, false, sign_processing::only_positive );					
					}
					{
						char filename[1024];
						this->current_output_setup->get_filename(filename, sign_processing::only_negative, count_bins);						       
						this->LAT_OBS_current->data_processing_output(filename,false, sign_processing::only_negative);					
					}
				}
				}
				if(_QMC_no_sign && (current_output_setup->local_output_regime==output_regime::only_sign_less || current_output_setup->local_output_regime==output_regime::full)) //separate output for signless averages 
				{
						char filename[1024];
						this->current_output_setup->get_filename(filename, sign_processing::signless, count_bins);		
						this->LAT_OBS_current->data_processing_output(filename,false, sign_processing::signless);	
				}
	return 1;
}


#ifdef   __HDF5_USAGE
int qmc_simulation::output_hdf5(int bin_number)
{
		//output of current bin
				if(current_output_setup->local_output_regime!=output_regime::only_sign_less)
				{				
					std::vector<H5::Group>* bin_groups=new 	std::vector<H5::Group> [static_cast<size_t>(observables_types::Count)];
					if(!this->current_output_setup->create_bin_groups( &(this->current_output_setup->full_av_hdf5), this->current_output_setup->full_av_hdf5_groups,  bin_groups, bin_number))
						return 0;
					this->LAT_OBS_current->data_processing_output_hdf5( &(this->current_output_setup->full_av_hdf5), bin_groups, false);					
					delete[] bin_groups;
				}
				if(current_output_setup->local_output_regime==output_regime::full)
				{
				if(_QMC_plus_minus) //separate ouput of averages over positive and negative sign configurations
				{
					{	
						std::vector<H5::Group>* bin_groups=new 	std::vector<H5::Group> [static_cast<size_t>(observables_types::Count)];
						if(!this->current_output_setup->create_bin_groups( &(this->current_output_setup->plus_av_hdf5), this->current_output_setup->plus_av_hdf5_groups,  bin_groups, bin_number))
							return 0;
						this->LAT_OBS_current->data_processing_output_hdf5(&(this->current_output_setup->plus_av_hdf5), bin_groups, false, sign_processing::only_positive );					
						delete[] bin_groups;
					}
					{	
						std::vector<H5::Group>* bin_groups=new 	std::vector<H5::Group> [static_cast<size_t>(observables_types::Count)];
						if(!this->current_output_setup->create_bin_groups( &(this->current_output_setup->minus_av_hdf5), this->current_output_setup->minus_av_hdf5_groups,  bin_groups, bin_number))
							return 0;
						this->LAT_OBS_current->data_processing_output_hdf5(&(this->current_output_setup->minus_av_hdf5), bin_groups, false,sign_processing::only_negative);					
						delete[] bin_groups;
					}
				}
				}
				if(_QMC_no_sign && (current_output_setup->local_output_regime==output_regime::only_sign_less || current_output_setup->local_output_regime==output_regime::full)) //separate output for signless averages 
				{	
						std::vector<H5::Group>* bin_groups=new 	std::vector<H5::Group> [static_cast<size_t>(observables_types::Count)];
						if(!this->current_output_setup->create_bin_groups( &(this->current_output_setup->signless_av_hdf5), this->current_output_setup->signless_av_hdf5_groups,  bin_groups, bin_number))
							return 0;
						this->LAT_OBS_current->data_processing_output_hdf5(&(this->current_output_setup->signless_av_hdf5), bin_groups, false, sign_processing::signless);	
						delete[] bin_groups;
				}
	return 1;
}
#endif

int qmc_simulation::output(int count_bins)
{
	if(current_output_setup==NULL)
		return 0;
#ifdef   __HDF5_USAGE
	if(current_output_setup->local_hdf5_flag)
		return output_hdf5(count_bins);
	else
		return output_text(count_bins);
#else
	return output_text(count_bins);
#endif
}



#endif
