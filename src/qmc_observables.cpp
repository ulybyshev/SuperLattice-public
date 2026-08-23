#include "QMC/qmc_observables.h"
#include "QMC/qmc_output.h"
#ifdef   __QMC_USAGE


void qmc_observables::memory_allocation_one_bin()
{
	if(N_reg_corr!=0)
	{
		spatial_double_electron_corr=new cumulative_observ_data<float>(sign_processing::full,N_reg_corr, LAT_QMC_current->Nt,LAT_QMC_current->Plat_general->N1*LAT_QMC_current->Plat_general->N2,LAT_QMC_current->Plat_general->N1*LAT_QMC_current->Plat_general->N2 );

		if(_QMC_no_sign)
			spatial_double_electron_corr_signless=new cumulative_observ_data<float>(sign_processing::signless,N_reg_corr, LAT_QMC_current->Nt,LAT_QMC_current->Plat_general->N1*LAT_QMC_current->Plat_general->N2,LAT_QMC_current->Plat_general->N1*LAT_QMC_current->Plat_general->N2 );
	
		if(_QMC_plus_minus)
		{
			spatial_double_electron_corr_only_positive=new cumulative_observ_data<float>(sign_processing::only_positive,N_reg_corr, LAT_QMC_current->Nt,LAT_QMC_current->Plat_general->N1*LAT_QMC_current->Plat_general->N2,LAT_QMC_current->Plat_general->N1*LAT_QMC_current->Plat_general->N2 );
			spatial_double_electron_corr_only_negative=new cumulative_observ_data<float>(sign_processing::only_negative,N_reg_corr, LAT_QMC_current->Nt,LAT_QMC_current->Plat_general->N1*LAT_QMC_current->Plat_general->N2,LAT_QMC_current->Plat_general->N1*LAT_QMC_current->Plat_general->N2 );
		}
	}
	if(N_formfactors!=0)
	{
		spatial_formfactors=new cumulative_observ_data<float>(sign_processing::full,N_formfactors,LAT_QMC_current->Plat_general->N1*LAT_QMC_current->Plat_general->N2,LAT_QMC_current->Plat_general->N1*LAT_QMC_current->Plat_general->N2 );

		if(_QMC_no_sign)
			spatial_formfactors_signless=new cumulative_observ_data<float>(sign_processing::signless,N_formfactors,LAT_QMC_current->Plat_general->N1*LAT_QMC_current->Plat_general->N2,LAT_QMC_current->Plat_general->N1*LAT_QMC_current->Plat_general->N2 );
	
		if(_QMC_plus_minus)
		{
			spatial_formfactors_only_positive=new cumulative_observ_data<float>(sign_processing::only_positive,N_formfactors,LAT_QMC_current->Plat_general->N1*LAT_QMC_current->Plat_general->N2,LAT_QMC_current->Plat_general->N1*LAT_QMC_current->Plat_general->N2 );
			spatial_formfactors_only_negative=new cumulative_observ_data<float>(sign_processing::only_negative,N_formfactors,LAT_QMC_current->Plat_general->N1*LAT_QMC_current->Plat_general->N2,LAT_QMC_current->Plat_general->N1*LAT_QMC_current->Plat_general->N2 );
		}
	}

}

void qmc_observables::postprocessing_one_bin()
{

//formfactors - initial zeros
	{
		long int GF_number=index_formfactor(global_k_values_storage.N_k-1)+1;

		int number_parallel_threads_local=preferrable_number_threads_linalg(GF_number, 5LL*N_formfactors);
		parallel_for(GF_number, number_parallel_threads_local, [&](int count_GF) {		
			for(int corr_index=0; corr_index<N_formfactors; corr_index++)
			{
				formfactors[corr_index][count_GF].push_back(complex_template<float>(0.0,0.0));
				if(_QMC_no_sign)
					formfactors_signless[corr_index][count_GF].push_back(complex_template<float>(0.0,0.0));
				if(_QMC_plus_minus)
				{
					formfactors_only_positive[corr_index][count_GF].push_back(complex_template<float>(0.0,0.0));
					formfactors_only_negative[corr_index][count_GF].push_back(complex_template<float>(0.0,0.0));
				}
			}
		});

	}


	//fourier transforms
	{
		for(int corr_index=0; corr_index<N_formfactors; corr_index++)
		{
			compute_formfactors_fourier(corr_index,formfactors, spatial_formfactors);
			if(_QMC_no_sign)
				compute_formfactors_fourier(corr_index,formfactors_signless, spatial_formfactors_signless);
		
			if(_QMC_plus_minus)
			{
				compute_formfactors_fourier(corr_index,formfactors_only_positive, spatial_formfactors_only_positive);
				compute_formfactors_fourier(corr_index,formfactors_only_negative, spatial_formfactors_only_negative);
			}

		}
	}


//2-electron regular - initial zeros
	{
		long int GF_number=index_2electron_corr(global_k_values_storage.N_k-1,LAT_QMC_current->Nt-1)+1;
		int number_parallel_threads_local=preferrable_number_threads_linalg(GF_number, 5LL*N_reg_corr);
		parallel_for(GF_number, number_parallel_threads_local, [&](int count_GF) {		
			for(int corr_index=0; corr_index<N_reg_corr; corr_index++)
			{
				double_electron_corr[corr_index][count_GF].push_back(complex_template<float>(0.0,0.0));
				if(_QMC_no_sign)
					double_electron_corr_signless[corr_index][count_GF].push_back(complex_template<float>(0.0,0.0));
				if(_QMC_plus_minus)
				{
					double_electron_corr_only_negative[corr_index][count_GF].push_back(complex_template<float>(0.0,0.0));
					double_electron_corr_only_positive[corr_index][count_GF].push_back(complex_template<float>(0.0,0.0));
				}
			}
		});

	}

	//fourier transforms
	{
		for(int corr_index=0; corr_index<N_reg_corr; corr_index++)
		{
			compute_2electron_corr_fourier(corr_index,double_electron_corr, spatial_double_electron_corr);
			if(_QMC_no_sign)
				compute_2electron_corr_fourier(corr_index,double_electron_corr_signless, spatial_double_electron_corr_signless);
		
			if(_QMC_plus_minus)
			{
				compute_2electron_corr_fourier(corr_index,double_electron_corr_only_positive, spatial_double_electron_corr_only_positive);
				compute_2electron_corr_fourier(corr_index,double_electron_corr_only_negative, spatial_double_electron_corr_only_negative);
			}

		}
	}

	
}



qmc_observables::qmc_observables(qmc_lattice_base* LAT_QMC_in )
{
	LAT_QMC_current=LAT_QMC_in;

	spin_shift_obs= LAT_QMC_current->Plat_general->total_number_orbitals - LAT_QMC_current->Plat_general->number_vacancies;

	single_electron_GF=new std::vector<complex_template<float>>[index_single_electron_GF(global_k_values_storage.N_k-1,true,true, LAT_QMC_current->Plat_general->number_repeated_orbitals-1,
		LAT_QMC_current->Plat_general->number_repeated_orbitals-1,  LAT_QMC_current->Nt-1)+1];

	
	double_electron_corr=new std::vector<complex_template<float>>*[qmc_operators_observables.N_corr_regular];
	if(_QMC_no_sign)
		double_electron_corr_signless=new std::vector<complex_template<float>>*[qmc_operators_observables.N_corr_regular];
	
	if(_QMC_plus_minus)
	{	
		double_electron_corr_only_positive=new std::vector<complex_template<float>>*[qmc_operators_observables.N_corr_regular];
		double_electron_corr_only_negative=new std::vector<complex_template<float>>*[qmc_operators_observables.N_corr_regular];
	}

	spatial_double_electron_corr=NULL;
	spatial_double_electron_corr_signless=NULL;
	spatial_double_electron_corr_only_positive=NULL;
	spatial_double_electron_corr_only_negative=NULL;


	reg_obs_op_list=new regular_2el_operator** [qmc_operators_observables.N_corr_regular];
	for(int corr_index=0; corr_index<qmc_operators_observables.N_corr_regular; corr_index++)
	{
		double_electron_corr[corr_index]=new std::vector<complex_template<float>>[index_2electron_corr(global_k_values_storage.N_k-1,LAT_QMC_current->Nt-1)+1];
		if(_QMC_no_sign)
			double_electron_corr_signless[corr_index]=new std::vector<complex_template<float>>[index_2electron_corr(global_k_values_storage.N_k-1,LAT_QMC_current->Nt-1)+1];
		if(_QMC_plus_minus)
		{
			double_electron_corr_only_positive[corr_index]=new std::vector<complex_template<float>>[index_2electron_corr(global_k_values_storage.N_k-1,LAT_QMC_current->Nt-1)+1];
			double_electron_corr_only_negative[corr_index]=new std::vector<complex_template<float>>[index_2electron_corr(global_k_values_storage.N_k-1,LAT_QMC_current->Nt-1)+1];
		}
		reg_obs_op_list[corr_index]=new regular_2el_operator*[2];
		reg_obs_op_list[corr_index][0]=&(qmc_operators_observables.reg_time_obs_op_list[qmc_operators_observables.corr_reg_op1_list[corr_index]]);
		reg_obs_op_list[corr_index][1]=&(qmc_operators_observables.reg_time_obs_op_list[qmc_operators_observables.corr_reg_op2_list[corr_index]]);
	}	


	general_electron_corr=new std::vector<complex_template<float>>*[qmc_operators_observables.N_corr_irregular];
	irreg_obs_op_list=new irregular_2el_operator** [qmc_operators_observables.N_corr_irregular];
	for(int corr_index=0; corr_index<qmc_operators_observables.N_corr_irregular; corr_index++)
	{
		general_electron_corr[corr_index]=new std::vector<complex_template<float>>[index_general_electron_corr(LAT_QMC_current->Nt-1)+1];
		irreg_obs_op_list[corr_index]=new irregular_2el_operator*[2];
		irreg_obs_op_list[corr_index][0]=&(qmc_operators_observables.irreg_time_obs_op_list[qmc_operators_observables.corr_irreg_op1_list[corr_index]]);
		irreg_obs_op_list[corr_index][1]=&(qmc_operators_observables.irreg_time_obs_op_list[qmc_operators_observables.corr_irreg_op2_list[corr_index]]);
	}
	N_reg_corr=qmc_operators_observables.N_corr_regular;
	N_irreg_corr=qmc_operators_observables.N_corr_irregular;

	formfactors=new std::vector<complex_template<float>>*[qmc_eq_time_operators_observables.N_regular];
	if(_QMC_no_sign)
		formfactors_signless=new std::vector<complex_template<float>>*[qmc_eq_time_operators_observables.N_regular];
	if(_QMC_plus_minus)
	{	
		formfactors_only_positive=new std::vector<complex_template<float>>*[qmc_eq_time_operators_observables.N_regular];
		formfactors_only_negative=new std::vector<complex_template<float>>*[qmc_eq_time_operators_observables.N_regular];
	}

	spatial_formfactors=NULL;
	spatial_formfactors_signless=NULL;
	spatial_formfactors_only_positive=NULL;
	spatial_formfactors_only_negative=NULL;

	eq_time_op_list=new regular_2el_operator* [qmc_eq_time_operators_observables.N_regular];
	for(int corr_index=0; corr_index<qmc_eq_time_operators_observables.N_regular; corr_index++)
	{
		formfactors[corr_index]=new std::vector<complex_template<float>>[index_formfactor(global_k_values_storage.N_k-1)+1];
		if(_QMC_no_sign)
			formfactors_signless[corr_index]=new std::vector<complex_template<float>>[index_formfactor(global_k_values_storage.N_k-1)+1];
		if(_QMC_plus_minus)
		{	
			formfactors_only_positive[corr_index]=new std::vector<complex_template<float>>[index_formfactor(global_k_values_storage.N_k-1)+1];
			formfactors_only_negative[corr_index]=new std::vector<complex_template<float>>[index_formfactor(global_k_values_storage.N_k-1)+1];	
		}
		eq_time_op_list[corr_index]=&(qmc_eq_time_operators_observables.reg_time_obs_op_list[corr_index]);
	}
	N_formfactors=qmc_eq_time_operators_observables.N_regular;

	N_particle_numbers=2*LAT_QMC_current->Plat_general->number_repeated_orbitals+1;//the last one is for total particle number
	particle_numbers=new std::vector<complex_template<float>>[N_particle_numbers];

	if(_QMC_ED_obs && ED_operators_observables.N_eq_time_operators>0)
	{
		N_ED_equal_time_observables=0;
		//count number of nonzero wick decompositions for equal-time observables
		for(long int count_obs=0; count_obs<ED_operators_observables.N_eq_time_operators; count_obs++)
		{
			if(ED_operators_observables.ED_eq_time_observables_wick[count_obs].N_terms!=0)
				N_ED_equal_time_observables++;
		}
		N_ED_corr=ED_operators_observables.N_correlators;
	}
	else
	{
		N_ED_equal_time_observables=0;
		N_ED_corr=0;
	}
	ED_equal_time_observables=new std::vector<complex_template<float>>[N_ED_equal_time_observables];
	ED_equal_time_observables_indexes=new int[N_ED_equal_time_observables];
	int count_obs_real=0;
	for(long int count_obs=0; count_obs<ED_operators_observables.N_eq_time_operators; count_obs++)
	{
		if(ED_operators_observables.ED_eq_time_observables_wick[count_obs].N_terms!=0)
		{
			ED_equal_time_observables_indexes[count_obs_real]=count_obs;
			count_obs_real++;
		}
	}
	ED_corr=new std::vector<complex_template<float>>*[N_ED_corr];
	for(int corr_index=0; corr_index<N_ED_corr; corr_index++)
	{
		ED_corr[corr_index]=new std::vector<complex_template<float>>[index_ED_corr(LAT_QMC_current->Nt-1)+1];
	}



}
int qmc_observables::index_particle_number(int sublattice_index, bool spin)
{
	if(spin<0 || spin>1 || sublattice_index<0 || sublattice_index>=LAT_QMC_current->Plat_general->number_repeated_orbitals)
		return -100;
	return spin*LAT_QMC_current->Plat_general->number_repeated_orbitals + sublattice_index;
}




qmc_observables::~qmc_observables()
{
	delete [] single_electron_GF;
	for(int corr_index=0; corr_index<N_reg_corr; corr_index++)
	{
		delete [] double_electron_corr[corr_index];
		if(_QMC_no_sign)
			delete [] double_electron_corr_signless[corr_index];

		if(_QMC_plus_minus)
		{
			delete [] double_electron_corr_only_positive[corr_index];
			delete [] double_electron_corr_only_negative[corr_index];
		}
		
		delete[] reg_obs_op_list[corr_index];
	}
	delete [] double_electron_corr;

	if(_QMC_no_sign)
		delete [] double_electron_corr_signless;
	if(_QMC_plus_minus)
	{
		delete [] double_electron_corr_only_positive;
		delete [] double_electron_corr_only_negative;
	}

	if(spatial_double_electron_corr!=NULL)
		delete spatial_double_electron_corr;
	if(_QMC_no_sign && spatial_double_electron_corr_signless!=NULL)
		delete spatial_double_electron_corr_signless;

	if(_QMC_plus_minus)
	{
		if(spatial_double_electron_corr_only_positive!=NULL)
			delete spatial_double_electron_corr_only_positive;
		if(spatial_double_electron_corr_only_negative!=NULL)
			delete spatial_double_electron_corr_only_negative;
	}



	delete[] reg_obs_op_list;
	for(int corr_index=0; corr_index<N_irreg_corr; corr_index++)	
	{	
		delete [] general_electron_corr[corr_index];
		delete[] irreg_obs_op_list[corr_index];
	}
	delete [] general_electron_corr;
	delete[] irreg_obs_op_list;

	for(int corr_index=0; corr_index<N_formfactors; corr_index++)	
	{
		delete[] formfactors[corr_index];
		if(_QMC_no_sign)
		{
			delete[] formfactors_signless[corr_index];
		}
		if(_QMC_plus_minus)
		{
			delete[] formfactors_only_positive[corr_index];
			delete[] formfactors_only_negative[corr_index];
		}
	}	
	delete[] formfactors;
	if(_QMC_no_sign)
	{
		delete[] formfactors_signless;
	}
	if(_QMC_plus_minus)
	{
		delete[] formfactors_only_positive;
		delete[] formfactors_only_negative;
	}

	if(spatial_formfactors!=NULL)
		delete spatial_formfactors;
	if(_QMC_no_sign && spatial_formfactors_signless!=NULL)
		delete spatial_formfactors_signless;

	if(_QMC_plus_minus)
	{
		if(spatial_formfactors_only_positive!=NULL)
			delete spatial_formfactors_only_positive;
		if(spatial_formfactors_only_negative!=NULL)
			delete spatial_formfactors_only_negative;
	}


	delete[] eq_time_op_list;
	delete[] particle_numbers;
	delete[] ED_equal_time_observables;
	delete[] ED_equal_time_observables_indexes;
	delete [] ED_corr;
}

int qmc_observables::update_equal_time_observables(complex phase_in, complex_square_dense_matrix** current_GF)
{

	

	sign_equal_time.push_back(phase_in);
	for(int corr_index=0; corr_index<N_formfactors; corr_index++)
	{
		compute_formfactor(corr_index, current_GF, phase_in);
	}

	compute_particle_numbers(current_GF);
	
	for(int corr_index=0; corr_index<N_ED_equal_time_observables; corr_index++)
	{
		ED_equal_time_observables[corr_index].push_back(complex_template<float>(0.0,0.0));
	}

	if(N_ED_equal_time_observables>0)
		compute_ED_equal_time_obs(current_GF);
	return 1;
}

int qmc_observables::update_time_displaced_observables(complex phase_in, int time0, complex_square_dense_matrix_float** time_displaced_GF, complex_square_dense_matrix_float** time_displaced_GF_inv, complex_square_dense_matrix** equal_time_GF)
{
	
	//preparations in the GF vectors
	//single electron
	{
		long int GF_number=index_single_electron_GF(global_k_values_storage.N_k-1,true,true, LAT_QMC_current->Plat_general->number_repeated_orbitals-1,
			LAT_QMC_current->Plat_general->number_repeated_orbitals-1,  LAT_QMC_current->Nt-1)+1;

		int number_parallel_threads_local=preferrable_number_threads_linalg(GF_number, 5);
		parallel_for(GF_number, number_parallel_threads_local, [&](int count_GF) {		
			single_electron_GF[count_GF].push_back(complex_template<float>(0.0,0.0));
		});

	}

	//2-electron irregular
	{
		long int GF_number=index_general_electron_corr(LAT_QMC_current->Nt-1)+1;

		int number_parallel_threads_local=preferrable_number_threads_linalg(GF_number, 5LL*N_irreg_corr);
		parallel_for(GF_number, number_parallel_threads_local, [&](int count_GF) {		
			for(int corr_index=0; corr_index<N_irreg_corr; corr_index++)
			{
				general_electron_corr[corr_index][count_GF].push_back(complex_template<float>(0.0,0.0));
			}
		});
	}

	//ED_defined correlator
	{
		long int GF_number=index_ED_corr(LAT_QMC_current->Nt-1)+1;

		int number_parallel_threads_local=preferrable_number_threads_linalg(GF_number, 5LL*N_ED_corr);
		parallel_for(GF_number, number_parallel_threads_local, [&](int count_GF) {		
			for(int corr_index=0; corr_index<N_ED_corr; corr_index++)
			{
				ED_corr[corr_index][count_GF].push_back(complex_template<float>(0.0,0.0));
			}
		});

	}


//temporary code
if(_QMC_corr1)
{
	switch(LAT_QMC_current->flag_spin_symmetry)
	{
		case spin_structure::single_det_no_symm:
		{
			compute_single_electron_GF(time0, true, true, time_displaced_GF);
			if(_QMC_nondiag_corr1)
			{
			    compute_single_electron_GF(time0, true, false,time_displaced_GF);
			    compute_single_electron_GF(time0, false, true, time_displaced_GF);
			}
			compute_single_electron_GF(time0, false, false, time_displaced_GF);
			break;
		}
		case spin_structure::double_non_symm_det:
		{
			compute_single_electron_GF(time0, true, true, time_displaced_GF);
			compute_single_electron_GF(time0, false, false, time_displaced_GF);
			break;
		}
		case spin_structure::single_det_up_det_down:
		{
			compute_single_electron_GF(time0, true, true, time_displaced_GF);

			int number_parallel_threads_local=preferrable_number_threads_linalg(LAT_QMC_current->Nt, 5LL*LAT_QMC_current->Plat_general->number_repeated_orbitals*LAT_QMC_current->Plat_general->number_repeated_orbitals*global_k_values_storage.N_k);
			parallel_for(LAT_QMC_current->Nt, number_parallel_threads_local, [&](int time_GF) {		
				for(int sublat0=0; sublat0< LAT_QMC_current->Plat_general->number_repeated_orbitals; sublat0++)
				for(int sublat=0;  sublat < LAT_QMC_current->Plat_general->number_repeated_orbitals; sublat++)
				{
					for(int count_k=0; count_k<global_k_values_storage.N_k; count_k++)
					{
						single_electron_GF[index_single_electron_GF(count_k,  false, false, sublat0, sublat, time_GF)].back()=single_electron_GF[index_single_electron_GF(count_k,  true, true, sublat0, sublat, time_GF)].back();
					}
				}
			});
			break;
		}
		case spin_structure::single_det_up_det_down_conj:
		{
			compute_single_electron_GF(time0, true, true, time_displaced_GF);
			compute_single_electron_GF(time0, false, false, time_displaced_GF);
			break;
		}
		

	}
}
if(N_reg_corr!=0)
{
	for(int corr_index=0; corr_index<N_reg_corr; corr_index++)
	{
		compute_2electron_corr(corr_index, time0,  time_displaced_GF, time_displaced_GF_inv,  equal_time_GF, phase_in);
	}
}
if(N_irreg_corr!=0)
{
	for(int corr_index=0; corr_index<N_irreg_corr; corr_index++)
	{
		compute_general_electron_corr(corr_index, time0,  time_displaced_GF, time_displaced_GF_inv,  equal_time_GF);
	}
}

if(N_ED_corr>0)
{
	for(int corr_index=0; corr_index<N_ED_corr; corr_index++)
	{
		compute_ED_corr(corr_index, time0,  time_displaced_GF, time_displaced_GF_inv,  equal_time_GF);
	}
}

	sign_time_displaced.push_back(phase_in);
	return 1;
}


long int qmc_observables::index_general_electron_corr(int delta_time)
{
	return  delta_time;
}


long int qmc_observables::index_ED_corr(int delta_time)
{
	return  delta_time;
}


long int qmc_observables::index_2electron_corr(int momentum_index, int delta_time)
{
	//long int momentum_index=k2+k1*LAT_QMC_current->Plat_general->N2;
	long int momentum_index_max=global_k_values_storage.N_k;
	
	return momentum_index+momentum_index_max*delta_time;
}


long int qmc_observables::index_formfactor(int momentum_index)
{
	//long int momentum_index=k2+k1*LAT_QMC_current->Plat_general->N2;
	
	return momentum_index;
}


long int qmc_observables::index_single_electron_GF(int momentum_index, bool spin0, bool spin, int sublat0, int sublat, int delta_time)
{
	//long int momentum_index=k2+k1*LAT_QMC_current->Plat_general->N2;
	long int momentum_index_max=global_k_values_storage.N_k;
	
	long int spin_index=spin0 + 2*spin;
	long int spin_index_max=4;

	long int sublat_index=sublat0 + LAT_QMC_current->Plat_general->number_repeated_orbitals*sublat;
	long int sublat_index_max=LAT_QMC_current->Plat_general->number_repeated_orbitals*LAT_QMC_current->Plat_general->number_repeated_orbitals;

	return momentum_index+momentum_index_max*spin_index + momentum_index_max*spin_index_max*sublat_index +
		momentum_index_max*spin_index_max*sublat_index_max*delta_time;
}

int qmc_observables::compute_particle_numbers(complex_square_dense_matrix** equal_time_GF)
{
	complex total_particle_number(0.0,0.0);
	for(int spin=0; spin<=1; spin++)
	{
		for(int sublat_index=0; sublat_index<LAT_QMC_current->Plat_general->number_repeated_orbitals; sublat_index++)
		{
			double result_real=0.0, result_imag=0.0;
			int number_parallel_threads_local=preferrable_number_threads_linalg(LAT_QMC_current->Plat_general->N1*LAT_QMC_current->Plat_general->N2, 16);

			if(number_parallel_threads_local==1)
			{
				for(int Y=0; Y<LAT_QMC_current->Plat_general->N1*LAT_QMC_current->Plat_general->N2; Y++)
				{
					int dir1_Y=Y/LAT_QMC_current->Plat_general->N2;
					int dir2_Y=Y%LAT_QMC_current->Plat_general->N2; 
					int index_current=LAT_QMC_current->Plat_general->index_spin_orbital( dir1_Y, dir2_Y, sublat_index, spin);
					complex GF_element=element_green_function<complex_square_dense_matrix>(equal_time_GF, 0, index_current, index_current);
					result_real+=1.0-GF_element.re;
					result_imag+=-GF_element.im;
				}
			}
			else
			{
				#ifdef __OPENMP_USAGE
				#pragma omp parallel for num_threads(number_parallel_threads_local) reduction(+:result_real, result_imag)
				for(int Y=0; Y<LAT_QMC_current->Plat_general->N1*LAT_QMC_current->Plat_general->N2; Y++)
				{
					int dir1_Y=Y/LAT_QMC_current->Plat_general->N2;
					int dir2_Y=Y%LAT_QMC_current->Plat_general->N2; 
					int index_current=LAT_QMC_current->Plat_general->index_spin_orbital( dir1_Y, dir2_Y, sublat_index, spin);
					complex GF_element=element_green_function<complex_square_dense_matrix>(equal_time_GF, 0, index_current, index_current); //assume that it costs 10 operations
					result_real+=1.0-GF_element.re;
					result_imag+=-GF_element.im;
				}
				#endif
				#ifndef __OPENMP_USAGE
				for(int Y=0; Y<LAT_QMC_current->Plat_general->N1*LAT_QMC_current->Plat_general->N2; Y++)
				{
					int dir1_Y=Y/LAT_QMC_current->Plat_general->N2;
					int dir2_Y=Y%LAT_QMC_current->Plat_general->N2; 
					int index_current=LAT_QMC_current->Plat_general->index_spin_orbital( dir1_Y, dir2_Y, sublat_index, spin);
					complex GF_element=element_green_function<complex_square_dense_matrix>(equal_time_GF, 0, index_current, index_current);
					result_real+=1.0-GF_element.re;
					result_imag+=-GF_element.im;
				}
				#endif
			}
			complex_template<float> part_number_result(result_real/(double)(LAT_QMC_current->Plat_general->N1*LAT_QMC_current->Plat_general->N2),
				 result_imag/(double)(LAT_QMC_current->Plat_general->N1*LAT_QMC_current->Plat_general->N2));
			particle_numbers[index_particle_number(sublat_index, spin)].push_back(part_number_result);
			total_particle_number=total_particle_number+complex(part_number_result.re,part_number_result.im) ;
		}
	}
	complex_template<float> part_number_result(total_particle_number.re, total_particle_number.im);
	particle_numbers[N_particle_numbers-1].push_back(part_number_result);
	return 1;
}

int qmc_observables::compute_ED_equal_time_obs(complex_square_dense_matrix** equal_time_GF)
{
	Wick_decomposition<Wick_term>* initial_wick_decomposition=&(ED_operators_observables.ED_eq_time_observables_wick[ED_equal_time_observables_indexes[0]]);


	long int N_operations=10LL*initial_wick_decomposition->N_terms*initial_wick_decomposition->GF_determinants[0].det_size*initial_wick_decomposition->GF_determinants[0].det_size*initial_wick_decomposition->GF_determinants[0].det_size;
	int number_parallel_threads_local=preferrable_number_threads_linalg(N_ED_equal_time_observables,N_operations);
	if(number_parallel_threads_local!=1) //if it is possible to successfully parallelise over different observables
	parallel_for(N_ED_equal_time_observables, number_parallel_threads_local, [&](int index_obs) {		
		Wick_decomposition<Wick_term>* current_wick_decomposition; 
		current_wick_decomposition=&(ED_operators_observables.ED_eq_time_observables_wick[ED_equal_time_observables_indexes[index_obs]]);
		complex g_term(0.0,0.0);
						for(unsigned long int link=0; link<current_wick_decomposition->N_terms; link++)
						{
							//formation of determinant
							if(current_wick_decomposition->GF_determinants[link].det_size==0)
							{
								g_term=g_term+current_wick_decomposition->GF_determinants[link].return_complex_factor();
							}
							else if(current_wick_decomposition->GF_determinants[link].det_size==1)
							{
								complex GF_element=element_green_function<complex_square_dense_matrix>(equal_time_GF, 0,  current_wick_decomposition->GF_determinants[link].GF_index1(0),  current_wick_decomposition->GF_determinants[link].GF_index2(0));
								g_term=g_term+current_wick_decomposition->GF_determinants[link].return_complex_factor()*GF_element;
							}
							else if (current_wick_decomposition->GF_determinants[link].det_size==2)
							{
								complex GF_element00=element_green_function<complex_square_dense_matrix>(equal_time_GF, 0,  current_wick_decomposition->GF_determinants[link].GF_index1(0),  current_wick_decomposition->GF_determinants[link].GF_index2(0));
								complex GF_element01=element_green_function<complex_square_dense_matrix>(equal_time_GF, 0,  current_wick_decomposition->GF_determinants[link].GF_index1(0),  current_wick_decomposition->GF_determinants[link].GF_index2(1));
								complex GF_element10=element_green_function<complex_square_dense_matrix>(equal_time_GF, 0,  current_wick_decomposition->GF_determinants[link].GF_index1(1),  current_wick_decomposition->GF_determinants[link].GF_index2(0));
								complex GF_element11=element_green_function<complex_square_dense_matrix>(equal_time_GF, 0,  current_wick_decomposition->GF_determinants[link].GF_index1(1),  current_wick_decomposition->GF_determinants[link].GF_index2(1));
								g_term=g_term+current_wick_decomposition->GF_determinants[link].return_complex_factor()*(GF_element00*GF_element11 - GF_element01*GF_element10);
							}
							else 
							{//formation of full determinant
								complex_square_dense_matrix current_det(current_wick_decomposition->GF_determinants[link].det_size);
								for(int det_index1=0; det_index1<current_wick_decomposition->GF_determinants[link].det_size; det_index1++)
								for(int det_index2=0; det_index2<current_wick_decomposition->GF_determinants[link].det_size; det_index2++)
								{
									current_det.set_element(det_index1, det_index2, element_green_function<complex_square_dense_matrix>(equal_time_GF, 0,  current_wick_decomposition->GF_determinants[link].GF_index1(det_index1),  current_wick_decomposition->GF_determinants[link].GF_index2(det_index2)));
								}
								g_term=g_term+current_wick_decomposition->GF_determinants[link].return_complex_factor()*current_det.determinant();
							}					
						}

						
						complex_template<float> corr_result=ED_equal_time_observables[index_obs].back();

						corr_result=corr_result+complex_template<float>(g_term.re,g_term.im);
						ED_equal_time_observables[index_obs].back()=corr_result;

	});
	else //attempt of parallelization inside each observable separately
	{
		for(int index_obs=0; index_obs<N_ED_equal_time_observables; index_obs++)
		{
			Wick_decomposition<Wick_term>* current_wick_decomposition; 
			current_wick_decomposition=&(ED_operators_observables.ED_eq_time_observables_wick[ED_equal_time_observables_indexes[index_obs]]);
			long int N_operations=10LL*current_wick_decomposition->GF_determinants[0].det_size*current_wick_decomposition->GF_determinants[0].det_size*current_wick_decomposition->GF_determinants[0].det_size;
			int number_parallel_threads_local=preferrable_number_threads_linalg(current_wick_decomposition->N_terms,N_operations);
			complex* g_term=new complex[number_parallel_threads_local];
			unsigned long int batch_size=current_wick_decomposition->N_terms/number_parallel_threads_local;
				parallel_for(number_parallel_threads_local, number_parallel_threads_local, [&](unsigned long int batch_links) {
					for(unsigned long int link=batch_links*batch_size; link< (batch_links!=number_parallel_threads_local-1 ? (batch_links+1)*batch_size : current_wick_decomposition->N_terms); link++)
					{
							//formation of determinant
							if(current_wick_decomposition->GF_determinants[link].det_size==0)
							{
								g_term[batch_links]=g_term[batch_links]+current_wick_decomposition->GF_determinants[link].return_complex_factor();
							}
							else if(current_wick_decomposition->GF_determinants[link].det_size==1)
							{
								complex GF_element=element_green_function<complex_square_dense_matrix>(equal_time_GF, 0,  current_wick_decomposition->GF_determinants[link].GF_index1(0),  current_wick_decomposition->GF_determinants[link].GF_index2(0));
								g_term[batch_links]=g_term[batch_links]+current_wick_decomposition->GF_determinants[link].return_complex_factor()*GF_element;
							}
							else if (current_wick_decomposition->GF_determinants[link].det_size==2)
							{
								complex GF_element00=element_green_function<complex_square_dense_matrix>(equal_time_GF, 0,  current_wick_decomposition->GF_determinants[link].GF_index1(0),  current_wick_decomposition->GF_determinants[link].GF_index2(0));
								complex GF_element01=element_green_function<complex_square_dense_matrix>(equal_time_GF, 0,  current_wick_decomposition->GF_determinants[link].GF_index1(0),  current_wick_decomposition->GF_determinants[link].GF_index2(1));
								complex GF_element10=element_green_function<complex_square_dense_matrix>(equal_time_GF, 0,  current_wick_decomposition->GF_determinants[link].GF_index1(1),  current_wick_decomposition->GF_determinants[link].GF_index2(0));
								complex GF_element11=element_green_function<complex_square_dense_matrix>(equal_time_GF, 0,  current_wick_decomposition->GF_determinants[link].GF_index1(1),  current_wick_decomposition->GF_determinants[link].GF_index2(1));
								g_term[batch_links]=g_term[batch_links]+current_wick_decomposition->GF_determinants[link].return_complex_factor()*(GF_element00*GF_element11 - GF_element01*GF_element10);
							}
							else 
							{//formation of full determinant
								complex_square_dense_matrix current_det(current_wick_decomposition->GF_determinants[link].det_size);
								for(int det_index1=0; det_index1<current_wick_decomposition->GF_determinants[link].det_size; det_index1++)
								for(int det_index2=0; det_index2<current_wick_decomposition->GF_determinants[link].det_size; det_index2++)
								{
									current_det.set_element(det_index1, det_index2, element_green_function<complex_square_dense_matrix>(equal_time_GF, 0,  current_wick_decomposition->GF_determinants[link].GF_index1(det_index1),  current_wick_decomposition->GF_determinants[link].GF_index2(det_index2)));
								}
								g_term[batch_links]=g_term[batch_links]+current_wick_decomposition->GF_determinants[link].return_complex_factor()*current_det.determinant();
							}
						}					
				});


			complex full_g_term(0.0,0.0);
			for(int count_thread=0; count_thread<number_parallel_threads_local; count_thread++)
			{
				full_g_term=full_g_term+g_term[count_thread];
			}
			complex_template<float> corr_result=ED_equal_time_observables[index_obs].back();

			corr_result=corr_result+complex_template<float>(full_g_term.re,full_g_term.im);
			ED_equal_time_observables[index_obs].back()=corr_result;
			delete[] g_term;
		}
	}

	return 1;
}

int qmc_observables::compute_formfactor(int formfactor_count, complex_square_dense_matrix** equal_time_GF, complex current_sign)
{
	spatial_formfactors->add_sign(current_sign);

	if(_QMC_no_sign)
		spatial_formfactors_signless->add_sign(current_sign);

	if(_QMC_plus_minus)
	{
		spatial_formfactors_only_positive->add_sign(current_sign);
		spatial_formfactors_only_negative->add_sign(current_sign);
	}

	regular_2el_operator* fin_operators[2];
	complex pi_exp(0.0,2.0*my_pi);	

	{
		fin_operators[0]=eq_time_op_list[formfactor_count];
		fin_operators[1]=eq_time_op_list[formfactor_count];
	}

	if(fin_operators[0]->is_cooper && fin_operators[1]->is_cooper)
	{

		long int N_operations=20LL*LAT_QMC_current->Plat_general->N1*LAT_QMC_current->Plat_general->N2*
				fin_operators[0]->link_list.size()*fin_operators[1]->link_list.size();
		int number_parallel_threads_local=preferrable_number_threads_linalg(LAT_QMC_current->Plat_general->N1*LAT_QMC_current->Plat_general->N2, N_operations);
		parallel_for(LAT_QMC_current->Plat_general->N1*LAT_QMC_current->Plat_general->N2, number_parallel_threads_local, [&](int Y)
			{
				int dir1_Y=Y/LAT_QMC_current->Plat_general->N2;
				int dir2_Y=Y%LAT_QMC_current->Plat_general->N2; 
				for(int RD=0; RD<LAT_QMC_current->Plat_general->N1*LAT_QMC_current->Plat_general->N2; RD++)
				{
					int dir1_d=RD/LAT_QMC_current->Plat_general->N2;
					int dir2_d=RD%LAT_QMC_current->Plat_general->N2;
										
					int dir1_X=(dir1_d+dir1_Y)%LAT_QMC_current->Plat_general->N1;
					int dir2_X=(dir2_d+dir2_Y)%LAT_QMC_current->Plat_general->N2;
					{

						complex g_term(0.0,0.0);
						for(int link1=0; link1<fin_operators[0]->link_list.size(); link1++)
						for(int link2=0; link2<fin_operators[1]->link_list.size(); link2++)
						{
							int index_X_end1=LAT_QMC_current->Plat_general->index_spin_orbital( 
										(dir1_X + fin_operators[0]->link_list[link1].dir1_end+LAT_QMC_current->Plat_general->N1)%LAT_QMC_current->Plat_general->N1,
										(dir2_X + fin_operators[0]->link_list[link1].dir2_end+LAT_QMC_current->Plat_general->N2)%LAT_QMC_current->Plat_general->N2, 
										fin_operators[0]->link_list[link1].sublat_end, fin_operators[0]->link_list[link1].spin_end);
							int index_X_start1=LAT_QMC_current->Plat_general->index_spin_orbital( 
										(dir1_X + fin_operators[0]->link_list[link1].dir1_start+LAT_QMC_current->Plat_general->N1)%LAT_QMC_current->Plat_general->N1,
										(dir2_X + fin_operators[0]->link_list[link1].dir2_start+LAT_QMC_current->Plat_general->N2)%LAT_QMC_current->Plat_general->N2, 
										fin_operators[0]->link_list[link1].sublat_start, fin_operators[0]->link_list[link1].spin_start);
							int index_Y_end2=LAT_QMC_current->Plat_general->index_spin_orbital( 
										(dir1_Y + fin_operators[1]->link_list[link2].dir1_end+LAT_QMC_current->Plat_general->N1)%LAT_QMC_current->Plat_general->N1,
										(dir2_Y + fin_operators[1]->link_list[link2].dir2_end+LAT_QMC_current->Plat_general->N2)%LAT_QMC_current->Plat_general->N2, 
										fin_operators[1]->link_list[link2].sublat_end, fin_operators[1]->link_list[link2].spin_end);
							int index_Y_start2=LAT_QMC_current->Plat_general->index_spin_orbital( 
										(dir1_Y + fin_operators[1]->link_list[link2].dir1_start+LAT_QMC_current->Plat_general->N1)%LAT_QMC_current->Plat_general->N1,
										(dir2_Y + fin_operators[1]->link_list[link2].dir2_start+LAT_QMC_current->Plat_general->N2)%LAT_QMC_current->Plat_general->N2, 
										fin_operators[1]->link_list[link2].sublat_start, fin_operators[1]->link_list[link2].spin_start);

							complex GF_t0_xy1=element_green_function<complex_square_dense_matrix>(equal_time_GF, 0, index_X_start1, index_Y_end2);
							complex GF_t0_xy2=element_green_function<complex_square_dense_matrix>(equal_time_GF, 0, index_X_end1, index_Y_start2);
							complex GF_t0_xy3=element_green_function<complex_square_dense_matrix>(equal_time_GF, 0, index_X_end1, index_Y_end2);
							complex GF_t0_xy4=element_green_function<complex_square_dense_matrix>(equal_time_GF, 0, index_X_start1, index_Y_start2);
						
							g_term=g_term+fin_operators[0]->link_list[link1].c*(~fin_operators[1]->link_list[link2].c)*
										(-GF_t0_xy1*GF_t0_xy2 + GF_t0_xy3*GF_t0_xy4);
							
								
						}
						g_term=g_term+fin_operators[0]->b_shift*(~fin_operators[1]->b_shift);

						spatial_formfactors->add_data(g_term, current_sign, formfactor_count, Y, dir1_X*LAT_QMC_current->Plat_general->N2 + dir2_X);

						if(_QMC_no_sign)
							spatial_formfactors_signless->add_data(g_term, current_sign, formfactor_count, Y, dir1_X*LAT_QMC_current->Plat_general->N2 + dir2_X);

						if(_QMC_plus_minus)
						{
							spatial_formfactors_only_positive->add_data(g_term, current_sign, formfactor_count, Y, dir1_X*LAT_QMC_current->Plat_general->N2 + dir2_X);
							spatial_formfactors_only_negative->add_data(g_term, current_sign, formfactor_count, Y, dir1_X*LAT_QMC_current->Plat_general->N2 + dir2_X);
						}

					}
				}
			});
		


	}
	else if (!(fin_operators[0]->is_cooper) && !(fin_operators[1]->is_cooper) )
	{

		long int N_operations=30LL*LAT_QMC_current->Plat_general->N1*LAT_QMC_current->Plat_general->N2*
				fin_operators[0]->link_list.size()*fin_operators[1]->link_list.size();
		int number_parallel_threads_local=preferrable_number_threads_linalg(LAT_QMC_current->Plat_general->N1*LAT_QMC_current->Plat_general->N2, N_operations);
		parallel_for(LAT_QMC_current->Plat_general->N1*LAT_QMC_current->Plat_general->N2, number_parallel_threads_local, [&](int Y)
			{
				int dir1_Y=Y/LAT_QMC_current->Plat_general->N2;
				int dir2_Y=Y%LAT_QMC_current->Plat_general->N2; 
				for(int RD=0; RD<LAT_QMC_current->Plat_general->N1*LAT_QMC_current->Plat_general->N2; RD++)
				{
					int dir1_d=RD/LAT_QMC_current->Plat_general->N2;
					int dir2_d=RD%LAT_QMC_current->Plat_general->N2;
					
					
					int dir1_X=(dir1_d+dir1_Y)%LAT_QMC_current->Plat_general->N1;
					int dir2_X=(dir2_d+dir2_Y)%LAT_QMC_current->Plat_general->N2;
					{
						complex g_term(0.0,0.0);
						for(int link1=0; link1<fin_operators[0]->link_list.size(); link1++)
						for(int link2=0; link2<fin_operators[1]->link_list.size(); link2++)
						{
							int index_X_end1=LAT_QMC_current->Plat_general->index_spin_orbital( 
										(dir1_X + fin_operators[0]->link_list[link1].dir1_end+LAT_QMC_current->Plat_general->N1)%LAT_QMC_current->Plat_general->N1,
										(dir2_X + fin_operators[0]->link_list[link1].dir2_end+LAT_QMC_current->Plat_general->N2)%LAT_QMC_current->Plat_general->N2, 
										fin_operators[0]->link_list[link1].sublat_end, fin_operators[0]->link_list[link1].spin_end);
							int index_X_start1=LAT_QMC_current->Plat_general->index_spin_orbital( 
										(dir1_X + fin_operators[0]->link_list[link1].dir1_start+LAT_QMC_current->Plat_general->N1)%LAT_QMC_current->Plat_general->N1,
										(dir2_X + fin_operators[0]->link_list[link1].dir2_start+LAT_QMC_current->Plat_general->N2)%LAT_QMC_current->Plat_general->N2, 
										fin_operators[0]->link_list[link1].sublat_start, fin_operators[0]->link_list[link1].spin_start);
							int index_Y_end2=LAT_QMC_current->Plat_general->index_spin_orbital( 
										(dir1_Y + fin_operators[1]->link_list[link2].dir1_end+LAT_QMC_current->Plat_general->N1)%LAT_QMC_current->Plat_general->N1,
										(dir2_Y + fin_operators[1]->link_list[link2].dir2_end+LAT_QMC_current->Plat_general->N2)%LAT_QMC_current->Plat_general->N2, 
										fin_operators[1]->link_list[link2].sublat_end, fin_operators[1]->link_list[link2].spin_end);
							int index_Y_start2=LAT_QMC_current->Plat_general->index_spin_orbital( 
										(dir1_Y + fin_operators[1]->link_list[link2].dir1_start+LAT_QMC_current->Plat_general->N1)%LAT_QMC_current->Plat_general->N1,
										(dir2_Y + fin_operators[1]->link_list[link2].dir2_start+LAT_QMC_current->Plat_general->N2)%LAT_QMC_current->Plat_general->N2, 
										fin_operators[1]->link_list[link2].sublat_start, fin_operators[1]->link_list[link2].spin_start);

							complex GF_tt_xx=element_green_function<complex_square_dense_matrix>(equal_time_GF, 0, index_X_end1, index_X_start1);
							complex GF_00_yy=element_green_function<complex_square_dense_matrix>(equal_time_GF, 0, index_Y_start2, index_Y_end2);

							complex GF_0t_yx=element_green_function<complex_square_dense_matrix>(equal_time_GF, 0, index_Y_start2, index_X_start1);
							complex GF_t0_xy=element_green_function<complex_square_dense_matrix>(equal_time_GF, 0, index_X_end1, index_Y_end2);
							
							double delta1= (fin_operators[0]->link_list[link1].dir1_end==fin_operators[0]->link_list[link1].dir1_start &&
												fin_operators[0]->link_list[link1].dir2_end==fin_operators[0]->link_list[link1].dir2_start &&
													fin_operators[0]->link_list[link1].spin_end==fin_operators[0]->link_list[link1].spin_start &&
														fin_operators[0]->link_list[link1].sublat_end==fin_operators[0]->link_list[link1].sublat_start) ? 1.0 : 0.0 ;

							double delta2= (fin_operators[1]->link_list[link2].dir1_end==fin_operators[1]->link_list[link2].dir1_start &&
												fin_operators[1]->link_list[link2].dir2_end==fin_operators[1]->link_list[link2].dir2_start &&
													fin_operators[1]->link_list[link2].spin_end==fin_operators[1]->link_list[link2].spin_start &&
														fin_operators[1]->link_list[link2].sublat_end==fin_operators[1]->link_list[link2].sublat_start) ? 1.0 : 0.0 ;
							
							complex time0_term(0.0,0.0);
							if(index_X_start1==index_Y_start2)
							{
								time0_term=element_green_function<complex_square_dense_matrix>(equal_time_GF, 0, index_X_end1, index_Y_end2);
							}
							g_term=g_term+fin_operators[0]->link_list[link1].c*(~fin_operators[1]->link_list[link2].c)*
										(GF_tt_xx*GF_00_yy - GF_0t_yx*GF_t0_xy - delta1*GF_00_yy - delta2*GF_tt_xx + delta1*delta2+time0_term);
							
							
							if(link2==0)
							{
								g_term=g_term+fin_operators[0]->link_list[link1].c*(~fin_operators[1]->b_shift)*(delta1 - GF_tt_xx);
							}

							if(link1==0)
							{
								g_term=g_term+(~fin_operators[1]->link_list[link2].c)*fin_operators[0]->b_shift*(delta2 - GF_00_yy);
							}
										

						}
						g_term=g_term+fin_operators[0]->b_shift*(~fin_operators[1]->b_shift);

						spatial_formfactors->add_data(g_term, current_sign, formfactor_count, Y, dir1_X*LAT_QMC_current->Plat_general->N2 + dir2_X);

						if(_QMC_no_sign)
							spatial_formfactors_signless->add_data(g_term, current_sign, formfactor_count, Y, dir1_X*LAT_QMC_current->Plat_general->N2 + dir2_X);

						if(_QMC_plus_minus)
						{
							spatial_formfactors_only_positive->add_data(g_term, current_sign, formfactor_count, Y, dir1_X*LAT_QMC_current->Plat_general->N2 + dir2_X);
							spatial_formfactors_only_negative->add_data(g_term, current_sign, formfactor_count, Y, dir1_X*LAT_QMC_current->Plat_general->N2 + dir2_X);
						}

					}
				}
			});
		
	}
	else
	{
		return 0;
	}

	return 1;
}



void qmc_observables::compute_formfactors_fourier(int formfactor_count, std::vector<complex_template<float>>** current_formfactors_corr,cumulative_observ_data<float>* current_spatial_formfactor)
{

	regular_2el_operator* fin_operators[2];
	complex pi_exp(0.0,2.0*my_pi);	

	{
		fin_operators[0]=eq_time_op_list[formfactor_count];
		fin_operators[1]=eq_time_op_list[formfactor_count];
	}

	
	{
		long int N_operations=70LL*LAT_QMC_current->Plat_general->N1*LAT_QMC_current->Plat_general->N2*LAT_QMC_current->Plat_general->N1*LAT_QMC_current->Plat_general->N2
									*fin_operators[0]->link_list.size()*fin_operators[1]->link_list.size();
		int number_parallel_threads_local=preferrable_number_threads_linalg(global_k_values_storage.N_k, N_operations);
		parallel_for(global_k_values_storage.N_k, number_parallel_threads_local, [&](int k_general)
		{	
			int k2=global_k_values_storage.k2[k_general];
			int k1=global_k_values_storage.k1[k_general];
			for(int Y=0; Y<LAT_QMC_current->Plat_general->N1*LAT_QMC_current->Plat_general->N2; Y++)
			{
				int dir1_Y=Y/LAT_QMC_current->Plat_general->N2;
				int dir2_Y=Y%LAT_QMC_current->Plat_general->N2; 
				for(int RD=0; RD<LAT_QMC_current->Plat_general->N1*LAT_QMC_current->Plat_general->N2; RD++)
				{
					int dir1_d=RD/LAT_QMC_current->Plat_general->N2;
					int dir2_d=RD%LAT_QMC_current->Plat_general->N2;
					complex exponent_factor=exp(pi_exp*( (double)k1*(double)dir1_d/(double)(LAT_QMC_current->Plat_general->N1) +  (double)k2*(double)dir2_d/(double)(LAT_QMC_current->Plat_general->N2)  ));
										
					int dir1_X=(dir1_d+dir1_Y)%LAT_QMC_current->Plat_general->N1;
					int dir2_X=(dir2_d+dir2_Y)%LAT_QMC_current->Plat_general->N2;
					{

						complex g_term(0.0,0.0);
						complex current_sign;
						
						current_spatial_formfactor->data_sign_average(&g_term, &current_sign, formfactor_count, Y, dir1_X*LAT_QMC_current->Plat_general->N2 + dir2_X);							

						complex corr_delta=exponent_factor*g_term/(double)(LAT_QMC_current->Plat_general->N1* LAT_QMC_current->Plat_general->N2);
						complex_template<float> corr_result=current_formfactors_corr[formfactor_count][index_formfactor(k_general)].back();

						corr_result=corr_result+complex_template<float>(corr_delta.re,corr_delta.im);
						current_formfactors_corr[formfactor_count][index_formfactor(k_general)].back()=corr_result;

					}
				}
			}
		});


	}
	
}






int qmc_observables::compute_2electron_corr(int correlator_index,int time0, complex_square_dense_matrix_float** time_displaced_GF, complex_square_dense_matrix_float** time_displaced_GF_inv, complex_square_dense_matrix** equal_time_GF, complex current_sign)
{

	spatial_double_electron_corr->add_sign(current_sign);

	if(_QMC_no_sign)
		spatial_double_electron_corr_signless->add_sign(current_sign);

	if(_QMC_plus_minus)
	{
		spatial_double_electron_corr_only_positive->add_sign(current_sign);
		spatial_double_electron_corr_only_negative->add_sign(current_sign);
	}

	regular_2el_operator* fin_operators[2];
	complex pi_exp(0.0,2.0*my_pi);	

	{
		fin_operators[0]=reg_obs_op_list[correlator_index][0];
		fin_operators[1]=reg_obs_op_list[correlator_index][1];
	}

	if(fin_operators[0]->is_cooper && fin_operators[1]->is_cooper)
	{

		long int N_operations=10LL*LAT_QMC_current->Plat_general->N1*LAT_QMC_current->Plat_general->N2*
				fin_operators[0]->link_list.size()*fin_operators[1]->link_list.size()*LAT_QMC_current->Nt;
		int number_parallel_threads_local=preferrable_number_threads_linalg(LAT_QMC_current->Plat_general->N1*LAT_QMC_current->Plat_general->N2, N_operations);
		parallel_for(LAT_QMC_current->Plat_general->N1*LAT_QMC_current->Plat_general->N2, number_parallel_threads_local, [&](int Y)
			{
				int dir1_Y=Y/LAT_QMC_current->Plat_general->N2;
				int dir2_Y=Y%LAT_QMC_current->Plat_general->N2; 

				for(int RD=0; RD<LAT_QMC_current->Plat_general->N1*LAT_QMC_current->Plat_general->N2; RD++)
				{
					int dir1_d=RD/LAT_QMC_current->Plat_general->N2;
					int dir2_d=RD%LAT_QMC_current->Plat_general->N2;
										
					int dir1_X=(dir1_d+dir1_Y)%LAT_QMC_current->Plat_general->N1;
					int dir2_X=(dir2_d+dir2_Y)%LAT_QMC_current->Plat_general->N2;
					
					
					{
						complex *g_term=new complex [LAT_QMC_current->Nt];
						for(int time_GF=0; time_GF<LAT_QMC_current->Nt;time_GF++)
							g_term[time_GF]=0.0;
						for(int link1=0; link1<fin_operators[0]->link_list.size(); link1++)
						{
							int index_X_end1=LAT_QMC_current->Plat_general->index_spin_orbital( 
										(dir1_X + fin_operators[0]->link_list[link1].dir1_end+LAT_QMC_current->Plat_general->N1)%LAT_QMC_current->Plat_general->N1,
										(dir2_X + fin_operators[0]->link_list[link1].dir2_end+LAT_QMC_current->Plat_general->N2)%LAT_QMC_current->Plat_general->N2, 
										fin_operators[0]->link_list[link1].sublat_end, fin_operators[0]->link_list[link1].spin_end);
							int index_X_start1=LAT_QMC_current->Plat_general->index_spin_orbital( 
										(dir1_X + fin_operators[0]->link_list[link1].dir1_start+LAT_QMC_current->Plat_general->N1)%LAT_QMC_current->Plat_general->N1,
										(dir2_X + fin_operators[0]->link_list[link1].dir2_start+LAT_QMC_current->Plat_general->N2)%LAT_QMC_current->Plat_general->N2, 
										fin_operators[0]->link_list[link1].sublat_start, fin_operators[0]->link_list[link1].spin_start);
						for(int link2=0; link2<fin_operators[1]->link_list.size(); link2++)
						{
							int index_Y_end2=LAT_QMC_current->Plat_general->index_spin_orbital( 
										(dir1_Y + fin_operators[1]->link_list[link2].dir1_end+LAT_QMC_current->Plat_general->N1)%LAT_QMC_current->Plat_general->N1,
										(dir2_Y + fin_operators[1]->link_list[link2].dir2_end+LAT_QMC_current->Plat_general->N2)%LAT_QMC_current->Plat_general->N2, 
										fin_operators[1]->link_list[link2].sublat_end, fin_operators[1]->link_list[link2].spin_end);
							int index_Y_start2=LAT_QMC_current->Plat_general->index_spin_orbital( 
										(dir1_Y + fin_operators[1]->link_list[link2].dir1_start+LAT_QMC_current->Plat_general->N1)%LAT_QMC_current->Plat_general->N1,
										(dir2_Y + fin_operators[1]->link_list[link2].dir2_start+LAT_QMC_current->Plat_general->N2)%LAT_QMC_current->Plat_general->N2, 
										fin_operators[1]->link_list[link2].sublat_start, fin_operators[1]->link_list[link2].spin_start);

							for(int time_GF=0; time_GF<LAT_QMC_current->Nt;time_GF++)
							{
								int end_time=(time0+time_GF)%LAT_QMC_current->Nt;
								complex GF_t0_xy1=element_green_function<complex_square_dense_matrix_float>(time_displaced_GF, time_GF, index_X_start1, index_Y_end2);
								complex GF_t0_xy2=element_green_function<complex_square_dense_matrix_float>(time_displaced_GF, time_GF, index_X_end1, index_Y_start2);
								complex GF_t0_xy3=element_green_function<complex_square_dense_matrix_float>(time_displaced_GF, time_GF, index_X_end1, index_Y_end2);
								complex GF_t0_xy4=element_green_function<complex_square_dense_matrix_float>(time_displaced_GF, time_GF, index_X_start1, index_Y_start2);
						
								g_term[time_GF]=g_term[time_GF]+fin_operators[0]->link_list[link1].c*(~fin_operators[1]->link_list[link2].c)*
										(-GF_t0_xy1*GF_t0_xy2 + GF_t0_xy3*GF_t0_xy4);
								
							}
						}
						}
						for(int time_GF=0; time_GF<LAT_QMC_current->Nt;time_GF++)
						{
							g_term[time_GF]=g_term[time_GF]+fin_operators[0]->b_shift*(~fin_operators[1]->b_shift);

							spatial_double_electron_corr->add_data(g_term[time_GF], current_sign, correlator_index, time_GF, Y, dir1_X*LAT_QMC_current->Plat_general->N2 + dir2_X);

							if(_QMC_no_sign)
								spatial_double_electron_corr_signless->add_data(g_term[time_GF], current_sign, correlator_index, time_GF, Y, dir1_X*LAT_QMC_current->Plat_general->N2 + dir2_X);

							if(_QMC_plus_minus)
							{
								spatial_double_electron_corr_only_positive->add_data(g_term[time_GF], current_sign, correlator_index, time_GF, Y, dir1_X*LAT_QMC_current->Plat_general->N2 + dir2_X);
								spatial_double_electron_corr_only_negative->add_data(g_term[time_GF], current_sign, correlator_index, time_GF, Y, dir1_X*LAT_QMC_current->Plat_general->N2 + dir2_X);
							}
						}
						delete[] g_term;
					}
				}
			});
		


	}
	else if (!(fin_operators[0]->is_cooper) && !(fin_operators[1]->is_cooper) )
	{
		{


			complex ***GF_tt_xx_pre=new complex** [LAT_QMC_current->Nt];
			for(int time_GF=0; time_GF<LAT_QMC_current->Nt;time_GF++)
			{	
				GF_tt_xx_pre[time_GF]=new complex*[fin_operators[0]->link_list.size()];
				for(int link1=0; link1<fin_operators[0]->link_list.size(); link1++)
				{
					GF_tt_xx_pre[time_GF][link1]=new complex[LAT_QMC_current->Plat_general->N1*LAT_QMC_current->Plat_general->N2];
				}
			}
			for(int X=0; X<LAT_QMC_current->Plat_general->N1*LAT_QMC_current->Plat_general->N2; X++)
			{
				int dir1_X=X/LAT_QMC_current->Plat_general->N2;
				int dir2_X=X%LAT_QMC_current->Plat_general->N2;
						for(int link1=0; link1<fin_operators[0]->link_list.size(); link1++)
						{
							int index_X_end1=LAT_QMC_current->Plat_general->index_spin_orbital( 
										(dir1_X + fin_operators[0]->link_list[link1].dir1_end+LAT_QMC_current->Plat_general->N1)%LAT_QMC_current->Plat_general->N1,
										(dir2_X + fin_operators[0]->link_list[link1].dir2_end+LAT_QMC_current->Plat_general->N2)%LAT_QMC_current->Plat_general->N2, 
										fin_operators[0]->link_list[link1].sublat_end, fin_operators[0]->link_list[link1].spin_end);
							int index_X_start1=LAT_QMC_current->Plat_general->index_spin_orbital( 
										(dir1_X + fin_operators[0]->link_list[link1].dir1_start+LAT_QMC_current->Plat_general->N1)%LAT_QMC_current->Plat_general->N1,
										(dir2_X + fin_operators[0]->link_list[link1].dir2_start+LAT_QMC_current->Plat_general->N2)%LAT_QMC_current->Plat_general->N2, 
										fin_operators[0]->link_list[link1].sublat_start, fin_operators[0]->link_list[link1].spin_start);
							for(int time_GF=0; time_GF<LAT_QMC_current->Nt;time_GF++)
							{
								int end_time=(time0+time_GF)%LAT_QMC_current->Nt;
								GF_tt_xx_pre[time_GF][link1][X]=element_green_function<complex_square_dense_matrix>(equal_time_GF, end_time, index_X_end1, index_X_start1);
							}
						}
			}

		long int N_operations=20LL*LAT_QMC_current->Plat_general->N1*LAT_QMC_current->Plat_general->N2*
				fin_operators[0]->link_list.size()*fin_operators[1]->link_list.size()*LAT_QMC_current->Nt;
		int number_parallel_threads_local=preferrable_number_threads_linalg(LAT_QMC_current->Plat_general->N1*LAT_QMC_current->Plat_general->N2, N_operations);
		parallel_for(LAT_QMC_current->Plat_general->N1*LAT_QMC_current->Plat_general->N2, number_parallel_threads_local, [&](int Y)
			{
				complex **GF_00_yy_pre=new complex* [LAT_QMC_current->Nt];
				for(int time_GF=0; time_GF<LAT_QMC_current->Nt;time_GF++)
				{	
					GF_00_yy_pre[time_GF]=new complex[fin_operators[1]->link_list.size()];
				}
				complex *g_term=new complex [LAT_QMC_current->Nt];

				int dir1_Y=Y/LAT_QMC_current->Plat_general->N2;
				int dir2_Y=Y%LAT_QMC_current->Plat_general->N2; 

				for(int link2=0; link2<fin_operators[1]->link_list.size(); link2++)
				{
					int index_Y_end2=LAT_QMC_current->Plat_general->index_spin_orbital( 
								(dir1_Y + fin_operators[1]->link_list[link2].dir1_end+LAT_QMC_current->Plat_general->N1)%LAT_QMC_current->Plat_general->N1,
								(dir2_Y + fin_operators[1]->link_list[link2].dir2_end+LAT_QMC_current->Plat_general->N2)%LAT_QMC_current->Plat_general->N2, 
								fin_operators[1]->link_list[link2].sublat_end, fin_operators[1]->link_list[link2].spin_end);
					int index_Y_start2=LAT_QMC_current->Plat_general->index_spin_orbital( 
								(dir1_Y + fin_operators[1]->link_list[link2].dir1_start+LAT_QMC_current->Plat_general->N1)%LAT_QMC_current->Plat_general->N1,
								(dir2_Y + fin_operators[1]->link_list[link2].dir2_start+LAT_QMC_current->Plat_general->N2)%LAT_QMC_current->Plat_general->N2, 
								fin_operators[1]->link_list[link2].sublat_start, fin_operators[1]->link_list[link2].spin_start);
					for(int time_GF=0; time_GF<LAT_QMC_current->Nt;time_GF++)
					{
						GF_00_yy_pre[time_GF][link2]=element_green_function<complex_square_dense_matrix>(equal_time_GF, time0, index_Y_start2, index_Y_end2);
					}
				}

				for(int RD=0; RD<LAT_QMC_current->Plat_general->N1*LAT_QMC_current->Plat_general->N2; RD++)
				{
					int dir1_d=RD/LAT_QMC_current->Plat_general->N2;
					int dir2_d=RD%LAT_QMC_current->Plat_general->N2;
					
					int dir1_X=(dir1_d+dir1_Y)%LAT_QMC_current->Plat_general->N1;
					int dir2_X=(dir2_d+dir2_Y)%LAT_QMC_current->Plat_general->N2;

					{		
						
						for(int time_GF=0; time_GF<LAT_QMC_current->Nt;time_GF++)
						{	
							g_term[time_GF]=0.0;
						}


						for(int link1=0; link1<fin_operators[0]->link_list.size(); link1++)
						{
							
							int index_X_end1=LAT_QMC_current->Plat_general->index_spin_orbital( 
										(dir1_X + fin_operators[0]->link_list[link1].dir1_end+LAT_QMC_current->Plat_general->N1)%LAT_QMC_current->Plat_general->N1,
										(dir2_X + fin_operators[0]->link_list[link1].dir2_end+LAT_QMC_current->Plat_general->N2)%LAT_QMC_current->Plat_general->N2, 
										fin_operators[0]->link_list[link1].sublat_end, fin_operators[0]->link_list[link1].spin_end);
							int index_X_start1=LAT_QMC_current->Plat_general->index_spin_orbital( 
										(dir1_X + fin_operators[0]->link_list[link1].dir1_start+LAT_QMC_current->Plat_general->N1)%LAT_QMC_current->Plat_general->N1,
										(dir2_X + fin_operators[0]->link_list[link1].dir2_start+LAT_QMC_current->Plat_general->N2)%LAT_QMC_current->Plat_general->N2, 
										fin_operators[0]->link_list[link1].sublat_start, fin_operators[0]->link_list[link1].spin_start);


						for(int link2=0; link2<fin_operators[1]->link_list.size(); link2++)
						{
							int index_Y_end2=LAT_QMC_current->Plat_general->index_spin_orbital( 
										(dir1_Y + fin_operators[1]->link_list[link2].dir1_end+LAT_QMC_current->Plat_general->N1)%LAT_QMC_current->Plat_general->N1,
										(dir2_Y + fin_operators[1]->link_list[link2].dir2_end+LAT_QMC_current->Plat_general->N2)%LAT_QMC_current->Plat_general->N2, 
										fin_operators[1]->link_list[link2].sublat_end, fin_operators[1]->link_list[link2].spin_end);
							int index_Y_start2=LAT_QMC_current->Plat_general->index_spin_orbital( 
										(dir1_Y + fin_operators[1]->link_list[link2].dir1_start+LAT_QMC_current->Plat_general->N1)%LAT_QMC_current->Plat_general->N1,
										(dir2_Y + fin_operators[1]->link_list[link2].dir2_start+LAT_QMC_current->Plat_general->N2)%LAT_QMC_current->Plat_general->N2, 
										fin_operators[1]->link_list[link2].sublat_start, fin_operators[1]->link_list[link2].spin_start);

							for(int time_GF=0; time_GF<LAT_QMC_current->Nt;time_GF++)
							{
								complex GF_tt_xx=GF_tt_xx_pre[time_GF][link1][dir1_X*LAT_QMC_current->Plat_general->N2 + dir2_X];
								complex GF_00_yy=GF_00_yy_pre[time_GF][link2];

								complex GF_0t_yx=element_green_function<complex_square_dense_matrix_float>(time_displaced_GF_inv, time_GF, index_Y_start2, index_X_start1);
								complex GF_t0_xy=element_green_function<complex_square_dense_matrix_float>(time_displaced_GF, time_GF, index_X_end1, index_Y_end2);
							
								double delta1= (fin_operators[0]->link_list[link1].dir1_end==fin_operators[0]->link_list[link1].dir1_start &&
												fin_operators[0]->link_list[link1].dir2_end==fin_operators[0]->link_list[link1].dir2_start &&
													fin_operators[0]->link_list[link1].spin_end==fin_operators[0]->link_list[link1].spin_start &&
														fin_operators[0]->link_list[link1].sublat_end==fin_operators[0]->link_list[link1].sublat_start) ? 1.0 : 0.0 ;

								double delta2= (fin_operators[1]->link_list[link2].dir1_end==fin_operators[1]->link_list[link2].dir1_start &&
												fin_operators[1]->link_list[link2].dir2_end==fin_operators[1]->link_list[link2].dir2_start &&
													fin_operators[1]->link_list[link2].spin_end==fin_operators[1]->link_list[link2].spin_start &&
														fin_operators[1]->link_list[link2].sublat_end==fin_operators[1]->link_list[link2].sublat_start) ? 1.0 : 0.0 ;
							
								complex time0_term(0.0,0.0);
								if(time_GF==0 && index_X_start1==index_Y_start2)
								{
									time0_term=element_green_function<complex_square_dense_matrix>(equal_time_GF, time0, index_X_end1, index_Y_end2);
								}
								g_term[time_GF]=g_term[time_GF]+fin_operators[0]->link_list[link1].c*(~fin_operators[1]->link_list[link2].c)*
										(GF_tt_xx*GF_00_yy - GF_0t_yx*GF_t0_xy - delta1*GF_00_yy - delta2*GF_tt_xx + delta1*delta2+time0_term);
							
							
								if(link2==0)
								{
									g_term[time_GF]=g_term[time_GF]+fin_operators[0]->link_list[link1].c*(~fin_operators[1]->b_shift)*(delta1 - GF_tt_xx);
								}

								if(link1==0)
								{
									g_term[time_GF]=g_term[time_GF]+(~fin_operators[1]->link_list[link2].c)*fin_operators[0]->b_shift*(delta2 - GF_00_yy);
								}
							}			

						}
						}
						for(int time_GF=0; time_GF<LAT_QMC_current->Nt;time_GF++)
						{
							g_term[time_GF]=g_term[time_GF]+fin_operators[0]->b_shift*(~fin_operators[1]->b_shift);
							spatial_double_electron_corr->add_data(g_term[time_GF], current_sign, correlator_index, time_GF, Y, dir1_X*LAT_QMC_current->Plat_general->N2 + dir2_X);

							if(_QMC_no_sign)
								spatial_double_electron_corr_signless->add_data(g_term[time_GF], current_sign, correlator_index, time_GF, Y, dir1_X*LAT_QMC_current->Plat_general->N2 + dir2_X);

							if(_QMC_plus_minus)
							{
								spatial_double_electron_corr_only_positive->add_data(g_term[time_GF], current_sign, correlator_index, time_GF, Y, dir1_X*LAT_QMC_current->Plat_general->N2 + dir2_X);
								spatial_double_electron_corr_only_negative->add_data(g_term[time_GF], current_sign, correlator_index, time_GF, Y, dir1_X*LAT_QMC_current->Plat_general->N2 + dir2_X);
							}
							
						}
						
					}
				}
				for(int time_GF=0; time_GF<LAT_QMC_current->Nt;time_GF++)
				{
					delete[] GF_00_yy_pre[time_GF];
				}
				delete[] GF_00_yy_pre;
				delete[] g_term;
			});


			for(int time_GF=0; time_GF<LAT_QMC_current->Nt;time_GF++)
			{
				for(int link1=0; link1<fin_operators[0]->link_list.size(); link1++)
				{
					delete[] GF_tt_xx_pre[time_GF][link1];
				}
				delete[] GF_tt_xx_pre[time_GF];

			}
			delete[] GF_tt_xx_pre;
		}
	}
	else
	{
		return 0;
	}

	return 1;
}


void qmc_observables::compute_2electron_corr_fourier(int correlator_index, std::vector<complex_template<float>>** current_double_electron_corr,cumulative_observ_data<float>* current_spatial_correlator)
{
	complex pi_exp(0.0,2.0*my_pi);	
	
	{
		long int N_operations=100LL*LAT_QMC_current->Plat_general->N1*LAT_QMC_current->Plat_general->N2*
		    LAT_QMC_current->Plat_general->N1*LAT_QMC_current->Plat_general->N2*LAT_QMC_current->Nt;
		int number_parallel_threads_local=preferrable_number_threads_linalg(global_k_values_storage.N_k, N_operations);
		parallel_for(global_k_values_storage.N_k, number_parallel_threads_local, [&](int k_general) 
		{
			int k2=global_k_values_storage.k2[k_general];
			int k1=global_k_values_storage.k1[k_general];
		
			for(int Y=0; Y<LAT_QMC_current->Plat_general->N1*LAT_QMC_current->Plat_general->N2; Y++)
			{
				int dir1_Y=Y/LAT_QMC_current->Plat_general->N2;
				int dir2_Y=Y%LAT_QMC_current->Plat_general->N2; 

				for(int RD=0; RD<LAT_QMC_current->Plat_general->N1*LAT_QMC_current->Plat_general->N2; RD++)
				{
					int dir1_d=RD/LAT_QMC_current->Plat_general->N2;
					int dir2_d=RD%LAT_QMC_current->Plat_general->N2;
					complex exponent_factor=exp(pi_exp*( (double)k1*(double)dir1_d/(double)(LAT_QMC_current->Plat_general->N1) +  (double)k2*(double)dir2_d/(double)(LAT_QMC_current->Plat_general->N2)  ));
										
					int dir1_X=(dir1_d+dir1_Y)%LAT_QMC_current->Plat_general->N1;
					int dir2_X=(dir2_d+dir2_Y)%LAT_QMC_current->Plat_general->N2;
					
					
					{
						
						for(int time_GF=0; time_GF<LAT_QMC_current->Nt;time_GF++)
						{
							complex_template<float> current_g_term, current_sign;
							current_spatial_correlator->data_sign_average(&current_g_term, &current_sign, correlator_index, time_GF, Y, dir1_X*LAT_QMC_current->Plat_general->N2 + dir2_X);
							
							complex current_g_term_double(current_g_term.re, current_g_term.im);
							complex corr_delta=exponent_factor*current_g_term_double/(double)(LAT_QMC_current->Plat_general->N1* LAT_QMC_current->Plat_general->N2);
							complex_template<float> corr_result=current_double_electron_corr[correlator_index][index_2electron_corr(k_general, time_GF)].back();

							corr_result=corr_result+complex_template<float>(corr_delta.re,corr_delta.im);
							current_double_electron_corr[correlator_index][index_2electron_corr(k_general, time_GF)].back()=corr_result;
						}

					}
				}
			}
		});


	}

}









int qmc_observables::compute_general_electron_corr(int correlator_index,int time0, complex_square_dense_matrix_float** time_displaced_GF, complex_square_dense_matrix_float** time_displaced_GF_inv, complex_square_dense_matrix** equal_time_GF)
{
	irregular_2el_operator* fin_operators[2];
	
	{
		fin_operators[0]=irreg_obs_op_list[correlator_index][0];
		fin_operators[1]=irreg_obs_op_list[correlator_index][1];
	}
	if(fin_operators[0]->is_cooper && fin_operators[1]->is_cooper)
	{

		{			
			{
				{
					long int N_operations=50LL*fin_operators[0]->link_list.size()*fin_operators[1]->link_list.size();
					int number_parallel_threads_local=preferrable_number_threads_linalg(LAT_QMC_current->Nt, N_operations);
					parallel_for(LAT_QMC_current->Nt, number_parallel_threads_local, [&](int time_GF) {		
						int end_time=(time0+time_GF)%LAT_QMC_current->Nt;

						complex g_term(0.0,0.0);
						for(int link1=0; link1<fin_operators[0]->link_list.size(); link1++)
						for(int link2=0; link2<fin_operators[1]->link_list.size(); link2++)
						{

							complex GF_t0_p1m2=element_green_function<complex_square_dense_matrix_float>(time_displaced_GF, time_GF, fin_operators[0]->link_list[link1].index1_full, fin_operators[1]->link_list[link2].index2_full);
							complex GF_t0_m1p2=element_green_function<complex_square_dense_matrix_float>(time_displaced_GF, time_GF, fin_operators[0]->link_list[link1].index2_full, fin_operators[1]->link_list[link2].index1_full);
							complex GF_t0_m1m2=element_green_function<complex_square_dense_matrix_float>(time_displaced_GF, time_GF, fin_operators[0]->link_list[link1].index2_full, fin_operators[1]->link_list[link2].index2_full);
							complex GF_t0_p1p2=element_green_function<complex_square_dense_matrix_float>(time_displaced_GF, time_GF, fin_operators[0]->link_list[link1].index1_full, fin_operators[1]->link_list[link2].index1_full);
						
							g_term=g_term+fin_operators[0]->link_list[link1].J*(~fin_operators[1]->link_list[link2].J)*
										(-GF_t0_p1m2*GF_t0_m1p2 +GF_t0_m1m2*GF_t0_p1p2);
							
								
						}

						complex corr_delta=g_term;
						complex_template<float> corr_result=general_electron_corr[correlator_index][index_general_electron_corr(time_GF)].back();

						corr_result=corr_result+complex_template<float>(corr_delta.re,corr_delta.im);
						general_electron_corr[correlator_index][index_general_electron_corr(time_GF)].back()=corr_result;

					});
				}
			}
		}


	}
	else if (!(fin_operators[0]->is_cooper) && !(fin_operators[1]->is_cooper) )
	{

		
		{			
			{
				{
					long int N_operations=70LL*fin_operators[0]->link_list.size()*fin_operators[1]->link_list.size();
					int number_parallel_threads_local=preferrable_number_threads_linalg(LAT_QMC_current->Nt, N_operations);
					parallel_for(LAT_QMC_current->Nt, number_parallel_threads_local, [&](int time_GF) {		

						int end_time=(time0+time_GF)%LAT_QMC_current->Nt;					

						complex g_term(0.0,0.0);
						for(int link1=0; link1<fin_operators[0]->link_list.size(); link1++)
						for(int link2=0; link2<fin_operators[1]->link_list.size(); link2++)
						{

							complex GF_tt_m1p1=element_green_function<complex_square_dense_matrix>(equal_time_GF, end_time,         fin_operators[0]->link_list[link1].index2_full, fin_operators[0]->link_list[link1].index1_full);
							complex GF_00_p2m2=element_green_function<complex_square_dense_matrix>(equal_time_GF, time0,            fin_operators[1]->link_list[link2].index1_full, fin_operators[1]->link_list[link2].index2_full);
							complex GF_0t_p2p1=element_green_function<complex_square_dense_matrix_float>(time_displaced_GF_inv, time_GF,  fin_operators[1]->link_list[link2].index1_full, fin_operators[0]->link_list[link1].index1_full);
							complex GF_t0_m1m2=element_green_function<complex_square_dense_matrix_float>(time_displaced_GF, time_GF,      fin_operators[0]->link_list[link1].index2_full, fin_operators[1]->link_list[link2].index2_full);

							double delta1= (fin_operators[0]->link_list[link1].index1_full==fin_operators[0]->link_list[link1].index2_full) ? 1.0 : 0.0 ;
							double delta2= (fin_operators[1]->link_list[link2].index1_full==fin_operators[1]->link_list[link2].index2_full) ? 1.0 : 0.0 ;

							complex time0_term(0.0,0.0);
							if(time_GF==0 && fin_operators[0]->link_list[link1].index1_full==fin_operators[1]->link_list[link2].index1_full)
							{
								time0_term=element_green_function<complex_square_dense_matrix>(equal_time_GF, time0, fin_operators[0]->link_list[link1].index2_full, 
																															fin_operators[1]->link_list[link2].index2_full);
							}

							g_term=g_term+fin_operators[0]->link_list[link1].J*(~fin_operators[1]->link_list[link2].J)*
								(GF_tt_m1p1*GF_00_p2m2 - GF_0t_p2p1*GF_t0_m1m2 - delta1*GF_00_p2m2 - delta2*GF_tt_m1p1 + delta1*delta2 + time0_term);	
			
						}

						complex corr_delta=g_term;
						complex_template<float> corr_result=general_electron_corr[correlator_index][index_general_electron_corr(time_GF)].back();

						corr_result=corr_result+complex_template<float>(corr_delta.re,corr_delta.im);
						general_electron_corr[correlator_index][index_general_electron_corr(time_GF)].back()=corr_result;

					});

				}
			}
		}
	}
	else
	{
		return 0;
	}

	return 1;
}


complex qmc_observables::get_GF_element_wick(Wick_term* wick_term, int index1, int index2, int time0, int end_time, int time_GF, complex_square_dense_matrix_float** time_displaced_GF, complex_square_dense_matrix_float** time_displaced_GF_inv, complex_square_dense_matrix** equal_time_GF)
{
	if(index1>=wick_term->det_size || index2>=wick_term->det_size)
		return complex(0.0,0.0);
	
	if(wick_term->time_index1(index1)==0)
	{
		if(wick_term->time_index2(index2)==0)
		{
 			return element_green_function<complex_square_dense_matrix>(equal_time_GF, time0,  wick_term->GF_index1(index1),  wick_term->GF_index2(index2));
		}
		else
		{
			return element_green_function<complex_square_dense_matrix_float>(time_displaced_GF_inv, time_GF,  wick_term->GF_index1(index1),  wick_term->GF_index2(index2));
		}
	}
	else
	{
		if(wick_term->time_index2(index2)==0)
		{
			return element_green_function<complex_square_dense_matrix_float>(time_displaced_GF, time_GF,    wick_term->GF_index1(index1),  wick_term->GF_index2(index2));
		}
		else
		{
			return element_green_function<complex_square_dense_matrix>(equal_time_GF, end_time,  wick_term->GF_index1(index1),  wick_term->GF_index2(index2));
		}
	}

}


int qmc_observables::compute_ED_corr(int correlator_index,int time0, complex_square_dense_matrix_float** time_displaced_GF, complex_square_dense_matrix_float** time_displaced_GF_inv, complex_square_dense_matrix** equal_time_GF)
{


				{
					Wick_decomposition<Wick_term>* initial_wick_decomposition=&(ED_operators_observables.ED_correlators_wick_direct_order[correlator_index]);
					long int N_operations=20LL*initial_wick_decomposition->N_terms*initial_wick_decomposition->average_det3_size();
					int number_parallel_threads_local=preferrable_number_threads_linalg(LAT_QMC_current->Nt, N_operations);
					parallel_for(LAT_QMC_current->Nt, number_parallel_threads_local, [&](int  time_GF) {		

						Wick_decomposition<Wick_term>* current_wick_decomposition;
						int end_time=(time0+time_GF)%LAT_QMC_current->Nt;

						if(end_time==time0)
						{
							current_wick_decomposition=&(ED_operators_observables.ED_correlators_wick_zero_time[correlator_index]);
						}
						else if(end_time>time0)
						{
							current_wick_decomposition=&(ED_operators_observables.ED_correlators_wick_direct_order[correlator_index]);							
						}
						else
						{
							current_wick_decomposition=&(ED_operators_observables.ED_correlators_wick_inverse_order[correlator_index]);							
						}

						complex g_term(0.0,0.0);
						for(unsigned long int link=0; link<current_wick_decomposition->N_terms; link++)
						{
							//formation of determinant
							if(current_wick_decomposition->GF_determinants[link].det_size==0)
							{
								g_term=g_term+current_wick_decomposition->GF_determinants[link].return_complex_factor();
							}
							else if(current_wick_decomposition->GF_determinants[link].det_size==1)
							{
								complex GF_element=get_GF_element_wick(&(current_wick_decomposition->GF_determinants[link]), 0, 0,  time0,  end_time,  time_GF,  time_displaced_GF,time_displaced_GF_inv,  equal_time_GF);
								g_term=g_term+current_wick_decomposition->GF_determinants[link].return_complex_factor()*GF_element;
							}
							else if (current_wick_decomposition->GF_determinants[link].det_size==2)
							{
								complex GF_element00=get_GF_element_wick(&(current_wick_decomposition->GF_determinants[link]), 0, 0,  time0,  end_time,  time_GF,  time_displaced_GF,time_displaced_GF_inv,  equal_time_GF);
								complex GF_element01=get_GF_element_wick(&(current_wick_decomposition->GF_determinants[link]), 0, 1,  time0,  end_time,  time_GF,  time_displaced_GF,time_displaced_GF_inv,  equal_time_GF);
								complex GF_element10=get_GF_element_wick(&(current_wick_decomposition->GF_determinants[link]), 1, 0,  time0,  end_time,  time_GF,  time_displaced_GF,time_displaced_GF_inv,  equal_time_GF);								
								complex GF_element11=get_GF_element_wick(&(current_wick_decomposition->GF_determinants[link]), 1, 1,  time0,  end_time,  time_GF,  time_displaced_GF,time_displaced_GF_inv,  equal_time_GF);
								g_term=g_term+current_wick_decomposition->GF_determinants[link].return_complex_factor()*(GF_element00*GF_element11 - GF_element01*GF_element10);
							}
							else if (current_wick_decomposition->GF_determinants[link].det_size==3)
							{
								complex GF_element00=get_GF_element_wick(&(current_wick_decomposition->GF_determinants[link]), 0, 0,  time0,  end_time,  time_GF,  time_displaced_GF,time_displaced_GF_inv,  equal_time_GF);
								complex GF_element01=get_GF_element_wick(&(current_wick_decomposition->GF_determinants[link]), 0, 1,  time0,  end_time,  time_GF,  time_displaced_GF,time_displaced_GF_inv,  equal_time_GF);
								complex GF_element02=get_GF_element_wick(&(current_wick_decomposition->GF_determinants[link]), 0, 2,  time0,  end_time,  time_GF,  time_displaced_GF,time_displaced_GF_inv,  equal_time_GF);								
								
								complex GF_element10=get_GF_element_wick(&(current_wick_decomposition->GF_determinants[link]), 1, 0,  time0,  end_time,  time_GF,  time_displaced_GF,time_displaced_GF_inv,  equal_time_GF);
								complex GF_element11=get_GF_element_wick(&(current_wick_decomposition->GF_determinants[link]), 1, 1,  time0,  end_time,  time_GF,  time_displaced_GF,time_displaced_GF_inv,  equal_time_GF);
								complex GF_element12=get_GF_element_wick(&(current_wick_decomposition->GF_determinants[link]), 1, 2,  time0,  end_time,  time_GF,  time_displaced_GF,time_displaced_GF_inv,  equal_time_GF);
								
								complex GF_element20=get_GF_element_wick(&(current_wick_decomposition->GF_determinants[link]), 2, 0,  time0,  end_time,  time_GF,  time_displaced_GF,time_displaced_GF_inv,  equal_time_GF);								
								complex GF_element21=get_GF_element_wick(&(current_wick_decomposition->GF_determinants[link]), 2, 1,  time0,  end_time,  time_GF,  time_displaced_GF,time_displaced_GF_inv,  equal_time_GF);
								complex GF_element22=get_GF_element_wick(&(current_wick_decomposition->GF_determinants[link]), 2, 2,  time0,  end_time,  time_GF,  time_displaced_GF,time_displaced_GF_inv,  equal_time_GF);
								g_term=g_term+current_wick_decomposition->GF_determinants[link].return_complex_factor()*( GF_element00*GF_element11 * GF_element22  +   GF_element10*GF_element21 * GF_element02  +  GF_element01*GF_element12 * GF_element20 
																													- GF_element02*GF_element11 * GF_element20  - GF_element00*GF_element12 * GF_element21 - GF_element01*GF_element10 * GF_element22      );
							}
							else if (current_wick_decomposition->GF_determinants[link].det_size==4)
							{
								complex GF_element00=get_GF_element_wick(&(current_wick_decomposition->GF_determinants[link]), 0, 0,  time0,  end_time,  time_GF,  time_displaced_GF,time_displaced_GF_inv,  equal_time_GF);
								complex GF_element01=get_GF_element_wick(&(current_wick_decomposition->GF_determinants[link]), 0, 1,  time0,  end_time,  time_GF,  time_displaced_GF,time_displaced_GF_inv,  equal_time_GF);
								complex GF_element02=get_GF_element_wick(&(current_wick_decomposition->GF_determinants[link]), 0, 2,  time0,  end_time,  time_GF,  time_displaced_GF,time_displaced_GF_inv,  equal_time_GF);	
								complex GF_element03=get_GF_element_wick(&(current_wick_decomposition->GF_determinants[link]), 0, 3,  time0,  end_time,  time_GF,  time_displaced_GF,time_displaced_GF_inv,  equal_time_GF);								
								
								complex GF_element10=get_GF_element_wick(&(current_wick_decomposition->GF_determinants[link]), 1, 0,  time0,  end_time,  time_GF,  time_displaced_GF,time_displaced_GF_inv,  equal_time_GF);
								complex GF_element11=get_GF_element_wick(&(current_wick_decomposition->GF_determinants[link]), 1, 1,  time0,  end_time,  time_GF,  time_displaced_GF,time_displaced_GF_inv,  equal_time_GF);
								complex GF_element12=get_GF_element_wick(&(current_wick_decomposition->GF_determinants[link]), 1, 2,  time0,  end_time,  time_GF,  time_displaced_GF,time_displaced_GF_inv,  equal_time_GF);
								complex GF_element13=get_GF_element_wick(&(current_wick_decomposition->GF_determinants[link]), 1, 3,  time0,  end_time,  time_GF,  time_displaced_GF,time_displaced_GF_inv,  equal_time_GF);
								
								complex GF_element20=get_GF_element_wick(&(current_wick_decomposition->GF_determinants[link]), 2, 0,  time0,  end_time,  time_GF,  time_displaced_GF,time_displaced_GF_inv,  equal_time_GF);								
								complex GF_element21=get_GF_element_wick(&(current_wick_decomposition->GF_determinants[link]), 2, 1,  time0,  end_time,  time_GF,  time_displaced_GF,time_displaced_GF_inv,  equal_time_GF);
								complex GF_element22=get_GF_element_wick(&(current_wick_decomposition->GF_determinants[link]), 2, 2,  time0,  end_time,  time_GF,  time_displaced_GF,time_displaced_GF_inv,  equal_time_GF);
								complex GF_element23=get_GF_element_wick(&(current_wick_decomposition->GF_determinants[link]), 2, 3,  time0,  end_time,  time_GF,  time_displaced_GF,time_displaced_GF_inv,  equal_time_GF);

								complex GF_element30=get_GF_element_wick(&(current_wick_decomposition->GF_determinants[link]), 3, 0,  time0,  end_time,  time_GF,  time_displaced_GF,time_displaced_GF_inv,  equal_time_GF);								
								complex GF_element31=get_GF_element_wick(&(current_wick_decomposition->GF_determinants[link]), 3, 1,  time0,  end_time,  time_GF,  time_displaced_GF,time_displaced_GF_inv,  equal_time_GF);
								complex GF_element32=get_GF_element_wick(&(current_wick_decomposition->GF_determinants[link]), 3, 2,  time0,  end_time,  time_GF,  time_displaced_GF,time_displaced_GF_inv,  equal_time_GF);
								complex GF_element33=get_GF_element_wick(&(current_wick_decomposition->GF_determinants[link]), 3, 3,  time0,  end_time,  time_GF,  time_displaced_GF,time_displaced_GF_inv,  equal_time_GF);

								complex minor0=GF_element11*GF_element22 * GF_element33  +   GF_element21*GF_element32 * GF_element13  +  GF_element12*GF_element23 * GF_element31 
																													- GF_element13*GF_element22 * GF_element31  - GF_element12*GF_element21 * GF_element33 - GF_element11*GF_element23 * GF_element32 ;
								
								complex minor1=GF_element10*GF_element22 * GF_element33  +   GF_element12*GF_element23 * GF_element30  +  GF_element20*GF_element32 * GF_element13 
																													- GF_element13*GF_element22 * GF_element30  - GF_element23*GF_element32 * GF_element10 - GF_element33*GF_element12 * GF_element20 ;
																													
								complex minor2=GF_element10*GF_element21 * GF_element33  +   GF_element11*GF_element23 * GF_element30  +  GF_element20*GF_element31 * GF_element13 
																													- GF_element13*GF_element21 * GF_element30  - GF_element10*GF_element23 * GF_element31 - GF_element33*GF_element11 * GF_element20 ;
																													
								complex minor3=GF_element10*GF_element21 * GF_element32  +   GF_element11*GF_element22 * GF_element30  +  GF_element12*GF_element20 * GF_element31 
																													- GF_element12*GF_element21 * GF_element30  - GF_element22*GF_element31 * GF_element10 - GF_element11*GF_element20 * GF_element32 ;																					


								g_term=g_term+current_wick_decomposition->GF_determinants[link].return_complex_factor()*( GF_element00*minor0 -   GF_element01*minor1  + GF_element02*minor2  - GF_element03*minor3   );
							}
							else 
							{//formation of full determinant
								complex_square_dense_matrix current_det(current_wick_decomposition->GF_determinants[link].det_size);
								for(int det_index1=0; det_index1<current_wick_decomposition->GF_determinants[link].det_size; det_index1++)
								for(int det_index2=0; det_index2<current_wick_decomposition->GF_determinants[link].det_size; det_index2++)
								{
									current_det.set_element(det_index1, det_index2, get_GF_element_wick(&(current_wick_decomposition->GF_determinants[link]), det_index1, det_index2,  time0,  end_time,  time_GF,  time_displaced_GF,time_displaced_GF_inv,  equal_time_GF));
								}
								g_term=g_term+current_wick_decomposition->GF_determinants[link].return_complex_factor()*current_det.determinant();
							}					
						}
						complex_template<float> corr_result=ED_corr[correlator_index][index_ED_corr(time_GF)].back();

						corr_result=corr_result+complex_template<float>(g_term.re,g_term.im);
						ED_corr[correlator_index][index_ED_corr(time_GF)].back()=corr_result;

					});
				}
	

	return 1;
}






int qmc_observables::compute_single_electron_GF(int time0, bool spin0, bool spin, complex_square_dense_matrix_float** time_displaced_GF)
{
	if(time0>=LAT_QMC_current->get_fermionic_det(0)->Nt/2 || time0<0)
		return 0;

	complex pi_exp(0.0,2.0*my_pi);	

	int spin_shift= LAT_QMC_current->Plat_general->total_number_orbitals - LAT_QMC_current->Plat_general->number_vacancies;
	if(LAT_QMC_current->flag_spin_symmetry==spin_structure::single_det_no_symm)
	{
		if(spin_shift!=LAT_QMC_current->get_fermionic_det(0)->Nxy2/2)
			printf("INCOSYSTENCY in observables 1\n");
	}
	else
	{
		if(spin_shift!=LAT_QMC_current->get_fermionic_det(0)->Nxy2)
			printf("INCOSYSTENCY in observables 2\n");
	}


{
	
	long int N_operations=100LL*LAT_QMC_current->Plat_general->N1*LAT_QMC_current->Plat_general->N2* LAT_QMC_current->Plat_general->number_repeated_orbitals*
								LAT_QMC_current->Plat_general->N1*LAT_QMC_current->Plat_general->N2*LAT_QMC_current->Nt;
	int number_parallel_threads_local=preferrable_number_threads_linalg(global_k_values_storage.N_k, N_operations);
	parallel_for(global_k_values_storage.N_k, number_parallel_threads_local, [&](int k_general)
	{
		int k2=global_k_values_storage.k2[k_general];
		int k1=global_k_values_storage.k1[k_general];

	 for(int R0=0; R0<LAT_QMC_current->Plat_general->N1*LAT_QMC_current->Plat_general->N2; R0++)
	 {
		for(int sublat0=0; sublat0< LAT_QMC_current->Plat_general->number_repeated_orbitals; sublat0++)
		{
			int dir1_0=R0/LAT_QMC_current->Plat_general->N2;
			int dir2_0=R0%LAT_QMC_current->Plat_general->N2; 
			int index0=LAT_QMC_current->Plat_general->index_spin_orbital(dir1_0, dir2_0, sublat0, spin0);
			if( LAT_QMC_current->Plat_general->array_of_spin_orbitals[index0].vacancy)
				continue;
			
			int solution_index=-10;
			switch(LAT_QMC_current->flag_spin_symmetry)
			{
				case spin_structure::single_det_no_symm:
				{
					solution_index= LAT_QMC_current->Plat_general->array_of_spin_orbitals[index0].index_inside_Hamiltonian;
					break;
				}
				case spin_structure::double_non_symm_det:
				{
					if(spin0)
						solution_index= LAT_QMC_current->Plat_general->array_of_spin_orbitals[index0].index_inside_Hamiltonian;
					else
						solution_index= LAT_QMC_current->Plat_general->array_of_spin_orbitals[index0].index_inside_Hamiltonian-spin_shift;
					break;
				}
				case  spin_structure::single_det_up_det_down:
				{
					if(spin0)
						solution_index= LAT_QMC_current->Plat_general->array_of_spin_orbitals[index0].index_inside_Hamiltonian;
					break;
				}
				case spin_structure::single_det_up_det_down_conj:
				{
					if(spin0)
						solution_index= LAT_QMC_current->Plat_general->array_of_spin_orbitals[index0].index_inside_Hamiltonian;
					else
						solution_index= LAT_QMC_current->Plat_general->array_of_spin_orbitals[index0].index_inside_Hamiltonian-spin_shift;
					break;
				}
			}
			if(solution_index<0)
				continue;


				for(int R1=0; R1<LAT_QMC_current->Plat_general->N1*LAT_QMC_current->Plat_general->N2; R1++)
				{
					int dir1=R1/LAT_QMC_current->Plat_general->N2;
					int dir2=R1%LAT_QMC_current->Plat_general->N2;
					complex exponent_factor=exp(-pi_exp*( (double)k1*(double)dir1/(double)(LAT_QMC_current->Plat_general->N1) +  (double)k2*(double)dir2/(double)(LAT_QMC_current->Plat_general->N2)  ));
										
					int dir1_1=(dir1+dir1_0)%LAT_QMC_current->Plat_general->N1;
					int dir2_1=(dir2+dir2_0)%LAT_QMC_current->Plat_general->N2;

					for(int time_GF_real=0; time_GF_real<LAT_QMC_current->Nt; time_GF_real++) 
					{		
						int time_GF;
						if(time_GF_real==0)
							time_GF=0;
						else
							time_GF=LAT_QMC_current->Nt-time_GF_real;
						int end_time=(time0+time_GF)%LAT_QMC_current->Nt;
						double global_sign= time0<=end_time ? -1.0 : 1.0;
						for(int sublat=0;  sublat < LAT_QMC_current->Plat_general->number_repeated_orbitals; sublat++)
						{
							
							if(!_QMC_nondiag_corr1 && sublat!=sublat0)
							{
							    continue;
							}
							
							int index1=LAT_QMC_current->Plat_general->index_spin_orbital(dir1_1, dir2_1, sublat, spin);
							if( LAT_QMC_current->Plat_general->array_of_spin_orbitals[index1].vacancy)
								continue;

							int result_index=-10;
							int det_index=-1;
							switch(LAT_QMC_current->flag_spin_symmetry)
							{
								case spin_structure::single_det_no_symm:
								{
									result_index=LAT_QMC_current->Plat_general->array_of_spin_orbitals[index1].index_inside_Hamiltonian;
									det_index=0;
									break;
								}
								case spin_structure::double_non_symm_det:
								{
									if(spin)
									{
										result_index=LAT_QMC_current->Plat_general->array_of_spin_orbitals[index1].index_inside_Hamiltonian;
										det_index=0;
									}
									else
									{
										result_index=LAT_QMC_current->Plat_general->array_of_spin_orbitals[index1].index_inside_Hamiltonian-spin_shift;
										det_index=1;
									}
									break;
								}
								case spin_structure::single_det_up_det_down:
								{
									if(spin)
									{
										result_index=LAT_QMC_current->Plat_general->array_of_spin_orbitals[index1].index_inside_Hamiltonian;
										det_index=0;
									}
									break;
								}
								case spin_structure::single_det_up_det_down_conj:
								{
									if(spin)
									{
										result_index=LAT_QMC_current->Plat_general->array_of_spin_orbitals[index1].index_inside_Hamiltonian;
										det_index=0;
									}
									else
									{
										result_index=LAT_QMC_current->Plat_general->array_of_spin_orbitals[index1].index_inside_Hamiltonian-spin_shift;
										det_index=0;										
									}
									break;
								}
							}
							if(result_index<0)
								continue;
							
							complex current_solution_element;
							complex real_solution_element;
							if(LAT_QMC_current->flag_spin_symmetry==spin_structure::single_det_up_det_down_conj && spin0==false && spin==false)
								current_solution_element=~(time_displaced_GF[det_index][time_GF].get_element(solution_index, result_index));
							else
								current_solution_element=time_displaced_GF[det_index][time_GF].get_element(solution_index, result_index);

							if(time_GF==0 && sublat0==sublat && dir1==0 && dir2==0 && spin==spin0)
							{
								current_solution_element=(1.0+global_sign*current_solution_element);
								real_solution_element=1.0-current_solution_element;
							}
							else if(time_GF==0)
							{
								current_solution_element=global_sign*current_solution_element;
								real_solution_element=-current_solution_element;
							}
							else
							{
								current_solution_element=global_sign*current_solution_element;
								real_solution_element=current_solution_element;
							}
							

							complex_template<float> GF_result=single_electron_GF[index_single_electron_GF(k_general,  spin0, spin, sublat0, sublat, time_GF_real)].back();
							complex GF_delta=exponent_factor*real_solution_element/(double)(LAT_QMC_current->Plat_general->N1* LAT_QMC_current->Plat_general->N2);

							GF_result=GF_result+complex_template<float>(GF_delta.re,GF_delta.im);
							single_electron_GF[index_single_electron_GF(k_general,  spin0, spin, sublat0, sublat, time_GF_real)].back()=GF_result;

						}
					}
	

				}
			}	
				

		}
	});


}
	return 1;
}


//rebinning is only possible for equivalent bins, 
//thus not possible for data selected on the basis of the sign (only_positive or only_negative cases in sign_processing flag), since the effective
// binsize (number of positive and negative configurations) can substancially vary in that case
//Hence the bins have different weight in the final statistical sum
int qmc_observables::rebinning(qmc_observables* bindata, sign_processing flag_sign_choice)
{
	if(flag_sign_choice==sign_processing::only_positive || flag_sign_choice==sign_processing::only_negative)
	{//rebinning is not possible
		return 0;
	}
	complex av_sign_eq_time, err_sign_eq_time;
	complex av_sign_time_displaced, err_sign_time_displaced;

	{
		COMPUTE_AVERAGE_ERROR(bindata->sign_equal_time, av_sign_eq_time, err_sign_eq_time, flag_sign_choice);
		COMPUTE_AVERAGE_ERROR(bindata->sign_time_displaced, av_sign_time_displaced, err_sign_time_displaced, flag_sign_choice);
	}
	

	long int N_operations=4LL*global_k_values_storage.N_k*LAT_QMC_current->Plat_general->number_repeated_orbitals*LAT_QMC_current->Plat_general->number_repeated_orbitals*
									20*bindata->sign_time_displaced.size();
	int number_parallel_threads_local=preferrable_number_threads_linalg(LAT_QMC_current->Nt, N_operations);
	parallel_for( LAT_QMC_current->Nt, number_parallel_threads_local, [&](int  time_GF) {		
	for(int k_general=0; k_general<global_k_values_storage.N_k; k_general++)
	{
		for(int spin0=0; spin0< 2; spin0++)
		for(int spin=0;  spin < 2; spin++)
		for(int sublat0=0; sublat0< LAT_QMC_current->Plat_general->number_repeated_orbitals; sublat0++)
		for(int sublat=0;  sublat < LAT_QMC_current->Plat_general->number_repeated_orbitals; sublat++)
		{
			complex current_GF_av, current_GF_err;
			COMPUTE_AVERAGE_ERROR_SIGN(bindata->single_electron_GF[index_single_electron_GF(k_general,  spin0, spin, sublat0, sublat, time_GF)],bindata->sign_time_displaced, current_GF_av,  current_GF_err, flag_sign_choice);

			complex current_GF_sign_av;
			current_GF_sign_av=current_GF_av/av_sign_time_displaced;
			
			single_electron_GF[index_single_electron_GF(k_general,  spin0, spin, sublat0, sublat, time_GF)].push_back(complex_template<float>(current_GF_sign_av.re,current_GF_sign_av.im ));
	
		}
	}
	});

	N_operations=20LL*global_k_values_storage.N_k*N_reg_corr*bindata->sign_time_displaced.size();
	number_parallel_threads_local=preferrable_number_threads_linalg(LAT_QMC_current->Nt, N_operations);
	parallel_for(LAT_QMC_current->Nt, number_parallel_threads_local, [&](int time_GF) {		
	for(int k_general=0; k_general<global_k_values_storage.N_k; k_general++)
	{
		for(int corr_index=0; corr_index<N_reg_corr; corr_index++)
		{
			complex current_GF_av, current_GF_err;
			complex current_GF_sign_av;
			if(bindata->spatial_double_electron_corr!=NULL)//initial bindata or not
			{
				if(flag_sign_choice==sign_processing::full)
					current_GF_sign_av=complex(bindata->double_electron_corr[corr_index][index_2electron_corr(k_general, time_GF)].back().re,bindata->double_electron_corr[corr_index][index_2electron_corr(k_general, time_GF)].back().im) ;			
				else if(flag_sign_choice==sign_processing::signless)
					current_GF_sign_av=complex(bindata->double_electron_corr_signless[corr_index][index_2electron_corr(k_general, time_GF)].back().re,bindata->double_electron_corr_signless[corr_index][index_2electron_corr(k_general, time_GF)].back().im) ;			
				current_GF_err=0.0;
			}
			else
			{
				COMPUTE_AVERAGE_ERROR_SIGN(bindata->double_electron_corr[corr_index][index_2electron_corr(k_general, time_GF)],bindata->sign_time_displaced, current_GF_av,  current_GF_err, flag_sign_choice);
				complex current_GF_sign_av;
				current_GF_sign_av=current_GF_av/av_sign_time_displaced;
			}

			double_electron_corr[corr_index][index_2electron_corr(k_general, time_GF)].push_back(complex_template<float>(current_GF_sign_av.re,current_GF_sign_av.im ));
	
		}
	}
	});

	N_operations=20LL*N_irreg_corr*bindata->sign_time_displaced.size();
	number_parallel_threads_local=preferrable_number_threads_linalg(LAT_QMC_current->Nt, N_operations);
	parallel_for(LAT_QMC_current->Nt, number_parallel_threads_local, [&](int time_GF) {		

		for(int corr_index=0; corr_index<N_irreg_corr; corr_index++)
		{
			complex current_GF_av, current_GF_err;
			COMPUTE_AVERAGE_ERROR_SIGN(bindata->general_electron_corr[corr_index][ index_general_electron_corr(time_GF)],bindata->sign_time_displaced, current_GF_av,  current_GF_err, flag_sign_choice);

			complex current_GF_sign_av;
			current_GF_sign_av=current_GF_av/av_sign_time_displaced;
			
			general_electron_corr[corr_index][index_general_electron_corr(time_GF)].push_back(complex_template<float>(current_GF_sign_av.re,current_GF_sign_av.im ));
	
		}
	
	});

	N_operations=20LL*N_ED_corr*bindata->sign_time_displaced.size();
	number_parallel_threads_local=preferrable_number_threads_linalg(LAT_QMC_current->Nt, N_operations);
	parallel_for(LAT_QMC_current->Nt, number_parallel_threads_local, [&](int time_GF) {		
		for(int corr_index=0; corr_index<N_ED_corr; corr_index++)
		{
			complex current_GF_av, current_GF_err;
			COMPUTE_AVERAGE_ERROR_SIGN(bindata->ED_corr[corr_index][ index_ED_corr(time_GF)],bindata->sign_time_displaced, current_GF_av,  current_GF_err, flag_sign_choice);

			complex current_GF_sign_av;
			current_GF_sign_av=current_GF_av/av_sign_time_displaced;
			
			ED_corr[corr_index][index_ED_corr(time_GF)].push_back(complex_template<float>(current_GF_sign_av.re,current_GF_sign_av.im ));
	
		}
	});


	//EQUAL TIME OBSERVABLES
	N_operations=20LL*N_formfactors*bindata->sign_equal_time.size();
	number_parallel_threads_local=preferrable_number_threads_linalg(global_k_values_storage.N_k, N_operations);
	parallel_for(global_k_values_storage.N_k, number_parallel_threads_local, [&](int  k_general) {	
	
		for(int corr_index=0; corr_index<N_formfactors; corr_index++)
		{
			complex current_GF_av, current_GF_err;
			complex current_GF_sign_av;
			if(bindata->spatial_formfactors!=NULL)//initial bindata or not
			{
				if(flag_sign_choice==sign_processing::full)
					current_GF_sign_av=complex(bindata->formfactors[corr_index][index_formfactor(k_general)].back().re,bindata->formfactors[corr_index][index_formfactor(k_general)].back().im) ;			
				else if(flag_sign_choice==sign_processing::signless)
					current_GF_sign_av=complex(bindata->formfactors_signless[corr_index][index_formfactor(k_general)].back().re,bindata->formfactors_signless[corr_index][index_formfactor(k_general)].back().im) ;			
				current_GF_err=0.0;
			}
			else
			{
				COMPUTE_AVERAGE_ERROR_SIGN(bindata->formfactors[corr_index][index_formfactor(k_general)],bindata->sign_equal_time, current_GF_av,  current_GF_err, flag_sign_choice);
				current_GF_sign_av=current_GF_av/av_sign_eq_time;
			}
			formfactors[corr_index][index_formfactor(k_general)].push_back(complex_template<float>(current_GF_sign_av.re,current_GF_sign_av.im ));
	
		}
	});

	for(int part_index=0; part_index<N_particle_numbers; part_index++)
	{
		complex current_part_number_av, current_part_number_err;
		COMPUTE_AVERAGE_ERROR_SIGN(bindata-> particle_numbers[part_index],bindata->sign_equal_time, current_part_number_av,  current_part_number_err, flag_sign_choice);

		complex current_part_number_sign_av;
		current_part_number_sign_av=current_part_number_av/av_sign_eq_time;
			
		particle_numbers[part_index].push_back(complex_template<float>( current_part_number_sign_av.re, current_part_number_sign_av.im ));
	
	}

	//ED defined observables
	N_operations=20LL*bindata->sign_equal_time.size();
	number_parallel_threads_local=preferrable_number_threads_linalg(N_ED_equal_time_observables, N_operations);
	parallel_for(N_ED_equal_time_observables, number_parallel_threads_local, [&](int   obs_index) {	
	
		complex current_obs_av, current_obs_err;
		COMPUTE_AVERAGE_ERROR_SIGN(bindata->ED_equal_time_observables[obs_index],bindata->sign_equal_time, current_obs_av,  current_obs_err, flag_sign_choice);

		complex current_obs_sign_av;
		current_obs_sign_av=current_obs_av/av_sign_eq_time;
			
		ED_equal_time_observables[obs_index].push_back(complex_template<float>( current_obs_sign_av.re, current_obs_sign_av.im ));
	
	});


	sign_equal_time.push_back(av_sign_eq_time);
	sign_time_displaced.push_back(av_sign_time_displaced);
	return 1;
}

void qmc_observables::data_processing_output(char* filename_template, bool flag_final_processing, sign_processing flag_sign_choice)
{
	complex av_sign_eq_time(0.0,0.0), err_sign_eq_time(0.0,0.0);
	complex av_sign_time_displaced(0.0,0.0), err_sign_time_displaced(0.0,0.0);
	if(flag_sign_choice== sign_processing::full || flag_sign_choice== sign_processing::signless)
	{
		COMPUTE_AVERAGE_ERROR(sign_equal_time, av_sign_eq_time, err_sign_eq_time, flag_sign_choice);
		COMPUTE_AVERAGE_ERROR(sign_time_displaced, av_sign_time_displaced, err_sign_time_displaced, flag_sign_choice);
	}
	else
	{
		unsigned long int pos_count_eq=0, neg_count_eq=0;
		COUNT_POS_NEG(sign_equal_time, pos_count_eq, neg_count_eq);
		av_sign_eq_time= flag_sign_choice== sign_processing::only_positive ? (double) pos_count_eq/ (double)( pos_count_eq +  neg_count_eq) : (double) neg_count_eq/ (double)( pos_count_eq +  neg_count_eq) ;
		err_sign_eq_time=0.0;
		unsigned long int pos_count_time=0, neg_count_time=0;
		COUNT_POS_NEG(sign_time_displaced, pos_count_time, neg_count_time);
		av_sign_time_displaced= flag_sign_choice== sign_processing::only_positive ? (double) pos_count_time/ (double)( pos_count_time +  neg_count_time) : (double) neg_count_time/ (double)( pos_count_time +  neg_count_time) ;
		err_sign_time_displaced=0.0;
	}


if(_QMC_corr1)
{

	char filename[1024];
	sprintf(filename, "%s_1el.txt", filename_template);
	FILE* file_out=fopen_my(filename, "w");

	fprintf(file_out, "av_sign_eq_time:\nRE\t%.15le\t%.15le\nIM\t%.15le\t%.15le\n", 
		av_sign_eq_time.re, err_sign_eq_time.re,
		av_sign_eq_time.im, err_sign_eq_time.im);

	fprintf(file_out, "aav_sign_time_displaced:\nRE\t%.15le\t%.15le\nIM\t%.15le\t%.15le\n", 
		av_sign_time_displaced.re, err_sign_time_displaced.re,
		av_sign_time_displaced.im, err_sign_time_displaced.im);
	
	fflush(file_out);

	fprintf(file_out, "Single particle GF\n");

	for(int k1=0; k1<LAT_QMC_current->Plat_general->N1; k1++)
	for(int k2=0; k2<LAT_QMC_current->Plat_general->N2; k2++)
	{
		int true_index=check_if_in_k_values(&global_k_values_storage, k1,k2);
		if(true_index<0)
			continue;

		fprintf(file_out, "%d %d \n", k1, k2);
		fprintf(file_out, "#time\t spin0\t spin\t sublat0\t sublat\t GF_RE_av_err\t GF_IM_av_err\n");
		
		for(int spin0=0; spin0< 2; spin0++)
		for(int spin=0;  spin < 2; spin++)
		for(int sublat0=0; sublat0< LAT_QMC_current->Plat_general->number_repeated_orbitals; sublat0++)
		for(int sublat=0;  sublat < LAT_QMC_current->Plat_general->number_repeated_orbitals; sublat++)
		for(int time_GF=0; time_GF< LAT_QMC_current->Nt; time_GF++)
		{
				if(!_QMC_nondiag_corr1 && (spin!=spin0 || sublat!=sublat0))
					continue;
				
				complex current_GF_av, current_GF_err;
				COMPUTE_AVERAGE_ERROR_SIGN(single_electron_GF[index_single_electron_GF(true_index,  spin0, spin, sublat0, sublat, time_GF)],sign_time_displaced, current_GF_av,  current_GF_err, flag_sign_choice);

				complex current_GF_sign_av, current_GF_sign_err;
				if(flag_sign_choice== sign_processing::signless || flag_sign_choice== sign_processing::full)
				{
					current_GF_sign_av=current_GF_av/av_sign_time_displaced;
					if(!flag_final_processing)
					{
						current_GF_sign_err.re=sqrt( pow( current_GF_err.re/av_sign_time_displaced.re  ,2.0) + pow( current_GF_av.re*err_sign_time_displaced.re/(av_sign_time_displaced.re*av_sign_time_displaced.re)  ,2.0) );
						current_GF_sign_err.im=sqrt( pow( current_GF_err.im/av_sign_time_displaced.re  ,2.0) + pow( current_GF_av.im*err_sign_time_displaced.re/(av_sign_time_displaced.re*av_sign_time_displaced.re)  ,2.0) );
					}
					else
					{
						complex buffer;
						COMPUTE_AVERAGE_ERROR(single_electron_GF[index_single_electron_GF(true_index,  spin0, spin, sublat0, sublat, time_GF)], buffer,  current_GF_sign_err);				
					}
				}
				else
				{
					current_GF_sign_av=current_GF_av;
					current_GF_sign_err.re= current_GF_err.re;
					current_GF_sign_err.im= current_GF_err.im;
				}
				
				fprintf(file_out, "%d\t%d\t%d\t%d\t%d\t%.15le\t%.15le\t%.15le\t%.15le\n", time_GF, spin0, spin, sublat0, sublat, current_GF_sign_av.re,  current_GF_sign_err.re,  current_GF_sign_av.im,  current_GF_sign_err.im);
			
		}
	}
	fclose(file_out);
}
if(N_reg_corr!=0)
{
std::vector<complex_template<float>>** double_electron_corr_current;

switch (flag_sign_choice)
		{
    		case sign_processing::full:
        	{
				double_electron_corr_current= double_electron_corr;
				break;
			}
   			 case sign_processing::only_positive:
       		{
				double_electron_corr_current= double_electron_corr_only_positive;
				break;
			}
   			case sign_processing::only_negative:
      		{
				double_electron_corr_current= double_electron_corr_only_negative;
       		 	break;
			}
    		case sign_processing::signless:
       		{
				double_electron_corr_current= double_electron_corr_signless;
        		break;
			}
   			default:
       		{;
        		break;
			}
		}
	

for(int corr_index=0; corr_index<N_reg_corr; corr_index++)
{

	char filename[1024];
	sprintf(filename, "%s_2el_reg%d.txt", filename_template, corr_index);
	FILE* file_out=fopen_my(filename, "w");

	fprintf(file_out, "av_sign_eq_time:\nRE\t%.15le\t%.15le\nIM\t%.15le\t%.15le\n", 
		av_sign_eq_time.re, err_sign_eq_time.re,
		av_sign_eq_time.im, err_sign_eq_time.im);

	fprintf(file_out, "aav_sign_time_displaced:\nRE\t%.15le\t%.15le\nIM\t%.15le\t%.15le\n", 
		av_sign_time_displaced.re, err_sign_time_displaced.re,
		av_sign_time_displaced.im, err_sign_time_displaced.im);
	
	fflush(file_out);

	fprintf(file_out, "Regular 2-electron correlator\n");

	for(int k1=0; k1<LAT_QMC_current->Plat_general->N1; k1++)
	for(int k2=0; k2<LAT_QMC_current->Plat_general->N2; k2++)
	{
		int true_index=check_if_in_k_values(&global_k_values_storage, k1,k2);
		if(true_index<0)
			continue;
		fprintf(file_out, "%d %d \n", k1, k2);
		fprintf(file_out, "#time\t spin0\t spin\t sublat0\t sublat\t GF_RE_av_err\t GF_IM_av_err\n");
		
		int spin0=0;
		int spin=0; 
		int sublat0=0;
		int sublat=0;
		for(int time_GF=0; time_GF< LAT_QMC_current->Nt; time_GF++)
		{
			complex current_GF_av, current_GF_err;
			complex current_GF_sign_av, current_GF_sign_err;

			if(spatial_double_electron_corr!=NULL)
			{//this is an indication that it is initial bin data
				current_GF_sign_av=complex(double_electron_corr_current[corr_index][index_2electron_corr(true_index, time_GF)].back().re,double_electron_corr_current[corr_index][index_2electron_corr(true_index, time_GF)].back().im) ;
				current_GF_sign_err=0.0;				
			}
			else
			{
				COMPUTE_AVERAGE_ERROR_SIGN(double_electron_corr[corr_index][index_2electron_corr(true_index, time_GF)],sign_time_displaced, current_GF_av,  current_GF_err, flag_sign_choice);
				if(flag_sign_choice== sign_processing::signless || flag_sign_choice== sign_processing::full)
				{
					current_GF_sign_av=current_GF_av/av_sign_time_displaced;
					if(!flag_final_processing)
					{
						current_GF_sign_err.re=sqrt( pow( current_GF_err.re/av_sign_time_displaced.re  ,2.0) + pow( current_GF_av.re*err_sign_time_displaced.re/(av_sign_time_displaced.re*av_sign_time_displaced.re)  ,2.0) );
						current_GF_sign_err.im=sqrt( pow( current_GF_err.im/av_sign_time_displaced.re  ,2.0) + pow( current_GF_av.im*err_sign_time_displaced.re/(av_sign_time_displaced.re*av_sign_time_displaced.re)  ,2.0) );
					}
					else
					{
						complex buffer;
						COMPUTE_AVERAGE_ERROR(double_electron_corr[corr_index][index_2electron_corr(true_index, time_GF)], buffer, current_GF_sign_err);
					}
				}
				else
				{
					current_GF_sign_av=current_GF_av;
					current_GF_sign_err.re= current_GF_err.re;
					current_GF_sign_err.im= current_GF_err.im;
				}
			}
			fprintf(file_out, "%d\t%d\t%d\t%d\t%d\t%.15le\t%.15le\t%.15le\t%.15le\n", time_GF, spin0, spin, sublat0, sublat, current_GF_sign_av.re,  current_GF_sign_err.re,  current_GF_sign_av.im,  current_GF_sign_err.im);
		}
	}
	fclose(file_out);
}
}
if(N_irreg_corr!=0)
{
for(int corr_index=0; corr_index<N_irreg_corr; corr_index++)
{
	char filename[1024];
	sprintf(filename, "%s_2el_irreg%d.txt", filename_template, corr_index);
	FILE* file_out=fopen_my(filename, "w");

	fprintf(file_out, "av_sign_eq_time:\nRE\t%.15le\t%.15le\nIM\t%.15le\t%.15le\n", 
		av_sign_eq_time.re, err_sign_eq_time.re,
		av_sign_eq_time.im, err_sign_eq_time.im);

	fprintf(file_out, "aav_sign_time_displaced:\nRE\t%.15le\t%.15le\nIM\t%.15le\t%.15le\n", 
		av_sign_time_displaced.re, err_sign_time_displaced.re,
		av_sign_time_displaced.im, err_sign_time_displaced.im);
	
	fflush(file_out);

	fprintf(file_out, "Irregular 2-electron correlator\n");
	int k1=0;
	int k2=0;
	{

		fprintf(file_out, "%d %d \n", k1, k2);
		fprintf(file_out, "#time\t spin0\t spin\t sublat0\t sublat\t GF_RE_av_err\t GF_IM_av_err\n");
		
		int spin0=0;
		int spin=0; 
		int sublat0=0;
		int sublat=0;
		for(int time_GF=0; time_GF< LAT_QMC_current->Nt; time_GF++)
		{
			complex current_GF_av, current_GF_err;
			COMPUTE_AVERAGE_ERROR_SIGN(general_electron_corr[corr_index][index_general_electron_corr(time_GF)],sign_time_displaced, current_GF_av,  current_GF_err, flag_sign_choice);

			complex current_GF_sign_av, current_GF_sign_err;

			if(flag_sign_choice== sign_processing::signless || flag_sign_choice== sign_processing::full)
			{
				current_GF_sign_av=current_GF_av/av_sign_time_displaced;
				if(!flag_final_processing)
				{
					current_GF_sign_err.re=sqrt( pow( current_GF_err.re/av_sign_time_displaced.re  ,2.0) + pow( current_GF_av.re*err_sign_time_displaced.re/(av_sign_time_displaced.re*av_sign_time_displaced.re)  ,2.0) );
					current_GF_sign_err.im=sqrt( pow( current_GF_err.im/av_sign_time_displaced.re  ,2.0) + pow( current_GF_av.im*err_sign_time_displaced.re/(av_sign_time_displaced.re*av_sign_time_displaced.re)  ,2.0) );
				}
				else
				{
					complex buffer;
					COMPUTE_AVERAGE_ERROR(general_electron_corr[corr_index][index_general_electron_corr(time_GF)], buffer, current_GF_sign_err);
				}
			}
			else
			{
				current_GF_sign_av=current_GF_av;
				current_GF_sign_err.re=current_GF_err.re;
				current_GF_sign_err.im=current_GF_err.im;
			}
			fprintf(file_out, "%d\t%d\t%d\t%d\t%d\t%.15le\t%.15le\t%.15le\t%.15le\n", time_GF, spin0, spin, sublat0, sublat, current_GF_sign_av.re,  current_GF_sign_err.re,  current_GF_sign_av.im,  current_GF_sign_err.im);
		}
	}
	fclose(file_out);
}
}


if(N_ED_corr!=0)
{
for(int corr_index=0; corr_index<N_ED_corr; corr_index++)
{
	char filename[1024];
	sprintf(filename, "%s_ED_corr%d.txt", filename_template, corr_index);
	FILE* file_out=fopen_my(filename, "w");

	fprintf(file_out, "av_sign_eq_time:\nRE\t%.15le\t%.15le\nIM\t%.15le\t%.15le\n", 
		av_sign_eq_time.re, err_sign_eq_time.re,
		av_sign_eq_time.im, err_sign_eq_time.im);

	fprintf(file_out, "aav_sign_time_displaced:\nRE\t%.15le\t%.15le\nIM\t%.15le\t%.15le\n", 
		av_sign_time_displaced.re, err_sign_time_displaced.re,
		av_sign_time_displaced.im, err_sign_time_displaced.im);
	
	fflush(file_out);

	fprintf(file_out, "ED-defined corelator\n");
	int k1=0;
	int k2=0;
	{
		fprintf(file_out, "%d %d \n", k1, k2);
		fprintf(file_out, "#time\t spin0\t spin\t sublat0\t sublat\t GF_RE_av_err\t GF_IM_av_err\n");
		
		int spin0=0;
		int spin=0; 
		int sublat0=0;
		int sublat=0;
		for(int time_GF=0; time_GF< LAT_QMC_current->Nt; time_GF++)
		{
			
			complex current_GF_av, current_GF_err;
			COMPUTE_AVERAGE_ERROR_SIGN(ED_corr[corr_index][index_ED_corr(time_GF)],sign_time_displaced, current_GF_av,  current_GF_err, flag_sign_choice);

			complex current_GF_sign_av, current_GF_sign_err;
			if(flag_sign_choice== sign_processing::signless || flag_sign_choice== sign_processing::full)
			{
				current_GF_sign_av=current_GF_av/av_sign_time_displaced;
				if(!flag_final_processing)
				{
					current_GF_sign_err.re=sqrt( pow( current_GF_err.re/av_sign_time_displaced.re  ,2.0) + pow( current_GF_av.re*err_sign_time_displaced.re/(av_sign_time_displaced.re*av_sign_time_displaced.re)  ,2.0) );
					current_GF_sign_err.im=sqrt( pow( current_GF_err.im/av_sign_time_displaced.re  ,2.0) + pow( current_GF_av.im*err_sign_time_displaced.re/(av_sign_time_displaced.re*av_sign_time_displaced.re)  ,2.0) );
				}
				else
				{
					complex buffer;
					COMPUTE_AVERAGE_ERROR(ED_corr[corr_index][index_ED_corr(time_GF)], buffer, current_GF_sign_err);
				}
			}
			else
			{
				current_GF_sign_av=current_GF_av;
				current_GF_sign_err.re= current_GF_err.re;
				current_GF_sign_err.im= current_GF_err.im;
			}
		
			fprintf(file_out, "%d\t%d\t%d\t%d\t%d\t%.15le\t%.15le\t%.15le\t%.15le\n", time_GF, spin0, spin, sublat0, sublat, current_GF_sign_av.re,  current_GF_sign_err.re,  current_GF_sign_av.im,  current_GF_sign_err.im);
		}
	}
	fclose(file_out);
}
}




//EQUAL TIME OBSERVABLES
if(N_formfactors!=0)
{

std::vector<complex_template<float>>** formfactors_current;

switch (flag_sign_choice)
		{
    		case sign_processing::full:
        	{
				formfactors_current= formfactors;
				break;
			}
   			 case sign_processing::only_positive:
       		{
				formfactors_current=formfactors_only_positive;
				break;
			}
   			case sign_processing::only_negative:
      		{
				formfactors_current= formfactors_only_negative;
       		 	break;
			}
    		case sign_processing::signless:
       		{
				formfactors_current= formfactors_signless;
        		break;
			}
   			default:
       		{;
        		break;
			}
		}



for(int corr_index=0; corr_index<N_formfactors; corr_index++)
{

	char filename[1024];
	sprintf(filename, "%s_eq_time%d.txt", filename_template, corr_index);
	FILE* file_out=fopen_my(filename, "w");

	fprintf(file_out, "av_sign_eq_time:\nRE\t%.15le\t%.15le\nIM\t%.15le\t%.15le\n", 
		av_sign_eq_time.re, err_sign_eq_time.re,
		av_sign_eq_time.im, err_sign_eq_time.im);
	
	fflush(file_out);

	fprintf(file_out, "FormFactor\n");


	if(_QMC_obs_histograms && flag_sign_choice== sign_processing::full)
	    this->histogram_output(formfactors[corr_index],index_formfactor(global_k_values_storage.N_k-1)+1,filename,true);

	for(int k1=0; k1<LAT_QMC_current->Plat_general->N1; k1++)
	for(int k2=0; k2<LAT_QMC_current->Plat_general->N2; k2++)
	{
		int true_index=check_if_in_k_values(&global_k_values_storage, k1,k2);
		if(true_index>=0)
		{

			complex current_GF_av, current_GF_err;
			complex current_GF_sign_av, current_GF_sign_err;
			if(spatial_formfactors!=NULL)
			{//this is an indication that it is initial bin data
				current_GF_sign_av=complex(formfactors_current[corr_index][index_formfactor(true_index)].back().re,formfactors_current[corr_index][index_formfactor(true_index)].back().im) ;
				current_GF_sign_err=0.0;				
			}
			else
			{
				COMPUTE_AVERAGE_ERROR_SIGN(formfactors[corr_index][index_formfactor(true_index)],sign_equal_time, current_GF_av,  current_GF_err, flag_sign_choice);


				if(flag_sign_choice== sign_processing::signless || flag_sign_choice== sign_processing::full)
				{
					current_GF_sign_av=current_GF_av/av_sign_eq_time;
					if(!flag_final_processing)
					{
						current_GF_sign_err.re=sqrt( pow( current_GF_err.re/av_sign_eq_time.re  ,2.0) + pow( current_GF_av.re* err_sign_eq_time.re/(av_sign_eq_time.re*av_sign_eq_time.re)  ,2.0) );
						current_GF_sign_err.im=sqrt( pow( current_GF_err.im/av_sign_eq_time.re  ,2.0) + pow( current_GF_av.im* err_sign_eq_time.re/(av_sign_eq_time.re*av_sign_eq_time.re)  ,2.0) );
					}
					else
					{
						complex buffer;
						COMPUTE_AVERAGE_ERROR(formfactors[corr_index][index_formfactor(true_index)],buffer, current_GF_sign_err);
					}
				}
				else
				{
					current_GF_sign_av=current_GF_av;
					current_GF_sign_err.re=current_GF_err.re;
					current_GF_sign_err.im= current_GF_err.im;
				}
			}
			fprintf(file_out, "%d\t%d\t%.15le\t%.15le\t%.15le\t%.15le\n", k1,k2, current_GF_sign_av.re,  current_GF_sign_err.re,  current_GF_sign_av.im,  current_GF_sign_err.im);
		}
		else
		{
			fprintf(file_out, "%d\t%d\t%.15le\t%.15le\t%.15le\t%.15le\n", k1,k2,0.0,0.0,0.0,0.0);
		}
	}
	fclose(file_out);
}
}

//average particle number is printed in any case

{
	char filename[1024];
	sprintf(filename, "%s_part_numbers.txt", filename_template);
	FILE* file_out=fopen_my(filename, "w");

	fprintf(file_out, "av_sign_eq_time:\nRE\t%.15le\t%.15le\nIM\t%.15le\t%.15le\n", 
		av_sign_eq_time.re, err_sign_eq_time.re,
		av_sign_eq_time.im, err_sign_eq_time.im);
	
	fflush(file_out);

	fprintf(file_out, "Paticle numbers:\n#sublattice\t spin\t particle_number_re\t particle_number_re_err \t particle_number_im \t particle_number_im_err\n");

	if(_QMC_obs_histograms && flag_sign_choice== sign_processing::full)
	    this->histogram_output(particle_numbers, 2*LAT_QMC_current->Plat_general->number_repeated_orbitals,filename,true);


	for(int spin=0; spin<=1; spin++)
	for(int sublat_index=0; sublat_index<LAT_QMC_current->Plat_general->number_repeated_orbitals; sublat_index++)
	{
		int part_index=index_particle_number(sublat_index, spin);
		{
			complex current_particle_number_av, current_particle_number_err;
			COMPUTE_AVERAGE_ERROR_SIGN(particle_numbers[part_index],sign_equal_time, current_particle_number_av,  current_particle_number_err, flag_sign_choice);

			complex current_particle_number_sign_av, current_particle_number_sign_err;
			if(flag_sign_choice== sign_processing::signless || flag_sign_choice== sign_processing::full)
			{
				current_particle_number_sign_av=current_particle_number_av/av_sign_eq_time;
				if(!flag_final_processing)
				{
					current_particle_number_sign_err.re=sqrt( pow( current_particle_number_err.re/av_sign_eq_time.re  ,2.0) + pow( current_particle_number_av.re* err_sign_eq_time.re/(av_sign_eq_time.re*av_sign_eq_time.re)  ,2.0) );
					current_particle_number_sign_err.im=sqrt( pow( current_particle_number_err.im/av_sign_eq_time.re  ,2.0) + pow( current_particle_number_av.im* err_sign_eq_time.re/(av_sign_eq_time.re*av_sign_eq_time.re)  ,2.0) );
				}
				else
				{
					complex buffer;
					COMPUTE_AVERAGE_ERROR(particle_numbers[part_index], buffer,  current_particle_number_sign_err);
				}
			}
			else
			{
				current_particle_number_sign_av=current_particle_number_av;
				current_particle_number_sign_err.re=current_particle_number_err.re;
				current_particle_number_sign_err.im= current_particle_number_err.im;
			}
			fprintf(file_out, "%d\t%d\t%.15le\t%.15le\t%.15le\t%.15le\n", sublat_index, spin, current_particle_number_sign_av.re,  current_particle_number_sign_err.re,  current_particle_number_sign_av.im,  current_particle_number_sign_err.im);
		}
	}
	//separate processing for total prticle number
		int part_index=N_particle_numbers-1;
		{
			complex current_particle_number_av, current_particle_number_err;
			COMPUTE_AVERAGE_ERROR_SIGN(particle_numbers[part_index],sign_equal_time, current_particle_number_av,  current_particle_number_err, flag_sign_choice);

			complex current_particle_number_sign_av, current_particle_number_sign_err;
			if(flag_sign_choice== sign_processing::signless || flag_sign_choice== sign_processing::full)
			{
				current_particle_number_sign_av=current_particle_number_av/av_sign_eq_time;
				if(!flag_final_processing)
				{
					current_particle_number_sign_err.re=sqrt( pow( current_particle_number_err.re/av_sign_eq_time.re  ,2.0) + pow( current_particle_number_av.re* err_sign_eq_time.re/(av_sign_eq_time.re*av_sign_eq_time.re)  ,2.0) );
					current_particle_number_sign_err.im=sqrt( pow( current_particle_number_err.im/av_sign_eq_time.re  ,2.0) + pow( current_particle_number_av.im* err_sign_eq_time.re/(av_sign_eq_time.re*av_sign_eq_time.re)  ,2.0) );
				}
				else
				{
					complex buffer;
					COMPUTE_AVERAGE_ERROR(particle_numbers[part_index],buffer, current_particle_number_sign_err);
				}
			}
			else
			{
				current_particle_number_sign_av=current_particle_number_av;
				current_particle_number_sign_err.re=current_particle_number_err.re;
				current_particle_number_sign_err.im= current_particle_number_err.im;
			}
			fprintf(file_out, "total_particle_number:\t%.15le\t%.15le\t%.15le\t%.15le\n", current_particle_number_sign_av.re,  current_particle_number_sign_err.re,  current_particle_number_sign_av.im,  current_particle_number_sign_err.im);
		}
	fclose(file_out);
}

if(N_ED_equal_time_observables>0)
{
	char filename[1024];
	sprintf(filename, "%s_ED_equal_time_obs.txt", filename_template);
	FILE* file_out=fopen_my(filename, "w");

	fprintf(file_out, "av_sign_eq_time:\nRE\t%.15le\t%.15le\nIM\t%.15le\t%.15le\n", 
		av_sign_eq_time.re, err_sign_eq_time.re,
		av_sign_eq_time.im, err_sign_eq_time.im);
	
	fflush(file_out);

	fprintf(file_out, "ED defined equal time observables\n#index\t obs_re\tobs_re_err \t obs_im \t obs_im_err\t caption \n");

	if(_QMC_obs_histograms && flag_sign_choice== sign_processing::full)
	    this->histogram_output(ED_equal_time_observables, N_ED_equal_time_observables,filename,true);

	for(int obs_index=0; obs_index<N_ED_equal_time_observables; obs_index++)
	{
		{
			complex current_obs_av, current_obs_err;
			COMPUTE_AVERAGE_ERROR_SIGN(ED_equal_time_observables[obs_index],sign_equal_time, current_obs_av,  current_obs_err, flag_sign_choice);

			complex current_obs_sign_av, current_obs_sign_err;
			if(flag_sign_choice== sign_processing::signless || flag_sign_choice== sign_processing::full)
			{
				current_obs_sign_av=current_obs_av/av_sign_eq_time;
				if(!flag_final_processing)
				{
					current_obs_sign_err.re=sqrt( pow( current_obs_err.re/av_sign_eq_time.re  ,2.0) + pow( current_obs_av.re* err_sign_eq_time.re/(av_sign_eq_time.re*av_sign_eq_time.re)  ,2.0) );
					current_obs_sign_err.im=sqrt( pow( current_obs_err.im/av_sign_eq_time.re  ,2.0) + pow( current_obs_av.im* err_sign_eq_time.re/(av_sign_eq_time.re*av_sign_eq_time.re)  ,2.0) );
				}
				else
				{
					complex buffer;
					COMPUTE_AVERAGE_ERROR(ED_equal_time_observables[obs_index],buffer, current_obs_sign_err);
				}
			}
			else
			{
				current_obs_sign_av=current_obs_av;
				current_obs_sign_err.re=current_obs_err.re;
				current_obs_sign_err.im=current_obs_err.im;
			}
			fprintf(file_out, "%d\t%.15le\t%.15le\t%.15le\t%.15le\t %s\n", ED_equal_time_observables_indexes[obs_index], current_obs_sign_av.re,  current_obs_sign_err.re,  current_obs_sign_av.im,  current_obs_sign_err.im, ED_operators_observables.ED_operators_captions[ED_equal_time_observables_indexes[obs_index]]);
		}
	}
	fclose(file_out);
}

//and average sign is printed in any case
{
	char filename[1024];
	sprintf(filename, "%s_av_sign.txt", filename_template);
	FILE* file_out=fopen_my(filename, "w");

	fprintf(file_out, "av_sign_eq_time:\nRE\t%.15le\t%.15le\nIM\t%.15le\t%.15le\n", 
		av_sign_eq_time.re, err_sign_eq_time.re,
		av_sign_eq_time.im, err_sign_eq_time.im);
	
	fflush(file_out);
	fclose(file_out);
}


}


void qmc_observables::histogram_output(std::vector<complex_template<float>>* array_observables, int number_observables, char* filename_template, bool equal_or_displaced)
{
	char filename[1024];
	sprintf(filename, "%s_hist", filename_template);
	FILE* file_out=fopen_my(filename, "w");

	fprintf(file_out, "sign_re\t sign_im\t observable1_re\t observable1_im\t ..(other observables)...\n");
	for(int hist_count=0; hist_count<(equal_or_displaced ? sign_equal_time.size() : sign_time_displaced.size()); hist_count++) 
	{
	    complex sign_current=(equal_or_displaced ? sign_equal_time[hist_count] : sign_time_displaced[hist_count]);
	    fprintf(file_out, "\n %.15le\t %.15le\t", sign_current.re, sign_current.im);
	    for(int obs_index=0; obs_index<number_observables; obs_index++)
	    {
		fprintf(file_out, "%.15le\t %.15le\t", array_observables[obs_index][hist_count].re,  array_observables[obs_index][hist_count].im);
	    }
	    fflush(file_out);
	}
	fclose(file_out);
}


#ifdef   __HDF5_USAGE
void qmc_observables::data_processing_output_hdf5(H5::H5File* file_output,std::vector<H5::Group>* groups_output,  bool flag_final_processing, sign_processing flag_sign_choice)
{
	complex av_sign_eq_time(0.0,0.0), err_sign_eq_time(0.0,0.0);
	complex av_sign_time_displaced(0.0,0.0), err_sign_time_displaced(0.0,0.0);
	if(flag_sign_choice== sign_processing::full || flag_sign_choice== sign_processing::signless)
	{
		COMPUTE_AVERAGE_ERROR(sign_equal_time, av_sign_eq_time, err_sign_eq_time, flag_sign_choice);
		COMPUTE_AVERAGE_ERROR(sign_time_displaced, av_sign_time_displaced, err_sign_time_displaced, flag_sign_choice);
	}
	else
	{
		unsigned long int pos_count_eq=0, neg_count_eq=0;
		COUNT_POS_NEG(sign_equal_time, pos_count_eq, neg_count_eq);
		av_sign_eq_time= flag_sign_choice== sign_processing::only_positive ? (double) pos_count_eq/ (double)( pos_count_eq +  neg_count_eq) : (double) neg_count_eq/ (double)( pos_count_eq +  neg_count_eq) ;
		err_sign_eq_time=0.0;
		unsigned long int pos_count_time=0, neg_count_time=0;
		COUNT_POS_NEG(sign_time_displaced, pos_count_time, neg_count_time);
		av_sign_time_displaced= flag_sign_choice== sign_processing::only_positive ? (double) pos_count_time/ (double)( pos_count_time +  neg_count_time) : (double) neg_count_time/ (double)( pos_count_time +  neg_count_time) ;
		err_sign_time_displaced=0.0;
	}

if(_QMC_corr1)
{

	H5::Group group_to_write=groups_output[static_cast<size_t>(observables_types::SP_GF)][0];

	double sign_td[4] = {    av_sign_time_displaced.re,    err_sign_time_displaced.re,    av_sign_time_displaced.im,    err_sign_time_displaced.im	};

	hsize_t d1[1] = {4};
	H5::DataSpace sp1(1, d1);//one dimensional aray of the size 4

	H5::DataSet ds_sign =
    group_to_write.createDataSet("av_sign_time_displaced", H5::PredType::NATIVE_DOUBLE, sp1);

	ds_sign.write(sign_td, H5::PredType::NATIVE_DOUBLE);

	/*
	for(int k1=0; k1<LAT_QMC_current->Plat_general->N1; k1++)
	for(int k2=0; k2<LAT_QMC_current->Plat_general->N2; k2++)
	{
		int true_index=check_if_in_k_values(&global_k_values_storage, k1,k2);
		if(true_index<0)
			continue;

    	std::string gname = "K1_" + std::to_string(k1) + "_K2_" + std::to_string(k2);
    	H5::Group kg = group_to_write.createGroup(gname);
		

		int Nt   = LAT_QMC_current->Nt;
		int Norb = LAT_QMC_current->Plat_general->number_repeated_orbitals;

		hsize_t dims[6] = { (hsize_t)Nt, 2, 2, (hsize_t)Norb, (hsize_t)Norb, 4 };
		H5::DataSpace gf_space(6, dims);

		std::vector<double> buffer(Nt * 2 * 2 * Norb * Norb * 4);

		auto idx = [&](int t,int s0,int s,int o0,int o,int c){
    		return (((((t*2+s0)*2+s)*Norb+o0)*Norb+o)*4+c);
		};


		for(int spin0=0; spin0< 2; spin0++)
		for(int spin=0;  spin < 2; spin++)
		for(int sublat0=0; sublat0< LAT_QMC_current->Plat_general->number_repeated_orbitals; sublat0++)
		for(int sublat=0;  sublat < LAT_QMC_current->Plat_general->number_repeated_orbitals; sublat++)
		for(int time_GF=0; time_GF< LAT_QMC_current->Nt; time_GF++)
		{
			
				complex current_GF_av, current_GF_err;
				COMPUTE_AVERAGE_ERROR_SIGN(single_electron_GF[index_single_electron_GF(true_index,  spin0, spin, sublat0, sublat, time_GF)],sign_time_displaced, current_GF_av,  current_GF_err, flag_sign_choice);

				complex current_GF_sign_av, current_GF_sign_err;
				if(flag_sign_choice== sign_processing::signless || flag_sign_choice== sign_processing::full)
				{
					current_GF_sign_av=current_GF_av/av_sign_time_displaced;
					current_GF_sign_err.re=sqrt( pow( current_GF_err.re/av_sign_time_displaced.re  ,2.0) + pow( current_GF_av.re*err_sign_time_displaced.re/(av_sign_time_displaced.re*av_sign_time_displaced.re)  ,2.0) );
					current_GF_sign_err.im=sqrt( pow( current_GF_err.im/av_sign_time_displaced.re  ,2.0) + pow( current_GF_av.im*err_sign_time_displaced.re/(av_sign_time_displaced.re*av_sign_time_displaced.re)  ,2.0) );
				}
				else
				{
					current_GF_sign_av=current_GF_av;
					current_GF_sign_err.re= current_GF_err.re;
					current_GF_sign_err.im= current_GF_err.im;
				}

				buffer[idx(time_GF,spin0,spin,sublat0,sublat,0)] =   current_GF_sign_av.re;
       			 buffer[idx(time_GF,spin0,spin,sublat0,sublat,1)] =  current_GF_sign_err.re;
       			 buffer[idx(time_GF,spin0,spin,sublat0,sublat,2)] = current_GF_sign_av.im;
       			 buffer[idx(time_GF,spin0,spin,sublat0,sublat,3)] = current_GF_sign_err.im;
				

			
		}

		H5::DataSet ds = kg.createDataSet("GF_DATA", H5::PredType::NATIVE_DOUBLE, gf_space);
    	ds.write(buffer.data(), H5::PredType::NATIVE_DOUBLE);
	}
		*/

}	
	
	
	;

}
#endif

#endif
