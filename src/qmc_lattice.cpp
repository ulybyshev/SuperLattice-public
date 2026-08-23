#include "QMC/qmc_lattice.h"

int _flag_exp_H=1;

int   _number_schur_limit=6;

double _tolerance_zero_potential=1.0e-10;

double _one_third=0.3333333333333333333;
double _two_thirds=0.6666666666666666666;


template class fermionic_determinant<complex, complex>;
template class fermionic_determinant<double, double>;

template class qmc_lattice<complex, complex>;
template class qmc_lattice<double, double>;



unsigned long generate_unique_seed() {
    char hostname[1024];
    gethostname(hostname, sizeof(hostname));
    hostname[1023] = '\0';
    
    std::string node_info = std::string(hostname) + std::to_string(getpid());
    
    std::hash<std::string> hasher;
    return hasher(node_info) ^ static_cast<unsigned long>(std::time(nullptr));
}



template <typename cont_field_type1, typename cont_field_type2>
qmc_lattice<cont_field_type1, cont_field_type2>::qmc_lattice(general_lattice* Plat_in, qmc_potentials_squares* pot_d, qmc_potentials_squares* pot_c1,qmc_potentials_matrix* pot_c2, double beta_input, int Nt_input)
{
	log_file=fopen_my("qmc_lattice_log.txt", "w");

	Plat_general=Plat_in;
	Nt=Nt_input;
	delta_time=beta_input/(double)Nt;

	mtrand=gsl_rng_alloc(gsl_rng_mt19937);
	long int seed_used;
#ifdef __TESTMODE
	seed_used=36578;
#else
	seed_used=generate_unique_seed();

#endif
	gsl_rng_set(mtrand,seed_used );

	fprintf(log_file, "random number generator initialized with seed %d\n", seed_used); fflush(log_file);
	Plat_general->fill_hamiltonian();
	Plat_general->diagonalize_hamiltonian ();

	//spin structure of fermionic determinant(s)
	if constexpr ( std::is_same<cont_field_type1, complex>::value || std::is_same<cont_field_type2, complex>::value )
	{
		if(Plat_general->is_spin_separated()  && pot_d->res_spin_str!=spin_structure::single_det_no_symm
			&& pot_c1->res_spin_str!=spin_structure::single_det_no_symm 
			&& pot_c2->res_spin_str!=spin_structure::single_det_no_symm )
		{
			number_of_det=2;
			flag_spin_symmetry=spin_structure::double_non_symm_det;
			goto ready_to_proceed;
		}
		else
		{
			number_of_det=1;
			flag_spin_symmetry=spin_structure::single_det_no_symm;
			goto ready_to_proceed;	
		}
	}
	else
	{
		if(!Plat_general->is_spin_separated()  ||  pot_d->res_spin_str==spin_structure::single_det_no_symm 
			|| pot_c1->res_spin_str==spin_structure::single_det_no_symm 
			|| pot_c2->res_spin_str==spin_structure::single_det_no_symm)
		{
			number_of_det=1;
			flag_spin_symmetry=spin_structure::single_det_no_symm;
			goto ready_to_proceed;	
		}
		else
		{
			//spin symmetry detection in tight binding Hamiltonian
			spin_structure  tb_spin_symmetry;
			bool is_ord_tb_symm=Plat_general->spin_symmetry_detection(false);
			bool is_conj_tb_symm=Plat_general->spin_symmetry_detection(true);
			if(is_ord_tb_symm  || is_conj_tb_symm)
			{
				if(is_ord_tb_symm)
					tb_spin_symmetry=spin_structure::single_det_up_det_down;
				else
					tb_spin_symmetry=spin_structure::single_det_up_det_down_conj;
			}
			else
				tb_spin_symmetry=spin_structure::double_non_symm_det;

			if(tb_spin_symmetry==spin_structure::double_non_symm_det  ||  pot_d->res_spin_str==spin_structure::double_non_symm_det 
			|| pot_c1->res_spin_str==spin_structure::double_non_symm_det 
			|| pot_c2->res_spin_str==spin_structure::double_non_symm_det)
			{
				number_of_det=2;
				flag_spin_symmetry=spin_structure::double_non_symm_det;
				goto ready_to_proceed;
			}
			else if(tb_spin_symmetry==spin_structure::single_det_up_det_down  &&  pot_d->res_spin_str==spin_structure::single_det_up_det_down 
			&& pot_c1->res_spin_str==spin_structure::single_det_up_det_down 
			&& pot_c2->res_spin_str==spin_structure::single_det_up_det_down)
			{
				number_of_det=1;
				flag_spin_symmetry=spin_structure::single_det_up_det_down;
				goto ready_to_proceed;				
			}
			else
			{
				number_of_det=1;
				flag_spin_symmetry=spin_structure::single_det_up_det_down_conj;
				goto ready_to_proceed;				
			}
	
		}
	}


ready_to_proceed:
	
	fprintf(log_file, "number of determinants=%d\n", number_of_det); fflush(log_file);
	print_spin_structure(log_file, flag_spin_symmetry);fflush(log_file);


	//size of the datastructures in fermionic determinant(s)
	if(flag_spin_symmetry==spin_structure::single_det_no_symm)
		spatial_size=2*(Plat_general->total_number_orbitals-Plat_general->number_vacancies);
	else if(flag_spin_symmetry==spin_structure::double_non_symm_det || flag_spin_symmetry==spin_structure::single_det_up_det_down || flag_spin_symmetry==spin_structure::single_det_up_det_down_conj)
		spatial_size=Plat_general->total_number_orbitals-Plat_general->number_vacancies;
	else
	{
		spatial_size=0;
		fprintf(log_file, "Error in number of determinants\n");fflush(log_file);			
	}
	
	fprintf(log_file, "spatial_size=%d\n", spatial_size); fflush(log_file);
	
	//memory allocation for auxiliary fields
	discrete_field=new int* [Nt];
	discrete_field_new=new int* [Nt];
	//definition of the number of fields
	N_discrete_fields=0;
	if(pot_d->flag_init)
	{
		for(int count_eval=0; count_eval<(pot_d->flag_init? pot_d->N_nonzero_potential_eigenvalues : 0);count_eval++)
		{
			if(pot_d->N_RE_nonzero_eigenvector_elements[count_eval]>0)
				N_discrete_fields++;
			if(pot_d->N_IM_nonzero_eigenvector_elements[count_eval]>0)
				N_discrete_fields++;
		}
	}	
	for(int count_t=0; count_t<Nt;count_t++)
	{
		discrete_field[count_t]=new int[N_discrete_fields];
		discrete_field_new[count_t]=new int[N_discrete_fields];
	}
	discrete_field_factor=new complex[N_discrete_fields];
	discrete_eigenvalue_index=new int[N_discrete_fields];
	discrete_RE_or_IM=new bool[N_discrete_fields];

	cont1_field=new cont_field_type1* [Nt];
	cont1_field_new=new cont_field_type1* [Nt];
	//definition of the number of fields
	N_cont1_fields=0;
	if(pot_c1->flag_init)
	{
		for(int count_eval=0; count_eval<(pot_c1->flag_init? pot_c1->N_nonzero_potential_eigenvalues : 0); count_eval++)
		{
			if(pot_c1->N_RE_nonzero_eigenvector_elements[count_eval]>0)
				N_cont1_fields++;
			if(pot_c1->N_IM_nonzero_eigenvector_elements[count_eval]>0)
				N_cont1_fields++;
		}
	}	
	for(int count_t=0; count_t<Nt;count_t++)
	{
		cont1_field[count_t]=new cont_field_type1[N_cont1_fields];
		cont1_field_new[count_t]=new cont_field_type1[N_cont1_fields];
	}
	cont1_field_factor=new complex[N_cont1_fields];
	cont1_eigenvalue_index=new int[N_cont1_fields];
	cont1_RE_or_IM=new bool[N_cont1_fields];

	cont2_field=new cont_field_type2* [Nt];
	cont2_field_new=new cont_field_type2* [Nt];
	if(pot_c2->flag_init)
	{
		N_cont2_fields=2*pot_c2->potentials_matrix.size;
		if(pot_c2->flag_real)
		{
			N_cont2_fields/=2;
		}
		if(pot_c2->flag_plus_minus==1 || pot_c2->flag_plus_minus==-1)
		{
			N_cont2_fields/=2;
		}
	}
	else
		N_cont2_fields=0;
	for(int count_t=0; count_t<Nt;count_t++)
	{
		cont2_field[count_t]=new cont_field_type2[N_cont2_fields];
		cont2_field_new[count_t]=new cont_field_type2[N_cont2_fields];
	}
	cont2_field_factor=new complex[N_cont2_fields];
	cont2_operator_index=new int[N_cont2_fields];
	cont2_RE_or_IM=new bool[N_cont2_fields];
	for(int count_field=0; count_field<N_cont2_fields; count_field++)
	{
		cont2_operator_index[count_field]=-1;
		cont2_field_factor[count_field]=0.0;
	}
	N_cont2_operators=pot_c2->potentials_matrix.size;
	cont2_fieldRE_index=new int [pot_c2->potentials_matrix.size];
	for(int count_operator=0; count_operator<pot_c2->potentials_matrix.size;count_operator++)
	{
		cont2_fieldRE_index[count_operator]=-1;
	}


	if(N_discrete_fields==0 && N_cont1_fields==0 && N_cont2_fields==0)
	{
		fprintf(log_file, "WARNING: no auxiliary fields can be created\n"); fflush(log_file);
	}

	fprintf(log_file, "Arrays for auxiliary fields ready: N_discrete_fields=%d && N_cont1_fields=%d && N_cont2_fields=%d\n", 
		N_discrete_fields, N_cont1_fields, N_cont2_fields); fflush(log_file);

	//initialization of data structures for the bosonic part of the action
	gamma_d[0]=1.0-sqrt(6.0)/3.0; // -2
	gamma_d[1]=1.0+sqrt(6.0)/3.0; // -1
	gamma_d[2]=1.0+sqrt(6.0)/3.0; // 1
	gamma_d[3]=1.0-sqrt(6.0)/3.0; // 2

	for(int count_d=0; count_d<4; count_d++)
		ln_gamma_d[count_d]=log(gamma_d[count_d]);

	ksi_d[0]=-sqrt(2.0*(3.0+sqrt(6.0)));
	ksi_d[1]=-sqrt(2.0*(3.0-sqrt(6.0)));
	ksi_d[2]=sqrt(2.0*(3.0-sqrt(6.0)));
	ksi_d[3]=sqrt(2.0*(3.0+sqrt(6.0)));

	complex im1(0.0,1.0);
	if(N_discrete_fields!=0 && pot_d->flag_init)
	{
		int count_field=0;
		for(int count_eval=0; count_eval<pot_d->N_nonzero_potential_eigenvalues; count_eval++)
		{
			if(pot_d->N_RE_nonzero_eigenvector_elements[count_eval]>0)
			{
				discrete_eigenvalue_index[count_field]=count_eval;
				discrete_RE_or_IM[count_field]=true;
				discrete_field_factor[count_field]=0.0;
				for(int count_evec=0; count_evec<pot_d->N_RE_nonzero_eigenvector_elements[count_eval];count_evec++)
				{
					discrete_field_factor[count_field]=discrete_field_factor[count_field] 
							+ im1*sqrt_c(pot_d->nonzero_potential_eigenvalues[count_eval]*delta_time*0.5)*pot_d->RE_nonzero_eigenvector_elements[count_eval][count_evec]
								*pot_d->all_operators[pot_d->true_index_RE_eigenvector_element[count_eval][count_evec]].b;
				}
				count_field++;
			}
			if(pot_d->N_IM_nonzero_eigenvector_elements[count_eval]>0)
			{
				discrete_eigenvalue_index[count_field]=count_eval;
				discrete_RE_or_IM[count_field]=false;
				discrete_field_factor[count_field]=0.0;
				for(int count_evec=0; count_evec<pot_d->N_IM_nonzero_eigenvector_elements[count_eval];count_evec++)
				{
					discrete_field_factor[count_field]=discrete_field_factor[count_field] 
							+ im1*sqrt_c(pot_d->nonzero_potential_eigenvalues[count_eval]*delta_time*0.5)*pot_d->IM_nonzero_eigenvector_elements[count_eval][count_evec]
								*pot_d->all_operators[pot_d->true_index_IM_eigenvector_element[count_eval][count_evec]].b;
				}
				count_field++;
			}
		}
	}

	if(N_cont1_fields!=0)
	{
		int count_field=0;
		for(int count_eval=0; count_eval<pot_c1->N_nonzero_potential_eigenvalues; count_eval++)
		{
			if(pot_c1->N_RE_nonzero_eigenvector_elements[count_eval]>0)
			{
				cont1_eigenvalue_index[count_field]=count_eval;
				cont1_RE_or_IM[count_field]=true;
				cont1_field_factor[count_field]=0.0;
				for(int count_evec=0; count_evec<pot_c1->N_RE_nonzero_eigenvector_elements[count_eval];count_evec++)
				{
					cont1_field_factor[count_field]=cont1_field_factor[count_field] 
							+ im1*sqrt_c(pot_c1->nonzero_potential_eigenvalues[count_eval]*delta_time)*pot_c1->RE_nonzero_eigenvector_elements[count_eval][count_evec]
								*pot_c1->all_operators[pot_c1->true_index_RE_eigenvector_element[count_eval][count_evec]].b;
				}
				count_field++;
			}
			if(pot_c1->N_IM_nonzero_eigenvector_elements[count_eval]>0)
			{
				cont1_eigenvalue_index[count_field]=count_eval;
				cont1_RE_or_IM[count_field]=false;
				cont1_field_factor[count_field]=0.0;
				for(int count_evec=0; count_evec<pot_c1->N_IM_nonzero_eigenvector_elements[count_eval];count_evec++)
				{
					cont1_field_factor[count_field]=cont1_field_factor[count_field] 
							+ im1*sqrt_c(pot_c1->nonzero_potential_eigenvalues[count_eval]*delta_time)*pot_c1->IM_nonzero_eigenvector_elements[count_eval][count_evec]
								*pot_c1->all_operators[pot_c1->true_index_IM_eigenvector_element[count_eval][count_evec]].b;
				}
				count_field++;
			}
		}
	}

	if(N_cont2_fields!=0)
	{	
		if(pot_c2->flag_plus_minus==1 || pot_c2->flag_plus_minus==-1)
		{
			bosonic_action_matrix.format(pot_c2->potentials_matrix.size/2);
		}
		else
		{
			bosonic_action_matrix.format(pot_c2->potentials_matrix.size);
		}
		double sign_matrix=0.0;
		complex factor_shift=0.0;
		if( !( pot_c2->flag_all_positive==1 || pot_c2->flag_all_positive==-1) )
		{
			fprintf(log_file, "WARNING: Different sign of eigenvalues of potentials matrix\n");fflush(log_file);
			sign_matrix=1.0;
			factor_shift=im1;
		}
		else
		{
			sign_matrix=pot_c2->flag_all_positive==1 ?  1.0 : -1.0;
			factor_shift=pot_c2->flag_all_positive==1 ?  im1 : 1.0;
		}
		

		{
			if(pot_c2->flag_real && N_cont2_fields!=bosonic_action_matrix.size)
			{
				fprintf(log_file, "ERROR: wrong indexing of matrix-coupled continous auxiliary field\n");fflush(log_file);
			}
			for(int count_field=0; count_field<N_cont2_fields; count_field++)
			{
				if(pot_c2->flag_real)
				{//there are no minus fields
					if(pot_c2->flag_plus_minus==1 || pot_c2->flag_plus_minus==-1)
					{
						cont2_operator_index[count_field]=count_field;
						cont2_fieldRE_index[cont2_operator_index[count_field]]=count_field;
						cont2_fieldRE_index[cont2_operator_index[count_field]+pot_c2->potentials_matrix.size/2]=count_field;
						cont2_RE_or_IM[count_field]=true;
						cont2_field_factor[count_field]=factor_shift* (pot_c2->all_operators[cont2_operator_index[count_field]].b    
							+(pot_c2->flag_plus_minus==1 ?  pot_c2->all_operators[cont2_operator_index[count_field]+pot_c2->potentials_matrix.size/2].b :  -pot_c2->all_operators[cont2_operator_index[count_field]+pot_c2->potentials_matrix.size/2].b ) );
					}
					else
					{
						cont2_operator_index[count_field]=count_field;
						cont2_fieldRE_index[cont2_operator_index[count_field]]=count_field;
						cont2_RE_or_IM[count_field]=true;
						cont2_field_factor[count_field]=factor_shift* pot_c2->all_operators[cont2_operator_index[count_field]].b;
					}
				}
				else 
				{//there are minus fields
					if(count_field<N_cont2_fields/2)
					{//plus fields
						if(pot_c2->flag_plus_minus==1 || pot_c2->flag_plus_minus==-1)
						{
							cont2_operator_index[count_field]=count_field;
							cont2_RE_or_IM[count_field]=true;
							cont2_fieldRE_index[cont2_operator_index[count_field]]=count_field;
							cont2_fieldRE_index[cont2_operator_index[count_field]+pot_c2->potentials_matrix.size/2]=count_field;
							cont2_field_factor[count_field]=factor_shift* (pot_c2->all_operators[cont2_operator_index[count_field]].b
								 +(pot_c2->flag_plus_minus==1 ?  pot_c2->all_operators[cont2_operator_index[count_field]+pot_c2->potentials_matrix.size/2].b :  -pot_c2->all_operators[cont2_operator_index[count_field]+pot_c2->potentials_matrix.size/2].b ) );

						}
						else
						{
							cont2_operator_index[count_field]=count_field;
							cont2_RE_or_IM[count_field]=true;
							cont2_fieldRE_index[cont2_operator_index[count_field]]=count_field;
							cont2_field_factor[count_field]=factor_shift* pot_c2->all_operators[cont2_operator_index[count_field]].b;
						}
					}
					else
					{//minus fields
						cont2_operator_index[count_field]=count_field-N_cont2_fields/2;
						cont2_RE_or_IM[count_field]=false;
						cont2_field_factor[count_field]=0.0;
					}
				}
			}
			complex_square_dense_matrix bosonic_action_matrix1(bosonic_action_matrix.size);
			for(int count1=0; count1<bosonic_action_matrix.size; count1++)
			for(int count2=0; count2<bosonic_action_matrix.size; count2++)
			{
				bosonic_action_matrix1.set_element(count1, count2, sign_matrix*delta_time 
						* pot_c2->potentials_matrix.get_element(cont2_operator_index[count1], cont2_operator_index[count2]));

			}//indexing in bosonic action matrix is the same as indexing of fields
			//regularization of the bosonic_action_matrix to add a small positive values to zero eigenvalues 
			bosonic_action_matrix1.matrix_reg(_tolerance_zero_potential);
			//C=A^{-1}  (A and C can be the same)
			matrix_inv(&bosonic_action_matrix, &bosonic_action_matrix1);
		}
	}
	fprintf(log_file, "Data structures initialization for bosonic actions finished\n");fflush(log_file);
	field_indexing_output();


//initialization of structures in fermionic determinants
	determinants=new fermionic_determinant_base*[number_of_det];
	fermionic_determinant<cont_field_type1,cont_field_type2>** local_p_det=new fermionic_determinant<cont_field_type1,cont_field_type2>*[number_of_det];
	if(number_of_det==1)
	{
		determinants[0]=new fermionic_determinant<cont_field_type1,cont_field_type2>(this, pot_d, pot_c1, pot_c2, delta_time*(double)Nt, Nt, true);
		local_p_det[0]=dynamic_cast<fermionic_determinant<cont_field_type1, cont_field_type2>*>(determinants[0]);
	}
	else if (number_of_det==2)
	{
		determinants[0]=new fermionic_determinant<cont_field_type1,cont_field_type2>(this, pot_d, pot_c1, pot_c2, delta_time*(double)Nt, Nt, true);
		determinants[1]=new fermionic_determinant<cont_field_type1,cont_field_type2>(this, pot_d, pot_c1, pot_c2, delta_time*(double)Nt, Nt, false);
		local_p_det[0]=dynamic_cast<fermionic_determinant<cont_field_type1, cont_field_type2>*>(determinants[0]);
		local_p_det[1]=dynamic_cast<fermionic_determinant<cont_field_type1, cont_field_type2>*>(determinants[1]);
	}
	else
	{
		fprintf(log_file, "Error in number of determinants\n");fflush(log_file);			
	}

	//check that there are no auxiliary fields NOT includede in exponents
	if(N_discrete_fields!=0)
	{
		for(int count_d=0; count_d<N_discrete_fields;count_d++)
		{
			bool presence_in_exponent=false;
			for(int count_det=0; count_det<number_of_det; count_det++)
			{
				for(int count_exponent=0; count_exponent< local_p_det[count_det]->number_discrete_exponents; count_exponent++)
				{
					if(count_d==local_p_det[count_det]->spatial_index_of_discrete_field[count_exponent])
					{
						presence_in_exponent=true;break;
					}
					//if addresses auxiliary field not present in the array
					if(local_p_det[count_det]->spatial_index_of_discrete_field[count_exponent]>N_discrete_fields || local_p_det[count_det]->spatial_index_of_discrete_field[count_exponent]<0)
					{
						fprintf(log_file, "Error: Discrete field %d  in exponent %d is absent in arrays\n", 
							local_p_det[count_det]->spatial_index_of_discrete_field[count_exponent], count_exponent);fflush(log_file);
					}
				}
			}
			if(!presence_in_exponent)
			{
				fprintf(log_file, "Error: Discrete field %d is absent in exponents\n", count_d);fflush(log_file);
			}
		}
	}
	if(N_cont1_fields!=0)
	{
		for(int count_c1=0; count_c1<N_cont1_fields;count_c1++)
		{
			bool presence_in_exponent=false;
			for(int count_det=0; count_det<number_of_det; count_det++)
			{
				for(int count_exponent=0; count_exponent< local_p_det[count_det]->number_cont1_exponents; count_exponent++)
				{
					if(count_c1==local_p_det[count_det]->spatial_index_of_cont1_field[count_exponent])
					{
						presence_in_exponent=true;break;
					}
					//if addresses auxiliary field not present in the array
					if(local_p_det[count_det]->spatial_index_of_cont1_field[count_exponent]>N_cont1_fields  || local_p_det[count_det]->spatial_index_of_cont1_field[count_exponent]<0)
					{
						fprintf(log_file, "Error: cont1 field %d  in exponent %d is absent in arrays\n", 
							local_p_det[count_det]->spatial_index_of_cont1_field[count_exponent], count_exponent);fflush(log_file);
					}
				}
			}
			if(!presence_in_exponent)
			{
				fprintf(log_file, "Error: cont1 field %d is absent in exponents\n", count_c1);fflush(log_file);
			}
		}
	}
	if(N_cont2_fields!=0)
	{
		for(int count_c2=0; count_c2<N_cont2_fields;count_c2++)
		{
			bool presence_in_exponent=false;
			for(int count_det=0; count_det<number_of_det; count_det++)
			{
				for(int count_exponent=0; count_exponent< local_p_det[count_det]->number_cont2_exponents; count_exponent++)
				{
					if(count_c2==local_p_det[count_det]->spatial_index_of_cont2_field[count_exponent])
					{
						presence_in_exponent=true;break;
					}
					//if addresses auxiliary field not present in the array
					if(local_p_det[count_det]->spatial_index_of_cont2_field[count_exponent]>N_cont2_fields || local_p_det[count_det]->spatial_index_of_cont2_field[count_exponent]<0)
					{
						fprintf(log_file, "Error: cont2 field %d  in exponent %d is absent in arrays\n", 
							local_p_det[count_det]->spatial_index_of_cont2_field[count_exponent], count_exponent);fflush(log_file);
					}
				}
			}
			if(!presence_in_exponent)
			{
				fprintf(log_file, "Warning: cont2 field %d is absent in exponents\n", count_c2);fflush(log_file);
				//only warning because minus field is not supposed to couple to any fermionic operator
			}
		}
	}
	delete[] local_p_det;
	fprintf(log_file, "Fermionic determinants ready\n"); fflush(log_file);
	////////////////
}



template <typename cont_field_type1, typename cont_field_type2>
void qmc_lattice<cont_field_type1, cont_field_type2>::init_vacuum()
{

	if(N_discrete_fields>0)
	{
		for(int count_t=0; count_t<Nt;count_t++)
		{
			for(int count_field=0; count_field<N_discrete_fields; count_field++)
			{
				double factor_choice=gsl_rng_uniform(this->mtrand);
		    	if(factor_choice<0.25)
					discrete_field[count_t][count_field]=0;
		    	else if(factor_choice<0.5)
					discrete_field[count_t][count_field]=1;
		    	else if(factor_choice<0.75)
					discrete_field[count_t][count_field]=2;
				else
					discrete_field[count_t][count_field]=3;

				
				discrete_field_new[count_t][count_field]=discrete_field[count_t][count_field];
			}
		}
	}

	if(N_cont1_fields>0)
	{
		for(int count_t=0; count_t<Nt;count_t++)
		{
			for(int count_field=0; count_field<N_cont1_fields; count_field++)
			{
				cont1_field[count_t][count_field]=0.0;
				cont1_field_new[count_t][count_field]=0.0;
				if constexpr (std::is_same<cont_field_type1, complex>::value)
				{
					cont1_field[count_t][count_field].im=_QMC_complex_shiftC1;
					cont1_field_new[count_t][count_field].im=_QMC_complex_shiftC1;
				}	
			}
		}
	}

	if(N_cont2_fields>0)
	{
		for(int count_t=0; count_t<Nt;count_t++)
		{
			for(int count_field=0; count_field<N_cont2_fields; count_field++)
			{
				cont2_field[count_t][count_field]=0.0;
				cont2_field_new[count_t][count_field]=0.0;
			}
		}
	}
}



template <typename cont_field_type1, typename cont_field_type2>
void qmc_lattice<cont_field_type1, cont_field_type2>::init_chaos(double dispersion_cont1, double dispersion_cont2)
{
	if(N_discrete_fields>0)
	{
		for(int count_t=0; count_t<Nt;count_t++)
		{
			for(int count_field=0; count_field<N_discrete_fields; count_field++)
			{
				double factor_choice=gsl_rng_uniform(this->mtrand);
		    	if(factor_choice<0.25)
					discrete_field[count_t][count_field]=0;
		    	else if(factor_choice<0.5)
					discrete_field[count_t][count_field]=1;
		    	else if(factor_choice<0.75)
					discrete_field[count_t][count_field]=2;
				else
					discrete_field[count_t][count_field]=3;

				
				discrete_field_new[count_t][count_field]=discrete_field[count_t][count_field];
			}
		}
	}

	if(N_cont1_fields>0)
	{
		for(int count_t=0; count_t<Nt;count_t++)
		{
			for(int count_field=0; count_field<N_cont1_fields; count_field++)
			{
				cont1_field[count_t][count_field]=dispersion_cont1*cos(2.0*my_pi*gsl_rng_uniform(this->mtrand))*sqrt(-2.0*log(gsl_rng_uniform_pos(this->mtrand)));
				cont1_field_new[count_t][count_field]=cont1_field[count_t][count_field];
			}
		}
	}

	if(N_cont2_fields>0)
	{
		for(int count_t=0; count_t<Nt;count_t++)
		{
			for(int count_field=0; count_field<N_cont2_fields; count_field++)
			{
				cont2_field[count_t][count_field]=dispersion_cont2*cos(2.0*my_pi*gsl_rng_uniform(this->mtrand))*sqrt(-2.0*log(gsl_rng_uniform_pos(this->mtrand)));
				cont2_field_new[count_t][count_field]=cont2_field[count_t][count_field];
			}
		}
	}
}



template <typename cont_field_type1, typename cont_field_type2>
void qmc_lattice<cont_field_type1, cont_field_type2>::print_configuration(FILE* file_out, complex phase_factor)
{
	fprintf(file_out, "\n\n%.15le\t%.15le\n", phase_factor.re, phase_factor.im);
	fprintf(file_out, "%d\n", Nt);
	fprintf(file_out, "%d\n", N_discrete_fields);
	{
		for(int count_t=0; count_t<Nt;count_t++)
		{
			for(int count_field=0; count_field<N_discrete_fields; count_field++)
			{
				fprintf(file_out, "%d %d \t%d\n", count_t, count_field, discrete_field[count_t][count_field]);
			}
		}
	}
	fprintf(file_out, "%d\n", N_cont1_fields);
	{
		for(int count_t=0; count_t<Nt;count_t++)
		{
			for(int count_field=0; count_field<N_cont1_fields; count_field++)
			{
				complex field=cont1_field[count_t][count_field];
				fprintf(file_out, "%d %d \t%.15le %.15le\n",count_t, count_field,  field.re, field.im);
			}
		}
	}
	fprintf(file_out, "%d\n", N_cont2_fields);
	{
		for(int count_t=0; count_t<Nt;count_t++)
		{
			for(int count_field=0; count_field<N_cont2_fields; count_field++)
			{
				complex field=cont2_field[count_t][count_field];
				fprintf(file_out, "%d %d \t%.15le %.15le\n", count_t, count_field, field.re, field.im);
			}
		}
	}
}




template <typename cont_field_type1, typename cont_field_type2>
int qmc_lattice<cont_field_type1, cont_field_type2>::import_configuration(FILE* file_in, complex* phase_factor_in)
{
	if (feof(file_in) || ftell(file_in)==-1)
	{
		 fprintf(log_file, "conf file: Already at EOF before reading!\n");fflush(log_file);
		 return 0;
	}

	fscanf(file_in, "%le%le", &(phase_factor_in->re), &(phase_factor_in->im));
	int Nt_in;
	fscanf(file_in, "%d", &Nt_in);
	if(Nt_in!=Nt)
	{
		fprintf(log_file, "Nt mismatch in input_configurations: Nt=%d Nt_in=%d\n", Nt, Nt_in);fflush(log_file);
		return 0;
	}
	int N_discrete_fields_in;
	fscanf(file_in, "%d", &N_discrete_fields_in);
	if(N_discrete_fields!=N_discrete_fields_in)
	{
		fprintf(log_file, "N_discrete_fields mismatch in input_configurations: N_discrete_fields=%d N_discrete_fields_in=%d\n", N_discrete_fields, N_discrete_fields_in);fflush(log_file);
		return 0;
	}
	{
		for(int count_t=0; count_t<Nt;count_t++)
		{
			for(int count_field=0; count_field<N_discrete_fields; count_field++)
			{
				int buffer_int;
				fscanf(file_in, "%d%d%d", &buffer_int, &buffer_int, &(discrete_field[count_t][count_field]));
			}
		}
	}
	int N_cont1_fields_in;
	fscanf(file_in, "%d", &N_cont1_fields_in);
	if(N_cont1_fields!=N_cont1_fields_in)
	{
		fprintf(log_file, "N_cont1_fields mismatch in input_configurations: N_cont1_fields=%d N_cont1_fields_in=%d\n",N_cont1_fields, N_cont1_fields_in);fflush(log_file);
		return 0;
	}
	{
		for(int count_t=0; count_t<Nt;count_t++)
		{
			for(int count_field=0; count_field<N_cont1_fields; count_field++)
			{
				int buffer_int;
				complex buffer_complex;
				fscanf(file_in, "%d%d%le%le",&buffer_int,&buffer_int, &(buffer_complex.re), &(buffer_complex.im));
				if constexpr (std::is_same<cont_field_type1, complex>::value)
				{
					cont1_field[count_t][count_field]=buffer_complex;
				}
				else
				{
					cont1_field[count_t][count_field]=buffer_complex.re;
				}
			}
		}
	}
	int N_cont2_fields_in;
	fscanf(file_in, "%d", &N_cont2_fields_in);
	if(N_cont2_fields!=N_cont2_fields_in)
	{
		fprintf(log_file, "N_cont2_fields mismatch in input_configurations: N_cont2_fields=%d N_cont2_fields_in=%d\n",N_cont2_fields, N_cont2_fields_in);fflush(log_file);
		return 0;
	}
	{
		for(int count_t=0; count_t<Nt;count_t++)
		{
			for(int count_field=0; count_field<N_cont2_fields; count_field++)
			{
				int buffer_int;
				complex buffer_complex;
				complex field=cont2_field[count_t][count_field];
				fscanf(file_in, "%d%d%le%le",&buffer_int, &buffer_int, &(buffer_complex.re), &(buffer_complex.im));
				if constexpr (std::is_same<cont_field_type2, complex>::value)
				{
					cont2_field[count_t][count_field]=buffer_complex;
				}
				else
				{
					cont2_field[count_t][count_field]=buffer_complex.re;
				}
			}
		}
	}
	return 1;
}






//functions dealing with bosonic par of the action (including part for the discrete field)
template <typename cont_field_type1, typename cont_field_type2>
complex  qmc_lattice<cont_field_type1, cont_field_type2>::bosonic_action(bool flag_new)
{
	return this->bosonic_d_action(flag_new) + bosonic_c1_action(flag_new) + bosonic_c2_action(flag_new);
}

template <typename cont_field_type1, typename cont_field_type2>
complex qmc_lattice<cont_field_type1, cont_field_type2>::bosonic_d_action(bool flag_new)
{
	complex result=0.0;
	if(N_discrete_fields==0)
		return result;
	int** discrete_field_current;
	if(flag_new)
	{
		discrete_field_current=discrete_field_new;
	}
	else
	{
		discrete_field_current=discrete_field;
	}
	for(int count_t=0; count_t<Nt; count_t++)
	for(int count_sp=0; count_sp<N_discrete_fields; count_sp++)
	{
		result=result-ln_gamma_d[discrete_field_current[count_t][count_sp]]-ksi_d[discrete_field_current[count_t][count_sp]]*discrete_field_factor[count_sp];
	}
	return result;
}

template <typename cont_field_type1, typename cont_field_type2>
complex  qmc_lattice<cont_field_type1, cont_field_type2>::bosonic_c1_action(bool flag_new)
{
	complex result(0.0,0.0);
	if(N_cont1_fields==0)
		return result;
	cont_field_type1** cont_field_current;
	if(flag_new)
	{
		cont_field_current=cont1_field_new;
	}
	else
	{
		cont_field_current=cont1_field;
	}
	for(int count_t=0; count_t<Nt; count_t++)
	for(int count_sp=0; count_sp<N_cont1_fields; count_sp++)
	{
		result=result+0.5*cont_field_current[count_t][count_sp]*cont_field_current[count_t][count_sp]-cont_field_current[count_t][count_sp]*cont1_field_factor[count_sp];
	}
	return result;
}

//TODO possible openMP parallelization
//WARNING the structure when IM fields are the second half of the array if array size is exceeding bosonic action matrix size is assumed
template <typename cont_field_type1, typename cont_field_type2>
complex  qmc_lattice<cont_field_type1, cont_field_type2>::bosonic_c2_action(bool flag_new)
{
	complex result(0.0,0.0);
	if(N_cont2_fields==0)
		return result;
	cont_field_type2** cont_field_current;
	if(flag_new)
	{
		cont_field_current=cont2_field_new;
	}
	else
	{
		cont_field_current=cont2_field;
	}

	#ifdef __OPENMP_USAGE
	int number_parallel_threads_local=preferrable_number_threads_linalg(Nt, 2LL*bosonic_action_matrix.size*bosonic_action_matrix.size);
	#endif

	#ifdef __OPENMP_USAGE
	double result_real=0.0, result_imag=0.0;
	#pragma omp parallel for num_threads(number_parallel_threads_local)  schedule(guided) reduction(+:result_real, result_imag)
	for(int count_t=0; count_t<Nt; count_t++)
	{
		complex local_result(0.0,0.0);
		if(N_cont2_fields==bosonic_action_matrix.size)
		{
			for(int count_sp1=0; count_sp1<bosonic_action_matrix.size; count_sp1++)
			{
				for(int count_sp2=0; count_sp2<bosonic_action_matrix.size; count_sp2++)
				{
					local_result=local_result+0.5*cont_field_current[count_t][count_sp1]
						*cont_field_current[count_t][count_sp2]*(bosonic_action_matrix.get_element(count_sp1, count_sp2)).re;
				}
				local_result=local_result-cont_field_current[count_t][count_sp1]*cont2_field_factor[count_sp1];
			}
		}
		else if(N_cont2_fields==2*bosonic_action_matrix.size)
		{
			complex im1(0.0,1.0);
			for(int count_sp1=0; count_sp1<bosonic_action_matrix.size; count_sp1++)
			{
				for(int count_sp2=0; count_sp2<bosonic_action_matrix.size; count_sp2++)
				{
					local_result=local_result+0.5*(cont_field_current[count_t][count_sp1]-im1*cont_field_current[count_t][count_sp1+bosonic_action_matrix.size])*
							(cont_field_current[count_t][count_sp2]+im1*cont_field_current[count_t][count_sp2+bosonic_action_matrix.size])*bosonic_action_matrix.get_element(count_sp1, count_sp2);
				}
				local_result=local_result-cont_field_current[count_t][count_sp1]*cont2_field_factor[count_sp1];
			}
		}
		result_real+=local_result.re;
		result_imag+=local_result.im;
	}
	result=result+complex(result_real, result_imag);
	#endif
	#ifndef __OPENMP_USAGE
	for(int count_t=0; count_t<Nt; count_t++)
	{
		if(N_cont2_fields==bosonic_action_matrix.size)
		{
			for(int count_sp1=0; count_sp1<bosonic_action_matrix.size; count_sp1++)
			{
				for(int count_sp2=0; count_sp2<bosonic_action_matrix.size; count_sp2++)
				{
					result=result+0.5*cont_field_current[count_t][count_sp1]
						*cont_field_current[count_t][count_sp2]*(bosonic_action_matrix.get_element(count_sp1, count_sp2)).re;
				}
				result=result-cont_field_current[count_t][count_sp1]*cont2_field_factor[count_sp1];
			}
		}
		else if(N_cont2_fields==2*bosonic_action_matrix.size)
		{
			complex im1(0.0,1.0);
			for(int count_sp1=0; count_sp1<bosonic_action_matrix.size; count_sp1++)
			{
				for(int count_sp2=0; count_sp2<bosonic_action_matrix.size; count_sp2++)
				{
					result=result+0.5*(cont_field_current[count_t][count_sp1]-im1*cont_field_current[count_t][count_sp1+bosonic_action_matrix.size])*
							(cont_field_current[count_t][count_sp2]+im1*cont_field_current[count_t][count_sp2+bosonic_action_matrix.size])*bosonic_action_matrix.get_element(count_sp1, count_sp2);
				}
				result=result-cont_field_current[count_t][count_sp1]*cont2_field_factor[count_sp1];
			}
		}
	}
	#endif


	return result;

}


template <typename cont_field_type1, typename cont_field_type2>
complex qmc_lattice<cont_field_type1, cont_field_type2>::delta_bosonic_action_d(int time_index, int space_index, int new_field)
{
	if(N_discrete_fields==0)
		return 0.0;
	return new_field<0 || new_field>3 ? 0.0 : -ln_gamma_d[new_field]+ln_gamma_d[discrete_field[time_index][space_index]]
												-ksi_d[new_field]*discrete_field_factor[space_index]+ksi_d[discrete_field[time_index][space_index]]*discrete_field_factor[space_index];
}

template <typename cont_field_type1, typename cont_field_type2>
complex qmc_lattice<cont_field_type1, cont_field_type2>::delta_bosonic_action_d(int time_index, int space_index)
{
	return delta_bosonic_action_d( time_index,  space_index, discrete_field_new[time_index][space_index]);
}


template <typename cont_field_type1, typename cont_field_type2>
complex qmc_lattice<cont_field_type1, cont_field_type2>::delta_bosonic_action_c1(int time_index, int space_index, cont_field_type1 new_field)
{
	if(N_cont1_fields==0)
		return complex(0.0,0.0);
	complex result=0.5*(new_field*new_field - cont1_field[time_index][space_index] * cont1_field[time_index][space_index])
			-new_field*cont1_field_factor[space_index]+cont1_field[time_index][space_index]*cont1_field_factor[space_index];

	return result;
}


template <typename cont_field_type1, typename cont_field_type2>
complex qmc_lattice<cont_field_type1, cont_field_type2>::delta_bosonic_action_c1(int time_index, int space_index)
{
	return delta_bosonic_action_c1(time_index, space_index, cont1_field_new[time_index][space_index]);
}

//WARNING the structure when IM fields are the second half of the array if array size is exceeding bosonic action matrix size is assumed
template <typename cont_field_type1, typename cont_field_type2>
complex qmc_lattice<cont_field_type1, cont_field_type2>::delta_bosonic_action_c2(int time_index, int space_index, cont_field_type2 new_field)
{
	complex result(0.0,0.0);
	if(N_cont2_fields==0)
		return complex(0.0,0.0);
	cont_field_type2 old_field=cont2_field[time_index][space_index];


	int number_parallel_threads_local=preferrable_number_threads_linalg(bosonic_action_matrix.size, 5);


		if(N_cont2_fields==bosonic_action_matrix.size)
		{

			#ifdef __OPENMP_USAGE
			double result_real=0.0, result_imag=0.0;
			#pragma omp parallel for num_threads(number_parallel_threads_local)  schedule(guided) reduction(+:result_real, result_imag)
			for (int count_sp2 = 0; count_sp2 < bosonic_action_matrix.size; count_sp2++) {
				if (count_sp2 == space_index)
					continue;
				complex local_result=0.5*(new_field-old_field)*cont2_field[time_index][count_sp2]*(bosonic_action_matrix.get_element(space_index, count_sp2)).re;
				result_real+=local_result.re;
				result_imag+=local_result.im;				
			}
			result=result+complex(result_real, result_imag);
			#endif
			#ifndef __OPENMP_USAGE
			for(int count_sp2=0; count_sp2<bosonic_action_matrix.size; count_sp2++)
			{
				if(count_sp2==space_index)
					continue;
				result=result+0.5*(new_field-old_field)*cont2_field[time_index][count_sp2]*(bosonic_action_matrix.get_element(space_index, count_sp2)).re;
			}			
			#endif

			result=result-(new_field-old_field)*cont2_field_factor[space_index];

			#ifdef __OPENMP_USAGE
			result_real=0.0; result_imag=0.0;
			#pragma omp parallel for num_threads(number_parallel_threads_local)  schedule(guided) reduction(+:result_real, result_imag)
			for (int count_sp1 = 0; count_sp1 < bosonic_action_matrix.size; count_sp1++) {
				if (count_sp1 == space_index)
					continue;
				complex local_result=0.5*cont2_field[time_index][count_sp1]*(new_field-old_field)*(bosonic_action_matrix.get_element(count_sp1, space_index)).re;
				result_real+=local_result.re;
				result_imag+=local_result.im;

			}
			result=result+complex(result_real, result_imag);
			#endif
			#ifndef __OPENMP_USAGE
			for(int count_sp1=0; count_sp1<bosonic_action_matrix.size; count_sp1++)
			{	
				if(count_sp1==space_index)
					continue;
				{
					result=result+0.5*cont2_field[time_index][count_sp1]*(new_field-old_field)*(bosonic_action_matrix.get_element(count_sp1, space_index)).re;
				}
			}			
			#endif

			result=result+0.5*new_field*new_field*(bosonic_action_matrix.get_element(space_index, space_index)).re - 0.5*old_field*old_field
					*(bosonic_action_matrix.get_element(space_index, space_index)).re;
		}
		else if(N_cont2_fields==2*bosonic_action_matrix.size)
		{
			complex im1(0.0,1.0);
			if(space_index<bosonic_action_matrix.size)
			{
		
				
				{

					#ifdef __OPENMP_USAGE
					double result_real=0.0, result_imag=0.0;
					#pragma omp parallel for num_threads(number_parallel_threads_local)  schedule(guided) reduction(+:result_real, result_imag)
					for (int count_sp2 = 0; count_sp2 < bosonic_action_matrix.size; count_sp2++) {
						if (count_sp2 == space_index)
							continue;
							
							complex local_result=0.5*((new_field-old_field))*
							(cont2_field[time_index][count_sp2]+im1*cont2_field[time_index][count_sp2+bosonic_action_matrix.size])
								*bosonic_action_matrix.get_element(space_index, count_sp2);
					
							result_real+=local_result.re;
							result_imag+=local_result.im;
					}
					result=result+complex(result_real, result_imag);
					#endif
					#ifndef __OPENMP_USAGE
					for(int count_sp2=0; count_sp2<bosonic_action_matrix.size; count_sp2++)
					{
						if(count_sp2==space_index)
							continue;
						result=result+0.5*((new_field-old_field))*
							(cont2_field[time_index][count_sp2]+im1*cont2_field[time_index][count_sp2+bosonic_action_matrix.size])
								*bosonic_action_matrix.get_element(space_index, count_sp2);
					}				
					#endif
		

					result=result-(new_field-old_field)*cont2_field_factor[space_index];
				}


				#ifdef __OPENMP_USAGE
				double result_real=0.0, result_imag=0.0;
				#pragma omp parallel for num_threads(number_parallel_threads_local)  schedule(guided) reduction(+:result_real, result_imag)
				for (int count_sp1 = 0; count_sp1 < bosonic_action_matrix.size; count_sp1++) {
					if (count_sp1 == space_index)
						continue;
					
					complex local_result=0.5*(cont2_field[time_index][count_sp1]-im1*cont2_field[time_index][count_sp1+bosonic_action_matrix.size])*
						((new_field-old_field))*bosonic_action_matrix.get_element(count_sp1, space_index);
				
					result_real+=local_result.re;
					result_imag+=local_result.im;
						
				}
				result=result+complex(result_real, result_imag);
				#endif
				#ifndef __OPENMP_USAGE
				for(int count_sp1=0; count_sp1<bosonic_action_matrix.size; count_sp1++)
				{
					if(count_sp1==space_index)
						continue;
					{
						result=result+0.5*(cont2_field[time_index][count_sp1]-im1*cont2_field[time_index][count_sp1+bosonic_action_matrix.size])*
							((new_field-old_field))*bosonic_action_matrix.get_element(count_sp1, space_index);
					}
				}
				#endif
	



			
				result=result+0.5*(new_field-im1*cont2_field[time_index][space_index+bosonic_action_matrix.size])*
					(new_field+im1*cont2_field[time_index][space_index+bosonic_action_matrix.size])*bosonic_action_matrix.get_element(space_index, space_index)
					-0.5*(old_field-im1*cont2_field[time_index][space_index+bosonic_action_matrix.size])*
					(old_field+im1*cont2_field[time_index][space_index +bosonic_action_matrix.size])*bosonic_action_matrix.get_element(space_index, space_index);

				
			}
			else
			{
				
				{

					#ifdef __OPENMP_USAGE
					double result_real=0.0, result_imag=0.0;
					#pragma omp parallel for num_threads(number_parallel_threads_local)  schedule(guided) reduction(+:result_real, result_imag)
					for (int count_sp2 = 0; count_sp2 < bosonic_action_matrix.size; count_sp2++) {
						if(count_sp2==space_index-bosonic_action_matrix.size)
							continue;
						
						complex local_result=0.5*(-im1*(new_field-old_field))*
							(cont2_field[time_index][count_sp2]+im1*cont2_field[time_index][count_sp2+bosonic_action_matrix.size])*bosonic_action_matrix.get_element(space_index-bosonic_action_matrix.size, count_sp2);

						result_real+=local_result.re;
						result_imag+=local_result.im;
					}
					result=result+complex(result_real, result_imag);
					#endif
					#ifndef __OPENMP_USAGE
					for(int count_sp2=0; count_sp2<bosonic_action_matrix.size; count_sp2++)
					{
						if(count_sp2==space_index-bosonic_action_matrix.size)
							continue;
						result=result+0.5*(-im1*(new_field-old_field))*
							(cont2_field[time_index][count_sp2]+im1*cont2_field[time_index][count_sp2+bosonic_action_matrix.size])*bosonic_action_matrix.get_element(space_index-bosonic_action_matrix.size, count_sp2);
					}			
					#endif


				}

				#ifdef __OPENMP_USAGE
				double result_real=0.0, result_imag=0.0;
				#pragma omp parallel for num_threads(number_parallel_threads_local)  schedule(guided) reduction(+:result_real, result_imag)
				for (int count_sp1 = 0; count_sp1 < bosonic_action_matrix.size; count_sp1++) {
					if(count_sp1==space_index-bosonic_action_matrix.size)
						continue;
					complex local_result=0.5*(cont2_field[time_index][count_sp1]-im1*cont2_field[time_index][count_sp1+bosonic_action_matrix.size])*
						(im1*(new_field-old_field))*bosonic_action_matrix.get_element(count_sp1, space_index-bosonic_action_matrix.size);
					
					result_real+=local_result.re;
					result_imag+=local_result.im;
				}
				result=result+complex(result_real, result_imag);
				#endif
				#ifndef __OPENMP_USAGE
				for(int count_sp1=0; count_sp1<bosonic_action_matrix.size; count_sp1++)
				{
					if(count_sp1==space_index-bosonic_action_matrix.size)
						continue;
					{
						result=result+0.5*(cont2_field[time_index][count_sp1]-im1*cont2_field[time_index][count_sp1+bosonic_action_matrix.size])*
							(im1*(new_field-old_field))*bosonic_action_matrix.get_element(count_sp1, space_index-bosonic_action_matrix.size);
					}
				}	
				#endif



				result=result+0.5*(cont2_field[time_index][space_index-bosonic_action_matrix.size]-im1*new_field)*
							(cont2_field[time_index][space_index-bosonic_action_matrix.size]+im1*new_field)*bosonic_action_matrix.get_element(space_index-bosonic_action_matrix.size, space_index-bosonic_action_matrix.size)
							-0.5*(cont2_field[time_index][space_index-bosonic_action_matrix.size]-im1*old_field)*
							(cont2_field[time_index][space_index-bosonic_action_matrix.size]+im1*old_field)*bosonic_action_matrix.get_element(space_index-bosonic_action_matrix.size, space_index-bosonic_action_matrix.size);
				
			}
		}
	
	return result;

}
template <typename cont_field_type1, typename cont_field_type2>
complex qmc_lattice<cont_field_type1, cont_field_type2>::delta_bosonic_action_c2(int time_index, int space_index)
{
	return delta_bosonic_action_c2(time_index,  space_index, cont2_field_new[time_index][space_index]);
}



template <typename cont_field_type1, typename cont_field_type2>
complex qmc_lattice<cont_field_type1, cont_field_type2>::delta_bosonic_action_d(int time_index)
{
	if(N_discrete_fields==0)
		return complex(0.0,0.0);
	complex result=0.0;
	for(int space_index=0; space_index<N_discrete_fields; space_index++)
		result=  result +  delta_bosonic_action_d(time_index, space_index, discrete_field_new[time_index][space_index]);
	return result;
}






template <typename cont_field_type1, typename cont_field_type2>
complex qmc_lattice<cont_field_type1, cont_field_type2>::delta_bosonic_action_c1(int time_index)
{
	complex result(0.0,0.0);
	if(N_cont1_fields==0)
		return result;
	for(int count_sp=0; count_sp<N_cont1_fields; count_sp++)
	{
		result=result+ delta_bosonic_action_c1(time_index, count_sp, cont1_field_new[time_index][count_sp]);
	}
	return result;
}

template <typename cont_field_type1, typename cont_field_type2>
complex qmc_lattice<cont_field_type1, cont_field_type2>::delta_bosonic_action_c2(int time_index)
{
	complex result(0.0,0.0);
	if(N_cont2_fields==0)
		return result;

	for(int count_sp=0; count_sp<N_cont2_fields; count_sp++)
	{
		result=result+ delta_bosonic_action_c2(time_index, count_sp, cont2_field_new[time_index][count_sp]);
	}

	return result;
	
}



template <typename cont_field_type1, typename cont_field_type2>
complex qmc_lattice<cont_field_type1, cont_field_type2>::derivative_bosonic_action_c1(int time_index, int space_index)
{
	if(N_cont1_fields!=0)
	{
		complex result=cont1_field[time_index][space_index]-cont1_field_factor[space_index];
		return result;
	}
	else
		return complex(0.0,0.0);
}

//WARNING the structure when IM fields are the second half of the array if array size is exceeding bosonic action matrix size is assumed
template <typename cont_field_type1, typename cont_field_type2>
complex qmc_lattice<cont_field_type1, cont_field_type2>::derivative_bosonic_action_c2(int time_index, int space_index)
{
	if(N_cont2_fields!=0)
	{
		complex result(0.0,0.0);
		
	
		if(N_cont2_fields==bosonic_action_matrix.size)
		{
			{
				for(int count_sp2=0; count_sp2<N_cont2_fields; count_sp2++)
				{
					if(count_sp2==space_index)
						continue;
					result=result+0.5*cont2_field[time_index][count_sp2]*(bosonic_action_matrix.get_element(space_index, count_sp2)).re;
				}
				result=result-cont2_field_factor[space_index];
			}

			for(int count_sp1=0; count_sp1<N_cont2_fields; count_sp1++)
			{	
				if(count_sp1==space_index)
					continue;
				{
					result=result+0.5*cont2_field[time_index][count_sp1]*(bosonic_action_matrix.get_element(count_sp1, space_index)).re;
				}
			}
			result=result+cont2_field[time_index][space_index]*(bosonic_action_matrix.get_element(space_index, space_index)).re;
		}
		else if(N_cont2_fields==2*bosonic_action_matrix.size)
		{
			complex im1(0.0,1.0);
			if(space_index<bosonic_action_matrix.size)
			{
					
				{
					for(int count_sp2=0; count_sp2<bosonic_action_matrix.size; count_sp2++)
					{
						if(count_sp2==space_index)
							continue;
						result=result+0.5*(cont2_field[time_index][count_sp2]+im1*cont2_field[time_index][count_sp2+bosonic_action_matrix.size])
								*bosonic_action_matrix.get_element(space_index, count_sp2);
					}
					result=result-cont2_field_factor[space_index];
				}

				for(int count_sp1=0; count_sp1<bosonic_action_matrix.size; count_sp1++)
				{
					if(count_sp1==space_index)
						continue;
					{
						result=result+0.5*(cont2_field[time_index][count_sp1]-im1*cont2_field[time_index][count_sp1+bosonic_action_matrix.size])
							*bosonic_action_matrix.get_element(count_sp1, space_index);
					}
				}

			
				result=result+0.5*(cont2_field[time_index][space_index]-im1*cont2_field[time_index][space_index+bosonic_action_matrix.size])
					*bosonic_action_matrix.get_element(space_index, space_index)
					+0.5*(cont2_field[time_index][space_index] + im1*cont2_field[time_index][space_index +bosonic_action_matrix.size])
					*bosonic_action_matrix.get_element(space_index, space_index);

				
			}
			else
			{
				
				{
					for(int count_sp2=0; count_sp2<bosonic_action_matrix.size; count_sp2++)
					{
						if(count_sp2==space_index-bosonic_action_matrix.size)
							continue;
						result=result+0.5*(-im1)*
							(cont2_field[time_index][count_sp2]+im1*cont2_field[time_index][count_sp2+bosonic_action_matrix.size])
								*bosonic_action_matrix.get_element(space_index-bosonic_action_matrix.size, count_sp2);
					}
				}

				for(int count_sp1=0; count_sp1<bosonic_action_matrix.size; count_sp1++)
				{
					if(count_sp1==space_index-bosonic_action_matrix.size)
						continue;
					{
						result=result+0.5*(cont2_field[time_index][count_sp1]-im1*cont2_field[time_index][count_sp1+bosonic_action_matrix.size])*
							(im1)*bosonic_action_matrix.get_element(count_sp1, space_index-bosonic_action_matrix.size);
					}
				}
				result=result+0.5*(-im1)*(cont2_field[time_index][space_index-bosonic_action_matrix.size]+im1*cont2_field[time_index][space_index])
						*bosonic_action_matrix.get_element(space_index-bosonic_action_matrix.size, space_index-bosonic_action_matrix.size)
					+0.5*(im1)*(cont2_field[time_index][space_index-bosonic_action_matrix.size]-im1*cont2_field[time_index][space_index])
						*bosonic_action_matrix.get_element(space_index-bosonic_action_matrix.size, space_index-bosonic_action_matrix.size);
			}
		}


		return result;
	}
	else
		return complex(0.0,0.0);
}

complex qmc_lattice_base::delta_bosonic_action(field_type field_for_update, int time_index, int space_index)
{
		switch(field_for_update)
		{
			case field_type::discrete_field:
			{
				return delta_bosonic_action_d(time_index, space_index);
				break;
			} 
			case field_type::continuous_eigenvalues:
			{
				return delta_bosonic_action_c1(time_index, space_index);
				break;
			} 
			case field_type::continuous_matrix:
			{
				return delta_bosonic_action_c2(time_index, space_index);
				break;
			} 
		}
	return complex(0.0,0.0);
}



template <typename cont_field_type1, typename cont_field_type2>
double qmc_lattice<cont_field_type1, cont_field_type2>::get_field_discrete(bool flag_new, int time_slice, int spatial_index)
{
		double result;
		if(flag_new)
			result=ksi_d[discrete_field_new[time_slice][spatial_index]];
		else
			result=ksi_d[discrete_field[time_slice][spatial_index]];
		return result;
}


template <typename cont_field_type1, typename cont_field_type2>
cont_field_type1 qmc_lattice<cont_field_type1, cont_field_type2>::get_field_cont1(bool flag_new, int time_slice, int spatial_index)
{
	complex result(0.0,0.0);
	    if(flag_new)
			result=cont1_field_new[time_slice][spatial_index];
		else
			result=cont1_field[time_slice][spatial_index];
	
		if constexpr (std::is_same<cont_field_type1, complex>::value)
		{
			return result;
		}
		else
		{
			return result.re;
		}
	   
}
template <typename cont_field_type1, typename cont_field_type2>
cont_field_type2 qmc_lattice<cont_field_type1, cont_field_type2>::get_field_cont2(bool flag_new, int time_slice, int spatial_index)
{
	complex result(0.0,0.0);
	    if(flag_new)
			result=cont2_field_new[time_slice][spatial_index];
		else
			result=cont2_field[time_slice][spatial_index];

		if constexpr (std::is_same<cont_field_type2, complex>::value)
		{
			return result;
		}
		else
		{
			return result.re;
		}   
}

template <typename cont_field_type1, typename cont_field_type2>
void qmc_lattice<cont_field_type1, cont_field_type2>::new_field_to_old_field(field_type field_for_update, int time_index, int space_index)
{
	switch (field_for_update)
    {
		case field_type::discrete_field: 
		{
			discrete_field[time_index][space_index]=discrete_field_new[time_index][space_index];
	    	break;
		} 
		case field_type::continuous_eigenvalues: 
		{
			cont1_field[time_index][space_index]=cont1_field_new[time_index][space_index];
	    	break;
		} 
		case field_type::continuous_matrix: 
		{
			cont2_field[time_index][space_index]=cont2_field_new[time_index][space_index];
	    	break;
		} 
		default: 
		{
			break;
		}
	}
}

template <typename cont_field_type1, typename cont_field_type2>
qmc_lattice<cont_field_type1, cont_field_type2>::~qmc_lattice()
{
	for(int det_count=0; det_count<number_of_det;det_count++)
	{
		delete determinants[det_count];
	}
	delete[] determinants;

	for(int count_t=0; count_t<Nt;count_t++)
	{
		delete[] discrete_field[count_t];
		delete[] discrete_field_new[count_t];
	}
	delete[] discrete_field;
	delete[] discrete_field_new;

	for(int count_t=0; count_t<Nt;count_t++)
	{
		delete[] cont1_field[count_t];
		delete[] cont1_field_new[count_t];
	}
	delete[] cont1_field;
	delete[] cont1_field_new;

	for(int count_t=0; count_t<Nt;count_t++)
	{
		delete[] cont2_field[count_t];
		delete[] cont2_field_new[count_t];
	}
	delete[] cont2_field;
	delete[] cont2_field_new;

	delete[] discrete_field_factor;
	delete[] cont1_field_factor;
	delete[] cont2_field_factor;

	delete[] discrete_eigenvalue_index;
	delete[] discrete_RE_or_IM;

	delete[] cont1_eigenvalue_index;
	delete[] cont1_RE_or_IM;

	delete[] cont2_operator_index;
	delete[] cont2_RE_or_IM;
	delete[] cont2_fieldRE_index;
	fclose(log_file);
	gsl_rng_free(mtrand);
}




template <typename cont_field_type1, typename cont_field_type2>
void qmc_lattice<cont_field_type1, cont_field_type2>::prepare_permutations()
{
	for(int det_count=0; det_count<number_of_det;det_count++)
	{
			determinants[det_count]->prepare_permutations();
	}
}

template <typename cont_field_type1, typename cont_field_type2>
void qmc_lattice<cont_field_type1, cont_field_type2>::kill_permutations()
{
	for(int det_count=0; det_count<number_of_det;det_count++)
	{
			determinants[det_count]->kill_permutations();
	}
}




template <typename cont_field_type1, typename cont_field_type2>
void qmc_lattice<cont_field_type1, cont_field_type2>::field_indexing_output()
{
	fprintf(log_file, "\n\n Field indexing output:\n");fflush(log_file);

	fprintf(log_file, "\nDiscrete fields: N=%d\n#index_field index_eigenval Re_or_IM factor_re factor_im \n", N_discrete_fields);
	for(int count_field=0; count_field<N_discrete_fields; count_field++)
	{
		fprintf(log_file, "%d %d %d %.15le %.15le\n", count_field, discrete_eigenvalue_index[count_field],
			discrete_RE_or_IM[count_field], discrete_field_factor[count_field].re,  discrete_field_factor[count_field].im );
		fflush(log_file);
	}

	fprintf(log_file, "\nCont1 fields: N=%d\n#index_field index_eigenval Re_or_IM factor_re factor_im \n", N_cont1_fields);
	for(int count_field=0; count_field<N_cont1_fields; count_field++)
	{
		fprintf(log_file, "%d %d %d %.15le %.15le\n", count_field, cont1_eigenvalue_index[count_field],
			cont1_RE_or_IM[count_field], cont1_field_factor[count_field].re,  cont1_field_factor[count_field].im );
		fflush(log_file);
	}

	fprintf(log_file, "\nCont2 fields: N=%d\n#index_field index_op Re_or_IM factor_re factor_im \n", N_cont2_fields);
	for(int count_field=0; count_field<N_cont2_fields; count_field++)
	{
		fprintf(log_file, "%d %d %d %.15le %.15le\n", count_field, cont2_operator_index[count_field],
			cont2_RE_or_IM[count_field], cont2_field_factor[count_field].re,  cont2_field_factor[count_field].im );
		fflush(log_file);
	}

	fprintf(log_file, "\nCont2 operators: N=%d\n#index_operator index_field\n", N_cont2_operators);
	for(int count_operator=0; count_operator<N_cont2_operators; count_operator++)
	{
		fprintf(log_file, "%d %d\n", count_operator, cont2_fieldRE_index[count_operator]);
		fflush(log_file);
	}

}



template <typename cont_field_type1, typename cont_field_type2>
int qmc_lattice<cont_field_type1, cont_field_type2>::get_number_fermionic_determinants()
{
	return number_of_det;
}

template <typename cont_field_type1, typename cont_field_type2>
fermionic_determinant_base* qmc_lattice<cont_field_type1, cont_field_type2>::get_fermionic_det(int n_det)
{
	if(n_det<number_of_det)
		return determinants[n_det];
}



void fermionic_determinant_base::prepare_permutations()
{
	int count_schur, count_t;
	int* time_sizes;
	time_sizes=(int*) calloc (number_schur_iterations+1, sizeof(int));
	time_sizes[0]=this->Nt;
	for(count_schur=1; count_schur<=number_schur_iterations; count_schur++) {
		time_sizes[count_schur]=time_sizes[count_schur-1]/2;
	}
	P_col=new pair**[number_schur_iterations];
	P_row=new pair**[number_schur_iterations];
	number_permutations=(int*) calloc (number_schur_iterations, sizeof(int));

	for(count_schur=0; count_schur<number_schur_iterations; count_schur++) {
		//we don't need permutations for the last schur iteration
		P_col[count_schur]=new pair*[2*time_sizes[count_schur]];
		P_row[count_schur]=new pair*[2*time_sizes[count_schur]];
		for(count_t=0; count_t<2*time_sizes[count_schur]; count_t++) {
			P_col[count_schur][count_t]=new pair(0,0);
			P_row[count_schur][count_t]=new pair(0,0);
		}

		map matrix(time_sizes[count_schur]);
		matrix.initialize();
		number_permutations[count_schur]=permute_d(&matrix, P_col[count_schur], P_row[count_schur],0);
		number_permutations[count_schur]=permute_h(&matrix, P_col[count_schur], P_row[count_schur], number_permutations[count_schur]);
	}
//initialization of matrix_container
	if(!_flag_exp_H) {;
/*	
		matrixes_sparse=new matrix_container<complex_square_sparse_matrix>[number_schur_iterations];
		for(count_schur=1; count_schur<=number_schur_iterations; count_schur++) {
			matrixes_sparse[count_schur-1].format(Nxy2,time_sizes[count_schur]);
		}
*/
	} else {
		matrixes_dense=new matrix_container<complex_square_dense_matrix>[number_schur_iterations];
		for(count_schur=1; count_schur<=number_schur_iterations; count_schur++) {
			matrixes_dense[count_schur-1].format(Nxy2,time_sizes[count_schur]);
		}
	}
//initialization of vector containers
	if(!_flag_exp_H) {;
/*	
		y_vectors=new complex_vector_container<complex_vector_gsl>[this->number_schur_iterations+1];
		yp_vectors=new complex_vector_container<complex_vector_gsl>[this->number_schur_iterations+1];
		x_vectors=new complex_vector_container<complex_vector_gsl>[this->number_schur_iterations+1];
		xp_vectors=new complex_vector_container<complex_vector_gsl>[this->number_schur_iterations+1];
		z_vectors=new complex_vector_container<complex_vector_gsl>[this->number_schur_iterations+1];
		zp_vectors=new complex_vector_container<complex_vector_gsl>[this->number_schur_iterations+1];

		for(count_schur=0; count_schur<=this->number_schur_iterations; count_schur++) {
			int spatial_size=this->Nxy2;
			y_vectors[count_schur].format(spatial_size,  time_sizes[count_schur]);
			yp_vectors[count_schur].format(spatial_size,  time_sizes[count_schur]);
			x_vectors[count_schur].format(spatial_size,  time_sizes[count_schur]);
			xp_vectors[count_schur].format(spatial_size,  time_sizes[count_schur]);
			z_vectors[count_schur].format(spatial_size,  time_sizes[count_schur]);
			zp_vectors[count_schur].format(spatial_size,  time_sizes[count_schur]);
		}
*/
	} else {
		y_vectors_dense=new complex_vector_container<complex_vector_dense>[this->number_schur_iterations+1];
		yp_vectors_dense=new complex_vector_container<complex_vector_dense>[this->number_schur_iterations+1];
		x_vectors_dense=new complex_vector_container<complex_vector_dense>[this->number_schur_iterations+1];
		xp_vectors_dense=new complex_vector_container<complex_vector_dense>[this->number_schur_iterations+1];
		z_vectors_dense=new complex_vector_container<complex_vector_dense>[this->number_schur_iterations+1];
		zp_vectors_dense=new complex_vector_container<complex_vector_dense>[this->number_schur_iterations+1];

		for(count_schur=0; count_schur<=this->number_schur_iterations; count_schur++) {
			int spatial_size=this->Nxy2;
			y_vectors_dense[count_schur].format(spatial_size,  time_sizes[count_schur]);
			yp_vectors_dense[count_schur].format(spatial_size,  time_sizes[count_schur]);
			x_vectors_dense[count_schur].format(spatial_size,  time_sizes[count_schur]);
			xp_vectors_dense[count_schur].format(spatial_size,  time_sizes[count_schur]);
			z_vectors_dense[count_schur].format(spatial_size,  time_sizes[count_schur]);
			zp_vectors_dense[count_schur].format(spatial_size,  time_sizes[count_schur]);
		}
	}

//creating arrays for superLU matrix
#ifdef   __QMC_USAGE
	{
		int flag_final_stage=0;
		if(time_sizes[this->number_schur_iterations]==1)
			flag_final_stage=1;
		int nz;
		int block_size=this->Nxy2;
		int blocks_number=time_sizes[this->number_schur_iterations];
		int overall_size=blocks_number*block_size;
		if(flag_final_stage==1) { //blocks_number should be equal to 1 in this case
			nz=block_size*block_size*blocks_number;
		} else {
			nz=block_size*block_size*blocks_number+block_size*blocks_number;
		}

		if ( !(Ax = doublecomplexMalloc(nz)) ) SUPERLU_ABORT("Malloc fails for Ax[].");
		if ( !(Ap = intMalloc(overall_size+1)) ) SUPERLU_ABORT("Malloc fails for Ap.");
		if ( !(Ai = intMalloc(nz)) ) SUPERLU_ABORT("Malloc fails for Ai.");

		int count_j=0, count_k=0, count_x=0;
		int count_block_j=0, count_block_k=0;
		int flag_nonzero=0;

		for(count_j=0; count_j<overall_size; count_j++) {
			count_block_j=count_j/block_size;
			Ap[count_j]=count_x;
			for(count_k=0; count_k<overall_size; count_k++) {
				count_block_k=count_k/block_size;
				if(count_block_k==(count_block_j+1)%blocks_number) {
					flag_nonzero=1;
				} else {
					flag_nonzero=0;
				}
				if(count_k==count_j) {
					flag_nonzero=1;
				}
				if(flag_nonzero) {
					Ai[count_x]=count_k;
					count_x++;
				}
			}
			Ap[count_j+1]=count_x;
		}
	}
#endif

///////////////////
/////////////////////
	free(time_sizes);
}


void fermionic_determinant_base::kill_permutations()
{
	int* time_sizes;
	int count_schur, count_t;

	time_sizes=(int*) calloc (number_schur_iterations+1, sizeof(int));
	time_sizes[0]=this->Nt;
	for(count_schur=1; count_schur<=number_schur_iterations; count_schur++) {
		time_sizes[count_schur]=time_sizes[count_schur-1]/2;
	}

	for(count_schur=0; count_schur<number_schur_iterations; count_schur++) {
		for(count_t=0; count_t<2*time_sizes[count_schur]; count_t++) {
			delete P_col[count_schur][count_t];
			delete P_row[count_schur][count_t];
		}
		delete[] P_col[count_schur];
		delete[] P_row[count_schur];
	}
	delete[] P_col;
	delete[] P_row;
	free(time_sizes);
	free(number_permutations);
	if(!_flag_exp_H) {;
/*	
		delete[] y_vectors;
		delete[] yp_vectors;
		delete[] x_vectors;
		delete[] xp_vectors;
		delete[] z_vectors;
		delete[] zp_vectors;
		delete  h_matrix_sparse;
		delete[] matrixes_sparse;
*/
	} else {
		delete[] y_vectors_dense;
		delete[] yp_vectors_dense;
		delete[] x_vectors_dense;
		delete[] xp_vectors_dense;
		delete[] z_vectors_dense;
		delete[] zp_vectors_dense;
		delete[] matrixes_dense;
	}

//for superLU matrix
#ifdef   __QMC_USAGE
	SUPERLU_FREE(Ai);
	SUPERLU_FREE(Ax);
	SUPERLU_FREE(Ap);
#endif
//////////////////

}


#ifdef   __QMC_USAGE
void fermionic_determinant_base::schur_kill_matrixes(int flag_kill_a)
{
	SUPERLU_FREE (perm_r_calc);
	SUPERLU_FREE (perm_c_calc);
	if(flag_kill_a)
		Destroy_CompCol_Matrix(&A_calc);
	Destroy_SuperNode_SCP(&L_calc);
	Destroy_CompCol_NCP(&U_calc);
}


double fermionic_determinant_base::schur_log_full_determinant(FILE* log_file)
{
	int_t column;

	if(log_file) {
		fprintf(log_file,"\n\n-----------start fermion determinant calculation--------------\nL_calc nrow=%d\n", this->L_calc.nrow);
		fprintf(log_file,"L_calc ncol=%d\n", this->L_calc.ncol);
		fflush(log_file);
	}
	double result_fermion=0.0;

	SCPformat* buffer=(SCPformat*)(this->L_calc.Store);
	doublecomplex* numbers=(doublecomplex*)(buffer->nzval);

	for(column=0; column<this->L_calc.ncol; column++) {
		if(log_file) {
			fprintf(log_file,"work with column %d\n", column);
			fflush(log_file);
		}
		int_t supernode=buffer->col_to_sup[column];
		int_t column_1st=buffer->sup_to_colbeg[supernode];
		doublecomplex diagonal_element;
		int_t delta_ind=buffer->nzval_colend[column]-buffer->nzval_colbeg[column];
		int_t delta_ind1=buffer->rowind_colend[column_1st]-buffer->rowind_colbeg[column_1st];

		/*
		if(log_file)
		{
		fprintf(log_file,"delta_ind_nzval=%d\n delta_ind_rowind=%d\n", delta_ind, delta_ind1);fflush(log_file);
		}
		*/
		if(delta_ind!=delta_ind1) {
			if(log_file) {
				fprintf(log_file,"ALARM\n");
				fflush(log_file);
			}
			return 0.0;
		}
		int_t j, row;
		for(j=0; j<delta_ind; j++) {
			row=buffer->rowind[buffer->rowind_colbeg[column_1st]+j];
			if(row==column) {
				diagonal_element=numbers[buffer->nzval_colbeg[column]+j];
				if(log_file) {
					fprintf(log_file,"\t row_ind=%d\n", row);
					fprintf(log_file,"\t diag_el.re=%.15le\tdiag_el.im=%.15le\n",diagonal_element.r,diagonal_element.i);
					fflush(log_file);
				}
			}
		}
		result_fermion+=log(diagonal_element.r*diagonal_element.r +diagonal_element.i*diagonal_element.i);
	}
	return result_fermion;
}





int fermionic_determinant_base::schur_log_el_determinant(double* ln_det_modulus, double* det_phase, FILE* log_file)
{
	int_t column;

	if(log_file) {
		fprintf(log_file,"\n\n-----------start fermion determinant calculation--------------\nL_calc nrow=%d\n", this->L_calc.nrow);
		fprintf(log_file,"L_calc ncol=%d\n", this->L_calc.ncol);
		fflush(log_file);
	}
	double result_fermion=0.0;//log of the absolute value
	double result_phase=0.0;//phase

	SCPformat* buffer=(SCPformat*)(this->L_calc.Store);
	doublecomplex* numbers=(doublecomplex*)(buffer->nzval);

	for(column=0; column<this->L_calc.ncol; column++) {
		if(log_file) {
			fprintf(log_file,"work with column %d\n", column);
			fflush(log_file);
		}
		int_t supernode=buffer->col_to_sup[column];
		int_t column_1st=buffer->sup_to_colbeg[supernode];
		doublecomplex diagonal_element;
		int_t delta_ind=buffer->nzval_colend[column]-buffer->nzval_colbeg[column];
		int_t delta_ind1=buffer->rowind_colend[column_1st]-buffer->rowind_colbeg[column_1st];

		/*
		if(log_file)
		{
		fprintf(log_file,"delta_ind_nzval=%d\n delta_ind_rowind=%d\n", delta_ind, delta_ind1);fflush(log_file);
		}
		*/
		if(delta_ind!=delta_ind1) {
			if(log_file) {
				fprintf(log_file,"ALARM\n");
				fflush(log_file);
			}
			return -1;
		}
		int_t j, row;
		for(j=0; j<delta_ind; j++) {
			row=buffer->rowind[buffer->rowind_colbeg[column_1st]+j];
			if(row==column) {
				diagonal_element=numbers[buffer->nzval_colbeg[column]+j];
				if(log_file) {
					fprintf(log_file,"\t row_ind=%d\n", row);
					fprintf(log_file,"\t diag_el.re=%.15le\tdiag_el.im=%.15le\n",diagonal_element.r,diagonal_element.i);
					fflush(log_file);
				}
			}
		}
		result_phase+=phase(complex(diagonal_element.r,diagonal_element.i));   //here we take into account the M^* matrix was created by schur_prepare_matrixes routine
		result_fermion+=log(diagonal_element.r*diagonal_element.r +diagonal_element.i*diagonal_element.i);
	}

	*ln_det_modulus=0.5*result_fermion;

//calculation of the permutation sign
//for permuation of rows
	gsl_permutation* gsl_perm;
	int count_in_perm;
	int n_inv;
	double sign=1.0;

	gsl_perm=gsl_permutation_calloc(this->L_calc.ncol);
	for(count_in_perm=0; count_in_perm<this->L_calc.ncol; count_in_perm++) {
		gsl_perm->data[count_in_perm]=this->perm_r_calc[count_in_perm];
	}
	n_inv=gsl_permutation_inversions(gsl_perm);
	if(n_inv%2==0)
		sign=1.0;
	else
		sign=-1.0;
	gsl_permutation_free(gsl_perm);

	gsl_perm=gsl_permutation_calloc(this->L_calc.ncol);
	for(count_in_perm=0; count_in_perm<this->L_calc.ncol; count_in_perm++) {
		gsl_perm->data[count_in_perm]=this->perm_c_calc[count_in_perm];
	}
	n_inv=gsl_permutation_inversions(gsl_perm);
	if(n_inv%2==0)
		sign*=1.0;
	else
		sign*=-1.0;
	gsl_permutation_free(gsl_perm);

	*det_phase=phase(sign*exp(complex(0.0,1.0)*result_phase));

	return 0;                                               
}




#endif



int fermionic_determinant_base::get_number_exponents(field_type field_for_update)
{
	switch(field_for_update)
		{
			case field_type::discrete_field:
			{
				return get_number_discrete_exponents();
				break;
			} 
			case field_type::continuous_eigenvalues:
			{
				return get_number_cont1_exponents();
				break;
			} 
			case field_type::continuous_matrix:
			{
				return get_number_cont2_exponents();
				break;
			} 
		}
	return -1;
}
int fermionic_determinant_base::get_index_field(field_type field_for_update, int index_exponent)
{
	switch(field_for_update)
		{
			case field_type::discrete_field:
			{
				return get_index_discrete_field(index_exponent);
				break;
			} 
			case field_type::continuous_eigenvalues:
			{
				return get_index_cont1_field(index_exponent);
				break;
			} 
			case field_type::continuous_matrix:
			{
				return get_index_cont2_field(index_exponent);
				break;
			} 
		}
	return -1;
}

template <typename cont_field_type1, typename cont_field_type2>
fermionic_determinant<cont_field_type1, cont_field_type2>::fermionic_determinant(qmc_lattice<cont_field_type1, cont_field_type2>* Plat_qmc_in, qmc_potentials_squares* pot_d, qmc_potentials_squares* pot_c1,qmc_potentials_matrix* pot_c2, double beta_input, int Nt_input, bool spin) : fermionic_determinant_base(Plat_qmc_in->spatial_size, Nt_input, beta_input)
{
	{
		LAT_QMC=Plat_qmc_in;
		
		if(LAT_QMC->number_of_det==1)
			log_file=fopen_my("fermionic_determinant_log.txt", "w");
		else
		{
			if(spin)
				log_file=fopen_my("fermionic_determinant_spin1.txt", "w");
			else
				log_file=fopen_my("fermionic_determinant_spin0.txt", "w");
		}


		gsl_matrix_complex* Hamiltonian_tb=gsl_matrix_complex_calloc(Nxy2, Nxy2);
       	switch (LAT_QMC->flag_spin_symmetry)
       	{
			case spin_structure::single_det_no_symm: 
			{
	   		 	LAT_QMC->Plat_general->spin_full_hamiltonian(Hamiltonian_tb);
	   		 	current_det_spin=true;
	    		break;
			} 
			case spin_structure::double_non_symm_det: 
			{
				current_det_spin=spin;
	   		 	if(spin)
	   		 		LAT_QMC->Plat_general->spin_up_hamiltonian (Hamiltonian_tb);
	   		 	else
	   		 		LAT_QMC->Plat_general->spin_down_hamiltonian (Hamiltonian_tb);
	    		break;
			} 
			case spin_structure::single_det_up_det_down: 
			{
				current_det_spin=true;
	   		 	LAT_QMC->Plat_general->spin_up_hamiltonian (Hamiltonian_tb);
	    		break;
			} 
			case spin_structure::single_det_up_det_down_conj: 
			{
				current_det_spin=true;
	   		 	LAT_QMC->Plat_general->spin_up_hamiltonian (Hamiltonian_tb);
	    		break;
			} 
			default: 
			{
				current_det_spin=true;
				break;
			}
		}

		h_inv=new complex_square_dense_matrix(this->Nxy2);
		h_matrix_dense=new complex_square_dense_matrix(this->Nxy2);
		{
			gsl_matrix_complex* exp_dtH;
			exp_dtH=gsl_matrix_complex_calloc(Nxy2,Nxy2);
			this->fermion_operator_exp_form(exp_dtH, Hamiltonian_tb);
			h_matrix_dense->initialization_from_gsl_matrix(exp_dtH);
			matrix_mult_double(h_matrix_dense,-1.0);
			gsl_matrix_complex_free(exp_dtH);
			/*
			///matrix output
		            FILE* file_output=fopen_my("matrix.txt","w");
		            h_matrix_dense->print_matrix_re_im(file_output);
		            fclose(file_output);
			/////
			*/
			///calculation of inverse matrix
			matrix_inv(h_inv,h_matrix_dense);
		}
		gsl_matrix_complex_free(Hamiltonian_tb);

		setup_number_of_schur_iterations(Nt_input);

		fprintf(log_file, "number_schur_iterations=%d\n", number_schur_iterations);
		fprintf(log_file, "spatial_size=%d\n", Nxy2);
		fprintf(log_file, "_tolerance_GF_inconsystency=%.15le\n", _tolerance_GF_inconsystency);
		
		/*
		//matrix output removed since it creates too large files
		fprintf(log_file, "\nh_matrix_dense:\n");
		h_matrix_dense->print_matrix(log_file);
		fprintf(log_file, "\nh_inv:\n");
		h_inv->print_matrix(log_file);
		*/

		//setting up exponents
		number_discrete_exponents=0;
		if(pot_d->flag_init)
		{
			int res_discrete=create_exponents_squares<double>(pot_d,  discrete_exponents,  &number_discrete_exponents, spatial_index_of_discrete_field, true );
			if(res_discrete==0)
			{
				fprintf(log_file, "Error: creation of exponetns for discrete fields UNsuccessful\n");
			}
			else
			{
				fprintf(log_file, "Output of discrete field exponents:\n");fflush(log_file);
				for(int count_exp=0; count_exp<number_discrete_exponents; count_exp++)
				{
					fprintf(log_file, "exp %d  field %d \n", count_exp, spatial_index_of_discrete_field[count_exp]);
					discrete_exponents[count_exp]->print(log_file);
					fprintf(log_file, "\n");
				}
			}	
		}
		number_cont1_exponents=0;
		if(pot_c1->flag_init)
		{
			int res_cont1=create_exponents_squares<cont_field_type1>(pot_c1, cont1_exponents, &number_cont1_exponents, spatial_index_of_cont1_field , false);
			if(res_cont1==0)
			{
				fprintf(log_file, "Error: creation of exponetns for cont1 fields UNsuccessful\n");
			}
			else
			{
				fprintf(log_file, "Output of cont1 field exponents:\n");fflush(log_file);
				for(int count_exp=0; count_exp<number_cont1_exponents; count_exp++)
				{
					fprintf(log_file, "exp %d  field %d \n", count_exp, spatial_index_of_cont1_field[count_exp]);
					cont1_exponents[count_exp]->print(log_file);
					fprintf(log_file, "\n");
				}
			}	
		}
		number_cont2_exponents=0;
		if(pot_c2->flag_init)
		{
			int res_cont2=create_exponents_matrix<cont_field_type2>(pot_c2, cont2_exponents, &number_cont2_exponents, spatial_index_of_cont2_field);
			if(res_cont2==0)
			{
				fprintf(log_file, "Error: creation of exponetns for cont2 fields UNsuccessful\n");
			}
			else
			{
				fprintf(log_file, "Output of cont2 field exponents:\n");fflush(log_file);
				for(int count_exp=0; count_exp<number_cont2_exponents; count_exp++)
				{
					fprintf(log_file, "exp %d  field %d \n", count_exp, spatial_index_of_cont2_field[count_exp]);
					cont2_exponents[count_exp]->print(log_file);
					fprintf(log_file, "\n");
				}
			}	
		}
	

	}


}


template <typename cont_field_type1, typename cont_field_type2>
fermionic_determinant<cont_field_type1, cont_field_type2>::~fermionic_determinant()
{
	{
		delete  h_inv;
		delete  h_matrix_dense;


		if(number_discrete_exponents!=0)
		{
			for(int count_exp=0; count_exp<number_discrete_exponents; count_exp++)
				delete discrete_exponents[count_exp];
		
			delete[] discrete_exponents; 
			delete[] spatial_index_of_discrete_field;
		}
		

		if(number_cont1_exponents!=0)
		{
			for(int count_exp=0; count_exp<number_cont1_exponents; count_exp++)
				delete cont1_exponents[count_exp];

			delete[] cont1_exponents; 
			delete[] spatial_index_of_cont1_field;
		}
		
		if(number_cont2_exponents!=0)
		{
			for(int count_exp=0; count_exp<number_cont2_exponents; count_exp++)
				delete cont2_exponents[count_exp];
	
			delete[] cont2_exponents; 	
			delete[] spatial_index_of_cont2_field;
		}	

		fclose(log_file);
	}
}

template <typename cont_field_type1, typename cont_field_type2>
void fermionic_determinant<cont_field_type1, cont_field_type2>::interaction_h_product(complex_square_dense_matrix*mult_result, int time_slice, complex_square_dense_matrix* E_H)
{
	*mult_result=*E_H;
	//continuous matrix-field
	for(int full_exp_count=number_cont2_exponents-1; full_exp_count>=0; full_exp_count--)
	{
		cont_field_type2 current_field=LAT_QMC->get_field_cont2(false,  time_slice, spatial_index_of_cont2_field[full_exp_count]);
		for(int exp_count=cont2_exponents[full_exp_count]->number_of_exponents-1; exp_count>=0;exp_count--)
		{
			cont2_exponents[full_exp_count]->exponents[exp_count].matrix_mult_l (mult_result, current_field);
		}
	}

	//continuous eigenvector-field
	for(int full_exp_count=number_cont1_exponents-1; full_exp_count>=0; full_exp_count--)
	{
		cont_field_type1 current_field=LAT_QMC->get_field_cont1(false,  time_slice, spatial_index_of_cont1_field[full_exp_count]);
		for(int exp_count=cont1_exponents[full_exp_count]->number_of_exponents-1; exp_count>=0;exp_count--)
		{
			cont1_exponents[full_exp_count]->exponents[exp_count].matrix_mult_l (mult_result, current_field);
		}
	}

	//discrete eigenvector-field
	for(int full_exp_count=number_discrete_exponents-1; full_exp_count>=0; full_exp_count--)
	{
		//discrete field is never complexified
		double current_field=LAT_QMC->get_field_discrete(false,  time_slice, spatial_index_of_discrete_field[full_exp_count]);
		for(int exp_count=discrete_exponents[full_exp_count]->number_of_exponents-1; exp_count>=0;exp_count--)
		{
			discrete_exponents[full_exp_count]->exponents[exp_count].matrix_mult_l (mult_result, current_field);
		}
	}
}



template <typename cont_field_type1, typename cont_field_type2>
void fermionic_determinant<cont_field_type1, cont_field_type2>::cv_mult_diagonal(complex_vector_dense* vector_out, int time_slice ,complex_vector_dense* vector_in)
{
	*vector_out=*vector_in;
	//continuous matrix-field
	for(int full_exp_count=number_cont2_exponents-1; full_exp_count>=0; full_exp_count--)
	{
		cont_field_type2 current_field=LAT_QMC->get_field_cont2(false,  time_slice, spatial_index_of_cont2_field[full_exp_count]);
		for(int exp_count=cont2_exponents[full_exp_count]->number_of_exponents-1; exp_count>=0;exp_count--)
		{
			cont2_exponents[full_exp_count]->exponents[exp_count].vector_mult(vector_out, current_field);
		}
	}

	//continuous eigenvector-field
	for(int full_exp_count=number_cont1_exponents-1; full_exp_count>=0; full_exp_count--)
	{
		cont_field_type1 current_field=LAT_QMC->get_field_cont1(false,  time_slice, spatial_index_of_cont1_field[full_exp_count]);
		for(int exp_count=cont1_exponents[full_exp_count]->number_of_exponents-1; exp_count>=0;exp_count--)
		{
			cont1_exponents[full_exp_count]->exponents[exp_count].vector_mult(vector_out, current_field);
		}
	}

	//discrete eigenvector-field
	for(int full_exp_count=number_discrete_exponents-1; full_exp_count>=0; full_exp_count--)
	{
		double current_field=LAT_QMC->get_field_discrete(false,  time_slice, spatial_index_of_discrete_field[full_exp_count]);
		for(int exp_count=discrete_exponents[full_exp_count]->number_of_exponents-1; exp_count>=0;exp_count--)
		{
			discrete_exponents[full_exp_count]->exponents[exp_count].vector_mult (vector_out, current_field);
		}
	}
	//final sign:
	int sign_count=number_cont2_exponents+number_cont1_exponents+number_discrete_exponents+(time_slice == Nt/2-1 ?  1 : 0);
	if(sign_count%2!=0)
		cv_mult_double (vector_out, -1.0);
}






template <typename cont_field_type1, typename cont_field_type2>
void fermionic_determinant<cont_field_type1, cont_field_type2>::cv_mult_diagonal_conj(complex_vector_dense* vector_out, int time_slice ,complex_vector_dense* vector_in)
{
	*vector_out=*vector_in;
	//discrete eigenvector-field
	for(int full_exp_count=0; full_exp_count<number_discrete_exponents; full_exp_count++)
	{
		double current_field=LAT_QMC->get_field_discrete(false,  time_slice, spatial_index_of_discrete_field[full_exp_count]);
		for(int exp_count=0; exp_count<discrete_exponents[full_exp_count]->number_of_exponents;exp_count++)
		{
			discrete_exponents[full_exp_count]->exponents[exp_count].vector_mult_conj (vector_out, current_field);
		}
	}

	//continuous eigenvector-field
	for(int full_exp_count=0; full_exp_count<number_cont1_exponents; full_exp_count++)
	{
		cont_field_type1 current_field=LAT_QMC->get_field_cont1(false,  time_slice, spatial_index_of_cont1_field[full_exp_count]);
		for(int exp_count=0; exp_count<cont1_exponents[full_exp_count]->number_of_exponents;exp_count++)
		{
			cont1_exponents[full_exp_count]->exponents[exp_count].vector_mult_conj(vector_out, current_field);
		}
	}
	//continuous matrix-field
	for(int full_exp_count=0; full_exp_count<number_cont2_exponents; full_exp_count++)
	{
		cont_field_type2 current_field=LAT_QMC->get_field_cont2(false,  time_slice, spatial_index_of_cont2_field[full_exp_count]);
		for(int exp_count=0; exp_count<cont2_exponents[full_exp_count]->number_of_exponents;exp_count++)
		{
			cont2_exponents[full_exp_count]->exponents[exp_count].vector_mult_conj(vector_out, current_field);
		}
	}
	
	//final sign:
	int sign_count=number_cont2_exponents+number_cont1_exponents+number_discrete_exponents+(time_slice == Nt/2-1 ?  1 : 0);
	if(sign_count%2!=0)
		cv_mult_double (vector_out, -1.0);
}




template <typename cont_field_type1, typename cont_field_type2>
void fermionic_determinant<cont_field_type1, cont_field_type2>::matrix_mult_diag_r( complex_square_dense_matrix*mult_result, complex_square_dense_matrix*left_multiplier, int time_slice)
{
	*mult_result=*left_multiplier;
	//discrete eigenvector-field
	for(int full_exp_count=0; full_exp_count<number_discrete_exponents; full_exp_count++)
	{
		double current_field=LAT_QMC->get_field_discrete(false,  time_slice, spatial_index_of_discrete_field[full_exp_count]);
		for(int exp_count=0; exp_count<discrete_exponents[full_exp_count]->number_of_exponents;exp_count++)
		{
			discrete_exponents[full_exp_count]->exponents[exp_count].matrix_mult_r (mult_result, current_field);
		}
	}

	//continuous eigenvector-field
	for(int full_exp_count=0; full_exp_count<number_cont1_exponents; full_exp_count++)
	{
		cont_field_type1 current_field=LAT_QMC->get_field_cont1(false,  time_slice, spatial_index_of_cont1_field[full_exp_count]);
		for(int exp_count=0; exp_count<cont1_exponents[full_exp_count]->number_of_exponents;exp_count++)
		{
			cont1_exponents[full_exp_count]->exponents[exp_count].matrix_mult_r (mult_result, current_field);
		}
	}
	
	//continuous matrix-field
	for(int full_exp_count=0; full_exp_count<number_cont2_exponents; full_exp_count++)
	{
		cont_field_type2 current_field=LAT_QMC->get_field_cont2(false,  time_slice, spatial_index_of_cont2_field[full_exp_count]);
		for(int exp_count=0; exp_count<cont2_exponents[full_exp_count]->number_of_exponents;exp_count++)
		{
			cont2_exponents[full_exp_count]->exponents[exp_count].matrix_mult_r(mult_result, current_field);
		}
	}

	//final sign:
	int sign_count=number_cont2_exponents+number_cont1_exponents+number_discrete_exponents+(time_slice == Nt/2-1 ?  1 : 0);
	if(sign_count%2!=0)
		mult_result->invert_sign();
}


template <typename cont_field_type1, typename cont_field_type2>
void fermionic_determinant<cont_field_type1, cont_field_type2>::matrix_mult_diag_l_inv( complex_square_dense_matrix* mult_result, int time_slice, complex_square_dense_matrix*right_multiplier)
{
		*mult_result=*right_multiplier;
	//discrete eigenvector-field
	for(int full_exp_count=0; full_exp_count<number_discrete_exponents; full_exp_count++)
	{
		double current_field=LAT_QMC->get_field_discrete(false,  time_slice, spatial_index_of_discrete_field[full_exp_count]);
		for(int exp_count=0; exp_count<discrete_exponents[full_exp_count]->number_of_exponents;exp_count++)
		{
			discrete_exponents[full_exp_count]->exponents[exp_count].matrix_mult_l_inv (mult_result, current_field);
		}
	}

	//continuous eigenvector-field
	for(int full_exp_count=0; full_exp_count<number_cont1_exponents; full_exp_count++)
	{
		cont_field_type1 current_field=LAT_QMC->get_field_cont1(false,  time_slice, spatial_index_of_cont1_field[full_exp_count]);
		for(int exp_count=0; exp_count<cont1_exponents[full_exp_count]->number_of_exponents;exp_count++)
		{
			cont1_exponents[full_exp_count]->exponents[exp_count].matrix_mult_l_inv (mult_result, current_field);
		}
	}
	
	//continuous matrix-field
	for(int full_exp_count=0; full_exp_count<number_cont2_exponents; full_exp_count++)
	{
		cont_field_type2 current_field=LAT_QMC->get_field_cont2(false,  time_slice, spatial_index_of_cont2_field[full_exp_count]);
		for(int exp_count=0; exp_count<cont2_exponents[full_exp_count]->number_of_exponents;exp_count++)
		{
			cont2_exponents[full_exp_count]->exponents[exp_count].matrix_mult_l_inv(mult_result, current_field);
		}
	}

	//final sign:
	int sign_count=number_cont2_exponents+number_cont1_exponents+number_discrete_exponents+(time_slice == Nt/2-1 ?  1 : 0);
	if(sign_count%2!=0)
		mult_result->invert_sign();
}











//calculates exp(-dt*H) , where H is one-particle hamiltonian
template <typename cont_field_type1, typename cont_field_type2>
void fermionic_determinant<cont_field_type1, cont_field_type2>::fermion_operator_exp_form(gsl_matrix_complex* exp_H, gsl_matrix_complex* D)
{
	//spectr and eigenvectors of one-particle hamiltonian
	gsl_matrix_complex* vectors = gsl_matrix_complex_calloc(Nxy2,Nxy2);
	gsl_vector* spectr = gsl_vector_calloc(Nxy2);
	gsl_eigen_hermv_workspace*W = gsl_eigen_hermv_alloc(Nxy2);

	gsl_eigen_hermv(D,spectr,vectors,W);
	gsl_eigen_hermv_sort(spectr,vectors,GSL_EIGEN_SORT_ABS_ASC);
//now eigenvalues and eigenvectors are ready
	gsl_complex buffer_complex;

	for(int i=0; i<Nxy2; i++)
		for(int j=0; j<Nxy2; j++) {
			complex element=0.0;
			for(int count_spectr=0; count_spectr<Nxy2; count_spectr++) {
				element=element+exp(-this->delta_t*gsl_vector_get(spectr,count_spectr))*complex( GSL_REAL(gsl_matrix_complex_get(vectors,i,count_spectr)),GSL_IMAG(gsl_matrix_complex_get(vectors,i,count_spectr) ) ) * complex( GSL_REAL(gsl_matrix_complex_get(vectors,j,count_spectr)),-GSL_IMAG(gsl_matrix_complex_get(vectors,j,count_spectr) ) );
			}

			GSL_SET_COMPLEX(&buffer_complex,element.re,element.im);
			gsl_matrix_complex_set(exp_H,i,j,buffer_complex);
		}
	gsl_eigen_hermv_free(W);
	gsl_vector_free(spectr);
	gsl_matrix_complex_free(vectors);
}


template <typename cont_field_type1, typename cont_field_type2>
void fermionic_determinant<cont_field_type1, cont_field_type2>::setup_number_of_schur_iterations( const int Nt_in )
{
//setting the schur limit according to the condition number of the free fermionic operator
	//TODO rewrite in more general manner

	int n_time_slices=1, count_schur=0;
	while((2*Nt_in)%n_time_slices==0)
	{	n_time_slices*=2; count_schur++; }
	count_schur--;

	if(count_schur<_number_schur_limit)
		number_schur_iterations=count_schur;
	else
		number_schur_iterations=_number_schur_limit;



	if(_fixed_number_schur_iterations>0)
	{
		int n_time_slices_fixed=1;
		for(int count_schur_fixed=0; count_schur_fixed<_fixed_number_schur_iterations; count_schur_fixed++)
			n_time_slices_fixed*=2;

		if((2*Nt_in)%n_time_slices_fixed==0)
			number_schur_iterations=_fixed_number_schur_iterations;
	}

}

template <typename cont_field_type1, typename cont_field_type2>
int fermionic_determinant<cont_field_type1, cont_field_type2>::get_number_discrete_exponents()
{
	return number_discrete_exponents;
}
template <typename cont_field_type1, typename cont_field_type2>
int  fermionic_determinant<cont_field_type1, cont_field_type2>::get_number_cont1_exponents()
{	
		return number_cont1_exponents;
}
template <typename cont_field_type1, typename cont_field_type2>
int  fermionic_determinant<cont_field_type1, cont_field_type2>::get_number_cont2_exponents()
{
		return number_cont2_exponents;
}

template <typename cont_field_type1, typename cont_field_type2>
int fermionic_determinant<cont_field_type1, cont_field_type2>::get_index_discrete_field(int index_exponent)
{
	return spatial_index_of_discrete_field[index_exponent];
}

template <typename cont_field_type1, typename cont_field_type2>
int fermionic_determinant<cont_field_type1, cont_field_type2>::get_index_cont1_field(int index_exponent)
{
	return spatial_index_of_cont1_field[index_exponent];
}

template <typename cont_field_type1, typename cont_field_type2>
int  fermionic_determinant<cont_field_type1, cont_field_type2>::get_index_cont2_field(int index_exponent)
{
	return spatial_index_of_cont2_field[index_exponent];
}


template <typename cont_field_type1, typename cont_field_type2>
void fermionic_determinant<cont_field_type1, cont_field_type2>::update_attempt (complex* R_det,  field_type field_for_update, int time_index, int exponent_index, complex_square_dense_matrix* GF)
{
	switch(field_for_update)
		{
			case field_type::discrete_field:
			{
				int field_index=get_index_discrete_field(exponent_index);
				discrete_exponents[exponent_index]->update_attempt(R_det,LAT_QMC->get_field_discrete( true, time_index, field_index), LAT_QMC->get_field_discrete( false, time_index, field_index) , GF);
				break;
			} 
			case field_type::continuous_eigenvalues:
			{
				int field_index=get_index_cont1_field(exponent_index);
				cont1_exponents[exponent_index]->update_attempt(R_det,LAT_QMC->get_field_cont1( true, time_index, field_index), LAT_QMC->get_field_cont1( false, time_index, field_index) , GF);
				break;
			} 
			case field_type::continuous_matrix:
			{
				int field_index=get_index_cont2_field(exponent_index);
				cont2_exponents[exponent_index]->update_attempt(R_det,LAT_QMC->get_field_cont2( true, time_index, field_index), LAT_QMC->get_field_cont2( false, time_index, field_index) , GF);
				break;
			} 
		}
}  


template <typename cont_field_type1, typename cont_field_type2>
void fermionic_determinant<cont_field_type1, cont_field_type2>::GF_evolution (field_type field_for_update, int time_index, int exponent_index, complex_square_dense_matrix* GF)
{
		switch(field_for_update)
		{
			case field_type::discrete_field:
			{
				int field_index=get_index_discrete_field(exponent_index);
				discrete_exponents[exponent_index]->GF_evolution(GF, LAT_QMC->get_field_discrete( false, time_index, field_index));
				break;
			} 
			case field_type::continuous_eigenvalues:
			{
				int field_index=get_index_cont1_field(exponent_index);
				cont1_exponents[exponent_index]->GF_evolution(GF, LAT_QMC->get_field_cont1( false, time_index, field_index));
				break;
			} 
			case field_type::continuous_matrix:
			{
				int field_index=get_index_cont2_field(exponent_index);
				cont2_exponents[exponent_index]->GF_evolution(GF, LAT_QMC->get_field_cont2( false, time_index, field_index));
				break;
			} 
		}
}


template <typename cont_field_type1, typename cont_field_type2>
void fermionic_determinant<cont_field_type1, cont_field_type2>::debug_equal_time_GF(complex_square_dense_matrix*mult_result, int time_slice)
{
	mult_result->set_zero();
	matrix_add_one(mult_result);
	for(int mult_time=0; mult_time<Nt/2; mult_time++)
	{
		int current_time=(time_slice+mult_time)%(Nt/2);
		complex_square_dense_matrix current_product(mult_result->size);
		complex_square_dense_matrix buffer(mult_result->size);
		interaction_h_product(&current_product, current_time, h_matrix_dense);
		matrix_mult_matrix(&buffer, mult_result, &current_product, 1.0);
		*mult_result=buffer;
	}
	matrix_add_one(mult_result);
	matrix_inv  (mult_result, mult_result);
}


template <typename cont_field_type1, typename cont_field_type2>
void fermionic_determinant<cont_field_type1, cont_field_type2>::debug_equal_time_GF(complex_square_dense_matrix*mult_result, int exp_index, int time_slice)
{
	*mult_result=*h_matrix_dense;
	//continuous matrix-field
	for(int full_exp_count=number_cont2_exponents-1; full_exp_count>=exp_index; full_exp_count--)
	{
		cont_field_type2 current_field=LAT_QMC->get_field_cont2(false,  time_slice, spatial_index_of_cont2_field[full_exp_count]);
		for(int exp_count=cont2_exponents[full_exp_count]->number_of_exponents-1; exp_count>=0;exp_count--)
		{
			cont2_exponents[full_exp_count]->exponents[exp_count].matrix_mult_l (mult_result, current_field);
		}
	}
	for(int mult_time=1; mult_time<Nt/2; mult_time++)
	{
		int current_time=(time_slice+mult_time)%(Nt/2);
		complex_square_dense_matrix current_product(mult_result->size);
		complex_square_dense_matrix buffer(mult_result->size);
		interaction_h_product(&current_product, current_time, h_matrix_dense);
		matrix_mult_matrix(&buffer, mult_result, &current_product, 1.0);
		*mult_result=buffer;
	}
	for(int full_exp_count=0; full_exp_count<exp_index; full_exp_count++)
	{
		cont_field_type2 current_field=LAT_QMC->get_field_cont2(false,  time_slice, spatial_index_of_cont2_field[full_exp_count]);
		for(int exp_count=cont2_exponents[full_exp_count]->number_of_exponents-1; exp_count>=0;exp_count--)
		{
			cont2_exponents[full_exp_count]->exponents[exp_count].matrix_mult_r (mult_result, current_field);
		}
	}
	matrix_add_one(mult_result);
	matrix_inv  (mult_result, mult_result);
}