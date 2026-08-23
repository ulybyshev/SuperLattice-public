#include "QMC/qmc_potentials.h"


void print_spin_structure(FILE* file_out, spin_structure sp_str)
{
    switch (sp_str) 
    {
        case spin_structure::single_det_no_symm:
        	{
        		if(file_out!=NULL)
        			fprintf(file_out, "single_det_no_symm \n");
        		else
        			printf("single_det_no_symm \n");
            	break;
        	}
        case spin_structure::double_non_symm_det:
        	{
        		if(file_out!=NULL)
        			fprintf(file_out, "double_non_symm_det \n");
        		else
        			printf("double_non_symm_det \n");
            	break;
        	}
        case spin_structure::single_det_up_det_down:
        	{
        		if(file_out!=NULL)
        			fprintf(file_out, "single_det_up_det_down \n");
        		else
        			printf("single_det_up_det_down \n");
            	break;
        	}
        case spin_structure::single_det_up_det_down_conj:
        	{
        		if(file_out!=NULL)
        			fprintf(file_out, "single_det_up_det_down_conj \n");
        		else
        			printf("single_det_up_det_down_conj \n");
            	break;
        	}
        default:
        	{
        		if(file_out!=NULL)
        			fprintf(file_out, "error spin str output\n");
        		else
        			printf("error spin str output\n");
            	break;
        	}
    }
    if(file_out!=NULL)
    	fflush(file_out);
}


void print_bilinear_operator(bilinear_operator* A, FILE* file_out, general_lattice* Plat_general)
{
	fprintf(file_out, "c=%.15le + I %.15le\n", A->c.re, A->c.im);
	fprintf(file_out, "b=%.15le\n", A->b);
	fprintf(file_out, "unique_index=%ld\n", A->unique_operator_index);
	Plat_general->array_of_spin_orbitals[Plat_general->index_spin_orbital(A->orbital_index1)].print_spin_orbital(file_out);
	Plat_general->array_of_spin_orbitals[Plat_general->index_spin_orbital(A->orbital_index2)].print_spin_orbital(file_out);
	fflush(file_out);
}




int relaxed_comparison(bilinear_operator* A, bilinear_operator* B, general_lattice* Plat_general)
{
	if( Plat_general->array_of_spin_orbitals[Plat_general->index_spin_orbital(A->orbital_index1)]%Plat_general->array_of_spin_orbitals[Plat_general->index_spin_orbital(B->orbital_index1)] &&
				Plat_general->array_of_spin_orbitals[Plat_general->index_spin_orbital(A->orbital_index2)]%Plat_general->array_of_spin_orbitals[Plat_general->index_spin_orbital(B->orbital_index2)]	)
	{
		if(fabs(A->c - B->c)<_tolerance_zero_potential)
			return 1;
		else if (fabs(A->c - ~(B->c))<_tolerance_zero_potential)
			return 2;
		else if(fabs(A->c + B->c)<_tolerance_zero_potential)
			return 3;
		else if (fabs(A->c + ~(B->c))<_tolerance_zero_potential)
			return 4;
		else 
			return 0;
	}
	return 0;
}


qmc_potentials_base::qmc_potentials_base()
{
	all_operators=new bilinear_operator[1];
	flag_init=false;
	res_spin_str=spin_structure::single_det_up_det_down;
}



bool qmc_potentials_base::format(FILE* file_input, general_lattice* Plat_in, FILE* log_file)
{
		delete[] all_operators;
		Plat_in->rearrange_hamiltonian_indexes();
		Plat_general=Plat_in;
		std::vector<bilinear_operator> collection_operators;
		std::vector<bilinear_operator> collection_operators_final;
		std::vector<complex> collection_interactions;

		int N_op_regular=0;
		fscanf(file_input, "%d", &N_op_regular);
	
		for(int count_regular=0; count_regular<N_op_regular;count_regular++)
		{
			complex c1, c2, U;
			double b1, b2;
			int buffer, index_start1, spin_start1, shift2Dir1, shift2Dir2, index_stop1, spin_stop1; 
			int shift3Dir1, shift3Dir2, index_start2, spin_start2, shift4Dir1, shift4Dir2, index_stop2, spin_stop2; 
			fscanf(file_input, "%d %le%le %d%d %d%d %d%d %le%le %le",&buffer, &U.re, &U.im,  &index_start1, &spin_start1, &shift2Dir1, &shift2Dir2, &index_stop1, &spin_stop1, &c1.re, &c1.im, &b1);
			fscanf(file_input, "%d%d %d%d %d%d %d%d %le%le %le", &shift3Dir1, &shift3Dir2, &index_start2, &spin_start2, &shift4Dir1, &shift4Dir2, &index_stop2, &spin_stop2, &c2.re, &c2.im, &b2 );
			//global rescaling of potential
			U=U*_global_factor_qmc_potential;
			//adding interaction for each unit cell
			for(int dir1=0; dir1<Plat_general->N1; dir1++)
			for(int dir2=0; dir2<Plat_general->N2; dir2++)
			{
				bilinear_operator A_i, A_j;
				A_i.c=c1;
				A_j.c=c2;
				A_i.b=b1;
				A_j.b=b2;
				A_i.orbital_index1=Plat_general->array_of_spin_orbitals[Plat_general->index_spin_orbital(dir1, dir2, index_start1, spin_start1)].index_inside_Hamiltonian;
				A_i.orbital_index2=Plat_general->array_of_spin_orbitals[Plat_general->index_spin_orbital((dir1+shift2Dir1+Plat_general->N1)%Plat_general->N1, (dir2+shift2Dir2+Plat_general->N2)%Plat_general->N2, index_stop1, spin_stop1)].index_inside_Hamiltonian;
				A_j.orbital_index1=Plat_general->array_of_spin_orbitals[Plat_general->index_spin_orbital((dir1+shift3Dir1+Plat_general->N1)%Plat_general->N1, (dir2+shift3Dir2+Plat_general->N2)%Plat_general->N2, index_start2, spin_start2)].index_inside_Hamiltonian;
				A_j.orbital_index2=Plat_general->array_of_spin_orbitals[Plat_general->index_spin_orbital((dir1+shift4Dir1+Plat_general->N1)%Plat_general->N1, (dir2+shift4Dir2+Plat_general->N2)%Plat_general->N2, index_stop2, spin_stop2)].index_inside_Hamiltonian;
				//check that A_i and A_j are both hermition (if diagonal, only real part of coefficient is taken into account)
				if(A_i.orbital_index1==A_i.orbital_index2 && fabs(c1.im)>_tolerance_zero_potential)
				{
					fprintf(log_file, "ERROR in line %d: first operator non hermitian\n", count_regular);fflush(log_file);
					c1.im=0.0;
				}
				if(A_j.orbital_index1==A_j.orbital_index2 && fabs(c2.im)>_tolerance_zero_potential)
				{
					fprintf(log_file, "ERROR in line %d: second operator non hermitian\n", count_regular);fflush(log_file);
					c2.im=0.0;
				}

				//check if any site is vacant
				if(A_i.orbital_index1==-100 || A_i.orbital_index2==-100 || A_j.orbital_index1==-100 || A_j.orbital_index1==-100)
					continue;
				else if(Plat_general->array_of_spin_orbitals[Plat_general->index_spin_orbital(A_i.orbital_index1)].vacancy || 
					Plat_general->array_of_spin_orbitals[Plat_general->index_spin_orbital(A_i.orbital_index2)].vacancy || 
					Plat_general->array_of_spin_orbitals[Plat_general->index_spin_orbital(A_j.orbital_index1)].vacancy || 
					Plat_general->array_of_spin_orbitals[Plat_general->index_spin_orbital(A_j.orbital_index2)].vacancy)
					continue;

				//check if operators are non-zero
				if(fabs(A_i.c)<_tolerance_zero_potential && fabs(A_i.b)<_tolerance_zero_potential)
					continue;
				if(fabs(A_j.c)<_tolerance_zero_potential && fabs(A_j.b)<_tolerance_zero_potential)
					continue;

				if(fabs(U)<_tolerance_zero_potential)
					continue;


				A_i.unique_operator_index=-10;A_j.unique_operator_index=-10;
				collection_operators.push_back(A_i);
				collection_operators.push_back(A_j);
				collection_interactions.push_back(U);
			}
		}

		int N_op_irregular=0;
		fscanf(file_input, "%d", &N_op_irregular);
		for(int count_irregular=0; count_irregular<N_op_irregular;count_irregular++)
		{
			complex c1, c2, U;
			double b1, b2;
			int buffer, R1, R2, index_start1, spin_start1, shift1Dir1, shift1Dir2, index_stop1, spin_stop1; 
			int shift2Dir1, shift2Dir2, index_start2, spin_start2, shift3Dir1, shift3Dir2, index_stop2, spin_stop2; 
			fscanf(file_input, "%d %le%le %d%d %d%d %d%d %d%d %le%le %le",&buffer, &U.re, &U.im, &R1, &R2, &index_start1, &spin_start1, &shift1Dir1, &shift1Dir2, &index_stop1, &spin_stop1, &c1.re, &c1.im, &b1 );
			fscanf(file_input, "%d%d %d%d %d%d %d%d %le%le %le",  &shift2Dir1, &shift2Dir2, &index_start2, &spin_start2, &shift3Dir1, &shift3Dir2, &index_stop2, &spin_stop2, &c2.re, &c2.im, &b2 );
			//global rescaling of potential
			U=U*_global_factor_qmc_potential;			
			{
				bilinear_operator A_i, A_j;
				A_i.c=c1;
				A_j.c=c2;
				A_i.b=b1;
				A_j.b=b2;
				A_i.orbital_index1=Plat_general->array_of_spin_orbitals[Plat_general->index_spin_orbital(R1, R2, index_start1, spin_start1)].index_inside_Hamiltonian;
				A_i.orbital_index2=Plat_general->array_of_spin_orbitals[Plat_general->index_spin_orbital((R1+shift1Dir1+Plat_general->N1)%Plat_general->N1, (R2+shift1Dir2+Plat_general->N2)%Plat_general->N2, index_stop1, spin_stop1)].index_inside_Hamiltonian;
				A_j.orbital_index1=Plat_general->array_of_spin_orbitals[Plat_general->index_spin_orbital((R1+shift2Dir1+Plat_general->N1)%Plat_general->N1, (R2+shift2Dir2+Plat_general->N2)%Plat_general->N2, index_start2, spin_start2)].index_inside_Hamiltonian;
				A_j.orbital_index2=Plat_general->array_of_spin_orbitals[Plat_general->index_spin_orbital((R1+shift3Dir1+Plat_general->N1)%Plat_general->N1, (R2+shift3Dir2+Plat_general->N2)%Plat_general->N2, index_stop2, spin_stop2)].index_inside_Hamiltonian;
				//check that A_i and A_j are both hermition (if diagonal, only real part of coefficient is taken into account)
				if(A_i.orbital_index1==A_i.orbital_index2 && fabs(c1.im)>_tolerance_zero_potential)
				{
					fprintf(log_file, "ERROR in line %d: first operator non hermitian\n", count_irregular);fflush(log_file);
					c1.im=0.0;
				}
				if(A_j.orbital_index1==A_j.orbital_index2 && fabs(c2.im)>_tolerance_zero_potential)
				{
					fprintf(log_file, "ERROR in line %d: second operator non hermitian\n", count_irregular);fflush(log_file);
					c2.im=0.0;
				}
				//check if any site is vacant
				if(A_i.orbital_index1==-100 || A_i.orbital_index2==-100 || A_j.orbital_index1==-100 || A_j.orbital_index1==-100)
					continue;
				else if(Plat_general->array_of_spin_orbitals[Plat_general->index_spin_orbital(A_i.orbital_index1)].vacancy || 
					Plat_general->array_of_spin_orbitals[Plat_general->index_spin_orbital(A_i.orbital_index2)].vacancy || 
					Plat_general->array_of_spin_orbitals[Plat_general->index_spin_orbital(A_j.orbital_index1)].vacancy || 
					Plat_general->array_of_spin_orbitals[Plat_general->index_spin_orbital(A_j.orbital_index2)].vacancy)
					continue;

				//check if operators are non-zero
				if(fabs(A_i.c)<_tolerance_zero_potential && fabs(A_i.b)<_tolerance_zero_potential)
					continue;
				if(fabs(A_j.c)<_tolerance_zero_potential && fabs(A_j.b)<_tolerance_zero_potential)
					continue;
				if(fabs(U)<_tolerance_zero_potential)
					continue;


				A_i.unique_operator_index=-10;A_j.unique_operator_index=-10;
				collection_operators.push_back(A_i);
				collection_operators.push_back(A_j);
				collection_interactions.push_back(U);
			}
		}

		if(collection_operators.size()==0)
		{
			fprintf(log_file, "ERROR: No non-zero operators\n");fflush(log_file);
			return false;
		}

		//check for operators with same indexes but different coefficients
		bool flag_same_index_different_c=false;
/*
		for(unsigned long int count_operators=0; count_operators<collection_operators.size();count_operators++)
		{
			bilinear_operator op_current=collection_operators[count_operators];

			#ifdef __OPENMP_USAGE
			int number_parallel_threads_local=preferrable_number_threads_linalg(count_operators, 10);
			bool* flag_same_index_different_c_local=new bool [number_parallel_threads_local];
			for(int thread_number=0; thread_number<number_parallel_threads_local; thread_number++)
					flag_same_index_different_c_local[thread_number]=false;

			#pragma omp parallel for num_threads(number_parallel_threads_local)
			for(unsigned long int count_operators_previous=0; count_operators_previous<count_operators;count_operators_previous++)
			{
				if(op_current^collection_operators[count_operators_previous])
				{
					flag_same_index_different_c_local[omp_get_thread_num()]=true; 
				}
			}
			for(int thread_number=0; thread_number<number_parallel_threads_local; thread_number++)
			{
				if (flag_same_index_different_c_local[thread_number])
				{
					flag_same_index_different_c=true; break;
				}
			}
			delete[] flag_same_index_different_c_local;
			#endif

			#ifndef __OPENMP_USAGE
			for(unsigned long int count_operators_previous=0; count_operators_previous<count_operators;count_operators_previous++)
			{
				if(op_current^collection_operators[count_operators_previous])
				{
					flag_same_index_different_c=true; break;
				}
			}
			#endif
			if(flag_same_index_different_c)
			{
				fprintf(log_file, "WARNING: There are operators with same indexes, but different coefficients - can generate additional dt-error\n");fflush(log_file);
				break;
			}
		}
	*/	


		//formation of matrix
		{
			for(unsigned long int count_operators=0; count_operators<collection_operators.size();count_operators++)
			{
				bilinear_operator op_current=collection_operators[count_operators];
				bool flag_coincidence=false;
				#ifdef __OPENMP_USAGE
				int number_parallel_threads_local=preferrable_number_threads_linalg(collection_operators_final.size(), 10);
				bool* flag_coincidence_local=new bool [number_parallel_threads_local];
				for(int thread_number=0; thread_number<number_parallel_threads_local; thread_number++)
					 flag_coincidence_local[thread_number]=false;
				#pragma omp parallel for num_threads(number_parallel_threads_local)
				for(unsigned long int count_operators_previous=0; count_operators_previous<collection_operators_final.size();count_operators_previous++)
				{
					if(op_current==collection_operators_final[count_operators_previous])
					{
						flag_coincidence_local[omp_get_thread_num()]=true;
					}
				}
				for(int thread_number=0; thread_number<number_parallel_threads_local; thread_number++)
				{
					if (flag_coincidence_local[thread_number])
					{
						flag_coincidence=true; break;
					}
				}
				delete[] flag_coincidence_local;
				#endif 
				#ifndef  __OPENMP_USAGE
				for(unsigned long int count_operators_previous=0; count_operators_previous<collection_operators_final.size();count_operators_previous++)
				{
					if(op_current==collection_operators_final[count_operators_previous])
					{
						flag_coincidence=true; break;
					}
				}
				#endif 

				if(!flag_coincidence)
				{
					collection_operators[count_operators].unique_operator_index=collection_operators_final.size();
					//adding the same index for all equal operators in the initial operator list
					#ifdef __OPENMP_USAGE
					number_parallel_threads_local=preferrable_number_threads_linalg(collection_operators.size(), 1);
					#pragma omp parallel for num_threads(number_parallel_threads_local)
					#endif
					for(unsigned long int count_operators_add=0; count_operators_add<collection_operators.size();count_operators_add++)
					{
						if(op_current==collection_operators[count_operators_add])
						{
							collection_operators[count_operators_add].unique_operator_index=collection_operators[count_operators].unique_operator_index;
						}
					}
					collection_operators_final.push_back(collection_operators[count_operators]);
				}
			}
			potentials_matrix.format(collection_operators_final.size());
			potentials_matrix.set_to_zero();
			all_operators=new bilinear_operator[collection_operators_final.size()];
			for(unsigned long int count_operators_fin_array=0; count_operators_fin_array<collection_operators_final.size();count_operators_fin_array++)
			{
				all_operators[collection_operators_final[count_operators_fin_array].unique_operator_index]=collection_operators_final[count_operators_fin_array];
			}
			for(unsigned long int count_U=0; count_U<collection_interactions.size();count_U++)
			{
				complex previous_element=potentials_matrix.get_element(collection_operators[count_U*2].unique_operator_index, collection_operators[count_U*2+1].unique_operator_index);
				potentials_matrix.set_element(collection_operators[count_U*2].unique_operator_index, collection_operators[count_U*2+1].unique_operator_index, previous_element+collection_interactions[count_U]);
			}
			//matrix of potentials is made hermitian by hand - assuming that non-diagonal elements are repeated
			//so that each line in potentials file corresponds to operator product plus hermitian conjugated operator product
			for(unsigned long int count_U1=0; count_U1<potentials_matrix.size;count_U1++)
			for(unsigned long int count_U2=count_U1+1; count_U2<potentials_matrix.size;count_U2++)
			{
				complex upper_element=potentials_matrix.get_element(count_U1, count_U2);
				complex lower_element=potentials_matrix.get_element(count_U2, count_U1);

				complex average_upper_element((upper_element.re+lower_element.re), (upper_element.im-lower_element.im));

				potentials_matrix.set_element(count_U1, count_U2, average_upper_element);
				potentials_matrix.set_element(count_U2, count_U1, ~average_upper_element);
			}
			for(unsigned long int count_U1=0; count_U1<potentials_matrix.size;count_U1++)
			{
				complex diagonal_element=potentials_matrix.get_element(count_U1, count_U1);
				potentials_matrix.set_element(count_U1, count_U1, complex(diagonal_element.re,0.0));
			}
		}
		flag_init=true;

		return true;
}

qmc_potentials_base::~qmc_potentials_base()
{
	delete[] all_operators;
}

void qmc_potentials_base::print_potentials(FILE* file_out)
{
	if(flag_init)
	{
		fprintf(file_out, "\n\nQMC_potentials\nList of %d operators:\n", potentials_matrix.size);
		for(long int count_operators=0; count_operators<potentials_matrix.size; count_operators++)
		{
			print_bilinear_operator(&(all_operators[count_operators]), file_out, Plat_general);
		}
		potentials_matrix.print_matrix_re_im(file_out);
		fprintf(file_out, "Spin structure:\n");
		print_spin_structure(file_out, res_spin_str);
		fflush(file_out);
	}
}

void qmc_potentials_base::print_potentials_for_plot(FILE* file_out)
{
	if(flag_init)
	{
		fprintf(file_out, "op_index_i\t op_index_j\t xyz_start_i\t xyz_end_i\t xyz_star_j\t xyz_end_j\t Re U\t Im U\n");
		//hamiltonian index of a site on 0th sublattice in the middle of the lattice
		int index_ham_base=Plat_general->array_of_spin_orbitals[Plat_general->index_spin_orbital(Plat_general->N1/2, Plat_general->N2/2, 0, 0)].index_inside_Hamiltonian;
		long int base_row=-10;
		for(long int count_operators=0; count_operators<potentials_matrix.size; count_operators++)
		{
			if(all_operators[count_operators].orbital_index1==index_ham_base || all_operators[count_operators].orbital_index2==index_ham_base)
			{
				base_row=count_operators;
				break;
			}
		}
		if(base_row>=0)
		{
			for(long int count_operators=0; count_operators<potentials_matrix.size; count_operators++)
			{
				fprintf(file_out, "%d\t%d\t %.5le %.5le %.5le\t%.5le %.5le %.5le\t%.5le %.5le %.5le\t%.5le %.5le %.5le\t %.5le %.5le\n",
				base_row, count_operators,
				Plat_general->array_of_spin_orbitals[Plat_general->index_spin_orbital(all_operators[base_row].orbital_index1)].cart_x,
				Plat_general->array_of_spin_orbitals[Plat_general->index_spin_orbital(all_operators[base_row].orbital_index1)].cart_y,
				Plat_general->array_of_spin_orbitals[Plat_general->index_spin_orbital(all_operators[base_row].orbital_index1)].cart_z,
				Plat_general->array_of_spin_orbitals[Plat_general->index_spin_orbital(all_operators[base_row].orbital_index2)].cart_x,
				Plat_general->array_of_spin_orbitals[Plat_general->index_spin_orbital(all_operators[base_row].orbital_index2)].cart_y,
				Plat_general->array_of_spin_orbitals[Plat_general->index_spin_orbital(all_operators[base_row].orbital_index2)].cart_z,
				Plat_general->array_of_spin_orbitals[Plat_general->index_spin_orbital(all_operators[count_operators].orbital_index1)].cart_x,
				Plat_general->array_of_spin_orbitals[Plat_general->index_spin_orbital(all_operators[count_operators].orbital_index1)].cart_y,
				Plat_general->array_of_spin_orbitals[Plat_general->index_spin_orbital(all_operators[count_operators].orbital_index1)].cart_z,
				Plat_general->array_of_spin_orbitals[Plat_general->index_spin_orbital(all_operators[count_operators].orbital_index2)].cart_x,
				Plat_general->array_of_spin_orbitals[Plat_general->index_spin_orbital(all_operators[count_operators].orbital_index2)].cart_y,
				Plat_general->array_of_spin_orbitals[Plat_general->index_spin_orbital(all_operators[count_operators].orbital_index2)].cart_z,
			     potentials_matrix.get_element(base_row, count_operators).re,potentials_matrix.get_element(base_row, count_operators).im   );
			}
		}
	}
}


//////////////////////////////////////////////////////////////////////////////////////////
//////////////////////////////////////////////////////////////////////////////////////////
//////////////////////////////////////////////////////////////////////////////////////////
//////////////////////////////////////////////////////////////////////////////////////////


qmc_potentials_squares::qmc_potentials_squares()
{
	N_nonzero_potential_eigenvalues=0;
		nonzero_potential_eigenvalues=new double[N_nonzero_potential_eigenvalues];
		N_RE_nonzero_eigenvector_elements=new int[N_nonzero_potential_eigenvalues];
		N_IM_nonzero_eigenvector_elements=new int[N_nonzero_potential_eigenvalues];
		RE_nonzero_eigenvector_elements=new double*[N_nonzero_potential_eigenvalues];
		IM_nonzero_eigenvector_elements=new double*[N_nonzero_potential_eigenvalues];
		true_index_RE_eigenvector_element=new int*[N_nonzero_potential_eigenvalues];
		true_index_IM_eigenvector_element=new int*[N_nonzero_potential_eigenvalues];

}

bool qmc_potentials_squares::dummy_format(general_lattice* Plat_in)
{
	//create some dummy file for potentials 

	char dummy_QMC_potentials_filename[1024];

	sprintf(dummy_QMC_potentials_filename,"%s/dummy_QMC_potentials.txt",_log_output_directory);
    FILE* dummy_QMC_potentials=fopen(dummy_QMC_potentials_filename, "w");
    fprintf(dummy_QMC_potentials, "0\n");
	fprintf(dummy_QMC_potentials, "3\n");
	fprintf(dummy_QMC_potentials, "0	-1.0 0.0		0 0		 0 0		0 0 0 0 		1.0 0.0		0.0		0 0 0 0		0 0 0 0		1.0 0.0		0.0	\n");
	fprintf(dummy_QMC_potentials, "1	-1.0 0.0		0 0		 0 0		0 0 0 0 		1.0 0.0		0.0		0 0 0 1		0 0 0 1		1.0 0.0		0.0\n");
	fprintf(dummy_QMC_potentials, "2	-1.0 0.0		0 0		 0 1		0 0 0 1 		1.0 0.0		0.0		0 0 0 1		0 0 0 1		1.0 0.0		0.0\n");
	fflush(dummy_QMC_potentials);
	fclose(dummy_QMC_potentials);


/*
0
3
0	-1.0 0.0		0 0		 0 0		0 0 0 0 		1.0 0.0		0.0		0 0 0 0		0 0 0 0		1.0 0.0		0.0		
1	-1.0 0.0		0 0		 0 0		0 0 0 0 		1.0 0.0		0.0		0 0 0 1		0 0 0 1		1.0 0.0		0.0
2	-1.0 0.0		0 0		 0 1		0 0 0 1 		1.0 0.0		0.0		0 0 0 1		0 0 0 1		1.0 0.0		0.0
*/

	dummy_QMC_potentials=fopen(dummy_QMC_potentials_filename, "r");
	FILE* potentials_out=fopen_my("POT_C1_placeholder.txt", "w");
	format(dummy_QMC_potentials, Plat_in, potentials_out);
	fclose(potentials_out);
	fclose(dummy_QMC_potentials);
	return true;
}


bool qmc_potentials_squares::format(FILE* file_input, general_lattice* Plat_in, FILE* log_file)
{
	if(!qmc_potentials_base::format(file_input, Plat_in, log_file))
	{
		fprintf(log_file, "ERROR during initial input\n");fflush(log_file);
		return false;
	}
	//definition of all nonzero eigenvalues of interaction matrix
	
		complex_square_dense_matrix eigenvectors_pot(potentials_matrix.size);
		complex_vector_dense  eigenvalues_pot(potentials_matrix.size);
		potentials_matrix.diagonalize(&eigenvectors_pot, &eigenvalues_pot);
		//finding amount of nonzero eigenvalues
		N_nonzero_potential_eigenvalues=0;
		for(int count_eigenval=0; count_eigenval<potentials_matrix.size; count_eigenval++)
		{
			if (fabs(eigenvalues_pot.get_element(count_eigenval).re)>_tolerance_zero_potential)
				N_nonzero_potential_eigenvalues++;
		}

		int nonzero_count=0;
		nonzero_potential_eigenvalues=new double[N_nonzero_potential_eigenvalues];
		N_RE_nonzero_eigenvector_elements=new int[N_nonzero_potential_eigenvalues];
		N_IM_nonzero_eigenvector_elements=new int[N_nonzero_potential_eigenvalues];
		RE_nonzero_eigenvector_elements=new double*[N_nonzero_potential_eigenvalues];
		IM_nonzero_eigenvector_elements=new double*[N_nonzero_potential_eigenvalues];
		true_index_RE_eigenvector_element=new int*[N_nonzero_potential_eigenvalues];
		true_index_IM_eigenvector_element=new int*[N_nonzero_potential_eigenvalues];
		

		for(int count_eigenval=0; count_eigenval<potentials_matrix.size; count_eigenval++)
		{
			if (fabs(eigenvalues_pot.get_element(count_eigenval).re)>_tolerance_zero_potential)
			{
				nonzero_potential_eigenvalues[nonzero_count]=eigenvalues_pot.get_element(count_eigenval).re;

				//finding amount of nonzero element in the eigenvector corresponding to current eigenvalue
				N_RE_nonzero_eigenvector_elements[nonzero_count]=0;
				for(int count_eigenvec=0; count_eigenvec<potentials_matrix.size; count_eigenvec++)
				{
					if(fabs(eigenvectors_pot.get_element(count_eigenvec,count_eigenval).re)>_tolerance_zero_potential)
						N_RE_nonzero_eigenvector_elements[nonzero_count]++;
				}
				N_IM_nonzero_eigenvector_elements[nonzero_count]=0;
				for(int count_eigenvec=0; count_eigenvec<potentials_matrix.size; count_eigenvec++)
				{
					if(fabs(eigenvectors_pot.get_element(count_eigenvec,count_eigenval).im)>_tolerance_zero_potential)
						N_IM_nonzero_eigenvector_elements[nonzero_count]++;
				}

				RE_nonzero_eigenvector_elements[nonzero_count]=new double[N_RE_nonzero_eigenvector_elements[nonzero_count]];
				true_index_RE_eigenvector_element[nonzero_count]=new int[N_RE_nonzero_eigenvector_elements[nonzero_count]];
				int nonzero_element_count=0;
				for(int count_eigenvec=0; count_eigenvec<potentials_matrix.size; count_eigenvec++)
				{
					if(fabs(eigenvectors_pot.get_element(count_eigenvec,count_eigenval).re)>_tolerance_zero_potential)
					{
						true_index_RE_eigenvector_element[nonzero_count][nonzero_element_count]=count_eigenvec;
						RE_nonzero_eigenvector_elements[nonzero_count][nonzero_element_count]=eigenvectors_pot.get_element(count_eigenvec,count_eigenval).re;
						nonzero_element_count++;
					}
				}

				IM_nonzero_eigenvector_elements[nonzero_count]=new double[N_IM_nonzero_eigenvector_elements[nonzero_count]];
				true_index_IM_eigenvector_element[nonzero_count]=new int[N_IM_nonzero_eigenvector_elements[nonzero_count]];
				nonzero_element_count=0;
				for(int count_eigenvec=0; count_eigenvec<potentials_matrix.size; count_eigenvec++)
				{
					if(fabs(eigenvectors_pot.get_element(count_eigenvec,count_eigenval).im)>_tolerance_zero_potential)
					{
						true_index_IM_eigenvector_element[nonzero_count][nonzero_element_count]=count_eigenvec;
						IM_nonzero_eigenvector_elements[nonzero_count][nonzero_element_count]=eigenvectors_pot.get_element(count_eigenvec,count_eigenval).im;
						nonzero_element_count++;
					}
				}
				//in order to have consistent convention regarding the sign of the eigenvector:
				if(RE_nonzero_eigenvector_elements[nonzero_count][0]<0.0)
				{
					for(int count_eigenvec=0; count_eigenvec<N_RE_nonzero_eigenvector_elements[nonzero_count]; count_eigenvec++)
						RE_nonzero_eigenvector_elements[nonzero_count][count_eigenvec]*=-1.0;

					for(int count_eigenvec=0; count_eigenvec<N_IM_nonzero_eigenvector_elements[nonzero_count]; count_eigenvec++)
						IM_nonzero_eigenvector_elements[nonzero_count][count_eigenvec]*=-1.0;

				}


				nonzero_count++;
			}
		}
		if(nonzero_count==0)
		{
			fprintf(log_file, "WARNING: no nonzero eigenvalues for interaction squares\n");fflush(log_file);
		}
	
	//definition of the spin structure


	//definition of the spin structure
	if(!are_spins_separated())
	{
		res_spin_str=spin_structure::single_det_no_symm;
		return true;
	}
	else
	{
		bool res_spin_analysis=are_spins_equal();//res_spin_sstr is automatically set in this function
		if(!res_spin_analysis)
		{
			fprintf(log_file, "ERROR during spin symmetry analysis\n");fflush(log_file);
			return false;
		}
	}

	return true;
}


qmc_potentials_squares::~qmc_potentials_squares()
{
		delete[] nonzero_potential_eigenvalues;
		for(int count_level=0; count_level<N_nonzero_potential_eigenvalues; count_level++)
		{
			delete[] RE_nonzero_eigenvector_elements[count_level];
			delete[] true_index_RE_eigenvector_element[count_level];

			delete[] IM_nonzero_eigenvector_elements[count_level];
			delete[] true_index_IM_eigenvector_element[count_level];
		}
		delete[] RE_nonzero_eigenvector_elements;
		delete[] true_index_RE_eigenvector_element;
		delete[] IM_nonzero_eigenvector_elements;
		delete[] true_index_IM_eigenvector_element;

		delete[] N_RE_nonzero_eigenvector_elements;
		delete[] N_IM_nonzero_eigenvector_elements;
}

void qmc_potentials_squares::print_potentials(FILE* file_out)
{
	qmc_potentials_base::print_potentials(file_out);
	{
		fprintf(file_out, "N_nonzero_potential_eigenvalues=%ld\n", N_nonzero_potential_eigenvalues);
		for(int count_eval=0; count_eval<N_nonzero_potential_eigenvalues; count_eval++)
		{
			fprintf(file_out, "Eigenvalue=%.15le\nN_RE_nonzero_eigenvector_elements=%d\n", nonzero_potential_eigenvalues[count_eval], N_RE_nonzero_eigenvector_elements[count_eval]);fflush(file_out);
			for(int count_in_evec=0; count_in_evec<N_RE_nonzero_eigenvector_elements[count_eval]; count_in_evec++)
			{
					double current_element=RE_nonzero_eigenvector_elements[count_eval][count_in_evec];
					complex op_element=all_operators[true_index_RE_eigenvector_element[count_eval][count_in_evec]].c;
					double op_shift=all_operators[true_index_RE_eigenvector_element[count_eval][count_in_evec]].b;
					int current_i=all_operators[true_index_RE_eigenvector_element[count_eval][count_in_evec]].orbital_index1;
					int current_j=all_operators[true_index_RE_eigenvector_element[count_eval][count_in_evec]].orbital_index2;
				fprintf(file_out, "\t%d    %.15le     %d  %d %.15le %.15le     %.15le\n", count_in_evec, current_element, current_i, current_j, op_element.re, op_element.im, op_shift );
				fflush(file_out);
			}


			fprintf(file_out, "Eigenvalue=%.15le\nN_IM_nonzero_eigenvector_elements=%d\n", nonzero_potential_eigenvalues[count_eval], N_IM_nonzero_eigenvector_elements[count_eval]);fflush(file_out);
			for(int count_in_evec=0; count_in_evec<N_IM_nonzero_eigenvector_elements[count_eval]; count_in_evec++)
			{
					double current_element=IM_nonzero_eigenvector_elements[count_eval][count_in_evec];
					complex op_element=all_operators[true_index_IM_eigenvector_element[count_eval][count_in_evec]].c;
					double op_shift=all_operators[true_index_IM_eigenvector_element[count_eval][count_in_evec]].b;
					int current_i=all_operators[true_index_IM_eigenvector_element[count_eval][count_in_evec]].orbital_index1;
					int current_j=all_operators[true_index_IM_eigenvector_element[count_eval][count_in_evec]].orbital_index2;
				fprintf(file_out, "\t%d    %.15le     %d  %d %.15le %.15le     %.15le\n", count_in_evec, current_element, current_i, current_j, op_element.re, op_element.im, op_shift );
				fflush(file_out);
			}
		}
	}
}


bool qmc_potentials_squares::Q_matrix(bool RE_or_IM, int index_eigenvalue, complex_square_dense_matrix* Q_matrix)
{
	int* N_nonzero_eigenvector_elements;
	double** nonzero_eigenvector_elements;
	int** true_index_eigenvector_element;

	if(RE_or_IM)
	{
		N_nonzero_eigenvector_elements=N_RE_nonzero_eigenvector_elements;
		nonzero_eigenvector_elements=RE_nonzero_eigenvector_elements;
		true_index_eigenvector_element=true_index_RE_eigenvector_element;
	}
	else
	{
		N_nonzero_eigenvector_elements=N_IM_nonzero_eigenvector_elements;
		nonzero_eigenvector_elements=IM_nonzero_eigenvector_elements;
		true_index_eigenvector_element=true_index_IM_eigenvector_element;
	}
	complex im1(0.0,1.0);
	bool flag_repetition=false;//true if there are operators with same matrix structure

	Q_matrix->format(2*(Plat_general->total_number_orbitals-Plat_general->number_vacancies));
	Q_matrix->set_to_zero();
	
	for(int count_in_evec=0; count_in_evec<N_nonzero_eigenvector_elements[index_eigenvalue]; count_in_evec++)
	{
		complex current_element=sqrt_c(nonzero_potential_eigenvalues[index_eigenvalue])*im1*nonzero_eigenvector_elements[index_eigenvalue][count_in_evec]*
			all_operators[true_index_eigenvector_element[index_eigenvalue][count_in_evec]].c;
		int current_i=all_operators[true_index_eigenvector_element[index_eigenvalue][count_in_evec]].orbital_index1;
		int current_j=all_operators[true_index_eigenvector_element[index_eigenvalue][count_in_evec]].orbital_index2;

		complex previous_element=Q_matrix->get_element(current_i, current_j);
		if(fabs(previous_element)>_TOLERANCE_ZERO_HOPPING)
			flag_repetition=true;
		Q_matrix->set_element(current_i, current_j, previous_element+current_element);
	
		if(current_i!=current_j)
		{
			//the same for hermitian element
			current_element=sqrt_c(nonzero_potential_eigenvalues[index_eigenvalue])*im1*nonzero_eigenvector_elements[index_eigenvalue][count_in_evec]*
					~all_operators[true_index_eigenvector_element[index_eigenvalue][count_in_evec]].c;
			current_i=all_operators[true_index_eigenvector_element[index_eigenvalue][count_in_evec]].orbital_index2;
			current_j=all_operators[true_index_eigenvector_element[index_eigenvalue][count_in_evec]].orbital_index1;
			//search for terms with same indexes
			complex previous_element=Q_matrix->get_element(current_i, current_j);
			if(fabs(previous_element)>_TOLERANCE_ZERO_HOPPING)
				flag_repetition=true;
			Q_matrix->set_element(current_i, current_j, previous_element+current_element);
		}
	}
	return flag_repetition;
}	




bool qmc_potentials_squares::are_spins_separated()//returns true if there are no spin-non-diagonal terms 
{
	int count_no_spin_non_diag_eval=0;
	for(int count_eval=0; count_eval<N_nonzero_potential_eigenvalues; count_eval++)
	{
		//formation of sparse matrixes Q_RE_k Q_IM_k for each k
		complex_square_dense_matrix Q_matrix_RE;
		bool flag_repetition_local=Q_matrix(true, count_eval, &Q_matrix_RE);		

		complex_square_dense_matrix Q_matrix_IM;
		flag_repetition_local=Q_matrix(false, count_eval, &Q_matrix_IM);		

		for(unsigned int orbital_index1=0; orbital_index1<Q_matrix_RE.size/2; orbital_index1++)
		for(unsigned int orbital_index2=0; orbital_index2<Q_matrix_RE.size/2; orbital_index2++)
		{
			if(fabs(Q_matrix_RE.get_element(orbital_index1+Q_matrix_RE.size/2, orbital_index2))>_TOLERANCE_ZERO_HOPPING
				|| fabs(Q_matrix_RE.get_element(orbital_index1, orbital_index2+Q_matrix_RE.size/2))>_TOLERANCE_ZERO_HOPPING
				|| fabs(Q_matrix_IM.get_element(orbital_index1+Q_matrix_IM.size/2, orbital_index2))>_TOLERANCE_ZERO_HOPPING
				|| fabs(Q_matrix_IM.get_element(orbital_index1, orbital_index2+Q_matrix_IM.size/2))>_TOLERANCE_ZERO_HOPPING)
			{
				return false;
			}	
		}
	}

	return true;
}



bool qmc_potentials_squares::are_spins_equal()
{
	int count_ord_symm_eval=0, count_conj_symm_eval=0;
	bool flag_repetition=false;		


	for(int count_eval=0; count_eval<N_nonzero_potential_eigenvalues; count_eval++)
	{
		//formation of sparse matrixes Q_RE_k Q_IM_k for each k

		complex_square_dense_matrix Q_matrix_RE;
		bool flag_repetition_local=Q_matrix(true, count_eval, &Q_matrix_RE);		
		if(flag_repetition_local)
		{
			flag_repetition=flag_repetition_local;
		}

		complex_square_dense_matrix Q_matrix_IM;
		flag_repetition_local=Q_matrix(false, count_eval, &Q_matrix_IM);		
		if(flag_repetition_local)
		{
			flag_repetition=flag_repetition_local;
		}
		//control for the absence of spin-non-diagonal elements
		for(unsigned int orbital_index1=0; orbital_index1<Q_matrix_RE.size/2; orbital_index1++)
		for(unsigned int orbital_index2=0; orbital_index2<Q_matrix_RE.size/2; orbital_index2++)
		{
			if(fabs(Q_matrix_RE.get_element(orbital_index1+Q_matrix_RE.size/2, orbital_index2))>_TOLERANCE_ZERO_HOPPING
				|| fabs(Q_matrix_RE.get_element(orbital_index1, orbital_index2+Q_matrix_RE.size/2))>_TOLERANCE_ZERO_HOPPING
				|| fabs(Q_matrix_IM.get_element(orbital_index1+Q_matrix_IM.size/2, orbital_index2))>_TOLERANCE_ZERO_HOPPING
				|| fabs(Q_matrix_IM.get_element(orbital_index1, orbital_index2+Q_matrix_IM.size/2))>_TOLERANCE_ZERO_HOPPING)
			{
				res_spin_str=spin_structure::single_det_no_symm;
				return false;
			}	
		}

		unsigned int count_ord_symm_evecRE=0, count_conj_symm_evecRE=0;
		unsigned int count_ord_symm_evecIM=0, count_conj_symm_evecIM=0;
		unsigned int count_nonzero_elementsRE=0;
		unsigned int count_nonzero_elementsIM=0;
		for(unsigned int orbital_index1=0; orbital_index1<Q_matrix_RE.size/2; orbital_index1++)
		for(unsigned int orbital_index2=0; orbital_index2<Q_matrix_RE.size/2; orbital_index2++)
		{
			if(fabs(  Q_matrix_RE.get_element(orbital_index1, orbital_index2)) >_TOLERANCE_ZERO_HOPPING)
				 count_nonzero_elementsRE++;

			if(  fabs(  Q_matrix_RE.get_element(orbital_index1, orbital_index2)-Q_matrix_RE.get_element(orbital_index1+Q_matrix_RE.size/2, orbital_index2+Q_matrix_RE.size/2) )<_TOLERANCE_ZERO_HOPPING
			&& fabs(  Q_matrix_RE.get_element(orbital_index1, orbital_index2)) >_TOLERANCE_ZERO_HOPPING )
				count_ord_symm_evecRE++;
			
			if(  fabs(  Q_matrix_RE.get_element(orbital_index1, orbital_index2)- ~Q_matrix_RE.get_element(orbital_index1+Q_matrix_RE.size/2, orbital_index2+Q_matrix_RE.size/2) )<_TOLERANCE_ZERO_HOPPING
			&& fabs(  Q_matrix_RE.get_element(orbital_index1, orbital_index2))> _TOLERANCE_ZERO_HOPPING )
				count_conj_symm_evecRE++;
		}



		for(unsigned int orbital_index1=0; orbital_index1<Q_matrix_RE.size/2; orbital_index1++)
		for(unsigned int orbital_index2=0; orbital_index2<Q_matrix_RE.size/2; orbital_index2++)
		{
			if(fabs(  Q_matrix_IM.get_element(orbital_index1, orbital_index2)) >_TOLERANCE_ZERO_HOPPING)
				 count_nonzero_elementsIM++;

			if(  fabs(  Q_matrix_IM.get_element(orbital_index1, orbital_index2)-Q_matrix_IM.get_element(orbital_index1+Q_matrix_IM.size/2, orbital_index2+Q_matrix_IM.size/2) )<_TOLERANCE_ZERO_HOPPING
			&& fabs(  Q_matrix_IM.get_element(orbital_index1, orbital_index2))> _TOLERANCE_ZERO_HOPPING )
				count_ord_symm_evecIM++;
			if(  fabs(  Q_matrix_IM.get_element(orbital_index1, orbital_index2)- ~Q_matrix_IM.get_element(orbital_index1+Q_matrix_IM.size/2, orbital_index2+Q_matrix_IM.size/2) )<_TOLERANCE_ZERO_HOPPING
			&&  fabs(  Q_matrix_IM.get_element(orbital_index1, orbital_index2))> _TOLERANCE_ZERO_HOPPING )
				count_conj_symm_evecIM++;
		}



		if(count_ord_symm_evecRE==count_nonzero_elementsRE && count_ord_symm_evecIM==count_nonzero_elementsIM)
		{
			count_ord_symm_eval++;
		}
		else if(count_conj_symm_evecRE==count_nonzero_elementsRE && count_conj_symm_evecIM==count_nonzero_elementsIM)
		{
			count_conj_symm_eval++;
		}
		else
		{
			res_spin_str=spin_structure::double_non_symm_det;
			return true;
		}
		//NOTE: if all elements of Q matrix appear to be zero, both ordinary and conjugated counter will increase
	}


	if(count_ord_symm_eval==N_nonzero_potential_eigenvalues)
	{
			res_spin_str=spin_structure::single_det_up_det_down;
			return true;
	}
	else if(count_conj_symm_eval==N_nonzero_potential_eigenvalues)
	{
			res_spin_str=spin_structure::single_det_up_det_down_conj;
			return true;
	}

		
	res_spin_str=spin_structure::double_non_symm_det;
	return true;
		
			
}





//////////////////////////////////////////////////////////////////////////////////////////
//////////////////////////////////////////////////////////////////////////////////////////
//////////////////////////////////////////////////////////////////////////////////////////
//////////////////////////////////////////////////////////////////////////////////////////



qmc_potentials_matrix::qmc_potentials_matrix()
{
	;
}


bool qmc_potentials_matrix::format(FILE* file_input, general_lattice* Plat_in, FILE* log_file)
{
	if(!qmc_potentials_base::format(file_input, Plat_in, log_file))
	{
		fprintf(log_file, "ERROR during initial input\n");fflush(log_file);
		return false;
	}

		complex_square_dense_matrix eigenvectors_pot(potentials_matrix.size);
		complex_vector_dense  eigenvalues_pot(potentials_matrix.size);
		potentials_matrix.diagonalize(&eigenvectors_pot, &eigenvalues_pot);


		fprintf(log_file, "Eigenvalues list:\n");
		int count_positive_eigenval=0, count_negative_eigenval=0, count_zero_eigenval=0;
		for(int count_eigenval=0; count_eigenval<potentials_matrix.size; count_eigenval++)
		{
			fprintf(log_file, "%d\t%.15le\n", count_eigenval,eigenvalues_pot.get_element(count_eigenval) );fflush(log_file);
			if(fabs(eigenvalues_pot.get_element(count_eigenval).re)>_tolerance_zero_potential)
			{
				if(eigenvalues_pot.get_element(count_eigenval).re>0.0)
					count_positive_eigenval++;
				else
					count_negative_eigenval++;
			}
			else
				count_zero_eigenval++;
		}
		fprintf(log_file, "\n\n");fflush(log_file);
		if(count_positive_eigenval>0 && count_negative_eigenval>0)
		{
			flag_all_positive=0;
			fprintf(log_file, "ERROR: mixture of positive and negative eigenvalues\n");fflush(log_file);
			return false;
		}
		else if(count_positive_eigenval>0 && count_negative_eigenval==0)
			flag_all_positive=1;
		else if(count_positive_eigenval==0 && count_negative_eigenval>0)
			flag_all_positive=-1;
		else
		{
			flag_all_positive=1;
			fprintf(log_file, "WARNING: No nonzero eigenvalues of potential matrix\n");fflush(log_file);
		}

		flag_real_calc();

		if(!are_spins_separated())
		{
			res_spin_str=spin_structure::single_det_no_symm;
			flag_plus_minus=0;
			return true;
		}
		else
		{
			bool res_add_flags=flag_plus_minus_calc();//calculation of flag_plus_minus (with possible sorting of potentials and operators)
			bool res_spin_analysis=are_spins_equal();//res_spin_str  is  automatically set in this function
			if(!res_spin_analysis)
			{
				flag_all_positive=-10;
				fprintf(log_file, "ERROR during spin symmetry analysis\n");fflush(log_file);
				return false;
			}
		}
	return true;
}


qmc_potentials_matrix::~qmc_potentials_matrix()
{
	;
}



bool qmc_potentials_matrix::are_spins_separated()//returns true if there are no spin-non-diagonal terms 
{
	if(!flag_init)
		return false;
	bool res=true;
	for(long int count_operators=0; count_operators<potentials_matrix.size; count_operators++)
	{
		if(Plat_general->array_of_spin_orbitals[Plat_general->index_spin_orbital(all_operators[count_operators].orbital_index1)].spin!=Plat_general->array_of_spin_orbitals[Plat_general->index_spin_orbital(all_operators[count_operators].orbital_index2)].spin)
		{
			res=false;break;
		}
	}
	return res;
}


void qmc_potentials_matrix::flag_real_calc()
{
	flag_real=true;			
	for(int operator_count1=0; operator_count1<potentials_matrix.size;operator_count1++)
	for(int operator_count2=0; operator_count2<potentials_matrix.size;operator_count2++)
	{
		if(fabs(potentials_matrix.get_element(operator_count1, operator_count2).im)>_tolerance_zero_potential)
		{    
			flag_real=false;break;
		}
	}

}




bool qmc_potentials_matrix::flag_plus_minus_calc()
{
		
			if(potentials_matrix.size%2!=0)
			{
				flag_plus_minus=0;
				return false;				
			}
			flag_plus_minus=0;

			
			complex_square_dense_matrix potentials_matrix_up_down(potentials_matrix.size);
			bilinear_operator* all_operators_up=new bilinear_operator[potentials_matrix.size/2];
			bilinear_operator* all_operators_down=new bilinear_operator[potentials_matrix.size/2];
			int* past_index_up=new int[potentials_matrix.size/2];
			int* past_index_down=new int[potentials_matrix.size/2];
			//arrange operators in spin-up and spin-down groups
			int count_up=0, count_down=0;
			{
				
				for(int operator_count=0; operator_count<potentials_matrix.size;operator_count++)
				{
					if(Plat_general->array_of_spin_orbitals[Plat_general->index_spin_orbital(all_operators[operator_count].orbital_index1)].spin && Plat_general->array_of_spin_orbitals[Plat_general->index_spin_orbital(all_operators[operator_count].orbital_index2)].spin )
					{
						all_operators_up[count_up]=all_operators[operator_count];
						past_index_up[count_up]=operator_count;
						count_up++;
					}
					else if(!Plat_general->array_of_spin_orbitals[Plat_general->index_spin_orbital(all_operators[operator_count].orbital_index1)].spin && !Plat_general->array_of_spin_orbitals[Plat_general->index_spin_orbital(all_operators[operator_count].orbital_index2)].spin )
					{
						all_operators_down[count_down]=all_operators[operator_count];
						past_index_down[count_down]=operator_count;
						count_down++;						
					}
					else
					{
						flag_plus_minus=0;
						delete[] all_operators_up;
						delete[] all_operators_down;
						delete[] past_index_up;
						delete[] past_index_down;
						return false;	
					}

				} 
				
			}
			if(count_up!=potentials_matrix.size/2 || count_down!=potentials_matrix.size/2)
			{
						flag_plus_minus=0;
						delete[] all_operators_up;
						delete[] all_operators_down;
						delete[] past_index_up;
						delete[] past_index_down;
						return false;		
			}
			//rearrange matrix of potentials
			{
				for(int operator_count1=0; operator_count1<potentials_matrix.size;operator_count1++)
				for(int operator_count2=0; operator_count2<potentials_matrix.size;operator_count2++)
				{
					int index1=operator_count1<potentials_matrix.size/2? past_index_up[operator_count1]  :  past_index_down[operator_count1-potentials_matrix.size/2];
					int index2=operator_count2<potentials_matrix.size/2? past_index_up[operator_count2]  :  past_index_down[operator_count2-potentials_matrix.size/2];
					potentials_matrix_up_down.set_element(operator_count1, operator_count2,potentials_matrix.get_element(index1, index2));
				}

			}
			//check symmetry of matrix of interactions - diagonal blocks
			{
				bool flag_success=true;
				for(int operator_count1=0; operator_count1<potentials_matrix.size/2;operator_count1++)
				for(int operator_count2=0; operator_count2<potentials_matrix.size/2;operator_count2++)
				{
					if(fabs(potentials_matrix_up_down.get_element(operator_count1, operator_count2) - 
							potentials_matrix_up_down.get_element(operator_count1+potentials_matrix.size/2, operator_count2+potentials_matrix.size/2))>_tolerance_zero_potential )
					{
						flag_success=false;
						break;
					}
				}
				if(flag_success==false)
				{
						flag_plus_minus=0;
						delete[] all_operators_up;
						delete[] all_operators_down;
						delete[] past_index_up;
						delete[] past_index_down;
						return false;		
				}
			}
			//check symmetry of matrix of interactions - non-diagonal blocks
			{
				int count_plus=0, count_minus=0;
				for(int operator_count1=0; operator_count1<potentials_matrix.size/2;operator_count1++)
				for(int operator_count2=0; operator_count2<potentials_matrix.size/2;operator_count2++)
				{
					complex element1=potentials_matrix_up_down.get_element(operator_count1, operator_count2);
					complex element2=potentials_matrix_up_down.get_element(operator_count1, operator_count2+potentials_matrix.size/2);

					
						if(fabs(element1-element2)<_tolerance_zero_potential)
						{
							count_plus++;

						}
						if(fabs(element1+element2)<_tolerance_zero_potential)
						{
							count_minus++;

						}
				}
				if(count_plus==potentials_matrix.size*potentials_matrix.size/4 || count_minus==potentials_matrix.size*potentials_matrix.size/4)
				{
				    
				    if(count_plus==potentials_matrix.size*potentials_matrix.size/4)
						flag_plus_minus=1;
				    else if(count_minus==potentials_matrix.size*potentials_matrix.size/4)	
						flag_plus_minus=-1;
				
				    
				}
				else
				{
						flag_plus_minus=0;
						delete[] all_operators_up;
						delete[] all_operators_down;
						delete[] past_index_up;
						delete[] past_index_down;
						return false;		
				}
			}	
			//rewriting potentials matrix and all_operators in spin-up - spin-down order
			if(flag_plus_minus!=0)
			{
				for(int operator_count1=0; operator_count1<potentials_matrix.size;operator_count1++)
				for(int operator_count2=0; operator_count2<potentials_matrix.size;operator_count2++)
				{
					potentials_matrix.set_element(operator_count1, operator_count2, potentials_matrix_up_down.get_element(operator_count1, operator_count2));
				}
				for(int operator_count1=0; operator_count1<potentials_matrix.size;operator_count1++)
				{
					all_operators[operator_count1]=  operator_count1>=potentials_matrix.size/2 ? all_operators_down[operator_count1-potentials_matrix.size/2]  : all_operators_up[operator_count1];
					all_operators[operator_count1].unique_operator_index=operator_count1;
				}
			}
				delete[] all_operators_up;
				delete[] all_operators_down;
				delete[] past_index_up;
				delete[] past_index_down;
				return true;

}



bool qmc_potentials_matrix::are_spins_equal()
{
			if(potentials_matrix.size%2!=0)
			{
				res_spin_str=spin_structure::double_non_symm_det;
				return true;				
			}
			bool flag_failure=false;
			
			complex_square_dense_matrix potentials_matrix_up_down(potentials_matrix.size);
			bilinear_operator* all_operators_up=new bilinear_operator[potentials_matrix.size/2];
			bilinear_operator* all_operators_down=new bilinear_operator[potentials_matrix.size/2];
			int* past_index_up=new int[potentials_matrix.size/2];
			int* past_index_down=new int[potentials_matrix.size/2];
			bool* operator_taken=new bool[potentials_matrix.size];

			for(int count_op_taken=0; count_op_taken<potentials_matrix.size; count_op_taken++)
				operator_taken[count_op_taken]=false;
			//arrange operators in spin-up and spin-down groups
			int count_up=0, count_down=0;
			{
				
				for(int operator_count=0; operator_count<potentials_matrix.size;operator_count++)
				{
					if(Plat_general->array_of_spin_orbitals[Plat_general->index_spin_orbital(all_operators[operator_count].orbital_index1)].spin && Plat_general->array_of_spin_orbitals[Plat_general->index_spin_orbital(all_operators[operator_count].orbital_index2)].spin )
					{
						all_operators_up[count_up]=all_operators[operator_count];
						past_index_up[count_up]=operator_count;
						count_up++;
						//search for similar spin-down operator (there should be unique 1-1 correspondence)
						bool spin_down_op_found=false;
						for(int operator_count_check=0; operator_count_check<potentials_matrix.size;operator_count_check++)
						{
							if( relaxed_comparison( &(all_operators[operator_count_check]), &(all_operators[operator_count]), Plat_general)!=0 
								&& !(Plat_general->array_of_spin_orbitals[Plat_general->index_spin_orbital(all_operators[operator_count_check].orbital_index1)].spin) && !(Plat_general->array_of_spin_orbitals[Plat_general->index_spin_orbital(all_operators[operator_count_check].orbital_index2)].spin)
								&& !operator_taken[operator_count_check] )
							{
								all_operators_down[count_down]=all_operators[operator_count_check];
								past_index_down[count_down]=operator_count_check;
								operator_taken[operator_count_check]=true;
								spin_down_op_found=true;
								count_down++;
								break;
							}

						}
						if(!spin_down_op_found)
						{
							flag_failure=true;
							break;
						}
						
					} 
				}
			}
			if(flag_failure || count_up!=potentials_matrix.size/2 || count_down!=potentials_matrix.size/2)
			{
				delete[] all_operators_up;
				delete[] all_operators_down;
				delete[] past_index_up;
				delete[] past_index_down;	
				delete[] operator_taken;			
				res_spin_str=spin_structure::double_non_symm_det;
				return true;	
			}
			//rearrange matrix of potentials
			{
				for(int operator_count1=0; operator_count1<potentials_matrix.size;operator_count1++)
				for(int operator_count2=0; operator_count2<potentials_matrix.size;operator_count2++)
				{
					int index1=operator_count1<potentials_matrix.size/2? past_index_up[operator_count1]  :  past_index_down[operator_count1-potentials_matrix.size/2];
					int index2=operator_count2<potentials_matrix.size/2? past_index_up[operator_count2]  :  past_index_down[operator_count2-potentials_matrix.size/2];
					potentials_matrix_up_down.set_element(operator_count1, operator_count2,potentials_matrix.get_element(index1, index2));
				}

			}
			//check symmetry of matrix of interactions - diagonal blocks
			{
				bool flag_success=true;
				for(int operator_count1=0; operator_count1<potentials_matrix.size/2;operator_count1++)
				for(int operator_count2=0; operator_count2<potentials_matrix.size/2;operator_count2++)
				{
					if(fabs(potentials_matrix_up_down.get_element(operator_count1, operator_count2) - 
							potentials_matrix_up_down.get_element(operator_count1+potentials_matrix.size/2, operator_count2+potentials_matrix.size/2))>_tolerance_zero_potential )
					{
						flag_success=false;
						break;
					}
				}
				if(flag_success==false)
				{
					delete[] all_operators_up;
					delete[] all_operators_down;
					delete[] past_index_up;
					delete[] past_index_down;	
					delete[] operator_taken;			
					res_spin_str=spin_structure::double_non_symm_det;
					return true;	
				}
			}
			//check symmetry of matrix of interactions - non-diagonal blocks
			int result_symm=0;//0 - no symmetry; -1-conj symmetry; 1 - symmetry
			{
				int count_conj=0, count_ord=0;
				int count_plus=0, count_minus=0;
				for(int operator_count1=0; operator_count1<potentials_matrix.size/2;operator_count1++)
				for(int operator_count2=0; operator_count2<potentials_matrix.size/2;operator_count2++)
				{
					complex element1=potentials_matrix_up_down.get_element(operator_count1, operator_count2);
					complex element2=potentials_matrix_up_down.get_element(operator_count1, operator_count2+potentials_matrix.size/2);

					if(flag_all_positive==1)
					{
						complex im1(0.0,1.0);
						if(fabs(element1-element2)<_tolerance_zero_potential)
						{
							count_plus++;
							if(fabs(im1*all_operators_up[operator_count1].c - im1*all_operators_down[operator_count1].c)<_tolerance_zero_potential)
								count_ord++;
							else if(fabs(im1*all_operators_up[operator_count1].c + im1 * ~all_operators_down[operator_count1].c)<_tolerance_zero_potential)
								count_conj++;
						}
						if(fabs(element1+element2)<_tolerance_zero_potential)
						{
							count_minus++;
							if(fabs(im1*all_operators_up[operator_count1].c + im1*all_operators_down[operator_count1].c)<_tolerance_zero_potential)
								count_ord++;
							else if(fabs(im1*all_operators_up[operator_count1].c - im1 * ~all_operators_down[operator_count1].c)<_tolerance_zero_potential)
								count_conj++;
						}

					}
					else if (flag_all_positive==-1)
					{
						if(fabs(element1-element2)<_tolerance_zero_potential)
						{
							count_plus++;
							if(fabs(all_operators_up[operator_count1].c - all_operators_down[operator_count1].c)<_tolerance_zero_potential)
								count_ord++;
							else if(fabs(all_operators_up[operator_count1].c - ~all_operators_down[operator_count1].c)<_tolerance_zero_potential)
								count_conj++;
						}
						if(fabs(element1+element2)<_tolerance_zero_potential)
						{
							count_minus++;
							if(fabs(all_operators_up[operator_count1].c + all_operators_down[operator_count1].c)<_tolerance_zero_potential)
								count_ord++;
							else if(fabs(all_operators_up[operator_count1].c + ~all_operators_down[operator_count1].c)<_tolerance_zero_potential)
								count_conj++;
						}
					}
					else
					{
						break;
					}
				}
				if(count_plus==potentials_matrix.size*potentials_matrix.size/4 || count_minus==potentials_matrix.size*potentials_matrix.size/4)
				{
				    if (count_ord==potentials_matrix.size*potentials_matrix.size/4)
					result_symm=1;
				    else if(count_conj==potentials_matrix.size*potentials_matrix.size/4)
					result_symm=-1;
				    else
					result_symm=0;

				
				    
				}
				else
					result_symm=0;
			}	
			//rewriting potentials matrix and all_operators in spin-up - spin-down order
			if(result_symm!=0)
			{
				for(int operator_count1=0; operator_count1<potentials_matrix.size;operator_count1++)
				for(int operator_count2=0; operator_count2<potentials_matrix.size;operator_count2++)
				{
					potentials_matrix.set_element(operator_count1, operator_count2, potentials_matrix_up_down.get_element(operator_count1, operator_count2));
				}
				for(int operator_count1=0; operator_count1<potentials_matrix.size;operator_count1++)
				{
					all_operators[operator_count1]=  operator_count1>=potentials_matrix.size/2 ? all_operators_down[operator_count1-potentials_matrix.size/2]  : all_operators_up[operator_count1];
					all_operators[operator_count1].unique_operator_index=operator_count1;
				}
			}
			delete[] all_operators_up;
			delete[] all_operators_down;
			delete[] past_index_up;
			delete[] past_index_down;	
			delete[] operator_taken;	
			
			if(result_symm==1)
			{
				res_spin_str=spin_structure::single_det_up_det_down;
				return true;
			}
			else if(result_symm==-1)
			{
				res_spin_str=spin_structure::single_det_up_det_down_conj;
				return true;
			}
			else
			{
				res_spin_str=spin_structure::double_non_symm_det;
				return true;
			}




}





void qmc_potentials_matrix::print_potentials(FILE* file_out)
{	
	qmc_potentials_base::print_potentials(file_out);

	fprintf(file_out, "flag_plus_minus=%d\n", flag_plus_minus);
	fprintf(file_out, "flag_real=%d\n", flag_real);
	fprintf(file_out, "flag_all_positive=%d\n", flag_all_positive);fflush(file_out);

}




