#include "observables/operators.h"
#include "observables/current_correlator.h"
#include "QMC/qmc_openmp.h"

int current_correlator::object_count=0; 

current_correlator::current_correlator(general_lattice* Plat_in, double beta_in)
{
	Plat=Plat_in;
	beta=beta_in;
	flag_data_prepared=false;
	local_spin_symmetry=false;
	char filename[1024];
	sprintf(filename, "current_correlator_log%d.txt", object_count);
	current_log_file=fopen_my(filename, "w");
	object_count++;
}

current_correlator::~current_correlator()
{
	if(flag_data_prepared)
	{
		gsl_matrix_complex_free(current_matrixA);
		gsl_matrix_complex_free(current_matrixB);
		gsl_matrix_complex_free(wavefunctions);
		gsl_vector_free(spectrum);

		delete[] elements_Ja;
		delete[] elements_Jb;
		delete[] Ja_1st_index;
		delete[] Ja_2nd_index;
		delete[] Jb_1st_index;
		delete[] Jb_2nd_index;

	}
	fclose(current_log_file);
}



//the hamiltonian should be already diagonalized
bool current_correlator::prepare_for_computation(int index_pair) //prepares eugenvalues and eigenvectors of TB Hamiltonian, 
//also reads the construction of the current from the structures stored in irregular operators in TB_operators_observables
{
	if(index_pair<0 || index_pair>=TB_operators_observables.N_corr_irregular)
	{
		flag_data_prepared=false;
		return false;
	}

	//definition of the spin symmetry
	if(!Plat->spin_symmetry_detection())
	{
		local_spin_symmetry=false;
		fprintf(current_log_file, "Non-spin-symmetrical Hamiltonian\n");
	}
	else
	{
		local_spin_symmetry=true;
		//checking spin symmetry of current matrixes
		for( int operator_index=0; operator_index<2; operator_index++)
		{
			irregular_2el_operator* P_opA;
			int number_current_linksA;
			if(operator_index==0)
			{
				P_opA=&(TB_operators_observables.irreg_time_obs_op_list[TB_operators_observables.corr_irreg_op1_list[index_pair]]);
				number_current_linksA=P_opA->link_list.size();
			}
			else
			{
				P_opA=&(TB_operators_observables.irreg_time_obs_op_list[TB_operators_observables.corr_irreg_op2_list[index_pair]]);
				number_current_linksA=P_opA->link_list.size();
			}

			for(int count_link=0;count_link<number_current_linksA;count_link++)
			{
				if(Plat->array_of_spin_orbitals[P_opA->link_list[count_link].index1_full].spin != Plat->array_of_spin_orbitals[P_opA->link_list[count_link].index2_full].spin)
				{
					local_spin_symmetry=false;
					fprintf(current_log_file, "Hopping between spins in current\n");
					break;
				}
				else
				{
					local_spin_symmetry=false;
					for(int count_link1=0;count_link1<number_current_linksA;count_link1++)
					{
						if( Plat->array_of_spin_orbitals[P_opA->link_list[count_link1].index1_full] % Plat->array_of_spin_orbitals[P_opA->link_list[count_link].index1_full]
							&& Plat->array_of_spin_orbitals[P_opA->link_list[count_link1].index2_full] % Plat->array_of_spin_orbitals[P_opA->link_list[count_link].index2_full]
							&& Plat->array_of_spin_orbitals[P_opA->link_list[count_link1].index1_full].spin!=Plat->array_of_spin_orbitals[P_opA->link_list[count_link].index1_full].spin
							&& Plat->array_of_spin_orbitals[P_opA->link_list[count_link1].index2_full].spin!=Plat->array_of_spin_orbitals[P_opA->link_list[count_link].index2_full].spin
							&& fabs(P_opA->link_list[count_link].J - P_opA->link_list[count_link1].J)<_TOLERANCE_ZERO_HOPPING)
						{
							local_spin_symmetry=true;
						}
					}
					if(!local_spin_symmetry)
					{
						fprintf(current_log_file, "Different hoppings in spin and spin down sectors in current\n");
						break;					
					}
				}
			
			}
		}
	}
	fprintf(current_log_file, "\nlocal_spin_symmetry %d\n", local_spin_symmetry);fflush(current_log_file);

	{
		if(local_spin_symmetry)
		{
			matrix_size=Plat->total_number_orbitals-Plat->number_vacancies; //we need only spin-up Hamiltonian
		}
		else
		{
			matrix_size=2*(Plat->total_number_orbitals-Plat->number_vacancies); 
		}
		fprintf(current_log_file, "matrix_size=%d\n", matrix_size);fflush(current_log_file);
		current_matrixA=gsl_matrix_complex_calloc(matrix_size, matrix_size);
		current_matrixB=gsl_matrix_complex_calloc(matrix_size, matrix_size);
		wavefunctions=gsl_matrix_complex_calloc(matrix_size, matrix_size);
		spectrum=gsl_vector_calloc(matrix_size);

		if(local_spin_symmetry)
		{
			Plat->spin_up_wavefunctions (wavefunctions, spectrum);
		}
		else
		{
			gsl_matrix_complex_memcpy(wavefunctions, Plat->wavefunctions);
			gsl_vector_memcpy(spectrum, Plat->spectrum);
		}

		fprintf(current_log_file, "\n++++++++++++++++\nspectrum:\n");
		for(int count1=0;count1<matrix_size;count1++)
		{
			fprintf(current_log_file, "%.15le\n", gsl_vector_get(spectrum, count1));
		}

		fprintf(current_log_file, "\n++++++++++++++++\nTwo lowest wavefunctions:\n#X\tY\tZ\tWF1\tWF2\n");
		for(int count1=0;count1<matrix_size;count1++)
		{
			complex wf1=complex(GSL_REAL(gsl_matrix_complex_get(wavefunctions,count1,0)), 
										GSL_IMAG(gsl_matrix_complex_get(wavefunctions,count1,0)));

			complex wf2=complex(GSL_REAL(gsl_matrix_complex_get(wavefunctions,count1,1)), 
										GSL_IMAG(gsl_matrix_complex_get(wavefunctions,count1,1)));

			int orbital_count=Plat->index_spin_orbital(count1);

   			fprintf(current_log_file,"%.15le\t%.15le\t%.15le\t", 
    	    Plat->array_of_spin_orbitals[orbital_count].cart_x, Plat->array_of_spin_orbitals[orbital_count].cart_y,
    	    Plat->array_of_spin_orbitals[orbital_count].cart_z);
			fprintf(current_log_file,"%.15le\t%.15le\t%.15le\t%.15le\t",fabs(wf1),phase(wf1),fabs(wf2),phase(wf2));
			fprintf(current_log_file, "\n");fflush(current_log_file);
			fflush(current_log_file);
		}


		//construction of current matrix
		{
			fprintf(current_log_file, "\n++++++++++++++++\nconstruction of current matrix\n");fflush(current_log_file);

			for(int count1=0;count1<matrix_size;count1++)
			for(int count2=0;count2<matrix_size;count2++)
			{
				gsl_complex buffer;
		    	GSL_SET_COMPLEX(&buffer,0.0,0.0);
		    	gsl_matrix_complex_set(current_matrixA,count1,count2,buffer);
		    	gsl_matrix_complex_set(current_matrixB,count1,count2,buffer);
			}
			int number_current_linksA=0;
			int number_current_linksB=0;
			bool non_symmetrical_input=false;


			if(TB_operators_observables.corr_irreg_op1_list[index_pair]!=TB_operators_observables.corr_irreg_op2_list[index_pair])
				non_symmetrical_input=true;

			if( (TB_operators_observables.corr_irreg_op1_list[index_pair]<0 || TB_operators_observables.corr_irreg_op1_list[index_pair]>=TB_operators_observables.N_irregular)
			|| (TB_operators_observables.corr_irreg_op2_list[index_pair]<0 || TB_operators_observables.corr_irreg_op2_list[index_pair]>=TB_operators_observables.N_irregular) )
			{
				fprintf(current_log_file, "Wrong indexing of operators in pairs\n");
					flag_data_prepared=false;
					return false;
			}

			irregular_2el_operator* P_opA=&(TB_operators_observables.irreg_time_obs_op_list[TB_operators_observables.corr_irreg_op1_list[index_pair]]);
			irregular_2el_operator* P_opB=&(TB_operators_observables.irreg_time_obs_op_list[TB_operators_observables.corr_irreg_op2_list[index_pair]]);

			//TODO only non-Coper correlators are computed for now
			if(P_opA->is_cooper || P_opB->is_cooper)
			{
				fprintf(current_log_file, "SC (Cooper) operators are not implemented yet in TB code \n");
					flag_data_prepared=false;
					return false;
			}

			number_current_linksA=P_opA->link_list.size();
			number_current_linksB=P_opB->link_list.size();
			
			if(non_symmetrical_input)
			{
				//current_matrixA and current_matrixB are different
				fprintf(current_log_file, "Nonsymmetrical correlator\n");
				fprintf(current_log_file, "number_linksA=%d number_links_B=%d\n", number_current_linksA, number_current_linksB);
			}
			else
			{
				//current_matrixA and current_matrixB are same
				fprintf(current_log_file, "Symmetrical correlator\n");
				fprintf(current_log_file, "number_linksA=%d number_links_B=%d\n", number_current_linksA, number_current_linksB);
			}
			fflush(current_log_file);
			for(int count_link=0;count_link<number_current_linksA;count_link++)
			{

		    	
				//TODO remove for other types of spin symmetries
				if(local_spin_symmetry && (!(Plat->array_of_spin_orbitals[P_opA->link_list[count_link].index1_full].spin) ||  !(Plat->array_of_spin_orbitals[P_opA->link_list[count_link].index2_full].spin)))
				{
					fprintf(current_log_file, "A op: Non equal spins OR both spins down\n");fflush(current_log_file);
					continue;
				}
				if((Plat->array_of_spin_orbitals[P_opA->link_list[count_link].index1_full].vacancy) ||  (Plat->array_of_spin_orbitals[P_opA->link_list[count_link].index2_full].vacancy))
				{
					fprintf(current_log_file, "A op: one of sites is vacant\n");fflush(current_log_file);
					continue;
				}

				
				int full_index_start=P_opA->link_list[count_link].index1_full;
		    	int full_index_stop=P_opA->link_list[count_link].index2_full;

		    	fprintf(current_log_file, "\n\ncount_link=%d\n", count_link);
		    	fprintf(current_log_file, "Start orbital:\n");
		    	Plat->array_of_spin_orbitals[full_index_start].print_spin_orbital(current_log_file);
		    	fprintf(current_log_file, "Stop orbital:\n");
		    	Plat->array_of_spin_orbitals[full_index_stop].print_spin_orbital(current_log_file);


		    	{
		    		int index_ham_start=Plat->array_of_spin_orbitals[full_index_start].index_inside_Hamiltonian;
		    		int index_ham_stop=Plat->array_of_spin_orbitals[full_index_stop].index_inside_Hamiltonian;

		    		{
		    			gsl_complex buffer;
		    			complex current_coefficient=P_opA->link_list[count_link].J;
						
		    			GSL_SET_COMPLEX(&buffer,current_coefficient.re,current_coefficient.im);
		    			gsl_matrix_complex_set(current_matrixA,index_ham_start,index_ham_stop,buffer);
		    			if(!non_symmetrical_input)
		    				gsl_matrix_complex_set(current_matrixB,index_ham_start,index_ham_stop,buffer);

		    			fprintf(current_log_file, "link added with coefficient: %.15le+I %.15le\n", current_coefficient.re, current_coefficient.im);fflush(current_log_file);

		    		}
		    	}

			}
			if(non_symmetrical_input)
			{
				fprintf(current_log_file, "\n\n\nInput of operatorB\n");


				for(int count_link=0;count_link<number_current_linksB;count_link++)
				{

					if(local_spin_symmetry && (!(Plat->array_of_spin_orbitals[P_opB->link_list[count_link].index1_full].spin) ||  !(Plat->array_of_spin_orbitals[P_opB->link_list[count_link].index1_full].spin)))
					{
						fprintf(current_log_file, "B op: Non equal spins OR both spins down\n");fflush(current_log_file);
						continue;
					}
					if((Plat->array_of_spin_orbitals[P_opB->link_list[count_link].index1_full].vacancy) ||  (Plat->array_of_spin_orbitals[P_opB->link_list[count_link].index1_full].vacancy))
					{
						fprintf(current_log_file, "B op: one of sites is vacant\n");fflush(current_log_file);
						continue;
					}
					int full_index_start=P_opB->link_list[count_link].index1_full;
		    		int full_index_stop=P_opB->link_list[count_link].index2_full;
		
		    		fprintf(current_log_file, "\n\ncount_link=%d\n", count_link);
		    		fprintf(current_log_file, "Start orbital:\n");
		    		Plat->array_of_spin_orbitals[full_index_start].print_spin_orbital(current_log_file);
		    		fprintf(current_log_file, "Stop orbital:\n");
		    		Plat->array_of_spin_orbitals[full_index_stop].print_spin_orbital(current_log_file);

		    		{
		    			int index_ham_start=Plat->array_of_spin_orbitals[full_index_start].index_inside_Hamiltonian;
		    			int index_ham_stop=Plat->array_of_spin_orbitals[full_index_stop].index_inside_Hamiltonian;

		    			{
		    				gsl_complex buffer;
		    				complex current_coefficient=P_opB->link_list[count_link].J;
		    				GSL_SET_COMPLEX(&buffer,current_coefficient.re,current_coefficient.im);
		    				gsl_matrix_complex_set(current_matrixB,index_ham_start,index_ham_stop,buffer);

		    				fprintf(current_log_file, "link added with coefficient: %.15le+I %.15le\n", current_coefficient.re, current_coefficient.im);fflush(current_log_file);
		    			}
		    		}
				}
			}

		}
		flag_data_prepared=true;


		fprintf(current_log_file, "Start of sparse matrix fillinf\n");fflush(current_log_file);
		N_Ja_elements=0;
		N_Jb_elements=0;
		//filling sparse matrixes
		for(int count_p1=0;count_p1<matrix_size;count_p1++)
		for(int count_q1=0;count_q1<matrix_size;count_q1++)
		{
			complex J_p1_q1=complex(GSL_REAL(gsl_matrix_complex_get(current_matrixA,count_p1, count_q1)), 
										GSL_IMAG(gsl_matrix_complex_get(current_matrixA,count_p1, count_q1)));
			if(fabs(J_p1_q1)>_TOLERANCE_ZERO_HOPPING)
			    N_Ja_elements++;


			J_p1_q1=complex(GSL_REAL(gsl_matrix_complex_get(current_matrixB,count_p1, count_q1)), 
										GSL_IMAG(gsl_matrix_complex_get(current_matrixB,count_p1, count_q1)));
			if(fabs(J_p1_q1)>_TOLERANCE_ZERO_HOPPING)
			    N_Jb_elements++;
		}
		elements_Ja=new complex[N_Ja_elements];
		elements_Jb=new complex[N_Jb_elements];
		Ja_1st_index=new int [N_Ja_elements];
		Ja_2nd_index=new int [N_Ja_elements];
		Jb_1st_index=new int [N_Jb_elements];
		Jb_2nd_index=new int [N_Jb_elements];
		fprintf(current_log_file, "N_elementsA=%d \t N_elementsB=%d\n", N_Ja_elements, N_Jb_elements);fflush(current_log_file);

		int sparse_matrix_indexA=0;
		int sparse_matrix_indexB=0;
		for(int count_p1=0;count_p1<matrix_size;count_p1++)
		for(int count_q1=0;count_q1<matrix_size;count_q1++)
		{
			complex J_p1_q1=complex(GSL_REAL(gsl_matrix_complex_get(current_matrixA,count_p1, count_q1)), 
										GSL_IMAG(gsl_matrix_complex_get(current_matrixA,count_p1, count_q1)));
			if(fabs(J_p1_q1)>_TOLERANCE_ZERO_HOPPING)
			{
			    elements_Ja[sparse_matrix_indexA]=J_p1_q1;
			    Ja_1st_index[sparse_matrix_indexA]=count_p1;
			    Ja_2nd_index[sparse_matrix_indexA]=count_q1;
			    sparse_matrix_indexA++;
			}


			J_p1_q1=complex(GSL_REAL(gsl_matrix_complex_get(current_matrixB,count_p1, count_q1)), 
										GSL_IMAG(gsl_matrix_complex_get(current_matrixB,count_p1, count_q1)));
			if(fabs(J_p1_q1)>_TOLERANCE_ZERO_HOPPING)
			{
			    elements_Jb[sparse_matrix_indexB]=J_p1_q1;
			    Jb_1st_index[sparse_matrix_indexB]=count_p1;
			    Jb_2nd_index[sparse_matrix_indexB]=count_q1;
			    sparse_matrix_indexB++;
			}
		}
		fprintf(current_log_file, "N_elementsA_control=%d \t N_elementsB_control=%d\n", sparse_matrix_indexA, sparse_matrix_indexB);fflush(current_log_file);
    


		{
			FILE* current_output_fileA=fopen_my("current_controlA.txt", "w");
			this->current_output(current_output_fileA, true);
			fclose(current_output_fileA);		
		}
		{
			FILE* current_output_fileB=fopen_my("current_controlB.txt", "w");
			this->current_output(current_output_fileB, false);
			fclose(current_output_fileB);		
		}
	}
	return flag_data_prepared;
}


complex current_correlator::euclidean_propagator(double euclidean_time, int spatial_index1, int spatial_index2)//G((0, spatial_index1), (euclidena_time, spatial_idnex2))
{
	complex result=0.0;
	for(int count_E=0;count_E<matrix_size;count_E++)
	{
		double energy=gsl_vector_get(spectrum, count_E);
		if(fabs(energy)<_observablesEnergy_min)
			continue;

		double G_E=exp(-euclidean_time*energy)/(1.0+exp(-beta*energy));
		complex lambda_index1=complex(GSL_REAL(gsl_matrix_complex_get(wavefunctions,spatial_index1, count_E)), 
										GSL_IMAG(gsl_matrix_complex_get(wavefunctions,spatial_index1, count_E)));

		complex lambda_index2=complex(GSL_REAL(gsl_matrix_complex_get(wavefunctions,spatial_index2, count_E)), 
										GSL_IMAG(gsl_matrix_complex_get(wavefunctions,spatial_index2, count_E)));

		result=result+G_E*lambda_index1*~lambda_index2;
	}
	return result;
}


void current_correlator::correlator_output(int N_points, FILE* file_out)//output of correlator for i=0... N_points-1 assuming the step in Euclidean time equal to delta_t=beta/N_points
{
	fprintf(file_out, "#energy_min=%.15le\n#time\tC_jj_disconnected\tC_jj_connected\tC_jj_all\n", _observablesEnergy_min);fflush(file_out);
	double delta_t=beta/(double)N_points;

	complex* correlator_disconnected =new complex[N_points];
	complex* correlator_connected =new complex[N_points];


		int number_parallel_threads_local=preferrable_number_threads_linalg(N_points,2LL* N_Ja_elements*N_Jb_elements);
		parallel_for(N_points, number_parallel_threads_local, [&](int time_index) {		

		double euclidean_time=delta_t*(double)time_index;
		correlator_disconnected[time_index]=0.0;
		correlator_connected[time_index]=0.0;


		for(int count_a=0;count_a<N_Ja_elements;count_a++)
		{

			int count_p0=Ja_1st_index[count_a];
			int count_q0=Ja_2nd_index[count_a];
			complex J_p0_q0=elements_Ja[count_a];
			
			for(int count_b=0;count_b<N_Jb_elements;count_b++)
			{
			    int count_p1=Jb_1st_index[count_b];
			    int count_q1=Jb_2nd_index[count_b];


			    complex J_p1_q1=elements_Jb[count_b];

				{
							complex GF_tt_q1p1=euclidean_propagator(0.0,      count_q0, count_p0);
							complex GF_00_p2q2=euclidean_propagator(0.0,      count_p1, count_q1);
							complex GF_0t_p2p1=-euclidean_propagator(beta-euclidean_time,  count_p1, count_p0);
							if(time_index==0)
								GF_0t_p2p1=euclidean_propagator(0.0,    count_p1, count_p0);
							complex GF_t0_q1q2=euclidean_propagator(euclidean_time,     count_q0,count_q1);

							double delta1= (count_p0==count_q0) ? 1.0 : 0.0 ;
							double delta2= (count_p1==count_q1) ? 1.0 : 0.0 ;

							complex time0_term(0.0,0.0);
							if(time_index==0 && count_p0==count_p1)
							{
								time0_term=euclidean_propagator(0.0, count_q0, count_q1);
							}

							correlator_disconnected[time_index]=correlator_disconnected[time_index]+J_p0_q0*~J_p1_q1*(GF_tt_q1p1*GF_00_p2q2  - delta1*GF_00_p2q2 - delta2*GF_tt_q1p1 + delta1*delta2 + time0_term);
							correlator_connected[time_index]=correlator_connected[time_index]+J_p0_q0*~J_p1_q1*(- GF_0t_p2p1*GF_t0_q1q2);

				}

			}

		}
		if(local_spin_symmetry)
		{
			//SPIN SYMMETRY IS ASSUMED - FINAL RESULT IS MULTIPLIED BY 2
			correlator_connected[time_index]=2.0*correlator_connected[time_index];
			correlator_disconnected[time_index]=2.0*correlator_disconnected[time_index];
		}
	
	});

	for(int time_index=0;time_index<N_points;time_index++)
	{
			double euclidean_time=delta_t*(double)time_index;
			complex correlator=correlator_connected[time_index]+correlator_disconnected[time_index];
			fprintf(file_out, "%.15le\t%.15le\t%.15le\t%.15le\t%.15le\t%.15le\t%.15le\n", 
				euclidean_time, correlator_disconnected[time_index].re, correlator_disconnected[time_index].im, correlator_connected[time_index].re, correlator_connected[time_index].im, correlator.re, correlator.im);fflush(file_out);
	}
	delete[] correlator_connected;
	delete[] correlator_disconnected;

}


void current_correlator::current_output(FILE* file_out, bool flagAB)//output of all links participating in current with their coefficients
{
	fprintf(file_out, "#normalization factor (divided by) 1 \n #N\tX1\tY1\tZ1\tX2\tY2\tZ2\tj_re\tj_im\n");fflush(file_out);
	int count_links=0;

	for(int count_p1=0;count_p1<matrix_size;count_p1++)
	for(int count_q1=0;count_q1<matrix_size;count_q1++)
	{
		complex J_p1_q1;

		if(flagAB==true)
			J_p1_q1=complex(GSL_REAL(gsl_matrix_complex_get(current_matrixA,count_p1, count_q1)), 
										GSL_IMAG(gsl_matrix_complex_get(current_matrixA,count_p1, count_q1)));
		else
			J_p1_q1=complex(GSL_REAL(gsl_matrix_complex_get(current_matrixB,count_p1, count_q1)), 
										GSL_IMAG(gsl_matrix_complex_get(current_matrixB,count_p1, count_q1)));

		if(fabs(J_p1_q1)<_TOLERANCE_ZERO_HOPPING)
			continue;
		else
		{
			int orbital_count_p1=Plat->index_spin_orbital(count_p1);
			int orbital_count_q1=Plat->index_spin_orbital(count_q1);

			fprintf(file_out, "%d\t", count_links);fflush(file_out);
			count_links++;
			fprintf(file_out,"%.15le\t%.15le\t%.15le\t", 
    	    Plat->array_of_spin_orbitals[orbital_count_p1].cart_x, Plat->array_of_spin_orbitals[orbital_count_p1].cart_y,
    	    Plat->array_of_spin_orbitals[orbital_count_p1].cart_z);


			double fin_x, fin_y, fin_z;
			Plat->find_closest_copy(&fin_x, &fin_y, &fin_z, orbital_count_p1, orbital_count_q1);

			fprintf(file_out,"%.15le\t%.15le\t%.15le\t", fin_x, fin_y, fin_z);
    	    
			fprintf(file_out, "%.15le\t%.15le\n", J_p1_q1.re, J_p1_q1.im );
			fflush(file_out);
		}

	}

}



void current_correlator::conductivity_output(int N_intervals, FILE* file_out_complete, FILE* file_out_bins)
{
	//creation of frequencies
	double * omega_array=new double[N_intervals];
	double * sigma_array=new double[N_intervals];
	int * count_array=new int[N_intervals];

	//arrays for unique values of omegas and C coefficients
	double* omega_unique=new double[matrix_size*matrix_size];
	double* C_unique=(double*) calloc(matrix_size*matrix_size, sizeof(double));
	long int N_unique=0;



	complex** A_coef=new complex*[matrix_size];
	complex** B_coef=new complex*[matrix_size];

	for(int coef_count=0; coef_count<matrix_size; coef_count++)
	{
		A_coef[coef_count]=new complex[matrix_size];
		B_coef[coef_count]=new complex[matrix_size];
	}
	
	fprintf(current_log_file, "\n\n\nCalculation of conductivity");

	for(int count_E1=0;count_E1<matrix_size;count_E1++)
	{ 
		fprintf(current_log_file, "#E_count=%d out of %d \n", count_E1, matrix_size);fflush(current_log_file);
	
		int number_parallel_threads_local=preferrable_number_threads_linalg(matrix_size,2LL* matrix_size*N_Ja_elements*N_Jb_elements);
		parallel_for(matrix_size, number_parallel_threads_local, [&](int count_E2) {		
		
		A_coef[count_E1][count_E2]=0.0;
		B_coef[count_E1][count_E2]=0.0;


		for(int count_a=0;count_a<N_Ja_elements;count_a++)
		{

			int count_p1=Ja_1st_index[count_a];
			int count_q1=Ja_2nd_index[count_a];
			complex lambda1_indexP=complex(GSL_REAL(gsl_matrix_complex_get(wavefunctions,count_p1, count_E1)), 
										GSL_IMAG(gsl_matrix_complex_get(wavefunctions,count_p1, count_E1)));

			complex lambda2_indexQ=complex(GSL_REAL(gsl_matrix_complex_get(wavefunctions,count_q1, count_E2)), 
										GSL_IMAG(gsl_matrix_complex_get(wavefunctions,count_q1, count_E2)));

			A_coef[count_E1][count_E2]=A_coef[count_E1][count_E2]+(lambda1_indexP*~lambda2_indexQ*elements_Ja[count_a]);
		}

		for(int count_b=0;count_b<N_Jb_elements;count_b++)
		{

				int count_p0=Jb_1st_index[count_b];
				int count_q0=Jb_2nd_index[count_b];

				complex lambda1_indexQ=complex(GSL_REAL(gsl_matrix_complex_get(wavefunctions,count_q0, count_E1)), 
										GSL_IMAG(gsl_matrix_complex_get(wavefunctions,count_q0, count_E1)));

				complex lambda2_indexP=complex(GSL_REAL(gsl_matrix_complex_get(wavefunctions,count_p0, count_E2)), 
										GSL_IMAG(gsl_matrix_complex_get(wavefunctions,count_p0, count_E2)));
			
				B_coef[count_E1][count_E2]=B_coef[count_E1][count_E2]+(lambda2_indexP*~lambda1_indexQ*elements_Jb[count_b]);
		}

	});



	}



	double total_omega_bandwith;
	if(_observablesOmega_max<0.0)
		total_omega_bandwith=2.0*fabs(gsl_vector_get(spectrum, matrix_size-1));
	else
		total_omega_bandwith=_observablesOmega_max;
	double interval_width=total_omega_bandwith/(double)N_intervals;
	fprintf(file_out_bins, "#omega_bandwidth=%.15le  interval_width(defined by Nt)=%.15le Energy_min=%.15le\n", total_omega_bandwith, interval_width, _observablesEnergy_min);fflush(file_out_bins);
	for(int count_omega=0; count_omega<N_intervals; count_omega++)
	{
		omega_array[count_omega]=interval_width*0.5+(double)count_omega*interval_width;
		sigma_array[count_omega]=0.0;
		count_array[count_omega]=0;
	}
	fprintf(file_out_bins, "#omega_interval_start\t omega_interval_center\tomega_interval_end\taverage_conductivity\tnumber_counts\n");fflush(file_out_bins);

	unsigned long int global_omega_index=0;
	fprintf(file_out_complete, "#global_index\tomega\tC_omega\n");fflush(file_out_complete);
	for(int count_E1=0;count_E1<matrix_size;count_E1++)
	for(int count_E2=0;count_E2<matrix_size;count_E2++)
	{	
		double current_E1=gsl_vector_get(spectrum, count_E1);
		double current_E2=gsl_vector_get(spectrum, count_E2);

		double global_omega_value=fabs(current_E1-current_E2);

		if(fabs(current_E1)<_observablesEnergy_min || fabs(current_E2)<_observablesEnergy_min)
			continue;


		long int current_unique_index=-1;
		//check that this omega value is not among already included in the omega_unique array
		for(long int count_unique=0; count_unique<N_unique;count_unique++)
		{	
			if(fabs(global_omega_value-omega_unique[count_unique])<1.0e-10)
			{
				current_unique_index=count_unique;
				break;
			}
		}
		if(current_unique_index<0)
		{
			current_unique_index=N_unique;
			omega_unique[current_unique_index]=global_omega_value;
			N_unique++;
		}

		double C_global_omega_value=0.0;
		
		
					
					double J_lambda_factor=(A_coef[count_E1][count_E2]*B_coef[count_E1][count_E2]).re;
					double E_factor=0.0;
					if(fabs(current_E2-current_E1)<_TOLERANCE_ZERO_HOPPING)
						E_factor=(fabs(beta)/((1.0+exp(-current_E1*beta))*(1.0+exp(current_E2*beta))))*(__PI/(2.0));
					else
						E_factor=(fabs(exp(-current_E1*beta)-exp(-current_E2*beta))/((1.0+exp(-current_E1*beta))*(1.0+exp(-current_E2*beta))))*(__PI/(2.0*fabs(current_E2-current_E1)));
					C_global_omega_value+=E_factor*J_lambda_factor;


		global_omega_index++;
	

		C_unique[current_unique_index]+=C_global_omega_value;

	}


	for(long int count_unique=0; count_unique<N_unique;count_unique++)
	{
		double global_omega_value=omega_unique[count_unique];
		if(local_spin_symmetry)
		{
			//SPIN SYMMETRY IS ASSUMED, SO THE FINAL RESULT IS MULTIPLIED BY 2
			C_unique[count_unique]=2.0*C_unique[count_unique];
		}

		//IMPORTANT:  NORMALIZATION ACCORDING TO NUMBER OF LINKS IN JA (THE FIRST OPERATOR IN CORRELATOR)
		int count_omega=(int)(floor(global_omega_value/interval_width)+0.001);
		if(count_omega>N_intervals-1)
			count_omega=N_intervals-1;
		count_array[count_omega]++;
		sigma_array[count_omega]+=C_unique[count_unique];
		fprintf(file_out_complete, "%ld %.15le\t %.15le\n", count_unique, global_omega_value, C_unique[count_unique]);fflush(file_out_complete);
	}

	//output
    for(int count_omega=0; count_omega<N_intervals; count_omega++)
	{
		sigma_array[count_omega]/=interval_width;
		fprintf(file_out_bins, "%.15le\t %.15le\t %.15le\t %.15le\t %d\n", omega_array[count_omega]-interval_width*0.5, omega_array[count_omega], omega_array[count_omega]+interval_width*0.5, sigma_array[count_omega], count_array[count_omega]);
		fflush(file_out_bins);		
	}

	//recontruction of current-current correlator for test purposes
	fprintf(current_log_file, "\n\n\nReconstruction of current-current correlator from conductivity\n#Euclidean_time\t current_restored\n"); fflush(current_log_file);
	double delta_t=beta/(double)N_intervals;
	for(int time_index=1;time_index<N_intervals;time_index++)
	{
		double euclidean_time=delta_t*(double)time_index;
		double correlator=0.0;
		for(long int count_unique=0; count_unique<N_unique;count_unique++)
		{
			double omega_value=omega_unique[count_unique];	
			if(fabs(omega_value)>1.0e-10)
				correlator+=(omega_value/__PI)*(cosh(omega_value*(euclidean_time-beta/2.0))/sinh(omega_value*beta/2.0))*C_unique[count_unique];
			else
				correlator+=(1.0/__PI)*(cosh(omega_value*(euclidean_time-beta/2.0))/(beta/2.0))*C_unique[count_unique];

		}
		fprintf(current_log_file, "%.15le\t %.15le\n", euclidean_time, correlator);fflush(current_log_file);
	}


	delete[] omega_array;
	delete[] count_array;
	delete[] sigma_array;


	for(int coef_count=0; coef_count<matrix_size; coef_count++)
	{
		delete[] A_coef[coef_count];
		delete[] B_coef[coef_count];
	}

	delete[] A_coef;
	delete[] B_coef;


	delete[] omega_unique;
	free(C_unique);

}




