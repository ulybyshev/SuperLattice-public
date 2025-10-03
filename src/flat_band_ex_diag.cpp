#include "flat_band_ED.h"
#include "c_coefficients.h"
#include "interband_operators.h"
#include "flat_band_operators.h"
#include "check_PT.h"

double chi_interaction_constant=0.0;
double psi_interaction_constant=0.0;

int E_center_initiated=0;
double E_min_Nelectrons[4];
double E_max_Nelectrons[4];


void flatband_default_setup()
{
	chi_interaction_constant=0.0;
	psi_interaction_constant=0.0;
	ED_default_setup();	
}


operators_collection::operators_collection()
{number_operators_for_output=-1;}

void operators_collection::format(int number_in)
{
	number_operators_for_output=number_in;
	captions=new char*[number_in];
	for(int count_cap=0;count_cap<number_in;count_cap++)
	{
		captions[count_cap]=new char[1024];
	}
	operator_for_output=new general_operator[number_in];
}

operators_collection::~operators_collection()
{
	if(number_operators_for_output>0)
	{
		for(int count_cap=0;count_cap<number_operators_for_output;count_cap++)
		{
			delete[] captions[count_cap];
		}
		delete[] captions;
		delete[] operator_for_output;
	}
}


operators_collection collection_operators;

data_collection collection_for_output;


double localization(general_vector_state* eigenstate, scattering_states* SC, zero_modes* ZM)
{
	double result=0.0;
	general_operator Double_Occupancy_operator;
	DoubleOcc_flatband(&Double_Occupancy_operator, ZM, SC);
	for(long int count_basis=0; count_basis<eigenstate->current_space_dim;count_basis++)
	{
		general_vector_state current_basis_vector(1.0,eigenstate->basis_vectors[count_basis]);
		complex d_occ_current=~current_basis_vector^( Double_Occupancy_operator *current_basis_vector);	
		if(fabs(d_occ_current)<__IM_LIMIT_ED)
		{
			result+=fabs2(eigenstate->basis_coefficients[count_basis]);
		}
	}
	return result;
}


int diagonalize_and_print_hamiltonian(gsl_matrix_complex* Hamiltonian_matrix, general_vector_state* flat_band_basis, general_vector_state* eigenstates, FILE* file_out, double* spectrum_out, int flag_add_output)
{
	static int Ncall=0;

	if (Hamiltonian_matrix->size1 != Hamiltonian_matrix->size2)
		return -1;
	int flat_band_full_space_size = Hamiltonian_matrix->size1;
	gsl_matrix_complex* wavefunctions=gsl_matrix_complex_calloc(flat_band_full_space_size, flat_band_full_space_size);
	gsl_vector* spectrum=gsl_vector_calloc(flat_band_full_space_size);
	
	gsl_eigen_hermv_workspace* W;
	gsl_matrix_complex* Hamiltonian_matrix_for_destroy=gsl_matrix_complex_calloc(flat_band_full_space_size, flat_band_full_space_size);
	gsl_matrix_complex_memcpy(Hamiltonian_matrix_for_destroy, Hamiltonian_matrix);
	W=gsl_eigen_hermv_alloc(flat_band_full_space_size);
	gsl_eigen_hermv(Hamiltonian_matrix_for_destroy,spectrum,wavefunctions,W);
	gsl_eigen_hermv_sort(spectrum,wavefunctions,GSL_EIGEN_SORT_VAL_ASC);
	gsl_eigen_hermv_free(W);
	gsl_matrix_complex_free(Hamiltonian_matrix_for_destroy);
	
	fprintf(file_out, "\n\n******************\nProcessing of the matrix of Hamiltonian\n");
	for(int ham_row=0;ham_row<flat_band_full_space_size;ham_row++)
	{
		for(int ham_col=0;ham_col<flat_band_full_space_size;ham_col++)
		{
			complex matrix_element=complex(GSL_REAL(gsl_matrix_complex_get(Hamiltonian_matrix,ham_row,ham_col)),
			 GSL_IMAG(gsl_matrix_complex_get(Hamiltonian_matrix,ham_row,ham_col)) );
			fprintf(file_out, "%.5le + I %.5le\t", matrix_element.re, matrix_element.im);fflush(file_out);		
		}
		fprintf(file_out, "\n");fflush(file_out);
	}
	fprintf(file_out, "\n-------------------\n");

	fprintf(file_out, "\nEigenstates:\n");
	for(int eigenstate_count=0;eigenstate_count<flat_band_full_space_size;eigenstate_count++)
	{
		for(int basis_count=0;basis_count<flat_band_full_space_size;basis_count++)
		{
			complex coefficient=complex(GSL_REAL(gsl_matrix_complex_get(wavefunctions,basis_count,eigenstate_count)), GSL_IMAG(gsl_matrix_complex_get(wavefunctions,basis_count,eigenstate_count)) );
			if(basis_count==0)
				eigenstates[eigenstate_count]=coefficient*flat_band_basis[basis_count];
			else
				eigenstates[eigenstate_count]=eigenstates[eigenstate_count] + coefficient*flat_band_basis[basis_count];
		}
		fprintf(file_out, "State %d\n", eigenstate_count);
		eigenstates[eigenstate_count].print_vector_state_descending(file_out);
		fprintf(file_out, "\n");fflush(file_out);
	}
	fprintf(file_out, "\n-------------------\n");


	fprintf(file_out, "\nSpectrum and observables\nE\t");
	if(collection_operators.number_operators_for_output>0)
		for(int count_obs=0; count_obs<collection_operators.number_operators_for_output;count_obs++)
		{
			fprintf(file_out, "%s\t", collection_operators.captions[count_obs]);fflush(file_out);
		}
	fprintf(file_out, "\n");

	//for subsequent sorting
	double* first_observable_values=new double[flat_band_full_space_size];
	for(int ham_col=0;ham_col<flat_band_full_space_size;ham_col++)
	{
		fprintf(file_out,"%.15le\t",gsl_vector_get(spectrum,ham_col));
		if(spectrum_out!=NULL)
	   	{
	   		spectrum_out[ham_col]=gsl_vector_get(spectrum,ham_col);
	   	}
		if(collection_operators.number_operators_for_output>0)
			for(int count_obs=0; count_obs<collection_operators.number_operators_for_output;count_obs++)
			{
				complex observable=~eigenstates[ham_col]^((collection_operators.operator_for_output[count_obs])*eigenstates[ham_col]);
				if(count_obs==0)
				    first_observable_values[ham_col]=fabs(observable);
		   		fprintf(file_out,"%.15le\t", observable.re);
	   		}
		fprintf(file_out, "\n");
	}
	fprintf(file_out, "\n**********************\n\n\n\n");	



	if(collection_operators.number_operators_for_output  && flag_add_output && spectrum_out!=NULL)
	{//output of sorted eigenvalues in separate file
	    //sorting
	    for(int count_iteration=0;count_iteration<flat_band_full_space_size;count_iteration++)
	    for(int count_array=0;count_array<flat_band_full_space_size-1;count_array++)
	    {
		if(first_observable_values[count_array]<first_observable_values[count_array+1])
		{
			double buffer=0.0;
			buffer=first_observable_values[count_array];
			first_observable_values[count_array]=first_observable_values[count_array+1];
			first_observable_values[count_array+1]=buffer;

			buffer=spectrum_out[count_array];
			spectrum_out[count_array]=spectrum_out[count_array+1];
			spectrum_out[count_array+1]=buffer;
		}
	    }

	    char  separate_filename[1024];
	    sprintf(separate_filename, "Sorted_eigenvalues%d.txt", Ncall);
	    FILE* separate_file=fopen_my(separate_filename, "w");
	    
	    fprintf(separate_file, "#Eigenvalues\t%s\n", collection_operators.captions[0]);
	    for(int count_array=0;count_array<flat_band_full_space_size;count_array++)
	    {
		fprintf(separate_file, "%.15le\t%.15le\n", spectrum_out[count_array], first_observable_values[count_array]);
	    }

	    fclose(separate_file);
	}

	gsl_matrix_complex_free(wavefunctions);
	gsl_vector_free(spectrum);
	delete [] first_observable_values;

	Ncall++;
	return 1;
}


int plot_profiles_H_eff(FILE* file_out, effective_hamiltonian* H_eff, double E_min, double E_max)
{

			int N_points=4000;
			double* array_X=new double[N_points];
			double* array_Y=new double[N_points];
			int res=H_eff->det_profile(array_X, array_Y, N_points, E_min,  E_max, true);
			if(res<0)
			{
				fprintf(file_out, "Root search in H_eff went wrong \n");fflush(file_out);
				return -1;
			}
			fprintf(file_out, "\n#H_eff profile:\n");
			for(int count_point=0;count_point<N_points;count_point++)
				fprintf(file_out, "%.15le\t%.15le\n", array_X[count_point], array_Y[count_point]);

			delete[] array_X;
			delete[] array_Y;
			return 1;
}

int H_eff_finding_roots(int Nelectrons, effective_hamiltonian* H_eff, scattering_states* SC, zero_modes* ZM, int  flat_band_full_space_size, general_vector_state* flat_band_basis , double alpha,  FILE* file_out, FILE* file_results)
{
		gsl_matrix_complex* Hamiltonian_matrix=gsl_matrix_complex_calloc(flat_band_full_space_size, flat_band_full_space_size);
		general_vector_state* eigenstates_initial=new general_vector_state[flat_band_full_space_size];
		
		for(int count_initial_state_left=0;count_initial_state_left<flat_band_full_space_size;count_initial_state_left++)	
		for(int count_initial_state_right=0;count_initial_state_right<flat_band_full_space_size;count_initial_state_right++)
		{
			complex addition=H_eff->functional_elements[H_eff->array_index(count_initial_state_left,count_initial_state_right)].compute(0.0);
			fprintf(file_out, "\nZero energy Hamiltonian_addition from %d-electron processes:\n left_index=%d right_index=%d addition %.15le + I %.15le\n",Nelectrons, count_initial_state_left, count_initial_state_right, addition.re, addition.im );
			complex previous_element=H_eff->ordinary_elements[H_eff->array_index(count_initial_state_left,count_initial_state_right)];
			addition=addition+previous_element;
			gsl_complex buffer;
		    GSL_SET_COMPLEX(&buffer,addition.re,addition.im);
		    gsl_matrix_complex_set(Hamiltonian_matrix,count_initial_state_left,count_initial_state_right,buffer);
		}
		//eigenvalues obtaines at zero energy inserted in Heff
		fprintf(file_out, "\nPreliminary matrix of Hamiltonian in flat band subspace Mz=1/2 after addition of %d electron excitations (observable - full squared spin):\n", Nelectrons);
		double* preliminary_spectrum=new double[flat_band_full_space_size];
		
		{
		    int flag_additional_output=0; 
		    if(Nelectrons==0)
			flag_additional_output=1; //for 0-electron processes preliminary matrix of Hamiltonian is equal to its final form since rational functions are absent
		    int res=diagonalize_and_print_hamiltonian(Hamiltonian_matrix,flat_band_basis,eigenstates_initial, file_out, preliminary_spectrum, flag_additional_output);
		}
		
		if(!_ED_no_H_eff_opt && Nelectrons!=0)
		{
			char filename_opt_log[1024];
			sprintf(filename_opt_log,"H_eff_alpha%.5f_Nel%d_optimization_log.txt", alpha, Nelectrons );
			fprintf(file_out, "\n\n\nOptimization of the effective Hamiltonian: output in the file\n %s \n\n", filename_opt_log);
			FILE* file_opt_log=fopen_my(filename_opt_log, "w");
			H_eff->optimize_structure(file_opt_log,_ED_Heff_Npoints);
			fclose(file_opt_log);
			//output after optimization
			if(_ED_output_H_eff)
			{
				char filename[1024];
				sprintf(filename,"_effective_hamiltonian_alpha%.5f_Nel_%d_after_opt.txt", alpha, Nelectrons );
				fprintf(file_out, "\n\n\nOutput of the effective Hamiltonian in file:\n %s \n\n", filename);
				FILE* file_out_Heff=fopen_my(filename, "w");
				H_eff->print_effective_hamiltonian(file_out_Heff, alpha);
				fclose(file_out_Heff);
			}
		}


		double E_min;
		double E_max;
		double E_delta;


		if(ZM->Plat->potentials_to_use->number_kinetic_links>1)
		{
		    if(E_center_initiated==0 || (Nelectrons==0 || Nelectrons==1))
		    {
			E_min=preliminary_spectrum[0];
			E_max=preliminary_spectrum[flat_band_full_space_size-1];
		    }
		    else if(E_min_Nelectrons[Nelectrons-1]<E_max_Nelectrons[Nelectrons-1])
		    {
			E_min=E_min_Nelectrons[Nelectrons-1];
			E_max=E_max_Nelectrons[Nelectrons-1];
		    }
	    	    E_delta=E_max-E_min;
		    if(Nelectrons==0)
		    {
			for(int count_Nelectrons=0;count_Nelectrons<4;count_Nelectrons++)
			{
			    E_min_Nelectrons[count_Nelectrons]=1.0;
			    E_max_Nelectrons[count_Nelectrons]=-1.0;
			}
			E_center_initiated=0;
		    }
		}
		else
		{
			E_min=preliminary_spectrum[0];
			E_max=preliminary_spectrum[flat_band_full_space_size-1];
	    		E_delta=E_max-E_min;
		}



		
		{
		    char filename_profile[1024];
		    sprintf(filename_profile, "H_eff_%del_determinant_profile%.5f_preliminary.txt", Nelectrons, alpha);
		    FILE* file_out_profile=fopen_my(filename_profile, "w");
		    int res=plot_profiles_H_eff(file_out_profile,  H_eff, E_min-0.5*E_delta, E_max+0.5*E_delta);
		    if(res<0)
		    {
			fprintf(file_out, "Determinant profiles for Heff went wrong \n");fflush(file_out);
			fclose(file_out_profile);
			flatband_default_setup();
			return -9;
		    }
		    fclose(file_out_profile);
		}
		
		//final output of the eigenvalues
		double* roots_N_el;
		bool* roots_degeneracy_N_el;
		int number_roots_found=0;
		int iteration_roots=1;

		while (number_roots_found<(flat_band_full_space_size>=9 ? 3 : 2) && iteration_roots<=15)
		{
			double factor_search_width=1.0;
			if(ZM->Plat->potentials_to_use->number_kinetic_links>1)
				factor_search_width=10.0;
			else
				factor_search_width=0.5;

			double E_min_for_print=E_min-(double)(iteration_roots)*factor_search_width*E_delta;
			double E_max_for_print=E_max+(double)(iteration_roots)*factor_search_width*E_delta;

			fprintf(file_out, "Root search in the  interval from %.15le\t to %.15le\n", E_min_for_print, E_max_for_print);fflush(file_out);
			number_roots_found=H_eff->search_for_roots(E_min-(double)(iteration_roots)*factor_search_width*E_delta, E_max+(double)(iteration_roots)*factor_search_width*E_delta, file_out, &roots_N_el, &roots_degeneracy_N_el );
			iteration_roots++;
			fprintf(file_out, "number_roots=%d\n", number_roots_found);fflush(file_out);
			if(number_roots_found<0)
			{
		    	    fprintf(file_out, "Roots search for effective Hamiltonian failed\n");fflush(file_out);
		    	    flatband_default_setup();
		    	    fclose(file_out);
		    	    delete[] roots_N_el;
		    	    delete[] roots_degeneracy_N_el;
		    	    return -10;
			}
			else if(number_roots_found< (flat_band_full_space_size>=9 ? 3 : 2))
			{
				fprintf(file_out, "Roots search failed for  E_min=%.15le\t E_max=%.15le\nNext iteration\n", E_min-(double)(iteration_roots-1)*factor_search_width*E_delta, E_max+(double)(iteration_roots-1)*factor_search_width*E_delta);
				fflush(file_out);
				delete[] roots_N_el;
		    	delete[] roots_degeneracy_N_el;
			}
			else
			{
		    	    fprintf(file_results, "\n\n#Energy for %d final roots of det (H_eff-E)\t Degeneracy(0 of non-degenerate)\n", number_roots_found);fflush(file_results);
		    	    for(int count_roots=0;count_roots<number_roots_found;count_roots++)
		    	    {
					fprintf(file_results, "%.15le\t%d\n", roots_N_el[count_roots], roots_degeneracy_N_el[count_roots]);fflush(file_results);
		    	    }
			    {//replot the profile of determinant - spanning all roots
	    			char filename_profile[1024];
				sprintf(filename_profile, "H_eff_%del_determinant_profile%.5f_roots_all.txt", Nelectrons, alpha);
				FILE* file_out_profile=fopen_my(filename_profile, "w");
				double E_range=roots_N_el[number_roots_found-1]-roots_N_el[0];
				double E_limit_min=roots_N_el[0]-E_range/10.0;
				double E_limit_max=roots_N_el[number_roots_found-1]+E_range/10.0;
				int res=plot_profiles_H_eff(file_out_profile,  H_eff, E_limit_min, E_limit_max);
				if(res<0)
				{
				    fprintf(file_out, "Determinant profiles for Heff went wrong \n");fflush(file_out);
				    fclose(file_out_profile);
				    flatband_default_setup();
				    return -9;
				}
				fclose(file_out_profile);
			    }
			    {//replot the profile of determinant - for only lowest roots
	    			char filename_profile[1024];
				sprintf(filename_profile, "H_eff_%del_determinant_profile%.5f_lowest_roots.txt", Nelectrons, alpha);
				FILE* file_out_profile=fopen_my(filename_profile, "w");
				double E_range=roots_N_el[1]-roots_N_el[0];
				double E_limit_min=roots_N_el[0]-E_range/10.0;
				double E_limit_max=roots_N_el[1]+2.0*E_range;
				int res=plot_profiles_H_eff(file_out_profile,  H_eff, E_limit_min, E_limit_max);
				if(res<0)
				{
				    fprintf(file_out, "Determinant profiles for Heff went wrong \n");fflush(file_out);
				    fclose(file_out_profile);
				    flatband_default_setup();
				    return -9;
				}
				fclose(file_out_profile);
			    }

			    collection_for_output.energies[Nelectrons][0]=roots_N_el[0];
			    collection_for_output.energies[Nelectrons][1]=roots_N_el[1];
			    collection_for_output.energies[Nelectrons][2]=roots_N_el[2];


		//ir there was optimization: check the error by repeating root finding at smaller number points in optimized Heff
		if(!_ED_no_H_eff_opt && Nelectrons!=0)
		{
			char filename_opt_log[1024];
			sprintf(filename_opt_log,"H_eff_alpha%.5f_Nel%d_check_optimization_log.txt", alpha, Nelectrons );
			fprintf(file_out, "\n\n\n==========================\n======================\n CHECK OF THE OPTIMIZATION:\nOptimization of the effective Hamiltonian: output in the file\n %s \n\n", filename_opt_log);
			FILE* file_opt_log=fopen_my(filename_opt_log, "w");
			H_eff->optimize_structure(file_opt_log, (unsigned long long int) floor( (double)(H_eff->functional_elements[0].number_nonzero_elements)/1.5 + 0.001));
			fclose(file_opt_log);
			
			double E_delta_check=roots_N_el[2] - roots_N_el[0];
			double E_min_check=roots_N_el[0]-E_delta_check;
			double E_max_check=roots_N_el[2]+E_delta_check;
			double* roots_check;
			bool* roots_degeneracy_check;
			int number_roots_check=H_eff->search_for_roots(E_min_check, E_max_check, file_out, &roots_check, &roots_degeneracy_check );
		
			delete[] roots_check;
		    delete[] roots_degeneracy_check;
		}



			    if(ZM->Plat->potentials_to_use->number_kinetic_links>1)
			    {
				if(Nelectrons>=1)
				{
				    if(number_roots_found==(flat_band_full_space_size==9 ? 3 : 2))
				    {
					E_max_Nelectrons[Nelectrons]=10.0*(roots_N_el[number_roots_found-1]-roots_N_el[0]) + roots_N_el[number_roots_found-1];
					E_min_Nelectrons[Nelectrons]=-10.0*(roots_N_el[number_roots_found-1]-roots_N_el[0]) + roots_N_el[0];

				    }
				    else
				    {
					E_max_Nelectrons[Nelectrons]=2.0*(roots_N_el[number_roots_found-1]-roots_N_el[0]) + roots_N_el[number_roots_found-1];
					E_min_Nelectrons[Nelectrons]=-2.0*(roots_N_el[number_roots_found-1]-roots_N_el[0]) + roots_N_el[0];
				    }
				    E_center_initiated=1;
				}
			    }


		if(Nelectrons!=0)//final output of matrix of effective Hamiltonian for all found eigenvalues (in separate file)
		{
			char filename_report[1024];
			sprintf(filename_report, "H_eff_roots_alpha%.5f_Nel_%d.txt", alpha, Nelectrons);
			FILE* file_report=fopen_my(filename_report, "w");
			for(int count_roots=0; count_roots<(number_roots_found<10 ? number_roots_found : 10);count_roots++)	
			{
				fprintf(file_report, "\n\n\n**********************\nROOT=%.15le\n DEGENERACY=%d\n\n", roots_N_el[count_roots], roots_degeneracy_N_el[count_roots]);fflush(file_report);
			
				gsl_matrix_complex* Hamiltonian_matrix_report=gsl_matrix_complex_calloc(flat_band_full_space_size, flat_band_full_space_size);
				general_vector_state* eigenstates_report=new general_vector_state[flat_band_full_space_size];
		
				for(int count_initial_state_left=0;count_initial_state_left<flat_band_full_space_size;count_initial_state_left++)	
				for(int count_initial_state_right=0;count_initial_state_right<flat_band_full_space_size;count_initial_state_right++)
				{
					complex addition=H_eff->functional_elements[H_eff->array_index(count_initial_state_left,count_initial_state_right)].compute(roots_N_el[count_roots]);
					complex previous_element=H_eff->ordinary_elements[H_eff->array_index(count_initial_state_left,count_initial_state_right)];
					addition=addition+previous_element;
					gsl_complex buffer;
		   			 GSL_SET_COMPLEX(&buffer,addition.re,addition.im);
		    		gsl_matrix_complex_set(Hamiltonian_matrix_report,count_initial_state_left,count_initial_state_right,buffer);
				}
				//eigenvalues obtaines at zero energy inserted in Heff
				fprintf(file_report, "\nMatrix of Hamiltonian:\n");
				double* preliminary_spectrum=new double[flat_band_full_space_size];
				{
				    int flag_additional_output=0;
				    if(Nelectrons==4 && count_roots==0)
					flag_additional_output=1;
				    int res=diagonalize_and_print_hamiltonian(Hamiltonian_matrix_report,flat_band_basis,eigenstates_report, file_report, preliminary_spectrum, flag_additional_output);
				    fprintf(file_report, "res=%d\n", res);
				}
				delete[] preliminary_spectrum;
				delete[] eigenstates_report;
				gsl_matrix_complex_free(Hamiltonian_matrix_report);
			}

			fclose(file_report);
		}




		    	    delete[] roots_N_el;
			    delete[] roots_degeneracy_N_el;
			}
		}
		
	delete[] preliminary_spectrum;	
	gsl_matrix_complex_free(Hamiltonian_matrix);
	delete[] eigenstates_initial;
	return  1;
}



int H_eff_analysis_2defects(effective_hamiltonian* H_eff, scattering_states* SC, zero_modes* ZM, double ground_state_energy, int flat_band_full_space_size, general_vector_state* flat_band_basis, FILE* file_out)
{
	static int Ncall;
    

	if(ZM->number_modes!=2 || flat_band_full_space_size!=8)
		return -1;

	fprintf(file_out, "Effective Hamiltonian analysis\n");fflush(file_out);
	//check the structure of the basis
	operator_create_annihilate a_spin_up1(SC->number_modes_minus_up+0, true);
	operator_create_annihilate a_spin_up2(SC->number_modes_minus_up+1, true);
	operator_create_annihilate a_spin_down1(SC->number_modes_minus_up+0, false);
	operator_create_annihilate a_spin_down2(SC->number_modes_minus_up+1, false);

	general_operator n1_up=~a_spin_up1*a_spin_up1;
	general_operator n1_down=~a_spin_down1*a_spin_down1;
	general_operator n2_up=~a_spin_up2*a_spin_up2;
	general_operator n2_down=~a_spin_down2*a_spin_down2;
	
	for(int count_basis=0; count_basis<flat_band_full_space_size;count_basis++)
	{
		int n1_up_calc=floor((~flat_band_basis[count_basis]^(n1_up*flat_band_basis[count_basis])).re+0.01);
		int n1_down_calc=floor((~flat_band_basis[count_basis]^(n1_down*flat_band_basis[count_basis])).re+0.01);
		int n2_up_calc=floor((~flat_band_basis[count_basis]^(n2_up*flat_band_basis[count_basis])).re+0.01);
		int n2_down_calc=floor((~flat_band_basis[count_basis]^(n2_down*flat_band_basis[count_basis])).re+0.01);
	
		fprintf(file_out, "count_basis=%d , n1_up=%d n1_down=%d  n2_up=%d n2_down=%d\n", count_basis, n1_up_calc, n1_down_calc, n2_up_calc, n2_down_calc);fflush(file_out);
		//conditions for the basis
		switch (count_basis)
				{
    				case 0:
        			{
        				if(n1_up_calc!=1 ||  n1_down_calc!=1 ||  n2_up_calc!=0 ||  n2_down_calc!=0)
        					return -1;
        				break;
					}
					case 1:
        			{
        				if(n1_up_calc!=0 ||  n1_down_calc!=1 ||  n2_up_calc!=1 ||  n2_down_calc!=0)
        					return -1;       				
        				break;
					}
      				case 2:
        			{
        				if(n1_up_calc!=1 ||  n1_down_calc!=0 ||  n2_up_calc!=0 ||  n2_down_calc!=1)
        					return -1;        				
        				break;
					}
					case 3:
        			{
        				if(n1_up_calc!=0 ||  n1_down_calc!=0 ||  n2_up_calc!=1 ||  n2_down_calc!=1)
        					return -1;
        				break;
					}
					case 4:
        			{
        				if(n1_up_calc!=1 ||  n1_down_calc!=0 ||  n2_up_calc!=1 ||  n2_down_calc!=0)
        					return -1;        				
        				break;
					}
      				case 5:
        			{
        				if(n1_up_calc!=1 ||  n1_down_calc!=0 ||  n2_up_calc!=0 ||  n2_down_calc!=0)
        					return -1;        				
        				break;
					}
					case 6:
        			{
        				if(n1_up_calc!=0 ||  n1_down_calc!=0 ||  n2_up_calc!=1 ||  n2_down_calc!=0)
        					return -1;        				
        				break;
					}
      				case 7:
        			{
        				if(n1_up_calc!=0 ||  n1_down_calc!=0 ||  n2_up_calc!=0 ||  n2_down_calc!=0)
        					return -1;        				
        				break;
					}
       				default:
       				{
       					fprintf(file_out, "Error in check of flat band basis\n");fflush(file_out);
						return -1;
					}	
				}
	}
	//check passed
	//solution of the linear systen to detect parameters
	//diagonal elements of the effective Hamiltonian
	{
		int number_of_H_eff_parameters=5;
		gsl_matrix_complex* A_gsl;
		gsl_vector_complex* x_gsl;
		gsl_vector_complex* b_gsl;
		gsl_permutation * p;
		int* signum;
		gsl_complex buffer;
		A_gsl=gsl_matrix_complex_alloc(number_of_H_eff_parameters,number_of_H_eff_parameters);
		x_gsl=gsl_vector_complex_alloc(number_of_H_eff_parameters);
		b_gsl=gsl_vector_complex_alloc(number_of_H_eff_parameters);
		p=gsl_permutation_calloc(number_of_H_eff_parameters);
		signum=new int[number_of_H_eff_parameters];

			
		GSL_SET_COMPLEX(&buffer,(H_eff->compute_element(0,0, ground_state_energy)).re,0.0);
		gsl_vector_complex_set(b_gsl,0,buffer);
		GSL_SET_COMPLEX(&buffer,(H_eff->compute_element(1,1, ground_state_energy)).re,0.0);
		gsl_vector_complex_set(b_gsl,1,buffer);
		GSL_SET_COMPLEX(&buffer,(H_eff->compute_element(4,4, ground_state_energy)).re,0.0);
		gsl_vector_complex_set(b_gsl,2,buffer);
		GSL_SET_COMPLEX(&buffer,((H_eff->compute_element(5,5, ground_state_energy)).re+(H_eff->compute_element(6,6, ground_state_energy)).re)*0.5,0.0);
		gsl_vector_complex_set(b_gsl,3,buffer);
		GSL_SET_COMPLEX(&buffer,(H_eff->compute_element(7,7, ground_state_energy)).re,0.0);
		gsl_vector_complex_set(b_gsl,4,buffer);

		for(int count_lin_system1=0; count_lin_system1<number_of_H_eff_parameters;count_lin_system1++)
		for(int count_lin_system2=0; count_lin_system2<number_of_H_eff_parameters;count_lin_system2++)
		{
			GSL_SET_COMPLEX(&buffer, 0.0 ,0.0);
			gsl_matrix_complex_set(A_gsl,count_lin_system1,count_lin_system2 ,buffer);
		}

		GSL_SET_COMPLEX(&buffer, -2.0 ,0.0);
		gsl_matrix_complex_set(A_gsl,4,1,buffer);

		GSL_SET_COMPLEX(&buffer, 1.0 ,0.0);
		gsl_matrix_complex_set(A_gsl,0,0,buffer);	
		gsl_matrix_complex_set(A_gsl,1,0,buffer);
		gsl_matrix_complex_set(A_gsl,2,0,buffer);
		gsl_matrix_complex_set(A_gsl,3,0,buffer);
		gsl_matrix_complex_set(A_gsl,4,0,buffer);	
		gsl_matrix_complex_set(A_gsl,4,3,buffer);	

		GSL_SET_COMPLEX(&buffer, -1.0 ,0.0);
		gsl_matrix_complex_set(A_gsl,0,3,buffer);
		gsl_matrix_complex_set(A_gsl,3,1,buffer);

		GSL_SET_COMPLEX(&buffer, 0.5 ,0.0);
		gsl_matrix_complex_set(A_gsl,0,2,buffer);	
		gsl_matrix_complex_set(A_gsl,4,2,buffer);	

		GSL_SET_COMPLEX(&buffer, -0.5 ,0.0);
		gsl_matrix_complex_set(A_gsl,1,2,buffer);	
		gsl_matrix_complex_set(A_gsl,2,2,buffer);	

		GSL_SET_COMPLEX(&buffer, 0.25 ,0.0);
		gsl_matrix_complex_set(A_gsl,2,4,buffer);

		GSL_SET_COMPLEX(&buffer, -0.25 ,0.0);
		gsl_matrix_complex_set(A_gsl,1,4,buffer);

		fprintf(file_out, "Matrix of the linear system:\n");fflush(file_out);
		for(int count_lin_system1=0; count_lin_system1<number_of_H_eff_parameters;count_lin_system1++)
		{
		for(int count_lin_system2=0; count_lin_system2<number_of_H_eff_parameters;count_lin_system2++)
		{
			fprintf(file_out, "%.15le\t", GSL_REAL(gsl_matrix_complex_get(A_gsl,count_lin_system1,count_lin_system2 )));fflush(file_out);
		}
			fprintf(file_out, "\n");
		}


		gsl_linalg_complex_LU_decomp (A_gsl, p, signum);
		gsl_linalg_complex_LU_solve (A_gsl, p, b_gsl, x_gsl);
	

		double const_shift=GSL_REAL(gsl_vector_complex_get(x_gsl,0));
		double chemical_potential=GSL_REAL(gsl_vector_complex_get(x_gsl,1));
		double hubbard_U=GSL_REAL(gsl_vector_complex_get(x_gsl,2));
		double nearest_neighbor_int=GSL_REAL(gsl_vector_complex_get(x_gsl,3));
		double spin_spin_int=GSL_REAL(gsl_vector_complex_get(x_gsl,4));
		double effective_hopping=fabs((H_eff->compute_element(5,6, ground_state_energy)).re);

		
		double determinant_check=GSL_REAL(gsl_linalg_complex_LU_det(A_gsl, signum[0]));
		fprintf(file_out, "determinant check: %.15le\n", determinant_check);fflush(file_out);
		
		fprintf(file_out, "right hand side of the system:\n");fflush(file_out);
		for(int count_lin_system=0; count_lin_system<number_of_H_eff_parameters;count_lin_system++)
		{
			fprintf(file_out, "%.15le\n", GSL_REAL(gsl_vector_complex_get(b_gsl,count_lin_system)));fflush(file_out);
		}

		fprintf(file_out, "const_shift=%.15le\n", const_shift);
		fprintf(file_out, "chemical_potential=%.15le\n", chemical_potential);
		fprintf(file_out, "hubbard_U=%.15le\n", hubbard_U);
		fprintf(file_out, "nearest_neighbor_int=%.15le\n", nearest_neighbor_int);
		fprintf(file_out, "spin_spin_int=%.15le\n", spin_spin_int);
		fprintf(file_out, "effective_hopping=%.15le\n", effective_hopping);
		
		{//for conveninence:output in separate file
		    char  separate_filename[1024];
		    sprintf(separate_filename, "Effective_H_parameters%d.txt", Ncall);
		    FILE* separate_file=fopen_my(separate_filename, "w");
	    
		    fprintf(separate_file, "#const_shift\tchem_pot\thubbard_U\tnearest_neighbour_int\tspin_spin_int\teffective_hopping\n");
		    fprintf(separate_file,"%.15le\t%.15le\t%.15le\t%.15le\t%.15le\t%.15le\n", const_shift, chemical_potential, hubbard_U, nearest_neighbor_int, spin_spin_int, effective_hopping);
		    fclose(separate_file);
		}


		{
			fprintf(file_out, "\n\nFinal diagonalization at the ground state energy\n");
			gsl_matrix_complex* Hamiltonian_matrix=gsl_matrix_complex_calloc(flat_band_full_space_size, flat_band_full_space_size);
			general_vector_state* eigenstates_initial=new general_vector_state[flat_band_full_space_size];
		
			for(int count_initial_state_left=0;count_initial_state_left<flat_band_full_space_size;count_initial_state_left++)	
			for(int count_initial_state_right=0;count_initial_state_right<flat_band_full_space_size;count_initial_state_right++)
			{
				complex addition=H_eff->compute_element(count_initial_state_left,count_initial_state_right, ground_state_energy);
				gsl_complex buffer;
		    	GSL_SET_COMPLEX(&buffer,addition.re,addition.im);
		    	gsl_matrix_complex_set(Hamiltonian_matrix,count_initial_state_left,count_initial_state_right,buffer);
			}
			double* preliminary_spectrum=new double[flat_band_full_space_size];
			int res=diagonalize_and_print_hamiltonian(Hamiltonian_matrix,flat_band_basis,eigenstates_initial, file_out,  preliminary_spectrum);
			gsl_matrix_complex_free(Hamiltonian_matrix);
			delete[] eigenstates_initial;
			delete[] preliminary_spectrum;
		}

		delete[] signum;
		gsl_permutation_free(p);
		gsl_matrix_complex_free(A_gsl);
		gsl_vector_complex_free(x_gsl);
		gsl_vector_complex_free(b_gsl);
	}
	Ncall++;
	return 1;
}

int exact_diagonalization(general_lattice* S1, double alpha, FILE* file_results)
//exact diagonalization for the flat band taking into account all intraband terms
{
	char file_out_name[1024];
	sprintf(file_out_name, "ED_logs_alpha%.5f.txt", alpha);
	FILE* file_out=fopen_my(file_out_name, "w");


//printing of all ED_related flags
	fprintf(file_out, "_ED_calculation=%d\n",_ED_calculation);
	fprintf(file_out, "_ED_numerical=%d\n", _ED_numerical);
	fprintf(file_out, "_ED_save_RAM=%d\n",_ED_save_RAM);
	fprintf(file_out, "_no_C_database=%d\n",_no_C_database);
	fprintf(file_out, "_ED_upper_lower_band_interaction=%d\n",_ED_upper_lower_band_interaction);
	fprintf(file_out, "_ED_zero_modes_interaction=%d\n",_ED_zero_modes_interaction);
	fprintf(file_out, "_ED_full_subspace_analysis=%d\n",_ED_full_subspace_analysis);
	fprintf(file_out, "_ED_no_H_eff_opt=%d\n",_ED_no_H_eff_opt);
	fprintf(file_out, "_ED_Heff_Npoints=%llu\n",_ED_Heff_Npoints);
	fprintf(file_out, "_ED_energy_limit_flag=%d\n",_ED_energy_limit_flag);
	fprintf(file_out, "_ED_energy_limit=%.15le\n",_ED_energy_limit);
	fprintf(file_out, "_ED_consistency_check=%d\n",_ED_consistency_check);
	fprintf(file_out, "_ED_only_1_el=%d\n",_ED_only_1_el);




	if(S1->number_vacancies==3 || S1->number_adatoms==3 || S1->number_vacancies==4 || S1->number_adatoms==4 || S1->number_vacancies==2 || S1->number_adatoms==2)
    {
		{//preparationfor the final summary
			for(int count_n_el=0; count_n_el<=4;count_n_el++)
			{
			    for(int count_level=0; count_level<3;count_level++)
			    {
				collection_for_output.energies[count_n_el][count_level]=0.0;
				if(count_n_el!=3 && count_n_el!=4)
				    collection_for_output.max_ratio[count_n_el][count_level]=0.0;
			    }
			}

		}


		bool flag_adatom_vacancy;
		if(S1->number_vacancies>1)
	    	flag_adatom_vacancy=false;
		else 
	    	flag_adatom_vacancy=true;
	
		scattering_states S1_scattering_modes(S1);
		S1_scattering_modes.compute_scattering_states(2*(flag_adatom_vacancy?S1->number_adatoms:S1->number_vacancies));
		zero_modes  S1_zero_modes(S1, flag_adatom_vacancy);
		S1_zero_modes.compute_all_zero_modes();


		if(!_no_C_database)
		    Global_C_database.format(&S1_zero_modes, &S1_scattering_modes);
		//TEST
//		fprintf(file_out, "START TEST\n");fflush(file_out);
//		test_sums(&S1_zero_modes, &S1_scattering_modes, alpha, file_out);
//		int res_test=test_analytics(&S1_zero_modes, &S1_scattering_modes, alpha, file_out);

		//for ED routines
		//we assume that at least spin up and spin down are equivalent
		if( (S1_scattering_modes.number_modes_plus_up != S1_scattering_modes.number_modes_plus_down) || (S1_scattering_modes.number_modes_minus_up != S1_scattering_modes.number_modes_minus_down ) )
		{
			fprintf(file_out, "spin up VS spin down mismatch\n");fflush(file_out);
			return -2;
		}
		_number_sites=S1_scattering_modes.number_modes_plus_up+S1_scattering_modes.number_modes_minus_up+S1_zero_modes.number_modes;
		fprintf(file_out, "Full number of states in ED=%ld\n", _number_sites);fflush(file_out);
		//indexing convention: first filled band, then zero modes band, then free band
		fprintf(file_out, "Number of filled states: %d; Number zero modes: %d; Number of free states:%d\n", S1_scattering_modes.number_modes_minus_up, S1_zero_modes.number_modes,S1_scattering_modes.number_modes_plus_up );
	
		//ED matrix of flatband operator (only intraband terms)
		basis_vector_state empty_lattice;
		general_vector_state dirac_vacuum(1.0,empty_lattice);
		fprintf(file_out, "Empty lattice:\n");
		dirac_vacuum.print_vector_state(file_out);
		fprintf(file_out, "\n-------------------\n");
		for(int count_sea=0;count_sea<S1_scattering_modes.number_modes_minus_up;count_sea++)
		{
			operator_create_annihilate a_spin_up(count_sea,true);
            operator_create_annihilate a_spin_down(count_sea,false);
			dirac_vacuum=~a_spin_up*~a_spin_down*dirac_vacuum;
		}
		fprintf(file_out, "Dirac vacuum:\n");
		dirac_vacuum.print_vector_state(file_out);
		fprintf(file_out, "\n-------------------\n\n\n");


		int flat_band_full_space_size; //we consider only subspace with  lowest possible Mz
		general_vector_state* flat_band_basis;
		

		if(S1_zero_modes.number_modes==4)
		{
			fprintf(file_out, "Construction of flat band subspace for 4 zero modes\n");
			if(_ED_full_subspace_analysis)
			{
				fprintf(file_out, "Option of full subspace analysis is not yet implemented for 4 modes\n");
				return -1;
			}	
			else
				flat_band_full_space_size=36; //we consider only subspace with  Mz=0

			flat_band_basis=new general_vector_state[flat_band_full_space_size];
			int count_basis_joint=0;

			int count_basis[2];
			for(count_basis[0]=0;count_basis[0]<6;count_basis[0]++)//2 spin up states
			{
				int index_pair[2][2];//first index - spin index
			for(count_basis[1]=0;count_basis[1]<6;count_basis[1]++)//2 spin-down states
			{
				for(int count_spin=0;count_spin<2; count_spin++)
				{
					switch (count_basis[count_spin])
					{
    				case 0:
        			{
        				index_pair[count_spin][0]=0;index_pair[count_spin][1]=1;
        				break;
					}
					case 1:
        			{
        				index_pair[count_spin][0]=0;index_pair[count_spin][1]=2;
        				break;
					}
					case 2:
        			{
        				index_pair[count_spin][0]=0;index_pair[count_spin][1]=3;
        				break;
					}
					case 3:
        			{
        				index_pair[count_spin][0]=1;index_pair[count_spin][1]=2;
        				break;
					}
					case 4:
        			{
        				index_pair[count_spin][0]=1;index_pair[count_spin][1]=3;
        				break;
					}
					case 5:
        			{
        				index_pair[count_spin][0]=2;index_pair[count_spin][1]=3;
        				break;
					}
					default:
       				{
        				//ED: back to default value
       					fprintf(file_out, "Error in construction of flat band basis 4\n");fflush(file_out);
						flatband_default_setup();
						return -3;
					}	
					}
				}

				operator_create_annihilate a_spin_up1(S1_scattering_modes.number_modes_minus_up+index_pair[0][0], true);
				operator_create_annihilate a_spin_up2(S1_scattering_modes.number_modes_minus_up+index_pair[0][1], true);

				operator_create_annihilate a_spin_down1(S1_scattering_modes.number_modes_minus_up+index_pair[1][0], false);
				operator_create_annihilate a_spin_down2(S1_scattering_modes.number_modes_minus_up+index_pair[1][1], false);
	

				flat_band_basis[count_basis_joint]=~a_spin_up1*~a_spin_up2*~a_spin_down1*~a_spin_down2*dirac_vacuum;
				fprintf(file_out, "Flat band basis vector %d:\n", count_basis_joint);
				flat_band_basis[count_basis_joint].print_vector_state(file_out);
				fprintf(file_out, "\n-------------------\n");fflush(file_out);
				count_basis_joint++;

			}
			}


		}
		else if(S1_zero_modes.number_modes==3)
		{
			fprintf(file_out, "Construction of flat band subspace for 3 zero modes\n");
			if(_ED_full_subspace_analysis)
				flat_band_full_space_size=9+3+3+1; //we consider subspaces with  Mz=1/2 (3 electrons), Mz=1 (2 electrons), Mz=1/2 (1 electron) and Mz=0(no electrons at the flatband)
			else
				flat_band_full_space_size=9; //we consider only subspace with  Mz=1/2


			flat_band_basis=new general_vector_state[flat_band_full_space_size];
			for(int count_basis=0;count_basis<9;count_basis++)
			{
				int index_spin_down=count_basis/S1_zero_modes.number_modes;
				operator_create_annihilate a_spin_down(S1_scattering_modes.number_modes_minus_up+index_spin_down, false);
				int index_spin_up1, index_spin_up2;
				switch (count_basis%S1_zero_modes.number_modes)
				{
    				case 0:
        			{
        				index_spin_up1=1;index_spin_up2=2;
        				break;
					}
					case 1:
        			{
        				index_spin_up1=1;index_spin_up2=3;
        				break;
					}
      				case 2:
        			{
        				index_spin_up1=2;index_spin_up2=3;
        				break;
					}
       				default:
       				{
        				//ED: back to default value
       					fprintf(file_out, "Error in construction of flat band basis 3\n");fflush(file_out);
						flatband_default_setup();
						return -3;
					}	
				}
				operator_create_annihilate a_spin_up1(S1_scattering_modes.number_modes_minus_up+index_spin_up1-1, true);
				operator_create_annihilate a_spin_up2(S1_scattering_modes.number_modes_minus_up+index_spin_up2-1, true);

				flat_band_basis[count_basis]=~a_spin_up1*~a_spin_up2*~a_spin_down*dirac_vacuum;
				fprintf(file_out, "Flat band basis vector %d:\n", count_basis);
				flat_band_basis[count_basis].print_vector_state(file_out);
				fprintf(file_out, "\n-------------------\n");fflush(file_out);
			}
			if(_ED_full_subspace_analysis)
			{
				for(int count_basis=9;count_basis<12;count_basis++)
				{
					int index1;
					int index2;
					if(count_basis==9)
					{
						index1=0;
						index2=1;
					}
					if(count_basis==10)
					{
						index1=0;
						index2=2;
					}
					if(count_basis==11)
					{
						index1=1;
						index2=2;
					}
					operator_create_annihilate a_spin_up1(S1_scattering_modes.number_modes_minus_up+index1, true);
					operator_create_annihilate a_spin_up2(S1_scattering_modes.number_modes_minus_up+index2, true);

					flat_band_basis[count_basis]=~a_spin_up1*~a_spin_up2*dirac_vacuum;
					fprintf(file_out, "Flat band basis vector %d:\n", count_basis);
					flat_band_basis[count_basis].print_vector_state(file_out);
					fprintf(file_out, "\n-------------------\n");fflush(file_out);
				}
				for(int count_basis=12;count_basis<15;count_basis++)
				{
					int index1;
					if(count_basis==12)
					{
						index1=0;
					}
					if(count_basis==13)
					{
						index1=1;
					}
					if(count_basis==14)
					{
						index1=2;
					}
					operator_create_annihilate a_spin_up1(S1_scattering_modes.number_modes_minus_up+index1, true);
	
					flat_band_basis[count_basis]=~a_spin_up1*dirac_vacuum;
					fprintf(file_out, "Flat band basis vector %d:\n", count_basis);
					flat_band_basis[count_basis].print_vector_state(file_out);
					fprintf(file_out, "\n-------------------\n");fflush(file_out);
				}

				{
					int count_basis=15;
					flat_band_basis[count_basis]=dirac_vacuum;
					fprintf(file_out, "Flat band basis vector %d:\n", count_basis);
					flat_band_basis[count_basis].print_vector_state(file_out);
					fprintf(file_out, "\n-------------------\n");fflush(file_out);
				}
			}
		}
		else if(S1_zero_modes.number_modes==2)
		{
			fprintf(file_out, "Construction of flat band subspace for 2 zero modes\n");
			if(_ED_full_subspace_analysis)
				flat_band_full_space_size=8; //we consider subspaces with  Mz=0 (two electrons), Mz=1 (1 electron), Mz=2 (two electrons) and Mz=0(no electrons at the flatband)
			else
				flat_band_full_space_size=4; //we consider only subspace with  Mz=0
			flat_band_basis=new general_vector_state[flat_band_full_space_size];
			for(int count_basis=0;count_basis<4;count_basis++)
			{
				int index_spin_down=count_basis/S1_zero_modes.number_modes;
				operator_create_annihilate a_spin_down(S1_scattering_modes.number_modes_minus_up+index_spin_down, false);
				int index_spin_up;
				switch (count_basis%S1_zero_modes.number_modes)
				{
    				case 0:
        			{
        				index_spin_up=0;
        				break;
					}
					case 1:
        			{
        				index_spin_up=1;
        				break;
					}
      				default:
       				{
        				//ED: back to default value
       					fprintf(file_out, "Error in construction of flat band basis 2\n");fflush(file_out);
						flatband_default_setup();
						return -3;
					}	
				}
				operator_create_annihilate a_spin_up(S1_scattering_modes.number_modes_minus_up+index_spin_up, true);
			
				flat_band_basis[count_basis]=~a_spin_down*~a_spin_up*dirac_vacuum;
				if(flat_band_basis[count_basis].basis_coefficients[0].re<0)
					flat_band_basis[count_basis]=-1.0*flat_band_basis[count_basis];
				fprintf(file_out, "index_spin_down=%d index_spin_up=%d Flat band basis vector %d:\n",  index_spin_down, index_spin_up, count_basis);
				flat_band_basis[count_basis].print_vector_state(file_out);
				fprintf(file_out, "\n-------------------\n");fflush(file_out);
				
			}
			//additional spin-up - spin-up state
			if(_ED_full_subspace_analysis)
			{int count_basis=4;
				int index1=0;
				int index2=1;
				bool local_spin=true;
				

				operator_create_annihilate a_spin1(S1_scattering_modes.number_modes_minus_up+index1, local_spin);
				operator_create_annihilate a_spin2(S1_scattering_modes.number_modes_minus_up+index2, local_spin);

				flat_band_basis[count_basis]=~a_spin1*~a_spin2*dirac_vacuum;
				if(flat_band_basis[count_basis].basis_coefficients[0].re<0)
					flat_band_basis[count_basis]=-1.0*flat_band_basis[count_basis];
				fprintf(file_out, "index1=%d index2=%d Flat band basis vector %d:\n",  index1, index2, count_basis);
				flat_band_basis[count_basis].print_vector_state(file_out);
				fprintf(file_out, "\n-------------------\n");fflush(file_out);
				
			}
			//additional single spin-up-state
			if(_ED_full_subspace_analysis)
			{
				int index1=0;
				int index2=1;
				bool local_spin=true;
				

				operator_create_annihilate a_spin1(S1_scattering_modes.number_modes_minus_up+index1, local_spin);
				operator_create_annihilate a_spin2(S1_scattering_modes.number_modes_minus_up+index2, local_spin);
				int count_basis=5;
				flat_band_basis[count_basis]=~a_spin1*dirac_vacuum;
				if(flat_band_basis[count_basis].basis_coefficients[0].re<0)
					flat_band_basis[count_basis]=-1.0*flat_band_basis[count_basis];
				fprintf(file_out, "index1=%d Flat band basis vector %d:\n",  index1, count_basis);
				flat_band_basis[count_basis].print_vector_state(file_out);
				fprintf(file_out, "\n-------------------\n");fflush(file_out);
				
				count_basis=6;
				flat_band_basis[count_basis]=~a_spin2*dirac_vacuum;
				if(flat_band_basis[count_basis].basis_coefficients[0].re<0)
					flat_band_basis[count_basis]=-1.0*flat_band_basis[count_basis];
				fprintf(file_out, "index2=%d Flat band basis vector %d:\n",  index2, count_basis);
				flat_band_basis[count_basis].print_vector_state(file_out);
				fprintf(file_out, "\n-------------------\n");fflush(file_out);

			}
			//additional state - vacuum on flat band
			if(_ED_full_subspace_analysis)
			{int count_basis=7;

		
				flat_band_basis[count_basis]=dirac_vacuum;
				if(flat_band_basis[count_basis].basis_coefficients[0].re<0)
					flat_band_basis[count_basis]=-1.0*flat_band_basis[count_basis];
				fprintf(file_out, "Flat band basis vector %d:\n", count_basis);
				flat_band_basis[count_basis].print_vector_state(file_out);
				fprintf(file_out, "\n-------------------\n");fflush(file_out);
				
			}
		}

	
		//creation of double occupancy operator for zero modes
		general_operator Double_Occupancy_operator;
		DoubleOcc_flatband(&Double_Occupancy_operator, &S1_zero_modes, &S1_scattering_modes);

		//creation of full squared spin operator for zero modes
		general_operator Full_spin2_operator;
		FullSpin_flatband(&Full_spin2_operator, &S1_zero_modes, &S1_scattering_modes);
		//creation of Double Occupancy operator for microscopic model site2
		//general_operator Double_Occupancy_operator_micro2;
		//DoubleOcc_micro(2,&Double_Occupancy_operator_micro2, &S1_zero_modes, &S1_scattering_modes);
		//creation of Double Occupancy operator for microscopic model site0
		//general_operator Double_Occupancy_operator_micro0;
		//DoubleOcc_micro(0,&Double_Occupancy_operator_micro0, &S1_zero_modes, &S1_scattering_modes);
		//creation of full squared charge operator for zero modes
		general_operator Full_charge2_operator;
		FullCharge_flatband(&Full_charge2_operator, &S1_zero_modes, &S1_scattering_modes);
		//creation of squared charge on sublattice operator for zero modes(only even zero modes contribute)
		general_operator Sublat_charge2_operator;
		SublatCharge_flatband(&Sublat_charge2_operator, &S1_zero_modes, &S1_scattering_modes);
		//filling the structure for the operators
		collection_operators.format(4);
		sprintf(collection_operators.captions[0], "Full_spin_squared");
		sprintf(collection_operators.captions[1], "Double_occupancy");
		sprintf(collection_operators.captions[2], "Full_charge_squared");
		sprintf(collection_operators.captions[3], "Sublattice_charge_squared");
		//sprintf(collection_operators.captions[4], "Double_occupancy site 0");
		//sprintf(collection_operators.captions[5], "Double_occupancy site 2");
		collection_operators.operator_for_output[0]=Full_spin2_operator;
		collection_operators.operator_for_output[1]=Double_Occupancy_operator;
		collection_operators.operator_for_output[2]=Full_charge2_operator;
		collection_operators.operator_for_output[3]=Sublat_charge2_operator;
		//collection_operators.operator_for_output[4]=Double_Occupancy_operator_micro0;
		//collection_operators.operator_for_output[5]=Double_Occupancy_operator_micro2;




	
//various Hamiltonians
//////////////////////////
		general_operator H_psi, H_q_psi, H_q_chi_kin;
		double H_psi_shift=-1000.0;
		Hamiltonian_Qpsi(&H_q_psi, &S1_zero_modes, &S1_scattering_modes,  alpha);
		fprintf(file_out, "\nHQ_psi is ready\n");fflush(file_out);
		Hamiltonian_Qchi_kinetic(&H_q_chi_kin, &S1_zero_modes, &S1_scattering_modes,  alpha);
		fprintf(file_out, "\nHQ_chi_kin is ready\n");fflush(file_out);
		Hamiltonian_psi(&H_psi, &S1_zero_modes, &S1_scattering_modes,  alpha);
		fprintf(file_out, "\nH_psi is ready\n");fflush(file_out);
	
		general_vector_state reference_state;


		fprintf(file_out, "\n\n Energy shift \n");fflush(file_out);
		for(int ham_row=0;ham_row<flat_band_full_space_size;ham_row++)
		{
			complex d_occ_current=~flat_band_basis[ham_row]^( Double_Occupancy_operator *flat_band_basis[ham_row]);	
			fprintf(file_out, "       D_occ=%.15le\t%.15le\n", d_occ_current.re, d_occ_current.im); fflush(file_out); 
			if(fabs(d_occ_current)<__IM_LIMIT_ED)
			{	
				reference_state=flat_band_basis[ham_row];

				long int max_index=flat_band_basis[ham_row].index_maximum_coefficient();
				bool initial_flag=_ED_upper_lower_band_interaction;
		    		_ED_upper_lower_band_interaction=true;
				chi_interaction_constant_full=Energy_Qchi(flat_band_basis[ham_row].basis_vectors[max_index], &S1_zero_modes, &S1_scattering_modes).compute(&S1_zero_modes, &S1_scattering_modes, alpha).re;
		    		_ED_upper_lower_band_interaction=false;
				chi_interaction_constant_full_potential=Energy_Qchi(flat_band_basis[ham_row].basis_vectors[max_index], &S1_zero_modes, &S1_scattering_modes).compute(&S1_zero_modes, &S1_scattering_modes, alpha).re;
				chi_interaction_constant_full_potential=chi_interaction_constant_full- chi_interaction_constant_full_potential;
		    		_ED_upper_lower_band_interaction=initial_flag;

				psi_interaction_constant=Energy_Qpsi(flat_band_basis[ham_row].basis_vectors[max_index], &S1_zero_modes, &S1_scattering_modes).compute(&S1_zero_modes, &S1_scattering_modes, alpha).re;
				chi_interaction_constant=Energy_Qchi(flat_band_basis[ham_row].basis_vectors[max_index], &S1_zero_modes, &S1_scattering_modes).compute(&S1_zero_modes, &S1_scattering_modes, alpha).re;



				H_psi_shift=(~flat_band_basis[ham_row]^(H_psi *flat_band_basis[ham_row])).re;	
				fprintf(file_out, "      psi_interaction_constant=%.15le\n   H_psi_shift=%.15le\n       chi_interaction_constant=%.15le\n   chi_interaction_constant_full=%.15le\n  chi_interaction_constant_full_potential=%.15le\n", 
						 psi_interaction_constant, H_psi_shift, chi_interaction_constant, chi_interaction_constant_full, chi_interaction_constant_full_potential);
				break;
			} 
		}
		H_psi=H_psi-H_psi_shift;
		H_q_psi=H_q_psi-psi_interaction_constant;
		H_q_chi_kin=H_q_chi_kin-chi_interaction_constant;
		fprintf(file_out, "\n\n Hamiltonian elements: H_psi, H_q_psi and H_q_chi_kin\n");fflush(file_out);
		for(int ham_row=0;ham_row<flat_band_full_space_size;ham_row++)
		{
			for(int ham_col=0;ham_col<flat_band_full_space_size;ham_col++)
			{
				fprintf(file_out, "\n%d %d: \n", ham_row, ham_col);fflush(file_out);
		
				{complex matrix_element=~flat_band_basis[ham_row]^(H_psi*flat_band_basis[ham_col]);	
				fprintf(file_out, "%.15le\t%.15le\n", matrix_element.re, matrix_element.im); fflush(file_out); }

				{complex matrix_element=~flat_band_basis[ham_row]^(H_q_psi*flat_band_basis[ham_col]);	
				fprintf(file_out, "%.15le\t%.15le\n", matrix_element.re, matrix_element.im); fflush(file_out); }
   	
   				{complex matrix_element=~flat_band_basis[ham_row]^(H_q_chi_kin*flat_band_basis[ham_col]);	
				fprintf(file_out, "%.15le\t%.15le\n", matrix_element.re, matrix_element.im); fflush(file_out); }

			}
		}

////////////////////////////
		//basic Hamiltonian for the perturbation theory
		general_operator H0_full; //includes kinetic energy of the Dirac sea and charge-charge interactions for the zero modes
		H0_full=H_q_chi_kin+H_q_psi;

		general_operator H0_delta;
		H0_delta=H_psi-H_q_psi;

		fprintf(file_out, "\nCheck relative energy shifts\n");
		for(int count_basis=0;count_basis<flat_band_full_space_size;count_basis++)
		{
			double energy_H0=(~flat_band_basis[count_basis]^(H0_full*flat_band_basis[count_basis])).re;	
			
			long int max_index;
			max_index=flat_band_basis[count_basis].index_maximum_coefficient();
			linear_combination_C energy_Q_psi_chi_fast;
			fast_energy_Qchi_psi(flat_band_basis[count_basis].basis_vectors[max_index], &S1_zero_modes, &S1_scattering_modes, &energy_Q_psi_chi_fast);
			double energy_H0_test= energy_Q_psi_chi_fast.compute(&S1_zero_modes, &S1_scattering_modes, alpha).re;
			
			double energy_psi=(~flat_band_basis[count_basis]^(H_psi*flat_band_basis[count_basis])).re;
			fprintf(file_out, "energy_H0=%.15le\tenergy_psi=%.15le\t\n ", energy_H0, energy_psi);fflush(file_out);
			fprintf(file_out, "energy_H0_fast=%.15le\n ", energy_H0_test);fflush(file_out);
		}

//////////////////////////






///construction of effective Hamiltonian: H_psi part
		fprintf(file_out, "List of elements of H_psi including kinetic terms\n");fflush(file_out);
		general_operator H_psi_kin=0.0;
		{

			for(int index_zero_mode1=0;index_zero_mode1<S1_zero_modes.number_modes;index_zero_mode1++)
			for(int index_zero_mode2=0;index_zero_mode2<S1_zero_modes.number_modes;index_zero_mode2++)
			for(int spin1=0;spin1<=1;spin1++)
			for(int spin2=0;spin2<=1;spin2++)
			{
				operator_create_annihilate a1(S1_scattering_modes.number_modes_minus_up+index_zero_mode1, spin1);
				operator_create_annihilate a2(S1_scattering_modes.number_modes_minus_up+index_zero_mode2, spin2);
	
				complex matrix_element=S1_zero_modes.matrix_element(index_zero_mode1, index_zero_mode2, spin1, spin2);
				H_psi_kin=H_psi_kin+matrix_element*~a1*a2;
				fprintf(file_out, "index_zero_mode1=%d index_zero_mode2=%d spin1=%d spin2=%d matrix_element=%.15le + I %.15le\n", 
					index_zero_mode1, index_zero_mode2, spin1, spin2, matrix_element.re, matrix_element.im);fflush(file_out);
			}
		
		}


		effective_hamiltonian H_eff(flat_band_full_space_size);
		gsl_matrix_complex* Hamiltonian_matrix=gsl_matrix_complex_calloc(flat_band_full_space_size, flat_band_full_space_size);
		for(int ham_row=0;ham_row<flat_band_full_space_size;ham_row++)
		{
			for(int ham_col=0;ham_col<flat_band_full_space_size;ham_col++)
			{
				complex matrix_element=~flat_band_basis[ham_row]^(H_psi*flat_band_basis[ham_col]);	
				complex matrix_element_kinetic=~flat_band_basis[ham_row]^(H_psi_kin*flat_band_basis[ham_col]);


				fprintf(file_out, "row=%d   col=%d  pot_el=%.15le + I %.15le     kin_el=%.15le + I %.15le\n", ham_row, ham_col, 
					matrix_element.re, matrix_element.im , matrix_element_kinetic.re, matrix_element_kinetic.im);fflush(file_out);

				gsl_complex buffer;
		    	GSL_SET_COMPLEX(&buffer,(matrix_element+matrix_element_kinetic).re,(matrix_element+matrix_element_kinetic).im);
		    	gsl_matrix_complex_set(Hamiltonian_matrix,ham_row,ham_col,buffer);
			}
		}
		int res=H_eff.import_ordinary_elements(Hamiltonian_matrix);
		if(res<0)
		{
			fprintf(file_out, "Import of ordinary elements into H_eff went wrong \n");fflush(file_out);
			flatband_default_setup();
			return -7;
		}
		res=H_eff_finding_roots(0, &H_eff, &S1_scattering_modes, &S1_zero_modes , flat_band_full_space_size, flat_band_basis, alpha, file_out, file_results);
		if(res<0)
		{
			fprintf(file_out, "Root search for H_eff for flat band processes went wrong");
			fflush(file_out);
			flatband_default_setup();
			return -9;
		}
		if(_ED_full_subspace_analysis && (S1->number_vacancies==2 || S1->number_adatoms==2))
		{
			fprintf(file_out, "\n\n\nH_eff_analysis without interband processes at zero ground state energy:\n");fflush(file_out);
			int res=H_eff_analysis_2defects(&H_eff, &S1_scattering_modes, &S1_zero_modes, 0.0, flat_band_full_space_size, flat_band_basis,  file_out);
			if(res<0)
				fprintf(file_out, "H_eff_analysis failed at zero energy\n");
			fprintf(file_out, "\nH_eff_analysis without interband processes at zero ground state energy finished\n");fflush(file_out);
		}



	{
		fprintf(file_out, "\n\n\n2ND ORDER TERMS in H_eff\n");fflush(file_out);
		
		general_operator_analytic full_H_interaction;
		general_operator_analytic full_Hpsi_interaction;
		general_operator_analytic Hpsi_Q;

		general_operator full_H_interaction_num;
		general_operator full_Hpsi_interaction_num;
		general_operator Hpsi_Q_num;

		fprintf(file_out, "reference state:\n");fflush(file_out);
		reference_state.print_vector_state(file_out);
		fprintf(file_out, "\n");fflush(file_out);
		if(!_ED_numerical)
		{
			allocate_full_V_operator(&full_Hpsi_interaction, &Hpsi_Q, &reference_state, &S1_zero_modes, &S1_scattering_modes, alpha, file_out, &full_H_interaction);
			construct_full_V_operator(&full_Hpsi_interaction, &Hpsi_Q, &reference_state, &S1_zero_modes, &S1_scattering_modes, alpha, file_out, &full_H_interaction);
		}
		else	
		{
			allocate_full_V_operator(&full_Hpsi_interaction_num, &Hpsi_Q_num, &reference_state, &S1_zero_modes, &S1_scattering_modes, alpha, file_out, &full_H_interaction_num);
			construct_full_V_operator(&full_Hpsi_interaction_num, &Hpsi_Q_num, &reference_state, &S1_zero_modes, &S1_scattering_modes, alpha, file_out, &full_H_interaction_num);
		}


		fprintf(file_out, "Construction of interband operator finished\n");fflush(file_out);

		effective_hamiltonian H_eff_check(flat_band_full_space_size);
		gsl_matrix_complex* Hamiltonian_matrix_check=gsl_matrix_complex_calloc(flat_band_full_space_size, flat_band_full_space_size);
		fprintf(file_out, "Construction of H psi operator start\n");fflush(file_out);

		for(int ham_row=0;ham_row<flat_band_full_space_size;ham_row++)
		{
			for(int ham_col=0;ham_col<flat_band_full_space_size;ham_col++)
			{
				general_vector_state_analytic right_vector_analytic;
				if(!_ED_numerical)
				{
					fast_multiplication (&right_vector_analytic, &full_Hpsi_interaction, &(flat_band_basis[ham_col]),&S1_zero_modes, &S1_scattering_modes);
				}
				else
				{
					fast_multiplication (&right_vector_analytic, &full_Hpsi_interaction_num, &(flat_band_basis[ham_col]),&S1_zero_modes, &S1_scattering_modes);					
				}
				general_vector_state right_vector=right_vector_analytic.compute( &S1_zero_modes, &S1_scattering_modes, alpha);//;=(full_Hpsi_interaction*flat_band_basis[ham_col]).compute( &S1_zero_modes, &S1_scattering_modes, alpha);
				
				complex matrix_element_int=~flat_band_basis[ham_row]^right_vector;	
				complex matrix_element_kinetic=~flat_band_basis[ham_row]^(H_psi_kin*flat_band_basis[ham_col]);
				complex matrix_element=matrix_element_int+matrix_element_kinetic;

				gsl_complex buffer;
		    	GSL_SET_COMPLEX(&buffer,matrix_element.re,matrix_element.im);
		    	gsl_matrix_complex_set(Hamiltonian_matrix_check,ham_row,ham_col,buffer);
		    	fprintf(file_out, "%.15le + i %.15le\t", matrix_element.re, matrix_element.im);
			}
			fprintf(file_out, "\n");
		}
		int res=H_eff_check.import_ordinary_elements(Hamiltonian_matrix_check);

		fprintf(file_out, "Construction of H psi operator finished\n");fflush(file_out);
		
		if(!_ED_numerical)
		{
			H_eff_full_addition(flat_band_full_space_size, flat_band_basis, 
        		&full_H_interaction, &Hpsi_Q,  &H_eff_check, 
                	 &S1_zero_modes, &S1_scattering_modes, alpha,
                    	file_out);
		}
		else
		{
			H_eff_full_addition(flat_band_full_space_size, flat_band_basis, 
        		&full_H_interaction_num, &Hpsi_Q_num,  &H_eff_check, 
                	 &S1_zero_modes, &S1_scattering_modes, alpha,
                    	file_out);
		}	

		//report number of terms in rational functions in effective Hamiltonian
		{
			fprintf(file_out, "\n\nH_eff number of nonzero elements:\n");
			H_eff_check.print_sizes(file_out);fflush(file_out);
		}

		if(_ED_output_H_eff && _ED_no_H_eff_opt) //output if no further optimization is made
		{
			char filename[1024];
			sprintf(filename, "_effective_hamiltonian_alpha%.5f_full.txt", alpha);
			FILE* file_out_Heff=fopen_my(filename, "w");
			fprintf(file_out, "\n\n\nOutput of the effective Hamiltonian in file:\n _effective_hamiltonian_full.txt \n");
			H_eff_check.print_effective_hamiltonian(file_out_Heff, alpha);
			fclose(file_out_Heff);
		}

		res=H_eff_finding_roots(4, &H_eff_check, &S1_scattering_modes, &S1_zero_modes ,flat_band_full_space_size, flat_band_basis, alpha, file_out, file_results);

		if(_ED_full_subspace_analysis && (S1->number_vacancies==2 || S1->number_adatoms==2))
		{
			fprintf(file_out, "\n\n\nH_eff_analysis at zero ground state energy:\n");fflush(file_out);
			int res=H_eff_analysis_2defects(&H_eff_check, &S1_scattering_modes, &S1_zero_modes, 0.0, flat_band_full_space_size, flat_band_basis,  file_out);
			if(res<0)
				fprintf(file_out, "H_eff_analysis failed at zero energy\n");
			fprintf(file_out, "\nH_eff_analysis at zero ground state energy finished\n");fflush(file_out);
		}
		if(_ED_full_subspace_analysis && (S1->number_vacancies==2 || S1->number_adatoms==2))
		{
			fprintf(file_out, "\n\n\nH_eff_analysis at real ground state energy (%.15le):\n", collection_for_output.energies[4][0]);fflush(file_out);
			int res=H_eff_analysis_2defects(&H_eff_check, &S1_scattering_modes, &S1_zero_modes, collection_for_output.energies[4][0], flat_band_full_space_size, flat_band_basis,  file_out);
			if(res<0)
				fprintf(file_out, "H_eff_analysis failed at real energy\n");
			fprintf(file_out, "\nH_eff_analysis at real ground state energy finished\n");fflush(file_out);
		}

		gsl_matrix_complex_free(Hamiltonian_matrix_check);

	}




		{//final_output
		    	FILE* ED_summary=fopen_my("ED_summary.txt", "a");
			fprintf(ED_summary, "%.15le\t", alpha);
			for(int count_n_el=0; count_n_el<=4;count_n_el++)
			{
			    for(int count_level=0; count_level<3;count_level++)
			    {
				fprintf(ED_summary, "%.15le\t", collection_for_output.energies[count_n_el][count_level]);
			    }
			    fprintf(ED_summary, "\t\t");
			}
		    	for(int count_n_el=0; count_n_el<=2;count_n_el++)
			{
			    for(int count_ratio=0; count_ratio<3;count_ratio++)
			    {
				fprintf(ED_summary, "%.15le\t", collection_for_output.max_ratio[count_n_el][count_ratio]);
			    }
			    fprintf(ED_summary, "\t\t");
			}

				for(int count_n_el=0; count_n_el<=3;count_n_el++)
			{
			    for(int count_loc=0; count_loc<2;count_loc++)
			    {
				fprintf(ED_summary, "%.15le\t", collection_for_output.localizations[count_n_el][count_loc]);
			    }
			    fprintf(ED_summary, "\t\t");
			}
			
			fprintf(ED_summary, "\n");fflush(ED_summary);
			fclose(ED_summary);
		}

		gsl_matrix_complex_free(Hamiltonian_matrix);
		delete[] flat_band_basis;
		//////////////////////////

		//ED: back to default value
		flatband_default_setup();
		fclose(file_out);
		//////////////////////////
		return 1;
			
	}
	else
	{
		fprintf(file_out, "Number of defects is not equal to 3 or 2\n");fflush(file_out);
		fclose(file_out);
		return -1;
	}
}
