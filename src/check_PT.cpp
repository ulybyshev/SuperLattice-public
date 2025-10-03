#include "check_PT.h"

double chi_interaction_constant_full=0.0;
double chi_interaction_constant_full_potential=0.0;


check_PT_data::check_PT_data()
{
	dim_space=0;
	energyQ_min=0.0;
	flag_initialized=false;

	index_stateP=-1;
	index_stateQ=-1;
	index_stateR=-1;

	index_zoneP=0;
	index_zoneQ=0;
	index_zoneR=0;
}
check_PT_data::~check_PT_data()
{
	if(dim_space!=0)
		delete[] basis_vectors;
}
bool check_PT_data::check_and_replace_data(double current_energyQ, general_vector_state_analytic* full_q_vector)
{
	if(energyQ_min>current_energyQ || !flag_initialized)
	{
		flag_initialized=true;
		energyQ_min=current_energyQ;

		int basis_count=0;
		basis_vector_state* basis_vectors_temp=new basis_vector_state[full_q_vector->current_space_dim];
		for(int i=0;i<full_q_vector->current_space_dim;i++)
		{
			if(i==0)
			{
				basis_vectors_temp[0]=full_q_vector->basis_vectors[0];
				basis_count++;
			}
			else
			{
				bool flag_coincidence=false;
				for(int j=0;j<basis_count;j++)
				{
					if(basis_vectors_temp[j]==full_q_vector->basis_vectors[i])
					{
						flag_coincidence=true;
						break;
					}
				}
				if(!flag_coincidence)
				{
					basis_vectors_temp[basis_count]=full_q_vector->basis_vectors[i];
					basis_count++;
				}
			}
		}
		if(dim_space!=0)
			delete[] basis_vectors;
		dim_space=basis_count;
		basis_vectors=new basis_vector_state[dim_space];
		for(int i=0;i<dim_space;i++)
		{
			basis_vectors[i]=basis_vectors_temp[i];
		}
		delete[] basis_vectors_temp;
		return true;
	}
	else
		return false;

}



void check_PT_data::print_basis_for_check(FILE* file_out)
{
	fprintf(file_out, "\n\nINITIAL DATA FOR PT APPLICABILITY CORRECTION\n");fflush(file_out);
	fprintf(file_out, "E_q=%.15le\n", energyQ_min);
	fprintf(file_out, "index_stateP=%d index_stateQ=%d index_stateR=%d index_zoneP=%d index_zoneQ=%d index_zoneR=%d\n",
	    index_stateP,index_stateQ, index_stateR, index_zoneP, index_zoneQ, index_zoneR); 
	for(int i=0;i<dim_space;i++)
	{
		basis_vectors[i].print_vector_state(file_out);
		fprintf(file_out, "\n");fflush(file_out); 
	}
}

double check_PT_data::max_correction_H_Qchi(FILE* file_out,  linear_combination_C (*Energy_Qchi) (basis_vector_state basis_vector, zero_modes* ZM, scattering_states* SC), zero_modes* ZM, scattering_states* SC, double alpha )
{
	fprintf(file_out, "\n\nESTIMATE OF H_Q_CHI correction\n#E_q_chi\tE_Q\tratio\n");fflush(file_out);
	double max_ratio=0;
	for(int i=0;i<dim_space;i++)
	{
		double energy_Q_chi=0.0, energy_Q_chi_kin=0.0;
		bool initial_flag=_ED_upper_lower_band_interaction;

		_ED_upper_lower_band_interaction=false;
		energy_Q_chi_kin=Energy_Qchi(basis_vectors[i], ZM, SC).compute(ZM, SC, alpha).re;
		_ED_upper_lower_band_interaction=true;
		energy_Q_chi=Energy_Qchi(basis_vectors[i], ZM, SC).compute(ZM, SC, alpha).re;
		_ED_upper_lower_band_interaction=initial_flag;
		energy_Q_chi=energy_Q_chi - energy_Q_chi_kin - chi_interaction_constant_full_potential;

		fprintf(file_out, "%.15le\t%.15le\t%.15le\n", energy_Q_chi, energyQ_min, fabs(energy_Q_chi/energyQ_min));fflush(file_out);
		if(max_ratio<fabs(energy_Q_chi/energyQ_min))
			max_ratio=fabs(energy_Q_chi/energyQ_min);
	}
	fprintf(file_out, "additional elements in upper/lower bands: \n C_%d %d %d %d in band %d=", index_stateP,index_stateP,index_stateP,index_stateP, index_zoneP);
	{
	    int indexes[4];
	    int flags[4];
	    
	    indexes[0]=index_stateP;
	    indexes[1]=index_stateP;
	    indexes[2]=index_stateP;
	    indexes[3]=index_stateP;

	    flags[0]=index_zoneP;
	    flags[1]=index_zoneP;
	    flags[2]=index_zoneP;
	    flags[3]=index_zoneP;

	    complex C_tilde=C_coefficient_nn(ZM, SC, indexes, flags, alpha);
	    
	    fprintf(file_out, "%.15le\t + I %.15le\n", C_tilde.re, C_tilde.im);fflush(file_out);
	}
	fprintf(file_out, "C_%d %d %d %d in band %d=", index_stateP,index_stateP,index_stateP,index_stateP+1, index_zoneP);
	int index_stateP_limit;
	if(index_zoneP==0)
		index_stateP_limit=ZM->number_modes;
	else if(index_zoneP==-1)
		index_stateP_limit=SC->number_modes_minus_up;
	else if(index_zoneP==1)
		index_stateP_limit=SC->number_modes_plus_up;
	else
		index_stateP_limit=0;

	if(index_stateP+1<index_stateP_limit)
	{
	    int indexes[4];
	    int flags[4];
	    
	    indexes[0]=index_stateP;
	    indexes[1]=index_stateP;
	    indexes[2]=index_stateP;
	    indexes[3]=index_stateP+1;

	    flags[0]=index_zoneP;
	    flags[1]=index_zoneP;
	    flags[2]=index_zoneP;
	    flags[3]=index_zoneP;

	    complex C_tilde=C_coefficient_nn(ZM, SC, indexes, flags, alpha);
	    
	    fprintf(file_out, "%.15le\t + I %.15le\n", C_tilde.re, C_tilde.im);fflush(file_out);
	}
	fprintf(file_out, "C_%d %d %d %d in band %d=", index_stateP,index_stateP,index_stateP,index_stateP+2, index_zoneP);
	if(index_stateP+2<index_stateP_limit)
	{
	    int indexes[4];
	    int flags[4];
	    
	    indexes[0]=index_stateP;
	    indexes[1]=index_stateP;
	    indexes[2]=index_stateP;
	    indexes[3]=index_stateP+2;

	    flags[0]=index_zoneP;
	    flags[1]=index_zoneP;
	    flags[2]=index_zoneP;
	    flags[3]=index_zoneP;

	    complex C_tilde=C_coefficient_nn(ZM, SC, indexes, flags, alpha);
	    
	    fprintf(file_out, "%.15le\t + I %.15le\n", C_tilde.re, C_tilde.im);fflush(file_out);
	}

	fprintf(file_out, "C_%d %d %d %d in band %d=", index_stateP,index_stateP,index_stateP,index_stateP+3, index_zoneP);
	if(index_stateP+3<index_stateP_limit)
	{
	    int indexes[4];
	    int flags[4];
	    
	    indexes[0]=index_stateP;
	    indexes[1]=index_stateP;
	    indexes[2]=index_stateP;
	    indexes[3]=index_stateP+3;

	    flags[0]=index_zoneP;
	    flags[1]=index_zoneP;
	    flags[2]=index_zoneP;
	    flags[3]=index_zoneP;

	    complex C_tilde=C_coefficient_nn(ZM, SC, indexes, flags, alpha);
	    
	    fprintf(file_out, "%.15le\t + I %.15le\n", C_tilde.re, C_tilde.im);fflush(file_out);
	}


	fprintf(file_out, "max_ratio=%.15le\n", max_ratio);fflush(file_out);
	return max_ratio;
}


double check_PT_data::max_correction_V(FILE* file_out, general_operator_analytic* H_interaction,  zero_modes* ZM, scattering_states* SC, double alpha )
{
	fprintf(file_out, "\n\nESTIMATE OF H_V correction\nMATRIX Q V Q\n");fflush(file_out);
	double max_ratio=0;
//formation of the final vector space 
	general_vector_state joint_vector;
	fprintf(file_out, "construction of joint subspace for the correction Hamiltonian (preliminary dimensionality %d)\n", dim_space);
	for(int i=0;i<dim_space;i++)
	{
		fprintf(file_out, "i=%d\n", i);fflush(file_out);
		joint_vector=joint_vector+basis_vectors[i];
	}
	for(int i=0;i<dim_space;i++)
	{
		fprintf(file_out, "i=%d\n", i);fflush(file_out);
		joint_vector=joint_vector+((*H_interaction)*basis_vectors[i]).compute(ZM, SC, alpha);
	}
	int basis_count=0;
	basis_vector_state* basis_vectors_temp=new basis_vector_state[joint_vector.current_space_dim];
	for(int i=0;i<joint_vector.current_space_dim;i++)
	{
		if(i==0)
		{
			basis_vectors_temp[0]=joint_vector.basis_vectors[0];
			basis_count++;
		}
		else
		{
			bool flag_coincidence=false;
			for(int j=0;j<basis_count;j++)
			{
				if(basis_vectors_temp[j]==joint_vector.basis_vectors[i])
				{
					flag_coincidence=true;
					break;
				}
			}
			if(!flag_coincidence)
			{
				basis_vectors_temp[basis_count]=joint_vector.basis_vectors[i];
				basis_count++;
			}
		}
	}
	int dim_space_temp=basis_count;
	fprintf(file_out, "full dimensionality");
	fprintf(file_out, "Full subspace: %d dimensions\n", dim_space_temp);fflush(file_out);
	for(int i=0;i<dim_space_temp;i++)
	{
		basis_vectors_temp[i].print_vector_state(file_out);
		fprintf(file_out, "\n");fflush(file_out); 
	}



	gsl_matrix_complex* wavefunctions=gsl_matrix_complex_calloc(dim_space_temp, dim_space_temp);
	gsl_vector* spectrum=gsl_vector_calloc(dim_space_temp);
	
	gsl_eigen_hermv_workspace* W;
	gsl_matrix_complex* Hamiltonian_matrix=gsl_matrix_complex_calloc(dim_space_temp, dim_space_temp);

	for(int i=0;i<dim_space_temp;i++)
	{
		general_vector_state left_vector=((*H_interaction)*basis_vectors_temp[i]).compute(ZM, SC, alpha);
		for(int j=0;j<dim_space_temp;j++)
		{
				complex matrix_element=~left_vector^basis_vectors_temp[j];
				gsl_complex buffer;
				GSL_SET_COMPLEX(&buffer,matrix_element.re,matrix_element.im);
				gsl_matrix_complex_set(Hamiltonian_matrix,i,j,buffer);
				fprintf(file_out, "%.5le +I %.5le \t", matrix_element.re, matrix_element.im);fflush(file_out);
		}
		fprintf(file_out, "\n");fflush(file_out);
	}
	W=gsl_eigen_hermv_alloc(dim_space_temp);
	gsl_eigen_hermv(Hamiltonian_matrix,spectrum,wavefunctions,W);
	gsl_eigen_hermv_sort(spectrum,wavefunctions,GSL_EIGEN_SORT_VAL_ASC);
	gsl_eigen_hermv_free(W);
	gsl_matrix_complex_free(Hamiltonian_matrix);
	gsl_matrix_complex_free(wavefunctions);

	fprintf(file_out, "SPECTRUM\n#Eigenvalue\tEnergy_qmin\tratio\n");fflush(file_out);

	for(int i=0;i<dim_space_temp;i++)
	{
		fprintf(file_out, "%.15le\t%.15le\t%.15le\n", gsl_vector_get(spectrum,i), energyQ_min, gsl_vector_get(spectrum,i)/energyQ_min );fflush(file_out);
		if(max_ratio<fabs(gsl_vector_get(spectrum,i)/energyQ_min))
			max_ratio=fabs(gsl_vector_get(spectrum,i)/energyQ_min);
	}
	gsl_vector_free(spectrum);
	delete[] basis_vectors_temp;
		fprintf(file_out, "max_ratio=%.15le\n", max_ratio);fflush(file_out);
	return max_ratio;
}



double check_PT_data::max_correction_Psi(FILE* file_out, general_operator* H_psi_remaining)
{
	fprintf(file_out, "\n\nESTIMATE OF H_psi_remaining correction\nMATRIX Q H_tilde_psi Q\n");fflush(file_out);
	double max_ratio=0;

	gsl_matrix_complex* wavefunctions=gsl_matrix_complex_calloc(dim_space, dim_space);
	gsl_vector* spectrum=gsl_vector_calloc(dim_space);
	
	gsl_eigen_hermv_workspace* W;
	gsl_matrix_complex* Hamiltonian_matrix=gsl_matrix_complex_calloc(dim_space, dim_space);

	for(int i=0;i<dim_space;i++)
	{
		general_vector_state left_vector=((*H_psi_remaining)*basis_vectors[i]);
		for(int j=0;j<dim_space;j++)
		{
				complex matrix_element=~left_vector^basis_vectors[j];
				gsl_complex buffer;
				GSL_SET_COMPLEX(&buffer,matrix_element.re,matrix_element.im);
				gsl_matrix_complex_set(Hamiltonian_matrix,i,j,buffer);
				fprintf(file_out, "%.5le +I %.5le \t", matrix_element.re, matrix_element.im);fflush(file_out);
		}
		fprintf(file_out, "\n");fflush(file_out);
	}
	W=gsl_eigen_hermv_alloc(dim_space);
	gsl_eigen_hermv(Hamiltonian_matrix,spectrum,wavefunctions,W);
	gsl_eigen_hermv_sort(spectrum,wavefunctions,GSL_EIGEN_SORT_VAL_ASC);
	gsl_eigen_hermv_free(W);
	gsl_matrix_complex_free(Hamiltonian_matrix);
	gsl_matrix_complex_free(wavefunctions);

	fprintf(file_out, "SPECTRUM\n#Eigenvalue\tEnergy_qmin\tratio\n");fflush(file_out);

	for(int i=0;i<dim_space;i++)
	{
		fprintf(file_out, "%.15le\t%.15le\t%.15le\n", gsl_vector_get(spectrum,i), energyQ_min, gsl_vector_get(spectrum,i)/energyQ_min );fflush(file_out);
		if(max_ratio<fabs(gsl_vector_get(spectrum,i)/energyQ_min))
			max_ratio=fabs(gsl_vector_get(spectrum,i)/energyQ_min);
	}
	gsl_vector_free(spectrum);
		fprintf(file_out, "max_ratio=%.15le\n", max_ratio);fflush(file_out);
	return max_ratio;
}

