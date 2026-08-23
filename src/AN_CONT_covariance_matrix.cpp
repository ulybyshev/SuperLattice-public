#include "AN_CONT/general_parameters.h"

covariance_matrix_data global_cov_matrix; 

covariance_matrix_data::covariance_matrix_data()
{
	// Covariance matrix support
	complex_square_dense_matrix* covariance_matrix=NULL;       // Full covariance matrix
	complex_square_dense_matrix* covariance_eigenvectors=NULL; // Eigenvectors of covariance matrix (columns are modes)
	complex_vector_dense* covariance_eigenvalues=NULL;         // Eigenvalues of covariance matrix
}


covariance_matrix_data::~covariance_matrix_data()
{
	if(covariance_matrix!=NULL)
		delete covariance_matrix;
	if(covariance_eigenvectors!=NULL)
		delete covariance_eigenvectors;
	if(covariance_eigenvalues!=NULL)
		delete covariance_eigenvalues;
}


// Function to read covariance matrix from file
bool covariance_matrix_data::read_covariance_matrix(const char* filename, FILE* log_file, int Nt_intervals_initial, double error_rescaling)
{
	complex_square_dense_matrix covariance_matrix_initial(Nt_intervals_initial);

	FILE* input_file=fopen(filename, "r");
	for(int i1=0; i1<Nt_intervals_initial; i1++)
	for(int i2=0; i2<Nt_intervals_initial; i2++)
	{
		double buffer;
		fscanf(input_file, "%le", &buffer);
		if(force_sum_rule && (i1==0 || i2==0))
			buffer=0.0;
		covariance_matrix_initial.set_element(i1,i2,buffer);
	}
	fclose(input_file);

	if( _an_cont_verbose)
	{
		fprintf(log_file, "\nInitial Covariance matrix:\n");
		covariance_matrix_initial.print_matrix(log_file);
	}

	fprintf(log_file, "Error rescaling %.15le\n", error_rescaling); 

	//correlator_map.size();

	if(correlator_map.size()!=0)
	{
		covariance_matrix=new complex_square_dense_matrix(correlator_map.size());
		covariance_eigenvectors=new complex_square_dense_matrix(correlator_map.size());
		covariance_eigenvalues=new complex_vector_dense(correlator_map.size());

		fprintf(log_file, "\nFinal correlator mapping:\n");
		for(int n=0; n<correlator_map.size(); n++)
		{
			fprintf(log_file, "%d %d %d \n", correlator_map[n].map1or2,correlator_map[n].mapInd1,correlator_map[n].mapInd2 );
		}

		for(int n=0; n<correlator_map.size(); n++)
		for(int k=0; k<correlator_map.size(); k++)
		{
			int N_k=correlator_map[k].map1or2 ? 2 : 1; 
			int N_n=correlator_map[n].map1or2 ? 2 : 1; 
			double current_element=0.0;

			for(int i_k=0; i_k<N_k; i_k++)
			for(int i_n=0; i_n<N_n; i_n++)
			{
				int i_k_index= i_k==0 ? correlator_map[k].mapInd1 : correlator_map[k].mapInd2;
				int i_n_index= i_n==0 ? correlator_map[n].mapInd1 : correlator_map[n].mapInd2;

				if(i_k_index<0 || i_n_index<0)
				{
					fprintf(log_file, "Critical error in final correlator mapping\n"); fflush(log_file); return false;
				}

				current_element+=covariance_matrix_initial.get_element(i_k_index,i_n_index).re; 
			}

			current_element/=(double (N_k*N_n));
			current_element/=(error_rescaling*error_rescaling);

			if(force_sum_rule && (n==0 || k==0))
				current_element=0.0;
			covariance_matrix->set_element(n,k,current_element);
		}

		if( _an_cont_verbose)
		{
			fprintf(log_file, "\nFinal Covariance matrix:\n");
			covariance_matrix->print_matrix(log_file);
		}

		if(force_sum_rule)
			covariance_matrix->set_element(0,0,-1.0e3);
		covariance_matrix->diagonalize(covariance_eigenvectors, covariance_eigenvalues);

		if(force_sum_rule)
			covariance_eigenvalues->set_element(0,0.0);
		fprintf(log_file, "\nCovariance matrix eigenvalues:\n");
		covariance_eigenvalues->print_vector(log_file);
		//check for negative eigenvalues 
		for(int k=0; k<correlator_map.size(); k++)
		{
			if(covariance_eigenvalues->get_element(k).re<0.0)
			{
				fprintf(log_file, "\nNegative eigenvalues of covariance matrix: fallback into non-covariance matrix case\n");fflush(log_file); return false;
			}
		}

		if( _an_cont_verbose)
		{
			fprintf(log_file, "\nCovariance matrix eigenvectors:\n");
			covariance_eigenvectors->print_matrix(log_file);
		}
	}
	else
	{
		fprintf(log_file, "No correlator_map, can not initialize covariance matrix\n");fflush(log_file); return false;
	}

	return true;

}

void covariance_matrix_data::correlator_convertion( double* correlator_symmetrical, double* error_symmetrical)
{
	double* correlator_old=new double[correlator_map.size()];

	for(int k=0; k<correlator_map.size(); k++)
	{
		correlator_old[k]=correlator_symmetrical[k];	
		error_symmetrical[k]=sqrt(fabs(covariance_eigenvalues->get_element(k)));	
	}
	for(int k=0; k<correlator_map.size(); k++)
	{
		correlator_symmetrical[k]=0.0;	
		for(int j=0; j<correlator_map.size(); j++)
		{
			correlator_symmetrical[k]+=covariance_eigenvectors->get_element(j,k).re*correlator_old[j];
		}
	}

	delete[] correlator_old;
}



 double  covariance_matrix_data::inverse_correlator_convertion( double* correlator_converted, int tau_index)
 {
	double result=0.0;
	for(int k=0; k<correlator_map.size(); k++)
	{
			result+=covariance_eigenvectors->get_element(tau_index,k).re*correlator_converted[k];

	}
	return result;
 }

