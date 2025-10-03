#ifndef   __MY_UNITARY18
#define   __MY_UNITARY18
#include "complex.h"
#include <gsl/gsl_complex.h>
#include <gsl/gsl_complex_math.h>
#include <gsl/gsl_block.h>
#include <gsl/gsl_vector.h>
#include <gsl/gsl_matrix.h>
#include <gsl/gsl_permutation.h>
#include <gsl/gsl_eigen.h>
#include <gsl/gsl_sort_vector.h>
#include <gsl/gsl_blas.h>
#include <gsl/gsl_linalg.h>
#include <math.h>
#include <stdlib.h>
#include <stdio.h>





class unitary_matrix
{
protected:
	double* parameters; //first N(N+1)/2 "a" parameters, then N(N-1)/2 "b" parameters 
public:
	int N;
	complex** elements;//N*N array of elements of the unitary matrix

	unitary_matrix(int size, double* parameters_input=NULL); //initialization by zero parameters
	unitary_matrix(const unitary_matrix& U);//copy constructor
	~unitary_matrix();

	void initialize_random_parameters();
	void compute_elements();
	void test_unitarity(FILE* test_file_output);//result of multiplication U^+*U (should be I) is printed in the file
	int number_parameters();//returns N*N
	double get_parameter(int index);//returns parameter
	void set_parameter(int index, double value);//sets parameter value
	void read_from_file(FILE* file_input);
};


class orthogonal_matrix : public unitary_matrix
{
private:
	int b_index_shift;

public:
	orthogonal_matrix(int size, double*parameters_input= NULL):unitary_matrix (size, NULL) 
	{
		b_index_shift=N*(N+1)/2;
		if(parameters_input!=NULL)
		{
			for(int par_index=0; par_index<N*(N-1)/2;par_index++)
			{
				parameters[par_index+b_index_shift]=parameters_input[par_index];
			}
		}
		this->compute_elements();
	};

	orthogonal_matrix(const orthogonal_matrix& U):unitary_matrix(U)
	{
		b_index_shift=N*(N+1)/2;
	};
	void initialize_random_parameters();
	int number_parameters();//only the b parameters are nonzero in parameters array
	double get_parameter(int index);//returns parameter (indexing is assumed only for b parameters)
	void set_parameter(int index, double value);//sets parameter value
};

#endif