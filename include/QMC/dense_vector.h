#ifndef   __QMC_DV
#define   __QMC_DV
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include "complex.h"
#include "QMC/qmc_openmp.h"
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



//complex vector operations for dense matrixes (BLAS format)
class  complex_vector_dense
{
public:
	double* element;

	int size;
	complex_vector_dense(int size_in=1);
	complex_vector_dense(const complex_vector_dense &A);
	complex_vector_dense& operator=(const complex_vector_dense& source); 
	~complex_vector_dense();
	void format(int size_in);
	void set_element(int i, double  element_in);
	void set_element(int i, complex  element_in);
	complex get_element(int i) const;

	//size of the vector should be the same
	void initialization_from_gsl_vector(gsl_vector_complex* H);
	void initialization_from_gsl_vector(gsl_vector* H);
	//size of the vector should be the same
	void export_to_gsl_vector(gsl_vector_complex* H);

//output
	void print_vector(FILE* out_file);
	void print_vector_re_im(FILE* out_file);
	//arithmetics
//for all arithmetic functions: size should be the same

	//set_zero
	void set_zero();
	friend void cv_copy(complex_vector_dense* dest, complex_vector_dense* source);
	friend void  cv_plus (complex_vector_dense* C, complex_vector_dense* A, complex_vector_dense* B);
	friend void  cv_minus (complex_vector_dense* C, complex_vector_dense* A,complex_vector_dense* B);
	friend void  cv_mult_double (complex_vector_dense* A, double alpha);
	friend void  cv_mult_complex (complex_vector_dense* A, complex alpha);
	friend void  cv_mult_diagonal (complex_vector_dense* A, complex_vector_dense* diag, complex_vector_dense* B);
	friend void  cv_mult_diagonal_conj (complex_vector_dense* A, complex_vector_dense* diag, complex_vector_dense* B);
	friend complex product(complex_vector_dense* left, complex_vector_dense* right, bool flag_conj);//flag_conj = true - right vector is conjugate
};



#endif
