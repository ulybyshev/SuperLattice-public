#ifndef   __QMC_GV
#define   __QMC_GV
#include <math.h>
#include <stdio.h>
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


//complex vector operations
class  complex_vector_gsl
{
public:
	gsl_vector* Re;
	gsl_vector* Im;
	int size;
	complex_vector_gsl(int size_in=1);
	complex_vector_gsl(const complex_vector_gsl &A);
	~complex_vector_gsl();
	void format(int size_in);
	void set_element(int i, double  element);
	void set_element(int i, complex  element);
	complex get_element(int i);
	//size of the vector should be the same
	void initialization_from_gsl_vector(gsl_vector_complex* H);
	//size of the vector should be the same
	void export_to_gsl_vector(gsl_vector_complex* H);
//output
	void print_vector(FILE* out_file);
	void print_vector_re_im(FILE* out_file);
	void set_zero();
//arithmetics
//for all arithmetic functions: size should be the same
	complex_vector_gsl& operator = (const complex_vector_gsl &A);
};

void cv_copy(complex_vector_gsl* dest, complex_vector_gsl* source);

//C=A+B
void  cv_plus (complex_vector_gsl* C, complex_vector_gsl* A, complex_vector_gsl* B);

//C=A-B
void  cv_minus (complex_vector_gsl* C, complex_vector_gsl* A,complex_vector_gsl* B);

//A=alpha*A
void  cv_mult_double (complex_vector_gsl* A, double alpha);

//A=alpha*A
void  cv_mult_complex (complex_vector_gsl* A, complex alpha);

//A=diag_matrix*B
void  cv_mult_diagonal (complex_vector_gsl* A, complex_vector_gsl* diag, complex_vector_gsl* B);
//A=diag_matrix^{+}*B
void  cv_mult_diagonal_conj (complex_vector_gsl* A, complex_vector_gsl* diag, complex_vector_gsl* B);


#endif

