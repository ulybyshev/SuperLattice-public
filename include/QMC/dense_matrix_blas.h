#ifndef   __QMC_DM
#define   __QMC_DM
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <cstdlib>
#include "complex.h"
#include "constants.h"
#include <complex>
#include <vector>
#include <cstring>
#include "QMC/qmc_openmp.h"
#include "QMC/dense_vector.h"
#include "QMC/GSL_vector.h"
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

#define _MEMCPY_CHUNK_SIZE 2048
#define _ALIGNMENT_BLOCK  64


extern "C" {
    void zgetrf_(
        const int* m,
        const int* n,
        double* a,
        const int* lda,
        int* ipiv,
        int* info
    );
}//this way no additional header is needed


template <class field_type>
class individual_exponent;   // forward declaration of the template

class  complex_square_dense_matrix
{
private:

	double* element;//in  row-major format:     C_{ij} = i*N +j. real and imaginary part are sequencial
	template<typename>
    friend class individual_exponent; //for speedup, invidiaul_exponent class has full accessto internal array of dense matrix

public:
	int size;

	inline int matrix_index(int i,int j) const ///i-row, j-column
	{
	    return 2*(i*size+j);
	}
	complex_square_dense_matrix(int size_in=1, int empty_par=0);
	complex_square_dense_matrix(const complex_square_dense_matrix &A);
	complex_square_dense_matrix& operator=(const complex_square_dense_matrix& source); 
	~complex_square_dense_matrix();

	void format(int size_in, int empty_par=0);
	void set_to_zero();

/// i- row index, j- j column index
	inline complex get_element (const int& i, const int& j) const noexcept
	{
		int index_joint=matrix_index(i,j);
		return complex(element[index_joint], element[index_joint+1]) ;
	}
	inline void set_element (const int& i, const int& j, const complex& answ) noexcept
	{
		int index_joint=matrix_index(i,j);

		element[index_joint]=answ.re;
		element[index_joint+1]=answ.im;
	}
	inline void set_element (const int& i, const int& j, const double& answ) noexcept
	{
		int index_joint=matrix_index(i,j);

		element[index_joint]=answ;
		element[index_joint+1]=0.0;
	}

	inline void update_element_plus(const int& i, const int& j,const complex& update) noexcept
	{
		int index_joint=matrix_index(i,j);
		element[index_joint]+=update.re;
		element[index_joint+1]+=update.im;
	}

	inline void update_element_minus(const int& i,const  int& j,const complex& update) noexcept
	{
		int index_joint=matrix_index(i,j);
		element[index_joint]-=update.re;
		element[index_joint+1]-=update.im;
	}


	inline void update_element_nult(const int& i, const int& j,const double& update) noexcept
	{
		int index_joint=matrix_index(i,j);
		element[index_joint]*=update;
		element[index_joint+1]*=update;
	}

	inline void update_element_mult(const int& i, const int& j,const complex& update) noexcept
	{
		int index_joint=matrix_index(i,j);
		complex res=complex(element[index_joint], element[index_joint+1])*update;
		element[index_joint]=res.re;
		element[index_joint+1]=res.im;
	}

	double largest_element();

	//size of the matrix should be the same
	void initialization_from_gsl_matrix(gsl_matrix_complex* H);
	void initialization_from_gsl_vector(gsl_vector_complex* H);
/*
	void import_from_sparse_matrix(complex_square_sparse_matrix* A);
*/
	void export_to_gsl_matrix(gsl_matrix_complex* A);

	template <class vector_type>
	void LU_solution(vector_type * x, vector_type* rhs)
	{
	    gsl_matrix_complex* DD;
	    gsl_vector_complex* F;
	    gsl_permutation* p_m;
	    gsl_vector_complex* X_solution;
	    int* signes;
	    int l=this->size;
		
	    DD=gsl_matrix_complex_calloc(l,l);
	    F=gsl_vector_complex_calloc(l);
	    X_solution=gsl_vector_complex_calloc(l);
	    p_m=gsl_permutation_calloc(l);
	    signes=(int*) malloc(l*sizeof(int));
	
	    rhs->export_to_gsl_vector( F);
	    this->export_to_gsl_matrix(DD);
	
	    gsl_linalg_complex_LU_decomp(DD,p_m,signes);
	    gsl_linalg_complex_LU_solve(DD,p_m,F,X_solution);

	    x->initialization_from_gsl_vector(X_solution);
	    gsl_matrix_complex_free(DD);
	    gsl_vector_complex_free(F);
	    gsl_vector_complex_free(X_solution);
	    free(signes);
	    gsl_permutation_free(p_m);
	}

	template <class vector_type>
	void L_solution(vector_type* x, vector_type* rhs)
	{
	    int i_row=0, i_col=0;
	    complex buffer;
	    x->set_element(i_row,rhs->get_element(i_row));
	    for(i_row=1;i_row<this->size;i_row++)
	    {
		buffer=0;
		for(i_col=0;i_col<i_row;i_col++)
		{
		    buffer=buffer+this->get_element(i_row, i_col)*x->get_element(i_col);
		}
		x->set_element(i_row,rhs->get_element(i_row)-buffer);
	    }
	}

	template <class vector_type>
	void U_solution(vector_type* x, vector_type* rhs)
	{
	    int i_row=this->size-1, i_col=0;
	    complex buffer;
	    x->set_element(i_row,rhs->get_element(i_row)/this->get_element(i_row, i_row));
	    for(i_row=this->size-2;i_row>=0;i_row--)
	    {
		buffer=0;
		for(i_col=i_row+1;i_col<this->size;i_col++)
		{
		    buffer=buffer+this->get_element(i_row, i_col)*x->get_element(i_col);
		}
		x->set_element(i_row,(rhs->get_element(i_row)-buffer)/this->get_element(i_row, i_row));
	    }
	}

//output
	void print_matrix(FILE* out_file);
	void print_matrix_re_im(FILE* out_file);

//divide all values below main diagonal in the i_col-th column by diagonal value (diagonal is untouched)
	void divide_by_diagonal(int i_col);
//divide all values in the i_col-th column by  some value
	void divide_by_value(int i_col, complex div_element);
	void set_zero();//ell elements to zero
	void invert_sign();

	void diagonalize(complex_square_dense_matrix* eigenvectors_out, complex_vector_dense* eigenvalues_out);


	complex log_determinant();
	complex determinant();

	//adding 10*tolerance values to all eigenvalues which are (by modulus) smaller than tolerance
	void matrix_reg  ( double tolerance);

	friend void matrix_copy(complex_square_dense_matrix* dest, complex_square_dense_matrix* source);
	friend void matrix_plus (complex_square_dense_matrix* C, complex_square_dense_matrix* A,complex_square_dense_matrix* B);
	friend void matrix_minus (complex_square_dense_matrix* C, complex_square_dense_matrix* A,complex_square_dense_matrix* B);
	friend void matrix_subtract_one (complex_square_dense_matrix* C);
	friend void matrix_add_one (complex_square_dense_matrix* C);
	friend void matrix_mult_double (complex_square_dense_matrix* A, double alpha);
	friend void matrix_mult_complex (complex_square_dense_matrix* A, complex alpha);
	//C should be different from both A and B
	friend void matrix_mult_matrix  (complex_square_dense_matrix* C, complex_square_dense_matrix* A,complex_square_dense_matrix* B, double alpha);
	//same but with openMP parallelization
	friend void matrix_mult_matrix_openmp  (complex_square_dense_matrix* C, complex_square_dense_matrix* A,complex_square_dense_matrix* B);
	
	friend void matrix_mult_diag_r (complex_square_dense_matrix* C, complex_square_dense_matrix* A, complex_vector_gsl* diag);
	friend void matrix_mult_diag_l (complex_square_dense_matrix* C,complex_vector_gsl* diag ,complex_square_dense_matrix* A );
	friend void matrix_mult_vector (complex_square_dense_matrix* C, complex_vector_gsl* x, complex_vector_gsl* b);
	friend void matrix_mult_vector_conj (complex_square_dense_matrix* C, complex_vector_gsl* x, complex_vector_gsl* b);
	friend void matrix_mult_diag_r (complex_square_dense_matrix* C, complex_square_dense_matrix* A, complex_vector_dense* diag);
	friend void matrix_mult_diag_l (complex_square_dense_matrix* C,complex_vector_dense* diag ,complex_square_dense_matrix* A );
	friend void matrix_mult_vector (complex_square_dense_matrix* C, complex_vector_dense* x, complex_vector_dense* b);
	friend void matrix_mult_vector_conj (complex_square_dense_matrix* C, complex_vector_dense* x, complex_vector_dense* b);

};

void matrix_inv  (complex_square_dense_matrix* A_inv, complex_square_dense_matrix* A);
//A_exp=exp(sigma*A); A should be hermitian, sigma is some complex number
void matrix_exp  (complex_square_dense_matrix* A_exp, complex_square_dense_matrix* A, complex sigma);



class  complex_square_dense_matrix_float
{
private:
	float* element;//in  row-major format:     C_{ij} = i*N +j. real and imaginary part are sequencial
public:
	int size;

	inline int matrix_index(int i,int j) const ///i-row, j-column
	{
	    return 2*(i*size+j);
	}
	complex_square_dense_matrix_float(int size_in=1, int empty_par=0);
	complex_square_dense_matrix_float(const complex_square_dense_matrix_float &A);
	complex_square_dense_matrix_float& operator=(const complex_square_dense_matrix_float& source); 
	~complex_square_dense_matrix_float();

	void format(int size_in, int empty_par=0);
	void set_to_zero();

	/// i- row index, j- j column index
	inline complex get_element (int i, int j) const
	{
		int index_joint=matrix_index(i,j);
		return complex(element[index_joint], element[index_joint+1]) ;
	}
	inline void set_element (int i, int j, complex answ)
	{
		int index_joint=matrix_index(i,j);

		element[index_joint]=answ.re;
		element[index_joint+1]=answ.im;
	}
	inline void set_element (int i, int j, double answ)
	{
		int index_joint=matrix_index(i,j);

		element[index_joint]=answ;
		element[index_joint+1]=0.0;
	}

	double largest_element();
	friend void matrix_minus (complex_square_dense_matrix_float* C, complex_square_dense_matrix_float* A,complex_square_dense_matrix_float* B);
};


#endif
