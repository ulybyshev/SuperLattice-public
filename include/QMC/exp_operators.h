#ifndef   __QMC_EXP
#define   __QMC_EXP
#include <math.h>
#include <stdio.h>
#include "complex.h"
#include "QMC/dense_matrix_blas.h"

//#define __DEBUG_CHECKS


//check that elements' indexes m1, m2 do not exceed matrix size should be performed outside
template <class field_type>
class individual_exponent //individual exponent for one non-zero element of single eigenvector of potentials matrix
{
public:
	bool flag_diagonal;//true if the exponent is diagonal
	complex coefficient;
	complex M_element;
	int m1;//m1>=m2; M_element is element of matrix at m1, m2. (M_element conjugated at m2, m1)
	int m2;
	double Phi_M;
	double abs_M;

    individual_exponent(bool flag_diag=true, complex coeff=complex(0.0,0.0), complex m_elem=complex(0.0,0.0), int m1_in=0, int m2_in=0)
        : flag_diagonal(flag_diag), coefficient(coeff), M_element(m_elem), m1(m1_in), m2(m2_in)
        {
        		Phi_M=phase(M_element);
				abs_M=fabs(M_element);
        }

    individual_exponent(const individual_exponent<field_type>& source);
    individual_exponent<field_type>& operator=(const individual_exponent<field_type>& source); 

    ~individual_exponent();

    ///for field updates
    void GF_evolution(complex_square_dense_matrix* GF, field_type current_field);
    complex R_det(complex_square_dense_matrix* GF, field_type new_field, field_type old_field);
    //GF contains the equal time green function (I+E1*...)^{-1} where E1 is the exponent
    //GF is also updated according to changed fields

    //interaction matrix*right_multiplier
	void matrix_mult_l (complex_square_dense_matrix* mult_result, field_type current_field ,const complex_square_dense_matrix* right_multiplier);
	void matrix_mult_l (complex_square_dense_matrix* matrix_for_update, field_type current_field);
	//both function only update (compute) the elements of mult_result, which really change, others stays the same.
	//so mult_result needs prior initialization

//inverse_interaction_matrix*right_multiplier
	void matrix_mult_l_inv (complex_square_dense_matrix* mult_result, field_type current_field ,const complex_square_dense_matrix* right_multiplier);
	void matrix_mult_l_inv (complex_square_dense_matrix* matrix_for_update, field_type current_field);
	//both function only update (compute) the elements of mult_result, which really change, others stays the same.
	//so mult_result needs prior initialization

//left_multiplier*interaction_matrix
	void matrix_mult_r (complex_square_dense_matrix* mult_result,const complex_square_dense_matrix* left_multiplier, field_type current_field);
	void matrix_mult_r (complex_square_dense_matrix* matrix_for_update, field_type current_field);
	//both function only update (compute) the elements of mult_result, which really change, others stays the same.
	//so mult_result needs prior initialization


	void vector_mult(complex_vector_dense* result_vector, field_type current_field, const complex_vector_dense* right_multiplier);
	void vector_mult(complex_vector_dense* vector_for_update, field_type current_field);
	void vector_mult_conj(complex_vector_dense* result_vector, field_type current_field, const complex_vector_dense* right_multiplier);
	void vector_mult_conj(complex_vector_dense* vector_for_update, field_type current_field);
	//all these functions only update vector elements, meaning that is should be upadted beforehand

	complex trace(const complex_square_dense_matrix* GF);
	//returns tr(B*(I-GF))

	void print(FILE* log_file);
};

template <class field_type>
class full_exponent  //full exponent - all non-zero elements of eigenvector for single eigenstate of potentials matrix 
{
public:
	int number_of_exponents;
	individual_exponent<field_type>* exponents;

	full_exponent(int number_of_exponents_in);
	~full_exponent();

  ///for field updates
    void GF_evolution(complex_square_dense_matrix* GF, field_type current_field);

    //interaction matrix*right_multiplier
    void matrix_mult_l (complex_square_dense_matrix* mult_result, field_type current_field , const complex_square_dense_matrix* right_multiplier);
   //inverse_interaction_matrix*right_multiplier 
    void matrix_mult_l_inv (complex_square_dense_matrix* mult_result, field_type current_field , const complex_square_dense_matrix* right_multiplier);
    //left_multiplier*interaction_matrix
    void matrix_mult_r (complex_square_dense_matrix* mult_result, const complex_square_dense_matrix* left_multiplier, field_type current_field );
     void update_attempt (complex* R_det, field_type new_field, field_type old_field, complex_square_dense_matrix* GF);
	//GF first contains the equal time green function (I+E1*...)^{-1} where E1 is the first exponent in a set.
	//after the call, GF contains (I+E1_next*..E1'..EN')^{-1} with all fields updated where EN is the first exponent in a set and E1_next is the first exponent in the next set

    void vector_mult(complex_vector_dense* vector_out, field_type current_field, const complex_vector_dense* vector_in);
	void vector_mult_conj(complex_vector_dense* vector_out, field_type current_field, const complex_vector_dense* vector_in);

	complex full_trace(complex_square_dense_matrix* GF, field_type current_field);
	//GF first contains the equal time green function (I+E1*...)^{-1} where E1 is the first exponent in a set.
//after the call, GF contains (I+E1_next*..E1'..EN')^{-1} with all fields updated where EN is the first exponent in a set and E1_next is the first exponent in the next set


	void print(FILE* log_file);
};





#endif