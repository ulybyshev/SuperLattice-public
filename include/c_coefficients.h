#ifndef   __SUPER_C_COEF
#define   __SUPER_C_COEF
#ifdef __OPENMP_USAGE
#include <omp.h>
#define _MAX_THREADS 1
#endif
#include "c_coefficients_database.h"
#include "exact_diagonalization/constants_ED.h"

class C_coefficient
{
public:
	signed char flags[4]; //-1,0 or 1 - denoted the band for the index (for D coefficients, only one )
	short int indexes[4]; //index inside the designated band
	//in case of D coefficients, only 2 first elements in arrays are taken into account;

	bool D_switch; //defines C or D coefficient; (true if D)
	signed char spin_structure; //0 if spin-up-spin-down (doesn't work for D coefficients), 1 of spin-up-spin-up, -1 if spin-down-spn-down;
	bool flag_conjugate;//true if the result should be complex conjugated


	C_coefficient(int* flags_in=NULL, int* indexes_in=NULL, bool D_switch_in=false, int spin_structure_in=0, bool flag_conjugate_in=false);
	C_coefficient(const C_coefficient& A);
	~C_coefficient();

	void operator = (C_coefficient A);

	friend bool operator ==(C_coefficient A, C_coefficient B);

	void print_C_coefficient(FILE* file_out=NULL);
	bool  replace_indexes(int flag_initial, int index_initial, int flag_final, int index_final, complex* delta=NULL, zero_modes* ZM=NULL, scattering_states* SC=NULL,double alpha=0.0 );
	complex compute(zero_modes* ZM, scattering_states* SC,double alpha);
	C_coefficient operator~();
};


class linear_combination_C
{
public:
  
    int current_dim;//current dimentionality
    complex * numerical_factors;//coefficient before basis vectors: indexes are the same as in array of 
    C_coefficient* integrals;
    complex const_shift;

    linear_combination_C ();//always starts from current_dim=1
    linear_combination_C (complex numerical_factor_in, C_coefficient integral_in);
    linear_combination_C (double numerical_factors_in, C_coefficient integral_in);
    linear_combination_C (complex* numerical_factors_in, C_coefficient* integral_in, long int current_dim_in);
    linear_combination_C (linear_combination_C* A, linear_combination_C* B, bool flag_A_plus, bool flag_B_plus);

    ~linear_combination_C();
    linear_combination_C (const linear_combination_C& A);

    void print_combination_C(FILE* file_out=NULL);

    void remove_zeros();
    void operator = (linear_combination_C A);
    void operator = (C_coefficient A);
    void operator = (complex shift_in);

    linear_combination_C operator~();
    linear_combination_C operator-();
    linear_combination_C operator +(linear_combination_C A);
    linear_combination_C operator -(linear_combination_C A);

	complex compute(zero_modes* ZM, scattering_states* SC,double alpha);
    void replace_indexes(int flag_initial, int index_initial, int flag_final, int index_final,  complex* delta=NULL, zero_modes* ZM=NULL, scattering_states* SC=NULL,double alpha=0.0);

    friend linear_combination_C operator *(double par,linear_combination_C A);
    friend linear_combination_C operator *(linear_combination_C A,double par);
    friend linear_combination_C operator /(linear_combination_C A,double par);


    friend linear_combination_C operator *(complex par,linear_combination_C A);
    friend linear_combination_C operator *(linear_combination_C A,complex par);
    friend linear_combination_C operator /(linear_combination_C A,complex par);
 
    friend linear_combination_C operator +(linear_combination_C A, C_coefficient b);
    friend linear_combination_C operator +(C_coefficient b,linear_combination_C A);
    friend linear_combination_C operator -(linear_combination_C A, C_coefficient b);
    friend linear_combination_C operator -(C_coefficient b,linear_combination_C A);

    
    friend linear_combination_C operator +(linear_combination_C A, complex b);
    friend linear_combination_C operator +(complex b,linear_combination_C A);
 
    friend linear_combination_C operator -(linear_combination_C A, complex b);
    friend linear_combination_C operator -(complex b,linear_combination_C A);  

};


linear_combination_C operator +(C_coefficient b,C_coefficient c);
linear_combination_C operator -(C_coefficient b,C_coefficient c);
linear_combination_C operator *(complex par,C_coefficient b);
linear_combination_C operator *(C_coefficient b, complex par);
linear_combination_C operator /(C_coefficient b, complex par);
linear_combination_C operator *(double par,C_coefficient b);
linear_combination_C operator *(C_coefficient b, double par);
linear_combination_C operator /(C_coefficient b, double par);


long int define_combined_dim(linear_combination_C* A, linear_combination_C* B);
double fabs(linear_combination_C A);




#endif