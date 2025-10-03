#ifndef   __SUPER_A_ED_OP
#define   __SUPER_A_ED_OP
#include "zero_modes.h"
#include "scattering_states.h"
#include "c_coefficients.h"
#include "analytical_ED_vector_state.h"
#include "exact_diagonalization/general_operator.h"


class general_operator_analytic
{
public:
    unsigned long long int number_terms; //number of terms in sum. Starts from one - in this case it's just operator product with only constant_factor;
    //array size is equal to number_terms 
    operator_product* list_terms;//arrays of operator products - stored in array with indexes [0]....[number_terms-1]
  	linear_combination_C* list_integral_combinations;

    general_operator_analytic(unsigned long long int number_terms_in=1);
    general_operator_analytic(linear_combination_C factor_in, operator_product P);
     general_operator_analytic(C_coefficient factor_in, operator_product P);

    void format(unsigned long long int number_terms_in);
    complex compute_coefficient(unsigned long long int index_in, zero_modes* ZM, scattering_states* SC,double alpha);
    linear_combination_C return_coefficient(unsigned long long int index_in);

    ~general_operator_analytic();

    general_operator_analytic(const general_operator_analytic& S);
    void operator = (general_operator_analytic P);
    general_operator_analytic operator~();

    void add_term(  C_coefficient factor_in, operator_product P, unsigned long long int index);
    void add_term(  linear_combination_C factor_in, operator_product P, unsigned long long int index);
    void join_term(C_coefficient factor_in, complex add_factor, operator_product placeholder, unsigned long long int index);
    friend general_operator_analytic operator *(general_operator_analytic S, operator_product P);
    friend general_operator_analytic operator *(operator_product P, general_operator_analytic S);
    friend general_operator_analytic operator *(general_operator_analytic S, operator_create_annihilate a);
    friend general_operator_analytic operator *(operator_create_annihilate a, general_operator_analytic S);


    friend general_operator_analytic operator +(general_operator_analytic S1, general_operator_analytic S2); //we do not make identification of equal terms in operators (TODO for future)
    friend general_operator_analytic operator -(general_operator_analytic S1, general_operator_analytic S2); 

  
    friend general_operator_analytic operator *(general_operator_analytic S, complex C); 
    friend general_operator_analytic operator *(complex C, general_operator_analytic S); 
    friend general_operator_analytic operator /(general_operator_analytic S, complex C);
    
    friend general_operator_analytic operator *(general_operator_analytic S, double C); 
    friend general_operator_analytic operator *(double C, general_operator_analytic S); 
    friend general_operator_analytic operator /(general_operator_analytic S, double C);
 

//operators only act on |ket-> vectors 
	friend general_vector_state_analytic operator* (general_operator_analytic S, general_vector_state alpha_vec);
	friend general_vector_state_analytic operator* (general_operator_analytic S, basis_vector_state alpha_vec);

    void print_operator_analytic(FILE* file_out=NULL);
    void print_operator_analytic_computed(zero_modes* ZM, scattering_states* SC,double alpha,FILE* file_out=NULL);

};


general_operator_analytic operator *(operator_product P, linear_combination_C C);
general_operator_analytic operator *(linear_combination_C C, operator_product P);
general_operator_analytic operator *(operator_product P, C_coefficient C);
general_operator_analytic operator *(C_coefficient C, operator_product P);


#endif

