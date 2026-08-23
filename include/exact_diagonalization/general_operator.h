#ifndef __ED_GOP
#define __ED_GOP


#include "exact_diagonalization/basis_vector_state.h"
#include "exact_diagonalization/general_vector_state.h"
#include "exact_diagonalization/operator_create_annihilate.h"
#include "exact_diagonalization/operator_product.h"
#include "c_coefficients.h"
#include "input_output.h"
#include <vector> //for std::vector

class general_operator
{
public:
    unsigned long long int number_terms; //number of terms in sum. Starts from one - in this case it's just operator product with only constant_factor;
    //array size is equal to number_terms 
    operator_product* list_terms;//arrays of operator products - stored in array with indexes [0]....[number_terms-1]
  
    general_operator();
    general_operator(unsigned long long int number_terms_in);
    general_operator(operator_create_annihilate a);
    general_operator(complex factor_in, operator_create_annihilate a);
    general_operator(operator_product P);
    general_operator(complex factor_in);
    general_operator(double factor_in);
    
    ~general_operator();

    general_operator(const general_operator& S);
    void operator = (general_operator P);
    void operator = (operator_product P);
    void operator = (operator_create_annihilate a);
    void operator = (complex factor_in);
    void operator = (double factor_in);

    general_operator operator~();

    void format (unsigned long long int  number_terms_in);
    void add_term(C_coefficient placeholder, operator_product additional_term, unsigned long long int additional_term_index);
    void add_term(linear_combination_C placeholder, operator_product additional_term, unsigned long long int additional_term_index);
    void join_term(C_coefficient placeholder, complex add_factor, operator_product additional_term, unsigned long long int index);
   
    complex compute_coefficient(unsigned long long int placeholder1, zero_modes* placeholder2, scattering_states* placeholder3,double placeholder4);
    complex return_coefficient(unsigned long long int placeholder);


    friend general_operator operator *(general_operator S1, general_operator S2);
    friend general_operator operator *(general_operator S, operator_product P);
    friend general_operator operator *(operator_product P, general_operator S);
    friend general_operator operator *(general_operator S, operator_create_annihilate a);
    friend general_operator operator *(operator_create_annihilate a, general_operator S);



    friend general_operator operator +(general_operator S1, general_operator S2); //we do not make identification of equal terms in operators (TODO for future)
    friend general_operator operator -(general_operator S1, general_operator S2); 

    friend general_operator operator +(general_operator S, operator_product P); 
    friend general_operator operator -(general_operator S, operator_product P); 
    friend general_operator operator +(general_operator S, operator_create_annihilate a); 
    friend general_operator operator -(general_operator S, operator_create_annihilate a); 

    friend general_operator operator +(operator_product P, general_operator S); 
    friend general_operator operator -(operator_product P,general_operator S); 
    friend general_operator operator +(operator_create_annihilate a, general_operator S); 
    friend general_operator operator -(operator_create_annihilate a, general_operator S); 

    
    friend general_operator operator +(general_operator S, complex C); 
    friend general_operator operator -(general_operator S, complex C);
    friend general_operator operator +(general_operator S, double C); 
    friend general_operator operator -(general_operator S, double C);

    friend general_operator operator +(complex C, general_operator S); 
    friend general_operator operator -(complex C, general_operator S);
    friend general_operator operator +(double C, general_operator S); 
    friend general_operator operator -(double C, general_operator S);


    friend general_operator operator *(general_operator S, complex C); 
    friend general_operator operator *(complex C, general_operator S); 
    friend general_operator operator /(general_operator S, complex C);
    
    friend general_operator operator *(general_operator S, double C); 
    friend general_operator operator *(double C, general_operator S); 
    friend general_operator operator /(general_operator S, double C);
 

//operators only act on |ket-> vectors 
	friend general_vector_state operator* (general_operator S, general_vector_state alpha);
	friend general_vector_state operator* (general_operator S, basis_vector_state alpha);

    void print_operator(FILE* file_out=NULL);

};


general_operator operator +(operator_product P, complex C); 
general_operator operator -(operator_product P, complex C);
general_operator operator +(operator_product P, double C); 
general_operator operator -(operator_product P, double C);

general_operator operator +(operator_product P1, operator_product P2); 
general_operator operator -(operator_product P1, operator_product P2);

general_operator operator +(complex C, operator_product P);
general_operator operator -(complex C, operator_product P);
general_operator operator +(double C, operator_product P);
general_operator operator -(double C, operator_product P);

//commutator function
general_operator COMM(general_operator *A, general_operator *B); //fast version
general_operator COMM(general_operator A, general_operator B);
general_operator COMM(general_operator A, operator_product B);
general_operator COMM(operator_product A, general_operator B);
general_operator COMM(general_operator A, operator_create_annihilate B);
general_operator COMM(operator_create_annihilate A, general_operator B);
general_operator COMM(general_operator A, complex B);
general_operator COMM( complex A, general_operator B);
general_operator COMM(general_operator A, double B);
general_operator COMM(double A, general_operator B);



//functions for getting normal-ordered operators
//sorting both creation and annihilation operators in inversely normally ordered operator in acsending oreder (spin up first)
//also sets operator product to zero if there are repeating terms and returns false in this case
bool sort_ascending(operator_product* input_product);

//this function already assumes that the opertor is in inverse normal order
//returns 1 if both creation and annihilation operators are sorted in ascending order, and there are no repetitions leading to zero operator product
//return 0 if repetitions are discovered 
//return -1 if no repetitions are dectedm but order is not ascending
int check_ascending(operator_product* input_product);
//same for the whole general_operator
int check_ascending(general_operator* input_operator);

bool are_sorted_equivalent(operator_product* input_productA, operator_product* input_productB);
general_operator remove_repeated_products(general_operator* input_operator);

//WARNING - to speedup the computations, these functions use internal structure of the operator_product class (e.g. indexing of objects in it)
bool check_inverse_normal_order(operator_product* input_product);//checks if the operator product is inversely normally ordered
bool check_inverse_normal_order_equal(operator_product* input_product, int* number_creation=NULL);//same with additional check that number of creation and annihilation operators are equal
//due to indexing conventions - number of annihilation is input_product->number_operators-1-(*number_creation)

general_operator elementary_commutation(operator_product* input_product, bool* flag_fin=NULL);//flag_fin  true if there is nothing to commute, otherwise false
general_operator remove_non_equal_terms(general_operator* input_operator, bool flag_spins_separated=false);//removes all terms where number of creation and annihilation operators is not equal (if flag_spins_separated==true - this property is used for each spin component separately - green function is deiagonal in spin basis)
//works only for normally ordered operator!!
general_operator remove_repeated_operators_terms(general_operator* input_operator); //removes all terms where there are repeated creation of annihilation operators
general_operator inverse_normal_ordering(general_operator* input_operator);//returns equal general operator where all terms are inversely normaly ordered
// (annihilation first, creation second).

//for product of two normally normally ordered operators
general_operator inverse_normal_ordering_2op(general_operator* input_operatorS, general_operator* input_operatorL);//returns equal general operator where all terms are inversely normaly ordered
// (annihilation first, creation second).
//this function already removes terms with repeated creation-annihilation operators and terms with non-equal number of vreation and annihilation operators


/////////////////////
//functions to speedup inverse normal ordering of operator expressions
general_operator build_general_operator_from_terms(const std::vector<operator_product>& terms);
void inverse_normal_ordering_collect(general_operator * input_operator, int stage_number, std::vector<operator_product>& collected_terms);

#endif