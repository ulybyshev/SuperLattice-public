#ifndef __ED_OPP
#define __ED_OPP


#include "exact_diagonalization/basis_vector_state.h"
#include "exact_diagonalization/general_vector_state.h"
#include "exact_diagonalization/operator_create_annihilate.h"

class operator_product
{
public:
    char number_operators; //starts from 1 - it means that it's just numerical (complex) constant, number of a operators is equal to number_operators-1
    complex constant_factor;
    //array size is equal to number_operators (first element is neglected)
    operator_create_annihilate* list_operators ;//arrays of operators starts from most left-hand-side - a_0 a_1 a_2... - stored in array with indexes [1]....[number_operators-1]
    //if act on a vector - last operator acts first
   	//so, physical nuber of operators a is equal to number_operators-1;

    operator_product();
    operator_product(long int number_operators_in);
    operator_product(operator_create_annihilate a);
    operator_product(complex factor_in, operator_create_annihilate a);
    operator_product(complex factor_in);
    ~operator_product();

    operator_product(const operator_product& P);
    void operator = (operator_product P);
    void operator = (operator_create_annihilate a);
    void operator = (complex factor_in);
    void operator = (double factor_in);

    operator_product operator~();
    operator_product operator-();

//operators only act on |ket-> vectors 
    friend operator_product operator *(operator_create_annihilate a, operator_product P); //a goes  in the beginning of the array of operators
    friend operator_product operator *(operator_product P, operator_create_annihilate a); //a goes  in the end of the array of operators
    friend operator_product operator *(operator_product P1, operator_product P2); //P1 left, P2 right (acts on vectors first)

	friend general_vector_state operator* (operator_product P, general_vector_state alpha);
	friend general_vector_state operator* (operator_product P, basis_vector_state alpha);

//update of the constant_factor
    friend operator_product operator *(complex C, operator_product P); 
    friend operator_product operator *(operator_product P, complex C); 
    friend operator_product operator *(double C, operator_product P); 
    friend operator_product operator *(operator_product P, double C);
    friend operator_product operator /(operator_product P, complex C); 
    friend operator_product operator /(operator_product P, double C);

    void print_operator_product(FILE* file_out=NULL);

};


operator_product operator * (operator_create_annihilate a, operator_create_annihilate b);

//update of the constant_factor
operator_product operator *(complex C, operator_create_annihilate a); 
operator_product operator *(operator_create_annihilate a, complex C); 
operator_product operator *(double C, operator_create_annihilate a); 
operator_product operator *(operator_create_annihilate a, double C);
operator_product operator /(operator_create_annihilate a, complex C); 
operator_product operator /(operator_create_annihilate a, double C);



//returns -2 if the expression is senseless, -1 if the result is 0; and 1 otherwise, hpase_ factor includes also complex  umber from the operatot product
int elementary_action (operator_product* a_prod, basis_vector_state* alpha, complex* phase_factor);
//if result is negative, the content of basis _vector is not defined and should not be used in further calculations

//special version of the function above: assumes the structure of the operator product:  Const,  n_x, or (n_x n_y) or (n_x (1-n_y)) 
int elementary_action_Q (operator_product* a_prod, basis_vector_state* alpha, complex* phase_factor);

#endif