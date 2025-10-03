#ifndef __ED_GVS
#define __ED_GVS

 
#include <stdio.h>
#include <stdlib.h>
#include "complex.h"
#include "exact_diagonalization/basis_vector_state.h"

class general_vector_state
{
public:
  
    long int current_space_dim;//current dimentionality of the state
    bool flag_conjugate;//the same rules as for basis_vector_state
    complex *basis_coefficients;//coefficient before basis vectors: indexes are the same as in array of 
    basis_vector_state* basis_vectors;

    general_vector_state (bool flag_conjugate_in=false);//always starts from current_space_dim=1, dimentionality of basis vectors is defined by  global constants _number_sites
    general_vector_state (complex coefficient_in, basis_vector_state vector_in);
    general_vector_state (double coefficient_in, basis_vector_state vector_in);
    general_vector_state (complex* coefficient_in, basis_vector_state* vector_in, long int current_space_dim_in);
    general_vector_state (general_vector_state* A, general_vector_state* B, bool flag_A_plus, bool flag_B_plus);

    ~general_vector_state();
    general_vector_state (const general_vector_state& A);

    void print_vector_state(FILE* file_out=NULL);
    //prints only those basis vectors, which coefficients are larger than __PRECISION, also prints each basis vector in separate line
    void print_vector_state_only_large(FILE* file_out);
    void print_vector_state_descending(FILE* file_out);
    void print_vector_machine_read(FILE* file_out=NULL);
    void restore_vector_from_file(FILE* file_in=NULL);

    long int index_maximum_coefficient();

    void remove_zeros();
    void operator = (general_vector_state A);
    void operator = (basis_vector_state A);

    general_vector_state operator~();
    general_vector_state operator-();
    general_vector_state operator +(general_vector_state A);
    general_vector_state operator -(general_vector_state A);


    friend general_vector_state operator *(double par,general_vector_state A);
    friend general_vector_state operator *(general_vector_state A,double par);
    friend general_vector_state operator /(general_vector_state A,double par);
 
    friend complex operator ^(general_vector_state A, general_vector_state B);
    friend complex operator ^(general_vector_state A, basis_vector_state b);
    friend complex operator ^(basis_vector_state a, general_vector_state B);

    friend general_vector_state operator *(complex par,general_vector_state A);
    friend general_vector_state operator *(general_vector_state A,complex par);
    friend general_vector_state operator /(general_vector_state A,complex par);
 
    friend general_vector_state operator +(general_vector_state A, basis_vector_state b);
    friend general_vector_state operator +(basis_vector_state b,general_vector_state A);
    friend general_vector_state operator -(general_vector_state A, basis_vector_state b);
    friend general_vector_state operator -(basis_vector_state b,general_vector_state A);

    
   

};


general_vector_state operator +(basis_vector_state b,basis_vector_state c);
general_vector_state operator -(basis_vector_state b,basis_vector_state c);
general_vector_state operator *(complex par,basis_vector_state b);
general_vector_state operator *(basis_vector_state b, complex par);
general_vector_state operator /(basis_vector_state b, complex par);
general_vector_state operator *(double par,basis_vector_state b);
general_vector_state operator *(basis_vector_state b, double par);
general_vector_state operator /(basis_vector_state b, double par);


long int define_combined_space_dim(general_vector_state* A, general_vector_state* B);


#endif
