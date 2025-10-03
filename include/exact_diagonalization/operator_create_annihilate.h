#ifndef __ED_OPCA
#define __ED_OPCA

#include "exact_diagonalization/basis_vector_state.h"
#include "exact_diagonalization/general_vector_state.h"

class operator_create_annihilate
{
public:
    short int index_site; //spans from 0 to _number_sites-1
    bool spin;//false - spin-down; true - spin_up
    bool flag_conjugate;//true - a^+ - create, false - a - annihilate;

    operator_create_annihilate (long int index_site_in=0,bool spin_in=false, bool flag_conjugate_in=false);
    ~operator_create_annihilate();
//operators only act on |ket-> vectors 
    friend general_vector_state operator *(operator_create_annihilate a, general_vector_state alpha);
    friend general_vector_state operator *(operator_create_annihilate a, basis_vector_state alpha);
    void print_operator(FILE* file_out=NULL);
    operator_create_annihilate operator~();
    friend bool operator == (operator_create_annihilate a,operator_create_annihilate b);

};

//returns -2 if the expression is senseless, -1 if the result is 0; and 1 otherwise 
int elementary_action(operator_create_annihilate* a, basis_vector_state* alpha, double* phase_factor, basis_vector_state* result);

//the same, but it changes the initial vector
//phase factor=0, 1 or -1
int elementary_action(operator_create_annihilate* a, basis_vector_state* alpha, int* phase_factor);

#endif