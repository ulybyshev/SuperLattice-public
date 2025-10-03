#ifndef __ED_BVS
#define __ED_BVS

#include <stdio.h>
#include <stdlib.h>
#include "exact_diagonalization/constants_ED.h"

#define __my_int_type  unsigned int

class basis_vector_state
{
public:

    short int N_sites;//number of sites in the lattice - used to check the consistency with _number_sites variable
    short int N_spin_up;//number of spin up particles in the lattice 
    short int N_spin_down;//number of spin up particles in the lattice 
    bool flag_conjugate;//false is -ket(|>) vector and true if -bra (<|) vector

   
//for fast boolean arrays
    __my_int_type* binary_arrays_spin_up;
    __my_int_type* binary_arrays_spin_down;
    char fast_arrays_size;
    char fast_arrays_type_bitsize;//in bits
    bool n_part_from_arrays(long int count_site, bool spin);
////

    unsigned long long int basis_vector_index(int offset, int Nmodes);//indexing function (0....2^(2*N_modes)-1), first offset sites are neglected, then only Nmodes sites are taken into account
    //returns -1 if input is inconsistent
    int fill_arrays_zero_modes(unsigned long long int basis_index,int offset, int Nmodes);//fills arrays according to index of the vector in the basis (offset and Nmodes have same meaning, first offset sites are completely filled (Dirac sea))
    //returns -1 if input is inconsystent, 1 otherwise


    basis_vector_state();//creates arrays, the whole lattice is emty, N_spin_up=0; N_spin_down=0
    basis_vector_state(const basis_vector_state &A);
    ~basis_vector_state();

    void print_vector_state(FILE* file_out=NULL);//prints the vector into file
    void print_vector_state_machine_read(FILE* file_out=NULL);//prints the vector into file for possible restoration afterwards
    void vector_state_restore_from_file(FILE* file_in=NULL);//restores the vector from file

    basis_vector_state operator~();
    void operator = (basis_vector_state A);
    friend double operator ^(basis_vector_state A, basis_vector_state B);
    friend bool operator ==(basis_vector_state A, basis_vector_state B);
    double phase_factor(long int index, bool spin);//functions imposes proper commutation relations between creation-annihilation operators

};

bool are_equal(basis_vector_state* A1, basis_vector_state* A2); //checks equality WITHOUT TAKING INTO ACCOUNT CONJUGATION

#endif
