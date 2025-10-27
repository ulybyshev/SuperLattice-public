#include "exact_diagonalization/general_operator.h"
#include "observables/operators_from_ED.h"


operators_from_ED_USER_DEFINITION user_defined_ED_operators;


void  user_definition_ED_operators(const general_lattice* Plat, const qmc_potentials_squares* pot_d, const qmc_potentials_squares* pot_c1, const qmc_potentials_matrix* pot_c2, FILE* input_file)
{
     // if this function is empty, no observables are defined
    /*
        User-defined parameters can be placed in the input file, which is opened within this function. The file name can optionally be provided after the -QMC_ED_obs command-line option.
    */
     //general_lattice object contains all necessary information about lattice: size, list of sites, hoppings etc. 
     //qmc_potentials... objects contain all necessary information about interactions
   

    general_operator full_current_operator; //general operator expression
    general_operator local_current_operator; 

    //loop over the whole lattice
    for(int x_coordinate=0; x_coordinate<Plat->N1; x_coordinate++) 
    for(int y_coordinate=0; y_coordinate<Plat->N2; y_coordinate++)
    //for(int sublat=0; sublat<Plat->number_repeated_orbitals; sublat++ ) //possible loop over sublattices
    {
        general_operator a0[2];
        general_operator a1[2]; 
        complex im1(0.0,1.0); //complex number

        for(int spin=0; spin<2; spin++) //loop over spins
        {
            //these functions return object representing fermionic annihilation operator at the site defined by unit cell coordinates, sublattice index and spin
            a0[spin] = a_minus(x_coordinate, y_coordinate, 0, spin);
            a1[spin] = a_minus(x_coordinate+1, y_coordinate, 0, spin);

	     //definition of observable combining creation-annihilation operators (arbitrary complex expression is allowed)
            full_current_operator = full_current_operator
                                  + im1*(~a1[spin]*a0[spin] - ~a0[spin]*a1[spin]);//c++ operator ~is overloaded as Hermitian conjugation

            if(x_coordinate==0 && y_coordinate==0)
                local_current_operator = local_current_operator
                                       + im1*(~a1[spin]*a0[spin] - ~a0[spin]*a1[spin]);
        }
    }
    //saving of all observables, optional caption is used only for better readability of output files
    PUSH_OBSERVABLE_IN_STORAGE(full_current_operator, "full_current");
    PUSH_OBSERVABLE_IN_STORAGE(local_current_operator, "local_current");

    //definition of the two correlators for the operators defined above: the two parameters are simply the indexes of the operators participating in the correlator.
    PUSH_CORR_INDEXES_IN_STORAGE(0,0);
    PUSH_CORR_INDEXES_IN_STORAGE(0,1);

    ;
}
