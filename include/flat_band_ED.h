#ifndef   __SUPER_ED
#define   __SUPER_ED
#include "constants.h"
#include "input_output.h"
#include "zero_modes.h"
#include "scattering_states.h"
#include "computational_routines.h"
//include statements for all ED objects
#include "exact_diagonalization/general_operator.h"
#include "effective_hamiltonian.h"
#include "analytical_ED_functions.h"
#include "analytical_operators.h"

extern double chi_interaction_constant;
extern double chi_interaction_constant_full; //takes into account the interaction in upper and lower band
extern double psi_interaction_constant;

extern int E_center_initiated;
extern double E_min_Nelectrons[4]; //contains min energy for Nelectron processes to adjust the search limits for the roots of H_eff 
extern double E_max_Nelectrons[4]; //contains max energy for Nelectron processes to adjust the search limits for the roots of H_eff 

int diagonalize_and_print_hamiltonian(gsl_matrix_complex* Hamiltonian_matrix, general_vector_state* flat_band_basis, general_vector_state* eigenstates, FILE* file_out, double* spectrum_out, int flag_add_output=0);
//spectrum is exported in value-ascending order
//if flag_add_output==1 - eigenvalues and correponding spin values are exported sorted according to the abnsolute value of the average of the first operator in collection_operators (it is usually total squared spin for zero modes)

//plotting energy profiles of effective Hamiltonian
int plot_profiles_H_eff(FILE* file_out,  effective_hamiltonian* H_eff, double E_min, double E_max);
//root search for effective Hamiltonian
int H_eff_finding_roots(int Nelectrons, effective_hamiltonian* H_eff, scattering_states* SC,int  flat_band_full_space_size, general_vector_state* flat_band_basis , double alpha,  FILE* file_out, FILE* file_results);
//analysis of the effective Hamiltonian for 2 defects only, output of effective Hubbard interaction, effective spin-spin interaction, hopping, nearest-neighbout interaction and chemical potential
int H_eff_analysis_2defects(effective_hamiltonian* H_eff, scattering_states* SC, zero_modes* ZM, double ground_state_energy, int flat_band_full_space_size, general_vector_state* flat_band_basis, FILE* file_out);
//it is assumed that the structure of the basis is like this:

int exact_diagonalization(general_lattice* S1, double alpha, FILE* file_out);
//exact diagonalization for the flat band taking into account all intraband terms
//returns 1 if OK, -(error code) otherwise

void flatband_default_setup();

double localization(general_vector_state* eigenstate, scattering_states* SC, zero_modes* ZM);


struct  data_collection
{
    double energies[5][3];//for 3 lowest energy  levels for 0,1,2,3,4-electron excitations
    double max_ratio[3][3]; //for chi, psi_remaining and V corrections
    double localizations[5][2];//for 2 lowest states woth S=1/2, and 0,1,2,3 - electron excitations
};



class  operators_collection
{//contains operators to be computed for the eigenvectors
public:
    int number_operators_for_output;
    char** captions;
    general_operator* operator_for_output;
    operators_collection();
    void format(int number_in);
    ~operators_collection();
};

extern operators_collection collection_operators;

extern data_collection collection_for_output;

#endif