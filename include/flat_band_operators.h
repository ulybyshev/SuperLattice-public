#ifndef   __SUPER_FB
#define   __SUPER_FB
#include "constants.h"
#include "input_output.h"
#include "zero_modes.h"
#include "scattering_states.h"
#include "computational_routines.h"
//include statements for all ED objects
#include "exact_diagonalization/general_operator.h"
#include "c_coefficients.h"
#include "analytical_ED_functions.h"
#include "flat_band_ED.h"


void FullSpin_flatband(general_operator* operator_for_output, zero_modes* ZM, scattering_states* SC);
void DoubleOcc_flatband(general_operator* operator_for_output, zero_modes* ZM, scattering_states* SC);
void FullCharge_flatband(general_operator* operator_for_output, zero_modes* ZM, scattering_states* SC);
void SublatCharge_flatband(general_operator* operator_for_output, zero_modes* ZM, scattering_states* SC);

//index_inside_ham_spin_up - index of spin -up orbital inside full Hmailtonian, which includs two spin blocks
void DoubleOcc_micro(int index_inside_ham_spin_up, general_operator* operator_for_output, zero_modes* ZM, scattering_states* SC);


void Hamiltonian_Qpsi(general_operator* operator_for_output, zero_modes* ZM, scattering_states* SC,double alpha);
void Hamiltonian_Qchi_potential(general_operator* operator_for_output, zero_modes* ZM, scattering_states* SC,double alpha);
void Hamiltonian_Qchi_kinetic(general_operator* operator_for_output, zero_modes* ZM, scattering_states* SC,double alpha);

void Hamiltonian_psi(general_operator* operator_for_output, zero_modes* ZM, scattering_states* SC,double alpha);
linear_combination_C  Energy_Qchi(basis_vector_state basis_vector, zero_modes* ZM, scattering_states* SC);
linear_combination_C  Energy_Qpsi(basis_vector_state basis_vector, zero_modes* ZM, scattering_states* SC);
void fast_energy_Qchi_psi(basis_vector_state basis_vector, zero_modes* ZM, scattering_states* SC, linear_combination_C* energy_result);

#endif