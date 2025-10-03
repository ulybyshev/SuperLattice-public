#ifndef   __SUPER_CHECK_PT
#define   __SUPER_CHECK_PT
#include "input_output.h"
#include "zero_modes.h"
#include "scattering_states.h"
#include "computational_routines.h"
#include "analytical_ED_functions.h"


extern double chi_interaction_constant_full; //takes into account the interaction in upper and lower band
extern double chi_interaction_constant_full_potential; //takes into account the interaction in upper and lower band - minus kinetic energy of the Dirac sea

class check_PT_data
{
public:
	int dim_space;
	basis_vector_state* basis_vectors;
	double energyQ_min; //current minimal excitation energy
	bool flag_initialized;

	//to save the structure of the excitation with energyQ_min
	int index_stateP;
	int index_stateQ;
	int index_stateR;

	int index_zoneP;
	int index_zoneQ;
	int index_zoneR;

	check_PT_data();
	~check_PT_data();

	bool check_and_replace_data(double current_energyQ, general_vector_state_analytic* full_q_vector);

	void print_basis_for_check(FILE* file_out);
	double max_correction_H_Qchi(FILE* file_out,linear_combination_C (*Energy_Qchi) (basis_vector_state basis_vector, zero_modes* ZM, scattering_states* SC), zero_modes* ZM, scattering_states* SC, double alpha );
	double max_correction_V(FILE* file_out, general_operator_analytic* H_interaction,  zero_modes* ZM, scattering_states* SC, double alpha );
	double max_correction_Psi(FILE* file_out, general_operator* H_psi_remaining);

};


#endif