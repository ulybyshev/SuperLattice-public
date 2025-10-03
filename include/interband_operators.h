#ifndef   __SUPER_A_IB
#define   __SUPER_A_IB
#include "input_output.h"
#include "zero_modes.h"
#include "scattering_states.h"
#include "computational_routines.h"
#include "effective_hamiltonian.h"
#include "analytical_ED_functions.h"


int H_1el_excitations_complete_analytic(general_operator_analytic* operator_for_output, int index_zone, int index_state,zero_modes* ZM, scattering_states* SC);
int H_2el_excitations_up_down_analytic(general_operator_analytic* operator_for_output, int index_zoneP, int index_stateP,int index_zoneQ, int index_stateQ, zero_modes* ZM, scattering_states* SC,double alpha);
int H_2el_excitations_one_spin_analytic(general_operator_analytic* operator_for_output, int index_zoneP, int index_stateP,int index_zoneQ, int index_stateQ, zero_modes* ZM, scattering_states* SC,double alpha, bool spin);
int H_2el_excitations_equalP_analytic(general_operator_analytic* operator_for_output, int index_zone, int index_state, zero_modes* ZM, scattering_states* SC);


int H_3el_excitations_up_down_analytic(general_operator_analytic* operator_for_output, 
    int index_zoneP, int index_stateP,int index_zoneQ, int index_stateQ,int index_zoneR, int index_stateR, 
        zero_modes* ZM, scattering_states* SC,double alpha);
int H_3el_excitations_one_spin_analytic(general_operator_analytic* operator_for_output, 
    int index_zoneP, int index_stateP,int index_zoneQ, int index_stateQ,int index_zoneR, int index_stateR, 
        zero_modes* ZM, scattering_states* SC,double alpha, bool spin);
int H_3el_excitations_equalP_analytic(general_operator_analytic* operator_for_output, int index_zoneP, int index_stateP,int index_zoneQ, int index_stateQ, zero_modes* ZM, scattering_states* SC,double alpha);


#endif