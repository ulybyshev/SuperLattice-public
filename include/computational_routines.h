#ifndef   __SUPER_CR
#define   __SUPER_CR
#include "zero_modes.h"
#include "scattering_states.h"


complex C_coefficient_nn(zero_modes* ZM, scattering_states* SC, int* indexes, int* flags, double alpha);
complex C_coefficient_nn(zero_modes* ZM, scattering_states* SC, short int* indexes, signed char* flags, double alpha);
//computation of the tilde C coefficient (see notes) for long range interactions.
// alpha is a general rescale factor for all interactions except on-site.
//4 indexes are supplied in the array,
// correponding flag for each index is equal to -1 if we take state from lower band, 0 if we take zero mode and 1 for upper mode

complex C_coefficient_spin_nn(zero_modes* ZM, scattering_states* SC, int* indexes, int* flags, bool spin, double alpha);
complex C_coefficient_spin_nn(zero_modes* ZM, scattering_states* SC, short int* indexes, signed char* flags, bool spin, double alpha);
//computation of the C_spin coefficient (see notes) for long range interactions,
// alpha is a general rescale factor for all interactions except on-site.
// 4 indexes are supplied in the array,
//spin=true correcponds to the spin up, spin=false corresponds to the spin down
// correponding flag for each index is equal to -1 if we take state from lower band, 0 if we take zero mode and 1 for upper mode


complex D_coefficient_spin_nn(zero_modes* ZM, scattering_states* SC, int* indexes, int* flags, bool spin, double alpha);
complex D_coefficient_spin_nn(zero_modes* ZM, scattering_states* SC, short int* indexes, signed char* flags, bool spin, double alpha);
//computation of the D_spin coefficient (for nbilinear terms in interaction) for long range interactions,
// alpha is a general rescale factor for all interactions except on-site.
// 2 indexes are supplied in the array,
//spin=true correcponds to the spin up, spin=false corresponds to the spin down
// correponding flag for each index is equal to -1 if we take state from lower band, 0 if we take zero mode and 1 for upper mode

//computation of effective spin spin interactions from single-spin excitations
void average_onsite_nn_interaction(zero_modes* ZM, scattering_states* SC,double alpha, double* onsite, double* nn_interaction);

//computation of effective Coulomb on-site interaction for a given zero mode
double charge_onsite_interaction(zero_modes* ZM, scattering_states* SC,int index_zero_mode, double alpha);
//computation of effective density-density interaction for given two zero modes
double charge_nn_interaction(zero_modes* ZM, scattering_states* SC,int index_zero_mode1,int index_zero_mode2, double alpha);
//computation of interaction term tilde C_iijk for 3 zero modes
complex zero_modes_triple_interaction(zero_modes* ZM, scattering_states* SC,int index_zero_mode1,int index_zero_mode2, int index_zero_mode3, double alpha);

//combines tilde Cijkk and tilde Ciiij to optimize the potential for the flat band terms 
double flatband_optimization(zero_modes* ZM, scattering_states* SC,int index_zero_mode1,int index_zero_mode2, int index_zero_mode3, double alpha);


//computes sum of tilde Cijkk and Cikkj coefficients, where k is the state in the lower band
complex single_band_Cijkk (zero_modes* ZM, scattering_states* SC, int index_zero_mode1, int index_zero_mode2,double alpha, int band);
complex single_band_Cikkj (zero_modes* ZM, scattering_states* SC, int index_zero_mode1, int index_zero_mode2,double alpha, int band);
complex single_band_Ckijk (zero_modes* ZM, scattering_states* SC, int index_zero_mode1, int index_zero_mode2,double alpha, int band);
//band==0  - zero modes, -1 - lower band, 1-  upper band

complex single_band_spin_Cijkk (zero_modes* ZM, scattering_states* SC, int index_zero_mode1, int index_zero_mode2,double alpha, int band, bool spin);
complex single_band_spin_Cikkj (zero_modes* ZM, scattering_states* SC, int index_zero_mode1, int index_zero_mode2,double alpha, int band, bool spin);
complex single_band_spin_Ckijk (zero_modes* ZM, scattering_states* SC, int index_zero_mode1, int index_zero_mode2,double alpha, int band, bool spin);



void normalization_check(zero_modes* ZM, scattering_states* SC, bool spin, int index_orbital_without_spin, double* norm_lower, double* norm_upper, double* norm_zero);

//computes all flat band terms (not connected to any exciations to non-zero bands) and puts them into results array
//the content of the results array (see notes):
/*
0- tilde C_iiii

1- tilde C_iijj 
2- C_spinup_iijj
3- C_spindown_iijj

4- tilde C_ijji
5- C_spinup_ijjj
6- C_spindpwn_ijji

7- tilde C_iiij
8- C_spinup_iiij
9- C_spindown_iiij
10- tilde C_jjji
11- C_spinup_jjji
12- C_spindown_jjji

13- tilde C_ijkk
14- C_spinup_ijkk
15- C_spindown_ijkk

16- tilde C_ikkj
17- C_spinup_ikkj
18- C_spindown_ikkj

19- onsite charge-charge interaction (written as n_spinup n_spindown)
20- nn charge-charge interaction (nn interaction is written as sum over pairs of sites, thus no 1/2 in front of it)
21- effective onsite charge-charge interaction
22- effective frustrated spin-spin coupling
23- effective non-frustrated XX-YY spin-spin coupling
24- effective non-frustrated ZZ spin-spin coupling
*/
const int N_flat_band_terms=25;
void flat_band_terms(zero_modes* ZM, scattering_states* SC, int index_zero_mode1, int index_zero_mode2,int index_zero_mode3,double alpha, complex* results);


#endif