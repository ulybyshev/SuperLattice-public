#ifndef   __SUPER_OPT
#define   __SUPER_OPT
#include "constants.h"
#include "zero_modes.h"
#include "scattering_states.h"
#include "computational_routines.h"

extern int optimization_potentials_max_iterations;

void restore_hoppings(general_lattice* S_base, general_lattice* S_changed);//reset of changed hoppings in S_changed lattice
int  set_new_hopping(general_lattice* S_changed, int orbital_index, int hopping_index, complex new_hopping);
void  clean_hoppings(general_lattice* S_derivatives);
void  clean_imaginary_hoppings(general_lattice* S_derivatives);

int update_hoppings(bool flag_min_max, general_lattice* S_base, general_lattice* S_derivatives);//returns -1 if some error happened, returns 1 if finished OK
// flag_min_max=true - minimization, false - maximization

void alpha_profile_output(FILE* general_log, general_lattice* S1);
void theta_profile_output(FILE* general_log, general_lattice* S1);

void all_C_flatband_output(general_lattice* S1, double alpha, FILE* file_out);
//output of all C coefficients for inside the flat band for all possible spin combinations and zero modes combinations in a file


double  compute_derivatives(general_lattice* S_base,general_lattice* S_changed,general_lattice* S_derivatives,complex (*observable) (general_lattice*, double), double parameter);
//computation of derivatives with respect to hoppings  for a given observable

complex gradient_optimization(bool flag_min_max, complex (*observable) (general_lattice*, double), double parameter);//performs maximization or minimization for observable
// flag_min_max=true - minimization, false - maximization

double gradient_optimization_potentials( general_lattice* S1);//performs optimization for potentials, maximizing B
void update_potential_parameters(general_lattice* S1, double* derivatives_theta, double* derivatives_X);
double compute_derivatives_potentials(FILE* general_log, zero_modes* S1_zero_modes, scattering_states* S1_scattering_modes, double* derivatives_theta, double* derivatives_X);
//simple computation of derivatives of B with respect to potential parameters
//assumes that the zero modes and scattering statesa re already computed


//left as an example of arguments for optimization routines 
//complex B_computation(general_lattice* Plat,double alpha);//computes B coefficient for given lattice
//complex alpha_max_computation(general_lattice* Plat, double parameter=0.0);

#endif