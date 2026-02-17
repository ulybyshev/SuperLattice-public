#ifndef   __AN_CONT_GP
#define   __AN_CONT_GP
#include <stdio.h>
#include <math.h>
#include <stdlib.h>
#include "complex.h"
#include "QMC/errors.h"
//contains the list of parameters which are read from parameter file for analytical continuation


extern bool flag_symmetrization;//symmetrization of the spectral function, if symmetrization is made, the kernel should reflect this too
extern bool flag_ignore_zero;//in this case, the value of correlator at zero Euclidean time is simply ignored

extern double beta; //inverse temperature for analytical continuation code
extern double delta_euclidean_time;//step in Euclidean time
extern int Nt_intervals_half;//final number of Euclidean time points (after symmetrization, etc) to be taken into account 


extern   int model_index;
extern   int N_streams_cond;//number of parallel streams

 
extern   double cond_temperature_start;//initial temperature
extern   int N_cond_temperature;//number of temperature values
extern   double cond_temperature_factor;//temperature decreases by this factor ith each step

extern   long int thermalization_length;//length of thermalization in number of full updates (full update - update of all parameters of the model)
extern   long int analysis_interval;//interval in number of updates between outputs
extern   long int tempering_interval;//tempering exchanges each tempering_interval*N_cond_temperature full updates 
extern   long int total_statistics;//full number of updates in each stream

extern   int N_display_omega_points;
extern   double omega_max_display;

extern   double factor_multiplication_current; 

//parameters for tuning of the acceptance rate - adjusted automatically
extern double minimum_acceptance_rate;
extern double maximum_acceptance_rate;
extern  double mc_proposal_factor;

extern int N_streams_binning;//number of values in bins used for the estimation of the errorbars
//full statistics (Nstreams*total_Statistics) should have at least 200 bins

extern unsigned int global_seed;
extern bool  flag_detailed_output;//output of intermediate values of spectral function and spectral function modelparameter


//for the enforcement of the sum rule - this variable is only taken into account in single-eectron spectral functions
extern bool force_sum_rule;
extern double constant_sum_rule;
//kicks in if 1) we are dealing with the single-electron spectral function; zero point is not neglected; error in it is smaller than exact_threshold

extern double relative_error_tolerance;//points with relative error smaller than this value are ignored

extern bool flag_only_positive_conductivity;//enforces conductivity to be positive (is not applicatble to single particle spectral functions)

extern double omega_int_limit_SP;//numerical limit for the spectral function
extern int N_SP_delta_functions_omega;//number of delta functions in the model

extern std::vector<double> euclidena_time_array;//array of the size Nt_intervals_half, sotring all remaning values of Euclidean time coordinates
double euclidean_time(int count_euclidean_time);

// OPTIMIZATION: Kernel lookup table
double kernel_conductivity(double tau, double omega);
double kernel_SP_spectral(double tau, double omega);//also depends on flag_symmetrization
extern const int N_kernel_omega_points; 
class kernel_table
{
private:
    double** kernel_table_conductivity;  // [Nt_intervals_half][N_kernel_omega_points]
    double (*kernel_func_ptr)(double, double);   //pointer to a kernel function, first arg - EUclidean time, second-real frequency
public:
    double kernel_omega_min;              // Minimum omega in table
    double kernel_omega_max;              // Maximum omega in table  
    double kernel_domega;                 // Omega spacing in table

    double kernel_lookup(int tau_index, double omega); // Fast interpolated lookup
    kernel_table();
    void format(double (*kernel_func_in)(double, double), FILE* log_file);
    ~kernel_table();
};

extern kernel_table global_GK_kernel;

#endif

