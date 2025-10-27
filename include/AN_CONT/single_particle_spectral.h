#ifndef   __AN_CONT_SP
#define   __AN_CONT_SP
#include <stdio.h>
#include <math.h>
#include <stdlib.h>
#include "AN_CONT/general_parameters.h"


//model of conductivity as a set of delta functions - these parameters are taken from the input file
extern int N_SP_delta_functions_omega;//number of delta functions in the model
extern double omega_int_limit_SP;//numerical limit for the spectral function
class SP_model_delta_functions
{
public:
	int number_parameters=2* N_SP_delta_functions_omega;//maximal possible number of parameters
	int number_varying_parameters=2* N_SP_delta_functions_omega; //even indexes - positions of delta functions, odd - coefficients in fron of them

	int* indexes_varying_parameters;
	double* min_values;
	double* max_values;
	double*  conductivity_parameters;
	double*  conductivity_initial_parameters;

	SP_model_delta_functions();
	
	~SP_model_delta_functions();
	
	SP_model_delta_functions(const SP_model_delta_functions &A);
	SP_model_delta_functions& operator = (const SP_model_delta_functions &A);
	void corr_from_spectral_func_model(double* current_correlator);
	
	double value(double omega_min, double omega_max);
	double width_proposal(int count_var_par);//some guess about the width of the distribution for the variable parameter with corresponding index
    
    void update_variable(int index_for_update, unsigned int thread_rnd_seed, double width_proposal);//updates one variable, index=0...number_varying_parameters-1; 
    //thread_rnd_seen is for random number generator, width_proposal - with width of proposal distribution 

    double control_sum_rule();//controls sum rule

	bool parameter_limits_local(int count_var_par);//returns false if the corresponding varying  parameter is outside its bounds
	bool parameter_limits();//returns false if any variable  parameter is outside its bounds
	void print(FILE* current_log_file, double* current_correlator=NULL);
	void print_string(FILE* current_log_file, double* current_correlator=NULL);

};

#endif