#ifndef   __AN_CONT_CM
#define   __AN_CONT_CM
#include <stdio.h>
#include <math.h>
#include <stdlib.h>
#include "AN_CONT/general_parameters.h"


//model of conductivity as a set of delta functions

class conductivity_model_delta_functions
{
public:
	kernel_table* GK_kernel_ptr;
	int number_parameters=2*N_SP_delta_functions_omega;//maximal possible number of parameters
	int number_varying_parameters=2*N_SP_delta_functions_omega; //even indexes - positions of delta functions, odd - coefficients in fron of them

	//for the updates (to return to old values)
	int index_updated_parameter;
	double stored_parameter_value;
	/////////

	int* indexes_varying_parameters;
	double* min_values;
	double* max_values;
	double*  conductivity_parameters;
	double*  conductivity_initial_parameters;

	conductivity_model_delta_functions();
	
	~conductivity_model_delta_functions();
	
	conductivity_model_delta_functions(const conductivity_model_delta_functions &A);
	conductivity_model_delta_functions& operator = (const conductivity_model_delta_functions &A);
	void corr_from_spectral_func_model(double* current_correlator);
	
	double value(double omega_min, double omega_max);
	double width_proposal(int count_var_par);//some guess about the width of the distribution for the variable parameter with corresponding index

	void update_variable(int index_for_update, unsigned int thread_rnd_seed, double width_proposal);//updates one variable, index=0...number_varying_parameters-1; 
    //thread_rnd_seen is for random number generator, width_proposal - with width of proposal distribution 
	double control_sum_rule();//controls sum rule - dummy function here
	void update_current_correlator(double* current_correlator);

	//restores old varuable from old_parameter_value and index_updated_parameter (if  index_for_update==-1)
	void return_back_variable(int index_for_update=-1);

	bool parameter_limits_local(int count_var_par);//returns false if the corresponding varying  parameter is outside its bounds
	bool parameter_limits();//returns false if any variable  parameter is outside its bounds
	void print(FILE* current_log_file, double* current_correlator=NULL);
	void print_string(FILE* current_log_file, double* current_correlator=NULL);

	void save_for_restart(FILE* file_to_save);
	void restore_from_storage(FILE* file_to_restore);

};


const int N_omega_int_points=600;//for each interval separately
const int N_intervals=9;
class conductivity_model_flat_intervals
{
public:
	int number_parameters=N_intervals;//maximal possible number of parameters
	int number_varying_parameters=N_intervals; //even indexes - positions of delta functions, odd - coefficients in fron of them

	//for the updates (to return to old values)
	int index_updated_parameter;
	double stored_parameter_value;
	/////////

	int* indexes_varying_parameters;
	double* min_values;
	double* max_values;
	double*  conductivity_parameters;
	double*  conductivity_initial_parameters;

	conductivity_model_flat_intervals();
	
	~conductivity_model_flat_intervals();
	
	conductivity_model_flat_intervals(const conductivity_model_flat_intervals &A);
	conductivity_model_flat_intervals& operator = (const conductivity_model_flat_intervals &A);
	void corr_from_spectral_func_model(double* current_correlator);
	
	double value(double omega_min, double omega_max);
	double width_proposal(int count_var_par);//some guess about the width of the distribution for the variable parameter with corresponding index

	void update_variable(int index_for_update, unsigned int thread_rnd_seed, double width_proposal);//updates one variable, index=0...number_varying_parameters-1; 
    //thread_rnd_seen is for random number generator, width_proposal - with width of proposal distribution 
	double control_sum_rule();//controls sum rule - dummy function here
	void update_current_correlator(double* current_correlator);

	//restores old varuable from old_parameter_value and index_updated_parameter (if  index_for_update==-1)
	void return_back_variable(int index_for_update=-1);

	bool parameter_limits_local(int count_var_par);//returns false if the corresponding varying  parameter is outside its bounds
	bool parameter_limits();//returns false if any variable  parameter is outside its bounds
	void print(FILE* current_log_file, double* current_correlator=NULL);
	void print_string(FILE* current_log_file, double* current_correlator=NULL);


	double* limit;//array with N_intervlas+1 elements contaning the norders of intervals
	double** J1;//two-dim arrray (Euclidean time and interval) with integrals
	void compute_J1();//filling the J1 array

	void save_for_restart(FILE* file_to_save);
	void restore_from_storage(FILE* file_to_restore);
};



class conductivity_model_linear_intervals
{
public:
	int number_parameters=N_intervals;//maximal possible number of parameters
	int number_varying_parameters=N_intervals; //even indexes - positions of delta functions, odd - coefficients in fron of them

	//for the updates (to return to old values)
	int index_updated_parameter;
	double stored_parameter_value;
	/////////

	int* indexes_varying_parameters;
	double* min_values;
	double* max_values;
	double*  conductivity_parameters;
	double*  conductivity_initial_parameters;

	conductivity_model_linear_intervals();
	
	~conductivity_model_linear_intervals();
	
	conductivity_model_linear_intervals(const conductivity_model_linear_intervals &A);
	conductivity_model_linear_intervals& operator = (const conductivity_model_linear_intervals &A);
	void corr_from_spectral_func_model(double* current_correlator);
	
	double value(double omega_min, double omega_max);
	double width_proposal(int count_var_par);//some guess about the width of the distribution for the variable parameter with corresponding index

	void update_variable(int index_for_update, unsigned int thread_rnd_seed, double width_proposal);//updates one variable, index=0...number_varying_parameters-1; 
    //thread_rnd_seen is for random number generator, width_proposal - with width of proposal distribution 
	double control_sum_rule();//controls sum rule - dummy function here
	void update_current_correlator(double* current_correlator);
	
	//restores old varuable from old_parameter_value and index_updated_parameter (if  index_for_update==-1)
	void return_back_variable(int index_for_update=-1);

	bool parameter_limits_local(int count_var_par);//returns false if the corresponding varying  parameter is outside its bounds
	bool parameter_limits();//returns false if any variable  parameter is outside its bounds
	void print(FILE* current_log_file, double* current_correlator=NULL);
	void print_string(FILE* current_log_file, double* current_correlator=NULL);


	double* limit;//array with N_intervlas+1 elements contaning the norders of intervals
	double** J1;//two-dim arrray (Euclidean time and interval) with integrals
	double** J2;//two-dim arrray (Euclidean time and interval) with integrals
	void compute_J();//filling the J1 array

	void save_for_restart(FILE* file_to_save);
	void restore_from_storage(FILE* file_to_restore);

};




const int N_intervals_extended=40;
class conductivity_model_linear_intervals_extended
{
public:
	int number_parameters=N_intervals_extended;//maximal possible number of parameters
	int number_varying_parameters=N_intervals_extended; //even indexes - positions of delta functions, odd - coefficients in fron of them

	//for the updates (to return to old values)
	int index_updated_parameter;
	double stored_parameter_value;
	/////////

	int* indexes_varying_parameters;
	double* min_values;
	double* max_values;
	double*  conductivity_parameters;
	double*  conductivity_initial_parameters;

	conductivity_model_linear_intervals_extended();
	
	~conductivity_model_linear_intervals_extended();
	
	conductivity_model_linear_intervals_extended(const conductivity_model_linear_intervals_extended &A);
	conductivity_model_linear_intervals_extended& operator = (const conductivity_model_linear_intervals_extended &A);
	void corr_from_spectral_func_model(double* current_correlator);
	
	double value(double omega_min, double omega_max);
	double width_proposal(int count_var_par);//some guess about the width of the distribution for the variable parameter with corresponding index

	void update_variable(int index_for_update, unsigned int thread_rnd_seed, double width_proposal);//updates one variable, index=0...number_varying_parameters-1; 
    //thread_rnd_seen is for random number generator, width_proposal - with width of proposal distribution 
	double control_sum_rule();//controls sum rule - dummy function here
	void update_current_correlator(double* current_correlator);

	//restores old varuable from old_parameter_value and index_updated_parameter (if  index_for_update==-1)
	void return_back_variable(int index_for_update=-1);

	bool parameter_limits_local(int count_var_par);//returns false if the corresponding varying  parameter is outside its bounds
	bool parameter_limits();//returns false if any variable  parameter is outside its bounds
	void print(FILE* current_log_file, double* current_correlator=NULL);
	void print_string(FILE* current_log_file, double* current_correlator=NULL);


	double* limit;//array with N_intervlas+1 elements contaning the norders of intervals
	double** J1;//two-dim arrray (Euclidean time and interval) with integrals
	double** J2;//two-dim arrray (Euclidean time and interval) with integrals
	void compute_J();//filling the J1 array

	void save_for_restart(FILE* file_to_save);
	void restore_from_storage(FILE* file_to_restore);

};

#endif
