#ifndef   __AN_CONT_CMF
#define   __AN_CONT_CMF
#include <stdio.h>
#include <math.h>
#include <stdlib.h>
#include "AN_CONT/general_parameters.h"

//note: structure does not support fluctuations of the positions of the delta functions
class conductivity_model
{
public:
	int number_parameters=9;//maximal possible number of parameters
	int number_varying_parameters=5;

	int* indexes_varying_parameters;
	double* min_values;
	double* max_values;
	double*  conductivity_parameters;
	double*  conductivity_initial_parameters;

	conductivity_model();
	
	~conductivity_model();
	
	conductivity_model(const conductivity_model &A);
	conductivity_model& operator = (const conductivity_model &A);
	
	double value(double omega);

	bool parameter_limits();//returns false if some parameters are outside their bounds
	void print(FILE* current_log_file, double* current_correlator=NULL);
};

#endif
