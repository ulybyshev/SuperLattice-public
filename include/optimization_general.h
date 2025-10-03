#ifndef   __SUPER_OPT_GEN
#define   __SUPER_OPT_GEN
#include <stdlib.h>
#include <math.h>
#include <stdio.h>
#include "input_output.h"

const int iterations_max=100000;
const double delta_derivative_initial=0.001;
const double step_gradient=0.03;
const double gamma_opt=0.9;
const double derivative_lower_bound=1.0e-7;
const int output_interval=10;

template <typename transformation, typename type_add_parameter1, typename type_add_parameter2>
void gradient_optimization_general(bool flag_min_max, double (*functional) (transformation*, type_add_parameter1**, type_add_parameter2**), transformation* initial_transformation,
	 type_add_parameter1** params_to_transfer1,type_add_parameter2** params_to_transfer2)
//performs optimization for general function 
{
	static int count_calls=0;
	char log_file_name[1024];
	sprintf(log_file_name, "general_optimization_log%d.txt",count_calls);
	FILE* general_log=fopen_my(log_file_name, "w");
	double* derivatives=new double [initial_transformation->number_parameters()];
	double* velocities=new double [initial_transformation->number_parameters()];
	for(int count_derivatives=0;count_derivatives<initial_transformation->number_parameters();count_derivatives++)
	{
		velocities[count_derivatives]=0.0;
	}

	double delta_derivative=delta_derivative_initial;
	double derivative_max=0.0;
	for(int count_iterations=0;count_iterations<iterations_max;count_iterations++)
	{
		double current_value=(*functional) (initial_transformation, params_to_transfer1, params_to_transfer2);
		double current_velocity=0.0;
		for(int count_derivatives=0;count_derivatives<initial_transformation->number_parameters();count_derivatives++)
		{
			current_velocity+=velocities[count_derivatives]*velocities[count_derivatives];
		}
		current_velocity=sqrt(current_velocity);
		if(count_iterations%output_interval==0)
		{
			fprintf(general_log, "\n\nIteration %d current value=%.15le current_velocity %.5le delta_derivative %.5le\n#\t parameter\tderivative\tvelocity\n", 
				count_iterations, current_value, current_velocity, delta_derivative);fflush(general_log);
		}
		//computations of derivatives
		derivative_max=fabs(derivatives[0]);
		for(int count_derivatives=0;count_derivatives<initial_transformation->number_parameters();count_derivatives++)
		{
			initial_transformation->set_parameter(count_derivatives, initial_transformation->get_parameter(count_derivatives)+delta_derivative);
			double shifted_value=(*functional) (initial_transformation, params_to_transfer1, params_to_transfer2);
			initial_transformation->set_parameter(count_derivatives, initial_transformation->get_parameter(count_derivatives)-delta_derivative);
			derivatives[count_derivatives]=(shifted_value-current_value)/delta_derivative;
			if(count_iterations%output_interval==0)
			{
				fprintf(general_log, "%d\t%.15le\t%.15le\t%.15le\n", count_derivatives, initial_transformation->get_parameter(count_derivatives),
					 derivatives[count_derivatives], velocities[count_derivatives]);
			}
			if(derivative_max<fabs(derivatives[count_derivatives]))
				derivative_max=fabs(derivatives[count_derivatives]);
		}
		//update of parameters
		double global_sign=0.0;
		if(flag_min_max)
			global_sign=-1.0;
		else
			global_sign=1.0;
		for(int count_derivatives=0;count_derivatives<initial_transformation->number_parameters();count_derivatives++)
		{
			velocities[count_derivatives]= gamma_opt * velocities[count_derivatives] + global_sign * step_gradient * derivatives [count_derivatives];
		}
		double velocities_min=fabs(velocities[0]);
		for(int count_derivatives=0;count_derivatives<initial_transformation->number_parameters();count_derivatives++)
		{
			initial_transformation->set_parameter(count_derivatives, initial_transformation->get_parameter(count_derivatives)+velocities[count_derivatives]);
			if( fabs(velocities[count_derivatives])<velocities_min )
				velocities_min=fabs(velocities[count_derivatives]);
		}
		delta_derivative=velocities_min*0.5;

		if(derivative_max<derivative_lower_bound)
			break;
	}

	delete [] derivatives;	
	delete [] velocities;
	fclose(general_log);
	count_calls++;
}

unsigned long int factorial(int N);

//returns permutatioin of N numbers 0....N-1 in an array, number_permutation is unique indey of permutation, =0....N!-1
//return value is 1 if everything is OK and 0 otherwise
int permutation(unsigned long int number_permutation, int N_elements, int* array);

#endif