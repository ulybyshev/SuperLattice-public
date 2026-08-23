#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <time.h> 
#include <omp.h>
#include "complex.h"
#include "QMC/errors.h"
#include "constants.h"
#include "input_output.h"
#include "AN_CONT/conductivity_models.h"
#include "AN_CONT/conductivity_model_free.h"
#include "AN_CONT/single_particle_spectral.h"

#define SKIP_COMMENT_LINE(file) { while(getc(file)!='\n'); }
#define SKIP_REMAINING_CHARS(file) SKIP_COMMENT_LINE(file)




//parameters file:
/*
(comment line before each parameter value)
extern bool flag_symmetrization;//symmetrization of the spectral function, if symmetrization is made, the kernel should reflect this too
extern bool flag_ignore_zero;//in this case, the value of correlator at zero Euclidean time is simply ignored

extern double beta; //inverse temperature for analytical continuation code
extern int Nt_intervals_full;//final number of Euclidean time points (after symmetrization, etc) to be taken into account 

extern   int model_index;
extern   int N_streams_cond;//number of parallel streams - better to have more streams because action averages are computed over streams only, not over updates. Better have N_Streams_cond=X*N_openmp_threads

extern   double cond_temperature_start;//initial temperature
extern   int N_cond_temperature;//number of temperature values - should be at least 7 (better 10) for all averaging routines to perform smoothly and for meaningful search for the transition to the final regime
									//also, better to have N_tem=X*N_openmp_threads
extern   double cond_temperature_factor;//temperature decreases by this factor ith each step. Should be rather small to have smooth action(temperature) curve (<=2.0)

extern   long int thermalization_length;//length of thermalization in number of full updates (full update - update of all parameters of the model)
extern   long int analysis_interval;//interval in number of updates between outputs
extern   long int tempering_interval;//tempering exchanges each tempering_interval*N_cond_temperature full updates 
extern   long int total_statistics;//full number of updates in each stream

extern   int N_display_omega_points;
extern   double omega_max_display;

extern   double factor_multiplication_current; 

extern int N_SP_delta_functions_omega;//number of delta functions in the model (only taken into ccount if the model is made of delta functions, and for single-particle spectral functions)
extern double omega_int_limit_SP;//numerical limit of frequencies used for initialization of the spectral functions based on delta-functions; also used as a limit for the kernel table
extern bool force_sum_rule - enforce sum rule so that integral over specgtral function is equal to PI*correaltor at zero time (works only for single electron case)

Example of parameter file with formatting (comment line - parameter-....):

flag_symmetrization. //euclidean correlator is symmetrized with respect to beta/2.0 point - thus particle-hole symmetry is assumed and only positive frequencies are taken into account in e.g. single-particle spectral function 
1
flag_ignore_zero //zero time point is sometimes too expeisive to generate (needs separate Wick decomposition)
0
beta
20.0
Nt_intervals_full
256
model_index
10
N_streams_cond
20
cond_temperature_start
0.0001
N_cond_temperature
25
cond_temperature_factor
2.0
thermalization_length
200
analysis_interval
50
tempering_interval
5
total_statistics(total_stat*N_Streams>=4000)
250
int N_display_omega_points
500
omega_max_display
5.0
factor_multiplication_current
1.0
number_of_delta_functions
100
omega_int_limit_SP
10.0
force_sum_rule //only works if flag_syymetrization=true and flag_ignore_zero=false
1
error_tolerance //all points with relative error smaller than this number are neglected (this quantity does not have any effect if it's negative)
0.3
flag_only_positive_conductivity (enforces conductivity to be positive (not applicatble to the single-particle spectral functions)
1


*/

double error_min=0.0;//used for the global rescaling of the error bar;

class spectral_func_values
{
public:
	int number_points;
	double* omega_array;
	double* sigma_values_output;
	double* sigma_variance_output;
	double* sigma_lower_confidence_output;
	double* sigma_upper_confidence_output;

	int N_stat;
	spectral_func_values(int Ndata);
	~spectral_func_values();
	void format(int Ndata);

	void set_omega_values();


	void compute_averages();
	void print(FILE* file_out);
	void print_string(FILE* file_out);
};

	spectral_func_values::spectral_func_values(int Ndata=1)
	{
		N_stat=Ndata;
		number_points=N_display_omega_points;
		omega_array=new double[number_points];

		sigma_values_output=new double[number_points];
		sigma_variance_output=new double[number_points];
		sigma_lower_confidence_output=new double[number_points];
		sigma_upper_confidence_output=new double[number_points];
		for(int count_point=0; count_point<number_points; count_point++)
		{
			sigma_values_output[count_point]=0.0;
			sigma_variance_output[count_point]=0.0;
			sigma_lower_confidence_output[count_point]=0.0;
			sigma_upper_confidence_output[count_point]=0.0;
		}
		set_omega_values();
	}
	void spectral_func_values::format(int Ndata)
	{
		delete[] omega_array;
		delete[] sigma_values_output;
		delete[] sigma_variance_output;
		delete[] sigma_lower_confidence_output;
		delete[] sigma_upper_confidence_output;

		N_stat=Ndata;
		number_points=N_display_omega_points;
		omega_array=new double[number_points];

		sigma_values_output=new double[number_points];
		sigma_variance_output=new double[number_points];
		sigma_lower_confidence_output=new double[number_points];
		sigma_upper_confidence_output=new double[number_points];
		for(int count_point=0; count_point<number_points; count_point++)
		{
			sigma_values_output[count_point]=0.0;
			sigma_variance_output[count_point]=0.0;
			sigma_lower_confidence_output[count_point]=0.0;
			sigma_upper_confidence_output[count_point]=0.0;
		}
		set_omega_values();
	}
	spectral_func_values::~spectral_func_values()
	{
		delete[] omega_array;
		delete[] sigma_values_output;
		delete[] sigma_variance_output;
		delete[] sigma_lower_confidence_output;
		delete[] sigma_upper_confidence_output;

	}
	void spectral_func_values::set_omega_values()
	{
		if(flag_symmetrization)
		{	
			double delta_omega=omega_max_display/(double)(N_display_omega_points);
			for(int count_point=0; count_point<number_points; count_point++)
			{
				omega_array[count_point]=delta_omega*((double)count_point+0.5);
			}		
		}
		else
		{
			double delta_omega=2.0*omega_max_display/(double)(N_display_omega_points);
			for(int count_point=0; count_point<number_points; count_point++)
			{
				omega_array[count_point]=-omega_max_display + delta_omega*((double)count_point+0.5);
			}
		}
	}

	void spectral_func_values::compute_averages()
	{
omp_set_num_threads(_AC_openmp_threads);
#pragma omp parallel
{
 int current_thread=omp_get_thread_num();
 long int block_start=current_thread*(number_points/_AC_openmp_threads);
 long int block_end= (current_thread!=_AC_openmp_threads-1) ? (current_thread+1)*(number_points/_AC_openmp_threads) : number_points;
		for(int count_point=block_start; count_point<block_end; count_point++)
		{
			sigma_values_output[count_point]/=(double)N_stat;
			sigma_variance_output[count_point]/=(double)N_stat;
			sigma_variance_output[count_point]=sqrt((sigma_variance_output[count_point] - sigma_values_output[count_point]*sigma_values_output[count_point] )/(double)N_stat);
			sigma_lower_confidence_output[count_point]=sigma_values_output[count_point] - sigma_variance_output[count_point];
			sigma_upper_confidence_output[count_point]=sigma_values_output[count_point] + sigma_variance_output[count_point];
		}
}
	}
	void spectral_func_values::print(FILE* file_out)
	{
		fprintf(file_out, "\n#omega\tcond_average\tcond_variance\tcond_95_interval_lower\tcond_95_interval_upper\n");fflush(file_out);
		for(int count_point=0; count_point<number_points; count_point++)
		{
			fprintf(file_out, "%.15le\t%.15le\t%.15le\t%.15le\t%.15le\n", omega_array[count_point], 
			      sigma_values_output[count_point], sigma_variance_output[count_point], 
				sigma_lower_confidence_output[count_point], sigma_upper_confidence_output[count_point]);
			fflush(file_out);
		}
	}
	void spectral_func_values::print_string(FILE* file_out)
	{
		for(int count_point=0; count_point<number_points; count_point++)
		{
			fprintf(file_out, "%.15le\t", sigma_values_output[count_point]);
			fflush(file_out);
		}
	}



	void print_spectral_func_average(FILE* file_out, spectral_func_values* temperature_spectral_functions, observ_data* actions_data, double* temperatures, int starting_temperature_index, int N_temperatures )
	{
		fprintf(file_out, "\n#omega\tcond_average\tcond_variance\tcond_95_interval_lower\tcond_95_interval_upper\n");fflush(file_out);
		for(int count_point=0; count_point<temperature_spectral_functions[0].number_points; count_point++)
		{
			double sigma_value_average=0.0, sigma_variance_average=0.0, sigma_lower_conf_average=0.0, sigma_upper_conf_average=0.0;
			for(int count_temperature=starting_temperature_index; count_temperature<N_temperatures-1; count_temperature++)
			{
				sigma_value_average+=(actions_data[count_temperature].average.re-actions_data[count_temperature+1].average.re)*temperature_spectral_functions[count_temperature].sigma_values_output[count_point];
				sigma_variance_average+=pow((actions_data[count_temperature].average.re-actions_data[count_temperature+1].average.re)*temperature_spectral_functions[count_temperature].sigma_variance_output[count_point],2.0);
			}
			sigma_value_average/=(actions_data[starting_temperature_index].average.re-actions_data[N_temperatures-1].average.re);
			sigma_variance_average=sqrt(sigma_variance_average)/(actions_data[starting_temperature_index].average.re-actions_data[N_temperatures-1].average.re);
			sigma_lower_conf_average=sigma_value_average-sigma_variance_average;
			sigma_upper_conf_average=sigma_value_average+sigma_variance_average;

				fprintf(file_out, "%.15le\t%.15le\t%.15le\t%.15le\t%.15le\n", temperature_spectral_functions[0].omega_array[count_point], 
					sigma_value_average, sigma_variance_average, 
					sigma_lower_conf_average, sigma_upper_conf_average);
				fflush(file_out);
		}
	}



	template <class spectral_func_model_to_add_data>
	void add_data(spectral_func_model_to_add_data* cond, int data_index, spectral_func_values* pVal)
	{
		double delta_omega=0.0;
		if(flag_symmetrization)
		{	
			delta_omega=omega_max_display/(double)(N_display_omega_points);
		}
		else
		{
			 delta_omega=2.0*omega_max_display/(double)(N_display_omega_points);
		}
		{
			for(int count_point=0; count_point<pVal->number_points; count_point++)
			{
				double value_to_add=cond->value(pVal->omega_array[count_point]-0.5*delta_omega,pVal->omega_array[count_point]+0.5*delta_omega);
				pVal->sigma_values_output[count_point]+=value_to_add;
				pVal->sigma_variance_output[count_point]+=value_to_add*value_to_add;
			}
		}
	}



template<class spectral_func_model_for_action>
double deviation_action(double* current_correlator, double* error_correlator,spectral_func_model_for_action* conductivity)
{
	double* current_correlator_reconstructed=new double[Nt_intervals_half];
	double delta_current=0.0;
	conductivity->corr_from_spectral_func_model(current_correlator_reconstructed);
	for(int count_j=0; count_j<Nt_intervals_half; count_j++)
    {
			if(force_sum_rule && !flag_ignore_zero && count_j==0)//in case of covariance matrix, the zero eigenvalue is automatically zero
				continue;
       		delta_current+=(current_correlator_reconstructed[count_j]-current_correlator[count_j])*(current_correlator_reconstructed[count_j]-current_correlator[count_j])/(error_correlator[count_j]*error_correlator[count_j]);
    }
    delete[] current_correlator_reconstructed;
    return delta_current;	
}

//for faster evalueation
double deviation_action(double* current_correlator, double* error_correlator,double* current_correlator_reconstructed)
{
	double delta_current=0.0;
	for(int count_j=0; count_j<Nt_intervals_half; count_j++)
    {
			if(force_sum_rule && !flag_ignore_zero && count_j==0)
				continue;
       		delta_current+=(current_correlator_reconstructed[count_j]-current_correlator[count_j])*(current_correlator_reconstructed[count_j]-current_correlator[count_j])/(error_correlator[count_j]*error_correlator[count_j]);
    }
    return delta_current;	
}


template<class spectral_func_model>
void spectral_func_model_from_correlator(double* current_correlator,double* error_correlator, FILE* current_log_file, char* log_dir)
{
	fprintf(current_log_file, "Start of MC with parallel tempering\n");fflush(current_log_file);
	double ** action_current=new double*[N_streams_cond];
	spectral_func_model** cond_current=new spectral_func_model*[N_streams_cond];
	double ** acceptance_count_normal=new double*[N_streams_cond];
	double ** acceptance_count_exchange=new double*[N_streams_cond];


	//for running averages of reconstructed Euclidean correlator;
	double** current_correlator_reconstructed =new double*[N_cond_temperature];
	for(int count_temperature=0; count_temperature<N_cond_temperature; count_temperature++)
	{
		current_correlator_reconstructed[count_temperature]=new double[Nt_intervals_half];
		for(int count_j=0; count_j<Nt_intervals_half; count_j++)
    	{
			current_correlator_reconstructed[count_temperature][count_j]=0.0;
		}
	}


	//for final averages of reconstructed Euclidean correlator;
	double** current_correlator_reconstructed_full =new double*[N_cond_temperature];
	for(int count_temperature=0; count_temperature<N_cond_temperature; count_temperature++)
	{
		current_correlator_reconstructed_full[count_temperature]=new double[Nt_intervals_half];
		for(int count_j=0; count_j<Nt_intervals_half; count_j++)
    	{
			current_correlator_reconstructed_full[count_temperature][count_j]=0.0;
		}
	}


	double* temperatures=new double[N_cond_temperature];

	for(int count_stream=0; count_stream<N_streams_cond; count_stream++)
	{
	    cond_current[count_stream]=new spectral_func_model[N_cond_temperature];
	    action_current[count_stream]=new double[N_cond_temperature];
	    acceptance_count_normal[count_stream]=new double[N_cond_temperature];
	    acceptance_count_exchange[count_stream]=new double[N_cond_temperature];
	}

	if(_an_cont_flag_checkpoint)
	{
			FILE* file_checkpoint=fopen(_an_cont_checkpoint_file, "r");
			if(file_checkpoint!=NULL)
			{
				fprintf(current_log_file, "Input from checkpoint\n");fflush(current_log_file);
				for(int count_stream=0; count_stream<N_streams_cond; count_stream++)
	    		{
				for(int count_temperature=0; count_temperature<N_cond_temperature; count_temperature++)//normal updates
				{
					cond_current[count_stream][count_temperature].restore_from_storage(file_checkpoint);
				}
				}
				fclose(file_checkpoint);
			}
			else
			{
				fprintf(current_log_file, "checkpoint not found: fallback to usual initialization\n");fflush(current_log_file);

			}
	}


	for(int count_stream=0; count_stream<N_streams_cond; count_stream++)
	{
	    for(int count_temperature=0; count_temperature<N_cond_temperature; count_temperature++)
	    {
		action_current[count_stream][count_temperature]=deviation_action<spectral_func_model>(current_correlator,error_correlator, &(cond_current[count_stream][count_temperature]));
		acceptance_count_normal[count_stream][count_temperature]=0.0;
		acceptance_count_exchange[count_stream][count_temperature]=0.0;
	    }
	}

	temperatures[0]=cond_temperature_start;
	for(int count_temperature=1; count_temperature<N_cond_temperature; count_temperature++)
	{
		temperatures[count_temperature]=temperatures[count_temperature-1]/cond_temperature_factor;
	}
	
	
	double** width=new double*[N_cond_temperature];
	for(int count_temperature=0; count_temperature<N_cond_temperature; count_temperature++)
	{
		width[count_temperature]=new double[cond_current[0][count_temperature].number_varying_parameters];
	}
	for(int count_temperature=0; count_temperature<N_cond_temperature; count_temperature++)
	{
	    for(int count_v=0; count_v<cond_current[0][count_temperature].number_varying_parameters; count_v++)
	    {
		    width[count_temperature][count_v]=cond_current[0][count_temperature].width_proposal(count_v)/mc_proposal_factor;
	    }
	}
	
	

	spectral_func_values* storage_cond_values=new spectral_func_values[N_cond_temperature];
	for(int count_temperature=0; count_temperature<N_cond_temperature; count_temperature++)
	{
		storage_cond_values[count_temperature].format(N_streams_cond*total_statistics);
	}

	observ_data* full_action_averages=new observ_data[N_cond_temperature];
	for(int count_temperature=0; count_temperature<N_cond_temperature; count_temperature++)
	{
		full_action_averages[count_temperature].format(N_streams_cond*total_statistics);
	}
	
	fprintf(current_log_file, "Memory structures allocated\n");fflush(current_log_file);
	fprintf(current_log_file, "Start of MC process for conductivity model\nStart configurtation in stream 0 at highest T:\n");
	cond_current[0][0].print(current_log_file, current_correlator);

	
	char filename_actions[1000];
 	sprintf(filename_actions, "%s/actions_history.txt",log_dir);
 	FILE* file_out_actions=fopen(filename_actions, "w");
	fprintf(file_out_actions, "#update\t");

	char filename_acceptances[1000];
 	sprintf(filename_acceptances, "%s/acceptances_history.txt",log_dir);
 	FILE* file_out_acceptances=fopen(filename_acceptances, "w");
	fprintf(file_out_acceptances, "#update\t");

	FILE** file_out_cond_parameters=new FILE*[N_cond_temperature];
	FILE** file_out_conductivities=new FILE*[N_cond_temperature];
	for(int count_temperature=0; count_temperature<N_cond_temperature; count_temperature++)
	{
	    fprintf(file_out_actions, "#T=%.10le\t", temperatures[count_temperature]);
	    fprintf(file_out_acceptances, "#T=%.10le\t", temperatures[count_temperature]);

		if(flag_detailed_output)
		{ 
			char filename[1000];
 	        sprintf(filename, "%s/spectral_function_parameters_history_T%d.txt",log_dir, count_temperature);
 			file_out_cond_parameters[count_temperature]=fopen(filename, "w");
			fprintf(file_out_cond_parameters[count_temperature], "#T=%.15le\n", temperatures[count_temperature]);fflush(file_out_cond_parameters[count_temperature]);
	    }

		if(flag_detailed_output)
	    { 
			char filename[1000];
 	        sprintf(filename, "%s/spectral_function_history_T%d.txt",log_dir, count_temperature);
 			file_out_conductivities[count_temperature]=fopen(filename, "w");
			fprintf(file_out_conductivities[count_temperature], "#T=%.15le\n", temperatures[count_temperature]);fflush(file_out_conductivities[count_temperature]);
	    }
	}
	fprintf(file_out_actions, "\n");
	fprintf(file_out_acceptances, "For each T: acceptance_rat_notmal_updates accpetance_rate_T_exchanges\n");


	unsigned int thread_seed[_AC_openmp_threads];
	for(int count_thread=0; count_thread<_AC_openmp_threads; count_thread++)
	{
	    thread_seed[count_thread]=global_seed+943*count_thread;
    }


	for(unsigned long int count_update=0; count_update<thermalization_length+total_statistics; count_update++)
	{
omp_set_num_threads(_AC_openmp_threads);
#pragma omp parallel
{
 int current_thread=omp_get_thread_num();
 long int block_stream_start=current_thread*(N_streams_cond/_AC_openmp_threads);
 long int block_stream_end= (current_thread!=_AC_openmp_threads-1) ? (current_thread+1)*(N_streams_cond/_AC_openmp_threads) : N_streams_cond;
   

	    for(int count_stream=block_stream_start; count_stream<block_stream_end; count_stream++)
	    {

		for(int count_temperature=0; count_temperature<N_cond_temperature; count_temperature++)//normal updates
		{
			spectral_func_model cond_proposed=cond_current[count_stream][count_temperature];
			double* current_correlator_proposed=new double[Nt_intervals_half];
			double* current_correlator_archive=new double[Nt_intervals_half];
			cond_proposed.corr_from_spectral_func_model(current_correlator_proposed);
 			//proposal distribution
 			for(int count_v=0; count_v<cond_current[count_stream][count_temperature].number_varying_parameters; count_v++)
 			{
				cond_proposed.update_variable(count_v, thread_seed[current_thread], width[count_temperature][count_v]);
				
				if(cond_proposed.parameter_limits_local(count_v))
 			    {
					for(int count_euclidean_time=0; count_euclidean_time<Nt_intervals_half; count_euclidean_time++)
							current_correlator_archive[ count_euclidean_time]=current_correlator_proposed[ count_euclidean_time];

					cond_proposed.update_current_correlator( current_correlator_proposed);
					
 					double action_proposed=deviation_action(current_correlator, error_correlator,   current_correlator_proposed );
 					{
 						double lambda=((double)rand_r(&(thread_seed[current_thread]))+1.0)/((double)RAND_MAX+1.0);
 						if(exp(-(action_proposed-action_current[count_stream][count_temperature])/temperatures[count_temperature])>lambda)
 						{
 							action_current[count_stream][count_temperature]=action_proposed;
 							acceptance_count_normal[count_stream][count_temperature]+=1.0;
							for(int count_euclidean_time=0; count_euclidean_time<Nt_intervals_half; count_euclidean_time++)
								current_correlator_archive[ count_euclidean_time]=current_correlator_proposed[ count_euclidean_time];
 						}
						else
						{
							cond_proposed.return_back_variable(count_v);		
							for(int count_euclidean_time=0; count_euclidean_time<Nt_intervals_half; count_euclidean_time++)
								current_correlator_proposed[ count_euclidean_time]=current_correlator_archive[ count_euclidean_time];
						}
 					}	
 			    }
				else
				{
					cond_proposed.return_back_variable(count_v);
				}
 			}
			cond_current[count_stream][count_temperature]=cond_proposed;
			delete[] current_correlator_proposed;
			delete[] current_correlator_archive;
		}

		if(tempering_interval>=0)
		{
    		for(int count_temperature=0; count_temperature<N_cond_temperature-1; count_temperature++)//parallel tempering exchanges
		{
		    if(count_update%(tempering_interval*(N_cond_temperature-1))==tempering_interval*count_temperature)
		    {
 			//proposal distribution
			double ksi=((double)rand_r(&(thread_seed[current_thread]))+1.0)/((double)RAND_MAX+1.0);
			double factor_accept=exp((1.0/temperatures[count_temperature+1] - 1.0/temperatures[count_temperature])* 
							(action_current[count_stream][count_temperature+1] -action_current[count_stream][count_temperature]  ));
    
 			//accept-reject
			if(ksi<factor_accept)
			{
	     			spectral_func_model cond_buffer=cond_current[count_stream][count_temperature];
    				cond_current[count_stream][count_temperature]=cond_current[count_stream][count_temperature+1];
				cond_current[count_stream][count_temperature+1]=cond_buffer;

				double action_buffer=action_current[count_stream][count_temperature];
				action_current[count_stream][count_temperature]=action_current[count_stream][count_temperature+1];
				action_current[count_stream][count_temperature+1]=action_buffer;
 				acceptance_count_exchange[count_stream][count_temperature]+=1.0; 
			}
		    }
		}
		}

		//saving current values of action for future temperature averages
		if(count_update>=thermalization_length)
			for(int count_temperature=0; count_temperature<N_cond_temperature; count_temperature++)
			{
				full_action_averages[count_temperature].data[count_stream*total_statistics+count_update-thermalization_length]=action_current[count_stream][count_temperature];
			}
		/////////////


	    }
}

	    if(count_update%10==0)
		{fprintf(current_log_file, "\n\n\n------------N_update=%ld----------\n",count_update);fflush(current_log_file);}

		if(force_sum_rule)
		{
			fprintf(current_log_file, "sum_rule_control=%.15le\n", cond_current[0][0].control_sum_rule());
		}


	    double* action_averages_current=new double[N_cond_temperature];
	    spectral_func_values* storage_cond_values_current=new spectral_func_values[N_cond_temperature];


omp_set_num_threads(_AC_openmp_threads);
#pragma omp parallel
{
 int current_thread=omp_get_thread_num();
 long int block_temp_start=current_thread*(N_cond_temperature/_AC_openmp_threads);
 long int block_temp_end= (current_thread!=_AC_openmp_threads-1) ? (current_thread+1)*(N_cond_temperature/_AC_openmp_threads) : N_cond_temperature;
	    for(int count_temperature=block_temp_start; count_temperature<block_temp_end; count_temperature++)
	    {
			storage_cond_values_current[count_temperature].format(N_streams_cond);
		action_averages_current[count_temperature]=action_current[0][count_temperature];
		for(int count_stream=1; count_stream<N_streams_cond; count_stream++)
		{
		    action_averages_current[count_temperature]+=action_current[count_stream][count_temperature];
		}
		action_averages_current[count_temperature]/=(double)N_streams_cond;

		for(int count_stream=0; count_stream<N_streams_cond; count_stream++)
		{
		    add_data<spectral_func_model>(&(cond_current[count_stream][count_temperature]),count_stream, &(storage_cond_values_current[count_temperature]));
		}

	    }
}


	//saving information about average euclidean correlators obtained from the spectral functions
	{
	omp_set_num_threads(_AC_openmp_threads);
	#pragma omp parallel
	{
 	int current_thread=omp_get_thread_num();
 	long int block_temp_start=current_thread*(N_cond_temperature/_AC_openmp_threads);
 	long int block_temp_end= (current_thread!=_AC_openmp_threads-1) ? (current_thread+1)*(N_cond_temperature/_AC_openmp_threads) : N_cond_temperature;
	    for(int count_temperature=block_temp_start; count_temperature<block_temp_end; count_temperature++)
		for(int count_stream=0; count_stream<N_streams_cond; count_stream++)
		{
			double* current_correlator_reconstructed_local=new double[Nt_intervals_half];
			cond_current[count_stream][count_temperature].corr_from_spectral_func_model(current_correlator_reconstructed_local);

			for(int t_index=0; t_index<Nt_intervals_half; t_index++)
			{
				current_correlator_reconstructed[count_temperature][t_index]+=current_correlator_reconstructed_local[t_index];
				if(count_update>=thermalization_length)
				{
					current_correlator_reconstructed_full[count_temperature][t_index]+=current_correlator_reconstructed_local[t_index];
				}
			}
			 delete[] current_correlator_reconstructed_local;
		}
	}
	}



	if(count_update!=0 && count_update%analysis_interval==0)
	{
		//creating a checkpoint to start simulation from 
		{
			char file_checkpoint_name[1000];
 			sprintf(file_checkpoint_name, "%s/checkpoint.txt",log_dir);
			FILE* file_checkpoint=fopen(file_checkpoint_name, "w");
			for(int count_stream=0; count_stream<N_streams_cond; count_stream++)
	    	{
			for(int count_temperature=0; count_temperature<N_cond_temperature; count_temperature++)//normal updates
			{
				cond_current[count_stream][count_temperature].save_for_restart(file_checkpoint);
			}
			}
			fclose(file_checkpoint);
		}
	


		//this is output of actions to keep track of thermalization
	    fprintf(file_out_actions, "%ld\t", count_update);
	    for(int count_temperature=0; count_temperature<N_cond_temperature; count_temperature++)
	    {
		fprintf(file_out_actions, "%.15le\t",  action_averages_current[count_temperature]);
	    }
	    fprintf(file_out_actions, "\n");
	    fflush(file_out_actions);


		//this is output of actions in one file to plot the temperature dependence
		{
			char filename_actions_current[1000];
			sprintf(filename_actions_current, "%s/actions_running_averages.txt",log_dir);
			FILE* file_out_actions_current=fopen(filename_actions_current, "w");
			fprintf(file_out_actions_current, "#index_temperature\ttemperature\taverage_action\n");			
			for(int count_temperature=0; count_temperature<N_cond_temperature; count_temperature++)
	    	{
				fprintf(file_out_actions_current, "%d\t%.15le\t%.15le\n", count_temperature, temperatures[count_temperature], action_averages_current[count_temperature]);
	   	 	}
			fclose(file_out_actions_current);
		}

		//output of average euclidean correlators for each temperature
		{
			char filename_correlators_current[1000];
			sprintf(filename_correlators_current, "%s/correlators_running_averages.txt",log_dir);
			FILE* file_out_correlators_current=fopen(filename_correlators_current, "w");
			fprintf(file_out_correlators_current, "#Euclidean time index\tEuclidean time real\tcorrelator_initial\tcorrelator_initial_error\tcorrelaotrsT1...\n");
			for(int t_index=0; t_index<Nt_intervals_half; t_index++)
			{
				double correlator_initial=0.0;
				if(_an_use_full_covariance)
					correlator_initial= global_cov_matrix.inverse_correlator_convertion(current_correlator, t_index);
				else
					correlator_initial= current_correlator[t_index];

				
				fprintf(file_out_correlators_current, "%d\t%.15le\t%.15le\t%.15le\t", t_index,  euclidean_time(t_index), correlator_initial, error_correlator[t_index]*error_min);
				for(int count_temperature=0; count_temperature<N_cond_temperature; count_temperature++)
	    		{
					double correlator_initial=0.0;
					if(_an_use_full_covariance)
						correlator_initial= global_cov_matrix.inverse_correlator_convertion(current_correlator_reconstructed[count_temperature],t_index);
					else
						correlator_initial= current_correlator_reconstructed[count_temperature][t_index];
 
					fprintf(file_out_correlators_current, "%.15le\t", correlator_initial/(double)analysis_interval/(double)N_streams_cond);
					
				}
				fprintf(file_out_correlators_current, "\n");fflush(file_out_correlators_current);
			}
			for(int t_index=0; t_index<Nt_intervals_half; t_index++)
			for(int count_temperature=0; count_temperature<N_cond_temperature; count_temperature++)
				current_correlator_reconstructed[count_temperature][t_index]=0.0;
			fclose(file_out_correlators_current);
		}




		if(flag_detailed_output)
		{//output of current conductivity model parameters for 0th stream
	    	for(int count_temperature=0; count_temperature<N_cond_temperature; count_temperature++)
	    	{
				fprintf(file_out_cond_parameters[count_temperature], "%ld\t\t", count_update);
				cond_current[0][count_temperature].print_string( file_out_cond_parameters[count_temperature], current_correlator);
				fprintf(file_out_cond_parameters[count_temperature], "\n");
				fflush(file_out_cond_parameters[count_temperature]);
	    	}
		
			//output of current conductivity spectral function averaged only over streams for current  update (very low statistics)
	    	for(int count_temperature=0; count_temperature<N_cond_temperature; count_temperature++)
	    	{
				storage_cond_values_current[count_temperature].compute_averages();
				fprintf(file_out_conductivities[count_temperature], "%ld\t\t", count_update);
				storage_cond_values_current[count_temperature].print_string( file_out_conductivities[count_temperature]);
				fprintf(file_out_conductivities[count_temperature], "\n");
				fflush(file_out_conductivities[count_temperature]);
	    	}
		}

	   	if( _an_cont_verbose)
		{
			fprintf(current_log_file, "\nproposal distribution width (one line-Temperature):\n");
	    	for(int count_temperature=-1; count_temperature<N_cond_temperature; count_temperature++)
	    	{
			for(int count_v=0; count_v<(count_temperature>=0 ? cond_current[0][count_temperature].number_varying_parameters : cond_current[0][0].number_varying_parameters) ; count_v++)
 			{
				if(count_temperature==-1)
			    	fprintf(current_log_file, "par%d\t", count_v);
				else
			    	fprintf(current_log_file, "%.15le\t",width[count_temperature][count_v]);
			}
			fprintf(current_log_file, "\n");
    		fflush(current_log_file);
		}
	    }
	}



	    if(count_update>=thermalization_length)//adding to the set of final values for conductivity profile
	    {

omp_set_num_threads(_AC_openmp_threads);
#pragma omp parallel
{
 int current_thread=omp_get_thread_num();
 long int block_temp_start=current_thread*(N_cond_temperature/_AC_openmp_threads);
 long int block_temp_end= (current_thread!=_AC_openmp_threads-1) ? (current_thread+1)*(N_cond_temperature/_AC_openmp_threads) : N_cond_temperature;
		for(int count_temperature=block_temp_start; count_temperature<block_temp_end; count_temperature++)
		{
		    for(int count_stream=0; count_stream<N_streams_cond; count_stream++)
		    {
			add_data<spectral_func_model>(&(cond_current[count_stream][count_temperature]), (count_update-thermalization_length)*N_streams_cond+count_stream, &(storage_cond_values[count_temperature]));
		    }
		}		
}
	    }

	    if(count_update!=0 && count_update%analysis_interval==0)
	    {
		fprintf(file_out_acceptances, "%ld\t", count_update);
	        for(int count_temperature=0; count_temperature<N_cond_temperature; count_temperature++)
	        {
			double acceptance_count_normal_fin=0,acceptance_count_exchange_fin=0; 
			for(int count_stream=0; count_stream<N_streams_cond; count_stream++)
			{
			    acceptance_count_normal_fin+=acceptance_count_normal[count_stream][count_temperature];
			    acceptance_count_exchange_fin+=acceptance_count_exchange[count_stream][count_temperature];
			}
			acceptance_count_normal_fin/=(double)(N_streams_cond*analysis_interval*cond_current[0][count_temperature].number_varying_parameters);
			acceptance_count_exchange_fin/=(double)(N_streams_cond*analysis_interval)/(double)(tempering_interval*(N_cond_temperature-1));

			fprintf(file_out_acceptances, "%.5le %.5le\t\t", acceptance_count_normal_fin, acceptance_count_exchange_fin);

			if(count_update<thermalization_length)//updating acceptance only if we are still in thermalization phase
			{

			    //width of the distribution update basing on the current values of the fields
			    if(count_update/analysis_interval<=3)
			    {
				for(int count_temperature=0; count_temperature<N_cond_temperature; count_temperature++)
				{
				    for(int count_v=0; count_v<cond_current[0][count_temperature].number_varying_parameters; count_v++)
				    {
					width[count_temperature][count_v]=0.0;
				        for(int count_stream=0; count_stream<N_streams_cond; count_stream++)
					{
					    width[count_temperature][count_v]+=cond_current[count_stream][count_temperature].width_proposal(count_v)/mc_proposal_factor;
					}
					width[count_temperature][count_v]/=(double)N_streams_cond;
				    }
				}
			    }

			    if(acceptance_count_normal_fin<minimum_acceptance_rate)
			    {
				for(int count_v=0; count_v<cond_current[0][count_temperature].number_varying_parameters; count_v++)
 				{
					width[count_temperature][count_v]/=1.5;
				}
				fprintf(current_log_file, "width for temperature %d reduced\n", count_temperature);
			    }
			    else if(acceptance_count_normal_fin>maximum_acceptance_rate)
			    {
				for(int count_v=0; count_v<cond_current[0][count_temperature].number_varying_parameters; count_v++)
 				{
					width[count_temperature][count_v]*=1.5;
				}
				fprintf(current_log_file, "width for temperature %d increased\n", count_temperature);
			    }
			}
			for(int count_stream=0; count_stream<N_streams_cond; count_stream++)
			{
			    acceptance_count_normal[count_stream][count_temperature]=0.0;
			    acceptance_count_exchange[count_stream][count_temperature]=0.0;
			}
			
		}
		fflush(file_out_acceptances);
		fprintf(file_out_acceptances, "\n");
	    }

	    delete[] action_averages_current;
	    delete[] storage_cond_values_current;

	}


 	if(log_dir!=NULL)
 	{
		for(int count_temperature=0; count_temperature<N_cond_temperature; count_temperature++)
		{
		    		storage_cond_values[count_temperature].compute_averages();
					full_action_averages[count_temperature].error_average_calc();
		}
			
			if( _an_cont_verbose)
	        for(int count_temperature=0; count_temperature<N_cond_temperature; count_temperature++)
	        {
 		    	char filename[1000];
 		    	sprintf(filename, "%s/analytical_cont_spectral_func_T%d.txt",log_dir, count_temperature);
 		    	FILE* file_out=fopen(filename, "w");
		    	fprintf(file_out, "#T=%.15le\n", temperatures[count_temperature]);fflush(file_out);
 		    	storage_cond_values[count_temperature].print(file_out);
 		    	fclose(file_out);
			}

		//output of final average actions
		{
			char filename[1000];
 		    sprintf(filename, "%s/final_actions.txt",log_dir);
 		    FILE* file_out=fopen(filename, "w");
			 fprintf(file_out, "#index_temperature\ttemperature\taverage_action\taverage_action_error\tlog_average_action\terror_log_average_action\n");			
			 for(int count_temperature=0; count_temperature<N_cond_temperature; count_temperature++)
			 {
				 fprintf(file_out, "%d\t%.15le\t%.15le\t%.15le\t%.15le\t%.15le\n", count_temperature, temperatures[count_temperature],
						 full_action_averages[count_temperature].average.re, full_action_averages[count_temperature].error.re,  
						 log(full_action_averages[count_temperature].average.re), full_action_averages[count_temperature].error.re/full_action_averages[count_temperature].average.re);
			}
			 fclose(file_out);
		}

		int peak_index=-10;//for the peak of the second derivative
		//output of the second derivative of ln action to detect the transition to the "ordered" state
		{
			char filename[1000];
 		    sprintf(filename, "%s/final_actions_2nd_derivative.txt",log_dir);
 		    FILE* file_out=fopen(filename, "w");
			 fprintf(file_out, "#index_temperature\tsecond derivative\tsecond_derivative_error\n");	
			 //for the detection of the peak
			 double* second_derivative_history=new double[N_cond_temperature-2];		
			 for(int count_temperature=1; count_temperature<N_cond_temperature-1; count_temperature++)
			 {
				double second_derivative=log(full_action_averages[count_temperature+1].average.re) - 2.0*log(full_action_averages[count_temperature].average.re) +log(full_action_averages[count_temperature-1].average.re);
				double second_derivative_error=sqrt( pow( full_action_averages[count_temperature+1].error.re/full_action_averages[count_temperature+1].average.re,2.0) +  
													pow(  2.0*full_action_averages[count_temperature].error.re/full_action_averages[count_temperature].average.re,2.0) +
													pow( full_action_averages[count_temperature-1].error.re/full_action_averages[count_temperature-1].average.re,2.0));
				fprintf(file_out, "%d\t%.15le\t%.15le\n", count_temperature, second_derivative, second_derivative_error);
				second_derivative_history[count_temperature-1]=second_derivative;
			}
			 fclose(file_out);

			//detection of the last peak at lower temperatures
			//
			
			if(N_cond_temperature>=6)
			{
				double* second_derivative_peak=new double[N_cond_temperature-4];	
				for(int count_temperature=2; count_temperature<=N_cond_temperature-3; count_temperature++)
				{
					second_derivative_peak[count_temperature-2]=second_derivative_history[count_temperature-2] + second_derivative_history[count_temperature-1] + second_derivative_history[count_temperature];
				}	
				double second_derivative_peak_max=second_derivative_peak[0];
				for(int count_temperature=2; count_temperature<=N_cond_temperature-3; count_temperature++)
				{
					if(second_derivative_peak[count_temperature-2] >second_derivative_peak_max)
					{
						peak_index=count_temperature;
						second_derivative_peak_max=second_derivative_peak[count_temperature-2];
					}
				}
				delete[]second_derivative_peak;
				if(peak_index>0)
				{
					fprintf(current_log_file, "Successfully detected transition at count_temperature=%d\t with peak 2nd derivative=%.15le\n", peak_index, second_derivative_peak_max);fflush(current_log_file);
				}
			}
			 delete[] second_derivative_history;
		}




		int sigma1_threshold=-10;//threshold for temperture when all points for reconstructed correlator are  within 1 sigma errorbar
		int sigma3_threshold=-10;//threshold for temperture when all points for reconstructed correlator are  within 3 sigma errorbar
		int sigma5_threshold=-10;//threshold for temperture when all points for reconstructed correlator are  within 5 sigma errorbar
		{

			//output of average euclidean correlators for each temperature
			{
				char filename_correlators_current[1000];
				sprintf(filename_correlators_current, "%s/correlators_final_averages.txt",log_dir);
				FILE* file_out_correlators_current=fopen(filename_correlators_current, "w");
				fprintf(file_out_correlators_current, "#Euclidean time index\tEuclidean time real\tcorrelator_initial\tcorrelator_initial_error\tcorrelaotrsT1...\n");
				for(int t_index=0; t_index<Nt_intervals_half; t_index++)
				{
					double correlator_initial=0.0;
					if(_an_use_full_covariance)
						correlator_initial= global_cov_matrix.inverse_correlator_convertion( current_correlator,t_index);
					else
						correlator_initial= current_correlator[t_index];

					fprintf(file_out_correlators_current, "%d\t%.15le\t%.15le\t%.15le\t", t_index,  euclidean_time(t_index), correlator_initial, error_correlator[t_index]*error_min);
					for(int count_temperature=0; count_temperature<N_cond_temperature; count_temperature++)
	    			{
						double correlator_initial=0.0;
						if(_an_use_full_covariance)
							correlator_initial= global_cov_matrix.inverse_correlator_convertion(current_correlator_reconstructed_full[count_temperature],t_index);
						else
							correlator_initial= current_correlator_reconstructed_full[count_temperature][t_index];

						correlator_initial*=1.0/(double)total_statistics/(double)N_streams_cond;
						fprintf(file_out_correlators_current, "%.15le\t", correlator_initial);
						
					}
					fprintf(file_out_correlators_current, "\n");fflush(file_out_correlators_current);
				}
				fclose(file_out_correlators_current);

				for(int t_index=0; t_index<Nt_intervals_half; t_index++)
				for(int count_temperature=0; count_temperature<N_cond_temperature; count_temperature++)
					current_correlator_reconstructed_full[count_temperature][t_index]*=1.0/(double)total_statistics/(double)N_streams_cond;
			}

			for(int count_temperature=0; count_temperature<N_cond_temperature; count_temperature++)
	    	{
				int count_sigma1=0;
				int count_sigma3=0;
				int count_sigma5=0;
				for(int t_index=0; t_index<Nt_intervals_half; t_index++)
				{
					if(force_sum_rule && t_index==0 && model_index==10)
					{
						count_sigma1++;count_sigma3++;count_sigma5++; continue;
					}
					if( fabs(current_correlator_reconstructed_full[count_temperature][t_index] - current_correlator[t_index])< error_correlator[t_index]*error_min)
					{
						count_sigma1++;count_sigma3++; count_sigma5++;
					}
					else if ( fabs(current_correlator_reconstructed_full[count_temperature][t_index] - current_correlator[t_index])< 3.0* error_correlator[t_index]*error_min)
					{
						count_sigma3++; count_sigma5++;
					}
					else if  ( fabs(current_correlator_reconstructed_full[count_temperature][t_index] - current_correlator[t_index])< 5.0* error_correlator[t_index]*error_min)
					{
						count_sigma5++;
					}					
				}
				if(count_sigma1==Nt_intervals_half && sigma1_threshold<0)
				{
					sigma1_threshold=count_temperature;
				}
				if(count_sigma3==Nt_intervals_half && sigma3_threshold<0)
				{
					sigma3_threshold=count_temperature;
				}
				if(count_sigma5==Nt_intervals_half && sigma5_threshold<0)
				{
					sigma5_threshold=count_temperature;
				}
			}
				if(sigma1_threshold>=0)
				{
					fprintf(current_log_file, "Temperature index for sigma 1 threshold=%d\n", sigma1_threshold);fflush(current_log_file);
				}
				if(sigma3_threshold>=0)
				{
					fprintf(current_log_file, "Temperature index for sigma 3 threshold=%d\n", sigma3_threshold);fflush(current_log_file);
				}
				if(sigma5_threshold>=0)
				{
					fprintf(current_log_file, "Temperature index for sigma 5 threshold=%d\n", sigma5_threshold);fflush(current_log_file);
				}
		}



		//output of thermally averaged spectral functions
		for(int starting_temperature=0; starting_temperature<N_cond_temperature-2; starting_temperature++)
		{
			 char filename[1000];
			 sprintf(filename, "%s/averaged_analytical_cont_spectral_func_T%d.txt",log_dir, starting_temperature);
			 FILE* file_out=fopen(filename, "w");
				print_spectral_func_average(file_out,storage_cond_values,full_action_averages, temperatures, starting_temperature, N_cond_temperature );
			 fclose(file_out);
		}
		//output of the final averaged spectral fucntion only if the peak in the second derivative is found
		if(peak_index>0 && peak_index<N_cond_temperature-2)
		{
			char filename[1000];
			sprintf(filename, "%s/averaged_analytical_cont_spectral_func_peak_2nd_der.txt",log_dir);
			FILE* file_out=fopen(filename, "w");
			   fprintf(file_out, "#temperature_index=%d", peak_index);
			   print_spectral_func_average(file_out,storage_cond_values,full_action_averages, temperatures, peak_index, N_cond_temperature );
			fclose(file_out);
		}
		//output of the final averaged spectral fucntion only if the peak in the second derivative is found
		if(sigma1_threshold>=0 && sigma1_threshold<N_cond_temperature-2)
		{
			char filename[1000];
			sprintf(filename, "%s/averaged_analytical_cont_spectral_func_sigma1_threshold.txt",log_dir);
			FILE* file_out=fopen(filename, "w");
			   fprintf(file_out, "#temperature_index=%d", sigma1_threshold);
			   print_spectral_func_average(file_out,storage_cond_values,full_action_averages, temperatures, sigma1_threshold, N_cond_temperature );
			fclose(file_out);
		}
		if( sigma3_threshold>=0 &&  sigma3_threshold<N_cond_temperature-2)
		{
			char filename[1000];
			sprintf(filename, "%s/averaged_analytical_cont_spectral_func_sigma3_threshold.txt",log_dir);
			FILE* file_out=fopen(filename, "w");
			   fprintf(file_out, "#temperature_index=%d",sigma3_threshold);
			   print_spectral_func_average(file_out,storage_cond_values,full_action_averages, temperatures, sigma3_threshold, N_cond_temperature );
			fclose(file_out);
		}
		if(sigma5_threshold>=0 && sigma5_threshold<N_cond_temperature-2)
		{
			char filename[1000];
			sprintf(filename, "%s/averaged_analytical_cont_spectral_func_sigma5_threshold.txt",log_dir);
			FILE* file_out=fopen(filename, "w");
			   fprintf(file_out, "#temperature_index=%d", sigma5_threshold);
			   print_spectral_func_average(file_out,storage_cond_values,full_action_averages, temperatures, sigma5_threshold, N_cond_temperature );
			fclose(file_out);
		}

  	}



	for(int count_stream=0; count_stream<N_streams_cond; count_stream++)
	{
	    delete[] cond_current[count_stream];
	    delete[] action_current[count_stream];
	    delete[] acceptance_count_normal[count_stream];
	}

        delete[] cond_current;
	delete[] action_current;
	delete[] temperatures;
	delete[] acceptance_count_normal;

	for(int count_temperature=0; count_temperature<N_cond_temperature; count_temperature++)
	{
	    delete[] width[count_temperature];
	}
	delete[] width;


	delete[] storage_cond_values;

	delete[] full_action_averages;

	for(int count_temperature=0; count_temperature<N_cond_temperature; count_temperature++)
	{
		if(flag_detailed_output)
		{ 		
 			fclose(file_out_cond_parameters[count_temperature]);
	    }

		if(flag_detailed_output)
	    { 	
 			fclose(file_out_conductivities[count_temperature]);
	    }
	}

	delete[] file_out_cond_parameters;
	delete[] file_out_conductivities;


	for(int count_temperature=0; count_temperature<N_cond_temperature; count_temperature++)
	{
		delete[] current_correlator_reconstructed[count_temperature];
	}
	delete[] current_correlator_reconstructed;

	for(int count_temperature=0; count_temperature<N_cond_temperature; count_temperature++)
	{
		delete[] current_correlator_reconstructed_full[count_temperature];
	}
	delete[] current_correlator_reconstructed_full;
}	


//safe reading of single parameter
template <typename par_type>
bool single_parameter_input(FILE* file_in, const char* spec, par_type& parameter)
{
	char line[1024];
	SKIP_COMMENT_LINE(file_in);
	if(fgets(line, sizeof(line), file_in))
	{
		 int n = sscanf(line, spec, &parameter);
		 if(n==1)
		 	return true;
		else
			return false;
	}
	return false;
}



//command line options: see the list of options in input-output.cpp
int main(int argc, char ** argv)
{
	_executable_an_cont=true;
	FILE* log_file;
	if(!initialization(argc, argv, "analytical_continuation_model_log.txt",&log_file))
	{
		if(log_file!=NULL)
			fclose(log_file);
		return 1;
	}

	int Nt_intervals_initial;


	int Nt_intervals_estimate=0;
	//input of parameters
	{
	    FILE* input_file=fopen(_an_cont_parameters_file, "r");
	    int res_scanf;    

		if(!single_parameter_input(input_file, "%d", flag_symmetrization ))
			return 1;

		
	   	if(!single_parameter_input(input_file, "%d", flag_ignore_zero  ))
			return 1;
	 


		
	   	if(!single_parameter_input(input_file, "%le", beta  ))
			return 1;


	 
	   	if(!single_parameter_input(input_file, "%d", Nt_intervals_initial))
			return 1;


		delta_euclidean_time=beta/(double)Nt_intervals_initial;
		if(flag_symmetrization)
		{
			if(Nt_intervals_initial%2==0)
				Nt_intervals_estimate=Nt_intervals_initial/2+1;
			else
				Nt_intervals_estimate=(Nt_intervals_initial-1)/2+1;
		}
		else
		{
			Nt_intervals_estimate=Nt_intervals_initial;
		}

		if(flag_ignore_zero)
			Nt_intervals_estimate--;
		

	  
	   	if(!single_parameter_input(input_file, "%d", model_index   ))
			return 1;


	 
	   	if(!single_parameter_input(input_file, "%d", N_streams_cond   ))
			return 1;
	

	  
	   	if(!single_parameter_input(input_file, "%le", cond_temperature_start   ))
			return 1;
	    

	    
	   	if(!single_parameter_input(input_file, "%d",  N_cond_temperature   ))
			return 1;
	    

	    
	   	if(!single_parameter_input(input_file, "%le", cond_temperature_factor   ))
			return 1;
	    

	   
	   	if(!single_parameter_input(input_file, "%ld", thermalization_length   ))
			return 1;
	 

	  
	   	if(!single_parameter_input(input_file, "%ld", analysis_interval   ))
			return 1;


	    
	   	if(!single_parameter_input(input_file, "%ld", tempering_interval   ))
			return 1;
	

	  
	   	if(!single_parameter_input(input_file, "%ld", total_statistics   ))
			return 1;
	

	   
	   	if(!single_parameter_input(input_file, "%d",  N_display_omega_points   ))
			return 1;
	

	
	   	if(!single_parameter_input(input_file, "%le", omega_max_display   ))
			return 1;
		omega_max_display =fabs(omega_max_display );
	 

	  
	    if(!single_parameter_input(input_file, "%le", factor_multiplication_current   ))
			return 1;
	 

		
	   	if(!single_parameter_input(input_file, "%d",  N_SP_delta_functions_omega))
			return 1;
	

	   	if(!single_parameter_input(input_file, "%le", omega_int_limit_SP))
			return 1;
		omega_int_limit_SP=fabs(omega_int_limit_SP); 
	

		
	    if(!single_parameter_input(input_file, "%d", force_sum_rule))
			return 1;
	

	
	    if(!single_parameter_input(input_file, "%le", relative_error_tolerance))
			return 1;
	

	
	    if(!single_parameter_input(input_file, "%d", flag_only_positive_conductivity))
			return 1;
	

	    fclose(input_file);
	    
	}


	
	global_seed =(time(NULL))%(10000);
	fprintf(log_file, "global_seed=%u\n", global_seed);
	srand (global_seed);
	fflush(log_file);


	fprintf(log_file,  "SAC running with %d openMP threads\n", _AC_openmp_threads);fflush(log_file);

	//output of parameters
	{
		fprintf(log_file, "flag_symmetrization=%d\n", flag_symmetrization );
		fprintf(log_file, "flag_ignore_zero=%d\n",flag_ignore_zero );

		fprintf(log_file, "beta =%le\n", beta );
		fprintf(log_file, "Nt_intervals_estimate(not taking into accout error tolerance)=%d\n",Nt_intervals_estimate);

	    fprintf(log_file, "model_index=%d\n", model_index );
	    fprintf(log_file, "N_streams_cond=%d\n",  N_streams_cond   );

	    fprintf(log_file, "cond_temperature_start=%le\n",  cond_temperature_start   );
	    fprintf(log_file, "N_cond_temperature =%d\n",   N_cond_temperature   );
	    fprintf(log_file, "cond_temperature_factor =%le\n",  cond_temperature_factor   );

	    fprintf(log_file, "thermalization_length=%ld\n",  thermalization_length   );
	    fprintf(log_file, "analysis_interval=%ld\n",  analysis_interval   );
	    fprintf(log_file, "tempering_interval=%ld\n",  tempering_interval   );
	    fprintf(log_file, "total_statistics=%ld\n",  total_statistics   );

	    fprintf(log_file, "N_display_omega_points=%d\n",   N_display_omega_points   );
	    fprintf(log_file, "omega_max_display=%le\n",  omega_max_display   );
	    fprintf(log_file, "factor_multiplication_current=%le\n",  factor_multiplication_current  );
		fprintf(log_file, "N_SP_delta_functions_omega=%d\n", N_SP_delta_functions_omega );
		fprintf(log_file, "omega_int_limit_SP=%le\n", omega_int_limit_SP );
		fprintf(log_file, "force_sum_rule=%d\n", force_sum_rule );
		fprintf(log_file, "relative_error_tolerance=%.15le\n", relative_error_tolerance);
		fprintf(log_file, "flag_only_positive_conductivity=%d\n", flag_only_positive_conductivity);


	}
    fflush(log_file);

	fprintf(log_file, "input correlator=%s\nbeta=%.15le\nNt=%d\n\n", _an_cont_correlator_file, beta, Nt_intervals_initial);
	std::vector<double> error_symmetrical_array;
	std::vector<double> correlator_symmetrical_array;
 	fflush(log_file);
	{//input correlator data
		FILE* file_in=fopen(_an_cont_correlator_file, "r");
		FILE* file_in_base;

		if(_an_use_full_covariance && !(model_index==0 || model_index==10) )
		{
			fprintf(log_file, "Covariance matrix will be ignored for model index other than 0 or 10\n");fflush(log_file); 
			_an_use_full_covariance=false;
		}

		if(_an_cont_flag_substraction)
		{
			if(_an_use_full_covariance)
			{
				fprintf(log_file, "Covariance matrix will be ignored in presence of subtracted correlator, since cross-correlation is needed for correct execution\n");fflush(log_file); 
				_an_use_full_covariance=false;
			}
		    file_in_base=fopen(_an_cont_subtract_correlator_file, "r");
		}
		double* correlator_initial=new double[Nt_intervals_initial];
		double* error_initial=new double[Nt_intervals_initial];
		for(int count_t=0; count_t<Nt_intervals_initial; count_t++)
		{
			double buffer;
			double base_value, base_error;
			int res_scanf=fscanf(file_in, "%le%le%le", &buffer, &(correlator_initial[count_t]), &(error_initial[count_t]));
			if(res_scanf<3)
			{
				fprintf(log_file, "Number of lines in the input correlator file is less than expected\n");fflush(log_file); return 1;
			}
			if(_an_cont_flag_substraction)
			{
			    res_scanf=fscanf(file_in_base, "%le%le%le", &buffer, &base_value, &base_error);
				if(res_scanf<3)
				{
					fprintf(log_file, "Nnumber of lines in the input file for subtracted correlator is less than expected\n");fflush(log_file); return 1;
				}
			    correlator_initial[count_t]=correlator_initial[count_t]-base_value;
			    error_initial[count_t]=sqrt(error_initial[count_t]*error_initial[count_t]+base_error*base_error);
			}

		}
		if(_an_cont_flag_substraction)
		    fclose(file_in_base);

		fclose(file_in);
		if(flag_symmetrization)
		{
			int count_t_real=0;
			int count_t_symm=0;
			while(1)
			{
				if(flag_ignore_zero  && count_t_real==0)
				{
					count_t_real++;
					continue;
				}
				if(count_t_real==0 || count_t_real==Nt_intervals_initial-count_t_real)
				{

					double current_corr=correlator_initial[count_t_real];
					double current_err=error_initial[count_t_real];
					if(fabs( current_err/current_corr)<relative_error_tolerance || relative_error_tolerance<0.0)
					{
						correlator_symmetrical_array.push_back( current_corr);
						error_symmetrical_array.push_back( current_err);
						euclidean_time_array.push_back(delta_euclidean_time*(double)count_t_real);

						global_cov_matrix.correlator_map.push_back(index_map(count_t_real));
					}
				}
				else
				{
					{

						double current_corr=0.5*(correlator_initial[count_t_real]+correlator_initial[Nt_intervals_initial-count_t_real]);
						double current_err=0.5*sqrt(pow(error_initial[count_t_real],2.0)+pow(error_initial[Nt_intervals_initial-count_t_real], 2.0));
						if(fabs( current_err/current_corr)<relative_error_tolerance || relative_error_tolerance<0.0)
						{
							correlator_symmetrical_array.push_back( current_corr);
							error_symmetrical_array.push_back( current_err);
							euclidean_time_array.push_back(delta_euclidean_time*(double)count_t_real);

							global_cov_matrix.correlator_map.push_back(index_map(count_t_real,Nt_intervals_initial-count_t_real));
						}
					}
				}
				count_t_symm++;
				count_t_real++;

				if(count_t_symm==Nt_intervals_estimate)
					break;
			}
		}
		else
		{
			int count_t_real=0;
			int count_t_symm=0;
			while(1)
			{
				if(flag_ignore_zero && count_t_real==0)
				{
					count_t_real++;
					continue;
				}
				{
					double current_corr=correlator_initial[count_t_real];
					double current_err=error_initial[count_t_real];
					if(fabs( current_err/current_corr)<relative_error_tolerance || relative_error_tolerance<0.0)
					{
						correlator_symmetrical_array.push_back( current_corr);
						error_symmetrical_array.push_back( current_err);
						euclidean_time_array.push_back(delta_euclidean_time*(double)count_t_real);

						global_cov_matrix.correlator_map.push_back(index_map(count_t_real));
					}
				}
				count_t_symm++;
				count_t_real++;
				if(count_t_symm==Nt_intervals_estimate)
					break;
			}
		}

		delete[] correlator_initial;
		delete[] error_initial;
	}	


	Nt_intervals_half=correlator_symmetrical_array.size();
	fprintf(log_file, "Nt_intervals_real (taking into account error tolerance)=%d\n",Nt_intervals_half );

	if(Nt_intervals_half<=0)
		return 1;

	double *error_symmetrical=new double[Nt_intervals_half];
	double *correlator_symmetrical=new double[Nt_intervals_half];

	for(int count_t=0; count_t<Nt_intervals_half; count_t++)
	{
	     correlator_symmetrical[count_t]=correlator_symmetrical_array[count_t]*factor_multiplication_current;
	     error_symmetrical[count_t]=error_symmetrical_array[count_t]*fabs(factor_multiplication_current);
	}

	//rescaling of the error bar
	error_min=error_symmetrical[1];
	for(int count_t=0; count_t<Nt_intervals_half; count_t++)
	{
		if(force_sum_rule && count_t==0)
			continue;
		if(error_min>error_symmetrical[count_t])
			error_min=error_symmetrical[count_t];
	}
	for(int count_t=0; count_t<Nt_intervals_half; count_t++)
	{
		if(force_sum_rule && count_t==0)
			continue;
		error_symmetrical[count_t]/=error_min;
	}

	//load of covariance matrix
	if(_an_use_full_covariance)
	{
		fprintf(log_file, "error_min %.15le \n", error_min);
		bool res=global_cov_matrix.read_covariance_matrix(_an_cont_covariance_file, log_file, Nt_intervals_initial,  error_min/fabs(factor_multiplication_current));
		if(global_cov_matrix.covariance_matrix==NULL || !res)
		{
			fprintf(log_file, "Error while covariance matrix initialization\n"); fflush(log_file);
			_an_use_full_covariance=false;
		}
	}


	//sum rule
	if( (flag_ignore_zero || !flag_symmetrization) && force_sum_rule)
	{
		fprintf(log_file, "discrepancy between sum rule and symmetrization of correlator or ignoring the zeroth value of correlator\n");
		fflush(log_file);
		return 1;
	}
	if(model_index==10 && !flag_ignore_zero && force_sum_rule)
	{
		constant_sum_rule=correlator_symmetrical[0]*__PI;
		fprintf(log_file, "Sum rule enforcement: constant_sum_rule=%.15le\n", constant_sum_rule);fflush(log_file);
	}


	fprintf(log_file, "Initial symmetrized correlator with rescaled error:\n");
	for(int count_t=0; count_t<Nt_intervals_half; count_t++)
	{
		fprintf(log_file, "%d\t%.15le\t%.15le\t%.15le\n",count_t, euclidean_time(count_t), correlator_symmetrical[count_t], error_symmetrical[count_t]);fflush(log_file);
	}
	fflush(log_file);

	if(_an_use_full_covariance)
	{
		global_cov_matrix.correlator_convertion( correlator_symmetrical, error_symmetrical);

		fprintf(log_file, "Converted (according to covarance matrix) symmetrized correlator with rescaled error:\n");
		for(int count_t=0; count_t<Nt_intervals_half; count_t++)
		{
			fprintf(log_file, "%d\t%.15le\t%.15le\n",count_t, correlator_symmetrical[count_t], error_symmetrical[count_t]);fflush(log_file);
		}
		fflush(log_file);
	}

	
	// OPTIMIZATION: Initialize kernel lookup table 
	if(model_index == 10)
		global_GK_kernel.format(kernel_SP_spectral, log_file);
	else
		global_GK_kernel.format(kernel_conductivity, log_file);
	
	if(model_index==0)
	    spectral_func_model_from_correlator<conductivity_model_delta_functions>(correlator_symmetrical,error_symmetrical ,log_file,_log_output_directory);
	else if(model_index==1)
	    spectral_func_model_from_correlator<conductivity_model_flat_intervals>(correlator_symmetrical,error_symmetrical ,log_file,_log_output_directory);
	else if(model_index==2)
	    spectral_func_model_from_correlator<conductivity_model_linear_intervals>(correlator_symmetrical, error_symmetrical,log_file,_log_output_directory);
	else if(model_index==3)
	    spectral_func_model_from_correlator<conductivity_model_linear_intervals_extended>(correlator_symmetrical, error_symmetrical,log_file, _log_output_directory);
	else if(model_index==10)
	    spectral_func_model_from_correlator<SP_model_delta_functions>(correlator_symmetrical,error_symmetrical ,log_file, _log_output_directory);


	fprintf(log_file, "End configuration for conductivity:\n");fflush(log_file);
	fflush(log_file);
	
	
	delete[]correlator_symmetrical;
	delete[]error_symmetrical;
	fclose(log_file);

	return 0;
}


	