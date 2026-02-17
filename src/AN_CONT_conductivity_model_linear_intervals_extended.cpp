#include "AN_CONT/conductivity_models.h"

	conductivity_model_linear_intervals_extended::conductivity_model_linear_intervals_extended()
	{
		conductivity_parameters=new double[number_parameters];
		conductivity_initial_parameters=new double[number_parameters];
		indexes_varying_parameters=new int[number_varying_parameters];
		min_values=new double[number_varying_parameters];
		max_values=new double[number_varying_parameters];


		for(int count_p=0; count_p<number_parameters; count_p++)
		{
        		indexes_varying_parameters[count_p]=count_p;
			conductivity_initial_parameters[count_p]= 0.05;
		}

		for(int count_p=0; count_p<number_parameters; count_p++)
		{
			conductivity_parameters[count_p]=conductivity_initial_parameters[count_p];
		}
		limit=new double[number_parameters+1];
		for(int count_p=0; count_p<number_parameters+1; count_p++)
		{
			limit[count_p]=0.25*(double)count_p;
		}

		limit[1]=0.05;
		limit[2]=0.30;
		limit[3]=0.60;
		limit[4]=0.95;
		limit[5]=1.25;

		conductivity_initial_parameters[0]= -0.1;


		J1=new double*[Nt_intervals_half];
		J2=new double*[Nt_intervals_half];
		for(int count_t=0; count_t<Nt_intervals_half; count_t++)
		{
		    J1[count_t]=new double[number_parameters];
		    J2[count_t]=new double[number_parameters];
		}
		for(int count_p=0; count_p<number_parameters; count_p++)
		{
			conductivity_parameters[count_p]=conductivity_initial_parameters[count_p];
		}
		compute_J();
	}
	conductivity_model_linear_intervals_extended::~conductivity_model_linear_intervals_extended()
	{
		delete[] conductivity_parameters;
		delete[] conductivity_initial_parameters;
		delete[] min_values;
		delete[] max_values;
		delete[] indexes_varying_parameters;
		for(int count_t=0; count_t<Nt_intervals_half; count_t++)
		{
		    delete[] J1[count_t];
		    delete[] J2[count_t];
		}
		delete[] J1;
		delete[] J2;
		delete[] limit;
	}
	conductivity_model_linear_intervals_extended::conductivity_model_linear_intervals_extended(const conductivity_model_linear_intervals_extended &A)
	{
		number_parameters=A.number_parameters;
		number_varying_parameters=A.number_varying_parameters;

		conductivity_parameters=new double[number_parameters];
		conductivity_initial_parameters=new double[number_parameters];
		indexes_varying_parameters=new int[number_varying_parameters];
		min_values=new double[number_varying_parameters];
		max_values=new double[number_varying_parameters];

		for(int count_p=0; count_p<number_parameters; count_p++)
		{
			conductivity_parameters[count_p]=A.conductivity_parameters[count_p];
			conductivity_initial_parameters[count_p]=A.conductivity_initial_parameters[count_p];
			if(count_p<number_varying_parameters)
			{
				indexes_varying_parameters[count_p]=A.indexes_varying_parameters[count_p];
				min_values[count_p]=A.min_values[count_p];
				max_values[count_p]=A.min_values[count_p];
			}
		}
		limit=new double[number_parameters+1];
		for(int count_p=0; count_p<number_parameters+1; count_p++)
		{
		    limit[count_p]=A.limit[count_p];
		}
		J1=new double*[Nt_intervals_half];
		J2=new double*[Nt_intervals_half];
		for(int count_t=0; count_t<Nt_intervals_half; count_t++)
		{
		    J1[count_t]=new double[number_parameters];
		    J2[count_t]=new double[number_parameters];
		}
		for(int count_t=0; count_t<Nt_intervals_half; count_t++)
		{
		    for(int count_p=0; count_p<number_parameters; count_p++)
		    {
			J1[count_t][count_p]=A.J1[count_t][count_p];
			J2[count_t][count_p]=A.J2[count_t][count_p];
		    }
		}
	}
	conductivity_model_linear_intervals_extended& conductivity_model_linear_intervals_extended::operator = (const conductivity_model_linear_intervals_extended &A)
	{

		delete[] conductivity_parameters;
		delete[] conductivity_initial_parameters;
		delete[] min_values;
		delete[] max_values;
		delete[] indexes_varying_parameters;
		delete[] limit;
		for(int count_t=0; count_t<Nt_intervals_half; count_t++)
		{
		    delete[] J1[count_t];
		    delete[] J2[count_t];
		}
		delete[] J1;
		delete[] J2;

		number_parameters=A.number_parameters;
		number_varying_parameters=A.number_varying_parameters;

		conductivity_parameters=new double[number_parameters];
		conductivity_initial_parameters=new double[number_parameters];
		indexes_varying_parameters=new int[number_varying_parameters];
		min_values=new double[number_varying_parameters];
		max_values=new double[number_varying_parameters];

		for(int count_p=0; count_p<number_parameters; count_p++)
		{
			conductivity_parameters[count_p]=A.conductivity_parameters[count_p];
			conductivity_initial_parameters[count_p]=A.conductivity_initial_parameters[count_p];
			if(count_p<number_varying_parameters)
			{
				indexes_varying_parameters[count_p]=A.indexes_varying_parameters[count_p];
				min_values[count_p]=A.min_values[count_p];
				max_values[count_p]=A.min_values[count_p];
			}
		}
		limit=new double[number_parameters+1];
		for(int count_p=0; count_p<number_parameters+1; count_p++)
		{
		    limit[count_p]=A.limit[count_p];
		}
		J1=new double*[Nt_intervals_half];
		J2=new double*[Nt_intervals_half];
		for(int count_t=0; count_t<Nt_intervals_half; count_t++)
		{
		    J1[count_t]=new double[number_parameters];
		    J2[count_t]=new double[number_parameters];
		}
		for(int count_t=0; count_t<Nt_intervals_half; count_t++)
		{
		    for(int count_p=0; count_p<number_parameters; count_p++)
		    {
			J1[count_t][count_p]=A.J1[count_t][count_p];
			J2[count_t][count_p]=A.J2[count_t][count_p];
		    }
		}

		return *this;

	}

	void conductivity_model_linear_intervals_extended::update_variable(int index_for_update, unsigned int thread_rnd_seed, double width_proposal)
	{
		double lambda1=((double)rand_r(&(thread_rnd_seed))+1.0)/((double)RAND_MAX+1.0);
		double lambda2=((double)rand_r(&(thread_rnd_seed))+1.0)/((double)RAND_MAX+1.0);

		index_updated_parameter=this->indexes_varying_parameters[index_for_update];
		stored_parameter_value=this->conductivity_parameters[index_updated_parameter];
		this->conductivity_parameters[index_updated_parameter]+=width_proposal*sqrt(-2.0*log(lambda1))*cos(2.0*__PI*lambda2);

	}
	
	void conductivity_model_linear_intervals_extended::return_back_variable(int index_for_update)
	{
		int parameter_index=0;
		if(index_for_update<0)
			parameter_index=index_updated_parameter;
		else
			parameter_index=this->indexes_varying_parameters[index_for_update];

    	this->conductivity_parameters[parameter_index]=stored_parameter_value;
	}


	double conductivity_model_linear_intervals_extended::control_sum_rule()
	{
		return -1.0;
	}

	void conductivity_model_linear_intervals_extended::compute_J()
	{

	        for(int count_p=0; count_p<number_parameters; count_p++)
		{
		    double omega_int_delta=(limit[count_p+1]-limit[count_p])/(double)N_omega_int_points;
		    for(int count_euclidean_time=0; count_euclidean_time<Nt_intervals_half; count_euclidean_time++)
		    {
			double current_euclidean_time=euclidean_time(count_euclidean_time);
			J1[count_euclidean_time][count_p]=0.0;
			J2[count_euclidean_time][count_p]=0.0;
			for(int count_omega_int=0; count_omega_int<N_omega_int_points; count_omega_int++)
			{
				double current_omega=limit[count_p]+omega_int_delta*(double)count_omega_int;
				double K_int1=kernel_conductivity(current_euclidean_time, current_omega);
				J1[count_euclidean_time][count_p]+=omega_int_delta*K_int1;

				double K_int2=current_omega*K_int1;
				J2[count_euclidean_time][count_p]+=omega_int_delta*K_int2;
			}
		    }	
		}
	}


	double conductivity_model_linear_intervals_extended::width_proposal(int count_var_par)
	{
	    return fabs(conductivity_parameters[indexes_varying_parameters[count_var_par]]);
	}


	void conductivity_model_linear_intervals_extended::corr_from_spectral_func_model(double* current_correlator)
	{
		for(int count_euclidean_time=0; count_euclidean_time<Nt_intervals_half; count_euclidean_time++)
		{
			current_correlator[count_euclidean_time]=0.0;
			for(int count_p=0; count_p<number_parameters; count_p++)
			{
				double sigmaU, sigmaL=this->conductivity_parameters[count_p];
				if(count_p==number_parameters-1)
				    sigmaU=0.0;
				else
				    sigmaU=this->conductivity_parameters[count_p+1];

				double coefficientD=(sigmaU-sigmaL)/(limit[count_p+1]-limit[count_p]);
				double coefficientC=sigmaL-limit[count_p]*coefficientD;

				current_correlator[count_euclidean_time]+=J1[count_euclidean_time][count_p]*coefficientC;
				current_correlator[count_euclidean_time]+=J2[count_euclidean_time][count_p]*coefficientD;
				
			}
		}	
	}


	void conductivity_model_linear_intervals_extended::update_current_correlator(double* current_correlator)
	{
		for(int count_euclidean_time=0; count_euclidean_time<Nt_intervals_half; count_euclidean_time++)
		{
			current_correlator[count_euclidean_time]=0.0;
			for(int count_p=0; count_p<number_parameters; count_p++)
			{
				double sigmaU, sigmaL=this->conductivity_parameters[count_p];
				if(count_p==number_parameters-1)
				    sigmaU=0.0;
				else
				    sigmaU=this->conductivity_parameters[count_p+1];

				double coefficientD=(sigmaU-sigmaL)/(limit[count_p+1]-limit[count_p]);
				double coefficientC=sigmaL-limit[count_p]*coefficientD;

				current_correlator[count_euclidean_time]+=J1[count_euclidean_time][count_p]*coefficientC;
				current_correlator[count_euclidean_time]+=J2[count_euclidean_time][count_p]*coefficientD;
				
			}
		}	
	}



	bool conductivity_model_linear_intervals_extended::parameter_limits()
	{
/*
		for(int count_interval=1; count_interval<number_parameters;count_interval++)
		{
		    if (conductivity_parameters[count_interval]<-1.0e-10)
			return false;
		}
*/
/*		if(conductivity_parameters[11]>conductivity_parameters[10])
		    return false;

		if(conductivity_parameters[12]>conductivity_parameters[11])
		    return false;

		if(conductivity_parameters[13]>conductivity_parameters[12])
		    return false;
*/

		return true;

	}

	bool conductivity_model_linear_intervals_extended::parameter_limits_local(int count_var_par)
    	{
/*
		if(count_var_par==0)
			return true;
		else
		{
	    	    if (conductivity_parameters[count_var_par]<-1.0e-10)
			return false;
		    else
*/
			return true;
//		}
	//    return this->parameter_limits();
	}

	double conductivity_model_linear_intervals_extended::value(double omega_min, double omega_max)
	{
		double omega=0.5*(omega_min+omega_max);
	
		if(omega>limit[number_parameters] || omega<0.0)
		    return 0;
		
		for(int count_interval=0; count_interval<number_parameters;count_interval++)
		{
		    if(omega>=limit[count_interval] && omega<limit[count_interval+1])
		    {
			double O1=limit[count_interval];
			double O2=limit[count_interval+1];
			double C1=conductivity_parameters[count_interval];
			double C2=(count_interval==number_parameters-1? 0.0 : conductivity_parameters[count_interval+1]);
			return C1+((C2-C1)/(O2-O1))*(omega-O1);

		    }
		}
	}

	void conductivity_model_linear_intervals_extended::print(FILE* current_log_file, double* current_correlator)
	{
		fprintf(current_log_file, "\n\nConductivity model output start\n");

		for(int count_par=0; count_par<number_parameters; count_par++)
		{
			fprintf(current_log_file, "%.15le\n", conductivity_parameters[count_par]);
		}
		if(current_correlator!=NULL)
		{
//			fprintf(current_log_file, "action=%.15le\n", deviation_action<conductivity_model_linear_intervals_extended>(current_correlator, this));
			fprintf(current_log_file, "current reconstructed from positive average_sigma (and initial one):\n");
			double* current_correlator_reconstructed=new double[Nt_intervals_half];
			this->corr_from_spectral_func_model(current_correlator_reconstructed);
    		for(int count_j=0; count_j<Nt_intervals_half; count_j++)
    		{
    			fprintf(current_log_file, "%.15le\t%.15le\n", current_correlator_reconstructed[count_j], current_correlator[count_j]);
    		}
    		delete[] current_correlator_reconstructed;
		}
		fprintf(current_log_file, "Conductivity model output end\n\n");fflush(current_log_file);
	}
	void conductivity_model_linear_intervals_extended::print_string(FILE* current_log_file, double* current_correlator)
	{
		for(int count_par=0; count_par<number_parameters; count_par++)
		{
		    fprintf(current_log_file, "%.15le\t", conductivity_parameters[count_par]);
		}
		if(current_correlator!=NULL)
		{
//			fprintf(current_log_file, "\t%.15le\t", deviation_action<conductivity_model_linear_intervals_extended>(current_correlator, this));
			double* current_correlator_reconstructed=new double[Nt_intervals_half];
			this->corr_from_spectral_func_model(current_correlator_reconstructed);
    			for(int count_j=0; count_j<Nt_intervals_half; count_j++)
    			{
    			    fprintf(current_log_file, "\t%.15le\t%.15le\t", current_correlator_reconstructed[count_j], current_correlator[count_j]);
    			}
    		    delete[] current_correlator_reconstructed;
		}
	}



	void conductivity_model_linear_intervals_extended::save_for_restart(FILE* file_to_save)
	{;}
	void conductivity_model_linear_intervals_extended::restore_from_storage(FILE* file_to_restore)
	{;}