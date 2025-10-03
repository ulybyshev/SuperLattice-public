#include "AN_CONT/conductivity_model_free.h"

	conductivity_model::conductivity_model()
	{
		conductivity_parameters=new double[number_parameters];
		conductivity_initial_parameters=new double[number_parameters];
		indexes_varying_parameters=new int[number_varying_parameters];
		min_values=new double[number_varying_parameters];
		max_values=new double[number_varying_parameters];

		indexes_varying_parameters[0]=0;
		indexes_varying_parameters[1]=1;
		indexes_varying_parameters[2]=2;
		indexes_varying_parameters[3]=5;
		indexes_varying_parameters[4]=6;

		conductivity_initial_parameters[0]= 0.0;
		conductivity_initial_parameters[1]= 0.3;
		conductivity_initial_parameters[2]= 0.0;
		conductivity_initial_parameters[3]= 2.0;
		conductivity_initial_parameters[4]= 0.3;
		conductivity_initial_parameters[5]= 0.0004;
		conductivity_initial_parameters[6]= 0.0;
		conductivity_initial_parameters[7]= 10.0;
		conductivity_initial_parameters[8]= 0.0;
		for(int count_p=0; count_p<number_parameters; count_p++)
		{
			conductivity_parameters[count_p]=conductivity_initial_parameters[count_p];
		}
	}
	conductivity_model::~conductivity_model()
	{
		delete[] conductivity_parameters;
		delete[] conductivity_initial_parameters;
		delete[] min_values;
		delete[] max_values;
		delete[] indexes_varying_parameters;
	}
	conductivity_model::conductivity_model(const conductivity_model &A)
	{
		delete[] conductivity_parameters;
		delete[] conductivity_initial_parameters;
		delete[] min_values;
		delete[] max_values;
		delete[] indexes_varying_parameters;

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
	}
	conductivity_model& conductivity_model::operator = (const conductivity_model &A)
	{

		delete[] conductivity_parameters;
		delete[] conductivity_initial_parameters;
		delete[] min_values;
		delete[] max_values;
		delete[] indexes_varying_parameters;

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

		return *this;

	}


	bool conductivity_model::parameter_limits()
	{
		double sigma0=conductivity_parameters[0];
		double gamma=conductivity_parameters[1];
		double C=conductivity_parameters[2];
		double omegaP=conductivity_parameters[3];
		double delta=conductivity_parameters[4];
		double sigma1=conductivity_parameters[5];
		double delta0_coefficient=conductivity_parameters[6];
		double delta_large_position=conductivity_parameters[7];
		double delta_large_coefficient=conductivity_parameters[8];

		if(C<-1.0e-10)
			return false;
		if(sigma0<-C)
			return false;
		if(sigma1<-1.0e-10)
			return false;
		if(gamma<-1.0e-10)
			return false;
		if(omegaP<-1.0e-10)
			return false;
		if(delta<-1.0e-10)
			return false;
		if(delta0_coefficient<-1.0e-10)
			return false;
		if(delta_large_position<-1.0e-10)
			return false;
		if(delta_large_coefficient<-1.0e-10)
			return false;

		return true;
	}


	double conductivity_model::value(double omega)
	{
		double sigma0=conductivity_parameters[0];
		double gamma=conductivity_parameters[1];
		double C=conductivity_parameters[2];
		double omegaP=conductivity_parameters[3];
		double delta=conductivity_parameters[4];
		double sigma1=conductivity_parameters[5];
		double delta0_coefficient=conductivity_parameters[6];
		double delta_large_position=conductivity_parameters[7];
		double delta_large_coefficient=conductivity_parameters[8];

		return sigma0*gamma*gamma/(omega*omega+gamma*gamma) + C*(1.0-tanh((omega-omegaP)/delta))+
							sigma1*delta*delta/((omega-omegaP)*(omega-omegaP)+delta*delta);
	}

	void conductivity_model::print(FILE* current_log_file, double* current_correlator)
	{
		fprintf(current_log_file, "\n\nConductivity model output start\n");

		fprintf(current_log_file, "sigma0=%.15le\n", conductivity_parameters[0]);
		fprintf(current_log_file, "gamma=%.15le\n", conductivity_parameters[1]);
		fprintf(current_log_file, "C=%.15le\n", conductivity_parameters[2]);
		fprintf(current_log_file, "omegaP=%.15le\n", conductivity_parameters[3]);
		fprintf(current_log_file, "delta=%.15le\n", conductivity_parameters[4]);
		fprintf(current_log_file, "sigma1=%.15le\n", conductivity_parameters[5]);
		fprintf(current_log_file, "delta0_coefficient=%.15le\n", conductivity_parameters[6]);
		fprintf(current_log_file, "delta_large_position=%.15le\n", conductivity_parameters[7]);
		fprintf(current_log_file, "delta_large_coefficient=%.15le\n", conductivity_parameters[8]);

		if(current_correlator!=NULL)
		{
//			fprintf(current_log_file, "action=%.15le\n", deviation_action(current_correlator, this));
			fprintf(current_log_file, "current reconstructed from positive average_sigma (and initial one):\n");
			double* current_correlator_reconstructed=new double[Nt_intervals_half];
//			current_correlator_from_conductivity_model(current_correlator_reconstructed, this);
    		for(int count_j=0; count_j<Nt_intervals_half; count_j++)
    		{
    			fprintf(current_log_file, "%.15le\t%.15le\n", current_correlator_reconstructed[count_j], current_correlator[count_j]);
    		}
    		delete[] current_correlator_reconstructed;
		}
		fprintf(current_log_file, "Conductivity model output end\n\n");fflush(current_log_file);
	}

