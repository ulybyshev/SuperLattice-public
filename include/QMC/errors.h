#ifndef   __QMC_ERR
#define   __QMC_ERR
#include <vector> 


enum class sign_processing {
	full, //full sign processing
    only_positive,//only configurations with positive sign are taken into account
	only_negative,//only configurations with negative sign are taken into account
    signless //sign is not taken into account at all
};



class observ_data//class for history of observable values
{
public:
	complex* data;
	complex average;
	complex average2;//<a^2>
	complex error;
	long int  N_conf;

	template <typename observable_type>
	observ_data(std::vector<observable_type>* initial_data,  sign_processing flag_sign_choice=sign_processing::full)
	{
		N_conf=initial_data->size();
		data=(complex*) calloc(N_conf,sizeof(complex));

		if(flag_sign_choice==sign_processing::signless)
		{
			for(long int i=0; i<N_conf; i++)
			{
				data[i]=fabs((initial_data->at(i)).re);
			}
		}
		else if(flag_sign_choice==sign_processing::only_positive || flag_sign_choice==sign_processing::only_negative)
		{
			for(long int i=0; i<N_conf; i++)
			{
				data[i]=1.0;
			}
		}
		else
		{
			for(long int i=0; i<N_conf; i++)
			{
				data[i]=complex( (initial_data->at(i)).re, (initial_data->at(i)).im);
			}
		}

	}

	template <typename observable_type>
	observ_data(std::vector<observable_type>* initial_data, std::vector<complex>* initial_data_sign, sign_processing flag_sign_choice=sign_processing::full)
	{
		//define dataset size
		N_conf=0;
		for(unsigned long int count=0; count<initial_data->size(); count++)
		{
		    if(flag_sign_choice==sign_processing::full || flag_sign_choice==sign_processing::signless)
			N_conf++;
		    else
		    {
			if(flag_sign_choice==sign_processing::only_positive && (initial_data_sign->at(count)).re>0.0)
			    N_conf++;
			else if(flag_sign_choice==sign_processing::only_negative && (initial_data_sign->at(count)).re<0.0)
			    N_conf++;
		    }
		}
		data=(complex*) calloc(N_conf,sizeof(complex));
		unsigned long int  i=0;
		for(unsigned long int count=0; count<initial_data->size(); count++)
		{
		    if(flag_sign_choice==sign_processing::full)
		    {
				data[i]=complex(initial_data->at(count).re,initial_data->at(count).im) *complex((initial_data_sign->at(count)).re, (initial_data_sign->at(count)).im);i++;
		    }
			else if(flag_sign_choice==sign_processing::signless)
		    {
				data[i]=complex(initial_data->at(count).re,initial_data->at(count).im) *complex(fabs((initial_data_sign->at(count)).re), 0.0);i++;
		    }			
		    else
		    {
			if(flag_sign_choice==sign_processing::only_positive && (initial_data_sign->at(count)).re>0.0) //in this case the sign is disregarded completely
			{
			    data[i]=complex(initial_data->at(count).re,initial_data->at(count).im);i++;
			}
			else if(flag_sign_choice==sign_processing::only_negative && (initial_data_sign->at(count)).re<0.0)
			{
			    data[i]= complex(initial_data->at(count).re,initial_data->at(count).im);i++;
			}
		    }
		}
	}


	observ_data(long int  N_conf_in=1)
	{
		long int  i=0;
		N_conf=N_conf_in;
		data=(complex*) calloc(N_conf_in,sizeof(complex));
		for(i=0; i<N_conf; i++)
			data[i]=complex(0.0,0.0);
	}
	~observ_data()
	{
		free(data);
	}
	void format(long int  N_conf_in=1)
	{
		long int  i;
		free(data);
		N_conf=N_conf_in;
		data=(complex*) calloc(N_conf_in,sizeof(complex));
		for(i=0; i<N_conf; i++)
			data[i]=complex(0.0,0.0);

	}
	void error_average_calc()
	{
		long int  i;
		average=complex(0.0,0.0);
		for(i=0; i<N_conf; i++) {
			average=average+data[i];
		}

		if(N_conf!=0)
			average=average/((double)N_conf);

		average2=complex(0.0,0.0);
		for(i=0; i<N_conf; i++) {
			average2=average2+complex(data[i].re*data[i].re,data[i].im*data[i].im);
		}

		if(N_conf!=0)
			average2=average2/((double)N_conf);

		if(N_conf>1) {
			error=complex(0.0,0.0);
			for(i=0; i<N_conf; i++) {
				error.re=error.re+(data[i].re-average.re)*(data[i].re-average.re);
				error.im=error.im+(data[i].im-average.im)*(data[i].im-average.im);
			}

			error=complex(sqrt(error.re/((double)(N_conf)*(double)(N_conf-1))),sqrt(error.im/((double)(N_conf)*(double)(N_conf-1))));
		} else
			error=complex(0.0,0.0 );


	}

	complex binning_error(long int  N_binning)
	{//N_binning is equal to number of datapoints in each bin
		long int  N_new_data;
		long int  i,k;
		complex result;
		observ_data new_data;
		N_new_data=this->N_conf/N_binning;

		new_data.format(N_new_data);

		for(i=0; i<N_new_data; i++) {
			new_data.data[i]=0.0;
			for(k=0; k<N_binning; k++) {
				new_data.data[i]=new_data.data[i]+this->data[i*N_binning+k];
			}
			new_data.data[i]=new_data.data[i]/(double)N_binning;
		}
		new_data.error_average_calc();
		result=new_data.error;
		return result;
	}
	int factor_increase_error(long int N_binning, complex* factor_low, complex* factor_up)//looks at distribution of averages over N_binning configurations, 
	//and compares average variance with 95% credible interval
	//then the lower bound of error should be increased by factor_low(for re and Im component respectively) and upper bound by factor_up
    	//returns 1 if success 0 if no success
	
	{
	    if(N_conf/N_binning<200)
		{
			return 0;
		}
	    //computation of average error over data bins
	    complex average_variance=0.0;
	    complex true_average=0.0;

	    complex* averages=new complex[N_conf/N_binning];
	    for(long int count_bins=0; count_bins<N_conf/N_binning; count_bins++)
	    {
		observ_data binning_data(N_binning);
		for(long int count_data_in_bin=0; count_data_in_bin<N_binning; count_data_in_bin++)
		    binning_data.data[count_data_in_bin]=this->data[count_bins*N_binning+count_data_in_bin];
		binning_data.error_average_calc();
		average_variance=average_variance+binning_data.error;
		true_average=true_average+binning_data.average;
		averages[count_bins]=binning_data.average;
	    }
	    average_variance=average_variance/(double)(N_conf/N_binning);
	    true_average=true_average/(double)(N_conf/N_binning);
	    
	    //sorting averages array in accending order for both re and im component
	    for(long int count_bins1=0; count_bins1<N_conf/N_binning; count_bins1++)
	    {
	    for(long int count_bins2=0; count_bins2<N_conf/N_binning-1; count_bins2++)
	    {
		if(averages[count_bins2].re>averages[count_bins2+1].re)
		{
		    double buffer=averages[count_bins2+1].re;
		    averages[count_bins2+1].re=averages[count_bins2].re;
		    averages[count_bins2].re=buffer;
		}

		if(averages[count_bins2].im>averages[count_bins2+1].im)
		{
		    double buffer=averages[count_bins2+1].im;
		    averages[count_bins2+1].im=averages[count_bins2].im;
		    averages[count_bins2].im=buffer;
		}
	    }
	    }
	    /*
	    //test output
	    if(log_file!=NULL)
	    {
    		for(long int count_bins1=0; count_bins1<N_conf/N_binning; count_bins1++)
		{
		    fprintf(log_file, "%.15le\t%.15le\n", averages[count_bins1].re, averages[count_bins1].im);    
		}
	    }
	    */
	    
	    //calculation of factors
	    long int N_skip=floor(0.025*(double)(N_conf/N_binning));
	    complex lower_limit=averages[N_skip];
	    complex upper_limit=averages[N_conf/N_binning-N_skip];
	    
	    (*factor_low).re=fabs(lower_limit.re-true_average.re)/fabs(average_variance.re);
	    (*factor_low).im=fabs(lower_limit.im-true_average.im)/fabs(average_variance.im);

	    (*factor_up).re=fabs(upper_limit.re-true_average.re)/fabs(average_variance.re);
	    (*factor_up).im=fabs(upper_limit.im-true_average.im)/fabs(average_variance.im);

	    /*
	    //test output
	    fprintf(log_file, "TRUE  %.15le\t%.15le\n", true_average.re, true_average.im);    
	    fprintf(log_file, "AVERAGE VARIANCE  %.15le\t%.15le\n", average_variance.re, average_variance.im);    

	    fprintf(log_file, "lower_limit  %.15le\t%.15le\n", lower_limit.re, lower_limit.im);    
	    fprintf(log_file, "upper_limit  %.15le\t%.15le\n", upper_limit.re, upper_limit.im);    
	    */
	    delete[] averages;

	    return 1;
	    
	}
	void binning_average_error(int bin_index, long int N_binning, complex* error_res, complex* average_res)
	{//N_binning is equal to number of datapoints in each bin
		long int  i;
		observ_data new_data;
		new_data.format(N_binning);

		for(i=0; i<N_binning; i++) {
			new_data.data[i]=0.0;
			{
				new_data.data[i]=this->data[bin_index*N_binning+i];
			}
		}
		new_data.error_average_calc();
		*error_res=new_data.error;
		*average_res=new_data.average;
	}
};

template <typename complex_part_type> //built on top of double or float - because real of imag parts are separated explicitly
class cumulative_observ_data//class for cumulative calculation of errors
{
	private:
	sign_processing local_sign_processing;
	complex_template<complex_part_type>* cumulative_data;
	complex_template<complex_part_type> cumulative_sign;
	unsigned long int counter;//number of data points

	//for the data structure:
	unsigned long int* dim;//dimensions sizes
	int N_dimensions;

	public:
	template <typename... Indices>
	inline unsigned long int get_index(Indices... indices) const
	{
		constexpr size_t N_indices = sizeof...(indices);

		if (N_indices != static_cast<size_t>(N_dimensions))
		{return -10;} //TODO add throwing  error messages

    	unsigned long int idx[] = {indices...};

    	unsigned long int result = 0;

   		for (int d = 0; d < N_dimensions; ++d)
       		 result = result * dim[d] + idx[d];

   	 	return result;
	}

	template <typename... Indices>
	cumulative_observ_data (sign_processing sign_proc_in, Indices... dimensions)
	{
		local_sign_processing=sign_proc_in;
		N_dimensions=static_cast<int> (sizeof...(dimensions));
		unsigned long int idx[] = {dimensions...};

		dim=new unsigned long int[N_dimensions];
		unsigned long int data_size=1;
		for (int d = 0; d < N_dimensions; ++d)
		{
			dim[d]=idx[d];
			data_size*=dim[d];
		}
		cumulative_data=new complex_template<complex_part_type>[data_size];
		for(unsigned long int data_count=0; data_count<data_size; ++data_count)
			cumulative_data[data_count]=0.0;

		counter=0;
		cumulative_sign=0.0;
	}
	~cumulative_observ_data()
	{
		delete[] cumulative_data;
		delete[] dim;
	}


	template <typename... Indices>
	void add_data(complex current_data, complex current_sign, Indices... data_indexes)
	{
		unsigned long int index = get_index(data_indexes...);
		switch (local_sign_processing)
		{
    		case sign_processing::full:
        	{
				complex delta=current_data*current_sign;
				cumulative_data[index]=cumulative_data[index] + complex_template<complex_part_type>(delta.re, delta.im);
        		break;
			}
   			 case sign_processing::only_positive:
       		{
				if(current_sign.re>0.0)
				{
					cumulative_data[index]=cumulative_data[index] + complex_template<complex_part_type>(current_data.re, current_data.im);
				}
        		break;
			}
   			case sign_processing::only_negative:
      		{
				if(current_sign.re<0.0)
				{
					cumulative_data[index]=cumulative_data[index] + complex_template<complex_part_type>(current_data.re, current_data.im);
				}
       		 	break;
			}
    		case sign_processing::signless:
       		{
				double s_abs=fabs(current_sign.re);
				complex delta=current_data*s_abs;
				cumulative_data[index]=cumulative_data[index] + complex_template<complex_part_type>(delta.re, delta.im);
        		break;
			}
   			default:
       		{;
        		break;
			}
		}
	}

	template <typename... Indices>
	void add_sign(complex current_sign)
	{
		switch (local_sign_processing)
		{
    		case sign_processing::full:
        	{
				cumulative_sign=cumulative_sign  + complex_template<complex_part_type>(current_sign.re, current_sign.im);
				counter++;
        		break;
			}
   			 case sign_processing::only_positive:
       		{
				if(current_sign.re>0.0)
				{
					counter++;
				}
        		break;
			}
   			case sign_processing::only_negative:
      		{
				if(current_sign.re<0.0)
				{
					counter++;
				}
       		 	break;
			}
    		case sign_processing::signless:
       		{
				cumulative_sign=cumulative_sign  + complex_template<complex_part_type>(fabs(current_sign.re), 0.0);
				counter++;
        		break;
			}
   			default:
       		{;
        		break;
			}
		}
	}


	template <typename... Indices>
	void data_sign_average(complex* data_average, complex* sign_average, Indices... data_indexes)
	{
		unsigned long int index = get_index(data_indexes...);
		switch (local_sign_processing)
		{
    		case sign_processing::full:
        	{
				*sign_average=complex(cumulative_sign.re, cumulative_sign.im)/(double)counter;
				complex_template<complex_part_type> current_data=cumulative_data[index];
				*data_average=complex(current_data.re, current_data.im)/(double)counter;
				*data_average=(*data_average)/(*sign_average);
        		break;
			}
   			 case sign_processing::only_positive:
       		{
				*sign_average=1.0;
				complex_template<complex_part_type> current_data=cumulative_data[index];
				*data_average=complex(current_data.re, current_data.im)/(double)counter;
        		break;
			}
   			case sign_processing::only_negative:
      		{
				*sign_average=1.0;
				complex_template<complex_part_type> current_data=cumulative_data[index];
				*data_average=complex(current_data.re, current_data.im)/(double)counter;
       		 	break;
			}
    		case sign_processing::signless:
       		{
				*sign_average=complex(cumulative_sign.re, cumulative_sign.im)/(double)counter;
				complex_template<complex_part_type> current_data=cumulative_data[index];
				*data_average=complex(current_data.re, current_data.im)/(double)counter;
				*data_average=(*data_average)/(*sign_average);
        		break;
			}
   			default:
       		{;
        		break;
			}
		}
	}
	
	template <typename... Indices>
	void data_sign_average(complex_template<complex_part_type>* data_average, complex_template<complex_part_type>* sign_average, Indices... data_indexes)
	{
		complex internal_data_average, internal_sign_average;
		data_sign_average(&internal_data_average, &internal_sign_average, data_indexes...);
		*data_average=complex_template<complex_part_type>(internal_data_average.re, internal_data_average.im);
		*sign_average=complex_template<complex_part_type>(internal_sign_average.re, internal_sign_average.im);
	}


};








/*
//we have 2d arrays G[Npoints][Nvalues], this function makes covariance matrix calculation
void cov_matrix_calculation(long int  Npoints, long int  Nvalues,double** cov_matrix, double** G)
{
	long int  count_point;
	long int  count_value;
	long int  count_m1, count_m2;
	double res;
	double* av_values;

	av_values=(double*) calloc(Npoints, sizeof(double));

	for(count_m1=0; count_m1<Npoints; count_m1++)
		for(count_m2=0; count_m2<Npoints; count_m2++) {
			cov_matrix[count_m1][count_m2]=0.0;
		}

	for(count_point=0; count_point<Npoints; count_point++) {
		for(count_value=0; count_value<Nvalues; count_value++) {
			av_values[count_point]+=G[count_point][count_value];
		}
		av_values[count_point]=av_values[count_point]/(double)Nvalues;
	}

	for(count_m1=0; count_m1<Npoints; count_m1++)
		for(count_m2=0; count_m2<Npoints; count_m2++) {
			for(count_value=0; count_value<Nvalues; count_value++) {
				cov_matrix[count_m1][count_m2]+=G[count_m1][count_value] * G[count_m2][count_value];
			}
			cov_matrix[count_m1][count_m2]=cov_matrix[count_m1][count_m2]/(double)Nvalues - av_values[count_m1]* av_values[count_m2];
		}

	free(av_values);
}
*/




#endif
