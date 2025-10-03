//averages over equivalent points in BZ for the dispersion relation
#include <stdio.h>
#include <stdlib.h>
#include "complex.h"
#include "errors.h"

#define SKIP_COMMENT_LINE(file) { while(getc(file)!='\n'); }
#define SKIP_REMAINING_CHARS(file) SKIP_COMMENT_LINE(file)

//parameter 1  - number of log directrories
//parameter 2 -  index of observables
//parameter 3 - number of N1 k-points
//parameter 4 - number of N2 k-points
//parameter 5 - number of combined spin + sublattice degrees of freedom
//parameter 6 - number of bins in each logs folder (positive number if we are looking at plus and negative if we are aloking at minus files)


const unsigned long int N_bins=16;//bumber of bins in rebinning processing
const unsigned long int binsize_lower_bound=16; 

void  binning_error_estimation( std::vector<complex>* data_observable,    std::vector<complex>* data_sign, complex* obs_average, complex* obs_error)
{
    unsigned long int binsize=data_observable->size()/N_bins;//we get 16 bins
    
    observ_data bin_averages(N_bins); 

    for(unsigned long int bin_count=0; bin_count<N_bins; bin_count++)
    {
	complex nominator_sum(0.0,0.0);
	complex denominator_sum(0.0,0.0);
	for(unsigned long int count_element=bin_count*binsize; count_element<(bin_count+1)*binsize; count_element++)
	{
	    nominator_sum=nominator_sum+data_observable->at(count_element)*data_sign->at(count_element);
	    denominator_sum=denominator_sum+data_sign->at(count_element);
	}
	bin_averages.data[bin_count]=nominator_sum/denominator_sum;
    }

    bin_averages.error_average_calc(); 
    *obs_average = bin_averages.average; 
    *obs_error = bin_averages.error; 
    
}





int main(int argc, char** argv)
{
    std::vector<complex>** data_observable;
    std::vector<complex> data_sign;

    data_observable=new std::vector<complex>*[atoi(argv[3])];
    for(int count_k1=0; count_k1<atoi(argv[3]); count_k1++)
    {
	data_observable[count_k1]=new std::vector<complex>[atoi(argv[4])];
    }
    
    std::vector<complex>* data_part_numbers;
    if(atoi(argv[5])>0)
	data_part_numbers=new std::vector<complex>[atoi(argv[5])+1];//the last one is for total particle number
    
    int total_files=0;
    total_files=atoi(argv[1])*abs(atoi(argv[6]));
    
    for(int count_file=0; count_file<total_files; count_file++)
    {
	char filename[1024];
	if(atoi(argv[6])<=0)
	    sprintf(filename, "./logs%d/qmc_bin_minus_averages%d_eq_time%d.txt", count_file/(-atoi(argv[6])), count_file%(-atoi(argv[6]))+1,  atoi(argv[2]));
	else
	{
	    sprintf(filename, "./logs%d/qmc_bin_plus_averages%d_eq_time%d.txt", count_file/atoi(argv[6]), count_file%atoi(argv[6])+1,  atoi(argv[2]));
	}
	
	
	FILE* file_in=fopen(filename, "r");
	SKIP_COMMENT_LINE(file_in);
	getc(file_in);
	getc(file_in);
	getc(file_in);
	
	complex current_sign;
	fscanf(file_in,  "%le", &(current_sign.re));
	SKIP_REMAINING_CHARS(file_in);
	getc(file_in);
	getc(file_in);
	getc(file_in);
	fscanf(file_in,  "%le", &(current_sign.im));
	SKIP_REMAINING_CHARS(file_in);

	SKIP_COMMENT_LINE(file_in);
    
	int buffer_int;
	double buffer_double;
	
	    
	for(int count_k1=0; count_k1<atoi(argv[3]); count_k1++)
	for(int count_k2=0; count_k2<atoi(argv[4]); count_k2++)
	{
	    complex current_obs;
	    fscanf(file_in, "%d%d%le%le%le%le", 
		&buffer_int, &buffer_int, &(current_obs.re), &buffer_double, &(current_obs.im), &buffer_double );
	
	    data_observable[count_k1][count_k2].push_back(current_obs);
	}
	fclose(file_in);
	
	if(count_file%1==0)
	printf("logs%d  bin%d %.15le %.15le  %.15le   %.15le\n", count_file/abs(atoi(argv[6])), count_file%abs(atoi(argv[6]))+1,  current_sign.re, current_sign.im,
		data_observable[atoi(argv[3])-1][atoi(argv[4])-1].at(count_file).re,	data_observable[atoi(argv[3])-1][atoi(argv[4])-1].at(count_file).im );
    

	data_sign.push_back(current_sign);
    }



    if(atoi(argv[5])>0)
    {
    for(int count_file=0; count_file<total_files; count_file++)
    {
	char filename[1024];
	if(atoi(argv[6])<=0)
	    sprintf(filename, "./logs%d/qmc_bin_minus_averages%d_part_numbers.txt", count_file/(-atoi(argv[6])), count_file%(-atoi(argv[6]))+1);
	else
	{
	    sprintf(filename, "./logs%d/qmc_bin_plus_averages%d_part_numbers.txt", count_file/atoi(argv[6]), count_file%atoi(argv[6])+1);
	}


	FILE* file_in=fopen(filename, "r");
	SKIP_COMMENT_LINE(file_in);
	getc(file_in);
	getc(file_in);
	getc(file_in);
	
	complex current_sign;
	fscanf(file_in,  "%le", &(current_sign.re));
	SKIP_REMAINING_CHARS(file_in);
	getc(file_in);
	getc(file_in);
	getc(file_in);
	fscanf(file_in,  "%le", &(current_sign.im));
	SKIP_REMAINING_CHARS(file_in);

	SKIP_COMMENT_LINE(file_in);
	SKIP_COMMENT_LINE(file_in);
    
	int buffer_int;
	double buffer_double;

	complex total_part_number(0.0,0.0);
	for(int count_p=0; count_p<atoi(argv[5]); count_p++)
	{
	    complex current_obs;
	    fscanf(file_in, "%d%d%le%le%le%le", 
		&buffer_int, &buffer_int, &(current_obs.re), &buffer_double, &(current_obs.im), &buffer_double );
	
	    data_part_numbers[count_p].push_back(current_obs);
	    total_part_number=total_part_number + current_obs;
	}
	data_part_numbers[atoi(argv[5])].push_back(total_part_number);
	fclose(file_in);
	
	if(count_file%1==0)
	printf("logs%d bin%d  %.15le %.15le  %.15le   %.15le\n",   count_file/abs(atoi(argv[6])), count_file%abs(atoi(argv[6]))+1, current_sign.re, current_sign.im,
		data_part_numbers[atoi(argv[5])-1].at(count_file).re, 	data_part_numbers[atoi(argv[5])-1].at(count_file).im );
    }
    }
    
    
    

{    
    char filename[1024];
    if(atoi(argv[6])<=0)
	sprintf(filename, "./QMC_minus_data_output_eq_time%d.txt",atoi(argv[2]));
    else
    	sprintf(filename, "./QMC_plus_data_output_eq_time%d.txt",atoi(argv[2]));
    FILE* f_out=fopen(filename, "w");



    //separate file of all observables printed in one line 
    char filenameLIN[1024];
    if(atoi(argv[6])<=0)
	sprintf(filenameLIN, "./LIN_minus_data_output_eq_time%d.txt",atoi(argv[2]));
    else
    	sprintf(filenameLIN, "./LIN_plus_data_output_eq_time%d.txt",atoi(argv[2]));
    FILE* f_outLIN=fopen(filenameLIN, "w");


    observ_data __tmp_sign_data(&(data_sign)); 
    __tmp_sign_data.error_average_calc(); 
    complex average_sign = __tmp_sign_data.average; 
    complex error_sign = __tmp_sign_data.error; 

    fprintf(f_out, "#av_sign.re=%.15le +- %.15le\n", average_sign.re, error_sign.re);
    fprintf(f_out, "#av_sign.im=%.15le +- %.15le\n", average_sign.im, error_sign.im);

    for(int count_k1=0; count_k1<atoi(argv[3]); count_k1++)
    for(int count_k2=0; count_k2<atoi(argv[4]); count_k2++)
    {

	if(data_observable[count_k1][count_k2].size()<binsize_lower_bound*N_bins)
	{
		observ_data __tmp_observ_data(&(data_observable[count_k1][count_k2]),&(data_sign)); 
		__tmp_observ_data.error_average_calc(); 
		complex average_obs = __tmp_observ_data.average; 
		complex error_obs = __tmp_observ_data.error; 

		complex final_av=average_obs/average_sign.re;

		double final_error_re=sqrt( pow( error_obs.re/average_sign.re  ,2.0) + 
		    pow( average_obs.re *error_sign.re/(average_sign.re*average_sign.re)  ,2.0) );

		double final_error_im=sqrt( pow( error_obs.im/average_sign.re  ,2.0) + 
		    pow( average_obs.im *error_sign.re/(average_sign.re*average_sign.re)  ,2.0) );

		fprintf(f_out, "%d\t %d\t%.15le\t%.15le\t%.15le\t%.15le\n", count_k1, count_k2, final_av.re, final_error_re, final_av.im, final_error_im);
		fprintf(f_outLIN, "%.15le\t%.15le\t%.15le\t%.15le\t\t\t",  final_av.re, final_error_re, final_av.im, final_error_im);
	}
	else
	{
		complex final_av, final_error;
		binning_error_estimation( &(data_observable[count_k1][count_k2]),&(data_sign), &final_av, &final_error);
		
		fprintf(f_out, "%d\t %d\t%.15le\t%.15le\t%.15le\t%.15le\n", count_k1, count_k2, final_av.re, final_error.re, final_av.im, final_error.im);
		fprintf(f_outLIN, "%.15le\t%.15le\t%.15le\t%.15le\t\t\t", final_av.re, final_error.re, final_av.im, final_error.im);
	}
    }

    fclose(f_out);
}



if(atoi(argv[5])>0)
{    
    char filename[1024];
    if(atoi(argv[6])<=0)
	sprintf(filename, "./QMC_minus_data_output_part_numbers.txt");
    else
	sprintf(filename, "./QMC_plus_data_output_part_numbers.txt");
    FILE* f_out=fopen(filename, "w");


    //separate file of all observables printed in one line 
    char filenameLIN[1024];
    if(atoi(argv[6])<=0)
	sprintf(filenameLIN, "./LIN_minus_data_output_part_numbers.txt");
    else
	sprintf(filenameLIN, "./LIN_plus_data_output_part_numbers.txt");
    FILE* f_outLIN=fopen(filenameLIN, "w");


    observ_data __tmp_sign_data(&(data_sign)); 
    __tmp_sign_data.error_average_calc(); 
    complex average_sign = __tmp_sign_data.average; 
    complex error_sign = __tmp_sign_data.error; 

    fprintf(f_out, "#av_sign.re=%.15le +- %.15le\n", average_sign.re, error_sign.re);
    fprintf(f_out, "#av_sign.im=%.15le +- %.15le\n", average_sign.im, error_sign.im);

    for(int count_p=0; count_p<atoi(argv[5])+1; count_p++)
    {
	if(data_part_numbers[count_p].size()<binsize_lower_bound*N_bins)
	{
		observ_data __tmp_observ_data(&(data_part_numbers[count_p]),&(data_sign)); 
		__tmp_observ_data.error_average_calc(); 
		complex average_obs = __tmp_observ_data.average; 
		complex error_obs = __tmp_observ_data.error; 

		complex final_av=average_obs/average_sign.re;

		double final_error_re=sqrt( pow( error_obs.re/average_sign.re  ,2.0) + 
		    pow( average_obs.re *error_sign.re/(average_sign.re*average_sign.re)  ,2.0) );

		double final_error_im=sqrt( pow( error_obs.im/average_sign.re  ,2.0) + 
		pow( average_obs.im *error_sign.re/(average_sign.re*average_sign.re)  ,2.0) );

		fprintf(f_out, "%d\t\t%.15le\t%.15le\t%.15le\t%.15le\n", count_p, final_av.re, final_error_re, final_av.im, final_error_im);
		fprintf(f_outLIN, "%.15le\t%.15le\t%.15le\t%.15le\t\t\t",  final_av.re, final_error_re, final_av.im, final_error_im);
	}
	else
	{
		complex final_av, final_error;
		binning_error_estimation( &(data_part_numbers[count_p]),&(data_sign), &final_av, &final_error);
		
		fprintf(f_out, "%d\t\t%.15le\t%.15le\t%.15le\t%.15le\n", count_p, final_av.re, final_error.re, final_av.im, final_error.im);
		fprintf(f_outLIN, "%.15le\t%.15le\t%.15le\t%.15le\t\t\t", final_av.re, final_error.re, final_av.im, final_error.im);
	}
		
    }

    fclose(f_out);
    
}    
    
    
    return 0;
}

