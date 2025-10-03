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
//parameter 6 - partial or full result in the logs folder. 
//if full - -1
//if partial - this is a positive number indicating how many bins are in each logs subfolder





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
	data_part_numbers=new std::vector<complex>[atoi(argv[5])];
    
    int total_files=0;
    if(atoi(argv[6])<=0)
	total_files=atoi(argv[1]);
    else
	total_files=atoi(argv[1])*atoi(argv[6]);
    
    for(int count_file=0; count_file<total_files; count_file++)
    {
	char filename[1024];
	if(atoi(argv[6])<=0)
	    sprintf(filename, "./logs%d/QMC_data_output_eq_time%d.txt", count_file,atoi(argv[2]));
	else
	{
	    sprintf(filename, "./logs%d/qmc_bin_averages%d_eq_time%d.txt", count_file/atoi(argv[6]), count_file%atoi(argv[6])+1,  atoi(argv[2]));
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
	printf("logs%d  bin%d %.15le %.15le  %.15le   %.15le\n", count_file/atoi(argv[6]), count_file%atoi(argv[6])+1,  current_sign.re, current_sign.im,
		data_observable[atoi(argv[3])-1][atoi(argv[4])-1].at(count_file).re,	data_observable[atoi(argv[3])-1][atoi(argv[4])-1].at(count_file).im );
    

	data_sign.push_back(current_sign);
    }



    if(atoi(argv[5])>0)
    {
    for(int count_file=0; count_file<total_files; count_file++)
    {
	char filename[1024];
	if(atoi(argv[6])<=0)
	    sprintf(filename, "./logs%d/QMC_data_output_part_numbers.txt", count_file);
	else
	{
	    sprintf(filename, "./logs%d/qmc_bin_averages%d_part_numbers.txt", count_file/atoi(argv[6]), count_file%atoi(argv[6])+1);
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

	for(int count_p=0; count_p<atoi(argv[5]); count_p++)
	{
	    complex current_obs;
	    fscanf(file_in, "%d%d%le%le%le%le", 
		&buffer_int, &buffer_int, &(current_obs.re), &buffer_double, &(current_obs.im), &buffer_double );
	
	    data_part_numbers[count_p].push_back(current_obs);
	}
	fclose(file_in);
	
	if(count_file%1==0)
	printf("logs%d bin%d  %.15le %.15le  %.15le   %.15le\n",   count_file/atoi(argv[6]), count_file%atoi(argv[6])+1, current_sign.re, current_sign.im,
		data_part_numbers[atoi(argv[5])-1].at(count_file).re, 	data_part_numbers[atoi(argv[5])-1].at(count_file).im );
    }
    }

{    
    char filename[1024];
    sprintf(filename, "./QMC_data_output_eq_time%d.txt",atoi(argv[2]));
    FILE* f_out=fopen(filename, "w");

    observ_data __tmp_sign_data(&(data_sign)); 
    __tmp_sign_data.error_average_calc(); 
    complex average_sign = __tmp_sign_data.average; 
    complex error_sign = __tmp_sign_data.error; 

    fprintf(f_out, "#av_sign.re=%.15le +- %.15le\n", average_sign.re, error_sign.re);
    fprintf(f_out, "#av_sign.im=%.15le +- %.15le\n", average_sign.im, error_sign.im);

    for(int count_k1=0; count_k1<atoi(argv[3]); count_k1++)
    for(int count_k2=0; count_k2<atoi(argv[4]); count_k2++)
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
    }

    fclose(f_out);
}
if(atoi(argv[5])>0)
{    
    char filename[1024];
    sprintf(filename, "./QMC_data_output_part_numbers.txt");
    FILE* f_out=fopen(filename, "w");

    observ_data __tmp_sign_data(&(data_sign)); 
    __tmp_sign_data.error_average_calc(); 
    complex average_sign = __tmp_sign_data.average; 
    complex error_sign = __tmp_sign_data.error; 

    fprintf(f_out, "#av_sign.re=%.15le +- %.15le\n", average_sign.re, error_sign.re);
    fprintf(f_out, "#av_sign.im=%.15le +- %.15le\n", average_sign.im, error_sign.im);

    for(int count_p=0; count_p<atoi(argv[5]); count_p++)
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
    }

    fclose(f_out);
    
}    
    
    
    return 0;
}

