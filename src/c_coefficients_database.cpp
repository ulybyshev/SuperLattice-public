#include "c_coefficients_database.h"

C_coefficients_database::C_coefficients_database()
{
	index=NULL;
	flag_computed=NULL;
	coefficient_up_down=NULL;coefficient_up=NULL;coefficient_down=NULL;

	ZM=NULL;
	SC=NULL;
	full_number_elements=0;
	number_computed_elements=0;
	current_array_size=0;
	flag_initialized=false;

	count_from_memory=0.0;
	count_total=0.0;
	
	no_save_data=false;
}


void C_coefficients_database::format(zero_modes* ZM_in, scattering_states* SC_in)
{
	ZM=ZM_in;
	SC=SC_in;

	N_m=SC->number_modes_minus_up+ZM->number_modes+SC->number_modes_plus_up;
	N_p=(N_m*(N_m+1))/2;
	full_number_elements=N_p*N_p;

	index=new unsigned long int[full_number_elements];
	flag_computed=(bool*) calloc(full_number_elements, sizeof(bool));
	coefficient_up_down=new complex [N_p];
	coefficient_up=new complex [N_p];
	coefficient_down=new complex [N_p];

	number_computed_elements=0;
	current_array_size=N_p;
	flag_initialized=true;

	count_from_memory=0.0;
	count_total=0.0;

	no_save_data=false;
}

C_coefficients_database::~C_coefficients_database()
{
	if(flag_initialized)
	{
		delete[] index;
		free(flag_computed);
		delete[] coefficient_up_down;
		delete[] coefficient_up;
		delete[] coefficient_down;

	}
}

void C_coefficients_database::increase_size()
{
	current_array_size+=N_p;
	complex* coefficient_up_down_new=new complex[current_array_size];
	complex* coefficient_up_new=new complex[current_array_size];
	complex* coefficient_down_new=new complex[current_array_size];

	for(unsigned long int i=0;i<number_computed_elements;i++)
	{
		coefficient_up_down_new[i]=coefficient_up_down[i];
		coefficient_up_new[i]=coefficient_up[i];
		coefficient_down_new[i]=coefficient_down[i];
	}
	delete[]coefficient_up;
	delete[]coefficient_down;
	delete[]coefficient_up_down;

	coefficient_up_down=coefficient_up_down_new;
	coefficient_up=coefficient_up_new;
	coefficient_down=coefficient_down_new;
}

unsigned long int C_coefficients_database::unique_index(signed char* flags, short int* indexes)
{
	int indexes_int[4];
	int flags_int[4];
	for(int i=0;i<=3;i++)
	{
		indexes_int[i]=indexes[i];
		flags_int[i]=flags[i];
	}
	return unique_index(flags_int, indexes_int);
}


unsigned long int C_coefficients_database::unique_index(int* flags, int* indexes)
{
	unsigned long int full_index[4];
	for(int i=0;i<4;i++)
	{
		if(flags[i]==-1)
			full_index[i]=indexes[i];
		else if (flags[i]==0)
			full_index[i]=SC->number_modes_minus_up+indexes[i];
		else
			full_index[i]=SC->number_modes_minus_up+ZM->number_modes+indexes[i];
	}
	if(full_index[0]>full_index[1])
	{
		unsigned long int buffer=full_index[0];
		full_index[0]=full_index[1];
		full_index[1]=buffer;
	}
	if(full_index[2]>full_index[3])
	{
		unsigned long int buffer=full_index[2];
		full_index[2]=full_index[3];
		full_index[3]=buffer;
	}
	unsigned long int pair1=N_m*full_index[0]-(full_index[0]*(full_index[0]-1))/2 + full_index[1]-full_index[0];
	unsigned long int pair2=N_m*full_index[2]-(full_index[2]*(full_index[2]-1))/2 + full_index[3]-full_index[2];

	return N_p*pair1 + pair2;
}

complex C_coefficients_database::compute_from_database(signed char* flags,short int* indexes, int spin_structure, double alpha)
{
	int indexes_int[4];
	int flags_int[4];
	for(int i=0;i<=3;i++)
	{
		indexes_int[i]=indexes[i];
		flags_int[i]=flags[i];
	}
	return compute_from_database(flags_int, indexes_int, spin_structure,  alpha);
}



complex C_coefficients_database::compute_from_database(int* flags, int* indexes, int spin_structure, double alpha)
{

	if(!no_save_data)
	{
	    if(count_total>1000.0)
	    {
		count_total=0.0;
		count_from_memory=0.0;
	    }
	    count_total+=1.0;
	}

	unsigned long int index_argument=unique_index(flags, indexes);

	complex result;

	if(!flag_computed[index_argument])
	{
	    if(!no_save_data)
	    {
		complex result_up_down, result_up, result_down;
    		result_up_down=C_coefficient_nn(ZM, SC, indexes, flags, alpha);
    		result_up=C_coefficient_spin_nn(ZM, SC, indexes, flags, true, alpha);
    		result_down=C_coefficient_spin_nn(ZM, SC, indexes, flags, false, alpha);

		if(number_computed_elements>=current_array_size)
		    increase_size();


		coefficient_up_down[number_computed_elements]=result_up_down;
		coefficient_up[number_computed_elements]=result_up;
		coefficient_down[number_computed_elements]=result_down;

	        index[index_argument]=number_computed_elements;
		flag_computed[index_argument]=true;
		number_computed_elements++;

    		if(spin_structure==0)
        	    result=result_up_down;
    		else if (spin_structure==1)
        	    result=result_up;
    		else if (spin_structure==-1)
        	    result=result_down;
    		else
        	    result=0.0;
	    }
	    else
	    {
    		if(spin_structure==0)
        	    result=C_coefficient_nn(ZM, SC, indexes, flags, alpha);
    		else if (spin_structure==1)
        	    result=C_coefficient_spin_nn(ZM, SC, indexes, flags, true, alpha);
    		else if (spin_structure==-1)
        	    result=C_coefficient_spin_nn(ZM, SC, indexes, flags, false, alpha);
    		else
        	    result=0.0;
	    }
	}
	else
	{
	    if(!no_save_data)
	        count_from_memory+=1.0;

    	    if(spin_structure==0)
        	result=coefficient_up_down[index[index_argument]];
    	    else if (spin_structure==1)
        	result=coefficient_up[index[index_argument]];
    	    else if (spin_structure==-1)
        	result=coefficient_down[index[index_argument]];
    	    else
        	result=0.0;


	}



    return result;
}

void C_coefficients_database::print_statistics(FILE* file_out)
{
    fprintf(file_out, "count_total=%.5le\t count_from_memory=%.5le\t ratio=%.5le\t", count_total, count_from_memory, count_from_memory/count_total);
}




C_coefficients_database  Global_C_database;
