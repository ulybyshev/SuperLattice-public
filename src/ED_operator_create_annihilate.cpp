#include "exact_diagonalization/operator_create_annihilate.h"

operator_create_annihilate::operator_create_annihilate (long int index_site_in,bool spin_in, bool flag_conjugate_in)
{
  	index_site=index_site_in;
   	spin=spin_in;
   	flag_conjugate=flag_conjugate_in;
}
operator_create_annihilate::~operator_create_annihilate()
{;}

void operator_create_annihilate::print_operator(FILE* file_out)
{
	if(file_out!=NULL)
	{
		fprintf(file_out,"a^%c_x%hd_%c", flag_conjugate ?'+':'-',index_site,spin ? 'u' : 'd');
	}
	else
	{
		printf("a^%c_x%hd_%c", flag_conjugate ?'+':'-',index_site,spin ? 'u' : 'd');
	}
}

 
int elementary_action (operator_create_annihilate* a, basis_vector_state* alpha, double* phase_factor, basis_vector_state* result)
{


	if(alpha->flag_conjugate || a->index_site<0 || a->index_site>=alpha->N_sites || alpha->N_sites!=result->N_sites)
	{
		*phase_factor=0.0;
		return -2;
	}
	if(a->flag_conjugate)//creation
	{
//for fast binary arrays
	__my_int_type unit=1;
    int fast_arrays_count=a->index_site/alpha->fast_arrays_type_bitsize;
    int fast_arrays_bitcount=a->index_site%alpha->fast_arrays_type_bitsize;
////
		bool alpha_spin_up=alpha->n_part_from_arrays(a->index_site, true);
		bool alpha_spin_down=alpha->n_part_from_arrays(a->index_site, false);

		if(a->spin && alpha_spin_up)
		{
			*phase_factor=0.0;
			return -1;
		}
		else if(a->spin && !alpha_spin_up)
		{
			*phase_factor=alpha->phase_factor(a->index_site, a->spin);
			*result=*alpha;
			
//for fast binary arrays
			unit=unit<<fast_arrays_bitcount;
			result->binary_arrays_spin_up[fast_arrays_count]=result->binary_arrays_spin_up[fast_arrays_count] | unit;
////			
			result->N_spin_up++;
			return 1;
		}
		else if(!a->spin && alpha_spin_down)
		{
			*phase_factor=0.0;
			return -1;
		}
		else 
		{
			*phase_factor=alpha->phase_factor(a->index_site, a->spin);
			*result=*alpha;
			
//for fast binary arrays
			unit=unit<<fast_arrays_bitcount;
			result->binary_arrays_spin_down[fast_arrays_count]=result->binary_arrays_spin_down[fast_arrays_count] | unit;
////
			result->N_spin_down++;
			return 1;
		}
	}
	else
	{
//for fast binary arrays
	__my_int_type unit=1;
    int fast_arrays_count=a->index_site/alpha->fast_arrays_type_bitsize;
    int fast_arrays_bitcount=a->index_site%alpha->fast_arrays_type_bitsize;
////
		bool alpha_spin_up=alpha->n_part_from_arrays(a->index_site, true);
		bool alpha_spin_down=alpha->n_part_from_arrays(a->index_site, false);

		if(a->spin && alpha_spin_up)
		{
			*phase_factor=alpha->phase_factor(a->index_site, a->spin);
			*result=*alpha;
			
//for fast binary arrays
			unit=unit<<fast_arrays_bitcount;
			result->binary_arrays_spin_up[fast_arrays_count]=result->binary_arrays_spin_up[fast_arrays_count] ^ unit;
////
			result->N_spin_up--;
			return 1;
		} 
		else if(a->spin && !alpha_spin_up)
		{
			*phase_factor=0.0;
			return -1;
		}
		else if(!a->spin && alpha_spin_down)
		{
			*phase_factor=alpha->phase_factor(a->index_site, a->spin);
			*result=*alpha;
		
//for fast binary arrays
			unit=unit<<fast_arrays_bitcount;
			result->binary_arrays_spin_down[fast_arrays_count]=result->binary_arrays_spin_down[fast_arrays_count] ^ unit;
////
			result->N_spin_down--;
			return 1;
		} 
		else 
		{
			*phase_factor=0.0;
			return -1;
		}
	}
}



int elementary_action (operator_create_annihilate* a, basis_vector_state* alpha, int* phase_factor)
{

	if(alpha->flag_conjugate || a->index_site<0 || a->index_site>=alpha->N_sites)
	{
		*phase_factor=0;
		return -2;
	}
	if(a->flag_conjugate)//creation
	{
		bool alpha_spin_up=alpha->n_part_from_arrays(a->index_site, true);
		bool alpha_spin_down=alpha->n_part_from_arrays(a->index_site, false);
		if(a->spin && alpha_spin_up)
		{
			*phase_factor=0;
			return -1;
		}
		else if(a->spin && !alpha_spin_up)
		{
			if(alpha->phase_factor(a->index_site, a->spin)>0)
				*phase_factor=1;
			else
				*phase_factor=-1;	

			
			{
//for fast binary arrays
				__my_int_type unit=1;
    			int fast_arrays_count=a->index_site/alpha->fast_arrays_type_bitsize;
   				int fast_arrays_bitcount=a->index_site%alpha->fast_arrays_type_bitsize;

				unit=unit<<fast_arrays_bitcount;
				alpha->binary_arrays_spin_up[fast_arrays_count]=alpha->binary_arrays_spin_up[fast_arrays_count] | unit;
////			
				alpha->N_spin_up++;
			}
			return 1;
		}
		else if(!a->spin && alpha_spin_down)
		{
			*phase_factor=0;
			return -1;
		}
		else 
		{
			if(alpha->phase_factor(a->index_site, a->spin)>0)
				*phase_factor=1;
			else
				*phase_factor=-1;	
//for fast binary arrays
			
			{
				__my_int_type unit=1;
    			int fast_arrays_count=a->index_site/alpha->fast_arrays_type_bitsize;
    			int fast_arrays_bitcount=a->index_site%alpha->fast_arrays_type_bitsize;

				unit=unit<<fast_arrays_bitcount;
				alpha->binary_arrays_spin_down[fast_arrays_count]=alpha->binary_arrays_spin_down[fast_arrays_count] | unit;
////
				alpha->N_spin_down++;
			}
			return 1;
		}
	}
	else
	{
		bool alpha_spin_up=alpha->n_part_from_arrays(a->index_site, true);
		bool alpha_spin_down=alpha->n_part_from_arrays(a->index_site, false);
	
		if(a->spin && alpha_spin_up)
		{
			if(alpha->phase_factor(a->index_site, a->spin)>0)
				*phase_factor=1;
			else
				*phase_factor=-1;	
//for fast binary arrays
			
			{
				__my_int_type unit=1;
    			int fast_arrays_count=a->index_site/alpha->fast_arrays_type_bitsize;
   				 int fast_arrays_bitcount=a->index_site%alpha->fast_arrays_type_bitsize;

				unit=unit<<fast_arrays_bitcount;
				alpha->binary_arrays_spin_up[fast_arrays_count]=alpha->binary_arrays_spin_up[fast_arrays_count] ^ unit;
////
				alpha->N_spin_up--;
			}
			return 1;
		} 
		else if(a->spin && !alpha_spin_up)
		{
			*phase_factor=0;
			return -1;
		}
		else if(!a->spin && alpha_spin_down)
		{
			if(alpha->phase_factor(a->index_site, a->spin)>0)
				*phase_factor=1;
			else
				*phase_factor=-1;	
			
			{
//for fast binary arrays
				__my_int_type unit=1;
    			int fast_arrays_count=a->index_site/alpha->fast_arrays_type_bitsize;
    			int fast_arrays_bitcount=a->index_site%alpha->fast_arrays_type_bitsize;

				unit=unit<<fast_arrays_bitcount;
				alpha->binary_arrays_spin_down[fast_arrays_count]=alpha->binary_arrays_spin_down[fast_arrays_count] ^ unit;
////
				alpha->N_spin_down--;
			}
			return 1;
		} 
		else 
		{
			*phase_factor=0;
			return -1;
		}
	}
}


operator_create_annihilate operator_create_annihilate::operator~()
{
	operator_create_annihilate result;
	result=*this;
	result.flag_conjugate=!result.flag_conjugate;
	return result;
}

general_vector_state operator *(operator_create_annihilate a, general_vector_state alpha)
{
	if(alpha.flag_conjugate)
	{
		basis_vector_state vacuum;
		general_vector_state result(0.0,vacuum);
		return result;
	}
	bool flag_update=false;

	complex* result_coefficients=(complex*) calloc(alpha.current_space_dim,sizeof(complex));
	basis_vector_state* result_basis_vectors=new basis_vector_state[alpha.current_space_dim];
	long int index_global=0;

	for(long int i=0;i<alpha.current_space_dim;i++)
	{
		double phase_factor;
		basis_vector_state current_basis_vector;
		int result_action=elementary_action(&a,&alpha.basis_vectors[i], &phase_factor, &current_basis_vector);
		if(result_action<0)
			continue;
		else
		{
			if(!flag_update)
			{
				result_coefficients[index_global]=alpha.basis_coefficients[i]*phase_factor;
				result_basis_vectors[index_global]=current_basis_vector;
				flag_update=true;
				index_global=1;
			}
			else
			{
				result_coefficients[index_global]=alpha.basis_coefficients[i]*phase_factor;
				result_basis_vectors[index_global]=current_basis_vector;
				index_global++;
			}
		}
	}

	general_vector_state result;

	if(index_global>0)
	{
	        result=general_vector_state(result_coefficients,result_basis_vectors,index_global);
	}
	else
	{
		result_coefficients[0]=0.0;
		result_basis_vectors[0]=alpha.basis_vectors[0];
		result=general_vector_state(result_coefficients,result_basis_vectors,1);
	}
	free(result_coefficients);
	delete[] result_basis_vectors;
	return result;
}


general_vector_state operator *(operator_create_annihilate a, basis_vector_state alpha)
{
	return a*general_vector_state(1.0,alpha);
}


bool operator == (operator_create_annihilate a,operator_create_annihilate b)
{
	if(a.index_site==b.index_site && a.spin==b.spin && a.flag_conjugate==b.flag_conjugate)
	{
		return true;
	}
	else return false;
}


