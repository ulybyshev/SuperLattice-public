#include "analytical_ED_vector_state.h"



general_vector_state_analytic::general_vector_state_analytic (bool flag_conjugate_in)
{
    current_space_dim=1;
    flag_conjugate=flag_conjugate_in;
    basis_coefficients=new linear_combination_C[1];
    basis_vectors=new basis_vector_state[1];
    basis_vectors[0].flag_conjugate=flag_conjugate;


    fast_arrays_init=false;
    theoretically_maximal_dim=1;
    real_index=(unsigned long long int*) calloc(1, sizeof(unsigned long long int));
    filled=(bool*) calloc(1, sizeof(bool));
    full_index=(unsigned long long int*) calloc(1, sizeof(unsigned long long int));
}
general_vector_state_analytic::general_vector_state_analytic (linear_combination_C coefficient_in, basis_vector_state vector_in)
{
    current_space_dim=1;
    flag_conjugate=vector_in.flag_conjugate;
    basis_coefficients=new linear_combination_C[1];
    basis_coefficients[0]=coefficient_in;
    basis_vectors=new basis_vector_state[1];
    basis_vectors[0]=vector_in;


    fast_arrays_init=false;
    theoretically_maximal_dim=1;
    real_index=(unsigned long long int*) calloc(1, sizeof(unsigned long long int));
    filled=(bool*) calloc(1, sizeof(bool));
    full_index=(unsigned long long int*) calloc(1, sizeof(unsigned long long int));
}

general_vector_state_analytic::general_vector_state_analytic (linear_combination_C* coefficient_in, basis_vector_state* vector_in, unsigned long long int current_space_dim_in)
{
    current_space_dim=current_space_dim_in;
    flag_conjugate=vector_in[0].flag_conjugate;
    basis_coefficients=new linear_combination_C[current_space_dim];
    basis_vectors=new basis_vector_state[current_space_dim];

    for(unsigned long long int i=0;i<current_space_dim;i++)
    {
            basis_coefficients[i]=coefficient_in[i];
            basis_vectors[i]=vector_in[i];
    }


    fast_arrays_init=false;
    theoretically_maximal_dim=1;
    real_index=(unsigned long long int*) calloc(1, sizeof(unsigned long long int));
    filled=(bool*) calloc(1, sizeof(bool));
    full_index=(unsigned long long int*) calloc(1, sizeof(unsigned long long int));
}



general_vector_state_analytic::~general_vector_state_analytic()
{
    delete[]basis_coefficients;
    delete[] basis_vectors;
    free(real_index);
    free(full_index);
    free(filled);
}
general_vector_state_analytic::general_vector_state_analytic (const general_vector_state_analytic& A)
{
    current_space_dim=A.current_space_dim;
    flag_conjugate=A.flag_conjugate;

	basis_coefficients=new linear_combination_C[current_space_dim];
    basis_vectors=new basis_vector_state[current_space_dim];
  
    for(unsigned long long int i=0;i<current_space_dim;i++)
    {
	   basis_coefficients[i]=A.basis_coefficients[i];
    }

    for(unsigned long long int i=0;i<current_space_dim;i++)
    {
       basis_vectors[i]=A.basis_vectors[i];
    }

    fast_arrays_init=A.fast_arrays_init;
    if(fast_arrays_init)
    {
        theoretically_maximal_dim=A.theoretically_maximal_dim;
        real_index=(unsigned long long int*) calloc(theoretically_maximal_dim, sizeof(unsigned long long int));
        filled=(bool*) calloc(theoretically_maximal_dim, sizeof(bool));
        full_index=(unsigned long long int*) calloc(current_space_dim, sizeof(unsigned long long int));   
        for(unsigned long long int count_real=0;count_real<theoretically_maximal_dim;count_real++)
        {
            real_index[count_real]=A.real_index[count_real];
            filled[count_real]=A.filled[count_real];
        }
        for(unsigned long long int count_full=0;count_full<current_space_dim;count_full++)
            full_index[count_full]=A.full_index[count_full];
                 
    }
    else
    {
        theoretically_maximal_dim=1;
        real_index=(unsigned long long int*) calloc(1, sizeof(unsigned long long int));
        filled=(bool*) calloc(1, sizeof(bool));
        full_index=(unsigned long long int*) calloc(1, sizeof(unsigned long long int));      
    }
}


void general_vector_state_analytic::print_vector_state_analytic(FILE* file_out)
{
       for(unsigned long long int i=0;i<current_space_dim;i++)
       { 
            basis_coefficients[i].print_combination_C(file_out);
            basis_vectors[i].print_vector_state(file_out);
            if(i!=current_space_dim-1)
            {
            	if(file_out!=NULL)
    			{	
                	fprintf(file_out,"\n");
                }
                else
                {
                	printf("\n");
                }
            }
       }
}



void general_vector_state_analytic::remove_zeros()
{
    linear_combination_C* basis_coefficients_new=new linear_combination_C[current_space_dim];
    basis_vector_state* basis_vectors_new=new basis_vector_state[current_space_dim];
    unsigned long long int current_space_dim_new=0;
    for(unsigned long long int i=0; i<current_space_dim;i++)
    {
        if(fabs(basis_coefficients[i])>__PRECISION_ED)
        {
            basis_vectors_new[current_space_dim_new]=basis_vectors[i];
            basis_coefficients_new[current_space_dim_new]=basis_coefficients[i];
            current_space_dim_new++; 
        }
    }
    delete[] basis_coefficients;
    delete[] basis_vectors;
    if(current_space_dim!=0)
    {
	current_space_dim=current_space_dim_new;
	basis_coefficients=new linear_combination_C[current_space_dim];
	basis_vectors=new basis_vector_state[current_space_dim];
	for(unsigned long long int i=0; i<current_space_dim;i++)
	{
		basis_vectors[i]=basis_vectors_new[i];
		basis_coefficients[i]=basis_coefficients_new[i];
	}
    }
    else
    {
	current_space_dim=1;
	basis_vector_state vacuum;
	basis_coefficients=new linear_combination_C[current_space_dim];
	basis_vectors=new basis_vector_state[current_space_dim];
	basis_vectors[0]=vacuum;
    }
    delete[]basis_coefficients_new;
    delete[] basis_vectors_new;
}

void general_vector_state_analytic::operator = (general_vector_state_analytic A)
{
    delete[]basis_coefficients;
    delete[] basis_vectors;
    current_space_dim=A.current_space_dim;
    flag_conjugate=A.flag_conjugate;

    basis_coefficients=new linear_combination_C[current_space_dim];
    basis_vectors=new basis_vector_state[current_space_dim];
  
    for(unsigned long long int i=0;i<current_space_dim;i++)
    {
       basis_coefficients[i]=A.basis_coefficients[i];
    }

    for(unsigned long long int i=0;i<current_space_dim;i++)
    {
       basis_vectors[i]=A.basis_vectors[i];
    }
}


general_vector_state general_vector_state_analytic::compute(zero_modes* ZM, scattering_states* SC,double alpha)
{
    complex* computed_coefficients=new complex[current_space_dim];
    for(unsigned long long int i=0; i<current_space_dim;i++)
    {
        computed_coefficients[i]=this->basis_coefficients[i].compute(ZM,SC,alpha);
    }
    general_vector_state result(computed_coefficients, this->basis_vectors, current_space_dim);
    delete[] computed_coefficients;
    return result;
}






