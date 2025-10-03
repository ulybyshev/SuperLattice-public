#ifndef   __SUPER_A_ED_F
#define   __SUPER_A_ED_F
#include "zero_modes.h"
#include "scattering_states.h"
#include "c_coefficients.h"
//OMP parallelization in coefficients and here in the functions related to ED is nested and probably incompatible with each other
#ifdef __OPENMP_USAGE
#define _MAX_THREADS_ED 8
#endif
#include "analytical_ED_vector_state.h"
#include "analytical_ED_operator.h"
#include<typeinfo> 

unsigned long long int two_ferm_index(int N1, int N2, int L, bool N2_equal_N1);
void two_ferm_index_restore(unsigned long long int index, int* N1, int* N2, int L, bool N2_equal_N1);


//computes global index of a basis vector assuming up to two holes in Dira sea, up to two electrons in upper band and any possible state for the zero modes
//also, number of spin-up and spin-down states in both lower and upper band is the same
unsigned long long int basis_vector_diracsea_index(basis_vector_state* alpha_vec, zero_modes* ZM, scattering_states* SC);
//restoration of the basis_vector_state from the general index
basis_vector_state basis_vector_diracsea_restore(unsigned long long int index_full, zero_modes* ZM, scattering_states* SC);


//operators only act on |ket-> vectors 
template<class quantum_operator>
void fast_multiplication (general_vector_state_analytic* result_vector, quantum_operator* S, general_vector_state* alpha_vec,zero_modes* ZM, scattering_states* SC, int operational_mode=0)
{
    bool flag_compute_basis=true;
    bool flag_save_real_index=true;
    if(operational_mode==0)
    {
        flag_compute_basis=true;
        flag_save_real_index=true;
    }
    if(operational_mode==1)
    {
        flag_compute_basis=false;
        flag_save_real_index=true;
    }
    if(operational_mode==2)
    {
        flag_compute_basis=false;
        flag_save_real_index=false;
    }
    if(operational_mode==3)
    {
        flag_compute_basis=true;
        flag_save_real_index=false;
    }


    static int N_call=0;    
    FILE* test_log;
    if(N_call==0)
        test_log=fopen_my("indexing_log.txt", "w");
    else
        test_log=fopen_my("indexing_log.txt", "a");

    fprintf(test_log, "\n----------Ncall=%d----------\n operational_mode=%d\n", N_call, operational_mode);fflush(test_log);
    //number of states in vectors
    unsigned long long int max_index_upper=1+2*SC->number_modes_plus_up+3*(SC->number_modes_plus_up*( SC->number_modes_plus_up-1))/2+(SC->number_modes_plus_up*( SC->number_modes_plus_up+1))/2;
    unsigned long long int max_index_lower=1+2*SC->number_modes_minus_up+3*(SC->number_modes_minus_up*( SC->number_modes_minus_up-1))/2+(SC->number_modes_minus_up*( SC->number_modes_minus_up+1))/2;
    unsigned long long int space0_size=1;
    for(long int i=0;i<2*ZM->number_modes;i++)
    {
        space0_size*=2;
    }
    unsigned long long int maximal_number_elements=max_index_lower*max_index_upper*space0_size;
    N_call++;
    fprintf(test_log, "max_index_upper=%llu max_index_lower=%llu space0_size=%llu maximal_number_elements=%llu \n",
        max_index_upper, max_index_lower, space0_size, maximal_number_elements);fflush(test_log);

    delete[] result_vector->basis_coefficients;
    if(flag_compute_basis)
        delete[] result_vector->basis_vectors;
    unsigned long long int vector_dim_step;
    if(maximal_number_elements>10000)
	   vector_dim_step=maximal_number_elements/1000;
    else
	   vector_dim_step=100;
    result_vector->current_space_dim=vector_dim_step;
    result_vector->flag_conjugate=false;
    result_vector->basis_coefficients=new linear_combination_C[result_vector->current_space_dim];
    if(flag_compute_basis)
        result_vector->basis_vectors=new basis_vector_state[result_vector->current_space_dim];

  
    result_vector->fast_arrays_init=true;
    free(result_vector->real_index);
    free(result_vector->full_index);
    free(result_vector->filled);
    result_vector->theoretically_maximal_dim=maximal_number_elements;
    
    result_vector->real_index=(unsigned long long int*) calloc(result_vector->theoretically_maximal_dim, sizeof(unsigned long long int));
    result_vector->filled=(bool*) calloc(result_vector->theoretically_maximal_dim, sizeof(bool));
    result_vector->full_index=(unsigned long long int*) calloc(result_vector->current_space_dim, sizeof(unsigned long long int));


    unsigned long long int real_dimensionality=0; 
   for(unsigned long long int count_op_term=0;count_op_term<S->number_terms;count_op_term++)
   {
        for(unsigned long long int count_vec_term=0;count_vec_term<alpha_vec->current_space_dim;count_vec_term++)
        {
            complex current_phase_factor=0.0;
            basis_vector_state current_basis_vector=alpha_vec->basis_vectors[count_vec_term];
            int current_res=elementary_action (&(S->list_terms[count_op_term]), &current_basis_vector,  &current_phase_factor);
            if(current_res>0)
            {

                unsigned long long int global_index=basis_vector_diracsea_index(&current_basis_vector, ZM, SC);
         
                if(result_vector->filled[global_index])
                {
                    unsigned long long int real_index=result_vector->real_index[global_index];
                    result_vector->basis_coefficients[real_index]=result_vector->basis_coefficients[real_index] + current_phase_factor * alpha_vec->basis_coefficients[count_vec_term] * S->return_coefficient(count_op_term);
                }
                else
                {
                    unsigned long long int real_index=real_dimensionality;
                    if(real_index>=result_vector->current_space_dim)
                    {   
                        linear_combination_C* basis_coefficients_buffer=new linear_combination_C[result_vector->current_space_dim+vector_dim_step];
                        basis_vector_state* basis_vectors_buffer;
                        if(flag_compute_basis)
                            basis_vectors_buffer=new basis_vector_state[result_vector->current_space_dim+vector_dim_step];
                        unsigned long long int* full_index_buffer=(unsigned long long int*) calloc(result_vector->current_space_dim+vector_dim_step, sizeof(unsigned long long int) );
                        for(unsigned long long int count_previous=0; count_previous<result_vector->current_space_dim; count_previous++)
                      {
                            basis_coefficients_buffer[count_previous]=result_vector->basis_coefficients[count_previous];
                            if(flag_compute_basis)
                                basis_vectors_buffer[count_previous]=result_vector->basis_vectors[count_previous];
                            full_index_buffer[count_previous]=result_vector->full_index[count_previous];
                        }
                        delete[] result_vector->basis_coefficients;
                        if(flag_compute_basis)
                            delete[] result_vector->basis_vectors;
                        free(result_vector->full_index);

                        result_vector->basis_coefficients=basis_coefficients_buffer;
                        if(flag_compute_basis)
                            result_vector->basis_vectors=basis_vectors_buffer;
                        result_vector->full_index=full_index_buffer;

                        result_vector->current_space_dim+=vector_dim_step;
                     
                    }
                    result_vector->basis_coefficients[real_index]=current_phase_factor * alpha_vec->basis_coefficients[count_vec_term] * S->return_coefficient(count_op_term);
                    if(flag_compute_basis)
                        result_vector->basis_vectors[real_index]=current_basis_vector;
                    result_vector->real_index[global_index]=real_index;
                    result_vector->filled[global_index]=true;
                    result_vector->full_index[real_index]=global_index;
                    real_dimensionality++;
                   
                }

            }
        }
   } 
    result_vector->current_space_dim=real_dimensionality;
      
   
    if(!flag_save_real_index)
    {
        free(result_vector->real_index);
        result_vector->real_index=(unsigned long long int*) calloc(1, sizeof(unsigned long long int));
    }
   fclose(test_log);


}


//assuming that alpha_vec is eigenvector of operator S
template<class quantum_operator>
double fast_multiplication_Q (quantum_operator* S, basis_vector_state* alpha_vec,zero_modes* ZM, scattering_states* SC, double alpha)
{
#ifndef __OPENMP_USAGE
    double result=0.0;
    basis_vector_state buffer_vector=*alpha_vec;
    for(unsigned long long int count_op_term=0;count_op_term<S->number_terms;count_op_term++)
    {
            complex current_phase_factor=0.0;
            int current_res=elementary_action_Q (&(S->list_terms[count_op_term]), &buffer_vector,  &current_phase_factor);
            if(current_res>0)
            {
                if(_ED_numerical)
                    result+=current_phase_factor.re;
                else
                    result+=(current_phase_factor*S->compute_coefficient(count_op_term, ZM, SC, alpha)).re;
            }
    } 
    return result;
#endif
#ifdef __OPENMP_USAGE
    double result=0.0;
    int thread_number;
    double result_thread[_MAX_THREADS_ED];
    if(S->number_terms>=_MAX_THREADS_ED)
	thread_number=_MAX_THREADS_ED;
    else
	thread_number=S->number_terms;
    omp_set_num_threads(thread_number);
#pragma omp parallel
{
    int current_thread=omp_get_thread_num();
    result_thread[current_thread]=0.0;
    unsigned long long int block_start=current_thread*(S->number_terms/thread_number);
    unsigned long long int block_end= (current_thread!=thread_number-1) ? (current_thread+1)*(S->number_terms/thread_number) : S->number_terms;
    basis_vector_state buffer_vector=*alpha_vec;
    for(unsigned long long int count_op_term=block_start;count_op_term<block_end;count_op_term++)
    {
            complex current_phase_factor=0.0;
            int current_res=elementary_action_Q (&(S->list_terms[count_op_term]), &buffer_vector,  &current_phase_factor);
            if(current_res>0)
            {
                if(_ED_numerical)
                    result_thread[current_thread]+=current_phase_factor.re;
                else
                    result_thread[current_thread]+=(current_phase_factor*S->compute_coefficient(count_op_term, ZM, SC, alpha)).re;
            }
    }
} 
    for(int i=0; i<thread_number;i++)
    {
	result+=result_thread[i];
    }
    return result;
#endif
}


#endif


