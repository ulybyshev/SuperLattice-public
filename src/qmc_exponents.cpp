#include "QMC/exp_operators.h"

template class individual_exponent<complex>;
template class individual_exponent<double>;

template class full_exponent<complex>;
template class full_exponent<double>;


template <class field_type>
individual_exponent<field_type>::individual_exponent(const individual_exponent<field_type>& source)
{
	flag_diagonal=source.flag_diagonal;
	coefficient=source.coefficient;
	M_element=source.M_element;
	m1=source.m1;
	m2=source.m2;
	Phi_M=phase(M_element);
	abs_M=fabs(M_element);
}


template <class field_type>
individual_exponent<field_type>& individual_exponent<field_type>::operator=(const individual_exponent<field_type>& source)
{
	if(this != &source)
	{
		flag_diagonal=source.flag_diagonal;
		coefficient=source.coefficient;
		M_element=source.M_element;
		m1=source.m1;
		m2=source.m2;
		Phi_M=phase(M_element);
		abs_M=fabs(M_element);
	}
	return *this;
}


template <class field_type>
individual_exponent<field_type>::~individual_exponent()
{;}

template <class field_type>
void individual_exponent<field_type>::GF_evolution(complex_square_dense_matrix* GF, field_type current_field)
{;
	
	if(!flag_diagonal)
	{
		complex epsilon=exp(coefficient*current_field*abs_M);
		complex mult1=0.5*(epsilon+1.0/epsilon);
		complex mult2=0.5*(epsilon-1.0/epsilon);
		complex im1(0.0,1.0);
		complex phase_current=exp(im1*Phi_M);
		complex phase_current_m=exp(-im1*Phi_M);


#ifdef __DEBUG_CHECKS
//for debug purposes
complex_square_dense_matrix GF_old(GF->size);
GF_old=*GF;
#endif

int number_parallel_threads_local=preferrable_number_threads_linalg(GF->size, 4);
parallel_for(GF->size, number_parallel_threads_local, [&](int p) {
			complex X_m2=GF->get_element(p,m2)*mult1+GF->get_element(p,m1)*mult2*phase_current;
			complex X_m1=GF->get_element(p,m2)*mult2*phase_current_m+GF->get_element(p,m1)*mult1;
			GF->set_element(p,m1,X_m1);
			GF->set_element(p,m2,X_m2);
});
		//so template is called for lambda function which captures all external variables by reference[&]
parallel_for(GF->size, number_parallel_threads_local, [&](int q) {
			complex X_m2=GF->get_element(m2, q)*mult1 - GF->get_element(m1,q)*mult2*phase_current_m;
			complex X_m1=-GF->get_element(m2, q)*mult2*phase_current+GF->get_element(m1,q)*mult1;
			GF->set_element(m1,q,X_m1);
			GF->set_element(m2,q,X_m2);
});


#ifdef __DEBUG_CHECKS
#include "QMC/qmc_exponents_debug/qmc_exponents_debug_part1.h"	
#endif


	}
	else
	{
		complex d_n = exp(coefficient*current_field*M_element);
		complex d_n1= exp(-coefficient*current_field*M_element);

		int number_parallel_threads_local=preferrable_number_threads_linalg(GF->size, 1);
		parallel_for(GF->size, number_parallel_threads_local, [&](int p) {		
			GF->set_element(p,m1,d_n*GF->get_element(p,m1));
		});

		parallel_for(GF->size, number_parallel_threads_local, [&](int p) {		
			GF->set_element(m1,p,d_n1*GF->get_element(m1,p));
		});

	}
		

}

template <class field_type>
complex individual_exponent<field_type>::R_det(complex_square_dense_matrix* GF, field_type new_field, field_type old_field)
{
	complex res(0.0,0.0);
	complex im1(0.0,1.0);
	complex delta_fields=(new_field-old_field);
	complex sigma=delta_fields*coefficient;
	if(!flag_diagonal)
	{
		complex d_n_1=-0.5*(exp(sigma*abs_M+im1*Phi_M) - exp(-sigma*abs_M+im1*Phi_M) );
		complex d_n_2=-0.5*(exp(sigma*abs_M-im1*Phi_M) - exp(-sigma*abs_M-im1*Phi_M) );
		complex e_n=1.0-0.5*(exp(sigma*abs_M) + exp(-sigma*abs_M) );
		complex g_m1_m2=GF->get_element (m1, m2);
		complex g_m2_m1=GF->get_element (m2, m1);
		complex g_m1_m1=GF->get_element (m1, m1);
		complex g_m2_m2=GF->get_element (m2, m2);
		
		res=(e_n*g_m2_m2+ d_n_2*g_m1_m2+1.0-e_n)*(e_n*g_m1_m1+ d_n_1*g_m2_m1+1.0-e_n) - (e_n*g_m2_m1+ d_n_2*g_m1_m1- d_n_2)*(e_n*g_m1_m2+ d_n_1*g_m2_m2- d_n_1);
#ifdef __DEBUG_CHECKS		
#include "QMC/qmc_exponents_debug/qmc_exponents_debug_part2.h"	
#endif		
		
		//update of the GF
		complex* Psi=new complex[GF->size];
		complex* Phi=new complex[GF->size];

		int number_parallel_threads_local=preferrable_number_threads_linalg(GF->size, 2);
		parallel_for(GF->size, number_parallel_threads_local, [&](int q) {		
			if(q==m2)
			{
				Psi[q]=(GF->get_element (m2, q)-1.0)*e_n+(GF->get_element (m1, q))*d_n_2;
				Phi[q]=(GF->get_element (m2, q)-1.0)*d_n_1+(GF->get_element (m1, q))*e_n;
			}
			else if(q==m1)
			{
				Psi[q]=(GF->get_element (m2, q))*e_n+(GF->get_element (m1, q)-1.0)*d_n_2;
				Phi[q]=(GF->get_element (m2, q))*d_n_1+(GF->get_element (m1, q)-1.0)*e_n;
			}
			else
			{
				Psi[q]=(GF->get_element (m2, q))*e_n+(GF->get_element (m1, q))*d_n_2;
				Phi[q]=(GF->get_element (m2, q))*d_n_1+(GF->get_element (m1, q))*e_n;
			}			
		});


		complex denom=Phi[m2]*Psi[m1]-(1.0+Phi[m1])*(1.0+Psi[m2]);
		
		number_parallel_threads_local=preferrable_number_threads_linalg(GF->size, 2LL*GF->size); //not beneficial to have it parallelized for size 64
		parallel_for(GF->size, number_parallel_threads_local, [&](int p) {		
			complex el1=(GF->get_element (p, m2)*Psi[m1]-GF->get_element (p, m1)*(1.0+Psi[m2]))/denom;
			complex el2=(GF->get_element (p, m2)*(1.0+Phi[m1])-GF->get_element (p, m1)*Phi[m2])/(-denom);

			GF->set_element(p, m1, el1);
			GF->set_element(p, m2, el2);
			for(int q=0; q<GF->size;q++)
			{
				if(q==m1 || q==m2)
					continue;
				complex el=GF->get_element (p, q)-el2*Psi[q] - el1*Phi[q];
				GF->set_element(p, q, el);
			}		
		});


		delete[] Psi;
		delete[] Phi;

#ifdef __DEBUG_CHECKS
#include "QMC/qmc_exponents_debug/qmc_exponents_debug_part3.h"	
#endif		

	}
	else
	{
		complex e_n=1.0-exp(sigma*M_element);
		complex g_m1_m1=GF->get_element (m1, m1);
		res=e_n*g_m1_m1+(1.0-e_n);
		//update of the GF
		complex* X=new complex[GF->size];

		int number_parallel_threads_local=preferrable_number_threads_linalg(GF->size, 1);
		parallel_for(GF->size, number_parallel_threads_local, [&](int q) {		
			if(q==m1)
			{
				X[q]=e_n*(GF->get_element (m1, q)-1.0);
			}
			else
			{
				X[q]=e_n*(GF->get_element (m1, q));
			}
		});


		//attempt to further increase the performance was made through reduction of set-get_element calls and serialization of the iner loop
		complex denom=1.0/(1.0+X[m1]);
		number_parallel_threads_local=preferrable_number_threads_linalg(GF->size,2LL* GF->size);//not beneficial to have it parallelized for size 64
		parallel_for(GF->size, number_parallel_threads_local, [&](int p) {		
			complex current_el=GF->get_element (p, m1)*denom;
			GF->set_element(p,m1,current_el);
	
			
			int index_joint=2*(p*GF->size);
			#pragma omp simd
			for(int q=0; q<GF->size;q++)
			{
					complex update=current_el*X[q];
				 	GF->element[index_joint]-=update.re;
					GF->element[index_joint+1]-=update.im;
					index_joint+=2;
			}
					
			GF->update_element_plus( p , m1 ,current_el*X[m1]);
		});

		delete[] X;
	}
	return res; 
	//return complex(1.0,0.0);
}

template <class field_type>
void individual_exponent<field_type>::matrix_mult_l (complex_square_dense_matrix* mult_result, field_type current_field , const complex_square_dense_matrix* right_multiplier)
{
	if(!flag_diagonal)
	{		
		complex epsilon=exp(coefficient*current_field*abs_M);
		complex mult1=0.5*(epsilon+1.0/epsilon);
		complex mult2=0.5*(epsilon-1.0/epsilon);
		complex im1(0.0,1.0);
		complex phase_current=exp(im1*Phi_M);
		complex phase_current_m=exp(-im1*Phi_M);



		int number_parallel_threads_local=preferrable_number_threads_linalg(right_multiplier->size, 4);
		parallel_for(right_multiplier->size, number_parallel_threads_local, [&](int q) {		
			complex X_m2=right_multiplier->get_element(m2,q)*mult1+right_multiplier->get_element(m1,q)*mult2*phase_current_m;
			complex X_m1=right_multiplier->get_element(m2,q)*mult2*phase_current+right_multiplier->get_element(m1,q)*mult1;
			mult_result->set_element(m1,q,X_m1);
			mult_result->set_element(m2,q,X_m2);
		});

	}
	else
	{
		complex d_n = exp(coefficient*current_field*M_element);
		int number_parallel_threads_local=preferrable_number_threads_linalg(right_multiplier->size, 1);

		parallel_for(right_multiplier->size, number_parallel_threads_local, [&](int p) {		
			mult_result->set_element(m1,p,d_n*right_multiplier->get_element(m1,p));
		});
	}
}


template <class field_type>
void individual_exponent<field_type>::matrix_mult_l (complex_square_dense_matrix* matrix_for_update, field_type current_field)
{
	if(!flag_diagonal)
	{
		complex epsilon=exp(coefficient*current_field*abs_M);
		complex mult1=0.5*(epsilon+1.0/epsilon);
		complex mult2=0.5*(epsilon-1.0/epsilon);
		complex im1(0.0,1.0);
		complex phase_current=exp(im1*Phi_M);
		complex phase_current_m=exp(-im1*Phi_M);

#ifdef __DEBUG_CHECKS
#include "QMC/qmc_exponents_debug/qmc_exponents_debug_part4.h"	
#endif


		int number_parallel_threads_local=preferrable_number_threads_linalg(matrix_for_update->size, 4);
		parallel_for(matrix_for_update->size, number_parallel_threads_local, [&](int q) {		
			complex X_m2=matrix_for_update->get_element(m2,q)*mult1+matrix_for_update->get_element(m1,q)*mult2*phase_current_m;
			complex X_m1=matrix_for_update->get_element(m2,q)*mult2*phase_current+matrix_for_update->get_element(m1,q)*mult1;
			matrix_for_update->set_element(m1,q,X_m1);
			matrix_for_update->set_element(m2,q,X_m2);
		});

#ifdef __DEBUG_CHECKS
#include "QMC/qmc_exponents_debug/qmc_exponents_debug_part5.h"	
#endif
		
	}
	else
	{
		complex d_n = exp(coefficient*current_field*M_element);

		int number_parallel_threads_local=preferrable_number_threads_linalg(matrix_for_update->size, 1);
		parallel_for(matrix_for_update->size, number_parallel_threads_local, [&](int p) {		
			matrix_for_update->set_element(m1,p,d_n*matrix_for_update->get_element(m1,p));
		});

	}
}






template <class field_type>
void individual_exponent<field_type>::matrix_mult_l_inv (complex_square_dense_matrix* mult_result, field_type current_field , const complex_square_dense_matrix* right_multiplier)
{
	if(!flag_diagonal)
	{
	
		complex epsilon=exp(coefficient*current_field*abs_M);
		complex mult1=0.5*(epsilon+1.0/epsilon);
		complex mult2=0.5*(1.0/epsilon-epsilon);
		complex im1(0.0,1.0);
		complex phase_current=exp(im1*Phi_M);
		complex phase_current_m=exp(-im1*Phi_M);

		int number_parallel_threads_local=preferrable_number_threads_linalg(right_multiplier->size,4);
		parallel_for(right_multiplier->size, number_parallel_threads_local, [&](int q) {		
			complex X_m2=right_multiplier->get_element(m2,q)*mult1+right_multiplier->get_element(m1,q)*mult2*phase_current_m;
			complex X_m1=right_multiplier->get_element(m2,q)*mult2*phase_current+right_multiplier->get_element(m1,q)*mult1;
			mult_result->set_element(m1,q,X_m1);
			mult_result->set_element(m2,q,X_m2);
		});

	}
	else
	{
		complex d_n = exp(-coefficient*current_field*M_element);

		int number_parallel_threads_local=preferrable_number_threads_linalg(right_multiplier->size, 1);
		parallel_for(right_multiplier->size, number_parallel_threads_local, [&](int p) {		
			mult_result->set_element(m1,p,d_n*right_multiplier->get_element(m1,p));
		});

	}
}


template <class field_type>
void individual_exponent<field_type>::matrix_mult_l_inv (complex_square_dense_matrix* matrix_for_update, field_type current_field)
{
	if(!flag_diagonal)
	{

		complex epsilon=exp(coefficient*current_field*abs_M);
		complex mult1=0.5*(epsilon+1.0/epsilon);
		complex mult2=0.5*(1.0/epsilon-epsilon);
		complex im1(0.0,1.0);
		complex phase_current=exp(im1*Phi_M);
		complex phase_current_m=exp(-im1*Phi_M);

		int number_parallel_threads_local=preferrable_number_threads_linalg(matrix_for_update->size, 4);
		parallel_for(matrix_for_update->size, number_parallel_threads_local, [&](int q) {		
			complex X_m2=matrix_for_update->get_element(m2,q)*mult1+matrix_for_update->get_element(m1,q)*mult2*phase_current_m;
			complex X_m1=matrix_for_update->get_element(m2,q)*mult2*phase_current+matrix_for_update->get_element(m1,q)*mult1;
			matrix_for_update->set_element(m1,q,X_m1);
			matrix_for_update->set_element(m2,q,X_m2);
		});

	}
	else
	{
		complex d_n = exp(-coefficient*current_field*M_element);
		int number_parallel_threads_local=preferrable_number_threads_linalg(matrix_for_update->size, 1);
		parallel_for(matrix_for_update->size, number_parallel_threads_local, [&](int p) {		
			matrix_for_update->set_element(m1,p,d_n*matrix_for_update->get_element(m1,p));
		});

	}
}




template <class field_type>
void individual_exponent<field_type>::matrix_mult_r (complex_square_dense_matrix* mult_result, const complex_square_dense_matrix* left_multiplier, field_type current_field )
{
	if(!flag_diagonal)
	{
		complex epsilon=exp(coefficient*current_field*abs_M);
		complex mult1=0.5*(epsilon+1.0/epsilon);
		complex mult2=0.5*(epsilon-1.0/epsilon);
		complex im1(0.0,1.0);
		complex phase_current=exp(im1*Phi_M);
		complex phase_current_m=exp(-im1*Phi_M);
		
		int number_parallel_threads_local=preferrable_number_threads_linalg(left_multiplier->size, 4);
		parallel_for(left_multiplier->size, number_parallel_threads_local, [&](int p) {		
			complex X_m2=left_multiplier->get_element(p,m2)*mult1+left_multiplier->get_element(p,m1)*mult2*phase_current;
			complex X_m1=left_multiplier->get_element(p,m2)*mult2*phase_current_m+left_multiplier->get_element(p,m1)*mult1;
			mult_result->set_element(p,m1,X_m1);
			mult_result->set_element(p,m2,X_m2);
		});

	}
	else
	{
		complex d_n = exp(coefficient*current_field*M_element);
		int number_parallel_threads_local=preferrable_number_threads_linalg(left_multiplier->size, 1);
		parallel_for(left_multiplier->size, number_parallel_threads_local, [&](int p) {		
			mult_result->set_element(p,m1,d_n*left_multiplier->get_element(p,m1));
		});

	}
}


template <class field_type>
void individual_exponent<field_type>::matrix_mult_r (complex_square_dense_matrix* matrix_for_update, field_type current_field)
{
	if(!flag_diagonal)
	{
		complex epsilon=exp(coefficient*current_field*abs_M);
		complex mult1=0.5*(epsilon+1.0/epsilon);
		complex mult2=0.5*(epsilon-1.0/epsilon);
		complex im1(0.0,1.0);
		complex phase_current=exp(im1*Phi_M);
		complex phase_current_m=exp(-im1*Phi_M);

		int number_parallel_threads_local=preferrable_number_threads_linalg(matrix_for_update->size, 4);
		parallel_for(matrix_for_update->size, number_parallel_threads_local, [&](int p) {		
			complex X_m2=matrix_for_update->get_element(p,m2)*mult1+matrix_for_update->get_element(p,m1)*mult2*phase_current;
			complex X_m1=matrix_for_update->get_element(p,m2)*mult2*phase_current_m+matrix_for_update->get_element(p,m1)*mult1;
			matrix_for_update->set_element(p,m1,X_m1);
			matrix_for_update->set_element(p,m2,X_m2);
		});

	}
	else
	{
		complex d_n = exp(coefficient*current_field*M_element);
		int number_parallel_threads_local=preferrable_number_threads_linalg(matrix_for_update->size, 1);
		parallel_for(matrix_for_update->size, number_parallel_threads_local, [&](int p) {		
			matrix_for_update->set_element(p,m1,d_n*matrix_for_update->get_element(p,m1));
		});
	}
}





template <class field_type>
void individual_exponent<field_type>::vector_mult(complex_vector_dense* result_vector, field_type current_field,  const complex_vector_dense* right_multiplier)
{
	if(!flag_diagonal)
	{
		complex epsilon=exp(coefficient*current_field*abs_M);
		complex mult1=0.5*(epsilon+1.0/epsilon);
		complex mult2=0.5*(epsilon-1.0/epsilon);
		complex im1(0.0,1.0);
		complex phase_current=exp(im1*Phi_M);
		complex phase_current_m=exp(-im1*Phi_M);


			complex X_m2=right_multiplier->get_element(m2)*mult1+right_multiplier->get_element(m1)*mult2*phase_current_m;
			complex X_m1=right_multiplier->get_element(m2)*mult2*phase_current+right_multiplier->get_element(m1)*mult1;
			result_vector->set_element(m1,X_m1);
			result_vector->set_element(m2,X_m2);
	}
	else
	{
		complex d_n = exp(coefficient*current_field*M_element);

			result_vector->set_element(m1,d_n*right_multiplier->get_element(m1));
		
	}

}

template <class field_type>
void individual_exponent<field_type>::vector_mult(complex_vector_dense* vector_for_update, field_type current_field)
{
	if(!flag_diagonal)
	{
		complex epsilon=exp(coefficient*current_field*abs_M);
		complex mult1=0.5*(epsilon+1.0/epsilon);
		complex mult2=0.5*(epsilon-1.0/epsilon);
		complex im1(0.0,1.0);
		complex phase_current=exp(im1*Phi_M);
		complex phase_current_m=exp(-im1*Phi_M);

		
		
			complex X_m2=vector_for_update->get_element(m2)*mult1+vector_for_update->get_element(m1)*mult2*phase_current_m;
			complex X_m1=vector_for_update->get_element(m2)*mult2*phase_current+vector_for_update->get_element(m1)*mult1;
			vector_for_update->set_element(m1,X_m1);
			vector_for_update->set_element(m2,X_m2);
		
	}
	else
	{
		complex d_n = exp(coefficient*current_field*M_element);
		
			vector_for_update->set_element(m1,d_n*vector_for_update->get_element(m1));
		
	}

}


template <class field_type>
void individual_exponent<field_type>::vector_mult_conj(complex_vector_dense* result_vector, field_type current_field,  const complex_vector_dense* right_multiplier)
{
	if(!flag_diagonal)
	{
		complex epsilon=~exp(coefficient*current_field*abs_M);
		complex mult1=0.5*(epsilon+1.0/epsilon);
		complex mult2=0.5*(epsilon-1.0/epsilon);
		complex im1(0.0,1.0);
		complex phase_current=exp(im1*Phi_M);
		complex phase_current_m=exp(-im1*Phi_M);


			complex X_m2=right_multiplier->get_element(m2)*mult1+right_multiplier->get_element(m1)*mult2*phase_current_m;
			complex X_m1=right_multiplier->get_element(m2)*mult2*phase_current+right_multiplier->get_element(m1)*mult1;
			result_vector->set_element(m1,X_m1);
			result_vector->set_element(m2,X_m2);
	}
	else
	{
		complex d_n = ~exp(coefficient*current_field*M_element);

			result_vector->set_element(m1,d_n*right_multiplier->get_element(m1));
		
	}

}

template <class field_type>
void individual_exponent<field_type>::vector_mult_conj(complex_vector_dense* vector_for_update, field_type current_field)
{
	if(!flag_diagonal)
	{
		complex epsilon=~exp(coefficient*current_field*abs_M);
		complex mult1=0.5*(epsilon+1.0/epsilon);
		complex mult2=0.5*(epsilon-1.0/epsilon);
		complex im1(0.0,1.0);
		complex phase_current=exp(im1*Phi_M);
		complex phase_current_m=exp(-im1*Phi_M);

		
		
			complex X_m2=vector_for_update->get_element(m2)*mult1+vector_for_update->get_element(m1)*mult2*phase_current_m;
			complex X_m1=vector_for_update->get_element(m2)*mult2*phase_current+vector_for_update->get_element(m1)*mult1;
			vector_for_update->set_element(m1,X_m1);
			vector_for_update->set_element(m2,X_m2);
		
	}
	else
	{
		complex d_n = ~exp(coefficient*current_field*M_element);
		
			vector_for_update->set_element(m1,d_n*vector_for_update->get_element(m1));
		
	}

}



template <class field_type>
complex individual_exponent<field_type>::trace(const complex_square_dense_matrix* GF)
{
	if(!flag_diagonal)
	{
		return -GF->get_element(m1,m2)*~M_element - GF->get_element(m2,m1)*M_element;
	}
	else
	{
		return (1.0-GF->get_element(m1,m1))*M_element;
	}
}




template <class field_type>
void individual_exponent<field_type>::print(FILE* log_file)
{
	if(log_file!=NULL)
	{
		fprintf(log_file, "flag_diag=%d  coeff=%.7le + I %.7le   M_el=%.7le + I %.7le  m1=%d m2=%d \n", flag_diagonal,  coefficient.re, coefficient.im, 
			M_element.re, M_element.im, m1,m2);fflush(log_file);
	}
}





template <class field_type>
full_exponent<field_type>::full_exponent(int number_of_exponents_in)
{
	number_of_exponents=number_of_exponents_in;
	exponents=new individual_exponent<field_type>[number_of_exponents];
}


template <class field_type>
full_exponent<field_type>::~full_exponent()
{
	delete[] exponents;
}


template <class field_type>
void full_exponent<field_type>::GF_evolution(complex_square_dense_matrix* GF, field_type current_field)
{
	for(int exp_count=0; exp_count<number_of_exponents;exp_count++)
	{
		exponents[exp_count].GF_evolution(GF, current_field);
	}
}

template <class field_type>
void full_exponent<field_type>::matrix_mult_l (complex_square_dense_matrix* mult_result, field_type current_field ,const complex_square_dense_matrix* right_multiplier)
{
	*mult_result=*right_multiplier;
	for(int exp_count=number_of_exponents-1; exp_count>=0;exp_count--)
	{
		exponents[exp_count].matrix_mult_l (mult_result, current_field);
	}

}




template <class field_type>
void full_exponent<field_type>::matrix_mult_l_inv (complex_square_dense_matrix* mult_result, field_type current_field ,const complex_square_dense_matrix* right_multiplier)
{
	*mult_result=*right_multiplier;
	for(int exp_count=0; exp_count<number_of_exponents;exp_count++)
	{
		exponents[exp_count].matrix_mult_l_inv (mult_result, current_field);
	}

}



template <class field_type>
void full_exponent<field_type>::matrix_mult_r (complex_square_dense_matrix* mult_result,const complex_square_dense_matrix* left_multiplier, field_type current_field )
{
	*mult_result=*left_multiplier;
	for(int exp_count=0; exp_count<number_of_exponents;exp_count++)
	{
		exponents[exp_count].matrix_mult_r (mult_result, current_field);
	}

}

template <class field_type>
void full_exponent<field_type>::vector_mult(complex_vector_dense* vector_out, field_type current_field, const complex_vector_dense* vector_in)
{
	*vector_out=*vector_in;
	for(int exp_count=number_of_exponents-1; exp_count>=0;exp_count--)
	{
		exponents[exp_count].vector_mult (vector_out, current_field);
	}
 
}


template <class field_type>
void full_exponent<field_type>::vector_mult_conj(complex_vector_dense* vector_out, field_type current_field, const complex_vector_dense* vector_in)
{
	*vector_out=*vector_in;
	for(int exp_count=0; exp_count<number_of_exponents;exp_count++)
	{
		exponents[exp_count].vector_mult_conj (vector_out, current_field);
	}
 
}


template <class field_type>
void full_exponent<field_type>::update_attempt (complex* R_det, field_type new_field, field_type old_field, complex_square_dense_matrix* GF)
{
	*R_det=1.0;
	for(int exp_count=0; exp_count<number_of_exponents;exp_count++)
	{
		*R_det=(*R_det)*exponents[exp_count].R_det(GF, new_field, old_field);
		exponents[exp_count].GF_evolution(GF, new_field);
	}
}

template <class field_type>
complex full_exponent<field_type>::full_trace(complex_square_dense_matrix* GF, field_type current_field)
{
	complex res(0.0,0.0);
	for(int exp_count=0; exp_count<number_of_exponents;exp_count++)
	{
		res=res+exponents[exp_count].trace(GF)*exponents[exp_count].coefficient;
		exponents[exp_count].GF_evolution(GF, current_field);
	}
	return res;
}




template <class field_type>
void full_exponent<field_type>::print(FILE* log_file)
{
	if(log_file!=NULL)
	{
		fprintf(log_file, "number_of_exponents=%d\n", number_of_exponents);fflush(log_file);
		for(int exp_count=0; exp_count<number_of_exponents;exp_count++)
		{
			fprintf(log_file, "%d \t ", exp_count);
			exponents[exp_count].print(log_file);
		}

	}
}





