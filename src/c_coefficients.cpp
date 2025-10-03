#include  "c_coefficients.h"


C_coefficient::C_coefficient(int* flags_in, int* indexes_in, bool D_switch_in, int spin_structure_in, bool flag_conjugate_in)
{
	for(int i=0;i<4;i++)
	{
		if(flags_in!=NULL)
		    flags[i]=flags_in[i];
		else
		    flags[i]=0;
		if(indexes_in!=NULL)
		    indexes[i]=indexes_in[i];
		else
		    indexes[i]=0;
	}
	D_switch=D_switch_in;
	spin_structure=spin_structure_in;
	flag_conjugate=flag_conjugate_in;
}


C_coefficient::C_coefficient(const C_coefficient& A)
{
	for(int i=0;i<4;i++)
	{
		flags[i]=A.flags[i];
		indexes[i]=A.indexes[i];
	}
	D_switch=A.D_switch;
	spin_structure=A.spin_structure;
	flag_conjugate=A.flag_conjugate;
}
C_coefficient::~C_coefficient()
{;}

void C_coefficient::operator = (C_coefficient A)
{
	for(int i=0;i<4;i++)
	{
		flags[i]=A.flags[i];
		indexes[i]=A.indexes[i];
	}
	D_switch=A.D_switch;
	spin_structure=A.spin_structure;
	flag_conjugate=A.flag_conjugate;
}

bool operator ==(C_coefficient A, C_coefficient B)
{
	for(int i=0;i<4;i++)
	{
		if(A.flags[i]!=B.flags[i] || A.indexes[i]!=B.indexes[i])
			return false;
	}
	if(	A.D_switch!=B.D_switch || A.spin_structure!=B.spin_structure || A.flag_conjugate!=B.flag_conjugate)
		return false;
	return true;	
}

void C_coefficient::print_C_coefficient(FILE* file_out)
{
	if(file_out!=NULL)
	{
	    if(!D_switch)
	    {
		fprintf(file_out, "(flags %d %d %d %d indexes %d %d %d %d D_flag %d spin_structure %d flag_conjugate %d)",
			flags[0], flags[1], flags[2], flags[3],indexes[0], indexes[1], indexes[2], indexes[3], D_switch, spin_structure, flag_conjugate);
	    }
	    else
	    {
		fprintf(file_out, "(flags %d %d indexes %d %d D_flag %d spin_structure %d flag_conjugate %d)",
			flags[0], flags[1],indexes[0], indexes[1],D_switch, spin_structure, flag_conjugate);
	    }
	}
	else
	    if(!D_switch)
	    {
		printf( "(flags %d %d %d %d indexes %d %d %d %d D_flag %d spin_structure %d flag_conjugate %d)",
			flags[0], flags[1], flags[2], flags[3],indexes[0], indexes[1], indexes[2], indexes[3], D_switch, spin_structure, flag_conjugate);
	    }
	    else
	    {
		printf( "(flags %d %d indexes %d %d D_flag %d spin_structure %d flag_conjugate %d)",
			flags[0], flags[1],indexes[0], indexes[1],D_switch, spin_structure, flag_conjugate);
	    }

}

bool  C_coefficient::replace_indexes(int flag_initial, int index_initial, int flag_final, int index_final, complex* delta, zero_modes* ZM, scattering_states* SC,double alpha )
{
    bool flag_changed=false;
    if(delta!=NULL)
    {
	for(int i=0;i<4;i++)
	{
    	    if(flags[i]==flag_initial && indexes[i]==index_initial)
    	    {
    		flag_changed=true;continue;
    	    }
    	    if(flags[i]==flag_final && indexes[i]==index_final)
    	    {
    		flag_changed=true;continue;
    	    }
	}
	if (flag_changed)
	    *delta=-this->compute(ZM, SC, alpha);
    }

    for(int i=0;i<4;i++)
    {
        if(flags[i]==flag_initial && indexes[i]==index_initial)
        {
            flags[i]=flag_final;indexes[i]=index_final;continue;
        }
        if(flags[i]==flag_final && indexes[i]==index_final)
        {
            flags[i]=flag_initial;indexes[i]=index_initial;continue;
        }
    }

    if(delta!=NULL && flag_changed)
    {
	*delta=(*delta)+this->compute(ZM, SC, alpha);
    }
    return flag_changed;    
}


complex C_coefficient::compute(zero_modes* ZM, scattering_states* SC,double alpha)
{
	complex result;
	if(D_switch)
	{
		int flags2d[2];
		int indexes2d[2];
		flags2d[0]=flags[0];
		flags2d[1]=flags[1];
		indexes2d[0]=indexes[0];
		indexes2d[1]=indexes[1];
		if(spin_structure==0)
			result=0.0;
		else if (spin_structure==1)
			result=D_coefficient_spin_nn(ZM, SC, indexes2d, flags2d, true, alpha);
		else if (spin_structure==-1)
			result=D_coefficient_spin_nn(ZM, SC, indexes2d, flags2d, false, alpha);
		else
			result=0.0;

	}
	else
	{
	    if(_no_C_database)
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
	    else
		 result= Global_C_database.compute_from_database(flags, indexes, spin_structure , alpha);
	}
	if (flag_conjugate)
		result=~result;
	return result;
}
C_coefficient C_coefficient::operator~()
{
    C_coefficient result;
    result=*this;
    result.flag_conjugate=!result.flag_conjugate;
    return result;
}

 

linear_combination_C::linear_combination_C ()
{
    current_dim=1;
    numerical_factors=(complex*) calloc(1, sizeof(complex));
    integrals=new C_coefficient[1];
    const_shift=0.0;
}
linear_combination_C::linear_combination_C (complex numerical_factor_in, C_coefficient integral_in)
{
    current_dim=1;
    numerical_factors=(complex*) calloc(1, sizeof(complex));
    numerical_factors[0]=numerical_factor_in;
    integrals=new C_coefficient[1];
    integrals[0]=integral_in;
    const_shift=0.0;
}
linear_combination_C::linear_combination_C (double numerical_factor_in, C_coefficient integral_in)
{
    current_dim=1;
    numerical_factors=(complex*) calloc(1, sizeof(complex));
    numerical_factors[0]=numerical_factor_in;
    integrals=new C_coefficient[1];
    integrals[0]=integral_in;
    const_shift=0.0;
}
linear_combination_C::linear_combination_C (complex* numerical_factor_in, C_coefficient* integral_in, long int current_dim_in)
{
    current_dim=current_dim_in;
    numerical_factors=(complex*) calloc(current_dim, sizeof(complex));
    integrals=new C_coefficient[current_dim];

    for(long int i=0;i<current_dim;i++)
    {
            numerical_factors[i]=numerical_factor_in[i];
            integrals[i]=integral_in[i];
    }
    const_shift=0.0;
}


linear_combination_C::linear_combination_C (linear_combination_C* A, linear_combination_C* B, bool flag_A_plus, bool flag_B_plus)
{
    A->remove_zeros();
    B->remove_zeros();
    current_dim=define_combined_dim(A,B);
    numerical_factors=(complex*) calloc(current_dim, sizeof(complex));
    integrals=new C_coefficient[current_dim];
    for(long int j=0;j<A->current_dim;j++)
    {
        integrals[j]=A->integrals[j];
        if(flag_A_plus)
            numerical_factors[j]=A->numerical_factors[j];
        else
            numerical_factors[j]=-A->numerical_factors[j];
    }

    long int global_index=A->current_dim;

    for(long int i=0;i<B->current_dim;i++)
    {
        bool flag_coincidence=false;
        for(long int j=0;j<A->current_dim;j++)
        {
            if(B->integrals[i]==integrals[j])
            {
                flag_coincidence=true;
                if(flag_B_plus)
                    numerical_factors[j]=numerical_factors[j]+B->numerical_factors[i];
                else
                    numerical_factors[j]=numerical_factors[j]-B->numerical_factors[i];
                break;
            }
        }
        if(!flag_coincidence)
        {
            integrals[global_index]=B->integrals[i];
            if(flag_B_plus)
                numerical_factors[global_index]=B->numerical_factors[i];
            else
                numerical_factors[global_index]=-B->numerical_factors[i];
            global_index++;
        }
    }
    const_shift= flag_A_plus ? A->const_shift : -(A->const_shift);
    const_shift=const_shift + (flag_B_plus ? B->const_shift : -(B->const_shift));
}


linear_combination_C::~linear_combination_C()
{
    free(numerical_factors);
    delete[] integrals;
}
linear_combination_C::linear_combination_C (const linear_combination_C& A)
{
    current_dim=A.current_dim;


    numerical_factors=(complex*) calloc(current_dim, sizeof(complex));
    integrals=new C_coefficient[current_dim];
  
    for(long int i=0;i<current_dim;i++)
    {
	   numerical_factors[i]=A.numerical_factors[i];
    }

    for(long int i=0;i<current_dim;i++)
    {
       integrals[i]=A.integrals[i];
    }
    const_shift=A.const_shift;
}


void linear_combination_C::print_combination_C(FILE* file_out)
{
    if(file_out!=NULL)
    {
       for(long int i=0;i<current_dim;i++)
       { 
            fprintf(file_out,"(%.3le + I %.3le)",numerical_factors[i].re,  numerical_factors[i].im);
            integrals[i].print_C_coefficient(file_out);
            fprintf(file_out,"+");
       }
      fprintf(file_out,"(%.3le + I %.3le)",const_shift.re, const_shift.im);
    }
    else
    {
       for(long int i=0;i<current_dim;i++)
       { 
            printf("(%.3le + I %.3le)",numerical_factors[i].re,  numerical_factors[i].im);
            integrals[i].print_C_coefficient(file_out);
            printf("+");
       }
       printf("(%.3le + I %.3le)",const_shift.re, const_shift.im);

    }
}


void linear_combination_C::remove_zeros()
{
    complex* numercial_factors_new=(complex*) calloc(current_dim, sizeof(complex));
    C_coefficient* integrals_new=new C_coefficient[current_dim];
    long int current_space_dim_new=0;
    for(long int i=0; i<current_dim;i++)
    {
        if(fabs(numerical_factors[i])>__PRECISION_ED)
        {
            integrals_new[current_space_dim_new]=integrals[i];
            numercial_factors_new[current_space_dim_new]=numerical_factors[i];
            current_space_dim_new++; 
        }
    }
    free(numerical_factors);
    delete[] integrals;
    if(current_dim!=0)
    {
	current_dim=current_space_dim_new;
	numerical_factors=(complex*) calloc(current_dim, sizeof(complex));
	integrals=new C_coefficient[current_dim];
	for(long int i=0; i<current_dim;i++)
	{
		integrals[i]=integrals_new[i];
		numerical_factors[i]=numercial_factors_new[i];
	}
    }
    else
    {
	current_dim=1;
	C_coefficient zero_integral;
	numerical_factors=(complex*) calloc(current_dim, sizeof(complex));
	integrals=new C_coefficient[current_dim];
	numerical_factors[0]=0.0;
	integrals[0]=zero_integral;
    }
    free(numercial_factors_new);
    delete[] integrals_new;
}


void linear_combination_C::replace_indexes(int flag_initial, int index_initial, int flag_final, int index_final,  complex* delta, zero_modes* ZM, scattering_states* SC,double alpha)
{
    if(delta==NULL)
    {
#ifndef __OPENMP_USAGE
	for(long int i=0; i<current_dim;i++)
	{
    	    integrals[i].replace_indexes(flag_initial, index_initial, flag_final, index_final);
	}
#endif
#ifdef __OPENMP_USAGE
int thread_number;
if(current_dim>=_MAX_THREADS)
    thread_number=_MAX_THREADS;
else
    thread_number=current_dim;
omp_set_num_threads(thread_number);

#pragma omp parallel
{
    int current_thread=omp_get_thread_num();
    long int block_start=current_thread*(current_dim/thread_number);
    long int block_end= (current_thread!=thread_number-1) ? (current_thread+1)*(current_dim/thread_number) : current_dim;
    for(long int i=block_start; i<block_end;i++)
    {
    	    integrals[i].replace_indexes(flag_initial, index_initial, flag_final, index_final);
    }
}
#endif

    }
    else if(!(_no_C_database || Global_C_database.no_save_data ))
    {
	*delta=0.0;
	for(long int i=0; i<current_dim;i++)
	{
	    complex  delta_current=0.0;
    	    bool flag_change=integrals[i].replace_indexes(flag_initial, index_initial, flag_final, index_final, &delta_current, ZM, SC, alpha);
	    if(flag_change)
		(*delta)=(*delta)+numerical_factors[i]*delta_current;
	}
    }
    else
    {
#ifndef __OPENMP_USAGE
	*delta=0.0;
	for(long int i=0; i<current_dim;i++)
	{
	    complex  delta_current=0.0;
    	    bool flag_change=integrals[i].replace_indexes(flag_initial, index_initial, flag_final, index_final, &delta_current, ZM, SC, alpha);
	    if(flag_change)
		(*delta)=(*delta)+numerical_factors[i]*delta_current;
	}
#endif
#ifdef __OPENMP_USAGE
*delta=0.0;
int thread_number;
complex delta_thread[_MAX_THREADS];
if(current_dim>=_MAX_THREADS)
    thread_number=_MAX_THREADS;
else
    thread_number=current_dim;
omp_set_num_threads(thread_number);

#pragma omp parallel
{
    int current_thread=omp_get_thread_num();
    delta_thread[current_thread]=0.0;
    long int block_start=current_thread*(current_dim/thread_number);
    long int block_end= (current_thread!=thread_number-1) ? (current_thread+1)*(current_dim/thread_number) : current_dim;
    for(long int i=block_start; i<block_end;i++)
    {
	complex delta_current=0.0;
    	bool flag_change=integrals[i].replace_indexes(flag_initial, index_initial, flag_final, index_final, &delta_current, ZM, SC, alpha);
	if(flag_change)
		delta_thread[current_thread]=delta_thread[current_thread]+numerical_factors[i]*delta_current;
    }
}
for(int i=0; i<thread_number;i++)
{
    *delta=(*delta) + delta_thread[i];
}
#endif
    }
}


complex linear_combination_C::compute(zero_modes* ZM, scattering_states* SC,double alpha)
{
#ifndef __OPENMP_USAGE
    complex result=0.0;
    for(long int i=0; i<current_dim;i++)
    {
        result=result+numerical_factors[i]*integrals[i].compute(ZM, SC,alpha);
    }
    return result+const_shift;
#endif
#ifdef __OPENMP_USAGE
if(!(_no_C_database ||  Global_C_database.no_save_data))
{
    complex result=0.0;
    for(long int i=0; i<current_dim;i++)
    {
        result=result+numerical_factors[i]*integrals[i].compute(ZM, SC,alpha);
    }
    return result+const_shift;
}
else
{
complex result=0.0;
int thread_number;
complex result_thread[_MAX_THREADS];
if(current_dim>=_MAX_THREADS)
    thread_number=_MAX_THREADS;
else
    thread_number=current_dim;
omp_set_num_threads(thread_number);

#pragma omp parallel
{
    int current_thread=omp_get_thread_num();
    result_thread[current_thread]=0.0;
    long int block_start=current_thread*(current_dim/thread_number);
    long int block_end= (current_thread!=thread_number-1) ? (current_thread+1)*(current_dim/thread_number) : current_dim;
    for(long int i=block_start; i<block_end;i++)
    {
        result_thread[current_thread]=result_thread[current_thread]+numerical_factors[i]*integrals[i].compute(ZM, SC,alpha);
    }
}
for(int i=0; i<thread_number;i++)
{
    result=result + result_thread[i];
}
    return result+const_shift;
}
#endif
}

long int define_combined_dim(linear_combination_C* A, linear_combination_C* B)
{
    long int result=A->current_dim;
    for(long int i=0;i<B->current_dim;i++)
    {
        bool flag_coincidence=false;
        for(long int j=0;j<A->current_dim;j++)
        {
            if(B->integrals[i]==A->integrals[j])
            {
                flag_coincidence=true;
                break;
            }
        }
        if(!flag_coincidence)
        result++;
    }
    return result;
}

double fabs(linear_combination_C A)
{
    double result=0.0;
    for(long int i=0;i<A.current_dim;i++)
    {
        result=result+fabs2(A.numerical_factors[i]);
    }
    return sqrt(result+fabs2(A.const_shift));
}


void linear_combination_C::operator = (linear_combination_C A)
{
    free(numerical_factors);
    delete[] integrals;
    current_dim=A.current_dim;

    numerical_factors=(complex*) calloc(current_dim, sizeof(complex));
    integrals=new C_coefficient[current_dim];
  
    for(long int i=0;i<current_dim;i++)
    {
       numerical_factors[i]=A.numerical_factors[i];
    }

    for(long int i=0;i<current_dim;i++)
    {
       integrals[i]=A.integrals[i];
    }
    const_shift=A.const_shift;
}

void linear_combination_C::operator = (C_coefficient A)
{
   free(numerical_factors);
    delete[] integrals;
    current_dim=1;
    numerical_factors=(complex*) calloc(1, sizeof(complex));
    numerical_factors[0]=1.0;
    integrals=new C_coefficient[1];
    integrals[0]=A;   
    const_shift=0.0;
}

void linear_combination_C::operator = (complex shift_in)
{
    free(numerical_factors);
    delete[] integrals;
    current_dim=1;
    numerical_factors=(complex*) calloc(1, sizeof(complex));
    numerical_factors[0]=0.0;
    integrals=new C_coefficient[1];
    const_shift=shift_in;
}

linear_combination_C linear_combination_C::operator~()
{
    linear_combination_C result;
    result=*this;
    for(long int i=0;i<result.current_dim;i++)
    {
        result.numerical_factors[i]=~result.numerical_factors[i];
        result.integrals[i]=~result.integrals[i];
    }
    result.const_shift=~const_shift;
    return result;
}
linear_combination_C linear_combination_C::operator-()
{
   linear_combination_C result;
    result=*this;
    for(long int i=0;i<result.current_dim;i++)
    {
        result.numerical_factors[i]=-result.numerical_factors[i];
    }
    result.const_shift=-const_shift;
    return result;
}
linear_combination_C linear_combination_C::operator +(linear_combination_C A)
{
    return linear_combination_C (this, &A, true, true);
}
linear_combination_C linear_combination_C::operator -(linear_combination_C A)
{
    return linear_combination_C (this, &A, true, false);
}




  linear_combination_C operator *(complex par,linear_combination_C A)
{
    linear_combination_C result;
    result=A;
    for(long int i=0;i<result.current_dim;i++)
    {
        result.numerical_factors[i]=par*result.numerical_factors[i];
    }
    result.const_shift=par*result.const_shift;
    return result;
}

  linear_combination_C operator *(linear_combination_C A,complex par)
{
   linear_combination_C result;
    result=A;
    for(long int i=0;i<result.current_dim;i++)
    {
        result.numerical_factors[i]=par*result.numerical_factors[i];
    }
    result.const_shift=par*result.const_shift;
    return result;
}

  linear_combination_C operator /(linear_combination_C A,complex par)
{
  linear_combination_C result;
    result=A;
    for(long int i=0;i<result.current_dim;i++)
    {
        result.numerical_factors[i]=result.numerical_factors[i]/par;
    }
    result.const_shift=result.const_shift/par;
    return result;
}

  linear_combination_C operator *(complex par,C_coefficient b)
{
    return linear_combination_C(par,b);
}

  linear_combination_C operator *(C_coefficient b,complex par)
{
    return linear_combination_C(par,b);
}

  linear_combination_C operator /(C_coefficient b,complex par)
{
    return linear_combination_C(1.0/par, b);
}




  linear_combination_C operator *(double par,linear_combination_C A)
{
    return A*complex(par,0.0);
}

  linear_combination_C operator *(linear_combination_C A,double par)
{
   return A*complex(par,0.0);
}

  linear_combination_C operator /(linear_combination_C A,double par)
{
    return A/complex(par,0.0);
}

  linear_combination_C operator *(double par,C_coefficient b)
{
    return linear_combination_C(par,b);
}

  linear_combination_C operator *(C_coefficient b,double par)
{
   return linear_combination_C(par,b);
}

  linear_combination_C operator /(C_coefficient b,double par)
{
    return linear_combination_C(1.0/par,b);
}


  linear_combination_C operator +(linear_combination_C A, C_coefficient b)
{
    return A+linear_combination_C(1.0,b);
}
  linear_combination_C operator +(C_coefficient b,linear_combination_C A)
{
    return A+b;
}
  linear_combination_C operator -(linear_combination_C A, C_coefficient b)
{
    return A+(-1.0)*b;
}
  linear_combination_C operator -(C_coefficient b,linear_combination_C A)
{
    return -A+b;
}


linear_combination_C operator +(C_coefficient b,C_coefficient c)
{
    return linear_combination_C(1.0,b)+linear_combination_C(1.0,c);
}

linear_combination_C operator -(C_coefficient b,C_coefficient c)
{
    return linear_combination_C(1.0,b)-linear_combination_C(1.0,c);
}



    
linear_combination_C operator +(linear_combination_C A, complex b)
{
    linear_combination_C result;
    result=A;
    result.const_shift=result.const_shift+b;
    return result;   
}
linear_combination_C operator +(complex b,linear_combination_C A)
{
    linear_combination_C result;
    result=A;
    result.const_shift=result.const_shift+b;
    return result;   
}
 
linear_combination_C operator -(linear_combination_C A, complex b)
{
    linear_combination_C result;
    result=A;
    result.const_shift=result.const_shift-b;
    return result;   
}

linear_combination_C operator -(complex b,linear_combination_C A)
{
    linear_combination_C result;
    result=-A;
    result.const_shift=result.const_shift+b;
    return result;   
}  














