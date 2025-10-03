#include "exact_diagonalization/general_vector_state.h"



 

general_vector_state::general_vector_state (bool flag_conjugate_in)
{
    current_space_dim=1;
    flag_conjugate=flag_conjugate_in;
    basis_coefficients=(complex*) calloc(1, sizeof(complex));
    basis_vectors=new basis_vector_state[1];
    basis_vectors[0].flag_conjugate=flag_conjugate;
}
general_vector_state::general_vector_state (complex coefficient_in, basis_vector_state vector_in)
{
    current_space_dim=1;
    flag_conjugate=vector_in.flag_conjugate;
    basis_coefficients=(complex*) calloc(1, sizeof(complex));
    basis_coefficients[0]=coefficient_in;
    basis_vectors=new basis_vector_state[1];
    basis_vectors[0]=vector_in;
}
general_vector_state::general_vector_state (double coefficient_in, basis_vector_state vector_in)
{
    current_space_dim=1;
    flag_conjugate=vector_in.flag_conjugate;
    basis_coefficients=(complex*) calloc(1, sizeof(complex));
    basis_coefficients[0]=coefficient_in;
    basis_vectors=new basis_vector_state[1];
    basis_vectors[0]=vector_in;
}
general_vector_state::general_vector_state (complex* coefficient_in, basis_vector_state* vector_in, long int current_space_dim_in)
{
    current_space_dim=current_space_dim_in;
    flag_conjugate=vector_in[0].flag_conjugate;
    basis_coefficients=(complex*) calloc(current_space_dim, sizeof(complex));
    basis_vectors=new basis_vector_state[current_space_dim];

    for(long int i=0;i<current_space_dim;i++)
    {
            basis_coefficients[i]=coefficient_in[i];
            basis_vectors[i]=vector_in[i];
    }
}


long int general_vector_state::index_maximum_coefficient()
{
    long int result=0;
    for(int count_basis=0;count_basis<current_space_dim;count_basis++)
    {
        if(fabs(basis_coefficients[count_basis])>fabs(basis_coefficients[result]))
        {
            result=count_basis;
        }
    }
    return result;
}

general_vector_state::general_vector_state (general_vector_state* A, general_vector_state* B, bool flag_A_plus, bool flag_B_plus)
{
    A->remove_zeros();
    B->remove_zeros();
    current_space_dim=define_combined_space_dim(A,B);
    flag_conjugate=A->flag_conjugate;
    basis_coefficients=(complex*) calloc(current_space_dim, sizeof(complex));
    basis_vectors=new basis_vector_state[current_space_dim];
    for(long int j=0;j<A->current_space_dim;j++)
    {
        basis_vectors[j]=A->basis_vectors[j];
        if(flag_A_plus)
            basis_coefficients[j]=A->basis_coefficients[j];
        else
            basis_coefficients[j]=-A->basis_coefficients[j];
    }

    long int global_index=A->current_space_dim;

    for(long int i=0;i<B->current_space_dim;i++)
    {
        bool flag_coincidence=false;
        for(long int j=0;j<A->current_space_dim;j++)
        {
            if(B->basis_vectors[i]==basis_vectors[j])
            {
                flag_coincidence=true;
                if(flag_B_plus)
                    basis_coefficients[j]=basis_coefficients[j]+B->basis_coefficients[i];
                else
                    basis_coefficients[j]=basis_coefficients[j]-B->basis_coefficients[i];
                break;
            }
        }
        if(!flag_coincidence)
        {
            basis_vectors[global_index]=B->basis_vectors[i];
            if(flag_B_plus)
                basis_coefficients[global_index]=B->basis_coefficients[i];
            else
                basis_coefficients[global_index]=-B->basis_coefficients[i];
            global_index++;
        }
    }

}


general_vector_state::~general_vector_state()
{
    free(basis_coefficients);
    delete[] basis_vectors;
}
general_vector_state::general_vector_state (const general_vector_state& A)
{
    current_space_dim=A.current_space_dim;
    flag_conjugate=A.flag_conjugate;

    basis_coefficients=(complex*) calloc(current_space_dim, sizeof(complex));
    basis_vectors=new basis_vector_state[current_space_dim];
  
    for(long int i=0;i<current_space_dim;i++)
    {
	   basis_coefficients[i]=A.basis_coefficients[i];
    }

    for(long int i=0;i<current_space_dim;i++)
    {
       basis_vectors[i]=A.basis_vectors[i];
    }
}


void general_vector_state::print_vector_state(FILE* file_out)
{
    if(file_out!=NULL)
    {
       for(long int i=0;i<current_space_dim;i++)
       { 
            fprintf(file_out,"(%.3le + I %.3le)",basis_coefficients[i].re,  basis_coefficients[i].im);
            basis_vectors[i].print_vector_state(file_out);
            if(i!=current_space_dim-1)
                fprintf(file_out,"+");
       }
    }
    else
    {
       for(long int i=0;i<current_space_dim;i++)
       { 
            printf("(%.3le + I %.3le)",basis_coefficients[i].re,  basis_coefficients[i].im);
            basis_vectors[i].print_vector_state(file_out);
            if(i!=current_space_dim-1)
                printf("+");
       }

    }
}

void general_vector_state::print_vector_machine_read(FILE* file_out)
{
	if(file_out!=NULL)
	{
		fprintf(file_out,"%ld\t%d\n", current_space_dim, (int)flag_conjugate);
		{
			for(long int j=0;j<current_space_dim;j++)
			{
				complex coefficient=basis_coefficients[j];
				fprintf(file_out,"%.15le\t%.15le\t", coefficient.re, coefficient.im);
	    			basis_vectors[j].print_vector_state_machine_read(file_out);
				fprintf(file_out,"\n");
			}
			fflush(file_out);
		}
	}
}


void general_vector_state::restore_vector_from_file(FILE* file_in)
{
	if(file_in!=NULL)
	{
		fscanf(file_in,"%ld%d", &current_space_dim, &flag_conjugate);
		{
			free(basis_coefficients);
			delete[] basis_vectors;
			basis_coefficients=(complex*) calloc(current_space_dim, sizeof(complex));
			basis_vectors=new basis_vector_state[current_space_dim];
			for(long int j=0;j<current_space_dim;j++)
			{
				fscanf(file_in,"%le%le", &(basis_coefficients[j].re), &(basis_coefficients[j].im));
	    			basis_vectors[j].vector_state_restore_from_file(file_in);
			}
		}
	}
}


void general_vector_state::remove_zeros()
{
    complex* basis_coefficients_new=(complex*) calloc(current_space_dim, sizeof(complex));
    basis_vector_state* basis_vectors_new=new basis_vector_state[current_space_dim];
    long int current_space_dim_new=0;
    for(long int i=0; i<current_space_dim;i++)
    {
        if(fabs(basis_coefficients[i])>__PRECISION_ED)
        {
            basis_vectors_new[current_space_dim_new]=basis_vectors[i];
            basis_coefficients_new[current_space_dim_new]=basis_coefficients[i];
            current_space_dim_new++; 
        }
    }
    free(basis_coefficients);
    delete[] basis_vectors;
    if(current_space_dim!=0)
    {
	current_space_dim=current_space_dim_new;
	basis_coefficients=(complex*) calloc(current_space_dim, sizeof(complex));
	basis_vectors=new basis_vector_state[current_space_dim];
	for(long int i=0; i<current_space_dim;i++)
	{
		basis_vectors[i]=basis_vectors_new[i];
		basis_coefficients[i]=basis_coefficients_new[i];
	}
    }
    else
    {
	current_space_dim=1;
	basis_vector_state vacuum;
	basis_coefficients=(complex*) calloc(current_space_dim, sizeof(complex));
	basis_vectors=new basis_vector_state[current_space_dim];
	basis_coefficients[0]=0.0;
	basis_vectors[0]=vacuum;
    }
    free(basis_coefficients_new);
    delete[] basis_vectors_new;
}

void general_vector_state::print_vector_state_descending(FILE* file_out)
{
	long int* j_max_archiv=new long int [current_space_dim];
	double full_norm=0.0;

	for(long int i=0;i<current_space_dim;i++)
	{
		long int j_max=0;
		double current_maximum=0.0;
		bool flag_start=false;
		for(long int j=0;j<current_space_dim;j++)
		{
			bool flag_coincide=false;
			for(int k=0;k<i;k++)
			{
			    if(j_max_archiv[k]==j)
			    {
				flag_coincide=true;
			    }
			}
			if(flag_coincide) 
			    continue;

			complex coefficient=basis_coefficients[j];
			if(!flag_start)
			{
			    current_maximum=fabs(coefficient);j_max=j;flag_start=true;
			}
			else 
			{
			    if(fabs(coefficient)>current_maximum)
			    {
				current_maximum=fabs(coefficient);j_max=j;
			    }
			}
		}
	
		complex coefficient=basis_coefficients[j_max];
		j_max_archiv[i]=j_max;
		full_norm+=fabs(coefficient)*fabs(coefficient);
		if(file_out!=NULL)
		{
		    fprintf(file_out,"%.15le\t%.15le\t", coefficient.re, coefficient.im);
		    basis_vectors[j_max].print_vector_state(file_out);
			    fprintf(file_out,"  %.15le\n", full_norm);
		}
		else
		{
		    printf("%.15le\t%.15le\t", coefficient.re, coefficient.im);
		    basis_vectors[j_max].print_vector_state();
		    printf("  %.15le\n", full_norm);
		}
	}
	if(file_out!=NULL)
	{
		fprintf(file_out,"\n");
		fflush(file_out);
	}
	else
	{
		printf("\n");
	}
	delete[] j_max_archiv;
}






void general_vector_state::print_vector_state_only_large(FILE* file_out)
{
    if(file_out!=NULL)
    {
       for(long int i=0;i<current_space_dim;i++)
       { 
	    if(fabs(basis_coefficients[i])>__PRECISION_ED)
	    {
        	fprintf(file_out,"(%.3le + I %.3le)",basis_coefficients[i].re,  basis_coefficients[i].im);
        	basis_vectors[i].print_vector_state(file_out);
                fprintf(file_out,"\n");
	    }
       }
    }
    else
    {
    }
}


long int define_combined_space_dim(general_vector_state* A, general_vector_state* B)
{
    long int result=A->current_space_dim;
    for(long int i=0;i<B->current_space_dim;i++)
    {
        bool flag_coincidence=false;
        for(long int j=0;j<A->current_space_dim;j++)
        {
            if(B->basis_vectors[i]==A->basis_vectors[j])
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


void general_vector_state::operator = (general_vector_state A)
{
    free(basis_coefficients);
    delete[] basis_vectors;
    current_space_dim=A.current_space_dim;
    flag_conjugate=A.flag_conjugate;

    basis_coefficients=(complex*) calloc(current_space_dim, sizeof(complex));
    basis_vectors=new basis_vector_state[current_space_dim];
  
    for(long int i=0;i<current_space_dim;i++)
    {
       basis_coefficients[i]=A.basis_coefficients[i];
    }

    for(long int i=0;i<current_space_dim;i++)
    {
       basis_vectors[i]=A.basis_vectors[i];
    }
}

void general_vector_state::operator = (basis_vector_state A)
{
   free(basis_coefficients);
    delete[] basis_vectors;
    current_space_dim=1;
    flag_conjugate=A.flag_conjugate;
    basis_coefficients=(complex*) calloc(1, sizeof(complex));
    basis_coefficients[0]=1.0;
    basis_vectors=new basis_vector_state[1];
    basis_vectors[0]=A;   

}

general_vector_state general_vector_state::operator~()
{
    general_vector_state result;
    result=*this;
    result.flag_conjugate=!result.flag_conjugate;
    for(long int i=0;i<result.current_space_dim;i++)
    {
        result.basis_coefficients[i]=~result.basis_coefficients[i];
        result.basis_vectors[i]=~result.basis_vectors[i];
    }
    return result;
}
general_vector_state general_vector_state::operator-()
{
   general_vector_state result;
    result=*this;
    for(long int i=0;i<result.current_space_dim;i++)
    {
        result.basis_coefficients[i]=-result.basis_coefficients[i];
    }
    return result;
}
general_vector_state general_vector_state::operator +(general_vector_state A)
{
    return general_vector_state (this, &A, true, true);
}
general_vector_state general_vector_state::operator -(general_vector_state A)
{
    return general_vector_state (this, &A, true, false);
}




  general_vector_state operator *(complex par,general_vector_state A)
{
    general_vector_state result;
    result=A;
    for(long int i=0;i<result.current_space_dim;i++)
    {
        result.basis_coefficients[i]=par*result.basis_coefficients[i];
    }
    return result;
}

  general_vector_state operator *(general_vector_state A,complex par)
{
   general_vector_state result;
    result=A;
    for(long int i=0;i<result.current_space_dim;i++)
    {
        result.basis_coefficients[i]=par*result.basis_coefficients[i];
    }
    return result;
}

  general_vector_state operator /(general_vector_state A,complex par)
{
  general_vector_state result;
    result=A;
    for(long int i=0;i<result.current_space_dim;i++)
    {
        result.basis_coefficients[i]=result.basis_coefficients[i]/par;
    }
    return result;
}

  general_vector_state operator *(complex par,basis_vector_state b)
{
    return general_vector_state(par,b);
}

  general_vector_state operator *(basis_vector_state b,complex par)
{
    return general_vector_state(par,b);
}

  general_vector_state operator /(basis_vector_state b,complex par)
{
    return general_vector_state(1.0/par, b);
}




  general_vector_state operator *(double par,general_vector_state A)
{
    return A*complex(par,0.0);
}

  general_vector_state operator *(general_vector_state A,double par)
{
   return A*complex(par,0.0);
}

  general_vector_state operator /(general_vector_state A,double par)
{
    return A/complex(par,0.0);
}

  general_vector_state operator *(double par,basis_vector_state b)
{
    return general_vector_state(par,b);
}

  general_vector_state operator *(basis_vector_state b,double par)
{
   return general_vector_state(par,b);
}

  general_vector_state operator /(basis_vector_state b,double par)
{
    return general_vector_state(1.0/par,b);
}



  complex operator ^(general_vector_state A, general_vector_state B)
{
    complex result=0.0;
    if(A.flag_conjugate==true && B.flag_conjugate==false)
    {
  
    for(long int i=0;i<A.current_space_dim;i++)
    {
        for(long int j=0;j<B.current_space_dim;j++)
        {
            if((A.basis_vectors[i]^B.basis_vectors[j])>0.5)
                 result=result+A.basis_coefficients[i]*B.basis_coefficients[j];

        }
    }

    }
    return result;
}

complex operator ^(general_vector_state A, basis_vector_state b)
{
    general_vector_state buffer(1.0,b);
    return A^buffer;
}
complex operator ^(basis_vector_state a, general_vector_state B)
{
    general_vector_state buffer(1.0,a);
    return buffer^B;
}


  general_vector_state operator +(general_vector_state A, basis_vector_state b)
{
    return A+general_vector_state(1.0,b);
}
  general_vector_state operator +(basis_vector_state b,general_vector_state A)
{
    return A+b;
}
  general_vector_state operator -(general_vector_state A, basis_vector_state b)
{
    return A+(-1.0)*b;
}
  general_vector_state operator -(basis_vector_state b,general_vector_state A)
{
    return -A+b;
}


general_vector_state operator +(basis_vector_state b,basis_vector_state c)
{
    return general_vector_state(1.0,b)+general_vector_state(1.0,c);
}

general_vector_state operator -(basis_vector_state b,basis_vector_state c)
{
    return general_vector_state(1.0,b)-general_vector_state(1.0,c);
}



