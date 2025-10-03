#include "exact_diagonalization/operator_product.h"
   
operator_product::operator_product()
{
    number_operators=1;
    list_operators= new operator_create_annihilate[1];
    constant_factor=1.0;
}
operator_product::operator_product(long int number_operators_in)
{
    number_operators=number_operators_in;
    list_operators= new operator_create_annihilate[number_operators];
    constant_factor=1.0;
}
operator_product::operator_product(operator_create_annihilate a)
{
    number_operators=2;
    list_operators= new operator_create_annihilate[2];
    constant_factor=1.0;
    list_operators[1]=a;
}
operator_product::~operator_product()
{
    delete[] list_operators;
}

operator_product::operator_product(const operator_product& P)
{
    number_operators=P.number_operators;
    list_operators= new operator_create_annihilate[number_operators];
    constant_factor=P.constant_factor;
    for(long int i=0;i<number_operators;i++)
    {
        if(i==0)
        {
                constant_factor=P.constant_factor;
                continue;
        }
        else
        {
            list_operators[i]=P.list_operators[i];
        }
    }
}
 operator_product::operator_product(complex factor_in, operator_create_annihilate a)
 {
    number_operators=2;
    list_operators= new operator_create_annihilate[2];
    constant_factor=factor_in;
    list_operators[1]=a;
 }

operator_product::operator_product(complex factor_in)
{
    number_operators=1;
    list_operators= new operator_create_annihilate[1];
    constant_factor=factor_in;
}

 void operator_product::operator = (complex factor_in)
 {
    delete[] list_operators;
    number_operators=1;
    list_operators= new operator_create_annihilate[1];
    constant_factor=factor_in;
 }
 void operator_product::operator = (double factor_in)
 {
    delete[] list_operators;
    number_operators=1;
    list_operators= new operator_create_annihilate[1];
    constant_factor=factor_in;
 }


void operator_product::operator = (operator_product P)
{
    delete[] list_operators;
    number_operators=P.number_operators;
    list_operators= new operator_create_annihilate[number_operators];
    constant_factor=P.constant_factor;
    for(long int i=0;i<number_operators;i++)
    {
        if(i==0)
        {
                constant_factor=P.constant_factor;
                continue;
        }
        else
        {
            list_operators[i]=P.list_operators[i];
        }
    }
}
void operator_product::operator = (operator_create_annihilate a)
{
    delete[] list_operators;
    number_operators=2;
    list_operators= new operator_create_annihilate[2];
    constant_factor=1.0;
    list_operators[1]=a;
}


operator_product operator_product::operator~()
{
    operator_product result(this->number_operators);
    for(long int i=0;i<result.number_operators;i++)
    {
        if(i==0)
        {
            result.constant_factor=~(this->constant_factor);
        }
        else
        {
            result.list_operators[i]=~(this->list_operators[this->number_operators-i]);
        }
    }
    return result;
}



operator_product operator_product::operator-()
{
    operator_product result=*this;
    result.constant_factor=-result.constant_factor;
    return result;
}


//operators only act on |ket-> vectors 

void operator_product::print_operator_product(FILE* file_out)
{
    if(file_out!=NULL)
    {
        fprintf(file_out,"(%.3le + I %.3le )", constant_factor.re, constant_factor.im);
        for(long int i=1;i<number_operators;i++)
        {
            list_operators[i].print_operator (file_out);
            fprintf(file_out," "); fflush(file_out);
        }
    }
    else
    {
        printf("(%.3le + I %.3le )", constant_factor.re, constant_factor.im);
        for(long int i=1;i<number_operators;i++)
        {
            list_operators[i].print_operator();
            printf(" "); 
        }
    }
}



operator_product operator *(operator_create_annihilate a, operator_product P)
{
    operator_product result(P.number_operators+1);
    for(long int i=0;i<result.number_operators;i++)
    {
        if(i==0)
        {
            result.constant_factor=P.constant_factor;
        }
        else if (i==1)
        {
            result.list_operators[i]=a;
        }
        else
        {
            result.list_operators[i]=P.list_operators[i-1];
        }
    }
    return result;
}
operator_product operator *(operator_product P, operator_create_annihilate a)
{
   operator_product result(P.number_operators+1);
    for(long int i=0;i<result.number_operators;i++)
    {
        if(i==0)
        {
            result.constant_factor=P.constant_factor;
        }
        else if (i==result.number_operators-1)
        {
            result.list_operators[i]=a;
        }
        else
        {
            result.list_operators[i]=P.list_operators[i];
        }
    }
    return result;
}


operator_product operator *(operator_product P1, operator_product P2)
{
   operator_product result(P1.number_operators+P2.number_operators-1);
    for(long int i=0;i<result.number_operators;i++)
    {
        if(i==0)
        {
            result.constant_factor=P1.constant_factor*P2.constant_factor;
        }
        else if (i<P1.number_operators)
        {
            result.list_operators[i]=P1.list_operators[i];
        }
        else
        {
            result.list_operators[i]=P2.list_operators[i-P1.number_operators+1];
        }
    }
    return result;   
}

operator_product operator * (operator_create_annihilate a, operator_create_annihilate b)
{
     operator_product result(3);
     result.constant_factor=1.0;
     result.list_operators[1]=a;
     result.list_operators[2]=b;
    return result;
}


general_vector_state operator* (operator_product P, general_vector_state alpha)
{
    if(alpha.flag_conjugate || fabs(P.constant_factor)<__PRECISION_ED)
    {
        basis_vector_state vacuum;
        general_vector_state result(0.0,vacuum);
        return result;
    }
    
    complex* result_coefficients=(complex*) calloc(alpha.current_space_dim,sizeof(complex));
    basis_vector_state* result_basis_vectors=new basis_vector_state[alpha.current_space_dim];
    long int index_global=0;

    for(long int i=0;i<alpha.current_space_dim;i++)
    {
        bool flag_nonzero=false;

        complex phase_factor;
        basis_vector_state current_basis_vector;
        if(P.number_operators==1)
        {
            current_basis_vector=alpha.basis_vectors[i];
            phase_factor=P.constant_factor;
            flag_nonzero=true;
        }
        else
        {
            phase_factor=P.constant_factor;
            basis_vector_state buffer_basis_vector=alpha.basis_vectors[i];
            long int count_nonzero=0;
            for(long int j=P.number_operators-1;j>0;j--)
            {
                double buffer_phase_factor=1.0;
                basis_vector_state current_result;
                int result_action=elementary_action(&(P.list_operators[j]),&buffer_basis_vector, &buffer_phase_factor, &current_result);

                if (result_action<0)
                {
                    break;
                }
                else
                {
                    buffer_basis_vector=current_result;
                    phase_factor=phase_factor*buffer_phase_factor;
                    count_nonzero++;
                }
            }
            if(count_nonzero==P.number_operators-1)
	    {
		current_basis_vector=buffer_basis_vector;
                flag_nonzero=true;
	    }
        }

        if(flag_nonzero)
        {
            
                result_coefficients[index_global]=alpha.basis_coefficients[i]*phase_factor;
                result_basis_vectors[index_global]=current_basis_vector;
                index_global++;
            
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
general_vector_state operator* (operator_product P, basis_vector_state alpha)
{
   general_vector_state result;
   result=alpha;
   return P * result;
}


//update of the constant_factor
operator_product operator *(complex C, operator_product P)
{
    operator_product result=P;
    result.constant_factor=result.constant_factor * C;
    return result;
}
operator_product operator *(operator_product P, complex C)
{
    return C*P;
}
operator_product operator *(double C, operator_product P)
{
    return complex(C,0.0) * P;
}
operator_product operator *(operator_product P, double C)
{
    return complex(C,0.0) * P;
}
operator_product operator /(operator_product P, complex C)
{
    return (1.0/C) * P;
}
operator_product operator /(operator_product P, double C)
{
    return complex(1.0/C,0.0) * P;
}


//update of the constant_factor
operator_product operator *(complex C, operator_create_annihilate a)
{
    return operator_product(C,a);
} 
operator_product operator *(operator_create_annihilate a, complex C)
{
    return operator_product(C,a);
}
operator_product operator *(double C, operator_create_annihilate a)
{
    operator_product result(complex(C,0.0),a);
    return result;
}
operator_product operator *(operator_create_annihilate a, double C)
{
    return operator_product(complex(C,0.0),a);
}
operator_product operator /(operator_create_annihilate a, complex C)
{
    return operator_product(1.0/C,a);
}
operator_product operator /(operator_create_annihilate a, double C)
{
    return operator_product(complex(1.0/C,0.0),a);
}



int elementary_action (operator_product* a_prod, basis_vector_state* alpha, complex* phase_factor)
{
    if(a_prod->number_operators==1)
        
    {
        *phase_factor=a_prod->constant_factor;
        return 1;
    }
    else
    {
        bool phase_factor_addition=true;
        for(long int count_operators=a_prod->number_operators-1;count_operators>0;count_operators--)
        {
            int phase_factor_current=0;
            int res_current=elementary_action(&(a_prod->list_operators[count_operators]), alpha, &phase_factor_current);
            if(res_current<0 || phase_factor_current==0)
            {
                *phase_factor=0.0;
                return res_current;
            }
            if(phase_factor_current<0)
                phase_factor_addition=!phase_factor_addition;
        }
        if(phase_factor_addition)
            *phase_factor=a_prod->constant_factor;
        else 
            *phase_factor=-(a_prod->constant_factor);
        return 1;
    }    
}




/*
int elementary_action_Q (operator_product* a_prod, basis_vector_state* alpha, complex* phase_factor)
{
    if(a_prod->number_operators==1)
    {
        *phase_factor=a_prod->constant_factor;
        return 1;
    }
    else if(a_prod->number_operators==3)
    {
        if  (a_prod->list_operators[1].index_site==a_prod->list_operators[2].index_site  && a_prod->list_operators[1].spin==a_prod->list_operators[2].spin)
        {
            if( alpha->n_part_from_arrays(a_prod->list_operators[1].index_site, a_prod->list_operators[1].spin))
            {
              *phase_factor=a_prod->constant_factor;
            return 1;
            }
            else
            {
                *phase_factor=0.0;
                return -1;                  
            }
        }
        else
        {
                *phase_factor=0.0;
                return -1;            
        }
    }
    else if(a_prod->number_operators==5)
    {
        if ( (a_prod->list_operators[1].index_site==a_prod->list_operators[2].index_site  && a_prod->list_operators[1].spin==a_prod->list_operators[2].spin) &&
             (a_prod->list_operators[3].index_site==a_prod->list_operators[4].index_site  && a_prod->list_operators[3].spin==a_prod->list_operators[4].spin) )
        {
            if( alpha->n_part_from_arrays(a_prod->list_operators[1].index_site, a_prod->list_operators[1].spin)  && 
                alpha->n_part_from_arrays(a_prod->list_operators[3].index_site, a_prod->list_operators[3].spin) )
             {
                    *phase_factor=a_prod->constant_factor;
                    return 1;
             }   
             else
            {
                    *phase_factor=0.0;
                    return -1;
             }    
        }
        else  if ( (a_prod->list_operators[1].index_site==a_prod->list_operators[4].index_site  && a_prod->list_operators[1].spin==a_prod->list_operators[4].spin) &&
             (a_prod->list_operators[3].index_site==a_prod->list_operators[2].index_site  && a_prod->list_operators[3].spin==a_prod->list_operators[2].spin) )
        {
            if( alpha->n_part_from_arrays(a_prod->list_operators[1].index_site, a_prod->list_operators[1].spin)  && 
                !(alpha->n_part_from_arrays(a_prod->list_operators[3].index_site, a_prod->list_operators[3].spin)) )
             {
                    *phase_factor=a_prod->constant_factor;
                    return 1;
             }   
             else
            {
                    *phase_factor=0.0;
                    return -1;
             }    
        }
        else
        {
                    *phase_factor=0.0;
                    return -1;
         }
    }
    else    
    {
        *phase_factor=0.0;
        return -2;
    }
 

}

*/


//fast version which doesn't perform checks of the operator structure
int elementary_action_Q (operator_product* a_prod, basis_vector_state* alpha, complex* phase_factor)
{
    if(a_prod->number_operators==1)
    {
        *phase_factor=a_prod->constant_factor;
        return 1;
    }
    else if(a_prod->number_operators==3)
    {
        {
            if( alpha->n_part_from_arrays(a_prod->list_operators[1].index_site, a_prod->list_operators[1].spin))
            {
              *phase_factor=a_prod->constant_factor;
            return 1;
            }
            else
            {
               
                return -1;                  
            }
        }
    }
    else if(a_prod->number_operators==5)
    {
        if ( (a_prod->list_operators[1].index_site==a_prod->list_operators[2].index_site  && a_prod->list_operators[1].spin==a_prod->list_operators[2].spin) )
        {
            if( alpha->n_part_from_arrays(a_prod->list_operators[1].index_site, a_prod->list_operators[1].spin) )
            {    

                if(   alpha->n_part_from_arrays(a_prod->list_operators[3].index_site, a_prod->list_operators[3].spin) )
                {
                    *phase_factor=a_prod->constant_factor;
                    return 1;
                }   
                else
                {
               
                    return -1;
                }
            }
            else
            {
               
                return -1;
            }

        }
        else
        {
            if( alpha->n_part_from_arrays(a_prod->list_operators[1].index_site, a_prod->list_operators[1].spin))
            {
                if(!(alpha->n_part_from_arrays(a_prod->list_operators[3].index_site, a_prod->list_operators[3].spin)))
                {
                    *phase_factor=a_prod->constant_factor;
                    return 1;
                }   
                else
                {
              
                    return -1;
                }
            }
            else    
            {
                return -1;
            }
        }
    }
    else    
    {

        return -2;
    }

}





