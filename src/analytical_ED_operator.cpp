#include "analytical_ED_operator.h"


general_operator_analytic::general_operator_analytic(unsigned long long int number_terms_in)
{
    number_terms=number_terms_in;
    list_terms=new operator_product[number_terms];
    list_integral_combinations=new linear_combination_C[number_terms];
    for(unsigned long long int i=0;i<number_terms;i++)
    {
    	list_terms[i]=0.0;
    	list_integral_combinations[i]=linear_combination_C();
    }
}



void general_operator_analytic::format(unsigned long long int number_terms_in)
{
    delete[] list_terms;
    delete[] list_integral_combinations;
    
    number_terms=number_terms_in;
    list_terms=new operator_product[number_terms];
    list_integral_combinations=new linear_combination_C[number_terms];
}

complex general_operator_analytic::compute_coefficient(unsigned long long int index_in, zero_modes* ZM, scattering_states* SC,double alpha)
{
    return list_integral_combinations[index_in].compute(ZM, SC, alpha);
}
linear_combination_C general_operator_analytic::return_coefficient(unsigned long long int index_in)
{
    return list_integral_combinations[index_in];
}

general_operator_analytic::general_operator_analytic(linear_combination_C factor_in, operator_product P)
{
    number_terms=1;
    list_terms=new operator_product[1];
    list_terms[0]=P;
	list_integral_combinations=new linear_combination_C[1];
	list_integral_combinations[0]=factor_in;
}

general_operator_analytic::general_operator_analytic(C_coefficient factor_in, operator_product P)
{
    number_terms=1;
    list_terms=new operator_product[1];
    list_terms[0]=P;
	list_integral_combinations=new linear_combination_C[1];
	list_integral_combinations[0]=linear_combination_C(1.0,factor_in);
}

general_operator_analytic::~general_operator_analytic()
{
    delete[] list_terms;
    delete[] list_integral_combinations;
}

general_operator_analytic::general_operator_analytic(const general_operator_analytic& S)
{
    number_terms=S.number_terms;
    list_terms=new operator_product[number_terms];
    list_integral_combinations=new linear_combination_C[number_terms];
    for(unsigned long long int i=0;i<number_terms;i++)
    {
        list_terms[i]=S.list_terms[i];
    	list_integral_combinations[i]=S.list_integral_combinations[i];
    }
}
void general_operator_analytic::operator = (general_operator_analytic S)
{
    delete[] list_terms;
    delete[] list_integral_combinations;
    number_terms=S.number_terms;
    list_terms=new operator_product[number_terms];
    list_integral_combinations=new linear_combination_C[number_terms];
    for(unsigned long long int i=0;i<number_terms;i++)
    {
        list_terms[i]=S.list_terms[i];
    	list_integral_combinations[i]=S.list_integral_combinations[i];
    }
}

general_operator_analytic general_operator_analytic::operator~()
{
    general_operator_analytic result=*this;
    for(unsigned long long int i=0;i<number_terms;i++)
    {
        list_terms[i]=~list_terms[i];
        list_integral_combinations[i]=~list_integral_combinations[i];
    }
    return result;
}

void general_operator_analytic::print_operator_analytic(FILE* file_out)
{
    if(file_out!=NULL)
    {
        for(unsigned long long int i=0;i<number_terms;i++)
        {
        	fprintf(file_out, "[ ");
        	list_integral_combinations[i].print_combination_C(file_out);
			fprintf(file_out, " ]");
            list_terms[i].print_operator_product(file_out);
            if(i!=number_terms-1)
            {
                fprintf(file_out,"+");fflush(file_out);
            }
        }
    }
    else
    {
        for(unsigned long long int i=0;i<number_terms;i++)
        {
        	printf("[ ");
        	list_integral_combinations[i].print_combination_C(file_out);
			printf(" ]");
            list_terms[i].print_operator_product();
            if(i!=number_terms-1)
            {
                printf("+");
            }
        }
    }
}


void general_operator_analytic::print_operator_analytic_computed(zero_modes* ZM, scattering_states* SC,double alpha,FILE* file_out)
{
    if(file_out!=NULL)
    {
        for(unsigned long long int i=0;i<number_terms;i++)
        {
            fprintf(file_out, "[ ");
            complex coefficient_current=list_integral_combinations[i].compute(ZM, SC,alpha);
            fprintf(file_out, "%.15le + i %.15le ]", coefficient_current.re, coefficient_current.im);
            list_terms[i].print_operator_product(file_out);
            if(i!=number_terms-1)
            {
                fprintf(file_out,"+");fflush(file_out);
            }
        }
    }
    else
    {
        for(unsigned long long int i=0;i<number_terms;i++)
        {
            printf("[ ");
             complex coefficient_current=list_integral_combinations[i].compute(ZM, SC,alpha);
            printf("%.15le + i %.15le ]", coefficient_current.re, coefficient_current.im);
            printf(" ]");
            list_terms[i].print_operator_product();
            if(i!=number_terms-1)
            {
                printf("+");
            }
        }
    }
}

void general_operator_analytic::add_term(C_coefficient factor_in, operator_product P, unsigned long long int index)
{
    list_terms[index]=P;
    list_integral_combinations[index]=linear_combination_C (1.0,factor_in);
}
void general_operator_analytic::add_term(linear_combination_C factor_in, operator_product P, unsigned long long int index)
{
    list_terms[index]=P;
    list_integral_combinations[index]=factor_in;
}
void general_operator_analytic::join_term(C_coefficient factor_in, complex add_factor, operator_product placeholder, unsigned long long int index)
{
    list_integral_combinations[index]=list_integral_combinations[index] + add_factor * factor_in;
}



general_operator_analytic operator +(general_operator_analytic S1, general_operator_analytic S2)
{//simple combination
    general_operator_analytic result(S1.number_terms+S2.number_terms);
    for(unsigned long long int i=0;i<result.number_terms;i++)
    {
        if(i<S1.number_terms)
        {
            result.list_terms[i]=S1.list_terms[i];
	    result.list_integral_combinations[i]=S1.list_integral_combinations[i];
        }
        else
        {
            result.list_terms[i]=S2.list_terms[i-S1.number_terms];
	    result.list_integral_combinations[i]=S2.list_integral_combinations[i-S1.number_terms];
        }
    }
    return result;
}
general_operator_analytic operator -(general_operator_analytic S1, general_operator_analytic S2)
{
    return S1+ (-1.0) * S2;
}


general_operator_analytic operator *(general_operator_analytic S, complex C)
{
    return C*S;
}
general_operator_analytic operator *(complex C, general_operator_analytic S)
{
    general_operator_analytic result;
    result=S;
    for(unsigned long long int i=0;i<result.number_terms;i++)
    {
        result.list_terms[i]=C * result.list_terms[i];
    }
    return result;
}
general_operator_analytic operator /(general_operator_analytic S, complex C)
{
    return (1.0/C) * S;
}
general_operator_analytic operator *(general_operator_analytic S, double C)
{
    return complex(C,0.0)*S;
}
general_operator_analytic operator *(double C, general_operator_analytic S)
{
    return complex(C,0.0) * S;
}
general_operator_analytic operator /(general_operator_analytic S, double C)
{
    return complex(1.0/C,0.0) * S;
}




general_operator_analytic operator *(general_operator_analytic S, operator_product P)
{
    general_operator_analytic result;
    result=S;
    for(unsigned long long int i=0;i<result.number_terms;i++)
    {
        result.list_terms[i]=result.list_terms[i] * P;
    }
    return result;
}
general_operator_analytic operator *(operator_product P, general_operator_analytic S)
{
    general_operator_analytic result;
    result=S;
    for(unsigned long long int i=0;i<result.number_terms;i++)
    {
        result.list_terms[i]=P * result.list_terms[i];
    }
    return result;
}
general_operator_analytic operator *(general_operator_analytic S, operator_create_annihilate a)
{
    return S*operator_product(a);
}
general_operator_analytic operator *(operator_create_annihilate a, general_operator_analytic S)
{
    return operator_product(a) * S;
}




general_operator_analytic operator *(operator_product P, linear_combination_C C)
{
    return general_operator_analytic(C, P);
}
general_operator_analytic operator *(linear_combination_C C, operator_product P)
{
    return general_operator_analytic(C, P);
}


general_operator_analytic operator *(operator_product P, C_coefficient C)
{
    return general_operator_analytic(linear_combination_C(1.0, C), P);
}
general_operator_analytic operator *(C_coefficient C, operator_product P)
{
    return general_operator_analytic(linear_combination_C(1.0, C), P);
}



//operators only act on |ket-> vectors 
general_vector_state_analytic operator* (general_operator_analytic S, general_vector_state alpha_vec)
{
    if(alpha_vec.flag_conjugate)
    {
        basis_vector_state vacuum;
        general_vector_state_analytic result_zero(linear_combination_C(),vacuum);
        return result_zero;
    }
    general_vector_state* results=new general_vector_state[S.number_terms];
    bool** checked=new bool*[S.number_terms];
    basis_vector_state* full_basis;
    linear_combination_C* all_coefficients;
    unsigned long long int full_dimensionality=0;
    for(unsigned long long int i=0;i<S.number_terms;i++)
    {
        results[i]=S.list_terms[i] * alpha_vec;
        full_dimensionality+=results[i].current_space_dim;
        checked[i]=new bool[results[i].current_space_dim];
        for(unsigned long long int j=0; j<results[i].current_space_dim;j++)
        {
            checked[i][j]=false;
        }
    }
    full_basis=new basis_vector_state[full_dimensionality];
    all_coefficients=new linear_combination_C[full_dimensionality];
    unsigned long long int global_index=0;
    for(unsigned long long int count_vector=0;count_vector<S.number_terms;count_vector++)
    {
        for(unsigned long long int count_basis=0;count_basis<results[count_vector].current_space_dim; count_basis++)
        {
            if(!checked[count_vector][count_basis])
            {
                checked[count_vector][count_basis]=true;
                linear_combination_C global_sum=results[count_vector].basis_coefficients[count_basis]*S.list_integral_combinations[count_vector];
                for(unsigned long long int count_vector1=0;count_vector1<S.number_terms;count_vector1++)
                {
                    for(unsigned long long int count_basis1=0;count_basis1<results[count_vector1].current_space_dim; count_basis1++)
                    {
                        if(checked[count_vector1][count_basis1])
                           continue;
                        if(results[count_vector].basis_vectors[count_basis]==results[count_vector1].basis_vectors[count_basis1])
                        {    
                            global_sum=global_sum+results[count_vector1].basis_coefficients[count_basis1]*S.list_integral_combinations[count_vector1];
                            checked[count_vector1][count_basis1]=true;
                        }
                    }
                }
                if (fabs(global_sum)>__PRECISION_ED)
                {
                    full_basis[global_index]=results[count_vector].basis_vectors[count_basis];
                    all_coefficients[global_index]=global_sum;
                    global_index++;
                }
            }
        }
    }

    general_vector_state_analytic final_result(all_coefficients, full_basis, global_index);
    for(unsigned long long int i=0;i<S.number_terms;i++)
    {
       delete[]checked[i];
    }
    delete[]checked;
    delete[]results;
    delete[]all_coefficients;
    delete[]full_basis;

    return final_result;
}
general_vector_state_analytic operator* (general_operator_analytic S, basis_vector_state alpha_vec)
{
    general_vector_state buffer;
    buffer=alpha_vec;
    return S * buffer;
}


 


