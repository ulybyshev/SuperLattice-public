#include "exact_diagonalization/general_operator.h"


general_operator::general_operator()
{
    number_terms=1;
    list_terms=new operator_product[1];
    list_terms[0]=0.0;
}
general_operator::general_operator(unsigned long long int number_terms_in)
{
    number_terms=number_terms_in;
    list_terms=new operator_product[number_terms];
    for(unsigned long long int i=0;i<number_terms;i++)
    {
        list_terms[i]=0.0;
    }
}


void general_operator::format(unsigned long long int number_terms_in)
{
    delete[] list_terms;
    number_terms=number_terms_in;
    list_terms=new operator_product[number_terms];
}
void general_operator::add_term(C_coefficient placeholder, operator_product additional_term, unsigned long long int additional_term_index)
{
    list_terms[additional_term_index]=additional_term;
}
void general_operator::add_term(linear_combination_C placeholder, operator_product additional_term, unsigned long long int additional_term_index)
{
    list_terms[additional_term_index]=additional_term;
}
void general_operator::join_term(C_coefficient placeholder, complex add_factor, operator_product additional_term, unsigned long long int index)
{
    list_terms[index].constant_factor=list_terms[index].constant_factor + add_factor*additional_term.constant_factor;
}
complex general_operator::compute_coefficient(unsigned long long int placeholder1, zero_modes* placeholder2, scattering_states* placeholder3,double placeholder4)
{
    return complex(1.0,0.0);
}
complex general_operator::return_coefficient(unsigned long long int placeholder)
{
    return complex(1.0,0.0);
}



general_operator::general_operator(operator_create_annihilate a)
{
    number_terms=1;
    list_terms=new operator_product[1];
    list_terms[0]=a;
}
general_operator::general_operator(complex factor_in, operator_create_annihilate a)
{
    number_terms=1;
    list_terms=new operator_product[1];
    list_terms[0]=factor_in*a;
}
general_operator::general_operator(complex factor_in)
{
    number_terms=1;
    list_terms=new operator_product[1];
    list_terms[0]=factor_in;
}

general_operator::general_operator(double factor_in)
{
    number_terms=1;
    list_terms=new operator_product[1];
    list_terms[0]=factor_in;
}

general_operator::general_operator(operator_product P)
{
    number_terms=1;
    list_terms=new operator_product[1];
    list_terms[0]=P;
}
    
general_operator::~general_operator()
{
    delete[] list_terms;
}

general_operator::general_operator(const general_operator& S)
{
    number_terms=S.number_terms;
    list_terms=new operator_product[number_terms];
    for(unsigned long long int i=0;i<number_terms;i++)
        list_terms[i]=S.list_terms[i];
}
void general_operator::operator = (general_operator S)
{
    delete[] list_terms;
    number_terms=S.number_terms;
    list_terms=new operator_product[number_terms];
    for(unsigned long long int i=0;i<number_terms;i++)
        list_terms[i]=S.list_terms[i];
}
void general_operator::operator = (operator_product P)
{
    delete[] list_terms;
   number_terms=1;
    list_terms=new operator_product[1];
    list_terms[0]=P;
}
void general_operator::operator = (operator_create_annihilate a)
{
   delete[] list_terms;
   number_terms=1;
    list_terms=new operator_product[1];
    list_terms[0]=a;
}
void general_operator::operator = (complex factor_in)
{
 delete[] list_terms;
   number_terms=1;
    list_terms=new operator_product[1];
    list_terms[0]=factor_in;
}
void general_operator::operator = (double factor_in)
{
delete[] list_terms;
   number_terms=1;
    list_terms=new operator_product[1];
    list_terms[0]=factor_in;
}


general_operator  general_operator::operator~()
{
    general_operator  result(this->number_terms);
    for(unsigned long long int i=0;i<result.number_terms;i++)
    {
        result.list_terms[i]=~(this->list_terms[i]);
    }
    return result;
}


void general_operator::print_operator(FILE* file_out)
{
    if(file_out!=NULL)
    {
        for(unsigned long long int i=0;i<number_terms;i++)
        {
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
            list_terms[i].print_operator_product();
            if(i!=number_terms-1)
            {
                printf("+");
            }
        }
    }
}




general_operator operator +(general_operator S1, general_operator S2)
{//simple combination
    general_operator result(S1.number_terms+S2.number_terms);
    for(unsigned long long int i=0;i<result.number_terms;i++)
    {
        if(i<S1.number_terms)
        {
            result.list_terms[i]=S1.list_terms[i];
        }
        else
        {
            result.list_terms[i]=S2.list_terms[i-S1.number_terms];
        }
    }
    return result;
}
general_operator operator -(general_operator S1, general_operator S2)
{
    return S1+ (-1.0) * S2;
}

general_operator operator +(general_operator S, operator_product P)
{
    return S+general_operator(P);
}
general_operator operator -(general_operator S, operator_product P)
{
    return S+ (-1.0)*general_operator(P);   
}
general_operator operator +(general_operator S, operator_create_annihilate a)
{
    return S+general_operator(a);
}
general_operator operator -(general_operator S, operator_create_annihilate a)
{
    return S+ (-1.0) * general_operator(a);
}
general_operator operator +(operator_product P, general_operator S)
{
    return S+P;
}
general_operator operator -(operator_product P,general_operator S)
{
    return (-1.0) * S + P;
}
general_operator operator +(operator_create_annihilate a, general_operator S)
{
     return S + a;   
}
general_operator operator -(operator_create_annihilate a, general_operator S)
{
    return (-1.0) * S +a;
}
general_operator operator +(general_operator S, complex C)
{
    return S+general_operator(C);
}
general_operator operator -(general_operator S, complex C)
{
     return S+ (-1.0) * general_operator(C);   
}
general_operator operator +(general_operator S, double C)
{
     return S+general_operator(C);   
}
general_operator operator -(general_operator S, double C)
{
      return S+ (-1.0) * general_operator(C);      
}

general_operator operator +(complex C, general_operator S)
{
    return S+general_operator(C);
}
general_operator operator -(complex C, general_operator S)
{
    return (-1.0)*S+general_operator(C);
}
general_operator operator +(double C, general_operator S)
{
    return S+general_operator(C);
}
general_operator operator -(double C, general_operator S)
{
    return (-1.0)*S+general_operator(C);
}


general_operator operator *(general_operator S, complex C)
{
    return C*S;
}
general_operator operator *(complex C, general_operator S)
{
    general_operator result;
    result=S;
    for(unsigned long long int i=0;i<result.number_terms;i++)
    {
        result.list_terms[i]=C * result.list_terms[i];
    }
    return result;
}
general_operator operator /(general_operator S, complex C)
{
    return (1.0/C) * S;
}
general_operator operator *(general_operator S, double C)
{
    return complex(C,0.0)*S;
}
general_operator operator *(double C, general_operator S)
{
    return complex(C,0.0) * S;
}
general_operator operator /(general_operator S, double C)
{
    return complex(1.0/C,0.0) * S;
}

//operators only act on |ket-> vectors 
general_vector_state operator* (general_operator S, general_vector_state alpha)
{
    if(alpha.flag_conjugate)
    {
        basis_vector_state vacuum;
        general_vector_state result_zero(0.0,vacuum);
        return result_zero;
    }
    general_vector_state* results=new general_vector_state[S.number_terms];
    bool** checked=new bool*[S.number_terms];
    basis_vector_state* full_basis;
    complex* all_coefficients;
   unsigned long long int full_dimensionality=0;
    for(unsigned long long int i=0;i<S.number_terms;i++)
    {
        results[i]=S.list_terms[i] * alpha;
        full_dimensionality+=results[i].current_space_dim;
        checked[i]=new bool[results[i].current_space_dim];
        for(unsigned long long int j=0; j<results[i].current_space_dim;j++)
        {
            checked[i][j]=false;
        }
    }
    full_basis=new basis_vector_state[full_dimensionality];
    all_coefficients=new complex[full_dimensionality];
    unsigned long long int global_index=0;
    for(unsigned long long int count_vector=0;count_vector<S.number_terms;count_vector++)
    {
        for(unsigned long long int count_basis=0;count_basis<results[count_vector].current_space_dim; count_basis++)
        {
            if(!checked[count_vector][count_basis])
            {
                checked[count_vector][count_basis]=true;
                complex global_sum=results[count_vector].basis_coefficients[count_basis];
                for(unsigned long long int count_vector1=0;count_vector1<S.number_terms;count_vector1++)
                {
                    for(unsigned long long int count_basis1=0;count_basis1<results[count_vector1].current_space_dim; count_basis1++)
                    {
                        if(checked[count_vector1][count_basis1])
                           continue;
                        if(results[count_vector].basis_vectors[count_basis]==results[count_vector1].basis_vectors[count_basis1])
                        {    global_sum=global_sum+results[count_vector1].basis_coefficients[count_basis1];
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

    general_vector_state final_result(all_coefficients, full_basis, global_index);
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
general_vector_state operator* (general_operator S, basis_vector_state alpha)
{
    general_vector_state buffer;
    buffer=alpha;
    return S * buffer;
}



general_operator operator *(general_operator S1, general_operator S2)
{
    general_operator result(S1.number_terms * S2.number_terms);
    unsigned long long int global_index=0;
    for(unsigned long long int i=0;i<S1.number_terms;i++)
    {
        for(unsigned long long int j=0;j<S2.number_terms;j++)
        {
            result.list_terms[global_index]=S1.list_terms[i] * S2.list_terms[j];
            global_index++;
        }
    }
    return result;
}

general_operator operator *(general_operator S, operator_product P)
{
    general_operator result;
    result=S;
    for(unsigned long long int i=0;i<result.number_terms;i++)
    {
        result.list_terms[i]=result.list_terms[i] * P;
    }
    return result;
}
general_operator operator *(operator_product P, general_operator S)
{
    general_operator result;
    result=S;
    for(unsigned long long int i=0;i<result.number_terms;i++)
    {
        result.list_terms[i]=P * result.list_terms[i];
    }
    return result;
}
general_operator operator *(general_operator S, operator_create_annihilate a)
{
    return S*operator_product(a);
}
general_operator operator *(operator_create_annihilate a, general_operator S)
{
    return operator_product(a) * S;
}




general_operator operator +(operator_product P, complex C)
{
    return general_operator(P) + C;
}
general_operator operator -(operator_product P, complex C)
{
    return general_operator(P) - C;
}
general_operator operator +(operator_product P, double C)
{
    return general_operator(P) + C;
}
general_operator operator -(operator_product P, double C)
{
    return general_operator(P) - C;
}



general_operator operator +(operator_product P1, operator_product P2)
{
    return general_operator(P1) +general_operator(P2);
}
general_operator operator -(operator_product P1, operator_product P2)
{
    return general_operator(P1) -general_operator(P2);
}




general_operator operator +(complex C, operator_product P)
{
    return general_operator(P) + C;
}
general_operator operator -(complex C, operator_product P)
{
    return C - general_operator(P);
}
general_operator operator +(double C, operator_product P)
{
    return general_operator(P) + C;
}
general_operator operator -(double C, operator_product P)
{
    return C- general_operator(P) - C;
}
general_operator COMM(general_operator A, general_operator B)
{
    return COMM(&A, &B);
}


general_operator COMM(general_operator* A, general_operator* B)
{
    //maybe identify comuting operator products (all operators are different) 
    general_operator result_all(2*A->number_terms*B->number_terms);
    unsigned long long int number_nonzero_terms=0;
    for(int count_termA=0; count_termA<A->number_terms; count_termA++)
    for(int count_termB=0; count_termB<B->number_terms; count_termB++)
    {
        if(fabs(A->list_terms[count_termA].constant_factor)<_TOLERANCE_ZERO_HOPPING || (fabs(B->list_terms[count_termB].constant_factor)<_TOLERANCE_ZERO_HOPPING 
                || A->list_terms[count_termA].number_operators<2 || B->list_terms[count_termB].number_operators<2 ) )
                continue;


        bool flag_coincidence=false;
        for(int count_opA=0; count_opA<A->list_terms[count_termA].number_operators-1 && !flag_coincidence;count_opA++)
        for(int count_opB=0; count_opB<B->list_terms[count_termB].number_operators-1;count_opB++)
        {
            if(A->list_terms[count_termA].list_operators[count_opA+1]==~B->list_terms[count_termB].list_operators[count_opB+1] )
            {
                flag_coincidence=true;
                break;
            }
        }
        if(flag_coincidence)
        {
            result_all.list_terms[number_nonzero_terms]=A->list_terms[count_termA]*B->list_terms[count_termB];
            number_nonzero_terms++;
            result_all.list_terms[number_nonzero_terms]=-B->list_terms[count_termB]*A->list_terms[count_termA];
            number_nonzero_terms++;
        }
        else
        {
            bool flag_coincidence1=false;
            for(int count_opA=0; count_opA<A->list_terms[count_termA].number_operators-1 && !flag_coincidence1;count_opA++)
            for(int count_opB=0; count_opB<B->list_terms[count_termB].number_operators-1;count_opB++)
            {
                if(A->list_terms[count_termA].list_operators[count_opA+1]==B->list_terms[count_termB].list_operators[count_opB+1] )
                {
                  flag_coincidence1=true;
                    break;
                }
            }
            if(!flag_coincidence1)
            {
                if(((A->list_terms[count_termA].number_operators-1)*(B->list_terms[count_termB].number_operators-1))%2!=0)
                {
                     result_all.list_terms[number_nonzero_terms]=2.0* A->list_terms[count_termA]*B->list_terms[count_termB];
                    number_nonzero_terms++;
                }
            }
        }
    }
    //final formation of the result
    general_operator result_fin(number_nonzero_terms);
    for(int count_term=0; count_term<number_nonzero_terms; count_term++)
    {
        result_fin.list_terms[count_term]=result_all.list_terms[count_term];
    }
    return result_fin;
}


general_operator COMM(general_operator A, operator_product B)
{
    general_operator buffer(B);
     return COMM(&A, &buffer);
}
general_operator COMM(operator_product A, general_operator B)
{
    general_operator buffer(A);
     return COMM(&buffer, &B);
}
general_operator COMM(general_operator A, operator_create_annihilate B)
{
    general_operator buffer(B);
     return COMM(&A, &buffer);
}
general_operator COMM(operator_create_annihilate A, general_operator B)
{
    general_operator buffer(A);
     return COMM(&buffer, &B);
}
general_operator COMM(general_operator A, complex B)
{
    return general_operator(0.0);
}
general_operator COMM( complex A, general_operator B)
{
    return general_operator(0.0);
}
general_operator COMM(general_operator A, double B)
{
    return general_operator(0.0);
}
general_operator COMM(double A, general_operator B)
{
    return general_operator(0.0);
}


//functions for normal ordering
bool check_inverse_normal_order(operator_product* input_product)
{
    if(input_product->number_operators<=2)
    {
        return true;  
    }
    for(int operator_count=0; operator_count<input_product->number_operators-2;operator_count++)
    {
        if(input_product->list_operators[operator_count+1].flag_conjugate && !(input_product->list_operators[operator_count+2].flag_conjugate) )
        {
            return false;
        }
    }
    return true;
}

//this function already assumes that the opertor is in inverse normal order
//returns 1 if both creation and annihilation operators are sorted in ascending order, and there are no repetitions leading to zero operator product
//return 0 if repetitions are discovered 
//return -1 if no repetitions are dectedm but order is not ascending
int check_ascending(operator_product* input_product)
{
    int number_creation_operators=0, number_annihilation_operators=0;

    if(input_product->number_operators<3)
        return 1;
    
    for(int operator_count=0; operator_count<input_product->number_operators-1;operator_count++)
    {   
         if(input_product->list_operators[operator_count+1].flag_conjugate)
                number_creation_operators++;
    }
    number_annihilation_operators=input_product->number_operators-1-number_creation_operators;

    for (int delta_index=0; delta_index<2; delta_index++)
    {
        int shift, limit;
        if(delta_index==0)
        {
            limit=number_annihilation_operators;
            shift=0;
        }
        else
        {
            limit=number_creation_operators;
            shift=number_annihilation_operators;            
        }
    for(int operator_count=shift; operator_count< shift + limit-1;operator_count++)
    {  
        if(input_product->list_operators[operator_count+1]==input_product->list_operators[operator_count+2])
        {
           return 0;
        }

        //defining conditions for permutation
        bool flag_permute=false;
        if(!(input_product->list_operators[operator_count+1].spin) && input_product->list_operators[operator_count+2].spin)
            flag_permute=true;
        else if(input_product->list_operators[operator_count+1].spin==input_product->list_operators[operator_count+2].spin 
                && input_product->list_operators[operator_count+1].index_site>input_product->list_operators[operator_count+2].index_site)
                flag_permute=true;
        
        if(flag_permute)
        {
            return -1;
        }
    }
    }
    return 1;
}


//same for the whole general_operator
int check_ascending(general_operator* input_operator)
{
    for(unsigned long long int count_term=0; count_term<input_operator->number_terms; count_term++)
    {
        int current_res= check_ascending(&(input_operator->list_terms[count_term]));
        if( current_res==-1 ) 
            return -1;
        else if( current_res==0 )
            return 0;
    }
    return 1;
}

 



bool sort_ascending(operator_product* input_product)
{
    int number_creation_operators=0, number_annihilation_operators=0;
    bool flag_result=true;
    if(input_product->number_operators<3)
        return true;
    
    for(int operator_count=0; operator_count<input_product->number_operators-1;operator_count++)
    {   
         if(input_product->list_operators[operator_count+1].flag_conjugate)
                number_creation_operators++;
    }
    number_annihilation_operators=input_product->number_operators-1-number_creation_operators;
    //sorting creation and annihilation operators
    int count_permutations=0;
    for (int delta_index=0; delta_index<2; delta_index++)
    {
        int shift, limit;
        if(delta_index==0)
        {
            limit=number_annihilation_operators;
            shift=0;
        }
        else
        {
            limit=number_creation_operators;
            shift=number_annihilation_operators;            
        }
    for(int passes_count=0; passes_count< limit-1;passes_count++)
    for(int operator_count=shift; operator_count< shift + limit-1;operator_count++)
    {  
        if(input_product->list_operators[operator_count+1]==input_product->list_operators[operator_count+2])
        {
            flag_result=false;
            goto final_output;
        }

        //defining conditions for permutation
        bool flag_permute=false;
        if(!(input_product->list_operators[operator_count+1].spin) && input_product->list_operators[operator_count+2].spin)
            flag_permute=true;
        else if(input_product->list_operators[operator_count+1].spin==input_product->list_operators[operator_count+2].spin 
                && input_product->list_operators[operator_count+1].index_site>input_product->list_operators[operator_count+2].index_site)
                flag_permute=true;
        
        if(flag_permute)
        {
            operator_create_annihilate buffer=input_product->list_operators[operator_count+1];
            input_product->list_operators[operator_count+1]=input_product->list_operators[operator_count+2];
            input_product->list_operators[operator_count+2]=buffer;
            count_permutations++;
        }
    }
    }
    if(count_permutations%2==1)
    {
        input_product->constant_factor=-input_product->constant_factor;
    }   
final_output:
    if(!flag_result)
    {
        *input_product=0.0;
    }
    return flag_result;
}


bool are_sorted_equivalent(operator_product* input_productA, operator_product* input_productB)
{
    if(input_productA->number_operators!=input_productB->number_operators)
    {
        return false;
    }
    for(int operator_count=0; operator_count<input_productA->number_operators-1;operator_count++)
    {
        if(input_productA->list_operators[operator_count+1]!=input_productB->list_operators[operator_count+1])
            return false;
    }
    return true;
}


general_operator remove_repeated_products(general_operator* input_operator)
{
    unsigned long long int count_term=0;
    while(count_term<input_operator->number_terms)
    {
         if(fabs(input_operator->list_terms[count_term].constant_factor)<_TOLERANCE_ZERO_HOPPING)
         {
            count_term++;
            continue;
         }
        //compare all subsequent terms in input_operator with current term
        unsigned long long int first_non_equivalent_term=input_operator->number_terms;
        for(unsigned long long int count_remaining_terms=count_term+1; count_remaining_terms<input_operator->number_terms; count_remaining_terms++)
        {
            if(fabs(input_operator->list_terms[count_remaining_terms].constant_factor)<_TOLERANCE_ZERO_HOPPING)
                continue;
            if(are_sorted_equivalent(&(input_operator->list_terms[count_term]),  &(input_operator->list_terms[count_remaining_terms])))
            {
                input_operator->list_terms[count_term].constant_factor= input_operator->list_terms[count_term].constant_factor + input_operator->list_terms[count_remaining_terms].constant_factor;
                input_operator->list_terms[count_remaining_terms].constant_factor=0.0;
            }
            else
            {
                if(first_non_equivalent_term==input_operator->number_terms)
                    first_non_equivalent_term=count_remaining_terms;
            }
        }
        count_term=first_non_equivalent_term;
    }

    unsigned long long int count_nonzero_terms=0;
    for(unsigned long long int count_remaining_terms=0; count_remaining_terms<input_operator->number_terms; count_remaining_terms++)
    {
         if(fabs(input_operator->list_terms[count_remaining_terms].constant_factor)>_TOLERANCE_ZERO_HOPPING)
         {
            count_nonzero_terms++;
         }
    }

    general_operator result_fin(count_nonzero_terms);
    count_nonzero_terms=0;
    for(unsigned long long int count_remaining_terms=0; count_remaining_terms<input_operator->number_terms; count_remaining_terms++)
    {
         if(fabs(input_operator->list_terms[count_remaining_terms].constant_factor)>_TOLERANCE_ZERO_HOPPING)
         {
            result_fin.list_terms[count_nonzero_terms]=input_operator->list_terms[count_remaining_terms];
            count_nonzero_terms++;
         }
    }
    return result_fin;
}


bool check_inverse_normal_order_equal(operator_product* input_product, int* number_creation)
{
    bool flag_result=true;
    int number_creation_operators=0;
    if(input_product->number_operators<1)
    {
        flag_result=false;
        number_creation_operators=0;
    }
    else if(input_product->number_operators==1)
    {
        flag_result=true;
        number_creation_operators=0;
    }
    else if(input_product->number_operators==2)
    {
        flag_result=false;
        number_creation_operators=input_product->list_operators[1].flag_conjugate ? 1 : 0;
    }
    else
    {
        for(int operator_count=0; operator_count<input_product->number_operators-1;operator_count++)
        {
            if(operator_count!=input_product->number_operators-2)
            {
                if(input_product->list_operators[operator_count+1].flag_conjugate && !(input_product->list_operators[operator_count+2].flag_conjugate) )
                {
                    flag_result=false;
                }
            }
            if(input_product->list_operators[operator_count+1].flag_conjugate)
                number_creation_operators++;
        }
        if(number_creation_operators!=input_product->number_operators-1-number_creation_operators)
            flag_result=false;
    }

    if(number_creation!=NULL)
        *number_creation=number_creation_operators;
    return flag_result;
}


general_operator elementary_commutation(operator_product* input_product, bool* flag_fin)
{
    if(input_product->number_operators<=2) 
    {
        if(flag_fin!=NULL)
            *flag_fin=true;
        return general_operator(*input_product);
    }

    for(int operator_count=0; operator_count<input_product->number_operators-2;operator_count++)
    {
        if(input_product->list_operators[operator_count+1].flag_conjugate && !(input_product->list_operators[operator_count+2].flag_conjugate) )
        {
             //second term - with commuted operators
            operator_product term2(input_product->number_operators);
            term2.constant_factor=-input_product->constant_factor;
            int term2_index=1;
            for(int prod_count=0; prod_count<input_product->number_operators-1; prod_count++)
            {
                if(prod_count!=operator_count && prod_count!=operator_count+1)
                {
                    term2.list_operators[term2_index]=input_product->list_operators[prod_count+1];
                    term2_index++;
                }
                else if(prod_count==operator_count)
                {
                    term2.list_operators[term2_index]=input_product->list_operators[operator_count+2];
                    term2_index++;
                }
                else
                {
                    term2.list_operators[term2_index]=input_product->list_operators[operator_count+1];
                    term2_index++;          
                }
            }

            if(input_product->list_operators[operator_count+1].spin==input_product->list_operators[operator_count+2].spin &&
                input_product->list_operators[operator_count+1].index_site==input_product->list_operators[operator_count+2].index_site)
            {
                operator_product term1(input_product->number_operators-2);
                term1.constant_factor=input_product->constant_factor;
                int term1_index=1;
                //first term - all operators except those which are being commuted
                for(int prod_count=0; prod_count<input_product->number_operators-1; prod_count++)
                {
                    if(prod_count!=operator_count && prod_count!=operator_count+1)
                    {
                        term1.list_operators[term1_index]=input_product->list_operators[prod_count+1];
                        term1_index++;
                    }
                }
                
                //both terms returned
                if(flag_fin!=NULL)
                    *flag_fin=false;
                return term2+term1;

            }
           
            //only one commutation
            if(flag_fin!=NULL)
                *flag_fin=false;
            return general_operator(term2);
        }
    }
    //no need to commute further
     if(flag_fin!=NULL)
            *flag_fin=true;
     return general_operator(*input_product);
}



//functions to speedup inverse normal ordering
general_operator build_general_operator_from_terms(const std::vector<operator_product>& terms)
{
    general_operator result(static_cast<unsigned long long int>(terms.size()));
    for(unsigned long long int term_index=0; term_index<terms.size(); term_index++)
    {
            result.list_terms[term_index]=terms[term_index];
    }
    return result;
}

void inverse_normal_ordering_collect(general_operator * input_operator, int stage_number, std::vector<operator_product>& collected_terms)
{
   if(stage_number==0)//quick check that the operator is already ordered 
    {
        bool already_sorted=true;
        for(unsigned long long int count_term=0; count_term<input_operator->number_terms; count_term++)
        {
            if(check_inverse_normal_order(&(input_operator->list_terms[count_term])) )
            {
                if(check_ascending(&(input_operator->list_terms[count_term]))!=1)
                    already_sorted=false;
            }
            else
            {
                already_sorted=false;
            }   
        }
        if(already_sorted)
        {   
            general_operator reduced=remove_repeated_products(input_operator);

            collected_terms.insert(
                collected_terms.end(),
                std::make_move_iterator(reduced.list_terms),
                std::make_move_iterator(reduced.list_terms + reduced.number_terms) 
            );
            return;
        }
    }
    
    for(unsigned long long int count_term=0; count_term<input_operator->number_terms; count_term++)
    {
        if(check_inverse_normal_order(&(input_operator->list_terms[count_term])))
        {
            if(sort_ascending(&(input_operator->list_terms[count_term])))
                collected_terms.push_back(input_operator->list_terms[count_term]);
        }
        else
        {
            general_operator intermediate_result = elementary_commutation(&(input_operator->list_terms[count_term]));
            std::vector<operator_product> nested_terms;
            inverse_normal_ordering_collect(&intermediate_result, stage_number+1, nested_terms);

            collected_terms.insert(
                collected_terms.end(),
                std::make_move_iterator(nested_terms.begin()),
                std::make_move_iterator(nested_terms.end())
            );
        }
    }
}


general_operator inverse_normal_ordering(general_operator* input_operator)
{
    std::vector<operator_product> collected_terms;
    collected_terms.reserve(input_operator->number_terms);
    inverse_normal_ordering_collect(input_operator, 0, collected_terms);

    general_operator result = build_general_operator_from_terms(collected_terms);

    return remove_repeated_products(&result);  
}


general_operator inverse_normal_ordering_2op(general_operator* input_operatorS, general_operator* input_operatorL)
{
    
    unsigned long long int count_irregular_terms=0;
    complex general_constant(0.0,0.0);
    //first we define how many terms are expected in the irregualr (non-commuting part) of the general operator
    for(unsigned long long int count_termS=0; count_termS<input_operatorS->number_terms; count_termS++)
    for(unsigned long long int count_termL=0; count_termL<input_operatorL->number_terms; count_termL++)
    {
        int number_creationS=0, number_annihilationS=0,
        number_creationL=0, number_annihilationL=0;

        bool buffer=check_inverse_normal_order_equal(&(input_operatorS->list_terms[count_termS]), &number_creationS);
        number_annihilationS=input_operatorS->list_terms[count_termS].number_operators-1-number_creationS;

        buffer=check_inverse_normal_order_equal(&(input_operatorL->list_terms[count_termL]), &number_creationL);
        number_annihilationL=input_operatorL->list_terms[count_termL].number_operators-1-number_creationL;
        
        //check that there are no equivalent operators among creation for S term and anihilation for L term
        int flag_equivalence=false;
        for(int count_opS=0; count_opS<number_creationS && !flag_equivalence; count_opS++)
        {
            for(int count_opL=0; count_opL<number_annihilationL; count_opL++)
            {
                if(input_operatorS->list_terms[count_termS].list_operators[count_opS+1+number_annihilationS] == ~(input_operatorL->list_terms[count_termL].list_operators[count_opL+1]) )
                {
                    flag_equivalence=true; break;
                }
            }
        }
        if(flag_equivalence)
        {
            //usual procedure of normal ordering
            general_operator current_product=input_operatorS->list_terms[count_termS] * input_operatorL->list_terms[count_termL];
            general_operator current_product1=inverse_normal_ordering(&current_product);
            current_product=remove_repeated_operators_terms(&current_product1);
            current_product1=remove_non_equal_terms(&current_product);

            if(current_product1.number_terms==1 && current_product1.list_terms[0].number_operators==1)
                general_constant=general_constant+current_product1.list_terms[0].constant_factor;
            else
                count_irregular_terms+=current_product1.number_terms;
        }
    }


    general_operator result_irregular(count_irregular_terms);
    count_irregular_terms=0;
    general_operator result_regular(input_operatorS->number_terms*input_operatorL->number_terms);
    unsigned long long int regular_terms_count=0;
    unsigned long long int regular_terms_nonzero_count=0;
    for(unsigned long long int count_termS=0; count_termS<input_operatorS->number_terms; count_termS++)
    for(unsigned long long int count_termL=0; count_termL<input_operatorL->number_terms; count_termL++)
    {
        int number_creationS=0, number_annihilationS=0,
        number_creationL=0, number_annihilationL=0;

        bool buffer=check_inverse_normal_order_equal(&(input_operatorS->list_terms[count_termS]), &number_creationS);
        number_annihilationS=input_operatorS->list_terms[count_termS].number_operators-1-number_creationS;

        buffer=check_inverse_normal_order_equal(&(input_operatorL->list_terms[count_termL]), &number_creationL);
        number_annihilationL=input_operatorL->list_terms[count_termL].number_operators-1-number_creationL;
        
        //check that there are no equivalent operators among creation for S term and anihilation for L term
        int flag_equivalence=false;
        for(int count_opS=0; count_opS<number_creationS && !flag_equivalence; count_opS++)
        {
            for(int count_opL=0; count_opL<number_annihilationL; count_opL++)
            {
                if(input_operatorS->list_terms[count_termS].list_operators[count_opS+1+number_annihilationS] == ~(input_operatorL->list_terms[count_termL].list_operators[count_opL+1]) )
                {
                    flag_equivalence=true; break;
                }
            }
        }
        if(flag_equivalence)
        {
            //usual procedure of normal ordering
            general_operator current_product=input_operatorS->list_terms[count_termS] * input_operatorL->list_terms[count_termL];
            general_operator current_product1=inverse_normal_ordering(&current_product);
            current_product=remove_repeated_operators_terms(&current_product1);
            current_product1=remove_non_equal_terms(&current_product);


            if(!(current_product1.number_terms==1 && current_product1.list_terms[0].number_operators==1))
            for(unsigned long long int current_term_count=0; current_term_count<current_product1.number_terms; current_term_count++)
            {
                result_irregular.list_terms[count_irregular_terms]=current_product1.list_terms[current_term_count];
                count_irregular_terms++;
            }

            result_regular.list_terms[regular_terms_count]=operator_product(0.0);
            regular_terms_count++;
        }
        else
        {
            int global_count=1;
            operator_product current_product(number_creationS+number_creationL+number_annihilationS + number_annihilationL+1);
            current_product.constant_factor=input_operatorS->list_terms[count_termS].constant_factor*input_operatorL->list_terms[count_termL].constant_factor;
            int total_sign_count=number_creationS*number_annihilationL;
            current_product.constant_factor=total_sign_count%2==0 ? current_product.constant_factor : -current_product.constant_factor;

            if(fabs(current_product.constant_factor)>_TOLERANCE_ZERO_HOPPING)
            {
                for(int count_opS=0; count_opS<number_annihilationS; count_opS++)
                {
                    current_product.list_operators[global_count]=input_operatorS->list_terms[count_termS].list_operators[count_opS+1];
                    global_count++;
                }
                for(int count_opL=0; count_opL<number_annihilationL; count_opL++)
                {
                    current_product.list_operators[global_count]=input_operatorL->list_terms[count_termL].list_operators[count_opL+1];
                    global_count++;
                }
                for(int count_opS=0; count_opS<number_creationS; count_opS++)
                {
                    current_product.list_operators[global_count]=input_operatorS->list_terms[count_termS].list_operators[count_opS+1+number_annihilationS];
                    global_count++;
                }
                for(int count_opL=0; count_opL<number_creationL; count_opL++)
                {
                    current_product.list_operators[global_count]=input_operatorL->list_terms[count_termL].list_operators[count_opL+1+number_annihilationL];
                    global_count++;
                }

                general_operator current_product1(current_product);
                general_operator current_product2=remove_repeated_operators_terms(&current_product1);
                current_product1=remove_non_equal_terms(&current_product2);

                if(fabs(current_product1.list_terms[0].constant_factor)>_TOLERANCE_ZERO_HOPPING)
                {
                    result_regular.list_terms[regular_terms_count]=current_product1.list_terms[0];
                    regular_terms_nonzero_count++;
                }
                else
                    result_regular.list_terms[regular_terms_count]=operator_product(0.0);

                regular_terms_count++;
            }
        }
    }

    //formation of the final operator
    unsigned long long int all_terms_count=result_irregular.number_terms + regular_terms_nonzero_count+1;

    general_operator all_terms(all_terms_count);
    all_terms.list_terms[0]=general_constant;
    for(unsigned long long int count_term=0; count_term<result_irregular.number_terms; count_term++)
    {
        all_terms.list_terms[count_term+1]=result_irregular.list_terms[count_term];  
    }

    regular_terms_nonzero_count=0;
    for(unsigned long long int count_term=0; count_term<input_operatorS->number_terms*input_operatorL->number_terms; count_term++)
    {
        if(fabs(result_regular.list_terms[count_term].constant_factor)>_TOLERANCE_ZERO_HOPPING && result_regular.list_terms[count_term].number_operators>=1)
        {
            all_terms.list_terms[regular_terms_nonzero_count+result_irregular.number_terms+1]=result_regular.list_terms[count_term];
            regular_terms_nonzero_count++;
        }
    }

    general_operator final_result=remove_repeated_products(&all_terms);
    return final_result;
}

//TODO optimization by switching to predefined arrays from + operator
general_operator remove_non_equal_terms(general_operator* input_operator, bool flag_spins_separated)
{
    //quick check that operator already includes only terms with equal number of creation and annihilation operators
    bool flag_no_changes=true;
{
    for(unsigned long long int count_term=0; count_term<input_operator->number_terms; count_term++)
    {
        if((input_operator->list_terms[count_term].number_operators-1)%2!=0)
        {
            flag_no_changes=false;break;
        }

        if(input_operator->list_terms[count_term].number_operators-1==0)
        {
            flag_no_changes=false;
            break;
        }

        if(fabs(input_operator->list_terms[count_term].constant_factor)<_TOLERANCE_ZERO_HOPPING)
           flag_no_changes=false;

        int count_plus_up=0, count_plus_down=0;
        int count_minus_up=0, count_minus_down=0;
        for(int operator_count=0; operator_count<input_operator->list_terms[count_term].number_operators-1;operator_count++)
        {
            if(input_operator->list_terms[count_term].list_operators[operator_count+1].flag_conjugate)
            {
                if(input_operator->list_terms[count_term].list_operators[operator_count+1].spin)
                    count_plus_up++;
                else
                    count_plus_down++;
            }
            else
            {
                if(input_operator->list_terms[count_term].list_operators[operator_count+1].spin)
                    count_minus_up++;
                else
                    count_minus_down++;
            }
        }
        if(flag_spins_separated && ( count_plus_up!=count_minus_up || count_plus_down!=count_minus_down ) )
        {
            flag_no_changes=false;
            break;
        }
        else
        {
            if( (count_plus_up+count_plus_down)!=(count_minus_up+count_minus_down) )
            {
                flag_no_changes=false;
                break;
            }
        }
    }
}//end of quick check 

    general_operator result(0.0);

    if(flag_no_changes)
    {
        result=* input_operator;
        return result;
    }

    complex general_constant(0.0,0.0);
    bool flag_initiated=false;
    for(unsigned long long int count_term=0; count_term<input_operator->number_terms; count_term++)
    {
        if((input_operator->list_terms[count_term].number_operators-1)%2!=0)
            continue;

        if(input_operator->list_terms[count_term].number_operators-1==0)
        {
            general_constant=general_constant+input_operator->list_terms[count_term].constant_factor;
            continue;
        }

        if(fabs(input_operator->list_terms[count_term].constant_factor)<_TOLERANCE_ZERO_HOPPING)
            continue;

        int count_plus_up=0, count_plus_down=0;
        int count_minus_up=0, count_minus_down=0;
        for(int operator_count=0; operator_count<input_operator->list_terms[count_term].number_operators-1;operator_count++)
        {
            if(input_operator->list_terms[count_term].list_operators[operator_count+1].flag_conjugate)
            {
                if(input_operator->list_terms[count_term].list_operators[operator_count+1].spin)
                    count_plus_up++;
                else
                    count_plus_down++;
            }
            else
            {
                if(input_operator->list_terms[count_term].list_operators[operator_count+1].spin)
                    count_minus_up++;
                else
                    count_minus_down++;
            }
        }
        if(flag_spins_separated && ( count_plus_up!=count_minus_up || count_plus_down!=count_minus_down ) )
            continue;
        else
        {
            if( (count_plus_up+count_plus_down)!=(count_minus_up+count_minus_down) )
                continue;
        }

        
        if(!flag_initiated)
        {
            result=input_operator->list_terms[count_term];
            flag_initiated=true;
        }
        else
        {
            result=result+input_operator->list_terms[count_term];
        }
    }
    if(fabs(general_constant)>_TOLERANCE_ZERO_HOPPING)
        if(flag_initiated)
             return result+general_constant;
        else
            return general_operator(general_constant);
    else
        return result;
}


//TODO optimization by switching to predefined arrays from + operator
general_operator remove_repeated_operators_terms(general_operator* input_operator)
{
    general_operator result(0.0);
    bool flag_initiated=false;
    complex general_constant(0.0,0.0);
    for(unsigned long long int count_term=0; count_term<input_operator->number_terms; count_term++)
    {
        if(input_operator->list_terms[count_term].number_operators-1==0)
        {
            general_constant=general_constant+input_operator->list_terms[count_term].constant_factor;
            continue;
        }
        //identification of repeated creation operators
        bool flag_coincidence=false;
        for(int operator_count1=0; operator_count1<input_operator->list_terms[count_term].number_operators-1 && !flag_coincidence; operator_count1++)
        {
            for(int operator_count2=0; operator_count2<input_operator->list_terms[count_term].number_operators-1;operator_count2++)
            {
                if(operator_count1==operator_count2)
                    continue;

                if(input_operator->list_terms[count_term].list_operators[operator_count1+1]==input_operator->list_terms[count_term].list_operators[operator_count2+1])
                {
                    flag_coincidence=true;
                    break;
                }
            }
        }
        if(!flag_coincidence && fabs(input_operator->list_terms[count_term].constant_factor)>_TOLERANCE_ZERO_HOPPING)
        {
            if(flag_initiated)
            {
                result=result+input_operator->list_terms[count_term];
            }
            else
            {
                flag_initiated=true;
                result=input_operator->list_terms[count_term];
            }
        }
    }
    if(fabs(general_constant)>_TOLERANCE_ZERO_HOPPING)
        if(flag_initiated)
             return result+general_constant;
        else
            return general_operator(general_constant);
    else
        return result;    
    
}

/////