#include "analytical_ED_functions.h"

unsigned long long int two_ferm_index(int N1, int N2, int L, bool N2_equal_N1)
{
    if(N2_equal_N1)
        return N1*L + N2 - (N1*(N1+1))/2;
    else
        return N1*L + N2 - ((N1+1)*(N1+2))/2;
}

void two_ferm_index_restore(unsigned long long int index, int* N1, int* N2, int L, bool N2_equal_N1)
{
    if(N2_equal_N1)
    {
        *N1=0;
        bool flag_last=true;
        unsigned long long int last_element=L-1;
        for(*N1=1;*N1<=L-1;(*N1)++)
        {
            if(last_element>=index)
            {
                flag_last=false;
                break;
            }
            last_element+=(L-(*N1));
        }
        if(flag_last)
        {
            *N1=L-1;
            *N2=L-1;
        }
        else
        {
            (*N1)--;
            *N2=L-1-(last_element-index);
        }
    }
    else
    {
        *N1=0;
        bool flag_last=true;
        unsigned long long int last_element=L-2;
        for(*N1=1;*N1<=L-2;(*N1)++)
        {
            if(last_element>=index)
            {
                flag_last=false;
                break;
            }
            last_element+=(L-(*N1)-1);
        }
        if(flag_last)
        {
            *N1=L-2;
            *N2=L-1;
        }
        else
        {
            (*N1)--;
            *N2=L-1-(last_element-index);
        }
    }
}


unsigned long long int basis_vector_diracsea_index(basis_vector_state* alpha_vec, zero_modes* ZM, scattering_states* SC)
{
    unsigned long long int index_low=0;
    {
    //definition of the index for Dirac sea holes
    int count_hole=0;
    int N_hole[2]; 
    int spin_hole[2];
    for(int count_state=0; count_state<SC->number_modes_minus_up;count_state++)
    {
        bool spin_up=alpha_vec->n_part_from_arrays(count_state, true);
        bool spin_down=alpha_vec->n_part_from_arrays(count_state, false);
        if(!spin_up || !spin_down)
        {
            if(!spin_up)
            {
                N_hole[count_hole]=count_state;
                spin_hole[count_hole]=true;
                count_hole++;
                if(count_hole==2)
                    break;
            }
            if(!spin_down)
            {
                N_hole[count_hole]=count_state;
                spin_hole[count_hole]=false;
                count_hole++;
                if(count_hole==2)
                    break;
            }

        }
    }
    
    if(count_hole==0)
        index_low=0;
    else if(count_hole==1)
    {
        if(spin_hole[0])
            index_low=1+N_hole[0];
        else
            index_low=1+SC->number_modes_minus_up+N_hole[0];
    }
    else
    {
        if(!spin_hole[0] && spin_hole[1])
        {
            index_low=1+2*SC->number_modes_minus_up+two_ferm_index(N_hole[0], N_hole[1], SC->number_modes_minus_up, false);
        }
        if(spin_hole[0] && spin_hole[1])
        {
            index_low=1+2*SC->number_modes_minus_up+(SC->number_modes_minus_up*( SC->number_modes_minus_up-1))/2 + two_ferm_index(N_hole[0], N_hole[1], SC->number_modes_minus_up, false);
        }
        if(!spin_hole[0] && !spin_hole[1])
        {
            index_low=1+2*SC->number_modes_minus_up+(SC->number_modes_minus_up*( SC->number_modes_minus_up-1)) + two_ferm_index(N_hole[0], N_hole[1], SC->number_modes_minus_up, false);
        }
        if(spin_hole[0] && !spin_hole[1])
        {
            index_low=1+2*SC->number_modes_minus_up+3*(SC->number_modes_minus_up*( SC->number_modes_minus_up-1))/2 + two_ferm_index(N_hole[0], N_hole[1], SC->number_modes_minus_up, true);
        }
    }
    }


    unsigned long long int index_upper=0;
    //definition of the index for electrons in upper band
    {
    int count_el=0;
    int N_el[2]; 
    int spin_el[2];
    for(int count_state=SC->number_modes_minus_up + ZM->number_modes; count_state<SC->number_modes_minus_up + ZM->number_modes + SC->number_modes_plus_up;count_state++)
    {
        bool spin_up=alpha_vec->n_part_from_arrays(count_state, true);
        bool spin_down=alpha_vec->n_part_from_arrays(count_state, false);
        if(spin_up || spin_down)
        {
            if(spin_up)
            {
                N_el[count_el]=count_state - SC->number_modes_minus_up - ZM->number_modes;
                spin_el[count_el]=true;
                count_el++;
                if(count_el==2)
                    break;
            }
            if(spin_down)
            {
                N_el[count_el]=count_state - SC->number_modes_minus_up - ZM->number_modes;
                spin_el[count_el]=false;
                count_el++;
                if(count_el==2)
                    break;
            }

        }
    }
    
    if(count_el==0)
        index_upper=0;
    else if(count_el==1)
    {
        if(spin_el[0])
            index_upper=1+N_el[0];
        else
            index_upper=1+SC->number_modes_plus_up+N_el[0];
    }
    else
    {
        if(!spin_el[0] && spin_el[1])
        {
            index_upper=1+2*SC->number_modes_plus_up+two_ferm_index(N_el[0], N_el[1], SC->number_modes_plus_up, false);
        }
        if(spin_el[0] && spin_el[1])
        {
            index_upper=1+2*SC->number_modes_plus_up+(SC->number_modes_plus_up*( SC->number_modes_plus_up-1))/2 + two_ferm_index(N_el[0], N_el[1], SC->number_modes_plus_up, false);
        }
        if(!spin_el[0] && !spin_el[1])
        {
            index_upper=1+2*SC->number_modes_plus_up+(SC->number_modes_plus_up*( SC->number_modes_plus_up-1)) + two_ferm_index(N_el[0], N_el[1], SC->number_modes_plus_up, false);
        }
        if(spin_el[0] && !spin_el[1])
        {
            index_upper=1+2*SC->number_modes_plus_up+3*(SC->number_modes_plus_up*( SC->number_modes_plus_up-1))/2 + two_ferm_index(N_el[0], N_el[1], SC->number_modes_plus_up, true);
        }
    }
    }

    //index for zero modes
    unsigned long long int index_zero=alpha_vec->basis_vector_index(SC->number_modes_minus_up, ZM->number_modes);

    //combineation of everything in one index
    unsigned long long int space0_size=1;
    for(long int i=0;i<2*ZM->number_modes;i++)
    {
        space0_size*=2;
    }
    unsigned long long int max_index_upper=1+2*SC->number_modes_plus_up+3*(SC->number_modes_plus_up*( SC->number_modes_plus_up-1))/2+(SC->number_modes_plus_up*( SC->number_modes_plus_up+1))/2;

    return (index_low*max_index_upper + index_upper)*space0_size + index_zero;

}

basis_vector_state basis_vector_diracsea_restore(unsigned long long int index_full, zero_modes* ZM, scattering_states* SC)
{
    unsigned long long int space0_size=1;
    for(long int i=0;i<2*ZM->number_modes;i++)
    {
        space0_size*=2;
    }
    unsigned long long int max_index_upper=1+2*SC->number_modes_plus_up+3*(SC->number_modes_plus_up*( SC->number_modes_plus_up-1))/2+(SC->number_modes_plus_up*( SC->number_modes_plus_up+1))/2;

    unsigned long long int index_zero=index_full%space0_size;
    unsigned long long int upper_lower_index=index_full/space0_size;

    unsigned long long int index_upper=upper_lower_index%max_index_upper;
    unsigned long long int index_lower=upper_lower_index/max_index_upper;


    basis_vector_state result;
    result.fill_arrays_zero_modes(index_zero,SC->number_modes_minus_up,  ZM->number_modes);


    {
    int N_el[2]; 
    int spin_el[2];
    int count_el;
    if(index_upper>=1+2*SC->number_modes_plus_up+3*(SC->number_modes_plus_up*( SC->number_modes_plus_up-1))/2)
    {
        count_el=2;
        spin_el[0]=true;spin_el[1]=false;
        two_ferm_index_restore(index_upper-(1+2*SC->number_modes_plus_up+3*(SC->number_modes_plus_up*( SC->number_modes_plus_up-1))/2), &(N_el[0]), &(N_el[1]), SC->number_modes_plus_up, true);

    }
    else if(index_upper>=1+2*SC->number_modes_plus_up+2*(SC->number_modes_plus_up*( SC->number_modes_plus_up-1))/2)
    {
        count_el=2;
        spin_el[0]=false;spin_el[1]=false;
        two_ferm_index_restore(index_upper-(1+2*SC->number_modes_plus_up+2*(SC->number_modes_plus_up*( SC->number_modes_plus_up-1))/2), &(N_el[0]), &(N_el[1]), SC->number_modes_plus_up, false);
    }  
    else if(index_upper>=1+2*SC->number_modes_plus_up+(SC->number_modes_plus_up*( SC->number_modes_plus_up-1))/2)
    {
        count_el=2;
        spin_el[0]=true;spin_el[1]=true;
        two_ferm_index_restore(index_upper-(1+2*SC->number_modes_plus_up+(SC->number_modes_plus_up*( SC->number_modes_plus_up-1))/2), &(N_el[0]), &(N_el[1]), SC->number_modes_plus_up, false);
    }  
    else if(index_upper>=1+2*SC->number_modes_plus_up)
    {
        count_el=2;
        spin_el[0]=false;spin_el[1]=true;
        two_ferm_index_restore(index_upper-(1+2*SC->number_modes_plus_up), &(N_el[0]), &(N_el[1]), SC->number_modes_plus_up, false);
    } 
    else if(index_upper>=1+SC->number_modes_plus_up)
    {
        count_el=1;
        spin_el[0]=false;
        N_el[0]=index_upper-(1+SC->number_modes_plus_up);
    } 
    else if(index_upper>=1)
    {
        count_el=1;
        spin_el[0]=true;
        N_el[0]=index_upper-(1);
    } 
    else if(index_upper==0)
    {
        count_el=0;
    }
    if(count_el==1)
    {
        //for fast boolean arrays
           int count_array=(N_el[0]+SC->number_modes_minus_up + ZM->number_modes)/result.fast_arrays_type_bitsize;
           int count_in_array=(N_el[0]+SC->number_modes_minus_up + ZM->number_modes)%result.fast_arrays_type_bitsize;
           __my_int_type mask=1;
           mask=mask<<count_in_array;
           if(spin_el[0])
           {
                result.binary_arrays_spin_up[count_array]+=mask;
                result.N_spin_up++;
           }
           else
           {
                result.binary_arrays_spin_down[count_array]+=mask;
                result.N_spin_down++;
           }
        //////
    }
    else if(count_el==2)
    {
        //for fast boolean arrays
           int count_array=(N_el[0]+SC->number_modes_minus_up + ZM->number_modes)/result.fast_arrays_type_bitsize;
           int count_in_array=(N_el[0]+SC->number_modes_minus_up + ZM->number_modes)%result.fast_arrays_type_bitsize;
           __my_int_type mask=1;
           mask=mask<<count_in_array;
           if(spin_el[0])
           {
                result.binary_arrays_spin_up[count_array]+=mask;
                result.N_spin_up++;
           }
           else
           { 
               result.binary_arrays_spin_down[count_array]+=mask;
               result.N_spin_down++;
           }
        //////
        //for fast boolean arrays
           count_array=(N_el[1]+SC->number_modes_minus_up + ZM->number_modes)/result.fast_arrays_type_bitsize;
           count_in_array=(N_el[1]+SC->number_modes_minus_up + ZM->number_modes)%result.fast_arrays_type_bitsize;
           mask=1;
           mask=mask<<count_in_array;
           if(spin_el[1])
           {
                result.binary_arrays_spin_up[count_array]+=mask;
                result.N_spin_up++;
           }
           else
           {
                result.binary_arrays_spin_down[count_array]+=mask;
                result.N_spin_down++;
           }
        //////
    }
    }


    {
    int N_hole[2]; 
    int spin_hole[2];
    int count_hole;
    if(index_lower>=1+2*SC->number_modes_minus_up+3*(SC->number_modes_minus_up*( SC->number_modes_minus_up-1))/2)
    {
        count_hole=2;
        spin_hole[0]=true;spin_hole[1]=false;
        two_ferm_index_restore(index_lower-(1+2*SC->number_modes_minus_up+3*(SC->number_modes_minus_up*( SC->number_modes_minus_up-1))/2), &(N_hole[0]), &(N_hole[1]), SC->number_modes_minus_up, true);

    }
    else if(index_lower>=1+2*SC->number_modes_minus_up+2*(SC->number_modes_minus_up*( SC->number_modes_minus_up-1))/2)
    {
        count_hole=2;
        spin_hole[0]=false;spin_hole[1]=false;
        two_ferm_index_restore(index_lower-(1+2*SC->number_modes_minus_up+2*(SC->number_modes_minus_up*( SC->number_modes_minus_up-1))/2), &(N_hole[0]), &(N_hole[1]), SC->number_modes_minus_up, false);
    }  
    else if(index_lower>=1+2*SC->number_modes_minus_up+(SC->number_modes_minus_up*( SC->number_modes_minus_up-1))/2)
    {
        count_hole=2;
        spin_hole[0]=true;spin_hole[1]=true;
        two_ferm_index_restore(index_lower-(1+2*SC->number_modes_minus_up+(SC->number_modes_minus_up*( SC->number_modes_minus_up-1))/2), &(N_hole[0]), &(N_hole[1]), SC->number_modes_minus_up, false);
    }  
    else if(index_lower>=1+2*SC->number_modes_minus_up)
    {
        count_hole=2;
        spin_hole[0]=false;spin_hole[1]=true;
        two_ferm_index_restore(index_lower-(1+2*SC->number_modes_minus_up), &(N_hole[0]), &(N_hole[1]), SC->number_modes_minus_up, false);
    } 
    else if(index_lower>=1+SC->number_modes_minus_up)
    {
        count_hole=1;
        spin_hole[0]=false;
        N_hole[0]=index_lower-(1+SC->number_modes_minus_up);
    } 
    else if(index_lower>=1)
    {
        count_hole=1;
        spin_hole[0]=true;
        N_hole[0]=index_lower-(1);
    } 
    else if(index_lower==0)
    {
        count_hole=0;
    }
    if(count_hole==1)
    {
        //for fast boolean arrays
           int count_array=(N_hole[0])/result.fast_arrays_type_bitsize;
           int count_in_array=(N_hole[0])%result.fast_arrays_type_bitsize;
           __my_int_type mask=1;
           mask=mask<<count_in_array;
           if(spin_hole[0])
           {
                result.binary_arrays_spin_up[count_array]-=mask;
                result.N_spin_up--;
           }
           else
           {
                result.binary_arrays_spin_down[count_array]-=mask;
                result.N_spin_down--;
           }
        //////
    }
    else if(count_hole==2)
    {
        //for fast boolean arrays
           int count_array=(N_hole[0])/result.fast_arrays_type_bitsize;
           int count_in_array=(N_hole[0])%result.fast_arrays_type_bitsize;
           __my_int_type mask=1;
           mask=mask<<count_in_array;
           if(spin_hole[0])
           {
                result.binary_arrays_spin_up[count_array]-=mask;
                result.N_spin_up--;
           }
           else
           {
                result.binary_arrays_spin_down[count_array]-=mask;
                result.N_spin_down--;
           }
        //////
        //for fast boolean arrays
           count_array=(N_hole[1])/result.fast_arrays_type_bitsize;
           count_in_array=(N_hole[1])%result.fast_arrays_type_bitsize;
           mask=1;
           mask=mask<<count_in_array;
           if(spin_hole[1])
           {
                result.binary_arrays_spin_up[count_array]-=mask;
                result.N_spin_up--;
           }
           else
           {
                result.binary_arrays_spin_down[count_array]-=mask;
                result.N_spin_down--;
           }
        //////
    }
    }


    return result;
}


