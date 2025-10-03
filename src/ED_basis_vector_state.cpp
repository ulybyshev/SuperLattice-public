#include "exact_diagonalization/basis_vector_state.h"
basis_vector_state::basis_vector_state()
{
    N_sites=_number_sites;
    flag_conjugate=false;
    N_spin_up=0;
    N_spin_down=0;
//printf("in constructor, N_sites=%ld, index_in=%ld, index_out=%ld\n",N_sites, index, basis_vector_index());


//for fast boolean arrays
    fast_arrays_type_bitsize=8*sizeof(__my_int_type);
    fast_arrays_size=N_sites/fast_arrays_type_bitsize+1;
    binary_arrays_spin_up=(__my_int_type*) calloc(fast_arrays_size, sizeof(__my_int_type));
    binary_arrays_spin_down=(__my_int_type*) calloc(fast_arrays_size, sizeof(__my_int_type));;
////


}
basis_vector_state::~basis_vector_state()
{
 
//for fast boolean arrays
    free(binary_arrays_spin_down);
    free(binary_arrays_spin_up);
////    

}
basis_vector_state::basis_vector_state(const basis_vector_state &A)
{
    N_sites=A.N_sites;
    flag_conjugate=A.flag_conjugate;
    N_spin_up=A.N_spin_up;
    N_spin_down=A.N_spin_down;

//for fast boolean arrays
    fast_arrays_type_bitsize=A.fast_arrays_type_bitsize;
    fast_arrays_size=A.fast_arrays_size;
    binary_arrays_spin_up=(__my_int_type*) calloc(fast_arrays_size, sizeof(__my_int_type));
    binary_arrays_spin_down=(__my_int_type*) calloc(fast_arrays_size, sizeof(__my_int_type));;

    for(int count_fast_array=0;count_fast_array<fast_arrays_size;count_fast_array++)
    {
        binary_arrays_spin_up[count_fast_array]=A.binary_arrays_spin_up[count_fast_array];
        binary_arrays_spin_down[count_fast_array]=A.binary_arrays_spin_down[count_fast_array];
    }
//////
//printf("in copy-constructor, N_sites=%ld, index_in=%ld, index_out=%ld\n",N_sites, index, basis_vector_index());    
}
//for fast boolean arrays
bool basis_vector_state::n_part_from_arrays(long int count_site, bool spin)
{
    __my_int_type unit=1;
    return unit & ( ( spin ? binary_arrays_spin_up[count_site/fast_arrays_type_bitsize] : binary_arrays_spin_down[count_site/fast_arrays_type_bitsize])>>(count_site%fast_arrays_type_bitsize));
}
//////
void basis_vector_state::print_vector_state(FILE* file_out)
{
    if(file_out!=NULL)
    {
        if(!flag_conjugate)
        {
	   fprintf(file_out,"|(N_up%ld,N_down%ld)", N_spin_up, N_spin_down);
	   for(long int i=0;i<N_sites;i++)
	   {
       //for fast boolean arrays
        fprintf(file_out," s%ld(%d%d) ",i,n_part_from_arrays(i, true),n_part_from_arrays(i, false));fflush(file_out);
        ////////
	   }
	   fprintf(file_out,">");
        }
        else
        {
        fprintf(file_out,"<(N_up%ld,N_down%ld)",  N_spin_up, N_spin_down);
	    for(long int i=0;i<N_sites;i++)
	   {
        //for fast boolean arrays
        fprintf(file_out," s%ld(%d%d) ",i,n_part_from_arrays(i, true),n_part_from_arrays(i, false));fflush(file_out);
        ////////

	   }
	   fprintf(file_out,"|");
        }
    }
    else
    {
        if(!flag_conjugate)
        {
       printf("|(N_up%ld,N_down%ld)",  N_spin_up, N_spin_down);
       for(long int i=0;i<N_sites;i++)
       {
         printf(" s%ld(%d%d) ",i,n_part_from_arrays(i, true),n_part_from_arrays(i, false));fflush(file_out);
       }
       printf(">");
        }
        else
        {
       printf("<(N_up%ld,N_downdown%ld)",  N_spin_up, N_spin_down);
       for(long int i=0;i<N_sites;i++)
       {
             printf(" s%ld(%d%d) ",i,n_part_from_arrays(i, true),n_part_from_arrays(i, false));fflush(file_out);
       }
       printf("|");
        }
    }
}


void basis_vector_state::print_vector_state_machine_read(FILE* file_out)
{
    if(file_out!=NULL)
    {
	fprintf(file_out, "%ld %ld %ld %d   ", N_sites, N_spin_up, N_spin_down, flag_conjugate);
	for(long int i=0;i<N_sites;i++)
	    fprintf(file_out, "%d %d  ", n_part_from_arrays(i, true),n_part_from_arrays(i, false) );
    }
}


void basis_vector_state::vector_state_restore_from_file(FILE* file_in)
{
    if(file_in!=NULL)
    {
	fscanf(file_in, "%ld%ld%ld%d", &N_sites, &N_spin_up, &N_spin_down,  &flag_conjugate);

    //for fast boolean arrays
    free(binary_arrays_spin_down);
    free(binary_arrays_spin_up);
    ////    

//for fast boolean arrays
    fast_arrays_type_bitsize=8*sizeof(__my_int_type);
    fast_arrays_size=N_sites/fast_arrays_type_bitsize+1;
    binary_arrays_spin_up=(__my_int_type*) calloc(fast_arrays_size, sizeof(__my_int_type));
    binary_arrays_spin_down=(__my_int_type*) calloc(fast_arrays_size, sizeof(__my_int_type));;
////
    for(long int i=0;i<N_sites;i++)
        {
           bool spin_up_buffer, spin_down_buffer; 
 	       fscanf(file_in, "%d%d", &(spin_up_buffer),&(spin_down_buffer));	
   //for fast boolean arrays
           int count_array=i/fast_arrays_type_bitsize;
           int count_in_array=i%fast_arrays_type_bitsize;
           __my_int_type mask=1;
           mask=mask<<count_in_array;
           if(spin_up_buffer)
                binary_arrays_spin_up[count_array]+=mask;
           if(spin_down_buffer)
                binary_arrays_spin_down[count_array]+=mask;
  //////
        }
    }
}

basis_vector_state basis_vector_state::operator~()
{
    basis_vector_state result;
    result=*this;
    result.flag_conjugate=!result.flag_conjugate;
    return result;
}
void basis_vector_state::operator = (basis_vector_state A)
{
  
    //for fast boolean arrays
    free(binary_arrays_spin_down);
    free(binary_arrays_spin_up);
    ////    
    
    N_sites=A.N_sites;
    flag_conjugate=A.flag_conjugate;
    N_spin_up=A.N_spin_up;
    N_spin_down=A.N_spin_down;
  
    //for fast boolean arrays
    fast_arrays_type_bitsize=8*sizeof(__my_int_type);
    fast_arrays_size=N_sites/fast_arrays_type_bitsize+1;
    binary_arrays_spin_up=(__my_int_type*) calloc(fast_arrays_size, sizeof(__my_int_type));
    binary_arrays_spin_down=(__my_int_type*) calloc(fast_arrays_size, sizeof(__my_int_type));;
    for(int count_fast_array=0;count_fast_array<fast_arrays_size;count_fast_array++)
    {
        binary_arrays_spin_up[count_fast_array]=A.binary_arrays_spin_up[count_fast_array];
        binary_arrays_spin_down[count_fast_array]=A.binary_arrays_spin_down[count_fast_array];
    }
    ////
    

//printf("in = operator, N_sites=%ld, index_in=%ld, index_out=%ld\n",N_sites, index, basis_vector_index());  
}


bool are_equal(basis_vector_state* A1, basis_vector_state* A2)
{
    if(!( A1->N_sites==A2->N_sites && A1->N_spin_up==A2->N_spin_up && A1->N_spin_down==A2->N_spin_down))
        return false;
    else
    {
 

        for(int count_fast_array=0;count_fast_array<A1->fast_arrays_size;count_fast_array++)
        {
            if(A1->binary_arrays_spin_up[count_fast_array]!=A2->binary_arrays_spin_up[count_fast_array] || 
                A1->binary_arrays_spin_down[count_fast_array]!=A2->binary_arrays_spin_down[count_fast_array] )
                return false;
        }
        return true;


    }
}


double operator ^(basis_vector_state A, basis_vector_state B)
{	
	if ( are_equal(&A, &B) && A.flag_conjugate==true && B.flag_conjugate==false)
	    return 1.0;
	else
	    return 0.0;

}

bool operator ==(basis_vector_state A, basis_vector_state B)
{   
     return (are_equal(&A, &B) && A.flag_conjugate==B.flag_conjugate);
}


double basis_vector_state::phase_factor(long int index, bool spin)
{
    bool power=false;
    if(index>=N_sites)
	   return 0.0;

    __my_int_type unit=1;
    int fast_arrays_count_limit=index/fast_arrays_type_bitsize;
    int last_limit=index%fast_arrays_type_bitsize;
    for(int count_fast_array=0;count_fast_array<=fast_arrays_count_limit;count_fast_array++)
    {
        __my_int_type mask_up=binary_arrays_spin_up[count_fast_array];
        __my_int_type mask_down=binary_arrays_spin_down[count_fast_array];
       for(int count_in_array=0;count_in_array< (count_fast_array<fast_arrays_count_limit ? fast_arrays_type_bitsize : last_limit); count_in_array++)
       {
            if(unit & mask_up)
                power=!power;
            if(unit & mask_down)
                power=!power;
          
            mask_up=mask_up>>1;
            mask_down=mask_down>>1;
       }
       if(!spin)
        {
            if(unit & mask_up)
                power=!power;
        }

    }

    if(power)
    {
       return 1.0;
    }
    else
    {
       return -1.0;
    }
}


   

unsigned long long int basis_vector_state::basis_vector_index(int offset, int Nmodes)
{
    if(offset<0 || Nmodes<0 || offset+Nmodes>N_sites)
        return -1;
    unsigned long long int result=0;
    unsigned long long int space_size=1;

    for(long int i=offset;i<Nmodes+offset;i++)
    {
    result+=n_part_from_arrays(i, true)*space_size;
    space_size*=2;
    }
     for(long int i=offset;i<Nmodes+offset;i++)
    {
    result+=n_part_from_arrays(i, false)*space_size;
    space_size*=2;
    }
    return result;
}

int basis_vector_state::fill_arrays_zero_modes(unsigned long long int basis_index,int offset, int Nmodes)
{
    if(offset<0 || Nmodes<0 || offset+Nmodes>N_sites)
        return -1;

    unsigned long long int space_size=1;
    for(long int i=0;i<2*Nmodes;i++)
    {
    space_size*=2;
    }

    //cleaning of the arrays
    //for fast boolean arrays
    free(binary_arrays_spin_down);
    free(binary_arrays_spin_up);
    binary_arrays_spin_up=(__my_int_type*) calloc(fast_arrays_size, sizeof(__my_int_type));
    binary_arrays_spin_down=(__my_int_type*) calloc(fast_arrays_size, sizeof(__my_int_type));;
    ///

    //filling the designated modes
    unsigned long long int remainder=basis_index;
    for(long int i=Nmodes + offset-1;i>=offset;i--)
    {
   // spin_down[i]=remainder/(space_size/2);

  //for fast boolean arrays
           int count_array=i/fast_arrays_type_bitsize;
           int count_in_array=i%fast_arrays_type_bitsize;
           __my_int_type mask=1;
           mask=mask<<count_in_array;
           if(remainder/(space_size/2))
           {
                binary_arrays_spin_down[count_array]+=mask;
                N_spin_down++;
           }
  //////


    remainder=remainder%(space_size/2);
    space_size/=2;
    }
    for(long int i=Nmodes + offset-1;i>=offset;i--)
    {
//    spin_up[i]=remainder/(space_size/2);
  //for fast boolean arrays
           int count_array=i/fast_arrays_type_bitsize;
           int count_in_array=i%fast_arrays_type_bitsize;
           __my_int_type mask=1;
           mask=mask<<count_in_array;
           if(remainder/(space_size/2))
           {
                binary_arrays_spin_up[count_array]+=mask;
                N_spin_up++;
           }
  //////
    remainder=remainder%(space_size/2);
    space_size/=2;
    }
    //filling the Dirac sea
    for(long int i=0;i<offset;i++)
    {
  //for fast boolean arrays
           int count_array=i/fast_arrays_type_bitsize;
           int count_in_array=i%fast_arrays_type_bitsize;
           __my_int_type mask=1;
           mask=mask<<count_in_array;
           binary_arrays_spin_up[count_array]+=mask;
           binary_arrays_spin_down[count_array]+=mask;
            N_spin_up++;
            N_spin_down++;
  //////
    }
    return 1;
}






