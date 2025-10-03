#ifndef   __SUPER_A_OP
#define   __SUPER_A_OP
#include "input_output.h"
#include "zero_modes.h"
#include "scattering_states.h"
#include "computational_routines.h"
#include "effective_hamiltonian.h"
#include "analytical_ED_functions.h"
#include "flat_band_operators.h"
#include "check_PT.h"
#include <typeinfo>



//functions and objects for analytical form of perturbation theory
int upper_limit_in_zone(int zone_index, zero_modes* ZM, scattering_states* SC);
int full_index_operator(int zone_index, int index_operator_in_zone, zero_modes* ZM, scattering_states* SC);
bool are_operators_different(int* flags, int*indexes, zero_modes* ZM, scattering_states* SC);

bool is_single_excitation(int* flags, int*indexes, bool spin_structure);
//returns true if it's single electron or single hole excitation, false otherwise, spin_structure=true for tilde term, false otherwise
bool is_single_excitation_2d(int* flags, int*indexes);//same for 2-electron terms

template<class quantum_operator>
void allocate_full_V_operator(quantum_operator* H_psi,quantum_operator* H_psi_Q,general_vector_state* reference_state, 
 zero_modes* ZM, scattering_states* SC, double alpha, FILE* file_out, quantum_operator* V)
{
	int indexes[4];
	int flags[4];
	
	unsigned long long int number_terms_V_different=0;//for spin-up and spin-down terms in V operator, where all operators are different
	unsigned long long int number_terms_V_identical=0;//for all other terms in V operator (at least two operators are the same in spin-up or spin-down, and all tilde terms)
	unsigned long long int number_terms_H_psi=0;
	unsigned long long int number_terms_H_psi_Q=0;

	int max_index_operator=SC->number_modes_minus_up + SC->number_modes_plus_up + ZM->number_modes;
	unsigned long long int max_index_operator_product=((max_index_operator*(max_index_operator-1))/2)* ((max_index_operator*(max_index_operator-1))/2);
	bool* V_different_filled=(bool*) calloc (max_index_operator_product,sizeof(bool));

	
	//4-fermionic terms 
	for(flags[0]=-1;flags[0]<=1;flags[0]++)
	for(indexes[0]=0;indexes[0]<upper_limit_in_zone(flags[0], ZM, SC);indexes[0]++)
	for(flags[1]=-1;flags[1]<=1;flags[1]++)
	for(indexes[1]=0;indexes[1]<upper_limit_in_zone(flags[1], ZM, SC);indexes[1]++)	
	for(flags[2]=-1;flags[2]<=1;flags[2]++)
	for(indexes[2]=0;indexes[2]<upper_limit_in_zone(flags[2], ZM, SC);indexes[2]++)	
	for(flags[3]=-1;flags[3]<=1;flags[3]++)
	for(indexes[3]=0;indexes[3]<upper_limit_in_zone(flags[3], ZM, SC);indexes[3]++)
	{
			
		bool tilde_term_taken=false;
		bool spin_term_taken=false;

		//spin-up - spin-down terms
		if(flags[0]!=0 && flags[1]!=0 && flags[2]!=0 && flags[3]!=0)
		{
				if( (flags[2]==flags[3] && indexes[2]==indexes[3]) && (flags[0]==flags[1] && indexes[0]==indexes[1]) )
				{
					if(_ED_upper_lower_band_interaction)
					{
						number_terms_H_psi_Q++;
						number_terms_H_psi_Q++;
						number_terms_H_psi_Q++;

						number_terms_H_psi++;
						number_terms_H_psi++;
						number_terms_H_psi++;
					}
					tilde_term_taken=true;
					spin_term_taken=true;
				}
				if( (flags[0]==flags[3] && indexes[0]==indexes[3]) && (flags[1]==flags[2] && indexes[1]==indexes[2]) )
				{
					if(_ED_upper_lower_band_interaction)
					{
						number_terms_H_psi_Q++;
						number_terms_H_psi_Q++;

						number_terms_H_psi++;
						number_terms_H_psi++;
					}
					spin_term_taken=true;
				}
		}

	 
      if(flags[0]==0 && flags[1]==0 && flags[2]==0 && flags[3]==0)
		{
			number_terms_H_psi++;
			if(indexes[0]==indexes[1] && indexes[2]==indexes[3])
			{
				if(_ED_zero_modes_interaction)
					number_terms_H_psi_Q++;
			}
			tilde_term_taken=true;
		}
		else if(flags[0]==0 && flags[1]==0 && ((flags[2]==1 && flags[3]==1 && indexes[2]==indexes[3]) || (flags[2]==-1 && flags[3]==-1 && indexes[2]==indexes[3]) ) )
		{
			number_terms_H_psi++;
			if(indexes[0]==indexes[1])
			{
				if(_ED_zero_modes_interaction)
					number_terms_H_psi_Q++;
			}
			tilde_term_taken=true;
		}
		else if(flags[2]==0 && flags[3]==0 && ((flags[0]==1 && flags[1]==1 && indexes[0]==indexes[1]) || (flags[0]==-1 && flags[1]==-1 && indexes[0]==indexes[1]) ) )			
  		{
			number_terms_H_psi++;
			if(indexes[2]==indexes[3])
			{
				if(_ED_zero_modes_interaction)
					number_terms_H_psi_Q++;
			}
			tilde_term_taken=true;
		}
        if(!tilde_term_taken)
        {
        		if(is_single_excitation(flags, indexes, true)  || !_ED_only_1_el)
        			number_terms_V_identical++;
        }


			//spin-up and spin-down terms
   	
   	     if (flags[0]==flags[2] && indexes[0]==indexes[2])
        {
        		if(!(flags[1]==flags[0] && indexes[1]==indexes[0]))
        		{
        			continue;
        		}
        }
        if (flags[1]==flags[3] && indexes[1]==indexes[3]) 
        {
        		if(!(flags[2]==flags[1] && indexes[2]==indexes[1]))
        		{
        			continue;
        		}
        }

      

        if(flags[0]==0 && flags[1]==0 && flags[2]==0 && flags[3]==0)
		{
			number_terms_H_psi++;
			number_terms_H_psi++;
			if((indexes[0]==indexes[1] && indexes[2]==indexes[3]) ||  (indexes[0]==indexes[3] && indexes[1]==indexes[2])  )
			{
				if(_ED_zero_modes_interaction)
				{
					number_terms_H_psi_Q++;
					number_terms_H_psi_Q++;
				}
			}
			spin_term_taken=true;
		}
		else if(flags[0]==0 && flags[1]==0 && ((flags[2]==1 && flags[3]==1 && indexes[2]==indexes[3]) || (flags[2]==-1 && flags[3]==-1 && indexes[2]==indexes[3]) ) )
		{
			number_terms_H_psi++;
			number_terms_H_psi++;
			if(indexes[0]==indexes[1])
			{
				if(_ED_zero_modes_interaction)
				{
					number_terms_H_psi_Q++;
					number_terms_H_psi_Q++;
				}
			}
			spin_term_taken=true;
		}
		else if(flags[2]==0 && flags[3]==0 && ((flags[0]==1 && flags[1]==1 && indexes[0]==indexes[1]) || (flags[0]==-1 && flags[1]==-1 && indexes[0]==indexes[1]) ) )			
  		{
			number_terms_H_psi++;
			number_terms_H_psi++;
			if(indexes[2]==indexes[3])
			{
				if(_ED_zero_modes_interaction)
				{
					number_terms_H_psi_Q++;
					number_terms_H_psi_Q++;
				}
			}
			spin_term_taken=true;
		}
		else if(flags[0]==0 && flags[3]==0 && ((flags[1]==1 && flags[2]==1 && indexes[1]==indexes[2]) || (flags[1]==-1 && flags[2]==-1 && indexes[1]==indexes[2]) ) )			
  		{
			number_terms_H_psi++;
			number_terms_H_psi++;
			if(indexes[0]==indexes[3])
			{
				if(_ED_zero_modes_interaction)
				{
					number_terms_H_psi_Q++;
					number_terms_H_psi_Q++;
				}
			}
			spin_term_taken=true;
		}
		else if(flags[1]==0 && flags[2]==0 && ((flags[0]==1 && flags[3]==1 && indexes[0]==indexes[3]) || (flags[0]==-1 && flags[3]==-1 && indexes[0]==indexes[3]) ) )			
  		{
			number_terms_H_psi++;
			number_terms_H_psi++;
			if(indexes[1]==indexes[2])
			{
				if(_ED_zero_modes_interaction)
				{
					number_terms_H_psi_Q++;
					number_terms_H_psi_Q++;
				}
			}
			spin_term_taken=true;
		}
  

        if(!spin_term_taken)
    	{
    		if(is_single_excitation(flags, indexes, false) || !_ED_only_1_el)
    		{
        		if(are_operators_different(flags, indexes, ZM, SC))
        		{
        			int N1=full_index_operator(flags[0], indexes[0], ZM, SC);
        			int N2=full_index_operator(flags[1], indexes[1], ZM, SC);
        			int N3=full_index_operator(flags[2], indexes[2], ZM, SC);
        			int N4=full_index_operator(flags[3], indexes[3], ZM, SC);
        			if(N3<N1)
        			{
        				int buffer=N3;
        				N3=N1;
        				N1=buffer;
        			}
        			if(N4<N2)
        			{
        				int buffer=N4;
        				N4=N2;
        				N2=buffer;
        			}
        			unsigned long long int index_product_a_herm=two_ferm_index(N1, N3, max_index_operator,false);
        			unsigned long long int index_product_a=two_ferm_index(N2, N4, max_index_operator,false);
        			unsigned long long int index_product_full=index_product_a_herm*((max_index_operator*(max_index_operator-1))/2) + index_product_a;
        			if(!V_different_filled[index_product_full])
        			{
        				V_different_filled[index_product_full]=true;
        				number_terms_V_different+=2;
        			}
        		}
        		else	
				number_terms_V_identical+=2;
		}
        }
	}

	free(V_different_filled);

	//2-fermionic terms 
	int indexes2d[2];
	int flags2d[2];
	
	
	for(flags2d[0]=-1;flags2d[0]<=1;flags2d[0]++)
	for(indexes2d[0]=0;indexes2d[0]<upper_limit_in_zone(flags2d[0], ZM, SC);indexes2d[0]++)
	for(flags2d[1]=-1;flags2d[1]<=1;flags2d[1]++)
	for(indexes2d[1]=0;indexes2d[1]<upper_limit_in_zone(flags2d[1], ZM, SC);indexes2d[1]++)	
	{
		bool two_ferm_term_taken=false;
		if(flags2d[0]!=0 && flags2d[1]!=0)
		{
			
			if( flags2d[0]==flags2d[1]  &&  indexes2d[0]==indexes2d[1])
			{
				if(_ED_upper_lower_band_interaction)
				{
					if(_ED_zero_modes_interaction)
					{
						number_terms_H_psi_Q++;
						number_terms_H_psi_Q++;
					}
					number_terms_H_psi++;
					number_terms_H_psi++;
					
				}
				two_ferm_term_taken=true;
			}

		}

		if(flags2d[0]==0 && flags2d[1]==0)
		{
			number_terms_H_psi++;
			number_terms_H_psi++;
			two_ferm_term_taken=true;
			if(indexes2d[0]==indexes2d[1])
			{
				if(_ED_zero_modes_interaction)
				{
					number_terms_H_psi_Q++;
					number_terms_H_psi_Q++;
				}
			}

		}

      
  		if(!two_ferm_term_taken)
    	{
    		if(is_single_excitation_2d(flags2d, indexes2d) || !_ED_only_1_el)
    		{
  			number_terms_V_identical++;
    		        	number_terms_V_identical++;
     	}
      }
	}


	//addition of kinetic energy
	flags2d[0]=0;
	flags2d[1]=0;
	indexes2d[0]=0;
	indexes2d[1]=0;

		for(int count_lower_modes=0;count_lower_modes<SC->number_modes_minus_up; count_lower_modes++)
		{
			number_terms_H_psi++;
			number_terms_H_psi++;

			number_terms_H_psi_Q++;
			number_terms_H_psi_Q++;
	
		}
		for(int count_upper_modes=0;count_upper_modes<SC->number_modes_plus_up; count_upper_modes++)
		{
			
			number_terms_H_psi++;
			number_terms_H_psi++;

			number_terms_H_psi_Q++;
			number_terms_H_psi_Q++;
		}

	
		number_terms_H_psi++;
		number_terms_H_psi_Q++;


		H_psi->format(number_terms_H_psi);
		H_psi_Q->format(number_terms_H_psi_Q);
		V->format(number_terms_V_identical + number_terms_V_different);

		fprintf(file_out, "final number_of_elements V=%llu = (identical %llu  + %llu different)\n", 
			number_terms_V_identical + number_terms_V_different, number_terms_V_identical , number_terms_V_different);
		fprintf(file_out, "final number_of_elements H psi=%llu\n", H_psi->number_terms);
		fprintf(file_out, "final number_of_elements H psi Q=%llu\n", H_psi_Q->number_terms);
		fflush(file_out);

}


template<class quantum_operator>
void construct_full_V_operator(quantum_operator* H_psi, quantum_operator* H_psi_Q,
     general_vector_state* reference_state, zero_modes* ZM, scattering_states* SC, double alpha, FILE* file_out, quantum_operator* V)
{
	int indexes[4];
	int flags[4];
	
	fprintf(file_out, "construction of interaction operators started\n");fflush(file_out);

	unsigned long long int number_terms_V=0;//for all terms 
	unsigned long long int number_terms_H_psi=0;
	unsigned long long int number_terms_H_psi_Q=0;

	int max_index_operator=SC->number_modes_minus_up + SC->number_modes_plus_up + ZM->number_modes;
	unsigned long long int max_index_operator_product=((max_index_operator*(max_index_operator-1))/2)* ((max_index_operator*(max_index_operator-1))/2);
	bool* V_different_filled=(bool*) calloc (max_index_operator_product,sizeof(bool));
	unsigned long long int* V_index=(unsigned long long int*) calloc (max_index_operator_product,sizeof(unsigned long long int));

	bool flag_analytic=true;
	general_operator example_numeric;
	if(typeid(example_numeric)==typeid(*H_psi))
		flag_analytic=false;

	fprintf(file_out, "flag_analytic=%d\n", flag_analytic);fflush(file_out);


	//4-fermionic terms 
	for(flags[0]=-1;flags[0]<=1;flags[0]++)
	for(indexes[0]=0;indexes[0]<upper_limit_in_zone(flags[0], ZM, SC);indexes[0]++)
	{	
	for(flags[1]=-1;flags[1]<=1;flags[1]++)
	for(indexes[1]=0;indexes[1]<upper_limit_in_zone(flags[1], ZM, SC);indexes[1]++)	
	for(flags[2]=-1;flags[2]<=1;flags[2]++)
	for(indexes[2]=0;indexes[2]<upper_limit_in_zone(flags[2], ZM, SC);indexes[2]++)	
	for(flags[3]=-1;flags[3]<=1;flags[3]++)
	for(indexes[3]=0;indexes[3]<upper_limit_in_zone(flags[3], ZM, SC);indexes[3]++)
	{
			
		
		bool tilde_term_taken=false;
		bool spin_term_taken=false;
		operator_create_annihilate a1_spin_up(full_index_operator(flags[0], indexes[0], ZM, SC),true);
        operator_create_annihilate a1_spin_down(full_index_operator(flags[0], indexes[0], ZM, SC),false);

        operator_create_annihilate a2_spin_up(full_index_operator(flags[1], indexes[1], ZM, SC),true);
        operator_create_annihilate a2_spin_down(full_index_operator(flags[1], indexes[1], ZM, SC),false);

        operator_create_annihilate a3_spin_up(full_index_operator(flags[2], indexes[2], ZM, SC),true);
        operator_create_annihilate a3_spin_down(full_index_operator(flags[2], indexes[2], ZM, SC),false);

        operator_create_annihilate a4_spin_up(full_index_operator(flags[3], indexes[3], ZM, SC),true);
        operator_create_annihilate a4_spin_down(full_index_operator(flags[3], indexes[3], ZM, SC),false);

		// for spinup-down term
        operator_product tilde_product=~a1_spin_up*a2_spin_up*~a3_spin_down*a4_spin_down;
        C_coefficient C_tilde(flags,indexes, false, 0, false);

        if(!flag_analytic)
        	tilde_product=C_tilde.compute(ZM, SC, alpha)*tilde_product;

        //for same-spin terms
		operator_product spin_up_product=~a1_spin_up*a2_spin_up*~a3_spin_up*a4_spin_up;
		operator_product spin_down_product=~a1_spin_down*a2_spin_down*~a3_spin_down*a4_spin_down;
		C_coefficient C_spin_up(flags,indexes, false, 1, false);
		C_coefficient C_spin_down(flags,indexes, false, -1, false);

        if(!flag_analytic)
        {	
        	spin_up_product=C_spin_up.compute(ZM, SC, alpha)*spin_up_product;
        	spin_down_product=C_spin_down.compute(ZM, SC, alpha)*spin_down_product;
		}

		if(flags[0]!=0 && flags[1]!=0 && flags[2]!=0 && flags[3]!=0)
		{
			
			if( (flags[2]==flags[3] && indexes[2]==indexes[3]) && (flags[0]==flags[1] && indexes[0]==indexes[1]) )
			{
				if(_ED_upper_lower_band_interaction)
				{	
					H_psi_Q->add_term(C_tilde, tilde_product, number_terms_H_psi_Q);number_terms_H_psi_Q++;
					H_psi_Q->add_term(C_spin_up, spin_up_product, number_terms_H_psi_Q);number_terms_H_psi_Q++;
					H_psi_Q->add_term(C_spin_down, spin_down_product, number_terms_H_psi_Q);number_terms_H_psi_Q++;


					H_psi->add_term(C_tilde, tilde_product, number_terms_H_psi);number_terms_H_psi++;
					H_psi->add_term(C_spin_up, spin_up_product, number_terms_H_psi);number_terms_H_psi++;
					H_psi->add_term(C_spin_down, spin_down_product, number_terms_H_psi);number_terms_H_psi++;
				}
				tilde_term_taken=true;
				spin_term_taken=true;
			}
			if( (flags[0]==flags[3] && indexes[0]==indexes[3]) && (flags[1]==flags[2] && indexes[1]==indexes[2]) )
			{
				if(_ED_upper_lower_band_interaction)
				{
					H_psi_Q->add_term(C_spin_up, spin_up_product, number_terms_H_psi_Q);number_terms_H_psi_Q++;
					H_psi_Q->add_term(C_spin_down, spin_down_product, number_terms_H_psi_Q);number_terms_H_psi_Q++;

					H_psi->add_term(C_spin_up, spin_up_product, number_terms_H_psi);number_terms_H_psi++;
					H_psi->add_term(C_spin_down, spin_down_product, number_terms_H_psi);number_terms_H_psi++;
				}
				spin_term_taken=true;
			}

		}


		//spin-up - spin-down terms
 
        if(flags[0]==0 && flags[1]==0 && flags[2]==0 && flags[3]==0)
		{
			H_psi->add_term(C_tilde, tilde_product, number_terms_H_psi);number_terms_H_psi++;
			if(indexes[0]==indexes[1] && indexes[2]==indexes[3])
			{
				if(_ED_zero_modes_interaction)
				{
					H_psi_Q->add_term(C_tilde, tilde_product, number_terms_H_psi_Q);number_terms_H_psi_Q++;
				}
			}
			tilde_term_taken=true;
		}
		else if(flags[0]==0 && flags[1]==0 && ((flags[2]==1 && flags[3]==1 && indexes[2]==indexes[3]) || (flags[2]==-1 && flags[3]==-1 && indexes[2]==indexes[3]) ) )
		{
			H_psi->add_term(C_tilde, tilde_product, number_terms_H_psi);number_terms_H_psi++;
			if(indexes[0]==indexes[1])
			{
				if(_ED_zero_modes_interaction)
				{
					H_psi_Q->add_term(C_tilde, tilde_product, number_terms_H_psi_Q);number_terms_H_psi_Q++;
				}
			}
			tilde_term_taken=true;
		}
		else if(flags[2]==0 && flags[3]==0 && ((flags[0]==1 && flags[1]==1 && indexes[0]==indexes[1]) || (flags[0]==-1 && flags[1]==-1 && indexes[0]==indexes[1]) ) )			
  		{
			H_psi->add_term(C_tilde, tilde_product, number_terms_H_psi);number_terms_H_psi++;
			if(indexes[2]==indexes[3])
			{
				if(_ED_zero_modes_interaction)
				{
					H_psi_Q->add_term(C_tilde, tilde_product, number_terms_H_psi_Q);number_terms_H_psi_Q++;
				}
			}
			tilde_term_taken=true;
		}
		if(!tilde_term_taken)
        {
        		if(is_single_excitation(flags, indexes, true) || !_ED_only_1_el)
        		{
			V->add_term(C_tilde, tilde_product, number_terms_V);
			number_terms_V++;
        		}
        }

      
   		

        if (flags[0]==flags[2] && indexes[0]==indexes[2])
        {
        		if(!(flags[1]==flags[0] && indexes[1]==indexes[0]))
        		{
        			continue;
        		}
        }
        if (flags[1]==flags[3] && indexes[1]==indexes[3]) 
        {
        		if(!(flags[2]==flags[1] && indexes[2]==indexes[1]))
        		{
        			continue;
        		}
        }


        

        if(flags[0]==0 && flags[1]==0 && flags[2]==0 && flags[3]==0)
		{
			H_psi->add_term(C_spin_up, spin_up_product, number_terms_H_psi);number_terms_H_psi++;
			H_psi->add_term(C_spin_down, spin_down_product, number_terms_H_psi);number_terms_H_psi++;
			if((indexes[0]==indexes[1] && indexes[2]==indexes[3]) ||  (indexes[0]==indexes[3] && indexes[1]==indexes[2])  )
			{
				if(_ED_zero_modes_interaction)
				{
					H_psi_Q->add_term(C_spin_up, spin_up_product, number_terms_H_psi_Q);number_terms_H_psi_Q++;
					H_psi_Q->add_term(C_spin_down, spin_down_product, number_terms_H_psi_Q);number_terms_H_psi_Q++;
				}
			}
			spin_term_taken=true;
		}
		else if(flags[0]==0 && flags[1]==0 && ((flags[2]==1 && flags[3]==1 && indexes[2]==indexes[3]) || (flags[2]==-1 && flags[3]==-1 && indexes[2]==indexes[3]) ) )
		{
			H_psi->add_term(C_spin_up, spin_up_product, number_terms_H_psi);number_terms_H_psi++;
			H_psi->add_term(C_spin_down, spin_down_product, number_terms_H_psi);number_terms_H_psi++;
			if(indexes[0]==indexes[1])
			{
				if(_ED_zero_modes_interaction)
				{
					H_psi_Q->add_term(C_spin_up, spin_up_product, number_terms_H_psi_Q);number_terms_H_psi_Q++;
					H_psi_Q->add_term(C_spin_down, spin_down_product, number_terms_H_psi_Q);number_terms_H_psi_Q++;
				}
			}
			spin_term_taken=true;
		}
		else if(flags[2]==0 && flags[3]==0 && ((flags[0]==1 && flags[1]==1 && indexes[0]==indexes[1]) || (flags[0]==-1 && flags[1]==-1 && indexes[0]==indexes[1]) ) )			
  		{
			H_psi->add_term(C_spin_up, spin_up_product, number_terms_H_psi);number_terms_H_psi++;
			H_psi->add_term(C_spin_down, spin_down_product, number_terms_H_psi);number_terms_H_psi++;
			if(indexes[2]==indexes[3])
			{
				if(_ED_zero_modes_interaction)
				{
					H_psi_Q->add_term(C_spin_up, spin_up_product, number_terms_H_psi_Q);number_terms_H_psi_Q++;
					H_psi_Q->add_term(C_spin_down, spin_down_product, number_terms_H_psi_Q);number_terms_H_psi_Q++;
				}
			}
			spin_term_taken=true;
		}
		else if(flags[0]==0 && flags[3]==0 && ((flags[1]==1 && flags[2]==1 && indexes[1]==indexes[2]) || (flags[1]==-1 && flags[2]==-1 && indexes[1]==indexes[2]) ) )			
  		{
			H_psi->add_term(C_spin_up, spin_up_product, number_terms_H_psi);number_terms_H_psi++;
			H_psi->add_term(C_spin_down, spin_down_product, number_terms_H_psi);number_terms_H_psi++;
			if(indexes[0]==indexes[3])
			{
				if(_ED_zero_modes_interaction)
				{
					H_psi_Q->add_term(C_spin_up, spin_up_product, number_terms_H_psi_Q);number_terms_H_psi_Q++;
					H_psi_Q->add_term(C_spin_down, spin_down_product, number_terms_H_psi_Q);number_terms_H_psi_Q++;
				}
			}
			spin_term_taken=true;
		}
		else if(flags[1]==0 && flags[2]==0 && ((flags[0]==1 && flags[3]==1 && indexes[0]==indexes[3]) || (flags[0]==-1 && flags[3]==-1 && indexes[0]==indexes[3]) ) )			
  		{
			H_psi->add_term(C_spin_up, spin_up_product, number_terms_H_psi);number_terms_H_psi++;
			H_psi->add_term(C_spin_down, spin_down_product, number_terms_H_psi);number_terms_H_psi++;
			if(indexes[1]==indexes[2])
			{
				if(_ED_zero_modes_interaction)
				{
					H_psi_Q->add_term(C_spin_up, spin_up_product, number_terms_H_psi_Q);number_terms_H_psi_Q++;
					H_psi_Q->add_term(C_spin_down, spin_down_product, number_terms_H_psi_Q);number_terms_H_psi_Q++;
				}
			}
			spin_term_taken=true;
		}
  
		
      if(!spin_term_taken)
    	{
    		if(is_single_excitation(flags, indexes, false) || !_ED_only_1_el)
    		{
        	     if(are_operators_different(flags, indexes, ZM, SC))
        		{
        			int N1=full_index_operator(flags[0], indexes[0], ZM, SC);
        			int N2=full_index_operator(flags[1], indexes[1], ZM, SC);
        			int N3=full_index_operator(flags[2], indexes[2], ZM, SC);
        			int N4=full_index_operator(flags[3], indexes[3], ZM, SC);
        			int N1_init=N1;
        			int N2_init=N2;
        			int N3_init=N3;
        			int N4_init=N4;
        			if(N3<N1)
        			{
        				int buffer=N3;
        				N3=N1;
        				N1=buffer;
        			}
        			if(N4<N2)
        			{
        				int buffer=N4;
        				N4=N2;
        				N2=buffer;
        			}
        			unsigned long long int index_product_a_herm=two_ferm_index(N1, N3, max_index_operator,false);
        			unsigned long long int index_product_a=two_ferm_index(N2, N4, max_index_operator,false);
        			unsigned long long int index_product_full=index_product_a_herm*((max_index_operator*(max_index_operator-1))/2) + index_product_a;
        			if(!V_different_filled[index_product_full])
        			{
        				V_different_filled[index_product_full]=true;
					V_index[index_product_full]=number_terms_V;
		   			V->add_term(C_spin_up, spin_up_product, number_terms_V);
					number_terms_V++;
        	
		   			V->add_term(C_spin_down, spin_down_product, number_terms_V);
					number_terms_V++;
        			}
        			else
        			{
        				complex sign=0.0;   
        				if(N3_init>N1_init && N4_init>N2_init)
        					sign=1.0;
        				else if (N3_init>N1_init && N4_init<N2_init)
        					sign=-1.0;
        				else if (N3_init<N1_init && N4_init>N2_init)
        					sign=-1.0;
        				else
        					sign=1.0;

        				V->join_term(C_spin_up,  sign, spin_up_product, V_index[index_product_full]);
        				V->join_term(C_spin_down,  sign, spin_down_product, V_index[index_product_full]+1);
        			}
        		}
        		else	
        		{
		   		V->add_term(C_spin_up, spin_up_product, number_terms_V);
				number_terms_V++;
        	
		   		V->add_term(C_spin_down, spin_down_product, number_terms_V);
				number_terms_V++;
        		}
        	}

      }
	}
	fprintf(file_out, "flags: %d %d %d %d   indexes %d %d %d %d \n", flags[0], flags[1], flags[2], flags[3], indexes[0], indexes[1], indexes[2], indexes[3] );
		fflush(file_out);
	}


	free(V_different_filled);
	free(V_index);

	//2-fermionic terms 
	int indexes2d[2];
	int flags2d[2];
	
	
	for(flags2d[0]=-1;flags2d[0]<=1;flags2d[0]++)
	for(indexes2d[0]=0;indexes2d[0]<upper_limit_in_zone(flags2d[0], ZM, SC);indexes2d[0]++)
	for(flags2d[1]=-1;flags2d[1]<=1;flags2d[1]++)
	for(indexes2d[1]=0;indexes2d[1]<upper_limit_in_zone(flags2d[1], ZM, SC);indexes2d[1]++)	
	{
		
		bool two_ferm_term_taken=false;
		//spinup-down term
		operator_create_annihilate a1_spin_up(full_index_operator(flags2d[0], indexes2d[0], ZM, SC),true);
        operator_create_annihilate a1_spin_down(full_index_operator(flags2d[0], indexes2d[0], ZM, SC),false);

        operator_create_annihilate a2_spin_up(full_index_operator(flags2d[1], indexes2d[1], ZM, SC),true);
        operator_create_annihilate a2_spin_down(full_index_operator(flags2d[1], indexes2d[1], ZM, SC),false);

       	operator_product spin_up_product=-1.0*~a1_spin_up*a2_spin_up;
		operator_product spin_down_product=-1.0*~a1_spin_down*a2_spin_down;

		C_coefficient D_spin_up(flags2d,indexes2d, true, 1, false);
		C_coefficient D_spin_down(flags2d,indexes2d, true, -1, false);

        if(!flag_analytic)
        {	
        	spin_up_product=D_spin_up.compute(ZM, SC, alpha)*spin_up_product;
        	spin_down_product=D_spin_down.compute(ZM, SC, alpha)*spin_down_product;
		}

		if(flags2d[0]!=0 && flags2d[1]!=0)
		{
			
			if( flags2d[0]==flags2d[1]  &&  indexes2d[0]==indexes2d[1])
			{
				if(_ED_upper_lower_band_interaction)
				{
					H_psi_Q->add_term(D_spin_up, spin_up_product, number_terms_H_psi_Q);number_terms_H_psi_Q++;
					H_psi_Q->add_term(D_spin_down, spin_down_product, number_terms_H_psi_Q);number_terms_H_psi_Q++;
				
					H_psi->add_term(D_spin_up, spin_up_product, number_terms_H_psi);number_terms_H_psi++;
					H_psi->add_term(D_spin_down, spin_down_product, number_terms_H_psi);number_terms_H_psi++;
				}
				two_ferm_term_taken=true;
			}

		}

		if(flags2d[0]==0 && flags2d[1]==0)
		{
			H_psi->add_term(D_spin_up, spin_up_product, number_terms_H_psi);number_terms_H_psi++;
			H_psi->add_term(D_spin_down, spin_down_product, number_terms_H_psi);number_terms_H_psi++;
			two_ferm_term_taken=true;
			if(indexes2d[0]==indexes2d[1])
			{
				if(_ED_zero_modes_interaction)
				{
					H_psi_Q->add_term(D_spin_up, spin_up_product, number_terms_H_psi_Q);number_terms_H_psi_Q++;
					H_psi_Q->add_term(D_spin_down, spin_down_product, number_terms_H_psi_Q);number_terms_H_psi_Q++;
				}
			}
		}

      
    	if(!two_ferm_term_taken)
    	{
    		if(is_single_excitation_2d(flags2d, indexes2d) || !_ED_only_1_el)
    		{
			V->add_term(D_spin_up, spin_up_product, number_terms_V);
			number_terms_V++;
        	
			V->add_term(D_spin_down, spin_down_product, number_terms_V);
			number_terms_V++;
        	}
        }

	}


	//addition of kinetic energy
	flags2d[0]=0;
	flags2d[1]=0;
	indexes2d[0]=0;
	indexes2d[1]=0;
	C_coefficient dummy_coefficient(flags2d,indexes2d, true, 1, false);

		for(int count_lower_modes=0;count_lower_modes<SC->number_modes_minus_up; count_lower_modes++)
		{
			double energy=SC->energy_minus_up[count_lower_modes];
			operator_create_annihilate a1_spin_up(full_index_operator(-1, count_lower_modes, ZM, SC),true);
        	operator_create_annihilate a1_spin_down(full_index_operator(-1, count_lower_modes, ZM, SC),false);
			
			linear_combination_C energy_coef (complex (0.0,0.0), dummy_coefficient);
			energy_coef.const_shift=energy;
	
			operator_product spin_up_product=~a1_spin_up*a1_spin_up;
			operator_product spin_down_product=~a1_spin_down*a1_spin_down;
        		if(!flag_analytic)
        		{	
				spin_up_product=energy_coef.compute(ZM, SC, alpha)*spin_up_product;
				spin_down_product=energy_coef.compute(ZM, SC, alpha)*spin_down_product;
			}

			H_psi->add_term(energy_coef, spin_up_product, number_terms_H_psi);number_terms_H_psi++;
			H_psi->add_term(energy_coef, spin_down_product, number_terms_H_psi);number_terms_H_psi++;

			H_psi_Q->add_term(energy_coef, spin_up_product, number_terms_H_psi_Q);number_terms_H_psi_Q++;
			H_psi_Q->add_term(energy_coef, spin_down_product, number_terms_H_psi_Q);number_terms_H_psi_Q++;
	
		}
		for(int count_upper_modes=0;count_upper_modes<SC->number_modes_plus_up; count_upper_modes++)
		{
			double energy=SC->energy_plus_up[count_upper_modes];
			operator_create_annihilate a1_spin_up(full_index_operator(1, count_upper_modes, ZM, SC),true);
        		operator_create_annihilate a1_spin_down(full_index_operator(1, count_upper_modes, ZM, SC),false);
			
			linear_combination_C energy_coef (complex (0.0,0.0), dummy_coefficient);
			energy_coef.const_shift=energy;

			operator_product spin_up_product=~a1_spin_up*a1_spin_up;
			operator_product spin_down_product=~a1_spin_down*a1_spin_down;
        		if(!flag_analytic)
        		{	
				spin_up_product=energy_coef.compute(ZM, SC, alpha)*spin_up_product;
				spin_down_product=energy_coef.compute(ZM, SC, alpha)*spin_down_product;

			}
			H_psi->add_term(energy_coef, spin_up_product, number_terms_H_psi);number_terms_H_psi++;
			H_psi->add_term(energy_coef, spin_down_product, number_terms_H_psi);number_terms_H_psi++;

			H_psi_Q->add_term(energy_coef, spin_up_product, number_terms_H_psi_Q);number_terms_H_psi_Q++;
			H_psi_Q->add_term(energy_coef, spin_down_product, number_terms_H_psi_Q);number_terms_H_psi_Q++;
		}

		H_psi->number_terms=number_terms_H_psi;
		H_psi_Q->number_terms=number_terms_H_psi_Q;
		V->number_terms=number_terms_V;

		general_vector_state_analytic reference_vector;
		fast_multiplication (&reference_vector, H_psi_Q, reference_state ,ZM, SC);
		general_vector_state reference_vector_computed=reference_vector.compute(ZM, SC,alpha);
		double reference_energy=(~(*reference_state)^reference_vector_computed).re;

		fprintf(file_out, "reference_energy=%.15le\n", reference_energy);fflush(file_out);

		linear_combination_C energy_ref_coef (complex (0.0,0.0), dummy_coefficient);
		operator_product energy_ref_prod=1.0;
		energy_ref_coef.const_shift=-reference_energy;

		if(!flag_analytic)
        	{	
			energy_ref_prod=energy_ref_coef.compute(ZM, SC, alpha);
		}

		H_psi->add_term(energy_ref_coef, energy_ref_prod, number_terms_H_psi);number_terms_H_psi++;
		H_psi_Q->add_term( energy_ref_coef, energy_ref_prod, number_terms_H_psi_Q);number_terms_H_psi_Q++;

		H_psi->number_terms=number_terms_H_psi;
		H_psi_Q->number_terms=number_terms_H_psi_Q;
		V->number_terms=number_terms_V;

		fprintf(file_out, "final number_of_elements V=%llu\n", number_terms_V);
		fprintf(file_out, "final number_of_elements H psi=%llu\n", H_psi->number_terms);
		fprintf(file_out, "final number_of_elements H psi Q=%llu\n", H_psi_Q->number_terms);
		


}





template<class quantum_operator>
void    H_eff_full_addition(int flat_band_full_space_size, general_vector_state* flat_band_basis, 
        quantum_operator* H_interaction, quantum_operator* H_psi_Q,  effective_hamiltonian* H_eff, 
                zero_modes* ZM, scattering_states* SC, double alpha,
                    FILE* file_out)
{
			fprintf(file_out, "\n\n++++++++++\nConstruction of full effective Hamiltonian\n");fflush(file_out);
			quantum_operator H_interaction_herm;
			if(!_ED_save_RAM)
			    H_interaction_herm=~(*H_interaction);
			
			double* all_energies;
			bool* all_energies_computed;

			for(int count_initial_state_left=0;count_initial_state_left<flat_band_full_space_size;count_initial_state_left++)	
			{
				general_vector_state_analytic left_vector;

				if(!_ED_save_RAM)
				{
				    fast_multiplication (&left_vector, &H_interaction_herm, &(flat_band_basis[count_initial_state_left]),ZM, SC, 3);
				    if(count_initial_state_left==0)
				    {//array for storage of all computed intermediate energies for all basis vectors in the left array
					all_energies=new double[left_vector.theoretically_maximal_dim];
					all_energies_computed=(bool*) calloc(left_vector.theoretically_maximal_dim, sizeof(bool));
				    }
				}
				else
				{
				    quantum_operator H_interaction_herm_local=~(*H_interaction);
				    fast_multiplication (&left_vector, &H_interaction_herm_local, &(flat_band_basis[count_initial_state_left]),ZM, SC, 2);
				}


				for(int count_initial_state_right=0;count_initial_state_right<flat_band_full_space_size;count_initial_state_right++)
				{
					fprintf(file_out, "\n\n\n------------\nbasis_count_left=%d basis_count_right=%d \n", count_initial_state_left, count_initial_state_right );
					fflush(file_out); 

					general_vector_state_analytic right_vector;
					fast_multiplication (&right_vector, H_interaction, &(flat_band_basis[count_initial_state_right]),ZM, SC, 1);

					fprintf(file_out, "left_vector_dim=%llu  right _vector_dim=%llu\n", left_vector.current_space_dim, right_vector.current_space_dim);fflush(file_out);

					basis_vector_state  intermediate_state;
					double energy_N_computed=0.0;
					unsigned long long int count_filled=0;
					unsigned long long int count_energies_computed=0;


					for(unsigned long long int count_basis_left=0;count_basis_left<left_vector.current_space_dim;count_basis_left++)
					{
						if(count_basis_left%( (left_vector.current_space_dim/100)<1 ? 1 : (left_vector.current_space_dim/100) ) ==0)
						{
							fprintf(file_out, "%llu%%  ", count_basis_left/( (left_vector.current_space_dim/100)<1 ? 1 : (left_vector.current_space_dim/100) ));fflush(file_out);
							if(_ED_consistency_check && !_ED_save_RAM)
							{
								basis_vector_state restored=basis_vector_diracsea_restore(left_vector.full_index[count_basis_left],  ZM,  SC);
								if(restored==left_vector.basis_vectors[count_basis_left])
									{;}
								else
								{
									fprintf(file_out, "INCONSYSTENCY IN BASIS VECTORS INDEXING!\n");fflush(file_out);
								}
							}
						}
						if(_ED_numerical)
						{
							complex C_left=left_vector.basis_coefficients[count_basis_left].const_shift;
							if(fabs(C_left.re)<__IM_LIMIT_ED && fabs(C_left.im)<__IM_LIMIT_ED)
								continue;
						
							if(right_vector.filled[left_vector.full_index[count_basis_left]])
							{
								unsigned long long int count_basis_right=right_vector.real_index[left_vector.full_index[count_basis_left]];
								{
									complex C_right=right_vector.basis_coefficients[count_basis_right].const_shift;
									if(fabs(C_right.re)<__IM_LIMIT_ED && fabs(C_right.im)<__IM_LIMIT_ED)
										continue;

									if(!_ED_save_RAM)
									{
										if(all_energies_computed[left_vector.full_index[count_basis_left]])
										{
											energy_N_computed=all_energies[left_vector.full_index[count_basis_left]];
											count_energies_computed++;
										}
										else
										{
											energy_N_computed=fast_multiplication_Q (H_psi_Q, &(left_vector.basis_vectors[count_basis_left]), ZM, SC, alpha);
											all_energies_computed[left_vector.full_index[count_basis_left]]=true;
											all_energies[left_vector.full_index[count_basis_left]]=energy_N_computed;
										}
									}
									else
									{
										intermediate_state=basis_vector_diracsea_restore(left_vector.full_index[count_basis_left],  ZM,  SC);
										energy_N_computed=fast_multiplication_Q (H_psi_Q, &(intermediate_state), ZM, SC, alpha);
									}
									H_eff->add_ratio_in_element(count_initial_state_left, count_initial_state_right, ~C_left*C_right, energy_N_computed);
									count_filled++;
								}
							}
						}
						else
						{
							linear_combination_C C_left=left_vector.basis_coefficients[count_basis_left];
							if(fabs(C_left)<__IM_LIMIT_ED)
								continue;
						
							if(right_vector.filled[left_vector.full_index[count_basis_left]])
							{
								unsigned long long int count_basis_right=right_vector.real_index[left_vector.full_index[count_basis_left]];
								{
									linear_combination_C C_right=right_vector.basis_coefficients[count_basis_right];
									if(fabs(C_right)<__IM_LIMIT_ED)
										continue;

									if(!_ED_save_RAM)
									{
										if(all_energies_computed[left_vector.full_index[count_basis_left]])
										{
											energy_N_computed=all_energies[left_vector.full_index[count_basis_left]];
											count_energies_computed++;
										}
										else
										{
											energy_N_computed=fast_multiplication_Q (H_psi_Q, &(left_vector.basis_vectors[count_basis_left]), ZM, SC, alpha);
											all_energies_computed[left_vector.full_index[count_basis_left]]=true;
											all_energies[left_vector.full_index[count_basis_left]]=energy_N_computed;								
										}
									}
									else
									{
										intermediate_state=basis_vector_diracsea_restore(left_vector.full_index[count_basis_left],  ZM,  SC);
										energy_N_computed=fast_multiplication_Q (H_psi_Q, &(intermediate_state), ZM, SC, alpha);
									}
									complex C_left_computed=C_left.compute(ZM, SC, alpha);
									complex C_right_computed=C_right.compute(ZM, SC, alpha);
									H_eff->add_ratio_in_element(count_initial_state_left, count_initial_state_right, ~C_left_computed*C_right_computed, energy_N_computed);
									count_filled++;
								}
							}
						}
					}
					fprintf(file_out, "\nshare_coincided_lef_right_vector=%.15le\n", (double)count_filled/(double)(left_vector.current_space_dim));fflush(file_out);
					fprintf(file_out, "share_already_computed_energies=%.15le\n", (double)count_energies_computed/(double)count_filled);fflush(file_out);

				}
			}

			if(!_ED_save_RAM)
			{
				delete[] all_energies;
				free(all_energies_computed);
			}
}



#endif