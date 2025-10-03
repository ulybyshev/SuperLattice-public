#include "flat_band_operators.h"


linear_combination_C  Energy_Qpsi(basis_vector_state basis_vector, zero_modes* ZM, scattering_states* SC)
{

	//filling_factors
	double* n_factor_up;
	double* n_factor_down;
	n_factor_up=new double[SC->number_modes_minus_up+SC->number_modes_plus_up+ZM->number_modes];
	n_factor_down=new double[SC->number_modes_minus_up+SC->number_modes_plus_up+ZM->number_modes];
	

	for(int a=0;a<SC->number_modes_minus_up+SC->number_modes_plus_up+ZM->number_modes;a++)
	{	
         n_factor_up[a]=basis_vector.n_part_from_arrays(a, true) ? 1.0 : 0.0; 
         n_factor_down[a]=basis_vector.n_part_from_arrays(a, false) ? 1.0 : 0.0; 
	}
	
	int indexes[4];
	int flags[4];
	for(int i=0; i<4;i++)
		flags[i]=0;
	//flatband terms
	complex* numerical_coefficients=new complex [ZM->number_modes*ZM->number_modes*5 + ZM->number_modes*2 + (SC->number_modes_minus_up +  SC->number_modes_plus_up)*ZM->number_modes*10];
	C_coefficient* all_C_coefficients=new C_coefficient [ZM->number_modes*ZM->number_modes*5 + ZM->number_modes*2 + (SC->number_modes_minus_up +  SC->number_modes_plus_up)*ZM->number_modes*10];
	long int global_count=0;



	if(_ED_upper_lower_band_interaction)
	{

		//4-fermionic terms
		for(int a=0;a<ZM->number_modes;a++)
		for(int b=0;b<ZM->number_modes;b++)
		{
			//tilde term and usual spin-up-down terms
			{
				indexes[0]=a;
				indexes[1]=a;
				indexes[2]=b;
				indexes[3]=b;
				C_coefficient C_tilde(flags,indexes, false, 0, false);
				C_coefficient C_spin_up(flags,indexes, false, 1, false);
				C_coefficient C_spin_down(flags,indexes, false, -1, false);
				

       			double n_a_up=n_factor_up[SC->number_modes_minus_up + a];
       			double n_a_down=n_factor_down[SC->number_modes_minus_up + a];
       			double n_b_up=n_factor_up[SC->number_modes_minus_up + b];
       			double n_b_down=n_factor_down[SC->number_modes_minus_up + b];
       
				numerical_coefficients[global_count]=n_a_up*n_b_down;
				all_C_coefficients[global_count]=C_tilde;
				global_count++;

				numerical_coefficients[global_count]=n_a_up*n_b_up;
				all_C_coefficients[global_count]=C_spin_up;
				global_count++;

				numerical_coefficients[global_count]=n_a_down*n_b_down;
				all_C_coefficients[global_count]=C_spin_down;
				global_count++;

				
			}
			//additional spin-up-down terms
			if(a!=b)
			{
				indexes[0]=a;
				indexes[1]=b;
				indexes[2]=b;
				indexes[3]=a;

				C_coefficient C_spin_up(flags,indexes, false, 1, false);
				C_coefficient C_spin_down(flags,indexes, false, -1, false);
				
       			double n_a_up=n_factor_up[SC->number_modes_minus_up + a];
       			double n_a_down=n_factor_down[SC->number_modes_minus_up + a];
       			double n_b_up=n_factor_up[SC->number_modes_minus_up + b];
       			double n_b_down=n_factor_down[SC->number_modes_minus_up + b];

				numerical_coefficients[global_count]=n_a_up*(1.0-n_b_up);
				all_C_coefficients[global_count]=C_spin_up;
				global_count++;

				numerical_coefficients[global_count]=n_a_down*(1.0-n_b_down);
				all_C_coefficients[global_count]=C_spin_down;
				global_count++;

			}

		}


		//two fermionic terms
		for(int a=0;a<ZM->number_modes;a++)
		{
			{
				int indexes2d[2], flags2d[2];
				indexes2d[0]=a;
				indexes2d[1]=a;
				flags2d[0]=0;
				flags2d[1]=0;
				


				C_coefficient D_spin_up(flags2d,indexes2d,  true, 1, false);
				C_coefficient D_spin_down(flags2d,indexes2d, true, -1, false);
				
    			double n_a_up=n_factor_up[SC->number_modes_minus_up + a];
       			double n_a_down=n_factor_down[SC->number_modes_minus_up + a];

				numerical_coefficients[global_count]=-n_a_up;
				all_C_coefficients[global_count]=D_spin_up;
				global_count++;

				numerical_coefficients[global_count]=-n_a_down;
				all_C_coefficients[global_count]=D_spin_down;
				global_count++;

			}

		}


		//cross-terms between zero modes and other bands
		//4-fermionic terms
		for(int a=0;a<ZM->number_modes;a++)
		for(int zone_b=-1;zone_b<2;zone_b+=2)
		for(int b=0;b<(zone_b<0 ? SC->number_modes_minus_up : SC->number_modes_plus_up );b++)
		{
			//tilde term and usual spin-up-down terms
			{
				indexes[0]=a;
				indexes[1]=a;
				indexes[2]=b;
				indexes[3]=b;
				flags[0]=0;
				flags[1]=0;
				flags[2]=zone_b;
				flags[3]=zone_b;
				
				C_coefficient C_tilde(flags,indexes, false, 0, false);
				C_coefficient C_spin_up(flags,indexes, false, 1, false);
				C_coefficient C_spin_down(flags,indexes, false, -1, false);
       			
      			double n_a_up=n_factor_up[SC->number_modes_minus_up + a];
       			double n_a_down=n_factor_down[SC->number_modes_minus_up + a];

       			double n_b_up=n_factor_up[zone_b<0 ? b : SC->number_modes_minus_up  + ZM->number_modes + b];
       			double n_b_down=n_factor_down[zone_b<0 ? b : SC->number_modes_minus_up  + ZM->number_modes + b];
       			
				numerical_coefficients[global_count]=n_a_up*n_b_down;
				all_C_coefficients[global_count]=C_tilde;
				global_count++;

				numerical_coefficients[global_count]=n_a_up*n_b_up;
				all_C_coefficients[global_count]=C_spin_up;
				global_count++;

				numerical_coefficients[global_count]=n_a_down*n_b_down;
				all_C_coefficients[global_count]=C_spin_down;
				global_count++;


			
			}
			//tilde term and usual spin-up-down terms (inverse order of operators)
			{
				indexes[0]=b;
				indexes[1]=b;
				indexes[2]=a;
				indexes[3]=a;
				flags[0]=zone_b;
				flags[1]=zone_b;
				flags[2]=0;
				flags[3]=0;
				
				C_coefficient C_tilde(flags,indexes, false, 0, false);
				C_coefficient C_spin_up(flags,indexes, false, 1, false);
				C_coefficient C_spin_down(flags,indexes, false, -1, false);
       			
       		  	double n_a_up=n_factor_up[SC->number_modes_minus_up + a];
       			double n_a_down=n_factor_down[SC->number_modes_minus_up + a];

       			double n_b_up=n_factor_up[zone_b<0 ? b : SC->number_modes_minus_up  + ZM->number_modes + b];
       			double n_b_down=n_factor_down[zone_b<0 ? b : SC->number_modes_minus_up  + ZM->number_modes + b];
    
				numerical_coefficients[global_count]=n_b_up*n_a_down;
				all_C_coefficients[global_count]=C_tilde;
				global_count++;

				numerical_coefficients[global_count]=n_a_up*n_b_up;
				all_C_coefficients[global_count]=C_spin_up;
				global_count++;

				numerical_coefficients[global_count]=n_a_down*n_b_down;
				all_C_coefficients[global_count]=C_spin_down;
				global_count++;

			}

			//additional spin-up-down terms
			{
				indexes[0]=a;
				indexes[1]=b;
				indexes[2]=b;
				indexes[3]=a;
				flags[0]=0;
				flags[1]=zone_b;
				flags[2]=zone_b;
				flags[3]=0;
				C_coefficient C_spin_up(flags,indexes, false, 1, false);
				C_coefficient C_spin_down(flags,indexes, false, -1, false);
       			

				double n_a_up=n_factor_up[SC->number_modes_minus_up + a];
       			double n_a_down=n_factor_down[SC->number_modes_minus_up + a];

       			double n_b_up=n_factor_up[zone_b<0 ? b : SC->number_modes_minus_up  + ZM->number_modes + b];
       			double n_b_down=n_factor_down[zone_b<0 ? b : SC->number_modes_minus_up  + ZM->number_modes + b];

				numerical_coefficients[global_count]=n_a_up*(1.0-n_b_up);
				all_C_coefficients[global_count]=C_spin_up;
				global_count++;

				numerical_coefficients[global_count]=n_a_down*(1.0-n_b_down);
				all_C_coefficients[global_count]=C_spin_down;
				global_count++;

			}
			//additional spin-up-down terms (inverse order)
			{
				indexes[0]=b;
				indexes[1]=a;
				indexes[2]=a;
				indexes[3]=b;
				flags[0]=zone_b;
				flags[1]=0;
				flags[2]=0;
				flags[3]=zone_b;
				C_coefficient C_spin_up(flags,indexes, false, 1, false);
				C_coefficient C_spin_down(flags,indexes, false, -1, false);
       			
				double n_a_up=n_factor_up[SC->number_modes_minus_up + a];
       			double n_a_down=n_factor_down[SC->number_modes_minus_up + a];

       			double n_b_up=n_factor_up[zone_b<0 ? b : SC->number_modes_minus_up  + ZM->number_modes + b];
       			double n_b_down=n_factor_down[zone_b<0 ? b : SC->number_modes_minus_up  + ZM->number_modes + b];

				numerical_coefficients[global_count]=n_b_up*(1.0-n_a_up);
				all_C_coefficients[global_count]=C_spin_up;
				global_count++;

				numerical_coefficients[global_count]=n_b_down*(1.0-n_a_down);
				all_C_coefficients[global_count]=C_spin_down;
				global_count++;
			}

		}

	}
	else
	{
		//charge-charge interaction
		//4-fermionic terms
		for(int a=0;a<ZM->number_modes;a++)
		for(int b=0;b<ZM->number_modes;b++)
		{
			indexes[0]=a;
			indexes[1]=a;
			indexes[2]=b;
			indexes[3]=b;
			for(int i=0; i<4;i++)
				flags[i]=0;
			C_coefficient C_tilde(flags,indexes, false, 0, false);

       			

			double n_a_up=n_factor_up[SC->number_modes_minus_up + a];
       			double n_a_down=n_factor_down[SC->number_modes_minus_up + a];
       			double n_b_up=n_factor_up[SC->number_modes_minus_up + b];
       			double n_b_down=n_factor_down[SC->number_modes_minus_up + b];
			
			if(a==b)
			{
				numerical_coefficients[global_count]=0.5*(n_a_up+n_a_down-1.0)*(n_a_up+n_a_down-1.0);
				all_C_coefficients[global_count]=C_tilde;
				global_count++;
			}
			else
			{
				numerical_coefficients[global_count]=0.5*(n_a_up+n_a_down-1.0)*(n_b_up+n_b_down-1.0);
				all_C_coefficients[global_count]=C_tilde;
				global_count++;				
			}
		}
	}


	linear_combination_C energy_result(numerical_coefficients, all_C_coefficients, global_count);

	delete[] n_factor_up;
	delete[] n_factor_down;
	delete[] numerical_coefficients;
	delete[] all_C_coefficients;
	return energy_result-psi_interaction_constant;
}


void Hamiltonian_Qpsi(general_operator* operator_for_output, zero_modes* ZM, scattering_states* SC,double alpha)
{
		int indexes[4];
		int flags[4];
		for(int i=0; i<4;i++)
			flags[i]=0;
		//flatband terms
		*operator_for_output=0.0;
		//constant shift: in otder to bring the energy at the same scale as pure charge-charge interaction
	

	if(_ED_upper_lower_band_interaction)
	{
		//4-fermionic terms
		for(int a=0;a<ZM->number_modes;a++)
		for(int b=0;b<ZM->number_modes;b++)
		{
			//tilde term and usual spin-up-down terms
			{
				indexes[0]=a;
				indexes[1]=a;
				indexes[2]=b;
				indexes[3]=b;
				complex C_tilde=C_coefficient_nn(ZM, SC, indexes, flags, alpha);
				complex C_spin_up=C_coefficient_spin_nn(ZM, SC, indexes, flags, true, alpha);
				complex C_spin_down=C_coefficient_spin_nn(ZM, SC, indexes, flags, false, alpha);
       			
       			operator_create_annihilate a_spin_up(SC->number_modes_minus_up + a,true);
                operator_create_annihilate a_spin_down(SC->number_modes_minus_up + a,false);

                operator_create_annihilate b_spin_up(SC->number_modes_minus_up + b,true);
                operator_create_annihilate b_spin_down(SC->number_modes_minus_up + b,false);

                if(fabs(C_tilde.im)<__IM_LIMIT_ED)
                    C_tilde.im=0.0;

                if(fabs(C_spin_up.im)<__IM_LIMIT_ED)
                    C_spin_up.im=0.0;

                if(fabs(C_spin_down.im)<__IM_LIMIT_ED)
                    C_spin_down.im=0.0;

				general_operator tilde_term;
            	general_operator spin_up_term;
            	general_operator spin_down_term;

                tilde_term=C_tilde*~a_spin_up*a_spin_up*~b_spin_down*b_spin_down;
                spin_up_term=C_spin_up*~a_spin_up*a_spin_up*~b_spin_up*b_spin_up;
                spin_down_term=C_spin_down*~a_spin_down*a_spin_down*~b_spin_down*b_spin_down;

                *operator_for_output=(*operator_for_output) + tilde_term+spin_up_term+spin_down_term;
			}
			//additional spin-up-down terms
			if(a!=b)
			{
				indexes[0]=a;
				indexes[1]=b;
				indexes[2]=b;
				indexes[3]=a;
				complex C_spin_up=C_coefficient_spin_nn(ZM, SC, indexes, flags, true, alpha);
				complex C_spin_down=C_coefficient_spin_nn(ZM, SC, indexes, flags, false, alpha);
       			
       			operator_create_annihilate a_spin_up(SC->number_modes_minus_up + a,true);
                operator_create_annihilate a_spin_down(SC->number_modes_minus_up + a,false);

                operator_create_annihilate b_spin_up(SC->number_modes_minus_up + b,true);
                operator_create_annihilate b_spin_down(SC->number_modes_minus_up + b,false);

                if(fabs(C_spin_up.im)<__IM_LIMIT_ED)
                    C_spin_up.im=0.0;

                if(fabs(C_spin_down.im)<__IM_LIMIT_ED)
                    C_spin_down.im=0.0;

            	general_operator spin_up_term;
            	general_operator spin_down_term;

                spin_up_term=C_spin_up*~a_spin_up*b_spin_up*~b_spin_up*a_spin_up;
                spin_down_term=C_spin_down*~a_spin_down*b_spin_down*~b_spin_down*a_spin_down;

                *operator_for_output=(*operator_for_output) + spin_up_term+spin_down_term;			
			}

		}

		//two fermionic terms
		for(int a=0;a<ZM->number_modes;a++)
		{
			{
				int indexes2d[2], flags2d[2];
				indexes2d[0]=a;
				indexes2d[1]=a;
				flags2d[0]=0;
				flags2d[1]=0;
				
				complex D_spin_up=D_coefficient_spin_nn(ZM, SC, indexes2d, flags2d, true, alpha);
				complex D_spin_down=D_coefficient_spin_nn(ZM, SC, indexes2d, flags2d, false, alpha);
       			
       			operator_create_annihilate a_spin_up(SC->number_modes_minus_up + a,true);
                operator_create_annihilate a_spin_down(SC->number_modes_minus_up + a,false);


                if(fabs(D_spin_up.im)<__IM_LIMIT_ED)
                    D_spin_up.im=0.0;

                if(fabs(D_spin_down.im)<__IM_LIMIT_ED)
                    D_spin_down.im=0.0;

            	general_operator spin_up_term;
            	general_operator spin_down_term;

                spin_up_term=D_spin_up*~a_spin_up*a_spin_up;
                spin_down_term=D_spin_down*~a_spin_down*a_spin_down;

                *operator_for_output=(*operator_for_output) - spin_up_term - spin_down_term;			
			}

		}


		//cross-terms between zero modes and other bands
		//4-fermionic terms
		for(int a=0;a<ZM->number_modes;a++)
		for(int zone_b=-1;zone_b<2;zone_b+=2)
		for(int b=0;b<(zone_b<0 ? SC->number_modes_minus_up : SC->number_modes_plus_up );b++)
		{
			//tilde term and usual spin-up-down terms
			{
				indexes[0]=a;
				indexes[1]=a;
				indexes[2]=b;
				indexes[3]=b;
				flags[0]=0;
				flags[1]=0;
				flags[2]=zone_b;
				flags[3]=zone_b;
				
				complex C_tilde=C_coefficient_nn(ZM, SC, indexes, flags, alpha);
				complex C_spin_up=C_coefficient_spin_nn(ZM, SC, indexes, flags, true, alpha);
				complex C_spin_down=C_coefficient_spin_nn(ZM, SC, indexes, flags, false, alpha);
       			
       			operator_create_annihilate a_spin_up(SC->number_modes_minus_up + a,true);
                operator_create_annihilate a_spin_down(SC->number_modes_minus_up + a,false);

                operator_create_annihilate b_spin_up(zone_b<0 ? b : SC->number_modes_minus_up  + ZM->number_modes + b,true);
                operator_create_annihilate b_spin_down(zone_b<0 ? b : SC->number_modes_minus_up  + ZM->number_modes + b,false);

                if(fabs(C_tilde.im)<__IM_LIMIT_ED)
                    C_tilde.im=0.0;

                if(fabs(C_spin_up.im)<__IM_LIMIT_ED)
                    C_spin_up.im=0.0;

                if(fabs(C_spin_down.im)<__IM_LIMIT_ED)
                    C_spin_down.im=0.0;

				general_operator tilde_term;
            	general_operator spin_up_term;
            	general_operator spin_down_term;

                tilde_term=C_tilde*~a_spin_up*a_spin_up*~b_spin_down*b_spin_down;
                spin_up_term=C_spin_up*~a_spin_up*a_spin_up*~b_spin_up*b_spin_up;
                spin_down_term=C_spin_down*~a_spin_down*a_spin_down*~b_spin_down*b_spin_down;

                *operator_for_output=(*operator_for_output) + tilde_term+spin_up_term+spin_down_term;
			}
			//tilde term and usual spin-up-down terms (inverse order of operators)
			{
				indexes[0]=b;
				indexes[1]=b;
				indexes[2]=a;
				indexes[3]=a;
				flags[0]=zone_b;
				flags[1]=zone_b;
				flags[2]=0;
				flags[3]=0;
				
				complex C_tilde=C_coefficient_nn(ZM, SC, indexes, flags, alpha);
				complex C_spin_up=C_coefficient_spin_nn(ZM, SC, indexes, flags, true, alpha);
				complex C_spin_down=C_coefficient_spin_nn(ZM, SC, indexes, flags, false, alpha);
       			
       			operator_create_annihilate a_spin_up(SC->number_modes_minus_up + a,true);
                operator_create_annihilate a_spin_down(SC->number_modes_minus_up + a,false);

                operator_create_annihilate b_spin_up(zone_b<0 ? b : SC->number_modes_minus_up  + ZM->number_modes + b,true);
                operator_create_annihilate b_spin_down(zone_b<0 ? b : SC->number_modes_minus_up  + ZM->number_modes + b,false);

                if(fabs(C_tilde.im)<__IM_LIMIT_ED)
                    C_tilde.im=0.0;

                if(fabs(C_spin_up.im)<__IM_LIMIT_ED)
                    C_spin_up.im=0.0;

                if(fabs(C_spin_down.im)<__IM_LIMIT_ED)
                    C_spin_down.im=0.0;

				general_operator tilde_term;
            	general_operator spin_up_term;
            	general_operator spin_down_term;

                tilde_term=C_tilde*~b_spin_up*b_spin_up*~a_spin_down*a_spin_down;
                spin_up_term=C_spin_up*~b_spin_up*b_spin_up*~a_spin_up*a_spin_up;
                spin_down_term=C_spin_down*~b_spin_down*b_spin_down*~a_spin_down*a_spin_down;

                *operator_for_output=(*operator_for_output) + tilde_term+spin_up_term+spin_down_term;
			}
			
			//additional spin-up-down terms
			{
				indexes[0]=a;
				indexes[1]=b;
				indexes[2]=b;
				indexes[3]=a;
				flags[0]=0;
				flags[1]=zone_b;
				flags[2]=zone_b;
				flags[3]=0;
				complex C_spin_up=C_coefficient_spin_nn(ZM, SC, indexes, flags, true, alpha);
				complex C_spin_down=C_coefficient_spin_nn(ZM, SC, indexes, flags, false, alpha);
       			
          		operator_create_annihilate a_spin_up(SC->number_modes_minus_up + a,true);
                operator_create_annihilate a_spin_down(SC->number_modes_minus_up + a,false);

                operator_create_annihilate b_spin_up(zone_b<0 ? b : SC->number_modes_minus_up  + ZM->number_modes + b,true);
                operator_create_annihilate b_spin_down(zone_b<0 ? b : SC->number_modes_minus_up  + ZM->number_modes + b,false);

                if(fabs(C_spin_up.im)<__IM_LIMIT_ED)
                    C_spin_up.im=0.0;

                if(fabs(C_spin_down.im)<__IM_LIMIT_ED)
                    C_spin_down.im=0.0;

            	general_operator spin_up_term;
            	general_operator spin_down_term;

                spin_up_term=C_spin_up*~a_spin_up*b_spin_up*~b_spin_up*a_spin_up;
                spin_down_term=C_spin_down*~a_spin_down*b_spin_down*~b_spin_down*a_spin_down;

                *operator_for_output=(*operator_for_output) + spin_up_term+spin_down_term;			
			}
			//additional spin-up-down terms (inverse order)
			{
				indexes[0]=b;
				indexes[1]=a;
				indexes[2]=a;
				indexes[3]=b;
				flags[0]=zone_b;
				flags[1]=0;
				flags[2]=0;
				flags[3]=zone_b;
				complex C_spin_up=C_coefficient_spin_nn(ZM, SC, indexes, flags, true, alpha);
				complex C_spin_down=C_coefficient_spin_nn(ZM, SC, indexes, flags, false, alpha);
       			
      			operator_create_annihilate a_spin_up(SC->number_modes_minus_up + a,true);
                operator_create_annihilate a_spin_down(SC->number_modes_minus_up + a,false);

                operator_create_annihilate b_spin_up(zone_b<0 ? b : SC->number_modes_minus_up  + ZM->number_modes + b,true);
                operator_create_annihilate b_spin_down(zone_b<0 ? b : SC->number_modes_minus_up  + ZM->number_modes + b,false);

                if(fabs(C_spin_up.im)<__IM_LIMIT_ED)
                    C_spin_up.im=0.0;

                if(fabs(C_spin_down.im)<__IM_LIMIT_ED)
                    C_spin_down.im=0.0;

            	general_operator spin_up_term;
            	general_operator spin_down_term;

                spin_up_term=C_spin_up*~b_spin_up*a_spin_up*~a_spin_up*b_spin_up;
                spin_down_term=C_spin_down*~b_spin_down*a_spin_down*~a_spin_down*b_spin_down;

                *operator_for_output=(*operator_for_output) + spin_up_term+spin_down_term;			
			}

		}
	}
	else
	{
		//charge-charge interaction
		//4-fermionic terms
		for(int a=0;a<ZM->number_modes;a++)
		for(int b=0;b<ZM->number_modes;b++)
		{
			indexes[0]=a;
			indexes[1]=a;
			indexes[2]=b;
			indexes[3]=b;
			for(int i=0; i<4;i++)
				flags[i]=0;

			
			complex C_tilde=C_coefficient_nn(ZM, SC, indexes, flags, alpha);
			operator_create_annihilate a_spin_up(SC->number_modes_minus_up + a,true);
            operator_create_annihilate a_spin_down(SC->number_modes_minus_up + a,false);

            operator_create_annihilate b_spin_up(SC->number_modes_minus_up + b,true);
            operator_create_annihilate b_spin_down(SC->number_modes_minus_up + b,false);

            if(fabs(C_tilde.im)<__IM_LIMIT_ED)
                    C_tilde.im=0.0;

			general_operator tilde_term;
            general_operator charge_a, charge_b;
            charge_a=~a_spin_up*a_spin_up + ~a_spin_down*a_spin_down-1.0;
			charge_b=~b_spin_up*b_spin_up + ~b_spin_down*b_spin_down-1.0;
            
    
			if(a==b)
			{
				tilde_term=0.5*C_tilde*charge_a*charge_a;
			}
			else
			{
				tilde_term=0.5*(C_tilde)*charge_a*charge_b;
			}
			*operator_for_output=(*operator_for_output) + tilde_term;
		}		
	}

}

linear_combination_C  Energy_Qchi(basis_vector_state basis_vector, zero_modes* ZM, scattering_states* SC)
{
	//filling_factors
	double** n_factor_up;
	n_factor_up=new double* [2];
	n_factor_up[0]=new double[SC->number_modes_minus_up];
	n_factor_up[1]=new double[SC->number_modes_plus_up];
	double** n_factor_down;
	n_factor_down=new double* [2];
	n_factor_down[0]=new double[SC->number_modes_minus_up];
	n_factor_down[1]=new double[SC->number_modes_plus_up];

    	complex* numerical_coefficients=new complex [ (SC->number_modes_minus_up +  SC->number_modes_plus_up)*(SC->number_modes_minus_up +  SC->number_modes_plus_up)*6 +  (SC->number_modes_minus_up +  SC->number_modes_plus_up)*2];
    	C_coefficient* all_C_coefficients=new C_coefficient  [ (SC->number_modes_minus_up +  SC->number_modes_plus_up)*(SC->number_modes_minus_up +  SC->number_modes_plus_up)*6 +  (SC->number_modes_minus_up +  SC->number_modes_plus_up)*2];
    	long int global_count=0;


	for(int zone_a=-1;zone_a<2;zone_a+=2)
	for(int a=0;a<(zone_a<0 ? SC->number_modes_minus_up : SC->number_modes_plus_up );a++)
	{
	     n_factor_up[zone_a<0 ? 0 : 1][a]=basis_vector.n_part_from_arrays(zone_a<0 ? a : SC->number_modes_minus_up  + ZM->number_modes + a, true) ? 1.0 : 0.0;  
         n_factor_down[zone_a<0 ? 0 : 1][a]=basis_vector.n_part_from_arrays(zone_a<0 ? a : SC->number_modes_minus_up  + ZM->number_modes + a, false) ? 1.0 : 0.0; 
	}


	int indexes[4];
	int flags[4];
	for(int i=0; i<4;i++)
			flags[i]=0;

	if(_ED_upper_lower_band_interaction)
	{
		//potential energy
		//4-fermionic terms
		for(int zone_a=-1;zone_a<2;zone_a+=2)
		for(int a=0;a<(zone_a<0 ? SC->number_modes_minus_up : SC->number_modes_plus_up );a++)
		for(int zone_b=-1;zone_b<2;zone_b+=2)
		for(int b=0;b<(zone_b<0 ? SC->number_modes_minus_up : SC->number_modes_plus_up );b++)
		{
			//tilde term and usual spin-up-down terms
			{
				indexes[0]=a;
				indexes[1]=a;
				indexes[2]=b;
				indexes[3]=b;
				flags[0]=zone_a;
				flags[1]=zone_a;
				flags[2]=zone_b;
				flags[3]=zone_b;
				C_coefficient C_tilde(flags,indexes, false, 0, false);
				C_coefficient C_spin_up(flags,indexes, false, 1, false);
				C_coefficient C_spin_down(flags,indexes, false, -1, false);

				numerical_coefficients[global_count]=n_factor_up[zone_a<0 ? 0 : 1][a]*n_factor_down[zone_b<0 ? 0 : 1][b];
				all_C_coefficients[global_count]=C_tilde;
				global_count++;

				numerical_coefficients[global_count]=n_factor_up[zone_a<0 ? 0 : 1][a]*n_factor_up[zone_b<0 ? 0 : 1][b];
				all_C_coefficients[global_count]=C_spin_up;
				global_count++;

				numerical_coefficients[global_count]=n_factor_down[zone_a<0 ? 0 : 1][a]*n_factor_down[zone_b<0 ? 0 : 1][b];
				all_C_coefficients[global_count]=C_spin_down;
				global_count++;

			}
			//additional spin-up-down terms
			if (!(a==b && zone_a==zone_b))
			{
				indexes[0]=a;
				indexes[1]=b;
				indexes[2]=b;
				indexes[3]=a;
				flags[0]=zone_a;
				flags[1]=zone_b;
				flags[2]=zone_b;
				flags[3]=zone_a;
				C_coefficient C_spin_up(flags,indexes, false, 1, false);
				C_coefficient C_spin_down(flags,indexes, false, -1, false);

				numerical_coefficients[global_count]=n_factor_up[zone_a<0 ? 0 : 1][a]*(1.0-n_factor_up[zone_b<0 ? 0 : 1][b]);
				all_C_coefficients[global_count]=C_spin_up;
				global_count++;

				numerical_coefficients[global_count]=n_factor_down[zone_a<0 ? 0 : 1][a]*(1.0-n_factor_down[zone_b<0 ? 0 : 1][b]);
				all_C_coefficients[global_count]=C_spin_down;
				global_count++;

			}

		}

		//two fermionic terms
		for(int zone_a=-1;zone_a<2;zone_a+=2)
		for(int a=0;a<(zone_a<0 ? SC->number_modes_minus_up : SC->number_modes_plus_up );a++)
		{
			{
				int indexes2d[2], flags2d[2];
				indexes2d[0]=a;
				indexes2d[1]=a;
				flags2d[0]=zone_a;
				flags2d[1]=zone_a;

    				C_coefficient D_spin_up(flags2d,indexes2d,  true, 1, false);
				C_coefficient D_spin_down(flags2d,indexes2d, true, -1, false);


				numerical_coefficients[global_count]=n_factor_up[zone_a<0 ? 0 : 1][a];
				all_C_coefficients[global_count]=D_spin_up;
				global_count++;

				numerical_coefficients[global_count]=n_factor_down[zone_a<0 ? 0 : 1][a];
				all_C_coefficients[global_count]=D_spin_down;
				global_count++;

			}

		}
	}
	else
	{
		global_count=1;
		numerical_coefficients[0]=0.0;
		indexes[0]=0;
		indexes[1]=0;
		indexes[2]=0;
		indexes[3]=0;
		flags[0]=0;
		flags[1]=0;
		flags[2]=0;
		flags[3]=0;
		all_C_coefficients[0]=C_coefficient(flags,indexes, false, 0, false);
	}

	linear_combination_C energy_result(numerical_coefficients, all_C_coefficients, global_count);

//linear_combination_C energy_result;
//kinetic energy
		for(int count_lower_modes=0;count_lower_modes<SC->number_modes_minus_up; count_lower_modes++)
		{
			double energy=SC->energy_minus_up[count_lower_modes];

			energy_result = energy_result + energy*(n_factor_up[0][count_lower_modes]+n_factor_down[0][count_lower_modes]);
	
		}
		for(int count_upper_modes=0;count_upper_modes<SC->number_modes_plus_up; count_upper_modes++)
		{
			double energy=SC->energy_plus_up[count_upper_modes];
			energy_result = energy_result + energy*(n_factor_up[1][count_upper_modes]+n_factor_down[1][count_upper_modes]);
		}
	


	delete[] n_factor_up[0];
	delete[] n_factor_up[1];

	delete[] n_factor_down[0];
	delete[] n_factor_down[1];
	
	delete[] n_factor_down;	
	delete[] n_factor_up;
    	delete[] numerical_coefficients;
	delete[] all_C_coefficients;


	return energy_result-chi_interaction_constant;
}


void Hamiltonian_Qchi_potential(general_operator* operator_for_output, zero_modes* ZM, scattering_states* SC,double alpha)
{
	int indexes[4];
	int flags[4];
	for(int i=0; i<4;i++)
		flags[i]=0;
	//flatband terms
	*operator_for_output=0.0;
	//constant shift: in otder to bring the energy at the same scale as pure charge-charge interaction
	
	if(_ED_upper_lower_band_interaction)
	{
		//4-fermionic terms
		for(int zone_a=-1;zone_a<2;zone_a+=2)
		for(int a=0;a<(zone_a<0 ? SC->number_modes_minus_up : SC->number_modes_plus_up );a++)
		for(int zone_b=-1;zone_b<2;zone_b+=2)
		for(int b=0;b<(zone_b<0 ? SC->number_modes_minus_up : SC->number_modes_plus_up );b++)
		{
			//tilde term and usual spin-up-down terms
			{
				indexes[0]=a;
				indexes[1]=a;
				indexes[2]=b;
				indexes[3]=b;
				flags[0]=zone_a;
				flags[1]=zone_a;
				flags[2]=zone_b;
				flags[3]=zone_b;
				complex C_tilde=C_coefficient_nn(ZM, SC, indexes, flags, alpha);
				complex C_spin_up=C_coefficient_spin_nn(ZM, SC, indexes, flags, true, alpha);
				complex C_spin_down=C_coefficient_spin_nn(ZM, SC, indexes, flags, false, alpha);
       			
                operator_create_annihilate a_spin_up(zone_a<0 ? a : SC->number_modes_minus_up  + ZM->number_modes + a,true);
                operator_create_annihilate a_spin_down(zone_a<0 ? a : SC->number_modes_minus_up  + ZM->number_modes + a,false);

                operator_create_annihilate b_spin_up(zone_b<0 ? b : SC->number_modes_minus_up  + ZM->number_modes + b,true);
                operator_create_annihilate b_spin_down(zone_b<0 ? b : SC->number_modes_minus_up  + ZM->number_modes + b,false);

 
                if(fabs(C_tilde.im)<__IM_LIMIT_ED)
                    C_tilde.im=0.0;

                if(fabs(C_spin_up.im)<__IM_LIMIT_ED)
                    C_spin_up.im=0.0;

                if(fabs(C_spin_down.im)<__IM_LIMIT_ED)
                    C_spin_down.im=0.0;

				general_operator tilde_term;
            	general_operator spin_up_term;
            	general_operator spin_down_term;

                tilde_term=C_tilde*~a_spin_up*a_spin_up*~b_spin_down*b_spin_down;
                spin_up_term=C_spin_up*~a_spin_up*a_spin_up*~b_spin_up*b_spin_up;
                spin_down_term=C_spin_down*~a_spin_down*a_spin_down*~b_spin_down*b_spin_down;

                *operator_for_output=(*operator_for_output) + tilde_term+spin_up_term+spin_down_term;
			}
			//additional spin-up-down terms
			if (!(a==b && zone_a==zone_b))
			{
				indexes[0]=a;
				indexes[1]=b;
				indexes[2]=b;
				indexes[3]=a;
				flags[0]=zone_a;
				flags[1]=zone_b;
				flags[2]=zone_b;
				flags[3]=zone_a;
				complex C_spin_up=C_coefficient_spin_nn(ZM, SC, indexes, flags, true, alpha);
				complex C_spin_down=C_coefficient_spin_nn(ZM, SC, indexes, flags, false, alpha);
       			
       			operator_create_annihilate a_spin_up(zone_a<0 ? a : SC->number_modes_minus_up  + ZM->number_modes + a,true);
                operator_create_annihilate a_spin_down(zone_a<0 ? a : SC->number_modes_minus_up  + ZM->number_modes + a,false);

                operator_create_annihilate b_spin_up(zone_b<0 ? b : SC->number_modes_minus_up  + ZM->number_modes + b,true);
                operator_create_annihilate b_spin_down(zone_b<0 ? b : SC->number_modes_minus_up  + ZM->number_modes + b,false);

 
                if(fabs(C_spin_up.im)<__IM_LIMIT_ED)
                    C_spin_up.im=0.0;

                if(fabs(C_spin_down.im)<__IM_LIMIT_ED)
                    C_spin_down.im=0.0;

            	general_operator spin_up_term;
            	general_operator spin_down_term;

                spin_up_term=C_spin_up*~a_spin_up*b_spin_up*~b_spin_up*a_spin_up;
                spin_down_term=C_spin_down*~a_spin_down*b_spin_down*~b_spin_down*a_spin_down;

                *operator_for_output=(*operator_for_output) + spin_up_term+spin_down_term;			
			}

		}

		//two fermionic terms
		for(int zone_a=-1;zone_a<2;zone_a+=2)
		for(int a=0;a<(zone_a<0 ? SC->number_modes_minus_up : SC->number_modes_plus_up );a++)
		{
			{
				int indexes2d[2], flags2d[2];
				indexes2d[0]=a;
				indexes2d[1]=a;
				flags2d[0]=0;
				flags2d[1]=0;
				
				complex D_spin_up=D_coefficient_spin_nn(ZM, SC, indexes2d, flags2d, true, alpha);
				complex D_spin_down=D_coefficient_spin_nn(ZM, SC, indexes2d, flags2d, false, alpha);
       			
        		operator_create_annihilate a_spin_up(zone_a<0 ? a : SC->number_modes_minus_up  + ZM->number_modes + a,true);
                operator_create_annihilate a_spin_down(zone_a<0 ? a : SC->number_modes_minus_up  + ZM->number_modes + a,false);


                if(fabs(D_spin_up.im)<__IM_LIMIT_ED)
                    D_spin_up.im=0.0;

                if(fabs(D_spin_down.im)<__IM_LIMIT_ED)
                    D_spin_down.im=0.0;

            	general_operator spin_up_term;
            	general_operator spin_down_term;

                spin_up_term=D_spin_up*~a_spin_up*a_spin_up;
                spin_down_term=D_spin_down*~a_spin_down*a_spin_down;

                *operator_for_output=(*operator_for_output) - spin_up_term - spin_down_term;			
			}

		}
	}
}



void Hamiltonian_Qchi_kinetic(general_operator* operator_for_output, zero_modes* ZM, scattering_states* SC,double alpha)
{

		*operator_for_output=0.0;
		//constant shift: in otder to bring the energy at the same scale as pure charge-charge interaction
	

		//kinetic energy in upper and lower bands
		for(int count_lower_modes=0;count_lower_modes<SC->number_modes_minus_up; count_lower_modes++)
		{
			operator_create_annihilate aE_spin_up(count_lower_modes,true);
			operator_create_annihilate aE_spin_down(count_lower_modes,false);

			double energy=SC->energy_minus_up[count_lower_modes];

			*operator_for_output=(*operator_for_output)+energy*(~aE_spin_up*aE_spin_up+~aE_spin_down*aE_spin_down);
	
		}
		for(int count_upper_modes=0;count_upper_modes<SC->number_modes_plus_up; count_upper_modes++)
		{
			operator_create_annihilate aE_spin_up(SC->number_modes_minus_up+ZM->number_modes+count_upper_modes,true);
			operator_create_annihilate aE_spin_down(SC->number_modes_minus_up+ZM->number_modes+count_upper_modes,false);

			double energy=SC->energy_plus_up[count_upper_modes];
			*operator_for_output=(*operator_for_output)+energy*(~aE_spin_up*aE_spin_up+~aE_spin_down*aE_spin_down);
		}
}

void fast_energy_Qchi_psi(basis_vector_state basis_vector, zero_modes* ZM, scattering_states* SC, linear_combination_C* energy_result)
{

	long int full_dimensionality=ZM->number_modes*ZM->number_modes*5 + ZM->number_modes*2 + (SC->number_modes_minus_up +  SC->number_modes_plus_up)*ZM->number_modes*10 +  (SC->number_modes_minus_up +  SC->number_modes_plus_up)*(SC->number_modes_minus_up +  SC->number_modes_plus_up)*6 +  (SC->number_modes_minus_up +  SC->number_modes_plus_up)*2;
	long int global_count=0;
	
	
	free(energy_result->numerical_factors);
	delete[] energy_result->integrals;

	energy_result->current_dim=full_dimensionality;
	energy_result->numerical_factors=(complex*) calloc(full_dimensionality, sizeof(complex));
	energy_result->integrals=new C_coefficient[full_dimensionality];
	energy_result->const_shift=0.0;


//filling_factors for psi terms begin
//////////////////////////////
if(_ED_upper_lower_band_interaction)
{    
	int indexes[4];
	int flags[4];
	for(int i=0; i<4;i++)
		flags[i]=0;

	
	double* n_factor_up;
	double* n_factor_down;
	n_factor_up=new double[SC->number_modes_minus_up+SC->number_modes_plus_up+ZM->number_modes];
	n_factor_down=new double[SC->number_modes_minus_up+SC->number_modes_plus_up+ZM->number_modes];

	for(int a=0;a<SC->number_modes_minus_up+SC->number_modes_plus_up+ZM->number_modes;a++)
	{	
         n_factor_up[a]=basis_vector.n_part_from_arrays(a,true) ? 1.0 : 0.0; 
         n_factor_down[a]=basis_vector.n_part_from_arrays(a,false) ? 1.0 : 0.0; 
	
	}


		//4-fermionic terms
		for(int a=0;a<ZM->number_modes;a++)
		for(int b=0;b<ZM->number_modes;b++)
		{
			//tilde term and usual spin-up-down terms
			{
				indexes[0]=a;
				indexes[1]=a;
				indexes[2]=b;
				indexes[3]=b;
				C_coefficient C_tilde(flags,indexes, false, 0, false);
				C_coefficient C_spin_up(flags,indexes, false, 1, false);
				C_coefficient C_spin_down(flags,indexes, false, -1, false);
				

       				double n_a_up=n_factor_up[SC->number_modes_minus_up + a];
       				double n_a_down=n_factor_down[SC->number_modes_minus_up + a];
       				double n_b_up=n_factor_up[SC->number_modes_minus_up + b];
       				double n_b_down=n_factor_down[SC->number_modes_minus_up + b];
       
				energy_result->numerical_factors[global_count]=n_a_up*n_b_down;
				energy_result->integrals[global_count]=C_tilde;
				global_count++;

				energy_result->numerical_factors[global_count]=n_a_up*n_b_up;
				energy_result->integrals[global_count]=C_spin_up;
				global_count++;

				energy_result->numerical_factors[global_count]=n_a_down*n_b_down;
				energy_result->integrals[global_count]=C_spin_down;
				global_count++;

				
			}
			//additional spin-up-down terms
			if(a!=b)
			{
				indexes[0]=a;
				indexes[1]=b;
				indexes[2]=b;
				indexes[3]=a;

				C_coefficient C_spin_up(flags,indexes, false, 1, false);
				C_coefficient C_spin_down(flags,indexes, false, -1, false);
				
       				double n_a_up=n_factor_up[SC->number_modes_minus_up + a];
       				double n_a_down=n_factor_down[SC->number_modes_minus_up + a];
       				double n_b_up=n_factor_up[SC->number_modes_minus_up + b];
       				double n_b_down=n_factor_down[SC->number_modes_minus_up + b];

				energy_result->numerical_factors[global_count]=n_a_up*(1.0-n_b_up);
				energy_result->integrals[global_count]=C_spin_up;
				global_count++;

				energy_result->numerical_factors[global_count]=n_a_down*(1.0-n_b_down);
				energy_result->integrals[global_count]=C_spin_down;
				global_count++;

			}

		}


		int indexes2d[2], flags2d[2];
		//two fermionic terms
		for(int a=0;a<ZM->number_modes;a++)
		{
			{
				indexes2d[0]=a;
				indexes2d[1]=a;
				flags2d[0]=0;
				flags2d[1]=0;
				


				C_coefficient D_spin_up(flags2d,indexes2d,  true, 1, false);
				C_coefficient D_spin_down(flags2d,indexes2d, true, -1, false);
				
    				double n_a_up=n_factor_up[SC->number_modes_minus_up + a];
       				double n_a_down=n_factor_down[SC->number_modes_minus_up + a];

				energy_result->numerical_factors[global_count]=-n_a_up;
				energy_result->integrals[global_count]=D_spin_up;
				global_count++;

				energy_result->numerical_factors[global_count]=-n_a_down;
				energy_result->integrals[global_count]=D_spin_down;
				global_count++;

			}

		}


		//cross-terms between zero modes and other bands
		//4-fermionic terms
		for(int a=0;a<ZM->number_modes;a++)
		for(int zone_b=-1;zone_b<2;zone_b+=2)
		for(int b=0;b<(zone_b<0 ? SC->number_modes_minus_up : SC->number_modes_plus_up );b++)
		{
			//tilde term and usual spin-up-down terms
			{
				indexes[0]=a;
				indexes[1]=a;
				indexes[2]=b;
				indexes[3]=b;
				flags[0]=0;
				flags[1]=0;
				flags[2]=zone_b;
				flags[3]=zone_b;
				
				C_coefficient C_tilde(flags,indexes, false, 0, false);
				C_coefficient C_spin_up(flags,indexes, false, 1, false);
				C_coefficient C_spin_down(flags,indexes, false, -1, false);
       			
      				double n_a_up=n_factor_up[SC->number_modes_minus_up + a];
       				double n_a_down=n_factor_down[SC->number_modes_minus_up + a];

       				double n_b_up=n_factor_up[zone_b<0 ? b : SC->number_modes_minus_up  + ZM->number_modes + b];
       				double n_b_down=n_factor_down[zone_b<0 ? b : SC->number_modes_minus_up  + ZM->number_modes + b];
       			
				energy_result->numerical_factors[global_count]=n_a_up*n_b_down;
				energy_result->integrals[global_count]=C_tilde;
				global_count++;

				energy_result->numerical_factors[global_count]=n_a_up*n_b_up;
				energy_result->integrals[global_count]=C_spin_up;
				global_count++;

				energy_result->numerical_factors[global_count]=n_a_down*n_b_down;
				energy_result->integrals[global_count]=C_spin_down;
				global_count++;


			
			}
			//tilde term and usual spin-up-down terms (inverse order of operators)
			{
				indexes[0]=b;
				indexes[1]=b;
				indexes[2]=a;
				indexes[3]=a;
				flags[0]=zone_b;
				flags[1]=zone_b;
				flags[2]=0;
				flags[3]=0;
				
				C_coefficient C_tilde(flags,indexes, false, 0, false);
				C_coefficient C_spin_up(flags,indexes, false, 1, false);
				C_coefficient C_spin_down(flags,indexes, false, -1, false);
       			
       		  		double n_a_up=n_factor_up[SC->number_modes_minus_up + a];
       				double n_a_down=n_factor_down[SC->number_modes_minus_up + a];

       				double n_b_up=n_factor_up[zone_b<0 ? b : SC->number_modes_minus_up  + ZM->number_modes + b];
       				double n_b_down=n_factor_down[zone_b<0 ? b : SC->number_modes_minus_up  + ZM->number_modes + b];
    
				energy_result->numerical_factors[global_count]=n_b_up*n_a_down;
				energy_result->integrals[global_count]=C_tilde;
				global_count++;

				energy_result->numerical_factors[global_count]=n_a_up*n_b_up;
				energy_result->integrals[global_count]=C_spin_up;
				global_count++;

				energy_result->numerical_factors[global_count]=n_a_down*n_b_down;
				energy_result->integrals[global_count]=C_spin_down;
				global_count++;

			}

			//additional spin-up-down terms
			{
				indexes[0]=a;
				indexes[1]=b;
				indexes[2]=b;
				indexes[3]=a;
				flags[0]=0;
				flags[1]=zone_b;
				flags[2]=zone_b;
				flags[3]=0;
				C_coefficient C_spin_up(flags,indexes, false, 1, false);
				C_coefficient C_spin_down(flags,indexes, false, -1, false);
       			

				double n_a_up=n_factor_up[SC->number_modes_minus_up + a];
       				double n_a_down=n_factor_down[SC->number_modes_minus_up + a];

       				double n_b_up=n_factor_up[zone_b<0 ? b : SC->number_modes_minus_up  + ZM->number_modes + b];
       				double n_b_down=n_factor_down[zone_b<0 ? b : SC->number_modes_minus_up  + ZM->number_modes + b];

				energy_result->numerical_factors[global_count]=n_a_up*(1.0-n_b_up);
				energy_result->integrals[global_count]=C_spin_up;
				global_count++;

				energy_result->numerical_factors[global_count]=n_a_down*(1.0-n_b_down);
				energy_result->integrals[global_count]=C_spin_down;
				global_count++;

			}
			//additional spin-up-down terms (inverse order)
			{
				indexes[0]=b;
				indexes[1]=a;
				indexes[2]=a;
				indexes[3]=b;
				flags[0]=zone_b;
				flags[1]=0;
				flags[2]=0;
				flags[3]=zone_b;
				C_coefficient C_spin_up(flags,indexes, false, 1, false);
				C_coefficient C_spin_down(flags,indexes, false, -1, false);
       			
				double n_a_up=n_factor_up[SC->number_modes_minus_up + a];
       				double n_a_down=n_factor_down[SC->number_modes_minus_up + a];

       				double n_b_up=n_factor_up[zone_b<0 ? b : SC->number_modes_minus_up  + ZM->number_modes + b];
       				double n_b_down=n_factor_down[zone_b<0 ? b : SC->number_modes_minus_up  + ZM->number_modes + b];

				energy_result->numerical_factors[global_count]=n_b_up*(1.0-n_a_up);
				energy_result->integrals[global_count]=C_spin_up;
				global_count++;

				energy_result->numerical_factors[global_count]=n_b_down*(1.0-n_a_down);
				energy_result->integrals[global_count]=C_spin_down;
				global_count++;
			}

		}

	delete[] n_factor_up;
	delete[] n_factor_down;
}
else //now for the case of simplified H0 (only charge-charge interaction in zero modes)
{
	int indexes[4];
	int flags[4];
	for(int i=0; i<4;i++)
		flags[i]=0;

	
	double* n_factor_up;
	double* n_factor_down;
	n_factor_up=new double[SC->number_modes_minus_up+SC->number_modes_plus_up+ZM->number_modes];
	n_factor_down=new double[SC->number_modes_minus_up+SC->number_modes_plus_up+ZM->number_modes];

	for(int a=0;a<SC->number_modes_minus_up+SC->number_modes_plus_up+ZM->number_modes;a++)
	{	
         n_factor_up[a]=basis_vector.n_part_from_arrays(a,true) ? 1.0 : 0.0; 
         n_factor_down[a]=basis_vector.n_part_from_arrays(a,false) ? 1.0 : 0.0; 
	
	}
		//charge-charge interaction
		//4-fermionic terms
		for(int a=0;a<ZM->number_modes;a++)
		for(int b=0;b<ZM->number_modes;b++)
		{
			indexes[0]=a;
			indexes[1]=a;
			indexes[2]=b;
			indexes[3]=b;
			for(int i=0; i<4;i++)
				flags[i]=0;
			
			C_coefficient C_tilde(flags,indexes, false, 0, false);
			double n_a_up=n_factor_up[SC->number_modes_minus_up + a];
       		double n_a_down=n_factor_down[SC->number_modes_minus_up + a];
       		double n_b_up=n_factor_up[SC->number_modes_minus_up + b];
       		double n_b_down=n_factor_down[SC->number_modes_minus_up + b];
			
			if(a==b)
			{
				energy_result->numerical_factors[global_count]=0.5*(n_a_up+n_a_down-1.0)*(n_a_up+n_a_down-1.0);
				energy_result->integrals[global_count]=C_tilde;
				global_count++;
			}
			else
			{
				energy_result->numerical_factors[global_count]=0.5*(n_a_up+n_a_down-1.0)*(n_b_up+n_b_down-1.0);
				energy_result->integrals[global_count]=C_tilde;
				global_count++;				
			}
		}

	delete[] n_factor_up;
	delete[] n_factor_down;
}
//filling_factors for psi terms end
//////////////////////////////


//filling factors for chi terms begin
/////////////////////////////
{
	double** n_factor_up;
	n_factor_up=new double* [2];
	n_factor_up[0]=new double[SC->number_modes_minus_up];
	n_factor_up[1]=new double[SC->number_modes_plus_up];
	double** n_factor_down;
	n_factor_down=new double* [2];
	n_factor_down[0]=new double[SC->number_modes_minus_up];
	n_factor_down[1]=new double[SC->number_modes_plus_up];

	for(int zone_a=-1;zone_a<2;zone_a+=2)
	for(int a=0;a<(zone_a<0 ? SC->number_modes_minus_up : SC->number_modes_plus_up );a++)
	{
	     n_factor_up[zone_a<0 ? 0 : 1][a]=basis_vector.n_part_from_arrays(zone_a<0 ? a : SC->number_modes_minus_up  + ZM->number_modes + a, true) ? 1.0 : 0.0;  
         n_factor_down[zone_a<0 ? 0 : 1][a]=basis_vector.n_part_from_arrays(zone_a<0 ? a : SC->number_modes_minus_up  + ZM->number_modes + a, false) ? 1.0 : 0.0; 
	}


	if(_ED_upper_lower_band_interaction)
	{

		int indexes[4];
		int flags[4];
		for(int i=0; i<4;i++)
			flags[i]=0;
		
		//4-fermionic terms
		for(int zone_a=-1;zone_a<2;zone_a+=2)
		for(int a=0;a<(zone_a<0 ? SC->number_modes_minus_up : SC->number_modes_plus_up );a++)
		for(int zone_b=-1;zone_b<2;zone_b+=2)
		for(int b=0;b<(zone_b<0 ? SC->number_modes_minus_up : SC->number_modes_plus_up );b++)
		{
			//tilde term and usual spin-up-down terms
			{
				indexes[0]=a;
				indexes[1]=a;
				indexes[2]=b;
				indexes[3]=b;
				flags[0]=zone_a;
				flags[1]=zone_a;
				flags[2]=zone_b;
				flags[3]=zone_b;
				C_coefficient C_tilde(flags,indexes, false, 0, false);
				C_coefficient C_spin_up(flags,indexes, false, 1, false);
				C_coefficient C_spin_down(flags,indexes, false, -1, false);

				energy_result->numerical_factors[global_count]=n_factor_up[zone_a<0 ? 0 : 1][a]*n_factor_down[zone_b<0 ? 0 : 1][b];
				energy_result->integrals[global_count]=C_tilde;
				global_count++;

				energy_result->numerical_factors[global_count]=n_factor_up[zone_a<0 ? 0 : 1][a]*n_factor_up[zone_b<0 ? 0 : 1][b];
				energy_result->integrals[global_count]=C_spin_up;
				global_count++;

				energy_result->numerical_factors[global_count]=n_factor_down[zone_a<0 ? 0 : 1][a]*n_factor_down[zone_b<0 ? 0 : 1][b];
				energy_result->integrals[global_count]=C_spin_down;
				global_count++;

			}
			//additional spin-up-down terms
			if (!(a==b && zone_a==zone_b))
			{
				indexes[0]=a;
				indexes[1]=b;
				indexes[2]=b;
				indexes[3]=a;
				flags[0]=zone_a;
				flags[1]=zone_b;
				flags[2]=zone_b;
				flags[3]=zone_a;
				C_coefficient C_spin_up(flags,indexes, false, 1, false);
				C_coefficient C_spin_down(flags,indexes, false, -1, false);

				energy_result->numerical_factors[global_count]=n_factor_up[zone_a<0 ? 0 : 1][a]*(1.0-n_factor_up[zone_b<0 ? 0 : 1][b]);
				energy_result->integrals[global_count]=C_spin_up;
				global_count++;

				energy_result->numerical_factors[global_count]=n_factor_down[zone_a<0 ? 0 : 1][a]*(1.0-n_factor_down[zone_b<0 ? 0 : 1][b]);
				energy_result->integrals[global_count]=C_spin_down;
				global_count++;

			}

		}

		//two fermionic terms
		for(int zone_a=-1;zone_a<2;zone_a+=2)
		for(int a=0;a<(zone_a<0 ? SC->number_modes_minus_up : SC->number_modes_plus_up );a++)
		{
			{
				int indexes2d[2], flags2d[2];
				indexes2d[0]=a;
				indexes2d[1]=a;
				flags2d[0]=zone_a;
				flags2d[1]=zone_a;

    				C_coefficient D_spin_up(flags2d,indexes2d,  true, 1, false);
				C_coefficient D_spin_down(flags2d,indexes2d, true, -1, false);


				energy_result->numerical_factors[global_count]=n_factor_up[zone_a<0 ? 0 : 1][a];
				energy_result->integrals[global_count]=D_spin_up;
				global_count++;

				energy_result->numerical_factors[global_count]=n_factor_down[zone_a<0 ? 0 : 1][a];
				energy_result->integrals[global_count]=D_spin_down;
				global_count++;

			}

		}
	}

		//kinetic energy
		for(int count_lower_modes=0;count_lower_modes<SC->number_modes_minus_up; count_lower_modes++)
		{
			double energy=SC->energy_minus_up[count_lower_modes];

			energy_result->const_shift = energy_result->const_shift + energy*(n_factor_up[0][count_lower_modes]+n_factor_down[0][count_lower_modes]);
	
		}
		for(int count_upper_modes=0;count_upper_modes<SC->number_modes_plus_up; count_upper_modes++)
		{
			double energy=SC->energy_plus_up[count_upper_modes];
			energy_result->const_shift = energy_result->const_shift + energy*(n_factor_up[1][count_upper_modes]+n_factor_down[1][count_upper_modes]);
		}



	
	delete[] n_factor_up[0];
	delete[] n_factor_up[1];

	delete[] n_factor_down[0];
	delete[] n_factor_down[1];
	
	delete[] n_factor_down;	
	delete[] n_factor_up;

//filling factors for chi terms end
/////////////////////////////
}

	energy_result->current_dim=global_count;
	energy_result->const_shift = energy_result->const_shift  - psi_interaction_constant  - chi_interaction_constant;

}







void Hamiltonian_psi(general_operator* operator_for_output, zero_modes* ZM, scattering_states* SC,double alpha)
{
		int indexes[4];
		int flags[4];
		for(int i=0; i<4;i++)
			flags[i]=0;
		//flatband terms
		*operator_for_output=0.0;
		//constant shift: in otder to bring the energy at the same scale as pure charge-charge interaction
	
		//4-fermionic terms
		for(indexes[0]=0;indexes[0]<ZM->number_modes;indexes[0]++)
		for(indexes[1]=0;indexes[1]<ZM->number_modes;indexes[1]++)
		for(indexes[2]=0;indexes[2]<ZM->number_modes;indexes[2]++)
		for(indexes[3]=0;indexes[3]<ZM->number_modes;indexes[3]++)
		{
			complex C_tilde=C_coefficient_nn(ZM, SC, indexes, flags, alpha);
			complex C_spin_up=C_coefficient_spin_nn(ZM, SC, indexes, flags, true, alpha);
			complex C_spin_down=C_coefficient_spin_nn(ZM, SC, indexes, flags, false, alpha);
			////ED part
			{

                operator_create_annihilate a1_spin_up(SC->number_modes_minus_up + indexes[0],true);
                operator_create_annihilate a1_spin_down(SC->number_modes_minus_up + indexes[0],false);

                operator_create_annihilate a2_spin_up(SC->number_modes_minus_up + indexes[1],true);
                operator_create_annihilate a2_spin_down(SC->number_modes_minus_up + indexes[1],false);

                operator_create_annihilate a3_spin_up(SC->number_modes_minus_up + indexes[2],true);
                operator_create_annihilate a3_spin_down(SC->number_modes_minus_up + indexes[2],false);


                operator_create_annihilate a4_spin_up(SC->number_modes_minus_up + indexes[3],true);
                operator_create_annihilate a4_spin_down(SC->number_modes_minus_up + indexes[3],false);

                if(fabs(C_tilde.im)<__IM_LIMIT_ED)
                    C_tilde.im=0.0;

                if(fabs(C_spin_up.im)<__IM_LIMIT_ED)
                    C_spin_up.im=0.0;

                if(fabs(C_spin_down.im)<__IM_LIMIT_ED)
                    C_spin_down.im=0.0;

				general_operator tilde_term;
            	general_operator spin_up_term;
            	general_operator spin_down_term;

                tilde_term=C_tilde*~a1_spin_up*a2_spin_up*~a3_spin_down*a4_spin_down;
                spin_up_term=C_spin_up*~a1_spin_up*a2_spin_up*~a3_spin_up*a4_spin_up;
                spin_down_term=C_spin_down*~a1_spin_down*a2_spin_down*~a3_spin_down*a4_spin_down;
                *operator_for_output=(*operator_for_output) + tilde_term+spin_up_term+spin_down_term;

			}
			//////////////////////
		}

		//two fermionic terms
		for(int a=0;a<ZM->number_modes;a++)
		for(int b=0;b<ZM->number_modes;b++)
		{
			{
				int indexes2d[2], flags2d[2];
				indexes2d[0]=a;
				indexes2d[1]=b;
				flags2d[0]=0;
				flags2d[1]=0;
				
				complex D_spin_up=D_coefficient_spin_nn(ZM, SC, indexes2d, flags2d, true, alpha);
				complex D_spin_down=D_coefficient_spin_nn(ZM, SC, indexes2d, flags2d, false, alpha);
       			
       			operator_create_annihilate a_spin_up(SC->number_modes_minus_up + a,true);
                operator_create_annihilate a_spin_down(SC->number_modes_minus_up + a,false);
				
				operator_create_annihilate b_spin_up(SC->number_modes_minus_up + b,true);
                operator_create_annihilate b_spin_down(SC->number_modes_minus_up + b,false);


                if(fabs(D_spin_up.im)<__IM_LIMIT_ED)
                    D_spin_up.im=0.0;

                if(fabs(D_spin_down.im)<__IM_LIMIT_ED)
                    D_spin_down.im=0.0;

            	general_operator spin_up_term;
            	general_operator spin_down_term;

                spin_up_term=D_spin_up*~a_spin_up*b_spin_up;
                spin_down_term=D_spin_down*~a_spin_down*b_spin_down;

                *operator_for_output=(*operator_for_output) - spin_up_term - spin_down_term;			
			}

		}



		//cross-terms between zero modes and other bands
		//4-fermionic terms
		for(int a=0;a<ZM->number_modes;a++)
		for(int a1=0;a1<ZM->number_modes;a1++)
		for(int zone_b=-1;zone_b<2;zone_b+=2)
		for(int b=0;b<(zone_b<0 ? SC->number_modes_minus_up : SC->number_modes_plus_up );b++)
		{
			//tilde term and usual spin-up-down terms
			{
				indexes[0]=a;
				indexes[1]=a1;
				indexes[2]=b;
				indexes[3]=b;
				flags[0]=0;
				flags[1]=0;
				flags[2]=zone_b;
				flags[3]=zone_b;
				
				complex C_tilde=C_coefficient_nn(ZM, SC, indexes, flags, alpha);
				complex C_spin_up=C_coefficient_spin_nn(ZM, SC, indexes, flags, true, alpha);
				complex C_spin_down=C_coefficient_spin_nn(ZM, SC, indexes, flags, false, alpha);
       			
       			operator_create_annihilate a_spin_up(SC->number_modes_minus_up + a,true);
                operator_create_annihilate a_spin_down(SC->number_modes_minus_up + a,false);
                operator_create_annihilate a1_spin_up(SC->number_modes_minus_up + a1,true);
                operator_create_annihilate a1_spin_down(SC->number_modes_minus_up + a1,false);

                operator_create_annihilate b_spin_up(zone_b<0 ? b: SC->number_modes_minus_up  + ZM->number_modes + b,true);
                operator_create_annihilate b_spin_down(zone_b<0 ? b : SC->number_modes_minus_up  + ZM->number_modes + b,false);

                if(fabs(C_tilde.im)<__IM_LIMIT_ED)
                    C_tilde.im=0.0;

                if(fabs(C_spin_up.im)<__IM_LIMIT_ED)
                    C_spin_up.im=0.0;

                if(fabs(C_spin_down.im)<__IM_LIMIT_ED)
                    C_spin_down.im=0.0;

				general_operator tilde_term;
            	general_operator spin_up_term;
            	general_operator spin_down_term;

                tilde_term=C_tilde*~a_spin_up*a1_spin_up*~b_spin_down*b_spin_down;
                spin_up_term=C_spin_up*~a_spin_up*a1_spin_up*~b_spin_up*b_spin_up;
                spin_down_term=C_spin_down*~a_spin_down*a1_spin_down*~b_spin_down*b_spin_down;

                *operator_for_output=(*operator_for_output) + tilde_term+spin_up_term+spin_down_term;
			}
			//tilde term and usual spin-up-down terms (inverse order of operators)
			{
				indexes[0]=b;
				indexes[1]=b;
				indexes[2]=a;
				indexes[3]=a1;
				flags[0]=zone_b;
				flags[1]=zone_b;
				flags[2]=0;
				flags[3]=0;
				
				complex C_tilde=C_coefficient_nn(ZM, SC, indexes, flags, alpha);
				complex C_spin_up=C_coefficient_spin_nn(ZM, SC, indexes, flags, true, alpha);
				complex C_spin_down=C_coefficient_spin_nn(ZM, SC, indexes, flags, false, alpha);
       			
       			operator_create_annihilate a_spin_up(SC->number_modes_minus_up + a,true);
                operator_create_annihilate a_spin_down(SC->number_modes_minus_up + a,false);
                operator_create_annihilate a1_spin_up(SC->number_modes_minus_up + a1,true);
                operator_create_annihilate a1_spin_down(SC->number_modes_minus_up + a1,false);

                operator_create_annihilate b_spin_up(zone_b<0 ? b : SC->number_modes_minus_up  + ZM->number_modes + b,true);
                operator_create_annihilate b_spin_down(zone_b<0 ? b : SC->number_modes_minus_up  + ZM->number_modes + b,false);

                if(fabs(C_tilde.im)<__IM_LIMIT_ED)
                    C_tilde.im=0.0;

                if(fabs(C_spin_up.im)<__IM_LIMIT_ED)
                    C_spin_up.im=0.0;

                if(fabs(C_spin_down.im)<__IM_LIMIT_ED)
                    C_spin_down.im=0.0;

				general_operator tilde_term;
            	general_operator spin_up_term;
            	general_operator spin_down_term;

                tilde_term=C_tilde*~b_spin_up*b_spin_up*~a_spin_down*a1_spin_down;
                spin_up_term=C_spin_up*~b_spin_up*b_spin_up*~a_spin_up*a1_spin_up;
                spin_down_term=C_spin_down*~b_spin_down*b_spin_down*~a_spin_down*a1_spin_down;

                *operator_for_output=(*operator_for_output) + tilde_term+spin_up_term+spin_down_term;
			}
			//additional spin-up-down terms
			{
				indexes[0]=a;
				indexes[1]=b;
				indexes[2]=b;
				indexes[3]=a1;
				flags[0]=0;
				flags[1]=zone_b;
				flags[2]=zone_b;
				flags[3]=0;
				complex C_spin_up=C_coefficient_spin_nn(ZM, SC, indexes, flags, true, alpha);
				complex C_spin_down=C_coefficient_spin_nn(ZM, SC, indexes, flags, false, alpha);
       			
          		operator_create_annihilate a_spin_up(SC->number_modes_minus_up + a,true);
                operator_create_annihilate a_spin_down(SC->number_modes_minus_up + a,false);
                operator_create_annihilate a1_spin_up(SC->number_modes_minus_up + a1,true);
                operator_create_annihilate a1_spin_down(SC->number_modes_minus_up + a1,false);

                operator_create_annihilate b_spin_up(zone_b<0 ? b : SC->number_modes_minus_up  + ZM->number_modes + b,true);
                operator_create_annihilate b_spin_down(zone_b<0 ? b : SC->number_modes_minus_up  + ZM->number_modes + b,false);

                if(fabs(C_spin_up.im)<__IM_LIMIT_ED)
                    C_spin_up.im=0.0;

                if(fabs(C_spin_down.im)<__IM_LIMIT_ED)
                    C_spin_down.im=0.0;

            	general_operator spin_up_term;
            	general_operator spin_down_term;

                spin_up_term=C_spin_up*~a_spin_up*b_spin_up*~b_spin_up*a1_spin_up;
                spin_down_term=C_spin_down*~a_spin_down*b_spin_down*~b_spin_down*a1_spin_down;

                *operator_for_output=(*operator_for_output) + spin_up_term+spin_down_term;			
			}
			//additional spin-up-down terms (inverse order)
			{
				indexes[0]=b;
				indexes[1]=a;
				indexes[2]=a1;
				indexes[3]=b;
				flags[0]=zone_b;
				flags[1]=0;
				flags[2]=0;
				flags[3]=zone_b;
				complex C_spin_up=C_coefficient_spin_nn(ZM, SC, indexes, flags, true, alpha);
				complex C_spin_down=C_coefficient_spin_nn(ZM, SC, indexes, flags, false, alpha);
       			
      			operator_create_annihilate a_spin_up(SC->number_modes_minus_up + a,true);
                operator_create_annihilate a_spin_down(SC->number_modes_minus_up + a,false);
                operator_create_annihilate a1_spin_up(SC->number_modes_minus_up + a1,true);
                operator_create_annihilate a1_spin_down(SC->number_modes_minus_up + a1,false);

                operator_create_annihilate b_spin_up(zone_b<0 ? b : SC->number_modes_minus_up  + ZM->number_modes + b,true);
                operator_create_annihilate b_spin_down(zone_b<0 ? b : SC->number_modes_minus_up  + ZM->number_modes + b,false);

                if(fabs(C_spin_up.im)<__IM_LIMIT_ED)
                    C_spin_up.im=0.0;

                if(fabs(C_spin_down.im)<__IM_LIMIT_ED)
                    C_spin_down.im=0.0;

            	general_operator spin_up_term;
            	general_operator spin_down_term;

                spin_up_term=C_spin_up*~b_spin_up*a_spin_up*~a1_spin_up*b_spin_up;
                spin_down_term=C_spin_down*~b_spin_down*a_spin_down*~a1_spin_down*b_spin_down;

                *operator_for_output=(*operator_for_output) + spin_up_term+spin_down_term;			
			}

		}

	*operator_for_output=(*operator_for_output);

}



void FullSpin_flatband(general_operator* operator_for_output, zero_modes* ZM, scattering_states* SC)
{
		general_operator Sx_all, Sy_all, Sz_all;
		for(int count_zero_mode=0;count_zero_mode<ZM->number_modes;count_zero_mode++)
		{
			operator_create_annihilate aR_spin_up(SC->number_modes_minus_up + count_zero_mode,true);
			operator_create_annihilate aR_spin_down(SC->number_modes_minus_up + count_zero_mode,false);
			
			general_operator Sz_R, Sx_R, Sy_R;
			complex im1(0.0,1.0);
			Sz_R= ~aR_spin_up * aR_spin_up - ~aR_spin_down * aR_spin_down;
			Sx_R= ~aR_spin_up * aR_spin_down + ~aR_spin_down * aR_spin_up;
			Sy_R= im1 * ~aR_spin_up * aR_spin_down - im1* ~aR_spin_down * aR_spin_up;
			    
			if(count_zero_mode==0)
			{
				Sz_all=Sz_R;
				Sx_all=Sx_R;
				Sy_all=Sy_R;
			}
			else
			{
				Sz_all=Sz_all+Sz_R;
				Sx_all=Sx_all+Sx_R;
				Sy_all=Sy_all+Sy_R;
			}
		}

		*operator_for_output= 0.25*(Sx_all * Sx_all +  Sy_all * Sy_all +  Sz_all * Sz_all);
}

void DoubleOcc_flatband(general_operator* operator_for_output, zero_modes* ZM, scattering_states* SC)
{
		general_operator D_Occ;
		for(int count_zero_mode=0;count_zero_mode<ZM->number_modes;count_zero_mode++)
		{
			operator_create_annihilate aR_spin_up(SC->number_modes_minus_up + count_zero_mode,true);
			operator_create_annihilate aR_spin_down(SC->number_modes_minus_up + count_zero_mode,false);
			
			general_operator D_Occ_current;
			D_Occ_current= ~aR_spin_up * aR_spin_up * ~aR_spin_down * aR_spin_down;
			    
			if(count_zero_mode==0)
			{
				D_Occ=D_Occ_current;
			}
			else
			{
				D_Occ=D_Occ+D_Occ_current;
			}
		}

		*operator_for_output= D_Occ;
}

void DoubleOcc_micro(int index_inside_ham_spin_up, general_operator* operator_for_output, zero_modes* ZM, scattering_states* SC)
{
	general_operator a_micro_up=0.0, a_micro_down=0.0;
	for(int count_zero_mode=0;count_zero_mode<ZM->number_modes;count_zero_mode++)
	{
		operator_create_annihilate aR_spin_up(SC->number_modes_minus_up + count_zero_mode,true);
		operator_create_annihilate aR_spin_down(SC->number_modes_minus_up + count_zero_mode,false);

		complex coefficient_up=0.0, coefficient_down=0.0;
		coefficient_up=ZM->WF0_spin_up[count_zero_mode]->WFvalues[ZM->Plat->index_spin_orbital(index_inside_ham_spin_up)];
		coefficient_down=ZM->WF0_spin_down[count_zero_mode]->WFvalues[ZM->Plat->index_spin_orbital(index_inside_ham_spin_up)+ZM->Plat->total_number_orbitals];
		a_micro_up=a_micro_up+(~coefficient_up)*aR_spin_up;
		a_micro_down=a_micro_down+(~coefficient_down)*aR_spin_down;
	}
	
	for(int count_sc_minus=0;count_sc_minus<SC->number_modes_minus_up;count_sc_minus++)
	{
		operator_create_annihilate aR_spin_up(count_sc_minus,true);
		complex coefficient_up=0.0;
		coefficient_up=SC->WFS_minus_up[count_sc_minus].WFvalues[SC->Plat->index_spin_orbital(index_inside_ham_spin_up)];
		a_micro_up=a_micro_up+(~coefficient_up)*aR_spin_up;
	}
	for(int count_sc_minus=0;count_sc_minus<SC->number_modes_minus_down;count_sc_minus++)
	{
		operator_create_annihilate aR_spin_down(count_sc_minus,false);
		complex coefficient_down=0.0;
		coefficient_down=SC->WFS_minus_down[count_sc_minus].WFvalues[SC->Plat->index_spin_orbital(index_inside_ham_spin_up)+ZM->Plat->total_number_orbitals];
		a_micro_down=a_micro_down+(~coefficient_down)*aR_spin_down;
	}

	for(int count_sc_plus=0;count_sc_plus<SC->number_modes_plus_up;count_sc_plus++)
	{
		operator_create_annihilate aR_spin_up(SC->number_modes_minus_up + ZM->number_modes  +count_sc_plus,true);
		complex coefficient_up=0.0;
		coefficient_up=SC->WFS_plus_up[count_sc_plus].WFvalues[SC->Plat->index_spin_orbital(index_inside_ham_spin_up)];
		a_micro_up=a_micro_up+(~coefficient_up)*aR_spin_up;
	}
	for(int count_sc_plus=0;count_sc_plus<SC->number_modes_plus_down;count_sc_plus++)
	{
		operator_create_annihilate aR_spin_down(SC->number_modes_minus_up + ZM->number_modes  +count_sc_plus,false);
		complex coefficient_down=0.0;
		coefficient_down=SC->WFS_plus_down[count_sc_plus].WFvalues[SC->Plat->index_spin_orbital(index_inside_ham_spin_up)+ZM->Plat->total_number_orbitals];
		a_micro_down=a_micro_down+(~coefficient_down)*aR_spin_down;
	}

    *operator_for_output= ~a_micro_up * a_micro_up * ~a_micro_down * a_micro_down;
    FILE* test_output=fopen_my("operator_test.txt", "w");
    a_micro_up.print_operator(test_output);
    fprintf(test_output, "\n");
    a_micro_down.print_operator(test_output);
    fprintf(test_output, "\n");
   

    fclose(test_output);
}

void FullCharge_flatband(general_operator* operator_for_output, zero_modes* ZM, scattering_states* SC)
{
		general_operator Q_all;
		for(int count_zero_mode=0;count_zero_mode<ZM->number_modes;count_zero_mode++)
		{
			operator_create_annihilate aR_spin_up(SC->number_modes_minus_up + count_zero_mode,true);
			operator_create_annihilate aR_spin_down(SC->number_modes_minus_up + count_zero_mode,false);
			
			general_operator q_R;
			q_R= ~aR_spin_up * aR_spin_up + ~aR_spin_down * aR_spin_down-1;

			if(count_zero_mode==0)
			{
				Q_all=q_R;
			}
			else
			{
				Q_all=Q_all+q_R;
			}
		}

		*operator_for_output= Q_all * Q_all;
}

void SublatCharge_flatband(general_operator* operator_for_output, zero_modes* ZM, scattering_states* SC)
{
		general_operator Q_all;
		for(int count_zero_mode=0;count_zero_mode<ZM->number_modes;count_zero_mode++)
		{
			operator_create_annihilate aR_spin_up(SC->number_modes_minus_up + count_zero_mode,true);
			operator_create_annihilate aR_spin_down(SC->number_modes_minus_up + count_zero_mode,false);
			
			general_operator q_R;
			q_R= ~aR_spin_up * aR_spin_up + ~aR_spin_down * aR_spin_down-1;

			if(count_zero_mode==0)
			{
				Q_all=q_R;
			}
			else if(count_zero_mode%2==0)
			{
				Q_all=Q_all+q_R;
			}
		}

		*operator_for_output= Q_all * Q_all;
}



