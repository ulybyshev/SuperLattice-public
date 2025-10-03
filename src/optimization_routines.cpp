#include "constants.h"
#include "input_output.h"
#include "zero_modes.h"
#include "scattering_states.h"

#include "optimization_routines.h"

double delta_for_derivative=0.001; 
double max_step_optimization=0.05;
int optimization_potentials_max_iterations=1000;

void restore_hoppings(general_lattice* S_base, general_lattice* S_changed)
{
	for(int orbital_count=0;orbital_count<2*S_base->total_number_orbitals;orbital_count++)
	{
	    for(int hopping_count=0;hopping_count<S_base->array_of_spin_orbitals[orbital_count].number_nonzero_hoppings;hopping_count++)
	    {
		S_changed->array_of_spin_orbitals[orbital_count].hoppings[hopping_count]=S_base->array_of_spin_orbitals[orbital_count].hoppings[hopping_count];
	    }
	
	}
}



int  set_new_hopping(general_lattice* S_changed, int orbital_index, int hopping_index, complex new_hopping)
//returns 1 if current indexes correspond to sink (no changes are done in this case), 
{
    int sink_index=S_changed->array_of_spin_orbitals[orbital_index].array_indexes_nonzero_hoppings[hopping_index];
    int source_index=S_changed->array_of_spin_orbitals[orbital_index].index_inside_lattice;

    int source_sublattice=S_changed->array_of_spin_orbitals[orbital_index].index_inside_cell;
    int sink_sublattice=S_changed->array_of_spin_orbitals[sink_index].index_inside_cell;

    if(!S_changed->array_of_spin_orbitals[orbital_index].source_sink_hoppings[hopping_index])
	return -1;
    
    //source->sink for spin up
    S_changed->array_of_spin_orbitals[orbital_index].hoppings[hopping_index]=new_hopping;

    //source->sink for spin down
    if(source_sublattice!=sink_sublattice)
	S_changed->array_of_spin_orbitals[orbital_index+S_changed->total_number_orbitals].hoppings[hopping_index]=new_hopping; //hoppings between sublattices are the same for spin and spin down
    else
	S_changed->array_of_spin_orbitals[orbital_index+S_changed->total_number_orbitals].hoppings[hopping_index]=-new_hopping; //hoppings on the same sublattice have differnet sigh for spin up and spin down

    
    for(int hopping_count=0;hopping_count<S_changed->array_of_spin_orbitals[sink_index].number_nonzero_hoppings;hopping_count++)
    {
        int new_source_index=S_changed->array_of_spin_orbitals[sink_index].array_indexes_nonzero_hoppings[hopping_count];
	if(new_source_index==source_index  &&  !S_changed->array_of_spin_orbitals[sink_index].source_sink_hoppings[hopping_count])
	{
	    //sink->source  for spin up
	    S_changed->array_of_spin_orbitals[sink_index].hoppings[hopping_count]=~new_hopping;
	    //sink->source for spin down
	    if(source_sublattice!=sink_sublattice)
		S_changed->array_of_spin_orbitals[sink_index+S_changed->total_number_orbitals].hoppings[hopping_count]=~new_hopping; //hoppings between sublattices are the same for spin and spin down
	    else
		S_changed->array_of_spin_orbitals[sink_index+S_changed->total_number_orbitals].hoppings[hopping_count]=~(-new_hopping); //hoppings on the same sublattice have differnet sigh for spin up and spin down
	}
    }
    return 1;
}


int update_hoppings(bool flag_min_max, general_lattice* S_base, general_lattice* S_derivatives)
{

	double max_derivative=0.0;
	for(int orbital_count=0;orbital_count<S_base->total_number_orbitals;orbital_count++)
	{
	    for(int hopping_count=0;hopping_count<S_base->array_of_spin_orbitals[orbital_count].number_nonzero_hoppings;hopping_count++)
	    {
		double derivative_current=S_derivatives->array_of_spin_orbitals[orbital_count].hoppings[hopping_count].re;
		if(fabs(derivative_current)>max_derivative)
		    max_derivative=fabs(derivative_current);
	    }
	
	}

	double delta_for_optimization=max_step_optimization/max_derivative;

	for(int orbital_count=0;orbital_count<S_base->total_number_orbitals;orbital_count++)
	{
	    for(int hopping_count=0;hopping_count<S_base->array_of_spin_orbitals[orbital_count].number_nonzero_hoppings;hopping_count++)
	    {
		complex old_hopping=S_base->array_of_spin_orbitals[orbital_count].hoppings[hopping_count];
		complex new_hopping=old_hopping;
		complex derivative=S_derivatives->array_of_spin_orbitals[orbital_count].hoppings[hopping_count];
		if(flag_min_max)
		    derivative=-derivative;
		
		if(!S_base->array_of_spin_orbitals[orbital_count].source_sink_hoppings[hopping_count])
		    continue;
		    
		new_hopping=old_hopping+delta_for_optimization*derivative;

		if(set_new_hopping(S_base, orbital_count, hopping_count, new_hopping)<0)
		{
		    return -1;
		}		
	    }
	
	}
	return 1;
}



void  clean_hoppings(general_lattice* S_derivatives)
{
    	for(int orbital_count=0;orbital_count<2*S_derivatives->total_number_orbitals;orbital_count++)
	{
	    for(int hopping_count=0;hopping_count<S_derivatives->array_of_spin_orbitals[orbital_count].number_nonzero_hoppings;hopping_count++)
	    {
		S_derivatives->array_of_spin_orbitals[orbital_count].hoppings[hopping_count]=0.0;
	    }
	
	}
}


void  clean_imaginary_hoppings(general_lattice* S_derivatives)
{
    	for(int orbital_count=0;orbital_count<2*S_derivatives->total_number_orbitals;orbital_count++)
	{
	    for(int hopping_count=0;hopping_count<S_derivatives->array_of_spin_orbitals[orbital_count].number_nonzero_hoppings;hopping_count++)
	    {
	    	S_derivatives->array_of_spin_orbitals[orbital_count].hoppings[hopping_count].im=0.0;
	    }
	
	}
}

double  compute_derivatives(general_lattice* S_base,general_lattice* S_changed,general_lattice* S_derivatives,complex (*observable) (general_lattice*, double), double parameter)
{
	static int count_computation=0;
	char name_general_log[1024];
	sprintf(name_general_log, "Optimization_derivatives_log%d.txt", count_computation);
	FILE* general_log=fopen_my(name_general_log, "w");
    	clean_hoppings(S_derivatives);
    	restore_hoppings(S_base,S_changed);
    	

	complex initialB=(*observable)(S_base, parameter);
	fprintf(general_log, "Initial obervable=%.15le+ I %.15le\n", initialB.re, initialB.im);fflush(general_log);
	fprintf(general_log, "orbital_index hopping_index source_sublat  sink_sublat derivative.re derivative.im\n");fflush(general_log);
	
	//computation of derivatives
	for(int orbital_count=0;orbital_count<S_base->total_number_orbitals;orbital_count++)
	{

	    for(int hopping_count=0;hopping_count<S_base->array_of_spin_orbitals[orbital_count].number_nonzero_hoppings;hopping_count++)
	    {
		if(!S_base->array_of_spin_orbitals[orbital_count].source_sink_hoppings[hopping_count])
		    continue;

		complex initial_hopping=S_base->array_of_spin_orbitals[orbital_count].hoppings[hopping_count];
		int sink_index=S_base->array_of_spin_orbitals[orbital_count].array_indexes_nonzero_hoppings[hopping_count];
		int source_sublattice=S_base->array_of_spin_orbitals[orbital_count].index_inside_cell;
		int sink_sublattice=S_base->array_of_spin_orbitals[sink_index].index_inside_cell;
		
		complex new_hopping=initial_hopping;

		if(source_sublattice!=sink_sublattice)
		{
		    ///real part of the derivative
		    new_hopping=initial_hopping+delta_for_derivative;
		    if(set_new_hopping(S_changed, orbital_count, hopping_count, new_hopping)<0)
		    {
			S_derivatives->array_of_spin_orbitals[orbital_count].hoppings[hopping_count]=0.0;
			fprintf(general_log, "Error 1\n");fflush(general_log);
			continue;
		    }
		    complex newB=(*observable)(S_changed, parameter);
		    if(set_new_hopping(S_changed, orbital_count, hopping_count, initial_hopping)<0)
		    {
			S_derivatives->array_of_spin_orbitals[orbital_count].hoppings[hopping_count]=0.0;
			fprintf(general_log, "Error 2\n");fflush(general_log);
			continue;
		    }
		    S_derivatives->array_of_spin_orbitals[orbital_count].hoppings[hopping_count]=(newB.re-initialB.re)/delta_for_derivative;

		    //imaginary part of the derivative
		    if(_flag_optimize_im_hoppings)
		    {
			new_hopping=initial_hopping+delta_for_derivative*complex(0.0,1.0);
			if(set_new_hopping(S_changed, orbital_count, hopping_count, new_hopping)<0)
			{
			    S_derivatives->array_of_spin_orbitals[orbital_count].hoppings[hopping_count]=0.0;
			    fprintf(general_log, "Error 3\n");fflush(general_log);
			    continue;
			}
			complex newB=(*observable)(S_changed, parameter);
			if(set_new_hopping(S_changed, orbital_count, hopping_count, initial_hopping)<0)
			{
			    S_derivatives->array_of_spin_orbitals[orbital_count].hoppings[hopping_count]=0.0;
			    fprintf(general_log, "Error 4\n");fflush(general_log);
			    continue;
			}
			S_derivatives->array_of_spin_orbitals[orbital_count].hoppings[hopping_count]=S_derivatives->array_of_spin_orbitals[orbital_count].hoppings[hopping_count]+complex(0.0, (newB.re-initialB.re)/delta_for_derivative);
		    }
		    fprintf(general_log, "%d %d %d %d \t %.15le\t %.15le\n", orbital_count, hopping_count, source_sublattice, sink_sublattice, S_derivatives->array_of_spin_orbitals[orbital_count].hoppings[hopping_count].re,  S_derivatives->array_of_spin_orbitals[orbital_count].hoppings[hopping_count].im  );fflush(general_log);
		}
		else
		{
		    new_hopping=initial_hopping+delta_for_derivative*complex(0.0,1.0);
		    if(set_new_hopping(S_changed, orbital_count, hopping_count, new_hopping)<0)
		    {
			S_derivatives->array_of_spin_orbitals[orbital_count].hoppings[hopping_count]=0.0;
			fprintf(general_log, "Error 1\n");fflush(general_log);
			continue;
		    }
		    complex newB=(*observable)(S_changed, parameter);
		    if(set_new_hopping(S_changed, orbital_count, hopping_count, initial_hopping)<0)
		    {
			S_derivatives->array_of_spin_orbitals[orbital_count].hoppings[hopping_count]=0.0;
			fprintf(general_log, "Error 2\n");fflush(general_log);
			continue;
		    }
		    S_derivatives->array_of_spin_orbitals[orbital_count].hoppings[hopping_count]=complex(0.0,(newB.re-initialB.re)/delta_for_derivative);
		    fprintf(general_log, "%d %d %d %d \t %.15le\t %.15le\n", orbital_count, hopping_count, source_sublattice, sink_sublattice, S_derivatives->array_of_spin_orbitals[orbital_count].hoppings[hopping_count].re,  S_derivatives->array_of_spin_orbitals[orbital_count].hoppings[hopping_count].im  );fflush(general_log);
		}
	    }
	
	}
	//output of all deerivatives as hoppings
	char name_out_spin_up[1024];
	sprintf(name_out_spin_up, "derivatives_spin_up%d.txt", count_computation);
	FILE* file_out_spin_up=fopen_my(name_out_spin_up, "w");
	char name_out_spin_down[1024];
	sprintf(name_out_spin_down, "derivatives_spin_down%d.txt", count_computation);
	FILE* file_out_spin_down=fopen_my(name_out_spin_down, "w");
	char name_out_spin_up_down[1024];
	sprintf(name_out_spin_up_down, "derivatives_spin_up_down%d.txt", count_computation);
	FILE* file_out_spin_up_down=fopen_my(name_out_spin_up_down, "w");
	char name_out_spin_down_up[1024];
	sprintf(name_out_spin_down_up, "derivatives_spin_down_up%d.txt", count_computation);
	FILE* file_out_spin_down_up=fopen_my(name_out_spin_down_up, "w");
	S_derivatives->print_hoppings(file_out_spin_up,   file_out_spin_down,   file_out_spin_up_down,    file_out_spin_down_up );
	fclose(file_out_spin_up);
	fclose(file_out_spin_down);
	fclose(file_out_spin_down_up);
	fclose(file_out_spin_up_down);

	fclose(general_log);
	count_computation++;
	return initialB.re;
}

void alpha_profile_output(FILE* general_log, general_lattice* S1)
{
    if(S1->number_vacancies>1 || S1->number_adatoms>1)
    {
		bool flag_adatom_vacancy;
		if(S1->number_vacancies>1)
	    	flag_adatom_vacancy=false;
		else 
	    	flag_adatom_vacancy=true;
	
		int index_mode_for_study1=0;	
		int index_mode_for_study2=1;	
		int index_mode_for_study3=2;
	
		scattering_states S1_scattering_modes(S1);
		S1_scattering_modes.compute_scattering_states(2*(flag_adatom_vacancy?S1->number_adatoms:S1->number_vacancies));
		S1_scattering_modes.scattering_states_output(0.0, _energy_limit_max);
	
		zero_modes  S1_zero_modes(S1, flag_adatom_vacancy);
		S1_zero_modes.compute_all_zero_modes();
		S1_zero_modes.zero_modes_output();
	
		fprintf(general_log, "\n\n\nResults Alpha\n#alpha  Re B1\t Im B1\t Re B2 \t Im B2\t Re B3\t Im B3\t\t\t  Re F1\t Im F1\t Re F2 \t Im F2\t Re F3\t Im F3\t\t\t  tilde C_iiii\t tilde_C_iijj\t C_spinup_iijj \t C_spindown_iijj \t tilde C_ijji \t C_spinup_ijji\t C_spindown_ijji\t tilde C_iiij\t C_spinup_iiij \t C_spindown_iiij\t tilde C_jjji\t C_spinup_jjji \t C_spindown_jjji\t tilde C_ijkk\t C_spinup_ijkk \t C_spindown_ijkk\t tilde C_ikkj\t C_spinup_ikkj \t C_spindown_ikkj\t  charge onsite\t charge nn\t effective charge onsite \t effective spin frustrated \t eff. spin XX-YY non-frustr. \t eff. spin ZZ non-frustr.\t B1+B2+B3+F1+F2+F3 \t max eff. hopping in F1 diagram\n");

		for(double alpha=_alpha_limit_min; alpha<_alpha_limit_max+0.5*(_alpha_limit_max-_alpha_limit_min)/(double)_number_points_alpha; alpha+=(_alpha_limit_max-_alpha_limit_min)/(double)_number_points_alpha)
		{
	    	complex B1=0.0;//B1_interaction_alpha(&S1_zero_modes, &S1_scattering_modes, index_mode_for_study1, index_mode_for_study2, alpha);
			complex B2=0.0;//B2_interaction_alpha(&S1_zero_modes, &S1_scattering_modes, index_mode_for_study1, index_mode_for_study2, alpha);
			complex B3=0.0;//B3_interaction_alpha(&S1_zero_modes, &S1_scattering_modes, index_mode_for_study1, index_mode_for_study2, alpha);

			double max_element=0.0;
			complex F1=0.0;//F1_interaction_alpha(&S1_zero_modes, &S1_scattering_modes, index_mode_for_study1, index_mode_for_study2, alpha, &max_element);
			complex F2=0.0;//F2_interaction_alpha(&S1_zero_modes, &S1_scattering_modes, index_mode_for_study1, index_mode_for_study2, alpha);
			complex F3=0.0;//F3_interaction_alpha(&S1_zero_modes, &S1_scattering_modes, index_mode_for_study1, index_mode_for_study2, alpha);

		

	    	fprintf(general_log, "%.7le\t %.7le\t%.7le\t %.7le\t%.7le\t %.7le\t%.7le\t\t\t %.7le\t%.7le\t %.7le\t%.7le\t %.7le\t%.7le\t\t\t",
	     		alpha, B1.re, B1.im, B2.re, B2.im, B3.re, B3.im,  F1.re, F1.im, F2.re, F2.im, F3.re, F3.im);
	    	fflush(general_log);
	    	complex* results=new complex[N_flat_band_terms];
			if(S1->number_vacancies>2 || S1->number_adatoms>2)
			{	
	    		flat_band_terms(&S1_zero_modes, &S1_scattering_modes, index_mode_for_study1,index_mode_for_study2,index_mode_for_study3, alpha, results);
	    	}
	    	else
			{	
	    		flat_band_terms(&S1_zero_modes, &S1_scattering_modes, 0,1,1, alpha, results);
	    	}

	    	for(int res_count=0; res_count<N_flat_band_terms; res_count++)
	    	{
	    		fprintf(general_log, "%.7le %.7le\t", results[res_count].re, results[res_count].im);
	    	}
	    	double addition_for_ex_diag=B1.re + B2.re + B3.re + F1.re + F2.re + F3.re;
	    	fprintf(general_log, "\t\t\t  %.15le \t\t\t  %.15le\n", addition_for_ex_diag, max_element);fflush(general_log);
			delete[] results;
		}	
    }
}



void all_C_flatband_output(general_lattice* S1, double alpha, FILE* file_out)
//output of all C coefficients for all possible spin combinations and zero modes combinations in a file
{
    if(S1->number_vacancies>1 || S1->number_adatoms>1)
    {
		bool flag_adatom_vacancy;
		if(S1->number_vacancies>1)
	    	flag_adatom_vacancy=false;
		else 
	    	flag_adatom_vacancy=true;
	

		//fprintf(file_out, "#START\n");fflush(file_out);
		scattering_states S1_scattering_modes(S1);
		S1_scattering_modes.compute_scattering_states(2*(flag_adatom_vacancy?S1->number_adatoms:S1->number_vacancies));

		//fprintf(file_out, "#Scattering states are ready\n");fflush(file_out);
		zero_modes  S1_zero_modes(S1, flag_adatom_vacancy);
		S1_zero_modes.compute_all_zero_modes();

		int indexes[4];
		int flags[4];
		for(int i=0; i<4;i++)
			flags[i]=0;
 
		//fermionic bilinears
		//fprintf(file_out, "#N1 N2 C_tilde_re\tC_tilde_im\tC_spin_up_re\tC_spin_up_im\tC_spin_down_re\tC_spin_down_im\n");fflush(file_out);	
		//diagonal
		fprintf(file_out, "%d\n", S1_zero_modes.number_modes*S1_zero_modes.number_modes);fflush(file_out);

///////////////////////////
		//two fermionic terms
		for(int a=0;a<S1_zero_modes.number_modes;a++)
		for(int a1=0;a1<S1_zero_modes.number_modes;a1++)
		{
			complex C_tilde_all=0.0;//for spin up spin down
			complex C_spin_up_all=0.0;//for spin up spin up
			complex C_spin_down_all=0.0;//for spin down spin down
			fprintf(file_out, "%d %d ", a,a1);

			{//usual D terms
				int indexes2d[2], flags2d[2];
				indexes2d[0]=a;
				indexes2d[1]=a1;
				flags2d[0]=0;
				flags2d[1]=0;
				
				complex D_spin_up=D_coefficient_spin_nn(&S1_zero_modes, &S1_scattering_modes, indexes2d, flags2d, true, alpha);
				complex D_spin_down=D_coefficient_spin_nn(&S1_zero_modes, &S1_scattering_modes, indexes2d, flags2d, false, alpha);
       		
                C_spin_up_all=- D_spin_up;
                C_spin_down_all= - D_spin_down;			
			}

			for(int zone_b=-1;zone_b<2;zone_b+=2)
			for(int b=0;b<(zone_b<0 ? S1_scattering_modes.number_modes_minus_up : S1_scattering_modes.number_modes_plus_up );b++)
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
				
				complex C_tilde=C_coefficient_nn(&S1_zero_modes, &S1_scattering_modes, indexes, flags, alpha);
				complex C_spin_up=C_coefficient_spin_nn(&S1_zero_modes, &S1_scattering_modes, indexes, flags, true, alpha);
				complex C_spin_down=C_coefficient_spin_nn(&S1_zero_modes, &S1_scattering_modes, indexes, flags, false, alpha);
       		
                if(zone_b<0)
                {
                	C_spin_up_all=C_spin_up_all+C_tilde+C_spin_up;
                	C_spin_down_all=C_spin_down_all+C_spin_down;
                }

                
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
				
				complex C_tilde=C_coefficient_nn(&S1_zero_modes, &S1_scattering_modes, indexes, flags, alpha);
				complex C_spin_up=C_coefficient_spin_nn(&S1_zero_modes, &S1_scattering_modes, indexes, flags, true, alpha);
				complex C_spin_down=C_coefficient_spin_nn(&S1_zero_modes, &S1_scattering_modes, indexes, flags, false, alpha);
      
               if(zone_b<0)
                {
                	C_spin_up_all=C_spin_up_all+C_spin_up;
                	C_spin_down_all=C_spin_down_all+C_tilde+C_spin_down;
                }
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
				complex C_spin_up=C_coefficient_spin_nn(&S1_zero_modes, &S1_scattering_modes, indexes, flags, true, alpha);
				complex C_spin_down=C_coefficient_spin_nn(&S1_zero_modes, &S1_scattering_modes, indexes, flags, false, alpha);
   
                if(zone_b>0)
                {
                	C_spin_up_all=C_spin_up_all+C_spin_up;
                	C_spin_down_all=C_spin_down_all+C_spin_down;
                }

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
				complex C_spin_up=C_coefficient_spin_nn(&S1_zero_modes, &S1_scattering_modes, indexes, flags, true, alpha);
				complex C_spin_down=C_coefficient_spin_nn(&S1_zero_modes, &S1_scattering_modes, indexes, flags, false, alpha);
   
                if(zone_b<0)
                {//constant appearing after commuting a_spin_up*~a1_spin_u back to normal order if a==a1 doesn't matter
                	C_spin_up_all=C_spin_up_all-C_spin_up;
                	C_spin_down_all=C_spin_down_all-C_spin_down;
                }
	
			}

		}

			fprintf(file_out, " %.15le\t%.15le\t%.15le\t%.15le\t%.15le\t%.15le\n",
				C_tilde_all.re, C_tilde_all.im, C_spin_up_all.re, C_spin_up_all.im, C_spin_down_all.re, C_spin_down_all.im   );fflush(file_out);

		}




///////////////////////////
		flags[0]=0;
		flags[1]=0;
		flags[2]=0;
		flags[3]=0;

		//4-fermionic terms
		fprintf(file_out, "%d\n", S1_zero_modes.number_modes*S1_zero_modes.number_modes*S1_zero_modes.number_modes*S1_zero_modes.number_modes);fflush(file_out);
		//fprintf(file_out, "#N1 N2 N3 N4 C_tilde_re\tC_tilde_im\tC_spin_up_re\tC_spin_up_im\tC_spin_down_re\tC_spin_down_im\n");fflush(file_out);	
		for(indexes[0]=0;indexes[0]<S1_zero_modes.number_modes;indexes[0]++)
		for(indexes[1]=0;indexes[1]<S1_zero_modes.number_modes;indexes[1]++)
		for(indexes[2]=0;indexes[2]<S1_zero_modes.number_modes;indexes[2]++)
		for(indexes[3]=0;indexes[3]<S1_zero_modes.number_modes;indexes[3]++)
		{
			complex C_tilde=C_coefficient_nn(&S1_zero_modes, &S1_scattering_modes, indexes, flags, alpha);
			complex C_spin_up=C_coefficient_spin_nn(&S1_zero_modes, &S1_scattering_modes, indexes, flags, true, alpha);
			complex C_spin_down=C_coefficient_spin_nn(&S1_zero_modes, &S1_scattering_modes, indexes, flags, false, alpha);
			fprintf(file_out, "%d %d %d %d  %.15le\t%.15le\t%.15le\t%.15le\t%.15le\t%.15le\n",
				indexes[0],indexes[1],indexes[2],indexes[3], 
				C_tilde.re, C_tilde.im, C_spin_up.re, C_spin_up.im, C_spin_down.re, C_spin_down.im   );fflush(file_out);
		}
	}
}


complex gradient_optimization(bool flag_min_max, complex (*observable) (general_lattice*, double), double parameter)//performs maximization or minimization for observable
{
	FILE* general_log=fopen_my("gradient_optimization_log.txt", "w");
	
	FILE* geometry_in=fopen(_geometry_description_file,"r");
	FILE* hoppings_in=fopen(_hoppings_description_file,"r");
	FILE* potentials_in=fopen(_potentials_description_file,"r");

	    general_lattice S_base(geometry_in, hoppings_in, potentials_in, general_log); //to preserve the initial hopping values
	if(geometry_in!=NULL)
	    fclose(geometry_in);
	else return complex(0.0,0.0);
	if(hoppings_in!=NULL)
	    fclose(hoppings_in);
	else return complex(0.0,0.0);
	if(potentials_in!=NULL)
	    fclose(potentials_in);
	else return complex(0.0,0.0);


	geometry_in=fopen(_geometry_description_file,"r");
	hoppings_in=fopen(_hoppings_description_file,"r");
	potentials_in=fopen(_potentials_description_file,"r");
	    general_lattice S_changed(geometry_in, hoppings_in, potentials_in, general_log); //to change hopping values
	fclose(geometry_in);
	fclose(hoppings_in);
	fclose(potentials_in);


	geometry_in=fopen(_geometry_description_file,"r");
	hoppings_in=fopen(_hoppings_description_file,"r");
	potentials_in=fopen(_potentials_description_file,"r");
	    general_lattice S_derivatives(geometry_in, hoppings_in, potentials_in, general_log);// to presrve derivatives
	fclose(geometry_in);
	fclose(hoppings_in);
	fclose(potentials_in);

	double previous_result=0.0;
	max_step_optimization=_initial_step_optimization;
	for(int count_updates=0;count_updates<1000;count_updates++)
	{
	    fprintf(general_log, "\n\n\niteration %d start\n", count_updates);fflush(general_log);
	    alpha_profile_output(general_log, &S_base);

	    double resultB=compute_derivatives(&S_base,&S_changed,&S_derivatives,observable, parameter);
	    fprintf(general_log, "Observable_current=%.15le\n", resultB);fflush(general_log);
	    
	    if(count_updates!=0)
	    {
		if((previous_result<resultB &&  flag_min_max) || (previous_result>resultB &&  !flag_min_max) )
		{
		    max_step_optimization/=2.0;
		}
	    }
	    if(2.0*delta_for_derivative>max_step_optimization)
		delta_for_derivative=max_step_optimization/2.0;
	    fprintf(general_log, "Step_current=%.15le\n", max_step_optimization );fflush(general_log);
	    int res_update=update_hoppings(flag_min_max,&S_base, &S_derivatives);
	    if(res_update<0)
	    {
		fprintf(general_log, "Error while updating hoppings\n");fflush(general_log);
		break;
	    }
	    char name_out_spin_up[1024];
	    sprintf(name_out_spin_up, "current_hoppings_spin_up%d.txt", count_updates);
	    FILE* file_out_spin_up=fopen_my(name_out_spin_up, "w");
	    char name_out_spin_down[1024];
	    sprintf(name_out_spin_down, "current_hoppings_spin_down%d.txt", count_updates);
	    FILE* file_out_spin_down=fopen_my(name_out_spin_down, "w");
	    char name_out_spin_up_down[1024];
	    sprintf(name_out_spin_up_down, "current_hoppings_spin_up_down%d.txt", count_updates);
	    FILE* file_out_spin_up_down=fopen_my(name_out_spin_up_down, "w");
	    char name_out_spin_down_up[1024];
	    sprintf(name_out_spin_down_up, "current_hoppings_spin_down_up%d.txt", count_updates);
	    FILE* file_out_spin_down_up=fopen_my(name_out_spin_down_up, "w");
	    S_base.print_hoppings(file_out_spin_up,   file_out_spin_down,   file_out_spin_up_down,    file_out_spin_down_up );
	    fclose(file_out_spin_up);
	    fclose(file_out_spin_down);
	    fclose(file_out_spin_down_up);
	    fclose(file_out_spin_up_down);
	    
	    char name_out_hoppings[1024];
	    sprintf(name_out_hoppings, "hoppings_for_reuse%d.txt", count_updates);
	    FILE* file_out_hoppings=fopen_my(name_out_hoppings, "w");
	    S_base.print_hoppings_for_reuse(file_out_hoppings);
	    
	    previous_result=resultB;
	}
	double resultB=((*observable)(&S_base, parameter)).re;
	fprintf(general_log, "Observable_final=%.15le\n", resultB);fflush(general_log);

	fclose(general_log);
	return resultB;
}



void theta_profile_output(FILE* general_log, general_lattice* S1)
{
  	if(S1->number_vacancies>1 || S1->number_adatoms>1)
    {
		bool flag_adatom_vacancy;
		if(S1->number_vacancies>1)
	    	flag_adatom_vacancy=false;
		else 
	    	flag_adatom_vacancy=true;
	
		S1->density_density_potentials_optimized.update_potentials_array();	
		zero_modes  S1_zero_modes(S1, flag_adatom_vacancy);
		S1_zero_modes.compute_all_zero_modes();
		S1_zero_modes.zero_modes_output();

		scattering_states S1_scattering_modes(S1);
		S1_scattering_modes.compute_scattering_states(2*(flag_adatom_vacancy?S1->number_adatoms:S1->number_vacancies));
		S1_scattering_modes.scattering_states_output(0.0, _energy_limit_max);
	
	
		fprintf(general_log, "\n\n\nResults theta\n#thetas #lambdas  Re B\t Im B\t |B| phase(B) effective on-site effective nn_interaction\n");fflush(general_log);
		int resolution=32;
		double delta_theta=2.0*my_pi/(double)resolution;
		int index_limit=1;
		int* divisions=new int[S1->density_density_potentials_optimized.size_block-1];
		for(int count_degrees_freedom=0; count_degrees_freedom<S1->density_density_potentials_optimized.size_block-1;count_degrees_freedom++)
		{
			divisions[count_degrees_freedom]=index_limit;
			index_limit*=resolution;
		}
		int* theta_indexes=new int[S1->density_density_potentials_optimized.size_block-1];

		for(int general_index=index_limit/2; general_index<index_limit; general_index++)
		{
			int res=general_index;
			for(int count_degrees_freedom=0; count_degrees_freedom<S1->density_density_potentials_optimized.size_block-2;count_degrees_freedom++)
			{
				theta_indexes[count_degrees_freedom]=res/divisions[S1->density_density_potentials_optimized.size_block-1-count_degrees_freedom-1];
				res=res%divisions[S1->density_density_potentials_optimized.size_block-1-count_degrees_freedom-1];
				fprintf(general_log, "%d %d\t", divisions[count_degrees_freedom], theta_indexes[count_degrees_freedom]);fflush(general_log);
			}
			theta_indexes[S1->density_density_potentials_optimized.size_block-2]=res;
			fprintf(general_log, "%d %d\t", divisions[S1->density_density_potentials_optimized.size_block-2], theta_indexes[S1->density_density_potentials_optimized.size_block-2]);fflush(general_log);
		
			for(int count_degrees_freedom=0; count_degrees_freedom<S1->density_density_potentials_optimized.size_block-1;count_degrees_freedom++)
			{
				S1->density_density_potentials_optimized.theta_parameters[count_degrees_freedom]=(double)(theta_indexes[count_degrees_freedom]-resolution/2)*delta_theta;
			}

			S1->density_density_potentials_optimized.update_potentials_array(true);
			complex resultB=0.0;
			if(_flag_optimize_flatbands)
				resultB=complex(flatband_optimization(&S1_zero_modes, &S1_scattering_modes, 0, 1, 2, 1.0),0.0);
			else
				resultB=0.0;//B1_interaction_alpha(&S1_zero_modes, &S1_scattering_modes, 0, 1, 1.0);
	
			for(int count_degrees_freedom=0; count_degrees_freedom<S1->density_density_potentials_optimized.size_block-1;count_degrees_freedom++)
			{
				fprintf(general_log, "%.15le\t", S1->density_density_potentials_optimized.theta_parameters[count_degrees_freedom]);fflush(general_log);
			}
			fprintf(general_log, "\t");
			for(int count_degrees_freedom=0; count_degrees_freedom<S1->density_density_potentials_optimized.size_block;count_degrees_freedom++)
			{
				fprintf(general_log, "%.15le\t", S1->density_density_potentials_optimized.lambda[count_degrees_freedom]);fflush(general_log);
			}

	    	fprintf(general_log, "\t\t\t%.15le\t%.15le\t%.15le\t%.15le\t%.15le\t%.15le\n", resultB.re, resultB.im, fabs(resultB), phase(resultB),
	    	 charge_onsite_interaction(&S1_zero_modes, &S1_scattering_modes,0, 1.0),
	    	 charge_nn_interaction(&S1_zero_modes, &S1_scattering_modes,0,1, 1.0));
	    	fflush(general_log);
		
		}
		delete[]theta_indexes;
		delete[]divisions;
	}
}

double compute_derivatives_potentials(FILE* general_log, zero_modes* S1_zero_modes, scattering_states*S1_scattering_modes, double* derivatives_theta, double* derivatives_X)//simple computation of 
//assumes that the zero modes and scattering statesa re already computed
{
	int size_block=S1_zero_modes->Plat->density_density_potentials_optimized.size_block;
	S1_zero_modes->Plat->density_density_potentials_optimized.update_potentials_array();
	complex resultB_base=0.0;
	if(_flag_optimize_flatbands)
		resultB_base=flatband_optimization(S1_zero_modes, S1_scattering_modes, 0, 1, 2, 1.0);
	else
		resultB_base=0.0;//B1_interaction_alpha(S1_zero_modes, S1_scattering_modes, 0, 1, 1.0);
	fprintf(general_log, "theta derivatives\n");
	for(int count_theta=0;count_theta<size_block-1;count_theta++)
	{
		S1_zero_modes->Plat->density_density_potentials_optimized.theta_parameters[count_theta]+=delta_for_derivative;
		S1_zero_modes->Plat->density_density_potentials_optimized.update_potentials_array(true);
		complex resultB_current=0.0;
		if(_flag_optimize_flatbands)
			resultB_current=flatband_optimization(S1_zero_modes, S1_scattering_modes, 0, 1, 2, 1.0);
		else
			resultB_current=0.0;//B1_interaction_alpha(S1_zero_modes, S1_scattering_modes, 0, 1, 1.0);
		
		derivatives_theta[count_theta]=(resultB_current.re-resultB_base.re)/delta_for_derivative;
		S1_zero_modes->Plat->density_density_potentials_optimized.theta_parameters[count_theta]-=delta_for_derivative;
		fprintf(general_log, "%d\t%.15le\t%.15le\n", count_theta,
			 S1_zero_modes->Plat->density_density_potentials_optimized.theta_parameters[count_theta],
			   derivatives_theta[count_theta]);fflush(general_log);
	}
	fprintf(general_log, "X derivatives\n");
	for(int count_X=0;count_X<size_block*(size_block-1)/2;count_X++)
	{
		S1_zero_modes->Plat->density_density_potentials_optimized.X_parameters[count_X]+=delta_for_derivative;
		S1_zero_modes->Plat->density_density_potentials_optimized.update_potentials_array();
		complex resultB_current=0.0;
		if(_flag_optimize_flatbands)
			resultB_current=flatband_optimization(S1_zero_modes, S1_scattering_modes, 0, 1, 2, 1.0);
		else
			resultB_current=0.0;//B1_interaction_alpha(S1_zero_modes, S1_scattering_modes, 0, 1, 1.0);

		derivatives_X[count_X]=(resultB_current.re-resultB_base.re)/delta_for_derivative;
		S1_zero_modes->Plat->density_density_potentials_optimized.X_parameters[count_X]-=delta_for_derivative;
		fprintf(general_log, "%d\t%.15le\t%.15le\n", count_X,
			 S1_zero_modes->Plat->density_density_potentials_optimized.X_parameters[count_X],
			  derivatives_X[count_X]);fflush(general_log);
	}
	return resultB_base.re;
}


void update_potential_parameters(general_lattice* S1, double* derivatives_theta, double* derivatives_X)
{
	double max_derivative=0.0;
	int size_block=S1->density_density_potentials_optimized.size_block;
	for(int count_theta=0;count_theta<size_block-1;count_theta++)
	{
	    double derivative_current=derivatives_theta[count_theta];
		if(fabs(derivative_current)>max_derivative)
		    max_derivative=fabs(derivative_current);
	}
	for(int count_X=0;count_X<size_block*(size_block-1)/2;count_X++)
	{
		double derivative_current=derivatives_X[count_X];
		if(fabs(derivative_current)>max_derivative)
		    max_derivative=fabs(derivative_current);
	}

	double delta_for_optimization=max_step_optimization/max_derivative;
	for(int count_theta=0;count_theta<size_block-1;count_theta++)
	{
		S1->density_density_potentials_optimized.theta_parameters[count_theta]+=derivatives_theta[count_theta]*delta_for_optimization;
	}
	for(int count_X=0;count_X<size_block*(size_block-1)/2;count_X++)
	{
		S1->density_density_potentials_optimized.X_parameters[count_X]+=derivatives_X[count_X]*delta_for_optimization;
	}
}

double gradient_optimization_potentials( general_lattice* S1)//performs optimization for potentials, maximizing B
{
	bool flag_adatom_vacancy;
	if(S1->number_vacancies>1 || S1->number_adatoms>1)
    {
		if(S1->number_vacancies>1)
	    	flag_adatom_vacancy=false;
		else 
	    	flag_adatom_vacancy=true;
	}
	else
		return 0;

	FILE* general_log=fopen_my("gradient_optimization_potential_log.txt", "w");
	fprintf(general_log, "initial computation started\n");fflush(general_log);
	//initial computation 
	S1->density_density_potentials_optimized.update_potentials_array();	
	zero_modes  S1_zero_modes(S1, flag_adatom_vacancy);
	S1_zero_modes.compute_all_zero_modes();
	S1_zero_modes.zero_modes_output();

	scattering_states S1_scattering_modes(S1);
	S1_scattering_modes.compute_scattering_states(2*(flag_adatom_vacancy?S1->number_adatoms:S1->number_vacancies));
	S1_scattering_modes.scattering_states_output(0.0, _energy_limit_max);
	fprintf(general_log, "initial computation finished\n");fflush(general_log);

	int size_block=S1->density_density_potentials_optimized.size_block;
	double* derivatives_theta=new double[size_block-1];
	double* derivatives_X=new double[size_block*(size_block-1)/2];

	double previous_result;
	max_step_optimization=_initial_step_optimization;
	for(int count_updates=0;count_updates<optimization_potentials_max_iterations;count_updates++)
	{
	    fprintf(general_log, "\n\n\niteration %d start\n", count_updates);fflush(general_log);
		double resultB=compute_derivatives_potentials(general_log, &S1_zero_modes, &S1_scattering_modes, derivatives_theta, derivatives_X);
	    fprintf(general_log, "Observable_current=%.15le\n", resultB);fflush(general_log);
	    
	    if(count_updates!=0)
	    {
			if(previous_result>resultB)
			{
		    	max_step_optimization/=2.0;
			}
	    }
	    if(2.0*delta_for_derivative>max_step_optimization)
			delta_for_derivative=max_step_optimization/2.0;
	    fprintf(general_log, "Step_current=%.15le\n", max_step_optimization );fflush(general_log);

	    update_potential_parameters(S1, derivatives_theta, derivatives_X);
	    S1->density_density_potentials_optimized.update_potentials_array();	
	    fprintf(general_log, "Lambdas\n");
		for(int count_theta=0;count_theta<size_block;count_theta++)
		{
			fprintf(general_log, "%d\t%.15le\n", count_theta, 
				S1->density_density_potentials_optimized.lambda[count_theta]);
		}
	   	
	   	if(count_updates%10==0)
	   	{
	   		char name_out_potentials[1024];
	    	sprintf(name_out_potentials, "potentials%d.txt", count_updates);
	   		char name_out_potentials_centered[1024];
	    	sprintf(name_out_potentials_centered, "potentials_centered%d.txt", count_updates);

			FILE* output_potentials=fopen_my(name_out_potentials, "w");
			FILE* output_potentials_centered=fopen_my(name_out_potentials_centered, "w");
			S1->print_potentials(output_potentials, output_potentials_centered);
			fprintf(output_potentials, "\n\n\n");
			S1->print_potentials_machine_read(output_potentials);
			fclose(output_potentials);
			fclose(output_potentials_centered);
	  	}  
	    previous_result=resultB;
	}
	S1->density_density_potentials_optimized.update_potentials_array();	
	double resultB=0.0;
	if(_flag_optimize_flatbands)
		resultB=flatband_optimization(&S1_zero_modes, &S1_scattering_modes, 0, 1, 2, 1.0);
	else
		resultB=0.0;//(B1_interaction_alpha(&S1_zero_modes, &S1_scattering_modes, 0, 1, 1.0)).re;

	fprintf(general_log, "Observable_final=%.15le\n", resultB);
	fflush(general_log);

	{
	   		char name_out_potentials[1024];
	    	sprintf(name_out_potentials, "potentials_final.txt");
	   		char name_out_potentials_centered[1024];
	    	sprintf(name_out_potentials_centered, "potentials_centered_final.txt");

			FILE* output_potentials=fopen_my(name_out_potentials, "w");
			FILE* output_potentials_centered=fopen_my(name_out_potentials_centered, "w");
			S1->print_potentials(output_potentials, output_potentials_centered);
			fprintf(output_potentials, "\n\n\n");
			S1->print_potentials_machine_read(output_potentials);
			fclose(output_potentials);
			fclose(output_potentials_centered);
	}  


	delete[] derivatives_theta;
	delete[] derivatives_X;
	fclose(general_log);
	return resultB;
}





/*
//left as examples of arguments for optimization routines
complex B_computation(general_lattice* Plat,double alpha)
{
    complex resultB(0.0,0.0);
    if(Plat->number_vacancies>1 || Plat->number_adatoms>1)
    {
	bool flag_adatom_vacancy;
	if(Plat->number_vacancies>1)
	    flag_adatom_vacancy=false;
	else 
	    flag_adatom_vacancy=true;
	
	zero_modes  Plat_zero_modes(Plat, flag_adatom_vacancy);
	Plat_zero_modes.compute_all_zero_modes();

	scattering_states Plat_scattering_modes(Plat);
	Plat_scattering_modes.compute_scattering_states(2*(flag_adatom_vacancy?Plat->number_adatoms:Plat->number_vacancies));
	
	resultB=B1_interaction_alpha(&Plat_zero_modes, &Plat_scattering_modes, 0, 1, alpha);
    }
    return resultB;
}



complex alpha_max_computation(general_lattice* Plat, double parameter)
{

    double A1=_alpha_limit_min;
    double A2=0.0;
    double A3=_alpha_limit_max;
    double B1, B2, B3;

    if(Plat->number_vacancies>1 || Plat->number_adatoms>1)
    {
	bool flag_adatom_vacancy;
	if(Plat->number_vacancies>1)
	    flag_adatom_vacancy=false;
	else 
	    flag_adatom_vacancy=true;
	
	zero_modes  Plat_zero_modes(Plat, flag_adatom_vacancy);
	Plat_zero_modes.compute_all_zero_modes();

	scattering_states Plat_scattering_modes(Plat);
	Plat_scattering_modes.compute_scattering_states(2*(flag_adatom_vacancy?Plat->number_adatoms:Plat->number_vacancies));

	B1=B1_interaction_alpha(&Plat_zero_modes, &Plat_scattering_modes, 0, 1, A1).re;
	B2=B1_interaction_alpha(&Plat_zero_modes, &Plat_scattering_modes, 0, 1, A2).re;
	B3=B1_interaction_alpha(&Plat_zero_modes, &Plat_scattering_modes, 0, 1, A3).re;

    }
    else
	return complex(0.0,0.0);


    double inverse_matrix[3][3];
    inverse_matrix[0][0]=A3-A2;    
    inverse_matrix[0][1]=A1-A3;
    inverse_matrix[0][2]=A2-A1    ;
    inverse_matrix[1][0]=B2-B3    ;
    inverse_matrix[1][1]=B3-B1    ;
    inverse_matrix[1][2]=B1-B2    ;
    inverse_matrix[2][0]=A3*B2-A2*B3    ;
    inverse_matrix[2][1]=A1*B3-A3*B1    ;
    inverse_matrix[2][2]=A2*B1-A1*B2    ;
    double det=A1*B2-A1*B3-A2*B1+A2*B3+A3*B1-A3*B2;
    double rhs[3];
    rhs[0]=A1*A1;
    rhs[1]=A2*A2;
    rhs[2]=A3*A3;
    
    double lhs[3];
    for(int i=0;i<3;i++)
    {
	lhs[i]=0.0;
	for(int j=0;j<3;j++)
	{
	    lhs[i]+=inverse_matrix[i][j]*rhs[j]/det;
	}
    }
    double X=lhs[0];
    double Y=lhs[1];
    double Z=lhs[2];

    double l_max=0.5*(Y+sqrt(Y*Y-4.0*Z));    
    return complex(l_max,0.0);
}

*/
