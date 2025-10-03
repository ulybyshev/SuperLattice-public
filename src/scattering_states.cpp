#include "scattering_states.h"


scattering_states::scattering_states(general_lattice* Plat_in)
{
	Plat=Plat_in;
	general_log=fopen_my("scattering_states_log.txt", "w");
	number_modes_plus_up=0;
	number_modes_minus_up=0;
	number_modes_plus_down=0;
	number_modes_minus_down=0;

	WFS_plus_up=NULL;
	WFS_plus_down=NULL;
	WFS_minus_up=NULL;
	WFS_minus_down=NULL;

	global_indexes_vacancies=new int[Plat->number_vacancies];
	for(int ind_vac=0; ind_vac<Plat->number_vacancies; ind_vac++)
		global_indexes_vacancies[ind_vac]=-100;
	memorize_vacancies();

	zero_modes_width=0.0;
	flag_computation_finished=false;
}

scattering_states::~scattering_states()
{
    if(WFS_plus_up!=NULL)
	delete[] WFS_plus_up;
    if(WFS_plus_down!=NULL)
	delete[] WFS_plus_down;

    if(WFS_minus_up!=NULL)
	delete[] WFS_minus_up;
    if(WFS_minus_down!=NULL)
	delete[] WFS_minus_down;


    if(energy_plus_up!=NULL)
	delete[] energy_plus_up;
    if(energy_plus_down!=NULL)
	delete[] energy_plus_down;

    if(energy_minus_up!=NULL)
	delete[] energy_minus_up;
    if(energy_minus_down!=NULL)
	delete[] energy_minus_down;

    delete[] global_indexes_vacancies;
    fclose(general_log);
}


int scattering_states::compute_scattering_states(int number_zero_modes)
{
    fprintf(general_log, "\n\ncomputation of scattering states\n");fflush(general_log);

    Plat->rearrange_hamiltonian_indexes();
    //start of real calculation
    Plat->fill_hamiltonian ();
    fprintf(general_log, "Diagonalization is started\n");fflush(general_log);	
    Plat->diagonalize_hamiltonian ();
    fprintf(general_log, "Diagonalization is finished\nFull spectrum:\n# energy zero_mode_flag spin\n");fflush(general_log);	

 	zero_modes_width=0.0;
    for(int level_count=0;level_count<2*(Plat->total_number_orbitals-Plat->number_vacancies);level_count++)
    {
	wavefunction WF_current(Plat, level_count); //IMPORT+
	double energy_current=gsl_vector_get(Plat->spectrum,level_count);
	if(_ED_energy_limit_flag && fabs(energy_current)>_ED_energy_limit)
	break;
	int spin_current=WF_current.define_spin();
	bool zero_mode_flag=false;
	if(level_count<number_zero_modes)
	{
	    zero_mode_flag=true;
		zero_modes_width+=energy_current*energy_current;
	}
	fprintf(general_log, "%d\t%.15le\t%d\t%d\n", level_count, energy_current, zero_mode_flag, spin_current);fflush(general_log);
	if(zero_mode_flag)
	    continue;
	
	if(spin_current==0)
	{    fprintf(general_log, "NON CONSERVATION OF SPIN\n");fflush(general_log);return -1;}
	
	if(energy_current>0)
	{
	    if(spin_current==1)
	    {
		number_modes_plus_up++;
	    }
	    if(spin_current==-1)
	    {
		number_modes_plus_down++;
	    }
	}
	else
	{
	    if(spin_current==1)
	    {
		number_modes_minus_up++;
	    }
	    if(spin_current==-1)
	    {
		number_modes_minus_down++;
	    }
	}
    }
    fprintf(general_log, "number_modes_plus_up=%d\t number_modes_minus_up=%d\t", number_modes_plus_up, number_modes_minus_up);fflush(general_log);
    fprintf(general_log, "number_modes_plus_down=%d\t number_modes_minus_down=%d\t", number_modes_plus_down, number_modes_minus_down);fflush(general_log);
	zero_modes_width=sqrt(zero_modes_width);
	fprintf(general_log, "zero modes_width=%.15le\n", zero_modes_width);fflush(general_log);

    if(number_modes_plus_up!=number_modes_plus_down)
    {
	fprintf(general_log, "NON CONSERVATION OF SPIN in upper modes\n");fflush(general_log);return -2;
    }
    if(number_modes_minus_up!=number_modes_minus_down)
    {
	fprintf(general_log, "NON CONSERVATION OF SPIN in lower modes\n");fflush(general_log);return -3;
    }

    WFS_plus_up=new wavefunction[number_modes_plus_up];
    WFS_plus_down=new wavefunction[number_modes_plus_down];
    WFS_minus_up=new wavefunction[number_modes_minus_up];
    WFS_minus_down=new wavefunction[number_modes_minus_down];
    
    energy_plus_up=new double[number_modes_plus_up];
    energy_plus_down=new double[number_modes_plus_down];
    energy_minus_up=new double[number_modes_minus_up];
    energy_minus_down=new double[number_modes_minus_down];
    
    int count_plus_up=0, count_plus_down=0, count_minus_up=0, count_minus_down=0;
    for(int level_count=number_zero_modes;level_count<(number_modes_plus_up+number_modes_minus_up+number_modes_plus_down+number_modes_minus_down+number_zero_modes);level_count++)
    {
	wavefunction WF_current(Plat, level_count); //IMPORT+
	double energy_current=gsl_vector_get(Plat->spectrum,level_count);
	int spin_current=WF_current.define_spin();
	
	
	if(energy_current>0)
	{
	    if(spin_current==1)
	    {
		WFS_plus_up[count_plus_up].format(Plat, level_count); //IMPORT+
		energy_plus_up[count_plus_up]=energy_current;
		count_plus_up++;
	    }
	    if(spin_current==-1)
	    {
		WFS_plus_down[count_plus_down].format(Plat, level_count); //IMPORT+
		energy_plus_down[count_plus_down]=energy_current;
	    	count_plus_down++;
	    }
	}
	else
	{
	    if(spin_current==1)
	    {
		WFS_minus_up[count_minus_up].format(Plat, level_count); //IMPORT+
		energy_minus_up[count_minus_up]=energy_current;
		count_minus_up++;
	    }
	    if(spin_current==-1)
	    {
		WFS_minus_down[count_minus_down].format(Plat, level_count); //IMPORT+
		energy_minus_down[count_minus_down]=energy_current;
		count_minus_down++;
	    }
	}
    }
    normalization_phases();
    flag_computation_finished=true;
    return 1;
}

void scattering_states::scattering_states_output (double abs_energy_min, double abs_energy_max)
{
	for(int property_count=0;property_count<4; property_count++)
	{
	    int limit_current;
	    switch (property_count)
	    {
		case 0:
		{
		    limit_current=number_modes_plus_up;
    		    break;
    		}
		case 1:
		{
		    limit_current=number_modes_plus_down;
    		    break;
    		}
		case 2:
		{

		    limit_current=number_modes_minus_up;
    		    break;
    		}
		case 3:
		{

		    limit_current=number_modes_minus_down;
    		    break;
    		}

	    }
	    for(int count_state=0; count_state<limit_current; count_state++)
	    {
		double energy_current;
		wavefunction* WFS_current;
		char* filename=new char[1024];

		switch (property_count)
		{
		    case 0:
		    {
			WFS_current=WFS_plus_up+count_state;
			energy_current=energy_plus_up[count_state];
			sprintf(filename, "scattering_positive_spin_up%d.txt", count_state);
    			break;
    		    }
		    case 1:
		    {
			WFS_current=WFS_plus_down+count_state;
			energy_current=energy_plus_down[count_state];
			sprintf(filename, "scattering_positive_spin_down%d.txt", count_state);
    			break;
    		    }
		    case 2:
		    {
			WFS_current=WFS_minus_up+count_state;
			energy_current=energy_minus_up[count_state];
			sprintf(filename, "scattering_negative_spin_up%d.txt", count_state);
    			break;
    		    }
		    case 3:
		    {
			WFS_current=WFS_minus_down+count_state;
			energy_current=energy_minus_down[count_state];
			sprintf(filename, "scattering_negative_spin_down%d.txt", count_state);
    			break;
    		    }
		}
		if(fabs(energy_current)>abs_energy_min && fabs(energy_current)<abs_energy_max)
		{
		    FILE* file_output;
		    file_output=fopen_my(filename, "w");
		    fprintf(file_output, "#Energy_current=%.15le\n", energy_current);fflush(file_output);
		    WFS_current->wavefunction_output(file_output);
		    fclose(file_output);
		}
	        delete[] filename;
	    }
	    
	}

}


void scattering_states::clear_im_hoppings()
{
	fprintf(general_log, "\n\nAll imaginary parts of the hoppings are being cleared\n");fflush(general_log);	
	for(int index_orbital=0;index_orbital<2*Plat->total_number_orbitals;index_orbital++)
	{
	    for(int index_hopping=0;index_hopping<Plat->array_of_spin_orbitals[index_orbital].number_nonzero_hoppings;index_hopping++)
	    {
		Plat->array_of_spin_orbitals[index_orbital].hoppings[index_hopping].im=0;
	    }
	}
}

void scattering_states::clear_vacancies()
{
    fprintf(general_log, "\n\nAll vacancies are being cleared\n");fflush(general_log);	
    memorize_vacancies();
    for(int index_vacancies=0;index_vacancies<Plat->number_vacancies;index_vacancies++)
    {
	Plat->array_of_spin_orbitals[global_indexes_vacancies[index_vacancies]].vacancy=false;
	Plat->array_of_spin_orbitals[global_indexes_vacancies[index_vacancies]+Plat->total_number_orbitals].vacancy=false;
    }
    Plat->number_vacancies=0;
    fprintf(general_log, "\nIndex rearrangement in orbitals\n");fflush(general_log);	
    Plat->rearrange_hamiltonian_indexes();
    fprintf(general_log, "\nFilling of the Hamiltonian\n");fflush(general_log);	
    Plat->fill_hamiltonian ();
    fprintf(general_log, "\nCleaning successful\n");fflush(general_log);	
}
void scattering_states::restore_vacancies()
{
    fprintf(general_log, "\n\nAll vacancies are being restored\n");fflush(general_log);	
    for(int index_vacancies=0;index_vacancies<Plat->number_vacancies;index_vacancies++)
    {
	Plat->array_of_spin_orbitals[global_indexes_vacancies[index_vacancies]].vacancy=true;
	Plat->array_of_spin_orbitals[global_indexes_vacancies[index_vacancies]+Plat->total_number_orbitals].vacancy=true;
    }
    Plat->number_vacancies=0;
    fprintf(general_log, "\nIndex rearrangement in orbitals\n");fflush(general_log);	
    Plat->rearrange_hamiltonian_indexes();
    fprintf(general_log, "\nFilling of the Hamiltonian\n");fflush(general_log);	
    Plat->fill_hamiltonian ();
    fprintf(general_log, "\nRestoration successful\n");fflush(general_log);	

}

void scattering_states::memorize_vacancies()
{
	//array to store global_indexes of vacant orbitals
	fprintf(general_log, "\n\nList of  current vacancies:\n# index_inside_lattice cart_X cart_Y cart_Z\n");fflush(general_log);
	delete[] global_indexes_vacancies;
	global_indexes_vacancies=new int[Plat->number_vacancies];
	int index_local=0;
	for(int index_orbital=0;index_orbital<Plat->total_number_orbitals;index_orbital++)
	{
	    if(Plat->array_of_spin_orbitals[index_orbital].vacancy)
	    {
		global_indexes_vacancies[index_local]=Plat->array_of_spin_orbitals[index_orbital].index_inside_lattice;
		fprintf(general_log, "%d\t%d\t%.15le\t%.15le\t%.15le\n",  index_local, global_indexes_vacancies[index_local],
			Plat->array_of_spin_orbitals[global_indexes_vacancies[index_local]].cart_x,
			Plat->array_of_spin_orbitals[global_indexes_vacancies[index_local]].cart_y,
			Plat->array_of_spin_orbitals[global_indexes_vacancies[index_local]].cart_z);fflush(general_log);
		index_local++;
	    }
	}
}




void scattering_states::normalization_phases()
{
    //normalization of phase differences between spin up and spin down components
        //initial phase - for mode_count=0
        complex result0=0.0;
        for(int orbital_count=0; orbital_count<WFS_minus_up[0].size()/2;orbital_count++)
        {
          complex w_spin_up=WFS_minus_up[0].WFvalues[orbital_count];
          complex w_spin_down=WFS_minus_down[0].WFvalues[orbital_count+WFS_minus_down[0].size()/2];

          result0=result0+w_spin_up*(~w_spin_down);
        }
        result0=result0/fabs(result0);
        for(int mode_count=1; mode_count<number_modes_minus_up; mode_count++)
        {
          complex result_current=0.0;
          for(int orbital_count=0; orbital_count<WFS_minus_up[mode_count].size()/2;orbital_count++)
          {
            complex w_spin_up=WFS_minus_up[mode_count].WFvalues[orbital_count];
            complex w_spin_down=WFS_minus_down[mode_count].WFvalues[orbital_count+WFS_minus_down[mode_count].size()/2];

            result_current=result_current+w_spin_up*(~w_spin_down);
          }
          result_current=result_current/fabs(result_current);
          complex phase_correction=result_current/result0;
          for(int orbital_count=0; orbital_count<WFS_minus_up[mode_count].size();orbital_count++)
          {
            WFS_minus_down[mode_count].WFvalues[orbital_count]=WFS_minus_down[mode_count].WFvalues[orbital_count]*phase_correction;
          }
        }

        for(int mode_count=0; mode_count<number_modes_plus_up; mode_count++)
        {
          complex result_current=0.0;
          for(int orbital_count=0; orbital_count<WFS_plus_up[mode_count].size()/2;orbital_count++)
          {
            complex w_spin_up=WFS_plus_up[mode_count].WFvalues[orbital_count];
            complex w_spin_down=WFS_plus_down[mode_count].WFvalues[orbital_count+WFS_plus_down[mode_count].size()/2];

            result_current=result_current+w_spin_up*(~w_spin_down);
          }
          result_current=result_current/fabs(result_current);
          complex phase_correction=result_current/result0;
          for(int orbital_count=0; orbital_count<WFS_plus_up[mode_count].size();orbital_count++)
          {
            WFS_plus_down[mode_count].WFvalues[orbital_count]=WFS_plus_down[mode_count].WFvalues[orbital_count]*phase_correction;
          }
        }
        //normalization of phases across different zero modes
        result0=0.0;
        for(int orbital_count=0; orbital_count<WFS_minus_up[0].size()/2;orbital_count++)
        {
          complex w_spin_up=WFS_minus_up[0].WFvalues[orbital_count];
          if(fabs(result0)<fabs(w_spin_up))
            result0=w_spin_up;
        }
        for(int mode_count=1; mode_count<number_modes_minus_up; mode_count++)
        {
            complex result_current=0.0;
            for(int orbital_count=0; orbital_count<WFS_minus_up[mode_count].size()/2;orbital_count++)
            {
                complex w_spin_up=WFS_minus_up[mode_count].WFvalues[orbital_count];
                if(fabs(result_current)<fabs(w_spin_up))
                    result_current=w_spin_up;
            }
            complex phase_correction=result_current/result0;
            phase_correction=phase_correction/fabs(phase_correction);
            for(int orbital_count=0; orbital_count<WFS_minus_up[mode_count].size()/2;orbital_count++)
            {
                complex w_spin_up=WFS_minus_up[mode_count].WFvalues[orbital_count];
                complex w_spin_down=WFS_minus_down[mode_count].WFvalues[orbital_count+WFS_minus_down[mode_count].size()/2];
                w_spin_up=w_spin_up/phase_correction;
                w_spin_down=w_spin_down/phase_correction;
                WFS_minus_up[mode_count].WFvalues[orbital_count]=w_spin_up;
                WFS_minus_down[mode_count].WFvalues[orbital_count+WFS_minus_down[mode_count].size()/2]=w_spin_down;
            }

        }

        for(int mode_count=0; mode_count<number_modes_plus_up; mode_count++)
        {
            complex result_current=0.0;
            for(int orbital_count=0; orbital_count<WFS_plus_up[mode_count].size()/2;orbital_count++)
            {
                complex w_spin_up=WFS_plus_up[mode_count].WFvalues[orbital_count];
                if(fabs(result_current)<fabs(w_spin_up))
                    result_current=w_spin_up;
            }
            complex phase_correction=result_current/result0;
            phase_correction=phase_correction/fabs(phase_correction);
            for(int orbital_count=0; orbital_count<WFS_plus_up[mode_count].size()/2;orbital_count++)
            {
                complex w_spin_up=WFS_plus_up[mode_count].WFvalues[orbital_count];
                complex w_spin_down=WFS_plus_down[mode_count].WFvalues[orbital_count+WFS_plus_down[mode_count].size()/2];
                w_spin_up=w_spin_up/phase_correction;
                w_spin_down=w_spin_down/phase_correction;
                WFS_plus_up[mode_count].WFvalues[orbital_count]=w_spin_up;
                WFS_plus_down[mode_count].WFvalues[orbital_count+WFS_plus_down[mode_count].size()/2]=w_spin_down;
            }

        }
}


