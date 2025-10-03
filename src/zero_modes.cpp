#include "zero_modes.h"

zero_modes::~zero_modes()
{
    for(int mode_count=0; mode_count<number_modes; mode_count++)
    {
	if(WF0_spin_up[mode_count]!=NULL)
	    delete WF0_spin_up[mode_count];
	if(WF0_spin_down[mode_count]!=NULL)
	    delete WF0_spin_down[mode_count];

    }


    delete[] WF0_spin_up;
    delete[] WF0_spin_down;
    delete[] global_indexes_defects;
    fclose(general_log);
}
    	
zero_modes::zero_modes(general_lattice* Plat_in, bool mode_in)
{
    general_log=fopen_my("zero_modes_log.txt", "w");
    Plat=Plat_in;
    if(mode_in)
    {
	fprintf(general_log, "List of adatoms:\n# index_inside_lattice cart_X cart_Y cart_Z\n");fflush(general_log);
	number_modes=Plat->number_adatoms;
    }
    else
    {
	fprintf(general_log, "List of vacancies:\n# index_inside_lattice cart_X cart_Y cart_Z\n");fflush(general_log);
	number_modes=Plat->number_vacancies;
    }
    //array to store global_indexes of vacant orbitals
    global_indexes_defects=new int[number_modes];
    int index_local=0;
    for(int index_orbital=0;index_orbital<Plat->total_number_orbitals;index_orbital++)
    {
	if(Plat->array_of_spin_orbitals[index_orbital].vacancy && !mode_in)
	{
	    global_indexes_defects[index_local]=Plat->array_of_spin_orbitals[index_orbital].index_inside_lattice;
	    fprintf(general_log, "%d\t%d\t%.15le\t%.15le\t%.15le\n",  index_local, global_indexes_defects[index_local],
			Plat->array_of_spin_orbitals[global_indexes_defects[index_local]].cart_x,
			Plat->array_of_spin_orbitals[global_indexes_defects[index_local]].cart_y,
			Plat->array_of_spin_orbitals[global_indexes_defects[index_local]].cart_z);fflush(general_log);
	    index_local++;
	}
	if(!(Plat->array_of_spin_orbitals[index_orbital].adatom_or_regular) && mode_in)
	{
	    global_indexes_defects[index_local]=Plat->array_of_spin_orbitals[index_orbital].index_inside_lattice;
	    fprintf(general_log, "%d\t%d\t%.15le\t%.15le\t%.15le\n",  index_local, global_indexes_defects[index_local],
			Plat->array_of_spin_orbitals[global_indexes_defects[index_local]].cart_x,
			Plat->array_of_spin_orbitals[global_indexes_defects[index_local]].cart_y,
			Plat->array_of_spin_orbitals[global_indexes_defects[index_local]].cart_z);fflush(general_log);
	    index_local++;
	}

    }
    WF0_spin_up=new wavefunction*[number_modes];
    WF0_spin_down=new wavefunction*[number_modes];
    for(int mode_count=0; mode_count<number_modes; mode_count++)
    {
	WF0_spin_up[mode_count]=NULL;
	WF0_spin_down[mode_count]=NULL;
    }
    adatoms_or_vacancies=mode_in;
    fprintf(general_log,"number_modes=%d\nadatoms_or_vacancies=%d\n", number_modes, adatoms_or_vacancies);fflush(general_log);
}

wavefunction** zero_modes::compute_zero_mode(int index_defect)
		    // returns 2 wavefunctions (spin up first, spin down second) around vacancy with index_defect
{
    if((index_defect>=Plat->number_vacancies && !adatoms_or_vacancies) || (adatoms_or_vacancies && index_defect>=Plat->number_adatoms ))
	return NULL;
	
    if(!adatoms_or_vacancies)
    {
	fprintf(general_log, "\n\nzero modes computation for vacancy %d\n", index_defect);fflush(general_log);	
	//exclude all vacancies except the one with the number index_defect
	for(int index_vacancies=0;index_vacancies<number_modes;index_vacancies++)
	{
	    Plat->array_of_spin_orbitals[global_indexes_defects[index_vacancies]].vacancy=false;
	    Plat->array_of_spin_orbitals[global_indexes_defects[index_vacancies]+Plat->total_number_orbitals].vacancy=false;
    	    if(index_vacancies==index_defect)
    	    {
	        Plat->array_of_spin_orbitals[global_indexes_defects[index_vacancies]].vacancy=true;
		Plat->array_of_spin_orbitals[global_indexes_defects[index_vacancies]+Plat->total_number_orbitals].vacancy=true;
    	    }
	}
	Plat->number_vacancies=1;
    }
    else
    {
	fprintf(general_log, "\n\nzero modes computation for adatom %d\n", index_defect);fflush(general_log);	
	//all adatoms are set vacant except the one with the number index_defect
	for(int index_adatoms=0;index_adatoms<number_modes;index_adatoms++)
	{
	    Plat->array_of_spin_orbitals[global_indexes_defects[index_adatoms]].vacancy=true;
	    Plat->array_of_spin_orbitals[global_indexes_defects[index_adatoms]+Plat->total_number_orbitals].vacancy=true;
    	    if(index_adatoms==index_defect)
    	    {
	        Plat->array_of_spin_orbitals[global_indexes_defects[index_adatoms]].vacancy=false;
		Plat->array_of_spin_orbitals[global_indexes_defects[index_adatoms]+Plat->total_number_orbitals].vacancy=false;
    	    }
	}
	Plat->number_vacancies+=number_modes-1;
    }
    
    Plat->rearrange_hamiltonian_indexes();
    //start of real calculation
    Plat->fill_hamiltonian ();
    fprintf(general_log, "Diagonalization is started\n");fflush(general_log);	
    Plat->diagonalize_hamiltonian ();
    fprintf(general_log, "Diagonalization is finished\n");fflush(general_log);	

    char* filename_spectrum=(char*) calloc(1024, sizeof(char));
    if(!adatoms_or_vacancies)
	sprintf(filename_spectrum, "spectrum_vacancy%d.txt", index_defect);
    else
	sprintf(filename_spectrum, "spectrum_vacancy%d.txt", index_defect);
    FILE* file_spectrum=fopen_my(filename_spectrum, "w");
    Plat->spectrum_output(file_spectrum);
    fclose(file_spectrum);
    wavefunction* WF_result1=new wavefunction;
    wavefunction* WF_result2=new wavefunction;
    WF_result1->format(Plat, 0); //IMPORT+
    WF_result2->format(Plat, 1); //IMPORT+

    fprintf(general_log, "Wf1_spin=%d\t Wf2_spin=%d\n", WF_result1->define_spin(), WF_result2->define_spin() );fflush(general_log);

    wavefunction** combined_result=new wavefunction*[2];
    if(WF_result1->define_spin()==1 && WF_result2->define_spin()==-1)
    {
	combined_result[0]=WF_result1;
	combined_result[1]=WF_result2;
    }
    else if (WF_result1->define_spin()==-1 && WF_result2->define_spin()==1)
    {
	combined_result[0]=WF_result2;
	combined_result[1]=WF_result1;
    }
    else
    {
	combined_result[0]=WF_result1;
	combined_result[1]=WF_result2;
    }

    if(testmode)
    {
	char* filename_wf1=(char*) calloc(1024, sizeof(char));
	sprintf(filename_wf1, "wf_spin_up%d.txt", index_defect);
	FILE* file_wf1=fopen_my(filename_wf1, "w");
	combined_result[0]->wavefunction_output(file_wf1);
	fclose(file_wf1);

	char* filename_wf2=(char*) calloc(1024, sizeof(char));
	sprintf(filename_wf2, "wf_spin_down%d.txt", index_defect);
	FILE* file_wf2=fopen_my(filename_wf2, "w");
	combined_result[1]->wavefunction_output(file_wf2);
	fclose(file_wf2);
    }


    if(!adatoms_or_vacancies)
    {

	//restore all previous vacancies
	for(int index_vacancies=0;index_vacancies<number_modes;index_vacancies++)
	{
	    Plat->array_of_spin_orbitals[global_indexes_defects[index_vacancies]].vacancy=true;
	    Plat->array_of_spin_orbitals[global_indexes_defects[index_vacancies]+Plat->total_number_orbitals].vacancy=true;

	}
	Plat->number_vacancies=number_modes;
    }
    else
    {
	//restore all previous vacancies
	for(int index_adatoms=0;index_adatoms<number_modes;index_adatoms++)
	{
	    Plat->array_of_spin_orbitals[global_indexes_defects[index_adatoms]].vacancy=false;
	    Plat->array_of_spin_orbitals[global_indexes_defects[index_adatoms]+Plat->total_number_orbitals].vacancy=false;
	}
	Plat->number_vacancies-=number_modes-1;
    }

    Plat->rearrange_hamiltonian_indexes();
    Plat->fill_hamiltonian ();
    return combined_result;
}

void zero_modes::normalization_phases(int number_current_modes, wavefunction** WF0_up, wavefunction** WF0_down)
{
    //normalization of phase differences between spin up and spin down components
        //initial phase - for defect_count=0
        complex result0=0.0;
        for(int orbital_count=0; orbital_count<WF0_up[0]->size()/2;orbital_count++)
        {
          complex w_spin_up=WF0_up[0]->WFvalues[orbital_count];
          complex w_spin_down=WF0_down[0]->WFvalues[orbital_count+WF0_down[0]->size()/2];

          result0=result0+w_spin_up*(~w_spin_down);
        }
        result0=result0/fabs(result0);
        for(int defect_count=1; defect_count<number_current_modes; defect_count++)
        {
          complex result_current=0.0;
          for(int orbital_count=0; orbital_count<WF0_up[defect_count]->size()/2;orbital_count++)
          {
            complex w_spin_up=WF0_up[defect_count]->WFvalues[orbital_count];
            complex w_spin_down=WF0_down[defect_count]->WFvalues[orbital_count+WF0_down[defect_count]->size()/2];

            result_current=result_current+w_spin_up*(~w_spin_down);
          }
          result_current=result_current/fabs(result_current);
          complex phase_correction=result_current/result0;
          for(int orbital_count=0; orbital_count<WF0_up[defect_count]->size();orbital_count++)
          {
            WF0_down[defect_count]->WFvalues[orbital_count]=WF0_down[defect_count]->WFvalues[orbital_count]*phase_correction;
          }
        }
        //normalization of phases across different zero modes
        result0=0.0;
        for(int orbital_count=0; orbital_count<WF0_up[0]->size()/2;orbital_count++)
        {
          complex w_spin_up=WF0_up[0]->WFvalues[orbital_count];
          if(fabs(result0)<fabs(w_spin_up))
            result0=w_spin_up;
        }
        for(int defect_count=1; defect_count<number_current_modes; defect_count++)
        {
            complex result_current=0.0;
            for(int orbital_count=0; orbital_count<WF0_up[defect_count]->size()/2;orbital_count++)
            {
                complex w_spin_up=WF0_up[defect_count]->WFvalues[orbital_count];
                if(fabs(result_current)<fabs(w_spin_up))
                    result_current=w_spin_up;
            }
            complex phase_correction=result_current/result0;
            phase_correction=phase_correction/fabs(phase_correction);
            for(int orbital_count=0; orbital_count<WF0_up[defect_count]->size()/2;orbital_count++)
            {
                complex w_spin_up=WF0_up[defect_count]->WFvalues[orbital_count];
                complex w_spin_down=WF0_down[defect_count]->WFvalues[orbital_count+WF0_down[defect_count]->size()/2];
                w_spin_up=w_spin_up/phase_correction;
                w_spin_down=w_spin_down/phase_correction;
                WF0_up[defect_count]->WFvalues[orbital_count]=w_spin_up;
                WF0_down[defect_count]->WFvalues[orbital_count+WF0_down[defect_count]->size()/2]=w_spin_down;
            }

        }
}

complex zero_modes::matrix_element(int index_zero_mode1, int index_zero_mode2, bool spin1, bool spin2)
{
        fprintf(general_log, "\n\n\nComputation of the matrix matrix_element index1=%d index2=%d spin1=%d spin2=%d\n", 
            index_zero_mode1, index_zero_mode2, spin1, spin2);fflush(general_log);
        Plat->rearrange_hamiltonian_indexes();
        //start of real calculation
        Plat->fill_hamiltonian ();
        complex result=0.0;

        for(int index1=0; index1<2*(Plat->total_number_orbitals);index1++)
        {
            if(!Plat->array_of_spin_orbitals[index1].vacancy)
            {
                int index1_corrected=Plat->array_of_spin_orbitals[index1].index_inside_Hamiltonian;

                complex wf_left;
                if(spin1)
                    wf_left=WF0_spin_up[index_zero_mode1]->WFvalues[index1_corrected];
                else
                    wf_left=WF0_spin_down[index_zero_mode1]->WFvalues[index1_corrected];


                for(int index2=0; index2<2*(Plat->total_number_orbitals);index2++)
                {   
                    if(!Plat->array_of_spin_orbitals[index2].vacancy)
                    {
                        int index2_corrected=Plat->array_of_spin_orbitals[index2].index_inside_Hamiltonian;
                
                        complex wf_right;
                        if(spin2)
                            wf_right=WF0_spin_up[index_zero_mode2]->WFvalues[index2_corrected];
                        else
                            wf_right=WF0_spin_down[index_zero_mode2]->WFvalues[index2_corrected];

                        if(index2_corrected<0 || index1_corrected<0)
                        {
                            fprintf(general_log, "mismatch in indexing of vacancies\n");fflush(general_log);
                        }

                        complex h_element=complex(GSL_REAL(gsl_matrix_complex_get(Plat->Hamiltonian,index1_corrected,index2_corrected)), 
                                        GSL_IMAG(gsl_matrix_complex_get(Plat->Hamiltonian,index1_corrected,index2_corrected)));
        
                        result=result+~wf_left*h_element*wf_right;
                    }
                }

            }
        }

        return result;

}




void zero_modes::compute_all_zero_modes()
{
	{//wavefunctions near isolated defects
    	for(int defect_count=0; defect_count<number_modes; defect_count++)
    	{
		  wavefunction** current_result=compute_zero_mode(defect_count);
		  WF0_spin_up[defect_count]=current_result[0];
		  WF0_spin_down[defect_count]=current_result[1];
    	}
        normalization_phases(number_modes, WF0_spin_up, WF0_spin_down);
    }
    if(_flag_wannier_optimization || _flag_manual_optimization || _flag_original_wf)//additional calculation to get exact Wannier functions
	{
		wavefunction** WF_with_defects_spin_up=new wavefunction*[number_modes];
		wavefunction** WF_with_defects_spin_down=new wavefunction*[number_modes];
		
		fprintf(general_log, "Computation of the zero modes with Wannier optimization\n");fflush(general_log);
		Plat->rearrange_hamiltonian_indexes();
    	//start of real calculation
    	Plat->fill_hamiltonian ();
    	fprintf(general_log, "Diagonalization is started\n");fflush(general_log);	
    	Plat->diagonalize_hamiltonian ();
    	fprintf(general_log, "Diagonalization is finished\nFull spectrum:\n# energy spin max_coorsinates_X_Y_Z  center_coordinates_X_Y_Z spatial_dispersion center_coordinates_X_Y_Z_compensated  spatial_dispersion_compensated\n");fflush(general_log);	
    	int spin_up_count=0, spin_down_count=0;
		for(int defect_count=0; defect_count<2*number_modes; defect_count++)
    	{
    			wavefunction* WF_result_current=new wavefunction;
    			WF_result_current->format(Plat, defect_count); //IMPORT+
    			double energy_current=gsl_vector_get(Plat->spectrum,defect_count);
				int spin_current=WF_result_current->define_spin();
                cartesian_3d max_current=WF_result_current->max_coordinate();

    			cartesian_3d center_current=WF_result_current->center_coordinate(false);
           		double dispersion_current=WF_result_current->spatial_dispersion(false);
                cartesian_3d center_current_compensated=WF_result_current->center_coordinate();
                double dispersion_current_compensated=WF_result_current->spatial_dispersion();
    			fprintf(general_log, "%.5le\t%d\t%.5le %.5le %.5le\t%.5le %.5le %.5le\t%.5le\t%.5le %.5le %.5le\t%.5le\n", 
    				energy_current, spin_current,  max_current.cart_x, max_current.cart_y, max_current.cart_z,
                     center_current.cart_x, center_current.cart_y, center_current.cart_z, dispersion_current,
                       center_current_compensated.cart_x, center_current_compensated.cart_y, center_current_compensated.cart_z, dispersion_current_compensated);
    			fflush(general_log);	
  				if(spin_current==-1)
  				{
  					WF_with_defects_spin_down[spin_down_count]=WF_result_current;
  					spin_down_count++;
  				}
  				else if (spin_current==1)
 				{
  					WF_with_defects_spin_up[spin_up_count]=WF_result_current;
  					spin_up_count++;
  				}
     	}
        normalization_phases(number_modes, WF_with_defects_spin_up, WF_with_defects_spin_down);


        //we choose between unitary and orthogonal transformation
        bool flag_unitary=false;
        for(int modes_count=0;modes_count<number_modes;modes_count++)
        {
              if(WF0_spin_up[modes_count]->sum_squared_imaginary_parts()>max_imaginary_part ||
                    WF0_spin_down[modes_count]->sum_squared_imaginary_parts()>max_imaginary_part ||
                        WF_with_defects_spin_up[modes_count]->sum_squared_imaginary_parts()>max_imaginary_part ||
                            WF_with_defects_spin_down[modes_count]->sum_squared_imaginary_parts()>max_imaginary_part)
                flag_unitary=true;
        }

        //all possible permutations;
        fprintf(general_log, "All possible permutations:\n");
        int * permutation_array=new int [number_modes];
        double * result_minimization=new double [factorial(number_modes)];
        //choice of the appropriate permutation
        unsigned long int final_permutation_index=0;
        double minimal_functional=result_minimization[0];
        bool flag_final_permutation_found=false;
        for(unsigned long int index_permutation=0; index_permutation<factorial(number_modes);index_permutation++)
        {
            fprintf(general_log, "Current permutation:\n");
            permutation(index_permutation, number_modes, permutation_array);
            for(int i=0; i<number_modes;i++)
              fprintf(general_log, "%d ", permutation_array[i]);
            fprintf(general_log, "\n");

            double functional_before=0.0,functional_after=0.0;
            wavefunction** WF_permuted=new wavefunction*[number_modes];
            for(int i=0;i<number_modes;i++)
            {
                WF_permuted[i]=WF_with_defects_spin_up[permutation_array[i]];
            }
            if(flag_unitary)
            {
                unitary_matrix U(number_modes); 
                functional_before=functional_distance_to_isolated<unitary_matrix> (&U, WF0_spin_up, WF_permuted);
                gradient_optimization_general<unitary_matrix, wavefunction, wavefunction>(true, functional_distance_to_isolated, &U, WF0_spin_up,WF_permuted);
                functional_after=functional_distance_to_isolated<unitary_matrix> (&U, WF0_spin_up, WF_permuted);
            }
            else
            {
                orthogonal_matrix U(number_modes); 
                functional_before=functional_distance_to_isolated<orthogonal_matrix> (&U, WF0_spin_up, WF_permuted);
                gradient_optimization_general<orthogonal_matrix, wavefunction, wavefunction>(true, functional_distance_to_isolated, &U, WF0_spin_up,WF_permuted);
                functional_after=functional_distance_to_isolated<orthogonal_matrix> (&U, WF0_spin_up, WF_permuted);
            }
            fprintf(general_log, "functional before %.15le\t after %.15le\n", functional_before, functional_after);fflush(general_log);
            result_minimization[index_permutation]=functional_after;
            delete[] WF_permuted;
            if(fabs(result_minimization[index_permutation])<minimization_threshold)
            {
                flag_final_permutation_found=true;
                minimal_functional=result_minimization[index_permutation];
                final_permutation_index=index_permutation;
                break;
            }
        }
        if(flag_final_permutation_found==false)
        {
            for(unsigned long int index_permutation=0; index_permutation<factorial(number_modes);index_permutation++)
            {
                if (result_minimization[index_permutation]<minimal_functional)
                {
                    minimal_functional=result_minimization[index_permutation];
                    final_permutation_index=index_permutation;
                }
            }
            flag_final_permutation_found=true;
        }
        fprintf(general_log,"we choose permutation %ld with final functional %.15le\n", final_permutation_index, minimal_functional);
        
        permutation(final_permutation_index, number_modes, permutation_array);
        wavefunction** WF_permuted=new wavefunction*[number_modes];
        for(int i=0;i<number_modes;i++)
        {
            WF_permuted[i]=WF_with_defects_spin_up[permutation_array[i]];
        }
        for(int i=0;i<number_modes;i++)
        {
            WF_with_defects_spin_up[i]=WF_permuted[i];
        }
        for(int i=0;i<number_modes;i++)
        {
            WF_permuted[i]=WF_with_defects_spin_down[permutation_array[i]];
        }
        for(int i=0;i<number_modes;i++)
        {
            WF_with_defects_spin_down[i]=WF_permuted[i];
        }
        delete[] WF_permuted;
        delete[] result_minimization;
        delete[] permutation_array;

        unitary_matrix U1(number_modes); 
        orthogonal_matrix U2(number_modes); 
        fprintf(general_log, "\n\nOptimization stage1:flat band states should be as close to the isolated defect state as possible\n");
        if(flag_unitary)
        {
            fprintf(general_log, "\n\nUnitary matrix optimization\n");
       	    double res_before_optimization=functional_distance_to_isolated<unitary_matrix> (&U1, WF0_spin_up, WF_with_defects_spin_up);
            fprintf(general_log, "functional before optimization=%.15le\nList of scalar products (row -WF isolated, column - WF with defects\n", res_before_optimization);fflush(general_log);
            print_scalar_products_after_transformation (general_log, &U1, WF0_spin_up,WF_with_defects_spin_up);
            U1.test_unitarity(general_log);

            gradient_optimization_general<unitary_matrix, wavefunction, wavefunction>(true, functional_distance_to_isolated, &U1, WF0_spin_up,WF_with_defects_spin_up);

            double res_after_optimization=functional_distance_to_isolated<unitary_matrix> (&U1, WF0_spin_up, WF_with_defects_spin_up);
            fprintf(general_log, "functional after optimization=%.15le\nList of scalar products (row -WF isolated, column - WF with defects\n", res_after_optimization);fflush(general_log);
            print_scalar_products_after_transformation (general_log, &U1, WF0_spin_up,WF_with_defects_spin_up);
            U1.test_unitarity(general_log);
        }
        else
        {
            fprintf(general_log, "\n\nOrthogonal matrix optimization\n");     
            double res_before_optimization=functional_distance_to_isolated<orthogonal_matrix> (&U2, WF0_spin_up, WF_with_defects_spin_up);
            fprintf(general_log, "functional before optimization=%.15le\nList of scalar products (row -WF isolated, column - WF with defects\n", res_before_optimization);fflush(general_log);
            print_scalar_products_after_transformation (general_log, &U2, WF0_spin_up,WF_with_defects_spin_up);
            U2.test_unitarity(general_log);

            gradient_optimization_general<orthogonal_matrix, wavefunction, wavefunction>(true, functional_distance_to_isolated, &U2, WF0_spin_up,WF_with_defects_spin_up);

            double res_after_optimization=functional_distance_to_isolated<orthogonal_matrix> (&U2, WF0_spin_up, WF_with_defects_spin_up);
            fprintf(general_log, "functional after optimization=%.15le\nList of scalar products (row -WF isolated, column - WF with defects\n", res_after_optimization);fflush(general_log);
            print_scalar_products_after_transformation (general_log, &U2, WF0_spin_up,WF_with_defects_spin_up);
            U2.test_unitarity(general_log);
        }


        if(!_flag_original_wf)
        {
            if(flag_unitary)
            {
                unitary_transformation<unitary_matrix> (WF_with_defects_spin_up, &U1);
                unitary_transformation<unitary_matrix> (WF_with_defects_spin_down, &U1);
            }
            else
            {
                unitary_transformation<orthogonal_matrix> (WF_with_defects_spin_up, &U2);
                unitary_transformation<orthogonal_matrix> (WF_with_defects_spin_down, &U2);
            }
        
  

            //next stage of the optimization process - optimization of the localization
            if(!_flag_manual_optimization)
            {
                fprintf(general_log, "\n\nOptimization stage2: maximal localization\n States before the optimization:\n");
            }
            else
            {
                fprintf(general_log, "\n\nOptimization stage2: Manual localization\n States before the optimization:\n");
            }

            fprintf(general_log, "max_coorsinates_X_Y_Z  center_coordinates_X_Y_Z spatial_dispersion center_coordinates_X_Y_Z_compensated  spatial_dispersion_compensated\n");fflush(general_log);   
            for(int count_mode=0;count_mode<number_modes;count_mode++)
            {
                cartesian_3d max_current=WF_with_defects_spin_up[count_mode]->max_coordinate();
                cartesian_3d center_current=WF_with_defects_spin_up[count_mode]->center_coordinate(false);
                double dispersion_current=WF_with_defects_spin_up[count_mode]->spatial_dispersion(false);
                cartesian_3d center_current_compensated=WF_with_defects_spin_up[count_mode]->center_coordinate();
                double dispersion_current_compensated=WF_with_defects_spin_up[count_mode]->spatial_dispersion();
                fprintf(general_log, "%.5le %.5le %.5le\t%.5le %.5le %.5le\t%.5le\t%.5le %.5le %.5le\t%.5le\n", 
                    max_current.cart_x, max_current.cart_y, max_current.cart_z,
                     center_current.cart_x, center_current.cart_y, center_current.cart_z, dispersion_current,
                       center_current_compensated.cart_x, center_current_compensated.cart_y, center_current_compensated.cart_z, dispersion_current_compensated);
                fflush(general_log);    
            }
            fprintf(general_log, "States near isolated defects:\n");
            for(int count_mode=0;count_mode<number_modes;count_mode++)
            {
                cartesian_3d max_current=WF0_spin_up[count_mode]->max_coordinate();
                cartesian_3d center_current=WF0_spin_up[count_mode]->center_coordinate(false);
                double dispersion_current=WF0_spin_up[count_mode]->spatial_dispersion(false);
                cartesian_3d center_current_compensated=WF0_spin_up[count_mode]->center_coordinate();
                double dispersion_current_compensated=WF0_spin_up[count_mode]->spatial_dispersion();
                fprintf(general_log, "%.5le %.5le %.5le\t%.5le %.5le %.5le\t%.5le\t%.5le %.5le %.5le\t%.5le\n", 
                    max_current.cart_x, max_current.cart_y, max_current.cart_z,
                     center_current.cart_x, center_current.cart_y, center_current.cart_z, dispersion_current,
                       center_current_compensated.cart_x, center_current_compensated.cart_y, center_current_compensated.cart_z, dispersion_current_compensated);
                fflush(general_log);    

            }

            if(!_flag_manual_optimization)
            {    
                if(flag_unitary)
                {
                    unitary_matrix U(number_modes);
                    fprintf(general_log, "\n\nUnitary matrix optimization\n");
                    double res_before_optimization=functional_localization<unitary_matrix>(&U, WF_with_defects_spin_up, WF_with_defects_spin_up);
                    fprintf(general_log, "functional before optimization: %.15le\n", res_before_optimization);fflush(general_log);
                    U.test_unitarity(general_log);

                    gradient_optimization_general<unitary_matrix, wavefunction, wavefunction>(true, functional_localization, &U, WF_with_defects_spin_up,WF_with_defects_spin_up);

                    double res_after_optimization=functional_localization<unitary_matrix>(&U, WF_with_defects_spin_up, WF_with_defects_spin_up);
                    fprintf(general_log, "functional after optimization: %.15le\n", res_after_optimization);fflush(general_log);
                    U.test_unitarity(general_log);
                    unitary_transformation<unitary_matrix> (WF_with_defects_spin_up,  WF0_spin_up, &U);
                    unitary_transformation<unitary_matrix> (WF_with_defects_spin_down, WF0_spin_down, &U);
                }
                else
                {
                    orthogonal_matrix U(number_modes);
                    fprintf(general_log, "\n\nOrthogonal matrix optimization\n");
                    double res_before_optimization=functional_localization<orthogonal_matrix>(&U, WF_with_defects_spin_up, WF_with_defects_spin_up);
                    fprintf(general_log, "functional before optimization: %.15le\n", res_before_optimization);fflush(general_log);
                    U.test_unitarity(general_log);

                    gradient_optimization_general<orthogonal_matrix, wavefunction, wavefunction>(true, functional_localization, &U, WF_with_defects_spin_up,WF_with_defects_spin_up);

                    double res_after_optimization=functional_localization<orthogonal_matrix>(&U, WF_with_defects_spin_up, WF_with_defects_spin_up);
                    fprintf(general_log, "functional after optimization: %.15le\n", res_after_optimization);fflush(general_log);
                    U.test_unitarity(general_log);
                    unitary_transformation<orthogonal_matrix> (WF_with_defects_spin_up,  WF0_spin_up, &U);
                    unitary_transformation<orthogonal_matrix> (WF_with_defects_spin_down, WF0_spin_down, &U);
                }
            }
            else
            {
                unitary_matrix U(number_modes);
                fprintf(general_log, "\n\nManual transformation\n");
                double res_before_optimization=functional_localization<unitary_matrix>(&U, WF_with_defects_spin_up, WF_with_defects_spin_up);
                fprintf(general_log, "functional before optimization: %.15le\n", res_before_optimization);fflush(general_log);
                FILE* file_input=fopen(_filename_U_matrix_input, "r");
                U.read_from_file(file_input);
                U.test_unitarity(general_log);
                fclose(file_input);

                
                double res_after_optimization=functional_localization<unitary_matrix>(&U, WF_with_defects_spin_up, WF_with_defects_spin_up);
                fprintf(general_log, "functional after optimization: %.15le\n", res_after_optimization);fflush(general_log);
                unitary_transformation<unitary_matrix> (WF_with_defects_spin_up,  WF0_spin_up, &U);
                unitary_transformation<unitary_matrix> (WF_with_defects_spin_down, WF0_spin_down, &U);
            }

            fprintf(general_log, "\n\nStates after the optimization:\n");
            fprintf(general_log, "max_coorsinates_X_Y_Z  center_coordinates_X_Y_Z spatial_dispersion center_coordinates_X_Y_Z_compensated  spatial_dispersion_compensated\n");fflush(general_log);   
            for(int count_mode=0;count_mode<number_modes;count_mode++)
            {
                cartesian_3d max_current=WF0_spin_up[count_mode]->max_coordinate();
                cartesian_3d center_current=WF0_spin_up[count_mode]->center_coordinate(false);
                double dispersion_current=WF0_spin_up[count_mode]->spatial_dispersion(false);
                cartesian_3d center_current_compensated=WF0_spin_up[count_mode]->center_coordinate();
                double dispersion_current_compensated=WF0_spin_up[count_mode]->spatial_dispersion();
                fprintf(general_log, "%.5le %.5le %.5le\t%.5le %.5le %.5le\t%.5le\t%.5le %.5le %.5le\t%.5le\n", 
                    max_current.cart_x, max_current.cart_y, max_current.cart_z,
                     center_current.cart_x, center_current.cart_y, center_current.cart_z, dispersion_current,
                       center_current_compensated.cart_x, center_current_compensated.cart_y, center_current_compensated.cart_z, dispersion_current_compensated);
                fflush(general_log);    

            }
        }
        else
        {
             fprintf(general_log, "\n\nNO Optimization: usage of original wavefunctions\n");
             unitary_matrix U(number_modes);//is equal to I automatically
             unitary_transformation<unitary_matrix> (WF_with_defects_spin_up,  WF0_spin_up, &U);
             unitary_transformation<unitary_matrix> (WF_with_defects_spin_down, WF0_spin_down, &U);
        }
  
        fflush(general_log);
	}
}


void zero_modes::zero_modes_output ()
{
    for(int modes_index=0;modes_index<number_modes;modes_index++)
    {
	char* filename_up=(char*) calloc(1024, sizeof(char));
	sprintf(filename_up, "zero_mode%d_spin_up.txt", modes_index);
	FILE* file_up=fopen_my(filename_up, "w");
	WF0_spin_up[modes_index]->wavefunction_output(file_up);
	fclose(file_up);
	free(filename_up);

	char* filename_down=(char*) calloc(1024, sizeof(char));
	sprintf(filename_down, "zero_mode%d_spin_down.txt", modes_index);
	FILE* file_down=fopen_my(filename_down, "w");
	WF0_spin_down[modes_index]->wavefunction_output(file_down);
	fclose(file_down);
	free(filename_down);
    }
}



