#include <stdlib.h>
#include "constants.h"
#include "input_output.h" 
#include "lattice.h"
#include "wavefunction.h"
#include "zero_modes.h"
#include "scattering_states.h"
#include "computational_routines.h"
#include "optimization_routines.h"
#include "flat_band_ED.h"
#include "observables/current_correlator.h"
#include "observables/operators.h"
#include "observables/operators_from_ED.h"
#ifdef   __QMC_USAGE
#include "QMC/qmc_simulation.h"
#endif
#include "kinetic_theory/basic_declarations.h"


//return 1 - there was an error, return 0 if success
int main(int argc, char ** argv)
{
	_executable_QMC_projection=true;
	FILE* general_log;
	if(!initialization(argc, argv, "general_log.txt",&general_log))
	{
		if(general_log!=NULL)
			fclose(general_log);
		return 1;
	}
	initialize_timer();

	print_parameters(general_log);
  	fflush(general_log);

	FILE* geometry_in=fopen(_geometry_description_file,"r");
	if(geometry_in==NULL)
	{
		printf("geometry file does not exist\n");
		return 1;
	}
	FILE* hoppings_in=fopen(_hoppings_description_file,"r");
	if(hoppings_in==NULL)
	{
		printf("hoppings file does not exist\n");
		return 1;
	}
	FILE* potentials_in=fopen(_potentials_description_file,"r");
	if(potentials_in==NULL)
	{
		printf("potentials file does not exist\n");
		return 1;
	}

	general_lattice S1(geometry_in, hoppings_in, potentials_in,  general_log);

	if(_test_geometry)
	{
		FILE* output_geometry=fopen_my("test_output_geometry.txt", "w");
		S1.print_lattice_geometry(output_geometry);
		fclose(output_geometry);
		FILE* output_full_list=fopen_my("test_output_full_list.txt", "w");
		S1.print_full_list(output_full_list);
		fclose(output_full_list);
		FILE* file_out_spin0=fopen_my("test_output_hoppings_spin0.txt", "w");
		FILE* file_out_spin1=fopen_my("test_output_hoppings_spin1.txt", "w");
		FILE* file_out_spin0_1=fopen_my("test_output_hoppings_spin0_1.txt", "w");
		FILE* file_out_spin1_0=fopen_my("test_output_hoppings_spin1_0.txt", "w");
		S1.print_hoppings(file_out_spin0,   file_out_spin1,   file_out_spin0_1,    file_out_spin1_0 );
		fclose(file_out_spin0);
		fclose(file_out_spin1);
		fclose(file_out_spin0_1);
		fclose(file_out_spin1_0);

		FILE* output_potentials=fopen_my("test_output_all_potentials.txt", "w");
		FILE* output_potentials_centered=fopen_my("test_output_centered_potentials.txt", "w");
		S1.print_potentials(output_potentials, output_potentials_centered);
		fclose(output_potentials);
		fclose(output_potentials_centered);

		FILE* output_potentials_kin=fopen_my("test_output_all_potentials_kin.txt", "w");
		FILE* output_potentials_centered_kin=fopen_my("test_output_centered_potentials_kin.txt", "w");
		S1.print_potentials_kin(output_potentials_kin, output_potentials_centered_kin);
		fclose(output_potentials_kin);
		fclose(output_potentials_centered_kin);

		FILE* output_additional_hoppings=fopen_my("test_output_all_add_hoppings.txt", "w");
		FILE* output_additional_hoppings_centered=fopen_my("test_output_centered_add_hoppings.txt", "w");
		S1.print_potentials_two_fermion(output_additional_hoppings, output_additional_hoppings_centered);
		fclose(output_additional_hoppings);
		fclose(output_additional_hoppings_centered);
	}
		
	if(geometry_in!=NULL)
	    fclose(geometry_in);

	if(hoppings_in!=NULL)
	    fclose(hoppings_in);

	if(potentials_in!=NULL)
	    fclose(potentials_in);
	
	if(_dry_run)
	{
		printf("==================================================\n");
 		printf("\033[1;31mSuperLattice is running in 'dry_run' MODE.\033[0m\n");
		printf("No actual computations will start.\n");
		printf("==================================================\n");
		printf("\n");
		printf("'general_log'.txt created successfully.\n");
		printf("\n");
		printf("==================================================\n");
		printf("If you see this message, your computation will most likely successfully start:\n");
		printf("There are no typos in your cmd-line flags, geometry and hopping files do exist.\n");
		printf("Consider checking 'general_log.txt' in order to verify your parameters.\n");
		printf("\n");
		printf("Turn 'dry_run'  off, by removing the '-dry_run' flag.\n");
		return 0;
	}

	//start of real calculation
	fprintf(general_log, "Spin_symmetry=%d\n",S1.spin_symmetry_detection());fflush(general_log);	
	S1.fill_hamiltonian( );
	fprintf(general_log, "Diagonalization is started\n");fflush(general_log);	
	S1.diagonalize_hamiltonian ();
	fprintf(general_log, "Diagonalization is finished\n");fflush(general_log);	

	if(_flag_only_spectrum || _compute_eigenvalues)
	{
		FILE* spectrum_output=fopen_my("spectrum.txt", "w");
		S1.spectrum_output (spectrum_output);
		fclose(spectrum_output);
	}

	if(_flag_only_spectrum || _compute_eigenstates)
	{
		FILE* wavefunctions_output=fopen_my("wavefunctions.txt", "w");
		S1.wavefunctions_output (wavefunctions_output, _energy_limit_min, _energy_limit_max);
		fclose(wavefunctions_output);
	}

	if(_dispersion_output)
	{
		FILE* dispersion_high_res=fopen_my("dispersion_high_res.txt", "w");
		S1.dispersion_output (dispersion_high_res, _dispersion_resolution, _dispersion_resolution);
		fclose(dispersion_high_res);

			FILE* dispersion_low_res=fopen_my("dispersion_lattice_points.txt", "w");
			S1.dispersion_output (dispersion_low_res, S1.N1,S1.N2);
			fclose(dispersion_low_res);
	}
	if(_compute_berry_phase)
	{
		FILE* berry_phase_res=fopen_my("berry_phase_res.txt", "w");
		if(_compute_berry_number)
		{
			fprintf(general_log, "Computation of Berry winding number with the following sublattice structure:\n");fflush(general_log);
			FILE* file_in_berry_sublats=fopen(_berry_number_file, "r");
			S1.berry_winding_number_structure=new sublattice_structure(file_in_berry_sublats);
			S1.berry_winding_number_structure->print(general_log);
			fclose(file_in_berry_sublats);
		}
		S1.berry_phase (_berry_contour_center_b1_share, _berry_contour_center_b2_share, _berry_contour_radius, berry_phase_res);
		fclose(berry_phase_res);
	}

	initiate_k_values_storage( &S1);
	print_k_values_storage(general_log);

	if(_observables_calculation)
	{
		fprintf(general_log, "TB observables with beta=%.15le\t Nt=%d\n", _inverse_temperature, _euclidean_time_Nt);
		fflush(general_log);
		
		if(_TB_corrR || _TB_corrI)
		{
			initiate_operators_observables(&TB_operators_observables, false, &S1) ;
			initiate_eq_time_operators_observables(&TB_eq_time_operators_observables, false, &S1);
		}
		else
		{
			fprintf(general_log, "No TB observables provided, end\n");fflush(general_log); return 0;
		}

		for(int count_pair_corr=0; count_pair_corr< TB_operators_observables.N_corr_irregular; count_pair_corr++)
		{
			current_correlator JJC(&S1,_inverse_temperature);
		
			bool res_jjc=JJC.prepare_for_computation(count_pair_corr);
			fprintf(general_log, "current-current correlator %d data preparation result=%d\n", count_pair_corr, res_jjc);fflush(general_log);

			if(_TB_corrI_output)
			{
				char filename_current[1024];
				sprintf(filename_current, "current_current_correlator_result%d.txt", count_pair_corr);
				FILE* file_current_output=fopen_my(filename_current, "w");
				JJC.correlator_output(_euclidean_time_Nt, file_current_output);
				fclose(file_current_output);
			}

			char filename_cond_full[1024];
			sprintf(filename_cond_full, "conductivity_full_result%d.txt", count_pair_corr);
			FILE* file_conductivity_full_output=fopen_my(filename_cond_full, "w");
			char filename_cond[1024];
			sprintf(filename_cond, "conductivity_result%d.txt", count_pair_corr);
			FILE* file_conductivity_output=fopen_my(filename_cond, "w");
			JJC.conductivity_output(_euclidean_time_Nt, file_conductivity_full_output, file_conductivity_output);
			fclose(file_conductivity_full_output);
			fclose(file_conductivity_output);
		}
		kill_operators_observables(&TB_operators_observables);
		kill_eq_time_operators_observables(&TB_eq_time_operators_observables);
	}


	if(_flag_kinetic_theory)
	{
		fprintf(general_log, "kinetic theory regime temperature=%.15le \n", 1.0/_inverse_temperature);fflush(general_log);
		qmc_potentials_matrix POT_C2_QMC;
		if(_QMC_potentialsC2)
		{
			fprintf(general_log, "Potentials C2 input\n");fflush(general_log);
			FILE* p_file_input=fopen(_QMC_potentialsC2_file, "r");
			FILE* potentials_out=fopen_my("POT_C2_QMC.txt", "w");
			FILE* potentials_out_plot=fopen_my("POT_C2_QMC_plot.txt", "w");
			bool potentials_OK_C2=POT_C2_QMC.format(p_file_input, &S1, potentials_out);
			fclose(p_file_input);
			POT_C2_QMC.print_potentials(potentials_out);
			POT_C2_QMC.print_potentials_for_plot(potentials_out_plot);
			fclose(potentials_out);
			fclose(potentials_out_plot);
			if(!potentials_OK_C2)
			{
				if(general_log!=NULL)
				{
					fprintf(general_log, "Potentials failure\n");
	    			fclose(general_log);
	    			return -1;
				}
			}
		}
		else
		{
			if(general_log!=NULL)
			{
				fprintf(general_log, "No potentials provided\n");
	    		fclose(general_log);
	    		return -1;
			}
		}
		initiate_kinetic_theory_calculation(&S1, &POT_C2_QMC);

		if(!kinetic_theory_calculation())
		{
			if(general_log!=NULL)
			{
				fprintf(general_log, "Problems in main kinetic theory function\n");
	    		fclose(general_log);
	    		return -1;
			}
		}

		print_kinetic_theory_results();
		finish_kinetic_theory_calculation();
	}


#ifdef   __QMC_USAGE
	if(_QMC_calculation)
	{
		fprintf(general_log, "QMC regime with beta=%.15le  Nt=%d _exp_H=%d\n", _inverse_temperature, _euclidean_time_Nt, _flag_exp_H);fflush(general_log);
		print_elapsed_time(general_log);

		qmc_potentials_squares POT_D_QMC; //for discrete field
		qmc_potentials_squares POT_C1_QMC; //ffor the squares-coupled continuous field
		qmc_potentials_matrix POT_C2_QMC;//for the matrix-coupled continuous field

		bool effective_TB_calculation=false;//without potentials it returns to TB calculation - for just 1 sweep

		bool potentials_OK_D=false;
		bool potentials_OK_C1=false;
		bool potentials_OK_C2=false;
		if(_QMC_potentialsD)
		{
			fprintf(general_log, "QMC potentials D input\n");fflush(general_log);
			FILE* p_file_input=fopen(_QMC_potentialsD_file, "r");
			FILE* potentials_out=fopen_my("POT_D_QMC.txt", "w");
			potentials_OK_D=POT_D_QMC.format(p_file_input, &S1, potentials_out);
			fclose(p_file_input);
			if(_test_geometry)
			{
				FILE* potentials_out_plot=fopen_my("POT_D_QMC_plot.txt", "w");
				POT_D_QMC.print_potentials(potentials_out);
				POT_D_QMC.print_potentials_for_plot(potentials_out_plot);
				fclose(potentials_out_plot);
			}
			fclose(potentials_out);
		}
		if(_QMC_potentialsC1)
		{
			fprintf(general_log, "QMC potentials C1 input\n");fflush(general_log);
			FILE* p_file_input=fopen(_QMC_potentialsC1_file, "r");
			FILE* potentials_out=fopen_my("POT_C1_QMC.txt", "w");
			potentials_OK_C1=POT_C1_QMC.format(p_file_input, &S1, potentials_out);
			fclose(p_file_input);
			if(_test_geometry)
			{
				FILE* potentials_out_plot=fopen_my("POT_C1_QMC_plot.txt", "w");
				POT_C1_QMC.print_potentials(potentials_out);
				POT_C1_QMC.print_potentials_for_plot(potentials_out_plot);
				fclose(potentials_out_plot);
			}
			fclose(potentials_out);
		}
		if(_QMC_potentialsC2)
		{
			fprintf(general_log, "QMC potentials C2 input\n");fflush(general_log);
			FILE* p_file_input=fopen(_QMC_potentialsC2_file, "r");
			FILE* potentials_out=fopen_my("POT_C2_QMC.txt", "w");
			potentials_OK_C2=POT_C2_QMC.format(p_file_input, &S1, potentials_out);
			fclose(p_file_input);
			if(_test_geometry)
			{
				FILE* potentials_out_plot=fopen_my("POT_C2_QMC_plot.txt", "w");
				POT_C2_QMC.print_potentials(potentials_out);
				POT_C2_QMC.print_potentials_for_plot(potentials_out_plot);
				fclose(potentials_out_plot);
			}
			fclose(potentials_out);
		}
		if( (!potentials_OK_D && !potentials_OK_C1 && !potentials_OK_C2) || (!_QMC_potentialsD && !_QMC_potentialsC1 && !_QMC_potentialsC2) )
		{
			if(general_log!=NULL)
			{
				fprintf(general_log, "Potentials failure: switching into regime with eactly zero C1 auxiliary fields\n");
			}
			effective_TB_calculation=true;
			_QMC_Nbins=1;
			_QMC_Nsweeps=1;

		}
		fprintf(general_log, "QMC potentials ready\n");fflush(general_log);

		qmc_lattice_base* LAT_QMC;

		if(_QMC_complex_fields)
		{
			LAT_QMC = new qmc_lattice<complex, complex>(&S1, &POT_D_QMC, &POT_C1_QMC, &POT_C2_QMC, _inverse_temperature, _euclidean_time_Nt);
		}
		else
		{
			LAT_QMC = new qmc_lattice<double, double> (&S1, &POT_D_QMC, &POT_C1_QMC, &POT_C2_QMC, _inverse_temperature, _euclidean_time_Nt);
		}
		fprintf(general_log, "QMC lattice ready\n");fflush(general_log);

		LAT_QMC->prepare_permutations();
		fprintf(general_log, "QMC data structures ready\n");fflush(general_log);

		if(_HDF5_output)
		{
#ifdef   __HDF5_USAGE			
			fprintf(general_log, "HDF5 output of bindata\n");fflush(general_log);
#else
			fprintf(general_log, "HDF5 library not linked: fallback to text output\n");fflush(general_log);
			_HDF5_output=false;
#endif
		}

		switch (_QMC_init)
		{
			case QMC_initialization::initial_conf:
			{
				FILE* init_conf_file=fopen(_QMC_init_conf_file, "r");
				complex current_phase;
				LAT_QMC->import_configuration(init_conf_file, &current_phase);
				fclose(init_conf_file);
				fprintf(general_log, "QMC initialization from initial configuration stored in %s ; phase=%.15le + I %.15le\n", _QMC_init_conf_file, current_phase.re, current_phase.im);
				fflush(general_log);
				break;
			}
			case QMC_initialization::chaos:
			{
				LAT_QMC->init_chaos(1.0,1.0);
				fprintf(general_log, "QMC initialization from random conf\n");fflush(general_log);
				break;
			}
			default:
			{
				LAT_QMC->init_vacuum();
				fprintf(general_log, "QMC initialization from vacuum\n");fflush(general_log);
				break;
			}
		}

		FILE* conf_initial=fopen_my("QMC_conf_initial.txt", "w");
		LAT_QMC->print_configuration(conf_initial);
		fclose(conf_initial);

		if(_QMC_ED_obs)
		{
			initiate_ED_operators_observables( LAT_QMC, general_log,  &POT_D_QMC, &POT_C1_QMC, &POT_C2_QMC);
		}

		{
			initiate_operators_observables(&qmc_operators_observables, true, &S1) ;
			initiate_eq_time_operators_observables(&qmc_eq_time_operators_observables, true, &S1);
		}

		if(effective_TB_calculation)
		{
			qmc_simulation QMC_bin(_QMC_Nsweeps, LAT_QMC);
			QMC_bin.set_update_type(STlocal_update_type::empty);
			QMC_bin.one_bin();
			//output average (errors must be zero)
			{
				qmc_output_setup TB_output_setup("effective_TB_results", "X", "X", "X", false,  false, output_regime::full, QMC_bin.LAT_OBS_current);	
				QMC_bin.LAT_OBS_current->data_processing_output(false, &TB_output_setup);
			}
		}
		else
		{
			FILE* import_configurations=NULL;
			qmc_observables QMC_bindata(LAT_QMC);
			qmc_observables QMC_bindata_signless(LAT_QMC);//in case if signless processing is needed

			qmc_output_setup bin_output_setup("qmc_bin_averages", "qmc_bin_plus_averages", "qmc_bin_minus_averages", "qmc_bin_signless_averages", _HDF5_output,  true, output_regime::full, &QMC_bindata);
			qmc_output_setup cumulative_output_setup("qmc_cumulative_averages", "Y", "Y", "qmc_cumulative_signless_averages", false, false, output_regime::full, &QMC_bindata);
			qmc_output_setup final_output_setup("QMC_data_output", "Z", "Z", "QMC_data_signless_output", false, false, output_regime::full, &QMC_bindata);


			if(!_QMC_import_configurations)
			{
				fprintf(general_log, "Thermalization started\n");
				print_elapsed_time(general_log);fflush(general_log);

				qmc_simulation QMC_therm(_QMC_therm_Nsweeps, LAT_QMC);
				QMC_therm.set_update_type(STlocal_update_type::STlocal_basic);
				QMC_therm.compute_observables=false;
				QMC_therm.one_bin();
			}
			else
			{
				qmc_simulation::current_id++;//to have consistent numbering of bins despite thermalization is missing
				import_configurations=fopen(_QMC_import_conf_file, "r");
				fscanf(import_configurations, "%d", &_QMC_Nbins);
				fprintf(general_log, "Nbins= %d, Configuration lists import from %s\n",_QMC_Nbins, _QMC_import_conf_file);fflush(general_log);
			}

			if(_QMC_Nsweeps%2==0 && _QMC_Nsweeps>1)
			{
				_QMC_Nsweeps--;
				fprintf(general_log, "Nsweeps was updated to %d \n", _QMC_Nsweeps);fflush(general_log);
			}
			for(int count_bins=0; count_bins<_QMC_Nbins; count_bins++)
			{
				qmc_simulation QMC_bin(_QMC_Nsweeps, LAT_QMC, &bin_output_setup);
				if(!_QMC_import_configurations)
				{
					fprintf(general_log, "bin %d started\n", count_bins+1);
					print_elapsed_time(general_log);fflush(general_log);

					QMC_bin.set_update_type(STlocal_update_type::STlocal_basic);
					QMC_bin.one_bin();
				}
				else
				{
					char current_conf_list_name[1024];
					if (fscanf(import_configurations, "%s", current_conf_list_name) == EOF) 
						break;
					FILE* current_conf_list=fopen(current_conf_list_name, "r");
					if(current_conf_list==NULL)
						break;
					fprintf(general_log, "Bin %d Configurations import from %s\n", count_bins,current_conf_list_name);fflush(general_log);
					//import of the first configuration
					QMC_bin.set_update_type(STlocal_update_type::empty);
					QMC_bin.file_for_import=current_conf_list;
					QMC_bin.one_bin();
					fclose(current_conf_list);
				}			
				QMC_bindata.rebinning(QMC_bin.LAT_OBS_current);
				if(_QMC_no_sign) //separate output for signless averages 
				{
					QMC_bindata_signless.rebinning(QMC_bin.LAT_OBS_current,sign_processing::signless);
				}

				if(!QMC_bin.output(count_bins+1))//so that 0-th bin is always spent on thermalization	
				{
					fprintf(general_log, "Failure of output bin %d\n",count_bins+1);fflush(general_log);
				}
				//output of running average
				if(count_bins>0)
				{
					QMC_bindata.data_processing_output(true,&cumulative_output_setup);
					if(_QMC_no_sign)
					{
						QMC_bindata_signless.data_processing_output(true, &cumulative_output_setup, sign_processing::signless);
					}
				}
				bin_output_setup.flush();
			}
			fprintf(general_log, "QMC finished\n");
			print_elapsed_time(general_log);fflush(general_log);

			if(_QMC_import_configurations)
				fclose(import_configurations);

			QMC_bindata.data_processing_output(true, &final_output_setup);
			if(_QMC_no_sign)
			{
				QMC_bindata_signless.data_processing_output(true,&final_output_setup, sign_processing::signless);
			}
		}

		FILE* conf_final=fopen_my("QMC_conf_final.txt", "w");
		LAT_QMC->print_configuration(conf_final);
		fclose(conf_final);

		if(_QMC_ED_obs)
		{
			 kill_ED_operators_observables();
		}

		LAT_QMC->kill_permutations();	
		fprintf(general_log, "QMC data structures memory freed\n");fflush(general_log);	

		kill_operators_observables(&qmc_operators_observables);
		kill_eq_time_operators_observables(&qmc_eq_time_operators_observables);
		delete LAT_QMC;
	}
#endif

	if (_flag_alpha_max_optimization)	
	{;//TODO replace optimization goals
//	    fprintf(general_log, "Minimization of alpha_max value\n");fflush(general_log);
//	    complex res= gradient_optimization(true, alpha_max_computation ,0.0);
//	    fprintf(general_log, "result of optimization=%.15le\t + I %.15le\n", res.re, res.im);
	}
	else if(_flag_B_optimization)
	{;//TODO replace optimization goals
//	    fprintf(general_log, "Maximization of B value at alpha=%.15le\n",_alpha_for_B_optimization);fflush(general_log);
//	    complex res= gradient_optimization(false, B_computation ,_alpha_for_B_optimization);
//	    fprintf(general_log, "result of optimization=%.15le\t + I %.15le\n", res.re, res.im);
	}
	else if(!_potentials_input_or_optimization)
	{
		if(S1.density_density_potentials_optimized.size_block<=3)
		{
	    	S1.density_density_potentials_optimized.flag_only_positive=false;
	    	S1.density_density_potentials_optimized.random_initialization_theta();
			S1.density_density_potentials_optimized.random_initialization_X();
			S1.density_density_potentials_optimized.update_potentials_array();
			theta_profile_output(general_log, &S1);
		}
	    fprintf(general_log, "Maximization of B value optimizing potentials at fixed hoppings\n");fflush(general_log);
	    S1.density_density_potentials_optimized.flag_only_positive=true;
	    S1.density_density_potentials_optimized.uniform_initialization_theta();
	    S1.density_density_potentials_optimized.random_initialization_X();
		S1.density_density_potentials_optimized.update_potentials_array();
	    double result=gradient_optimization_potentials(&S1);
	    fprintf(general_log, "resultB=%.15le\n", result);
	}
	else if(!_flag_only_spectrum)
	{
		alpha_profile_output(general_log, &S1);
		if(_full_table_C)
		{
			char table_file_name[1024];
			sprintf(table_file_name, "full_C_table_alpha%.5f.txt", _alpha_table);
			FILE* table_file=fopen_my(table_file_name, "w");
			all_C_flatband_output(&S1, _alpha_table, table_file);
			fclose(table_file);
		}

		if(_ED_calculation)
		{
			char ED_results_name[1024];
			sprintf(ED_results_name, "ED_energy_levels%.5f.txt", _alpha_ED);
			FILE* ED_results=fopen_my(ED_results_name, "w");
			//int res=exact_diagonalization_test(ED_results); //for test purposes
			exact_diagonalization(&S1, _alpha_ED, ED_results);
			fclose(ED_results);
		}

	}

	kill_k_values_storage();



	if(general_log!=NULL)
	    fclose(general_log);

    return 0;
}


