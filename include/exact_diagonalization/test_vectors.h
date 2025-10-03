#ifndef   __ED_VT
#define   __ED_VT
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include "complex.h"
#include "constants.h"
#include "general_operator.h"
#include "general_vector_state.h"
#include "fock_space.h"
#include "lattice.h"
#include "parser_cmd_line.h"


//contains the data and operators to test hypothesis about vector states
template <class lattice_class>
class vectors_tests
{
public:

	int flag_regime;

	double phi_min;
	double phi_max;
	double phi_step;

	double theta_min;
	double theta_max;
	double theta_step;

	double phi1_out;
	double phi0_out;
	double theta_out;


	int N_evolution_steps;
	double evolution_step;

	long int target_subspace;
	general_vector_state vector_largeU;
	general_vector_state vector_zeroU;
	lattice_class* L;
	fock_space* FS;
	general_operator Nparticles0;
	general_operator DoubleOcc0;
	general_operator Spin0;

	vectors_tests(lattice_class* L_in, fock_space* FS_in, long int target_subspace_in, char* file_with_eigenvectors, FILE* file_log=NULL) 
	{
		target_subspace=target_subspace_in;
		L=L_in;
		FS=FS_in;
		if(file_log!=NULL)
		{
		    fprintf(file_log, "Input of test wavevectors from files\n"); fflush(file_log);
		}
		{
		    	char filename_zeroU[1024];
			char filename_largeU[1024];
			FILE* filenames=fopen(file_with_eigenvectors,"r"); 
	    		if(file_log!=NULL)
			{
				fprintf(file_log, "Input of technical parameters from file\n"); fflush(file_log);
			}
			fscanf(filenames, "%d",&flag_regime);
			if(flag_regime==0)
			{
				fscanf(filenames, "%le%le%le", &phi_min, &phi_max, &phi_step);
				fscanf(filenames, "%le%le%le", &theta_min, &theta_max, &theta_step);
				fscanf(filenames, "%le%le%le", &phi0_out, &phi1_out, &theta_out);
				if(file_log!=NULL)
				{
				    fprintf(file_log, "REGIME WITH modified Gutzwiller projection\n"); fflush(file_log);
				}
			}
			else if (flag_regime==1)
			{
				fscanf(filenames, "%d%le", &N_evolution_steps, &evolution_step);
				if(file_log!=NULL)
				{
				    fprintf(file_log, "REGIME WITH exp(-Hfull) projection, N_steps=%d\t step=%.15le\n", N_evolution_steps, evolution_step ); fflush(file_log);
				}
			}

			fscanf(filenames, "%s", filename_zeroU);
		    	fscanf(filenames, "%s", filename_largeU);
			if(file_log!=NULL)
			{
			    fprintf(file_log, "Zero U eigenvector is taken from: %s\n", filename_zeroU);
			    fprintf(file_log, "large U eigenvector is taken from: %s\n", filename_largeU);
			    fflush(file_log);
			}
			FILE* datafile_zeroU=fopen(filename_zeroU,"r"); 
			FILE* datafile_largeU=fopen(filename_largeU,"r"); 

			vector_largeU.restore_vector_from_file(datafile_largeU);
			vector_zeroU.restore_vector_from_file(datafile_zeroU);
			

			if(file_log!=NULL)
			{
				fprintf(file_log, "TESTS INPUT EIGENVECTORS: zeroU\n");
				fflush(file_log);
			}
			{		   
			    char filename[1024];
			    sprintf(filename,"ZeroU_Eigenstate_check.txt");
			    FILE* datafile=fopen_my(filename,"w"); 
			    vector_zeroU.print_vector_state_descending(datafile);
			    fclose(datafile);
			}
			{		   
			    char filename[1024];
			    sprintf(filename,"ZeroU_Eigenstate_check_MR.txt");
			    FILE* datafile=fopen_my(filename,"w"); 
			    vector_zeroU.print_vector_machine_read(datafile);
			    fclose(datafile);
			}

			if(file_log!=NULL)
			{
				fprintf(file_log, "TESTS INPUT EIGENVECTORS: largeU\n");
				fflush(file_log);
			}
			{		   
			    char filename[1024];
			    sprintf(filename,"LargeU_Eigenstate_check.txt");
			    FILE* datafile=fopen_my(filename,"w"); 
			    vector_largeU.print_vector_state_descending(datafile);
			    fclose(datafile);
			}
			{		   
			    char filename[1024];
			    sprintf(filename,"LargeU_Eigenstate_check_MR.txt");
			    FILE* datafile=fopen_my(filename,"w"); 
			    vector_largeU.print_vector_machine_read(datafile);
			    fclose(datafile);
			}

		}
		lat_site X=L->site(0);
		operator_create_annihilate a_spin_up=L->operator_set[L->index_operator(X,true)];
		operator_create_annihilate a_spin_down=L->operator_set[L->index_operator(X,false)];
		Nparticles0=~a_spin_up * a_spin_up;
		Spin0=~a_spin_up * a_spin_up - ~a_spin_down * a_spin_down;
		DoubleOcc0=~a_spin_up * a_spin_up*~a_spin_down * a_spin_down;
	}
	void test_energy(FILE* file_log)
	{
		if(file_log!=NULL)
		{
			fprintf(file_log, "TEST energy: zeroU\n");
			fflush(file_log);
		}
		complex tb_energy=~vector_zeroU ^ L->Htb * vector_zeroU;
		if(file_log!=NULL)
		{
			fprintf(file_log, "<O_tb|Htb|O_tb>=%.15le + I %.15le\n", tb_energy.re, tb_energy.im);
			fflush(file_log);
		}


		if(file_log!=NULL)
		{
			fprintf(file_log, "TEST energy: largeU\n");
			fflush(file_log);
		}
		complex Hfull_energy=~vector_largeU ^ L->Hfull * vector_largeU;
		if(file_log!=NULL)
		{
			fprintf(file_log, "<O_int|Hfull|O_int>=%.15le + I %.15le\n", Hfull_energy.re, Hfull_energy.im);
			fflush(file_log);
		}
		complex Hfull_energy_tb=~vector_zeroU ^ L->Hfull * vector_zeroU;
		if(file_log!=NULL)
		{
			fprintf(file_log, "<O_tb|Hfull|O_tb>=%.15le + I %.15le\n", Hfull_energy_tb.re, Hfull_energy_tb.im);
			fflush(file_log);
		}

		complex tb_norm=~vector_zeroU ^vector_zeroU;
		if(file_log!=NULL)
		{
			fprintf(file_log, "<O_tb|O_tb>=%.15le + I %.15le\n", tb_norm.re, tb_norm.im);
			fflush(file_log);
		}

		complex full_norm=~vector_largeU ^vector_largeU;
		if(file_log!=NULL)
		{
			fprintf(file_log, "<O_int|O_int>=%.15le + I %.15le\n", full_norm.re, full_norm.im);
			fflush(file_log);
		}

	}
	void test_scalar_product(FILE* file_log)
	{
		complex sc_prod=~vector_zeroU ^vector_largeU;
		if(file_log!=NULL)
		{
			fprintf(file_log, "TEST scalar product: <O_tb|O_int>=%.15le + I %.15le\n", sc_prod.re, sc_prod.im);
			fflush(file_log);
		}
	    
	}
	complex average_energy(general_vector_state* vec_in)
	{
		general_vector_state vec=*vec_in;
		return ~vec ^ L->Hfull * vec;
	}
	complex sc_prod(general_vector_state* vec_in)
	{
		general_vector_state vec=*vec_in;
		return ~vec ^vector_largeU;
	}

	double mu_up(double delta_phi, double delta_theta)//angles in units of PI
	{
		return 2.0*sin(__PI/4.0+delta_theta*__PI)*cos(__PI/4.0+delta_phi*__PI);
	}
	double mu_down(double delta_phi, double delta_theta)//angles in units of PI
	{
		return 2.0*sin(__PI/4.0+delta_theta*__PI)*sin(__PI/4.0+delta_phi*__PI);
	}
	double ksi(double delta_theta)//angles in units of PI
	{
		return sqrt(2.0)*cos(__PI/4.0+delta_theta*__PI);
	}
	general_vector_state perform_projection(double delta_phi0, double delta_phi1, double delta_theta,general_vector_state* vec_in)
	{
		general_vector_state vec_out=*vec_in;

		for(int count_site=0;count_site<L->full_number_sites;count_site++)
		{
			lat_site X=L->site(count_site);
			operator_create_annihilate a_spin_up=L->operator_set[L->index_operator(X,true)];
			operator_create_annihilate a_spin_down=L->operator_set[L->index_operator(X,false)];

			double mu_down_current;
			double mu_up_current;
			if(X.index[0]==0)
			{
				mu_up_current=mu_up(delta_phi0,delta_theta);
				mu_down_current=mu_down(delta_phi0,delta_theta);
			}
			else
			{
				mu_up_current=mu_up(delta_phi1,delta_theta);
				mu_down_current=mu_down(delta_phi1,delta_theta);
			}
			double ksi_current=ksi(delta_theta);
			general_operator Projection1=(2.0*ksi_current-mu_up_current-mu_down_current)*~a_spin_up * a_spin_up*~a_spin_down * a_spin_down 
										+ (mu_up_current-ksi_current)* ~a_spin_up * a_spin_up 
										+ (mu_down_current-ksi_current)* ~a_spin_down * a_spin_down 
										+ ksi_current  ;
			vec_out=Projection1*vec_out;
		}

		return vec_out;
	}


	general_vector_state perform_tb_projection(double delta_tau,general_vector_state* vec_in)
	{
		general_vector_state vec_out=*vec_in;
		vec_out=vec_out-delta_tau*(L->Htb*vec_out);
		return vec_out;
	}

	general_vector_state perform_U_projection(double delta_tau,general_vector_state* vec_in)
	{
		general_vector_state vec_out=*vec_in;
		vec_out=vec_out-delta_tau*(L->Hint*vec_out);
		return vec_out;
	}

	double particle_number(general_vector_state* vec_in)
	{
		general_vector_state vec=*vec_in;
		return (~vec ^ Nparticles0 * vec).re;
	}
	double double_occupancy(general_vector_state* vec_in)
	{
		general_vector_state vec=*vec_in;
		return (~vec ^ DoubleOcc0 * vec).re;
	}
	double spin(general_vector_state* vec_in)
	{
		general_vector_state vec=*vec_in;
		return (~vec ^ Spin0 * vec).re;
	}


	void test_projections(FILE* file_log)
	{
	    if(file_log!=NULL)
	    {
			fprintf(file_log, "\n\n\nSTART TEST PROJECTIONS\n");
			fflush(file_log);
	    }


//OMP PARALLELIZATION STARTS
int number_omp_threads=(int)( (theta_max-theta_min+0.1*theta_step)/theta_step)+1;
omp_set_num_threads(number_omp_threads);
#pragma omp parallel
{
	double delta_theta=theta_min+(double)(omp_get_thread_num())* theta_step;
	    {
	    	FILE* phi_table_energy;
	    	FILE* phi_table_sc_prod;
	    	FILE* phi_table_norm;
	    	FILE* double_occupancy_table;
	    	FILE* particle_number_table;
	    	FILE* spin_table;
	    		{		   
			    char filename[1024];
			    sprintf(filename,"phi_table_energy%.3le.txt",delta_theta);
			    phi_table_energy=fopen_my(filename,"w"); 
				fprintf(phi_table_energy, "#phi runs from %.15le to %.15le step %.15le\n", phi_min, phi_max, phi_step);
			}
			{		   
			    char filename[1024];
			    sprintf(filename,"phi_table_sc_prod%.3le.txt",delta_theta);
			    phi_table_sc_prod=fopen_my(filename,"w"); 
			    fprintf(phi_table_sc_prod, "#phi runs from %.15le to %.15le step %.15le\n", phi_min, phi_max, phi_step);
			}
			{		   
			    char filename[1024];
			    sprintf(filename,"phi_table_norm%.3le.txt",delta_theta);
			    phi_table_norm=fopen_my(filename,"w"); 
			    fprintf(phi_table_norm, "#phi runs from %.15le to %.15le step %.15le\n", phi_min, phi_max, phi_step);
			}


	    		{		   
			    char filename[1024];
			    sprintf(filename,"double_occupancy_site0_%.3le.txt",delta_theta);
			    double_occupancy_table=fopen_my(filename,"w"); 
				fprintf(double_occupancy_table, "#phi runs from %.15le to %.15le step %.15le\n", phi_min, phi_max, phi_step);
			}
			{		   
			    char filename[1024];
			    sprintf(filename,"particle_number_site0_%.3le.txt",delta_theta);
			    particle_number_table=fopen_my(filename,"w"); 
			    fprintf(particle_number_table, "#phi runs from %.15le to %.15le step %.15le\n", phi_min, phi_max, phi_step);
			}
			{		   
			    char filename[1024];
			    sprintf(filename,"spin_site0_%.3le.txt",delta_theta);
			    spin_table=fopen_my(filename,"w");
			    fprintf(spin_table, "#phi runs from %.15le to %.15le step %.15le\n", phi_min, phi_max, phi_step);
			}

	    	for(double delta_phi0=phi_min;delta_phi0<phi_max+phi_step*0.1;delta_phi0+=phi_step)
	    	{
	    		for(double delta_phi1=phi_min;delta_phi1<phi_max+phi_step*0.1;delta_phi1+=phi_step)
	    		{
	    			general_vector_state vec_projection;
				vec_projection=perform_projection(delta_phi0, delta_phi1, delta_theta,&vector_zeroU);

	    			double norm_test=fabs(~vec_projection ^ vec_projection);
	    			vec_projection=sqrt(1.0/norm_test)*vec_projection;

	    			complex energy_test=average_energy(&vec_projection);
	    			complex sc_prod_test=sc_prod(&vec_projection);
	    			double particle_number_current=particle_number(&vec_projection);
					double double_occupancy_current=double_occupancy(&vec_projection);
					double spin_current=spin(&vec_projection);


				if(fabs(delta_theta-theta_out)<1.0e-10 && fabs(delta_phi0-phi0_out)<1.0e-10  && fabs(delta_phi1-phi1_out)<1.0e-10)
				{
				    fprintf(file_log, "SELECTED PROJECTION: theta=%.15le  phi0=%.15le   phi1=%.15le\n", delta_theta,delta_phi0, delta_phi1);
				    {		   
					    char filename[1024];
					    sprintf(filename,"selected_projection.txt");
					    FILE* datafile=fopen_my(filename,"w"); 
					    vec_projection.print_vector_state_descending(datafile);
					    fclose(datafile);
				    }
				    {		   
					    char filename[1024];
					    sprintf(filename,"selected_projection_MR.txt");
					    FILE* datafile=fopen_my(filename,"w"); 
					    vec_projection.print_vector_machine_read(datafile);
					    fclose(datafile);
				    }
				}
	    			fprintf(phi_table_energy, "%.15le\t", energy_test.re);
	    			fprintf(phi_table_sc_prod, "%.15le\t", fabs(sc_prod_test));
	    			fprintf(phi_table_norm, "%.15le\t", norm_test);
	    			fflush(phi_table_energy);
	    			fflush(phi_table_sc_prod);
	    			fflush(phi_table_norm);
	    			
	    			fprintf(double_occupancy_table, "%.15le\t", double_occupancy_current);
	    			fprintf(particle_number_table, "%.15le\t", particle_number_current);
	    			fprintf(spin_table, "%.15le\t", spin_current);
	    			fflush(double_occupancy_table);
	    			fflush(particle_number_table);
	    			fflush(spin_table);
	    		}	    	
	    		fprintf(phi_table_energy, "\n");
	    		fprintf(phi_table_sc_prod, "\n");
	    		fprintf(phi_table_norm, "\n");

	    		fprintf(double_occupancy_table, "\n");
	    		fprintf(particle_number_table, "\n");
	    		fprintf(spin_table, "\n");
	    	}
	    	fclose(phi_table_energy);
	    	fclose(phi_table_sc_prod);
	    	fclose(phi_table_norm);

			fclose(double_occupancy_table);
	    	fclose(particle_number_table);
	    	fclose(spin_table);

	    }
}
//OMP PARALLELIZATION ENDS

	}


	void evolution_projections(FILE* file_log)
	{
	    if(file_log!=NULL)
	    {
			fprintf(file_log, "\n\n\nSTART EVOLUTION PROJECTIONS\n");
			fflush(file_log);
	    }

	    FILE* general_table;
	    {		   
		char filename[1024];
		sprintf(filename,"evolution_table.txt");
		general_table=fopen_my(filename,"w"); 
		fprintf(general_table, "#energy  sc_prod  norm_test     double_occupancy    particle_number       spin\n");fflush(general_table);
	    }

	    general_vector_state vec_projection=vector_zeroU;
	    for(int count_steps=0; count_steps<N_evolution_steps;count_steps++)
	    {
			fprintf(file_log,"\n\n\n\nEVOLUTION STEP  %d \n", count_steps);fflush(file_log);

	    		FILE* vector_output;
	    		FILE* vector_output_machine_read;
	    		{		   
			    char filename[1024];
			    sprintf(filename,"vector_evoluiton%d.txt",count_steps);
			    vector_output=fopen_my(filename,"w"); 
			}
	    		{		   
			    char filename[1024];
			    sprintf(filename,"vector_evoluiton_m_read%d.txt",count_steps);
			    vector_output_machine_read=fopen_my(filename,"w"); 
			}

	    		vec_projection=perform_tb_projection(evolution_step, &vec_projection);
			fprintf(file_log,"TB projection\n");fflush(file_log);

	    		vec_projection=perform_U_projection(evolution_step, &vec_projection);
			fprintf(file_log,"Hint projection\n");fflush(file_log);

	    		double norm_test=fabs(~vec_projection ^ vec_projection);
	    		vec_projection=sqrt(1.0/norm_test)*vec_projection;

	    		complex energy_test=average_energy(&vec_projection);
	    		complex sc_prod_test=sc_prod(&vec_projection);
	    		double particle_number_current=particle_number(&vec_projection);
			double double_occupancy_current=double_occupancy(&vec_projection);
			double spin_current=spin(&vec_projection);


			vec_projection.print_vector_state_descending(vector_output);
			vec_projection.print_vector_machine_read(vector_output_machine_read);

			fclose(vector_output);
			fclose(vector_output_machine_read);

	    		fprintf(file_log, "energy=%.15le\n", energy_test.re);
	    		fprintf(file_log, "scalar_product=%.15le\n", fabs(sc_prod_test));
	    		fprintf(file_log, "norm_after_projection=%.15le\n", norm_test);
	    			
	    		fprintf(file_log, "double occupancy%.15le\n", double_occupancy_current);
	    		fprintf(file_log, "particle number=%.15le\n", particle_number_current);
	    		fprintf(file_log, "spin=%.15le\n", spin_current);
			
			fprintf(general_table, "%.15le\t%.15le\t%.15le\t%.15le\t%.15le\t%.15le\n", energy_test.re, fabs(sc_prod_test), norm_test,
					double_occupancy_current,particle_number_current , spin_current); fflush(general_table);
	    	}	    	

	    fclose(general_table);
	}




	~vectors_tests()
	{
	}
};



#endif