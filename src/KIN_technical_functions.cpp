#include "kinetic_theory/basic_declarations.h"


int KIN_resolution_initial=100;

int KIN_dim_eigenvector()
{
    return 2*kinetic_calculation_input.lattice->number_repeated_orbitals;
    //2 is to accomodate spin
}

double KIN_energy(double b1_share, double b2_share, int band)
{
    k_parameter* vertexes=new k_parameter[3];
    int res=get_trangle(b1_share, b2_share, band, -1,  vertexes);
    if(res==0 || res<0)
        return -10.0;
    k_parameter final_point;
    kinetic_calculation_input.lattice->momentum_coordinates(b1_share,  b2_share, &(final_point.k_x), &(final_point.k_y));
    get_parameter(&final_point, vertexes);
    delete[] vertexes;
    return final_point.parameter.re;
}

complex KIN_eigenvector(double b1_share, double b2_share, int band, int index_inside_eigenvector)
{
    k_parameter* vertexes=new k_parameter[3];
    int res=get_trangle(b1_share, b2_share, band, index_inside_eigenvector,  vertexes);
    if(res==0 || res<0)
        return -10.0;
    k_parameter final_point;
    kinetic_calculation_input.lattice->momentum_coordinates(b1_share,  b2_share, &(final_point.k_x), &(final_point.k_y));
    get_parameter(&final_point, vertexes);
    delete[] vertexes;
    return final_point.parameter;
}


void KIN_full_calc(double b1_share, double b2_share, double* energy, complex** wavefunction)
{
    gsl_matrix_complex* H_k=kinetic_calculation_input.lattice->hamiltonian_current_k(kinetic_calculation_input.list_indexes_base,  b1_share, b2_share);
   
    gsl_matrix_complex* wavefunctions=gsl_matrix_complex_calloc(KIN_dim_eigenvector(), KIN_dim_eigenvector());
    gsl_vector* spectrum=gsl_vector_calloc(KIN_dim_eigenvector());
    
    gsl_eigen_hermv_workspace* W=gsl_eigen_hermv_alloc(KIN_dim_eigenvector());
	gsl_eigen_hermv(H_k,spectrum,wavefunctions,W);
	gsl_eigen_hermv_sort(spectrum,wavefunctions,GSL_EIGEN_SORT_VAL_ASC);
	gsl_eigen_hermv_free(W);
    gsl_matrix_complex_free(H_k);

    for(int band=0; band<KIN_dim_eigenvector() ; band++)
    {
        energy[band]=gsl_vector_get(spectrum, band);
        for(int index_in_eigenvector=0; index_in_eigenvector<KIN_dim_eigenvector(); index_in_eigenvector++)
        {
            wavefunction[band][index_in_eigenvector]=complex(GSL_REAL(gsl_matrix_complex_get(wavefunctions, index_in_eigenvector, band)), 
											GSL_IMAG(gsl_matrix_complex_get(wavefunctions, index_in_eigenvector, band)));
        }
    }
   
    gsl_matrix_complex_free(wavefunctions);
    gsl_vector_free(spectrum);
}


int initiate_kinetic_theory_calculation(general_lattice* Plat, qmc_potentials_matrix* Ppot)
{
    kinetic_calculation_input.lattice=Plat;
    kinetic_calculation_input. potentials=Ppot;
    kinetic_calculation_input.T=1.0/_inverse_temperature;
     kinetic_calculation_input.list_indexes_base=Plat->zero_unit_cel_orbitals();

     kinetic_calculation_input.energies=new double*[(KIN_resolution_initial+1)*(KIN_resolution_initial+1)]; //+1 to accomodate the periodoc boundary conditions at the level of indexes, without explicitly writing them
    for(int X12=0; X12<(KIN_resolution_initial+1)*(KIN_resolution_initial+1);X12++)
         kinetic_calculation_input.energies[X12]=new double [KIN_dim_eigenvector()];
    
     kinetic_calculation_input.wavefunction_elements=new complex**[(KIN_resolution_initial+1)*(KIN_resolution_initial+1)];
    for(int X12=0; X12<(KIN_resolution_initial+1)*(KIN_resolution_initial+1); X12++)
    {
        kinetic_calculation_input.wavefunction_elements[X12]=new complex*[KIN_dim_eigenvector()];
        for(int band=0; band<KIN_dim_eigenvector();band++)
        {
             kinetic_calculation_input.wavefunction_elements[X12][band]=new complex[KIN_dim_eigenvector()];
        }
    }
    complex im1(0.0,1.0);

    double* energy_local=new double [KIN_dim_eigenvector()];
    complex** wavefunction_local=new complex* [KIN_dim_eigenvector()];
    for(int band=0; band<KIN_dim_eigenvector(); band++)
    {
        wavefunction_local[band]=new complex[KIN_dim_eigenvector()];
    }

    //initial point which sets phases for wavefunctions in the whole BZ
    {
        int X1=0, X2=0;
        KIN_full_calc(0.0,0.0, energy_local, wavefunction_local);
        for(int band=0; band<KIN_dim_eigenvector(); band++)
        {
            kinetic_calculation_input.energies[0][band]= energy_local[band];
            for(int wf_element=0; wf_element<KIN_dim_eigenvector(); wf_element++)
            {
                kinetic_calculation_input.wavefunction_elements[0][band][wf_element]=wavefunction_local[band][wf_element];
            }
        }
    }


    {
        int X2=0;
        for(int X1=1; X1<KIN_resolution_initial+1;X1++)
        {
            double b1_share=(double)X1/(double)KIN_resolution_initial;
            double b2_share=(double)X2/(double)KIN_resolution_initial;
            KIN_full_calc(b1_share, b2_share, energy_local, wavefunction_local);
            for(int band=0; band<KIN_dim_eigenvector(); band++)
            {
                kinetic_calculation_input.energies[X1*(KIN_resolution_initial+1)+X2][band]= energy_local[band];
                //definition of the phase
                double phase_corr=0.0;
                double abs_corr=0.0;
                {
                    complex previous_sc_prod=0.0;
                    int X1_prev=X1-1, X2_prev=X2;
                    for(int wf_element=0; wf_element<KIN_dim_eigenvector(); wf_element++)
                    {
                        previous_sc_prod=previous_sc_prod+ ~(kinetic_calculation_input.wavefunction_elements[X1_prev*(KIN_resolution_initial+1)+X2_prev][band][wf_element])*
                                                wavefunction_local[band][wf_element];
                        abs_corr+=fabs(wavefunction_local[band][wf_element])*fabs(wavefunction_local[band][wf_element]);
                    }
                    phase_corr=-phase(previous_sc_prod);
                    abs_corr=sqrt(abs_corr);
                }

                //storage with phase correction and modulus correction
                for(int wf_element=0; wf_element<KIN_dim_eigenvector(); wf_element++)
                {
                    kinetic_calculation_input.wavefunction_elements[X1*(KIN_resolution_initial+1)+X2][band][wf_element]=wavefunction_local[band][wf_element]*exp(im1*phase_corr)/abs_corr;
                }

            }
       }
    }
        
    //final loop over the whole BZ
    for(int X1=0; X1<KIN_resolution_initial+1;X1++)
     {
        for(int X2=1; X2<KIN_resolution_initial+1;X2++)
        {
            double b1_share=(double)X1/(double)KIN_resolution_initial;
            double b2_share=(double)X2/(double)KIN_resolution_initial;
            KIN_full_calc(b1_share, b2_share, energy_local, wavefunction_local);
            for(int band=0; band<KIN_dim_eigenvector(); band++)
            {
                kinetic_calculation_input.energies[X1*(KIN_resolution_initial+1)+X2][band]= energy_local[band];
                //definition of the phase
                double phase_corr=0.0;
                double abs_corr=0.0;
                {
                    complex previous_sc_prod=0.0;
                    int X1_prev=X1, X2_prev=X2-1;
                    for(int wf_element=0; wf_element<KIN_dim_eigenvector(); wf_element++)
                    {
                        previous_sc_prod=previous_sc_prod+ ~(kinetic_calculation_input.wavefunction_elements[X1_prev*(KIN_resolution_initial+1)+X2_prev][band][wf_element])*
                                                wavefunction_local[band][wf_element];
                        abs_corr+=fabs(wavefunction_local[band][wf_element])*fabs(wavefunction_local[band][wf_element]);
                    }
                    phase_corr=-phase(previous_sc_prod);
                    abs_corr=sqrt(abs_corr);
                }

                //storage with phase correction and modulus correction
                for(int wf_element=0; wf_element<KIN_dim_eigenvector(); wf_element++)
                {
                    kinetic_calculation_input.wavefunction_elements[X1*(KIN_resolution_initial+1)+X2][band][wf_element]=wavefunction_local[band][wf_element]*exp(im1*phase_corr)/abs_corr;
                }

            }
       }
    }


    //control output for the initialization of the data for kinetic theory
    FILE* kinetic_theory_file_control=fopen_my("kinetic_theory_control.txt", "w");
    fprintf(kinetic_theory_file_control, "#index1\tindex2\tKx\tK2\tenergy\tsc_prod_previous...\n");
    {
         for(int X1=0; X1<KIN_resolution_initial+1;X1++)
        {
        for(int X2=0; X2<KIN_resolution_initial+1;X2++)
        {
            double k_x, k_y;
            double b1_share=(double)X1/(double)KIN_resolution_initial;
            double b2_share=(double)X2/(double)KIN_resolution_initial;
		    kinetic_calculation_input.lattice->momentum_coordinates(b1_share, b2_share, &k_x, &k_y );
		    fprintf(kinetic_theory_file_control, "%d\t%d\t%.15le\t%.15le\t",X1, X2,  k_x, k_y);
            for(int band=0; band<KIN_dim_eigenvector(); band++)
            {
                fprintf(kinetic_theory_file_control, "\t\t\t%.15le\t",  kinetic_calculation_input.energies[X1*(KIN_resolution_initial+1)+X2][band]);
                complex previous_sc_prod=0.0;
                    int X1_prev, X2_prev;
                    if(X2==0)
                    {
                        X1_prev=X1-1; X2_prev=X2;
                    }
                    else
                    {
                       X1_prev=X1; X2_prev=X2-1;
                    }
                    if(!(X1==0 && X2==0))
                    {
                        for(int wf_element=0; wf_element<KIN_dim_eigenvector(); wf_element++)
                        {
                            previous_sc_prod=previous_sc_prod+ ~(kinetic_calculation_input.wavefunction_elements[X1_prev*(KIN_resolution_initial+1)+X2_prev][band][wf_element])*
                                                kinetic_calculation_input.wavefunction_elements[X1*(KIN_resolution_initial+1)+X2][band][wf_element];
                        }
                    }
                fprintf(kinetic_theory_file_control, "%.15le\t%.15le\t\t\t",  previous_sc_prod.re, previous_sc_prod.im);
            }
            fprintf(kinetic_theory_file_control, "\n");fflush(kinetic_theory_file_control);
        }
        }
    }
    fclose(kinetic_theory_file_control);


    for(int band=0; band<KIN_dim_eigenvector(); band++)
    {
       delete[]  wavefunction_local[band];
    }
    delete[] energy_local;
    delete[] wavefunction_local;

    return 1;
}


int get_trangle(double b1_share, double b2_share, int band, int element_index, k_parameter* vertexes)
{
    int X1_floor=(int) ( floor(b1_share/(1.0/(double)KIN_resolution_initial)) + 0.01);
    int X2_floor=(int) ( floor(b2_share/(1.0/(double)KIN_resolution_initial)) + 0.01);

    int X1_ceil=X1_floor+1;
    int X2_ceil=X2_floor+1;

    if(X1_floor<0 || X2_floor<0 || X1_ceil<0 || X2_ceil<0)
        return 0;

    if(X1_floor>KIN_resolution_initial || X2_floor>KIN_resolution_initial || X1_ceil>KIN_resolution_initial || X2_ceil>KIN_resolution_initial)
        return 0;

    if(band<0 || band>=KIN_dim_eigenvector())
        return -1;
    
    if(element_index<-1 || element_index>=KIN_dim_eigenvector())
        return -1;

    kinetic_calculation_input.lattice->momentum_coordinates( (double)X1_floor/(double)KIN_resolution_initial,  (double)X2_floor/(double)KIN_resolution_initial, &(vertexes[0].k_x), &(vertexes[0].k_y));
    if(element_index==-1)
            vertexes[0].parameter=kinetic_calculation_input.energies[X1_floor*(KIN_resolution_initial+1)+X2_floor][band];
    else
            vertexes[0].parameter=kinetic_calculation_input.wavefunction_elements[X1_floor*(KIN_resolution_initial+1)+X2_floor][band][element_index];
    
    if(b1_share-((double)X1_floor)* (1.0/(double)KIN_resolution_initial)>b2_share-((double)X2_floor)* (1.0/(double)KIN_resolution_initial))
    {
 
        kinetic_calculation_input.lattice->momentum_coordinates( (double)X1_ceil/(double)KIN_resolution_initial,  (double)X2_floor/(double)KIN_resolution_initial, &(vertexes[1].k_x), &(vertexes[1].k_y));
        if(element_index==-1)
            vertexes[1].parameter=kinetic_calculation_input.energies[X1_ceil*(KIN_resolution_initial+1)+X2_floor][band];
        else
            vertexes[1].parameter=kinetic_calculation_input.wavefunction_elements[X1_ceil*(KIN_resolution_initial+1)+X2_floor][band][element_index];

    }
    else
    {
   
        kinetic_calculation_input.lattice->momentum_coordinates( (double)X1_floor/(double)KIN_resolution_initial,  (double)X2_ceil/(double)KIN_resolution_initial, &(vertexes[1].k_x), &(vertexes[1].k_y));
        if(element_index==-1)
            vertexes[1].parameter=kinetic_calculation_input.energies[X1_floor*(KIN_resolution_initial+1)+X2_ceil][band];
        else
            vertexes[1].parameter=kinetic_calculation_input.wavefunction_elements[X1_floor*(KIN_resolution_initial+1)+X2_ceil][band][element_index];

    }

     kinetic_calculation_input.lattice->momentum_coordinates( (double)X1_ceil/(double)KIN_resolution_initial,  (double)X2_ceil/(double)KIN_resolution_initial, &(vertexes[2].k_x), &(vertexes[2].k_y));
     if(element_index==-1)
          vertexes[2].parameter=kinetic_calculation_input.energies[X1_ceil*(KIN_resolution_initial+1)+X2_ceil][band];
     else
          vertexes[2].parameter=kinetic_calculation_input.wavefunction_elements[X1_ceil*(KIN_resolution_initial+1)+X2_ceil][band][element_index];
    
    return 1;
}

void get_parameter(k_parameter* point, k_parameter* vertexes)
{
    double dk1_x, dk2_x, dk1_y, dk2_y;
    dk1_x=vertexes[1].k_x -  vertexes[0].k_x; 
    dk1_y=vertexes[1].k_y -  vertexes[0].k_y; 
    dk2_x=vertexes[2].k_x -  vertexes[0].k_x; 
    dk2_y=vertexes[2].k_y -  vertexes[0].k_y; 

    double det=dk2_x * dk1_y - dk2_y*dk1_x;

    double dk_x, dk_y;
    dk_x=point->k_x - vertexes[0].k_x;
    dk_y=point->k_y - vertexes[0].k_y;
    
    
    double beta=(dk_x*dk1_y - dk_y*dk1_x)/det;
    double alpha=(dk_y*dk2_x - dk_x*dk2_y)/det;

    //for check - control passed 
    /*
    double d_x_check=alpha*dk1_x + beta*dk2_x - dk_x;
    double d_y_check=alpha*dk1_y + beta*dk2_y - dk_y;
    if(fabs(d_x_check)>1.0e-8 || fabs(d_y_check)>1.0e-8)
        printf("WRONG triangulation");
    */

    point->parameter=vertexes[0].parameter + alpha* (vertexes[1].parameter -  vertexes[0].parameter) +  beta* (vertexes[2].parameter -  vertexes[0].parameter);
}


int finish_kinetic_theory_calculation()
{
    delete[]  kinetic_calculation_input.list_indexes_base;
    for(int X12=0; X12<(KIN_resolution_initial+1)*(KIN_resolution_initial+1);X12++)
         delete[] kinetic_calculation_input.energies[X12];
   
    delete[] kinetic_calculation_input.energies;

    
    for(int X12=0; X12<(KIN_resolution_initial+1)*(KIN_resolution_initial+1); X12++)
    {
        for(int band=0; band<KIN_dim_eigenvector();band++)
        {
             delete[] kinetic_calculation_input.wavefunction_elements[X12][band];
        }
        delete[] kinetic_calculation_input.wavefunction_elements[X12];
    }
    delete[] kinetic_calculation_input.wavefunction_elements;

    return 1;
}
