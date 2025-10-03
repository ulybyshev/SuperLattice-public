#ifndef   __SUPER_PT
#define   __SUPER_PT
#include <stdlib.h>
#include <stdio.h>
#include <iostream>
#include <fstream>
#include <gsl/gsl_complex.h>
#include <gsl/gsl_complex_math.h>
#include <gsl/gsl_block.h>
#include <gsl/gsl_vector.h>
#include <gsl/gsl_matrix.h>
#include <gsl/gsl_permutation.h>
#include <gsl/gsl_eigen.h>
#include <gsl/gsl_sort_vector.h>
#include <gsl/gsl_blas.h>
#include <gsl/gsl_linalg.h>
#include <time.h>   
#include "constants.h"
#include "complex.h"

/*
for charge-charge and spin3-spin3 interaction the following convention is assumed:
H_int=0.5*sum_{x,y} UQ_{xy} q_x q_y + 0.5*sum_{x,y} US_{xy} s3_x s3_y 
for squared kinetic energy interaction the following convention is assumed:
H_int=sum_{unique links} UK_{link} K_link*K_link + sum_{unique pair of links} UK_{link1 link2} (K_link1*K_link2 + K_link2*K_link1)
*/


struct  potential_connection //for charge-charge interaction and spin-spin interaction
{
    int index1;
    int index2;//full lattice indexes of the two ends of the current connection (indexes of spin up orbitals, spin down is not taken into account)
    double potential_Q;// charge-charge potential at current connection
    double potential_S;// spin_3-spin_3 potential at current connection - taken into account only in non-diagonal links (between sites)
};



struct  two_fermion_connection //for additional hoppings
{
    int index1;
    int index2;//full lattice indexes of the two ends of the current connection (indexes of spin up orbitals, spin down is not taken into account)
   	complex hopping;// hopping for current link
};

struct  kinetic_connection //for squared kinetic interaction
{
    int Aindex1;
    int Aindex2;//full lattice indexes of the two ends of the first link (indexes of spin up orbitals, spin down is not taken into account)
 
    int Bindex1;
    int Bindex2;//full lattice indexes of the two ends of the second link (indexes of spin up orbitals, spin down is not taken into account)
 
    double potential;// potential at current K_a K_b term
};
 //the only need from some_lattice object is to provide indexing function index_spin_orbital(dir1, dir2, index_in_cell,spin);
class potentials
{
private:
    bool flag_initiated_potential;
    int add_potential_connection(int index1_in, int index2_in, double potential_in_Q, double potential_in_S);
    bool flag_initiated_kinetic;
    int add_kinetic_connection(int Aindex1_in, int Aindex2_in,int Bindex1_in, int Bindex2_in, double potential_in);
    bool flag_initiated_two_fermion;
    int add_two_fermion_connection(int index1_in, int index2_in, complex hopping_in);
    // checks whether the suggested potential link exists in the array. If yes - returns 0, if no - returns 1 and adds the link in the end of the array, adjusting its size
public:
    int number_potential_links;
    potential_connection* potential_links_array;
    int number_two_fermion_links;
    two_fermion_connection* two_fermion_links_array;
    int number_kinetic_links;
    kinetic_connection* kinetic_links_array;
    potentials();
    ~potentials();
	template <class some_lattice>
	friend void initialization_from_file(FILE* potentials_in, potentials* potentials_to_update, some_lattice* Plat)//erase previous data and starts to fill the arrray from scratch
	{
		{//potential links
			delete[] potentials_to_update->potential_links_array;
			potentials_to_update->number_potential_links=1;
    		potentials_to_update->potential_links_array=new potential_connection[potentials_to_update->number_potential_links];
			potentials_to_update->potential_links_array[0].potential_Q=0.0;
			potentials_to_update->potential_links_array[0].potential_S=0.0;
			potentials_to_update->potential_links_array[0].index1=0;
			potentials_to_update->potential_links_array[0].index2=0;
			potentials_to_update->flag_initiated_potential=false;
			int number_repeated_potentials;	    
	    	fscanf(potentials_in, "%d", &number_repeated_potentials);
	    	for(int count_repeated_potentials=0;count_repeated_potentials<number_repeated_potentials;count_repeated_potentials++)
	    	{
				int buffer, index_start, deltaX, deltaY, index_stop;
				double current_potential_Q;
				double current_potential_S;
				fscanf(potentials_in, "%d%d%d%d%d%le%le", &buffer, &index_start, &deltaX, &deltaY, &index_stop, &current_potential_Q, &current_potential_S);
				for(int dir1=0; dir1<Plat->N1; dir1++)
				for(int dir2=0; dir2<Plat->N2; dir2++)
				{
				    int full_index_start=Plat->index_spin_orbital(dir1, dir2, index_start,true);
				    int full_index_stop=Plat->index_spin_orbital((dir1+deltaX+Plat->N1)%Plat->N1, (dir2+deltaY+Plat->N2)%Plat->N2, index_stop,true);
				    potentials_to_update->add_potential_connection(full_index_start, full_index_stop, _potentials_rescale*current_potential_Q,_potentials_rescale*current_potential_S );
				}
	   		}

	  		int number_special_potentials;	    
	   		fscanf(potentials_in, "%d", &number_special_potentials);
	 		for(int count_special_potentials=0;count_special_potentials<number_special_potentials;count_special_potentials++)
			{
				int buffer, Xstart, Ystart, index_start, deltaX, deltaY, index_stop;
				double current_potential_Q;
				double current_potential_S;
				fscanf(potentials_in, "%d%d%d%d%d%d%d%le%le", &buffer, &Xstart, &Ystart,  &index_start, &deltaX, &deltaY, &index_stop, &current_potential_Q, &current_potential_S);
				{
		    		int full_index_start=Plat->index_spin_orbital(Xstart, Ystart, index_start,true);
		    		int full_index_stop=Plat->index_spin_orbital((Xstart+deltaX+Plat->N1)%Plat->N1, (Ystart+deltaY+Plat->N2)%Plat->N2, index_stop,true);
		    		potentials_to_update->add_potential_connection(full_index_start, full_index_stop, _potentials_rescale*current_potential_Q,_potentials_rescale*current_potential_S);
				}
	    	}
		}
		
		{//kinetic links
			delete[] potentials_to_update->kinetic_links_array;
			potentials_to_update->number_kinetic_links=1;
    		potentials_to_update->kinetic_links_array=new kinetic_connection[potentials_to_update->number_kinetic_links];
			potentials_to_update->kinetic_links_array[0].potential=0.0;
			potentials_to_update->kinetic_links_array[0].Aindex1=0;
			potentials_to_update->kinetic_links_array[0].Aindex2=0;
			potentials_to_update->kinetic_links_array[0].Bindex1=0;
			potentials_to_update->kinetic_links_array[0].Bindex2=0;

			potentials_to_update->flag_initiated_kinetic=false;
			potentials_to_update->flag_initiated_two_fermion=false;
			int number_repeated_potentials;	    
	    	if(fscanf(potentials_in, "%d", &number_repeated_potentials)!=EOF)
	    	{	
	    	for(int count_repeated_potentials=0;count_repeated_potentials<number_repeated_potentials;count_repeated_potentials++)
	    	{
				int buffer, Aindex_start, AdeltaX, AdeltaY, Aindex_stop;
				int Bshift_startX, Bshift_startY, Bindex_start, BdeltaX, BdeltaY, Bindex_stop;
				double current_potential;
				fscanf(potentials_in, "%d", &buffer);
				if(buffer>0)
				{
					fscanf(potentials_in, "%d%d%d%d", &Aindex_start, &AdeltaX, &AdeltaY, &Aindex_stop);
					fscanf(potentials_in, "%d%d%d%d%d%d%le", &Bshift_startX, &Bshift_startY, &Bindex_start, &BdeltaX, &BdeltaY, &Bindex_stop, &current_potential);
					for(int dir1=0; dir1<Plat->N1; dir1++)
					for(int dir2=0; dir2<Plat->N2; dir2++)
					{
				    	int Afull_index_start=Plat->index_spin_orbital(dir1, dir2, Aindex_start,true);
				    	int Afull_index_stop=Plat->index_spin_orbital((dir1+AdeltaX+Plat->N1)%Plat->N1, (dir2+AdeltaY+Plat->N2)%Plat->N2, Aindex_stop,true);
				    
				    	int Bfull_index_start=Plat->index_spin_orbital((dir1+Bshift_startX+Plat->N1)%Plat->N1, (dir2+Bshift_startY+Plat->N2)%Plat->N2, Bindex_start,true);
				    	int Bfull_index_stop=Plat->index_spin_orbital((dir1+Bshift_startX + BdeltaX +Plat->N1)%Plat->N1, (dir2+Bshift_startY+ BdeltaY+Plat->N2)%Plat->N2, Bindex_stop,true);

				    	potentials_to_update->add_kinetic_connection(Afull_index_start, Afull_index_stop, Bfull_index_start, Bfull_index_stop, _potentials_rescale*current_potential);
					}
				}
				else
				{
					double current_hopping_re, current_hopping_im;
					fscanf(potentials_in, "%d%d%d%d%le%le", &Aindex_start, &AdeltaX, &AdeltaY, &Aindex_stop, &current_hopping_re, &current_hopping_im);
					for(int dir1=0; dir1<Plat->N1; dir1++)
					for(int dir2=0; dir2<Plat->N2; dir2++)
					{
				    	int Afull_index_start=Plat->index_spin_orbital(dir1, dir2, Aindex_start,true);
				    	int Afull_index_stop=Plat->index_spin_orbital((dir1+AdeltaX+Plat->N1)%Plat->N1, (dir2+AdeltaY+Plat->N2)%Plat->N2, Aindex_stop,true);
				    
				    	potentials_to_update->add_two_fermion_connection(Afull_index_start, Afull_index_stop, complex(_potentials_rescale*current_hopping_re, _potentials_rescale*current_hopping_im));
					}
				}


	   		}

	  		int number_special_potentials;	    
	   		fscanf(potentials_in, "%d", &number_special_potentials);
	 		for(int count_special_potentials=0;count_special_potentials<number_special_potentials;count_special_potentials++)
			{
				int buffer, XstartA, YstartA, Aindex_start, AdeltaX, AdeltaY, Aindex_stop;
				int XstartB, YstartB, Bindex_start, BdeltaX, BdeltaY, Bindex_stop;
				double current_potential;
				
				fscanf(potentials_in, "%d", &buffer);
				if(buffer>0)
				{
					fscanf(potentials_in, "%d%d%d%d%d%d", &XstartA, &YstartA,  &Aindex_start, &AdeltaX, &AdeltaY, &Aindex_stop);
					fscanf(potentials_in, "%d%d%d%d%d%d%le", &XstartB, &YstartB,  &Bindex_start, &BdeltaX, &BdeltaY, &Bindex_stop, &current_potential);
					{
		    			int Afull_index_start=Plat->index_spin_orbital(XstartA, YstartA, Aindex_start,true);
		    			int Afull_index_stop=Plat->index_spin_orbital((XstartA+AdeltaX+Plat->N1)%Plat->N1, (YstartA+AdeltaY+Plat->N2)%Plat->N2, Aindex_stop,true);
		    			int Bfull_index_start=Plat->index_spin_orbital(XstartB, YstartB, Bindex_start,true);
		    			int Bfull_index_stop=Plat->index_spin_orbital((XstartB+BdeltaX+Plat->N1)%Plat->N1, (YstartB+BdeltaY+Plat->N2)%Plat->N2, Bindex_stop,true);
		    			potentials_to_update->add_kinetic_connection(Afull_index_start, Afull_index_stop, Bfull_index_start, Bfull_index_stop, _potentials_rescale*current_potential);
					}
				}
				else
				{
					double current_hopping_re, current_hopping_im;
					fscanf(potentials_in, "%d%d%d%d%d%d", &XstartA, &YstartA,  &Aindex_start, &AdeltaX, &AdeltaY, &Aindex_stop);
					fscanf(potentials_in, "%le%le", &current_hopping_re, &current_hopping_im);
					{
		    			int Afull_index_start=Plat->index_spin_orbital(XstartA, YstartA, Aindex_start,true);
		    			int Afull_index_stop=Plat->index_spin_orbital((XstartA+AdeltaX+Plat->N1)%Plat->N1, (YstartA+AdeltaY+Plat->N2)%Plat->N2, Aindex_stop,true);
				    	potentials_to_update->add_two_fermion_connection(Afull_index_start, Afull_index_stop, complex(_potentials_rescale*current_hopping_re, _potentials_rescale*current_hopping_im));
					}

				}
	    	}
	    	}
	    	else
			{
				potentials_to_update->number_kinetic_links=0;
				if(potentials_to_update->flag_initiated_two_fermion==false)
					potentials_to_update->number_two_fermion_links=0;
			}	
		}
		

	};
};

class potentials_optimization: public potentials //only works for charge-charge interactions
{
	private:
	int** global_indexes; //first index - index_block, the second index index - index inside matrix. Contains global indexes of lattice orbitals(spin up only) to
	//convert positively defined matrix of potentials into actual array of potentials
	gsl_matrix* U;//positively defined matrix of potentials; size_block X size_block matrix
	gsl_matrix* X;//skew-symmetric matrix used for Caley decomposition; size_block X size_block matrix
	gsl_matrix* V;//orthogonal matrix obtained from X



	void compute_U(bool flag_V_computed=false);//uses X matrix and lambda_array to compute U matrix
	//flag_V_computed==false meaning that we need to compute V from scratch, otherwise use previous V (used if only lambdas were updated)
	void compute_X_lambda(bool flag_compute_only_lambda=false);//uses X parameters to compute X matrix
	//flag==true - meanung that only lambdas should be updated


	public:
	int size_block;
	int Nblocks;
	potentials_optimization();
	~potentials_optimization(); 
	void update_potentials_array(bool flag_V_computed=false);//uses matrix U tp update the array of potential links
	//flag_V_computed==false meaning that we need to compute V from scratch, otherwise use previous V (used if only lambdas were updated)
	void random_initialization_theta();//lambdas are initialized by random numbers from 0 to 1
	void uniform_initialization_theta();
	void uniform_initialization_X();
	void random_initialization_X();//X elements are initialized by random numbers from -10 to 10
	void test_output(FILE* file_out);//performs output of all matrixes and parameters
	double* lambda;//array of square roots eigenvalues of U: i-th eigenvalues is equal to lambda_i squared; the size of the array is size_block
	double* X_parameters;// array of parameters defining real skew-symmetric matrix X (size_block)*(size_block-1)/2
	double* theta_parameters;// array of parameters defining lambdas in hyperspherical coordinates (size_block-1)
	double R=1.0;//radius for hyperspherical coordinates

	double flag_only_positive=false;//forces all eigenvalues of potential matrix to be positive 

	template <class some_lattice>
	friend void init_table_sites(FILE* table_in, potentials_optimization* potentials_to_update, some_lattice* Plat)
	{
	//initialization from scratch - previous data is removed
		free(potentials_to_update->lambda);
		free(potentials_to_update->X_parameters);
		free(potentials_to_update->theta_parameters);
		for(int count_blocks=0;count_blocks<potentials_to_update->Nblocks;count_blocks++)
		{
	 		free(potentials_to_update->global_indexes[count_blocks]);
		}
		delete [] potentials_to_update->global_indexes;
		gsl_matrix_free(potentials_to_update->U);
		gsl_matrix_free(potentials_to_update->V);
		gsl_matrix_free(potentials_to_update->X);

		fscanf(table_in, "%d", &(potentials_to_update->Nblocks));
		fscanf(table_in, "%d", &(potentials_to_update->size_block));
		potentials_to_update->lambda=(double*) calloc(potentials_to_update->size_block, sizeof(double));
		potentials_to_update->X_parameters=(double*) calloc(potentials_to_update->size_block*(potentials_to_update->size_block-1)/2, sizeof(double));
		potentials_to_update->theta_parameters=(double*) calloc(potentials_to_update->size_block-1, sizeof(double));
		potentials_to_update->global_indexes=new int*[potentials_to_update->Nblocks];
		for(int count_blocks=0;count_blocks<potentials_to_update->Nblocks;count_blocks++)
		{
	 		potentials_to_update->global_indexes[count_blocks]=(int*) calloc(potentials_to_update->size_block, sizeof(int));
		}
		potentials_to_update->U=gsl_matrix_calloc(potentials_to_update->size_block, potentials_to_update->size_block);
		potentials_to_update->V=gsl_matrix_calloc(potentials_to_update->size_block, potentials_to_update->size_block);
		potentials_to_update->X=gsl_matrix_calloc(potentials_to_update->size_block, potentials_to_update->size_block);

		for(int index_in_block=0; index_in_block<potentials_to_update->size_block;index_in_block++)
		{
		for(int count_blocks=0;count_blocks<potentials_to_update->Nblocks;count_blocks++)
		{
			int dir1, dir2, index_inside_cell;
			fscanf(table_in, "%d%d%d", &dir1, &dir2, &index_inside_cell);
			potentials_to_update->global_indexes[count_blocks][index_in_block]=Plat->index_spin_orbital(dir1, dir2, index_inside_cell,true);
		}
		}
		srand (time(NULL));
	};


};

#endif