#ifndef   __SUPER_WF
#define   __SUPER_WF
#include "lattice.h"
#include "unitary.h"

#define spin_threshold 1.0e-8

class wavefunction
{
public:
	general_lattice* Plat;//pointer to the general_lattice object 
	
	complex* WFvalues;// global index of spin orbitals (vacant sites are not excluded) is used for this array 
	~wavefunction();
    	
	wavefunction(general_lattice* Plat_in=NULL, int wavefunction_index=0);//the index tells which wavefunction to input (starting in a GSL_ABS_ASC order)
	//Plat_in should have the Hamiltonian diagonalized
	//if wavefunction_index==-1 WFvalues is initialized by zero values

	void format(general_lattice* Plat_in, int wavefunction_index);
	int size(); //includes also vacant sites and both spins

	void wavefunction_output (FILE* file_out);
	double spin_up_modulus();
	double spin_down_modulus();
	int define_spin();//returns -1 if spin down, 1 if spin up and 0 if not well defined
	cartesian_3d max_coordinate();//corrdinate of site with maximum density
	cartesian_3d center_coordinate(bool compensate_boundary=true); //compensate_boundary==true means that we compensate the boundary conditions
	double spatial_dispersion(bool compensate_boundary=true);
	double sum_squared_imaginary_parts();

};

//it is assumed that global indexing is the same. 
//Since vacant sites are always included in the wavefunctions (with zero value of the wavefunction), 
//changes in Hamiltonian indexing does not affect the indexing of the elements of the wavefunctions
complex scalar_product (wavefunction* WF_left, wavefunction* WF_right);
template <typename transformation>
void unitary_transformation (wavefunction** WF_in, wavefunction** WF_out, transformation* U)//size of all arrays is defined by the size of unitary matrix
{
	U->compute_elements();
	for(int count_orbitals=0;count_orbitals<WF_in[0]->size();count_orbitals++)
	{
		for(int count_wf1=0;count_wf1<U->N;count_wf1++)
		{
			WF_out[count_wf1]->WFvalues[count_orbitals]=0.0;
			for(int count_wf2=0;count_wf2<U->N;count_wf2++)
			{
				WF_out[count_wf1]->WFvalues[count_orbitals]=WF_out[count_wf1]->WFvalues[count_orbitals]+U->elements[count_wf1][count_wf2]*WF_in[count_wf2]->WFvalues[count_orbitals];
			}		
		}
	}
};
//wavefunctions and the U matrix should be initialized beforehand
template <typename transformation>
void unitary_transformation (wavefunction** WF_in, transformation* U)
{
	U->compute_elements();

	int dimensionality=U->N;
	wavefunction* WF_current=new wavefunction[dimensionality];
	for(int count_wf=0; count_wf<dimensionality;count_wf++)
	{
		WF_current[count_wf].format(WF_in[0]->Plat, -1);
	}
	for(int count_orbitals=0;count_orbitals<WF_in[0]->size();count_orbitals++)
	{
		for(int count_wf1=0;count_wf1<U->N;count_wf1++)
		{
			WF_current[count_wf1].WFvalues[count_orbitals]=0.0;
			for(int count_wf2=0;count_wf2<U->N;count_wf2++)
			{
				WF_current[count_wf1].WFvalues[count_orbitals]=WF_current[count_wf1].WFvalues[count_orbitals]+U->elements[count_wf1][count_wf2]*WF_in[count_wf2]->WFvalues[count_orbitals];
			}		
		}
	}

	for(int count_orbitals=0;count_orbitals<WF_in[0]->size();count_orbitals++)
	{
		for(int count_wf1=0;count_wf1<U->N;count_wf1++)
		{
			WF_in[count_wf1]->WFvalues[count_orbitals]=WF_current[count_wf1].WFvalues[count_orbitals];
		}
	}
	delete[] WF_current;
};


//the same but the output replaces the input

#endif