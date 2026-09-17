#ifndef   __SUPER_LAT
#define   __SUPER_LAT
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include "complex.h"
#include "constants.h"
#include "spin_orbital.h"
#include "potentials.h"
#include "QMC/dense_matrix_blas.h"
#include <gsl/gsl_complex.h>
#include <gsl/gsl_complex_math.h>
#include <gsl/gsl_block.h>
#include <gsl/gsl_vector.h>
#include <gsl/gsl_matrix.h>
#include <gsl/gsl_permutation.h>
#include <gsl/gsl_linalg.h>
#include <gsl/gsl_eigen.h>
#include <gsl/gsl_sort_vector.h>


//sublattice structure of lattice -nneded to compute Berry winding number
class sublattice_structure //if the whole lattice is divided into two sublattices
{
	public:
	int sublat_size;//number of sites in one unit cell in one sublattice, includes also spin degrees of freedom,
	// so if one wants to compute berry winding number taking into spin - sublat_size should be 2*number of spatial sutes in sublattice
	int* sublat1_sites;//spatial sites in one sublattice
	bool* sublat1_spins;//corresponding spins

	int* sublat2_sites;//spatial sites in another sublattice
	bool* sublat2_spins;//corresponding spins

	sublattice_structure(FILE* file_in=NULL)
	{
		/*
		file format

		sublat_size
		spin site
		spin site 

		.
		. (sublattice 1)
		.

		same for sublattice2
		*/
		if(file_in==NULL)
		{
			sublat_size=0;
		}
		else
		{
			fscanf(file_in, "%d", &sublat_size);
		}
		sublat1_sites=new int [sublat_size];
		sublat1_spins=new bool [sublat_size];
		sublat2_sites=new int [sublat_size];
		sublat2_spins=new bool [sublat_size];

		if(file_in!=NULL)
		{
			for(int count_sublat=0; count_sublat<sublat_size; count_sublat++)
			{
				fscanf(file_in, "%d %d", &(sublat1_spins[count_sublat]),&(sublat1_sites[count_sublat]));
			}
			for(int count_sublat=0; count_sublat<sublat_size; count_sublat++)
			{
				fscanf(file_in, "%d %d", &(sublat2_spins[count_sublat]),&(sublat2_sites[count_sublat]));
			}
		}
	}
	~sublattice_structure()
	{
		delete[] sublat1_sites;
		delete[] sublat1_spins;
		delete[] sublat2_sites;
		delete[] sublat2_spins;
	}
	void print(FILE* file_out)
	{
		fprintf(file_out, "%d\n", sublat_size);
			for(int count_sublat=0; count_sublat<sublat_size; count_sublat++)
			{
				fprintf(file_out, "%d %d\n", (sublat1_spins[count_sublat]),(sublat1_sites[count_sublat]));
			}
			fprintf(file_out, "\n");
			for(int count_sublat=0; count_sublat<sublat_size; count_sublat++)
			{
				fprintf(file_out, "%d %d\n", (sublat2_spins[count_sublat]),(sublat2_sites[count_sublat]));
			}
	}
};

class general_lattice
{
public:
	int N1;//lattice sizes
	int N2;

	double a1x,a1y,a1z;//lattice unit vectors, cartesian coordinates
	double a2x,a2y,a2z;
	double a3x,a3y,a3z;

	double b1x, b1y; //reciprocal lattice vectors
	double b2x, b2y;

	int number_repeated_orbitals;//number of orbitals, repeated within each cell  (spin is not taken into account)
	int number_repeated_hoppings;//number of hoppings, repeated within each cell 
	int number_special_hoppings;//number of irregular hoppings

	int number_cells_with_adatoms;//number of unit cells containing at least one adatom 
	//does not take into account spin
	int number_vacancies;
	int number_adatoms;

	int total_number_orbitals;//total number of orbitals (spin is not taken into account)

	spin_orbital* array_of_spin_orbitals;//full 1D array of spin orbitals
	//spin convention: first total_number_orbitals are spin_up (spin variable=true), all remaining are spin down (spin variable is false)
	potentials* potentials_to_use;
	potentials all_potentials_base;
	potentials_optimization density_density_potentials_optimized;
	
	//for fast search or orbitals using theoir coordinates
	int**** index_orbitals_array;

	//for fast search using hamiltonian index
	int* index_orbitals_ham_array;
	
	gsl_matrix_complex* Hamiltonian;
	gsl_vector* spectrum;
	gsl_matrix_complex* wavefunctions;

	sublattice_structure* berry_winding_number_structure;//optional for berry winding number calculation
	
	general_lattice(FILE* geometry_in, FILE* hoppings_in, FILE* potentials_in, FILE* general_log);
	//no copy-constructor: only pointers should be passed as functions' arguments
	~general_lattice();

    int rearrange_hamiltonian_indexes(); //returns size of Hamiltonian taking into account vacancies and taking into account spin
	int index_spin_orbital_initial(int x_coordinate, int y_coordinate, int index_inside_cell, bool spin);//return index of spin orbital in the fill 1D array of orbitals
	//using blind search through orbitals
	int index_spin_orbital(int x_coordinate, int y_coordinate, int index_inside_cell, bool spin) const;//return index of spin orbital in the fill 1D array of orbitals
	//using array index_orbitals_array
	int index_spin_orbital_initial(int hamiltonian_index);//return index of spin orbital in the fill 1D array of orbitals
	//using blind search
	int index_spin_orbital(int hamiltonian_index) const;//return index of spin orbital in the fill 1D array of orbitals
	//using array index_orbitals_ham_array


	void index_orbitals_array_filling();
	void index_orbitals_array_killing();

	void index_orbitals_ham_array_filling(int hamiltonian_size);//hamiltonian size should take into account vacancies and spin
	void index_orbitals_ham_array_killing();

	void fill_hamiltonian ();
	void diagonalize_hamiltonian ();
	//after it, the spectrum vector (and corresponding matrix for wavefunctions) 
	//contains the energy levels in ascending order (for their absolute value)
	//if spin_symmetry is detected, each spin-down wavefunctions for same energy level
	//  are in the spectrum directly afte rcorresponding spin-up wavefunction

	//specifically for QMC and calculation of observables in case of explicit spin symmetry
	void spin_up_hamiltonian (gsl_matrix_complex* Hamiltonian_one_spin);
	void spin_full_hamiltonian (gsl_matrix_complex* Hamiltonian_full_spin);
	void spin_down_hamiltonian (gsl_matrix_complex* Hamiltonian_one_spin);
	void spin_up_wavefunctions (gsl_matrix_complex* wavefunctions_one_spin, gsl_vector* spectrum_one_spin);//assumes that the wavefunctions are already ready in corresponding array

	void print_lattice_geometry(FILE* file_out=NULL);
	void print_full_list(FILE* file_out=NULL);
	void print_hoppings(FILE* file_out_spin0, FILE* file_out_spin1, FILE* file_out_spin0_1,  FILE* file_out_spin1_0 );
	void print_hoppings_for_reuse(FILE* file_out_hoppings);
	void print_potentials(FILE* file_out_potentials_all, FILE* file_out_potentials_special);
	void print_potentials_kin(FILE* file_out_potentials_all, FILE* file_out_potentials_special);
	void print_potentials_two_fermion(FILE* file_out_potentials_all, FILE* file_out_potentials_special);
	void print_potentials_machine_read(FILE* file_out_potentials_all);
	
	void spectrum_output (FILE* file_out);//output of spectrum and ground state energy taking into account Fermi-Dirac distribution 
	void dispersion_output (FILE* file_out, int n_points1, int n_points2);//output of dispersion relation (lattice defects are ignored) with resolution defined by n_pointsI in each direction
	void dispersion_point (const double b1_share, const double b2_share, gsl_vector* current_spectrum, gsl_matrix_complex* current_wavefunctions, int* list_indexes_base=NULL );//one point in dispersion relation
	//int* list_indexes_base=zero_unit_cel_orbitals();
	void berry_phase (const double center_b1_share, const double center_b2_share,const double radius, FILE* file_out);//computation of berrry phase along the contour centered at b_share with radius in BZ


	//for dispersion output: formation of the list of orbitals in zero unit cell(memory should be deleted afterwards)
	int* zero_unit_cel_orbitals();
	gsl_matrix_complex* hamiltonian_current_k(int* list_indexes_base, double k1_share, double k2_share); //arguments: ioutput of zero_unit_cel_orbitals and  k1/N1, k2/N2
	void momentum_coordinates(double b1_share, double b2_share, double* k_x, double* k_y ); //coordinates of point in momentum space
	//memory should be cleaned afterwards
	void wavefunctions_output (FILE* file_out, double energy_min, double energy_max);

	//returns true if explicit spin symmetry detected in hoppings; 
	//return false if there is no spin symmetry at all
	//true if H_tb_spin_up=H_tb_spin_down (conj_check==false)
	//true if H_tb_spin_up=~H_tb_spin_down (conj_check==true)
	bool spin_symmetry_detection(bool conj_check=false);
	bool is_spin_separated();//checks, if there are non-spin-diagonal hoppings


	//looks for the closest sites to a given one, taking into account periodic boundary conditions
	void find_closest_copy(double *fin_x, double* fin_y, double* fin_z, long int index_start, long int index_end) const;


};

cartesian_3d closest_copy(cartesian_3d source, cartesian_3d sink, general_lattice* Plat);

#endif