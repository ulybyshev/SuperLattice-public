#ifndef   __SUPER_ZM
#define   __SUPER_ZM
#include "wavefunction.h"
#include "input_output.h"
#include "wannier.h"

const double max_imaginary_part=1.0e-10;

const double minimization_threshold=5.0e-3;

class zero_modes
{
public:
	general_lattice* Plat;//pointer to the general_lattice object 
	int number_modes;//does not take into account spin
	wavefunction** WF0_spin_up;//array of number_modes wavefunctions
	wavefunction** WF0_spin_down;//array of number_modes wavefunctions
	bool adatoms_or_vacancies;//true  - zero modes around adatoms, false - zero modes around vacancies
	int* global_indexes_defects;//array which contains global indexes of vacancies or adatoms (contains only indexes of spin up orbitals)
	FILE* general_log;
	bool testmode=false;//additional output in computational routines
	~zero_modes();
    	
	zero_modes(general_lattice* Plat_in, bool mode_in); //mode_in=true - zero modes around adatoms, false - zero modes around vacancifes

	wavefunction** compute_zero_mode(int index_defect);
		    // returns 2 wavefunctions (spin up first, spin down second) around vacancy (or adatom) with index_defect

	void compute_all_zero_modes();//includes normalization of phases (assuming all zero modes are equivalent)
	void normalization_phases(int number_current_modes, wavefunction** WF0_up, wavefunction** WF0_down);//normalization of phases for wavefunctions

	complex matrix_element(int index_zero_mode1, int index_zero_mode2, bool spin1, bool spin2);//matrix element for Hamiltonian operator (only kinetic part) between two WF of zero modes

	void zero_modes_output ();
};

#endif