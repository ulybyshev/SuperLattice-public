#ifndef   __SUPER_SCS
#define   __SUPER_SCS
#include "wavefunction.h"
#include "input_output.h"


class scattering_states
{
public:
	general_lattice* Plat;//pointer to the general_lattice object 
	int number_modes_plus_up;//takes into account only positive energy
	int number_modes_plus_down;

	int number_modes_minus_up;//takes into account only negative energy
	int number_modes_minus_down;

	int* global_indexes_vacancies;//array which contains global indexes of vacancies (contains only indexes of spin up orbitals)
	//ised to clear and restore vacancies in Plat lattice
	FILE* general_log;

	wavefunction* WFS_plus_up;//array of number_modes_plus wavefunctions for spin up
	wavefunction* WFS_plus_down;
	wavefunction* WFS_minus_up;
	wavefunction* WFS_minus_down;

	double* energy_plus_up;//corresponding energies
	double* energy_plus_down;
	double* energy_minus_up;
	double* energy_minus_down;
	double zero_modes_width;
	bool flag_computation_finished;

	~scattering_states();
    	
	scattering_states(general_lattice* Plat_in);

	int compute_scattering_states(int number_zero_modes);//number_zero_modes defines how many states with lowest absolute energy to skip (should include spin)
	//returns smth <0 if problems are detected (e.g. nonconservation of spin), otherwise returns 1
	void normalization_phases();//normalization of phases for wavefunctions for different spins

	void scattering_states_output (double abs_energy_min, double abs_energy_max);
	
private:
	void memorize_vacancies();//saves all index of vacancies (with spin up) in global_indexes_vacancies
	void clear_vacancies();//removes all vacancies flags in orbitals in Plat
	void clear_im_hoppings();//removes all imginary parts in hoppings in Plat
	void restore_vacancies();//restores all vacanciees flags in orbitals in Plat

};

#endif