#ifndef   __OBS_CC
#define   __OBS_CC
#include "lattice.h"
#include "input_output.h"

/*
#ifdef __OPENMP_USAGE
#include <omp.h>
#define _MAX_THREADS_OBS 1
#endif
*/


class current_correlator
{//for now works only in spin-symmetric case
	//SPIN SYMMETRY IS ASSUMED, SO THE FINAL CORRELATOR IS ALWAYS MULTIPLIED BY 2
public:
	double beta;//inverse temperature
	general_lattice* Plat;//pointer to the general_lattice object 
	gsl_matrix_complex* current_matrixA; //for non-symmetrical correlator
	gsl_matrix_complex* current_matrixB;

	//current matrixes as sparse matrixes
	int N_Ja_elements;
	complex* elements_Ja;
	int* Ja_1st_index;
	int* Ja_2nd_index;

	int N_Jb_elements;
	complex* elements_Jb;
	int* Jb_1st_index;
	int* Jb_2nd_index;

	static int object_count;

	bool local_spin_symmetry;

	FILE* current_log_file;

	gsl_vector* spectrum;
	gsl_matrix_complex* wavefunctions;//the second index correponds to the state index, the first index correponds to the sites index

	int matrix_size;//does not take into account spin
	bool flag_data_prepared; //true if data is prepared and stored in matrixes
	

	current_correlator(general_lattice* Plat_in, double beta_in);
	~current_correlator();

	bool prepare_for_computation(int pair_index); //prepares eugenvalues and eigenvectors of TB Hamiltonian, also reads the construction of the current from  TB_operators_observables, returns true if successful
	complex euclidean_propagator(double euclidean_time, int spatial_index1, int spatial_index2);//G((0, spatial_index1), (euclidena_time, spatial_idnex2))

	void correlator_output(int N_points, FILE* file_out);//output of correlator for i=1... N_points-1 assuming the step in Euclidean time equal to delta_t=beta/N_points

	void current_output(FILE* file_out, bool flagAB);//output of all links participating in current with their coefficients
	//flagAB=true - output for operatorA, flagAB=false - output for ooperator B

	void conductivity_output(int N_intervals, FILE* file_out_complete, FILE* file_out_bins);//calculation of conductivity
	//limits for frequencies  - from 0 to (2*maximum_positive_energy), number of intervals - number of Euclidean time slices
	//file_out_compelte contains full set of delta functions, file_out_bins contains conductivity profiles smoothed using the omega intervals as described above


};




#endif