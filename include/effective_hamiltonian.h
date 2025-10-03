#ifndef   __SUPER_H_EFF
#define   __SUPER_H_EFF
#ifdef __OPENMP_USAGE
#include <omp.h>
#endif
#include "constants.h"
#include "lattice.h"
#include "input_output.h"
#include "exact_diagonalization/constants_ED.h"


const double derivative_shift=1.0e-7;
const double step_roots_search=5.0e-5;
const int max_roots=20;
const double roots_value_precision=1.0e-5;
const double roots_interval_precision=1.0e-6;

//for OpenMP parallelization
void block_parameters(int size, int number_threads, int thread_index, int* block_start, int* block_end);

//rational function (E) \Sum_i=0^number_elements   coefficient/(E-energy) 
class rational_function
{
public:
	long int number_nonzero_elements;
	long int current_array_size;
	complex* coefficients;
	double* energies;
	~rational_function();
    	
	rational_function(long int prospected_number_of_elements=10);

	void add_element(complex coefficient_in, double energy_in);
	void increase_size();
	complex compute (double E);

	//only performs optimization if the number of points is larger then Npoints - then returns 1, otherwise returns 0
	int optimize_structure(unsigned long long int Npoints);
	//output of all arrays
	void print_rational_function(FILE* file_out);
		
};

class effective_hamiltonian
{
public:
	int size;
	rational_function* functional_elements;
	complex* ordinary_elements;
	effective_hamiltonian(int size_in);
	~effective_hamiltonian();
	void add_ratio_in_element(int ham_row, int ham_col, complex coefficient_in, double energy_in);
	void set_ordinary_element(int ham_row, int ham_col, complex matrix_element);
	complex compute_element(int ham_row, int ham_col, double E);

	int array_index(int ham_row, int ham_col);
	//computation of det (H(E)-E)
	int determinant(double E, double*result); //returns -1 id smth went wrong (e.g. matrix is non-symmetrical, 1 otherwise)
	int det_derivative(double E, double*result); //returns -1 id smth went wrong (e.g. matrix is non-symmetrical, 1 otherwise)

	int det_profile(double* array_X, double* array_Y,int N_points,double E_min, double E_max, bool value_or_derivative); //returns -1 iof smth is wrong, 1 otherwise
	//value_or_derivative==true - value, falser - derivative
	int import_ordinary_elements(gsl_matrix_complex* initial_Hamiltonian);//usual arrangement for the output

	int search_for_roots(double E_min, double E_max, FILE* file_out, double** roots, bool** roots_degeneracy);
	int annealing_single_root(double E_min, double E_max, double* root_result, bool value_or_derivative, FILE* log_file=NULL);

	void optimize_structure(FILE* file_log, unsigned long long int Npoints);

	//print all functions in effective Hamiltonian in separate files, also print ordinary elements
	void print_effective_hamiltonian(FILE* file_out, double alpha);

	void print_sizes(FILE* file_out);
};




#endif
