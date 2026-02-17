#ifndef   __QMC_SSL
#define   __QMC_SSL

#include "QMC/qmc_lattice.h"

#ifdef   __QMC_USAGE

template <class matrix_type, class vector_type>
class stabilization_schur
{
private:
fermionic_determinant_base* lat;

//data storage for the calculation of time-displaced green functions from stabilization data 
int max_number_of_solutions_in_batch;


public:

int number_of_solutions_global;
int number_parallel_threads_local;
int regular_number_of_solutions_omp_thread;

complex_vector_container<vector_type>*** x_vectors_th;//first index - number of openmp thread
complex_vector_container<vector_type>*** xp_vectors_th;
complex_vector_container<vector_type>*** z_vectors_th;
complex_vector_container<vector_type>*** zp_vectors_th;

explicit stabilization_schur(fermionic_determinant_base* lat_in=NULL);
~stabilization_schur();
void format(fermionic_determinant_base* lat_in);
void clean_memory();

void matrix_container_initialization( matrix_container<matrix_type>* d_matrixes, matrix_type* h_matrix, int sector_index,  int number_sectors);

///////////////////
////modified for BSS

void matrix_matrix_operation(matrix_container<matrix_type>* d_matrixes_res, matrix_container<matrix_type>* d_matrixes_source, long int number_operations, int sector_index, int number_sectors);



void vector_container_initialization_H(matrix_type* h_matrix, complex_vector_container<vector_type>* vector_in, complex_vector_container<vector_type>* vector_out);



void vector_container_operation_conj(matrix_container<matrix_type>* matrixes, complex_vector_container<vector_type>* vector_in, complex_vector_container<vector_type>* vector_out);



void vector_container_operation_conj_1(matrix_container<matrix_type>* matrixes, complex_vector_container<vector_type>* vector_in, complex_vector_container<vector_type>* vector_out);



void vector_container_operation_D1(complex_vector_container<vector_type>* vector_in, complex_vector_container<vector_type>* vector_out);


void vector_container_operation_D( complex_vector_container<vector_type>* vector_in, complex_vector_container<vector_type>* vector_out);



void vector_container_operation(matrix_container<matrix_type>* matrixes, complex_vector_container<vector_type>* vector_in, complex_vector_container<vector_type>* vector_out);



void vector_container_operation_1(matrix_container<matrix_type>* matrixes, complex_vector_container<vector_type>* vector_in, complex_vector_container<vector_type>* vector_out);



void vector_container_operation_H(matrix_type* h_matrix, complex_vector_container<vector_type>* vector_in, complex_vector_container<vector_type>* vector_out);


///////////////////
////modified for BSS

void  schur_prepare_matrixes( int sector_index, int init_container);


//generates full solution for M operator

void  schur_solution_using_matrixes( int number_rhs, int index_thread);


//generates full solution for M^{+} operator

void  schur_solution_using_matrixes_Mplus( int number_rhs, int index_thread);


//generates propagators with timeshift 1 for the calculation of fermionic forces 

void  schur_calc_propagators1_using_matrixes(  complex_square_dense_matrix* propagator, int* time_slices, int number_solutions);//time_slice=0,1,2,3...lat->Nt/2






void schur_propagators1_wrapper( complex_square_dense_matrix* propagators, int* time_slices, int number_solutions );


void schur_propagators1_all_non_iterative( complex_square_dense_matrix* propagators);//calculations of 1-shift propagators in all time slices (for exact computation of fermionic force)


//goves diagonal propagators at the timeslices after the exp(-delta H). Example: time=0 means that it is propagator between exp(-delta H) and exp(fields_0)
void schur_propagators0_wrapper( complex_square_dense_matrix* propagators, int* time_slices, int number_solutions, bool flag_prepared=false );


//goves diagonal propagators at the timeslices after the exp(fields).  Example: time=0 means that it is propagator after exp(fields_0)
void schur_propagators0_after_fields_wrapper( complex_square_dense_matrix* propagators, int* time_slices, int number_solutions );


//TODO rewrite as template for sparse matrixes (need conversion dense->sparse for propagator matrixes)
//here the time should be "physical"  0,1,2....lat->Nt/2
void schur_propagators1_iterative( complex_square_dense_matrix* propagators, int time_init, int time_fin);
//calculations of 1-shift propagators in all time slices time_init+1... time_fin







void schur_propagators1_all( complex_square_dense_matrix* propagators );//calculations of 1-shift propagators in all time slices (for exact computation of fermionic force)


void schur_propagators0_all(complex_square_dense_matrix* propagators );//calculations of 0-shift propagators in all time slices (for exact computation of fermionic force)

  
};


#include "QMC/schur_solver.tpp"

#endif
#endif

