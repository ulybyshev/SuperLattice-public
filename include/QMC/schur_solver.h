#ifndef   __QMC_SSL
#define   __QMC_SSL

#include "QMC/qmc_lattice.h"

#ifdef   __QMC_USAGE

template <class matrix_type, class vector_type>
void matrix_container_initialization(fermionic_determinant_base* lat,  matrix_container<matrix_type>* d_matrixes, matrix_type* h_matrix, int sector_index,  int number_sectors);

///////////////////
////modified for BSS
template <class matrix_type>
void matrix_matrix_operation(matrix_container<matrix_type>* d_matrixes_res, matrix_container<matrix_type>* d_matrixes_source, long int number_operations, int sector_index, int number_sectors);


template <class matrix_type, class vector_type>
void vector_container_initialization_H(matrix_type* h_matrix, complex_vector_container<vector_type>* vector_in, complex_vector_container<vector_type>* vector_out);


template <class matrix_type, class vector_type>
void vector_container_operation_conj(matrix_container<matrix_type>* matrixes, complex_vector_container<vector_type>* vector_in, complex_vector_container<vector_type>* vector_out);


template <class matrix_type, class vector_type>
void vector_container_operation_conj_1(matrix_container<matrix_type>* matrixes, complex_vector_container<vector_type>* vector_in, complex_vector_container<vector_type>* vector_out);


template <class vector_type>
void vector_container_operation_D1(fermionic_determinant_base* lat, complex_vector_container<vector_type>* vector_in, complex_vector_container<vector_type>* vector_out);

template <class vector_type>
void vector_container_operation_D(fermionic_determinant_base* lat, complex_vector_container<vector_type>* vector_in, complex_vector_container<vector_type>* vector_out);


template <class matrix_type, class vector_type>
void vector_container_operation(matrix_container<matrix_type>* matrixes, complex_vector_container<vector_type>* vector_in, complex_vector_container<vector_type>* vector_out);


template <class matrix_type, class vector_type>
void vector_container_operation_1(matrix_container<matrix_type>* matrixes, complex_vector_container<vector_type>* vector_in, complex_vector_container<vector_type>* vector_out);


template <class matrix_type, class vector_type>
void vector_container_operation_H(matrix_type* h_matrix, complex_vector_container<vector_type>* vector_in, complex_vector_container<vector_type>* vector_out);


///////////////////
////modified for BSS
template <class matrix_type, class vector_type>
void  schur_prepare_matrixes(fermionic_determinant_base* lat, int sector_index, int init_container);


//generates full solution for M operator
template <class matrix_type, class vector_type>
void  schur_solution_using_matrixes(fermionic_determinant_base* lat,double* Phi_in_re, double* Phi_in_im,double* X_in_re,double* X_in_im, int number_rhs);


//generates full solution for M^{+} operator
template <class matrix_type, class vector_type>
void  schur_solution_using_matrixes_Mplus(fermionic_determinant_base* lat,double* Phi_in_re, double* Phi_in_im,double* X_in_re,double* X_in_im, int number_rhs);


//generates propagators with timeshift 1 for the calculation of fermionic forces 
template <class matrix_type, class vector_type>
void  schur_calc_propagators1_using_matrixes(fermionic_determinant_base* lat,  complex_square_dense_matrix* propagator, int* time_slices, int number_solutions);//time_slice=0,1,2,3...lat->Nt/2






void schur_propagators1_wrapper(fermionic_determinant_base* lat, complex_square_dense_matrix* propagators, int* time_slices, int number_solutions );


void schur_propagators1_all_non_iterative(fermionic_determinant_base* lat, complex_square_dense_matrix* propagators);//calculations of 1-shift propagators in all time slices (for exact computation of fermionic force)


//goves diagonal propagators at the timeslices after the exp(-delta H). Example: time=0 means that it is propagator between exp(-delta H) and exp(fields_0)
void schur_propagators0_wrapper(fermionic_determinant_base* lat, complex_square_dense_matrix* propagators, int* time_slices, int number_solutions, bool flag_prepared=false );


//goves diagonal propagators at the timeslices after the exp(fields).  Example: time=0 means that it is propagator after exp(fields_0)
void schur_propagators0_after_fields_wrapper(fermionic_determinant_base* lat, complex_square_dense_matrix* propagators, int* time_slices, int number_solutions );


//TODO rewrite as template for sparse matrixes (need conversion dense->sparse for propagator matrixes)
//here the time should be "physical"  0,1,2....lat->Nt/2
void schur_propagators1_iterative(fermionic_determinant_base* lat, complex_square_dense_matrix* propagators, int time_init, int time_fin);
//calculations of 1-shift propagators in all time slices time_init+1... time_fin







void schur_propagators1_all(fermionic_determinant_base* lat, complex_square_dense_matrix* propagators );//calculations of 1-shift propagators in all time slices (for exact computation of fermionic force)


void schur_propagators0_all(fermionic_determinant_base* lat, complex_square_dense_matrix* propagators );//calculations of 0-shift propagators in all time slices (for exact computation of fermionic force)




#endif
#endif

