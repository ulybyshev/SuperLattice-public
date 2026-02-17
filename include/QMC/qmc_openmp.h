#ifndef __QMC_OPENMP
#define __QMC_OPENMP
#ifdef __OPENMP_USAGE
#include <omp.h>
#endif

#define _OPENMP_INITIALIZATION_OVERHEAD 25000.0
//ratio of OpenMP parallelization overhead to one simple operation (float point multiplication + memory access)


extern int  _N_max_solutions_in_batch; //constant which regulates how many solutions are computed simulataneously
//by one OpenMP thread in the calculation of time-displaced green functions

int preferrable_number_threads_linalg(long int size, long int N_operations=-1); //N_operation is an estimate for number of float point operation inside the loop, -1 means that it same as size*size, so its large. 
void block_parameters_linalg(long int size, int number_threads, int thread_index, int* block_start, int* block_end);


#ifdef __OPENMP_USAGE
template <typename F>
void parallel_for(int N, int num_threads, F&& func) {
    if (omp_in_parallel() || num_threads == 1) {
        // run sequentially
        for (int i = 0; i < N; i++) {
            func(i);
        }
    } else {
        //  threads
        #pragma omp parallel for num_threads(num_threads) schedule(guided)
        for (int i = 0; i < N; i++) {
            func(i);
        }
    }
}
#else
template <typename F>
void parallel_for(int N, int, F&& func) {
    // No OpenMP: just run sequentially
    for (int i = 0; i < N; i++) {
        func(i);
    }
}
#endif
/*
COmment to this template:
1) F&& func -  general callable object (in this case it will be a lambda function - to be able to access variables outside the loop)
 that will be invoked for each loop iteration.
 2) nested parallelism is not allowed
*/

#endif
