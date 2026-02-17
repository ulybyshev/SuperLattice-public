#include "QMC/qmc_openmp.h"
#include "constants.h"

int _N_max_solutions_in_batch=8;

void block_parameters_linalg(long int size, int number_threads, int thread_index, int* block_start, int* block_end)
{
    int block_size=size/number_threads;
    int rem=size%number_threads;
    if(thread_index<rem)
    {
	block_size++;
	*block_start=thread_index*block_size;
    }
    else
	*block_start=(block_size+1)*rem+ block_size * (thread_index-rem);
    *block_end=(*block_start)+block_size;
}
#ifdef __OPENMP_USAGE
int preferrable_number_threads_linalg(long int size, long int N_operations)
{
    if(N_operations<=0)
        return 1;
    if(size<=0)
        return 0;

    long int block_size=(size-1)/ _QMC_openmp_threads+1;
    long int P=size/block_size;
    if(P> _QMC_openmp_threads)
        P= _QMC_openmp_threads;

    //check if overhead is not too large
    double time_parallel=(double)size*(double)(N_operations>0 ? N_operations : size*size )/(double)P + _OPENMP_INITIALIZATION_OVERHEAD ; //_OPENMP_INITIALIZATION_OVERHEAD - ratio of time spent  on OpenMP parallelization overhead and 
    double time_seq=(double)size*(double)(N_operations>0 ? N_operations : size*size );

    if(time_parallel>time_seq)
        return 1;
    else
        return P;
}
#endif
#ifndef __OPENMP_USAGE
int preferrable_number_threads_linalg(long int size, long int N_operations)
{
   return 1;
}
#endif



