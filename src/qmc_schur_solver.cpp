#include "QMC/schur_solver.h"
#ifdef   __QMC_USAGE


//comment regarding openmp parallelization - here it is generally OK, since the number of operations in each thread is large - at least Ns*Ns (which is assumed by default in preferrable_number_threads_linalg function)


template void matrix_container_initialization<complex_square_dense_matrix, complex_vector_dense>(fermionic_determinant_base* lat,  matrix_container<complex_square_dense_matrix>* d_matrixes, complex_square_dense_matrix* h_matrix, int sector_index,  int number_sectors);

template void matrix_matrix_operation<complex_square_dense_matrix>(matrix_container<complex_square_dense_matrix>* d_matrixes_res, matrix_container<complex_square_dense_matrix>* d_matrixes_source,long int number_operations, int sector_index, int number_sectors);

template void vector_container_initialization_H<complex_square_dense_matrix, complex_vector_dense>(complex_square_dense_matrix* h_matrix, complex_vector_container<complex_vector_dense>* vector_in, complex_vector_container<complex_vector_dense>* vector_out);


template void vector_container_operation_conj<complex_square_dense_matrix, complex_vector_dense>(matrix_container<complex_square_dense_matrix>* matrixes, complex_vector_container<complex_vector_dense>* vector_in, complex_vector_container<complex_vector_dense>* vector_out);


template void vector_container_operation_conj_1<complex_square_dense_matrix, complex_vector_dense>(matrix_container<complex_square_dense_matrix>* matrixes, complex_vector_container<complex_vector_dense>* vector_in, complex_vector_container<complex_vector_dense>* vector_out);


template void vector_container_operation_D1<complex_vector_dense>(fermionic_determinant_base* lat, complex_vector_container<complex_vector_dense>* vector_in, complex_vector_container<complex_vector_dense>* vector_out);

template void vector_container_operation_D<complex_vector_dense>(fermionic_determinant_base* lat, complex_vector_container<complex_vector_dense>* vector_in, complex_vector_container<complex_vector_dense>* vector_out);


template void vector_container_operation<complex_square_dense_matrix, complex_vector_dense>(matrix_container<complex_square_dense_matrix>* matrixes, complex_vector_container<complex_vector_dense>* vector_in, complex_vector_container<complex_vector_dense>* vector_out);


template void vector_container_operation_1<complex_square_dense_matrix, complex_vector_dense>(matrix_container<complex_square_dense_matrix>* matrixes, complex_vector_container<complex_vector_dense>* vector_in, complex_vector_container<complex_vector_dense>* vector_out);


template void vector_container_operation_H<complex_square_dense_matrix, complex_vector_dense>(complex_square_dense_matrix* h_matrix, complex_vector_container<complex_vector_dense>* vector_in, complex_vector_container<complex_vector_dense>* vector_out);


template void  schur_prepare_matrixes<complex_square_dense_matrix, complex_vector_dense>(fermionic_determinant_base* lat, int sector_index, int init_container);


template void  schur_solution_using_matrixes<complex_square_dense_matrix, complex_vector_dense>(fermionic_determinant_base* lat,double* Phi_in_re, double* Phi_in_im,double* X_in_re,double* X_in_im, int number_rhs);


template void  schur_solution_using_matrixes_Mplus<complex_square_dense_matrix, complex_vector_dense>(fermionic_determinant_base* lat,double* Phi_in_re, double* Phi_in_im,double* X_in_re,double* X_in_im, int number_rhs);


template void  schur_calc_propagators1_using_matrixes<complex_square_dense_matrix, complex_vector_dense>(fermionic_determinant_base* lat,  complex_square_dense_matrix* propagator, int* time_slices, int number_solutions);//time_slice=0,1,2,3...lat->Nt/2








///////////////////
////modified for BSS
template <class matrix_type, class vector_type>
void matrix_container_initialization(fermionic_determinant_base* lat,  matrix_container<matrix_type>* d_matrixes, matrix_type* h_matrix, int sector_index,  int number_sectors)
{//sector_index gives the number of sector (length is equal to 2^(number_schur_iteration-1)), sectors start from lat->Nt/2-1 (the first element of the first sector)
//container sizes ahould be equal to time_sizes[count_schur=1]=lat->Nt/2
	//int count_t, count_s;
	int time_size;
	int time_offset;
	if(sector_index<0)
	{
	    time_size=d_matrixes->number_of_matrixes;
	    time_offset=0;
	}
	else
	{
	    time_size=d_matrixes->number_of_matrixes/number_sectors;
	    time_offset=(time_size*sector_index+d_matrixes->number_of_matrixes-1)%(d_matrixes->number_of_matrixes);
	}

	int number_parallel_threads_local=preferrable_number_threads_linalg(time_size,h_matrix->size);
	parallel_for(time_size, number_parallel_threads_local, [&](int count_t) {		
			int real_time=(count_t+time_offset)%(d_matrixes->number_of_matrixes);

			lat->interaction_h_product((d_matrixes->array[real_time]), real_time, h_matrix);
			if(real_time==lat->Nt/2-1)
				d_matrixes->array[real_time]->invert_sign();
	});
}
////////////////////
///////////////////


///////////////////
////modified for BSS
template <class matrix_type>
void matrix_matrix_operation(matrix_container<matrix_type>* d_matrixes_res, matrix_container<matrix_type>* d_matrixes_source, long int number_operations, int sector_index, int number_sectors)
{//sectirs are the same as in matrix_container_initialization
	//int count_t;
	int time_size;
	int time_offset;
	if(sector_index<0 || d_matrixes_res->number_of_matrixes==1 || number_sectors==1)
	{
	    time_size=d_matrixes_res->number_of_matrixes;
	    time_offset=0;
	}
	else
	{
	    time_size=d_matrixes_res->number_of_matrixes/number_sectors;
	    time_offset=time_size*sector_index-1;
	}

	int time_size_source=d_matrixes_source->number_of_matrixes, time_size_res=d_matrixes_res->number_of_matrixes;
	int number_parallel_threads_local=preferrable_number_threads_linalg(time_size, number_operations);
	parallel_for(time_size, number_parallel_threads_local, [&](int count_t) {		
			int count_t_local=(count_t+time_offset+time_size_res)%time_size_res;
			matrix_mult_matrix(d_matrixes_res->array[count_t_local],d_matrixes_source->array[2*count_t_local+1], d_matrixes_source->array[(2*count_t_local+2)%time_size_source], -1.0);
	});

}
////////////////////
///////////////////

template <class matrix_type, class vector_type>
void vector_container_initialization_H(matrix_type* h_matrix, complex_vector_container<vector_type>* vector_in, complex_vector_container<vector_type>* vector_out)
{
	int count_t;
	int time_size=vector_out->number_of_blocks;

	{
		vector_type buffer_vector_loc(h_matrix->size);
		for(count_t=0; count_t<time_size; count_t++) {
			matrix_mult_vector_conj(h_matrix,&(vector_in->array[count_t]),&buffer_vector_loc);
			cv_minus(&(vector_out->array[count_t]), &(vector_in->array[count_t+time_size]), &buffer_vector_loc);
		}
	}

}


template <class matrix_type, class vector_type>
void vector_container_operation_conj(matrix_container<matrix_type>* matrixes, complex_vector_container<vector_type>* vector_in, complex_vector_container<vector_type>* vector_out)
{
	int count_t;
	int time_size=vector_out->number_of_blocks;

	{

		vector_type buffer_vector_loc(vector_out->size_block);

		for(count_t=0; count_t<time_size; count_t++) {
			matrix_mult_vector_conj(matrixes->array[2*count_t],&(vector_in->array[count_t]),&buffer_vector_loc);
			cv_minus(&(vector_out->array[count_t]), &(vector_in->array[count_t+time_size]), &buffer_vector_loc);
		}
	}

}

template <class matrix_type, class vector_type>
void vector_container_operation_conj_1(matrix_container<matrix_type>* matrixes, complex_vector_container<vector_type>* vector_in, complex_vector_container<vector_type>* vector_out)
{
	int count_t;
	int time_size=vector_out->number_of_blocks;
	int time_size2=time_size/2;

	{

		vector_type buffer_vector_loc(vector_out->size_block);

		for(count_t=0; count_t<time_size2; count_t++) {
			matrix_mult_vector_conj((matrixes->array[(2*count_t-1+time_size)%time_size]), &(vector_out->array[(count_t-1+time_size2)%time_size2+time_size2]), &buffer_vector_loc);
			cv_minus(&(vector_out->array[count_t]),&(vector_in->array[count_t]), &buffer_vector_loc);
		}
	}

}


template <class vector_type>
void vector_container_operation_D1(fermionic_determinant_base* lat, complex_vector_container<vector_type>* vector_in, complex_vector_container<vector_type>* vector_out)
{
	int count_t;
	int time_size=vector_out->number_of_blocks;

	{
		
		vector_type buffer_vector_loc(vector_out->size_block);
		
		for(count_t=0; count_t<time_size; count_t++) {
			lat->cv_mult_diagonal(&buffer_vector_loc, count_t,&(vector_in->array[(count_t+1)%time_size]));
			cv_minus(&(vector_out->array[count_t]), &(vector_in->array[count_t+time_size]), &buffer_vector_loc);
		}
	}

}



template <class vector_type>
void vector_container_operation_D(fermionic_determinant_base* lat, complex_vector_container<vector_type>* vector_in, complex_vector_container<vector_type>* vector_out)
{
	int count_t;
	int time_size=vector_out->number_of_blocks;
	int time_size2=time_size/2;

	{
		
		vector_type buffer_vector_loc(vector_out->size_block);
		
		for(count_t=0; count_t<time_size2; count_t++) {
			lat->cv_mult_diagonal_conj( &buffer_vector_loc,((2*count_t-1+time_size)%time_size)/2, &(vector_out->array[(count_t-1+time_size2)%time_size2+time_size2]));
			cv_minus(&(vector_out->array[count_t]),&(vector_in->array[count_t]), &buffer_vector_loc);
		}
	}

}



template <class matrix_type, class vector_type>
void vector_container_operation(matrix_container<matrix_type>* matrixes, complex_vector_container<vector_type>* vector_in, complex_vector_container<vector_type>* vector_out)
{
	int count_t;
	int time_size=vector_out->number_of_blocks;

	{
		
		vector_type buffer_vector_loc(vector_out->size_block);
		
		for(count_t=0; count_t<time_size; count_t++) {
			matrix_mult_vector((matrixes->array[2*count_t+1]),&(vector_in->array[(count_t+1)%time_size]),&buffer_vector_loc);
			cv_minus(&(vector_out->array[count_t]), &(vector_in->array[count_t+time_size]), &buffer_vector_loc);
		}
	}

}

template <class matrix_type, class vector_type>
void vector_container_operation_1(matrix_container<matrix_type>* matrixes, complex_vector_container<vector_type>* vector_in, complex_vector_container<vector_type>* vector_out)
{
	int count_t;
	int time_size=vector_out->number_of_blocks/2;

	{
		
		vector_type buffer_vector_loc(vector_out->size_block);
		
		for(count_t=0; count_t<time_size; count_t++) {
			matrix_mult_vector((matrixes->array[2*count_t]), &(vector_out->array[count_t+time_size]), &buffer_vector_loc);
			cv_minus(&(vector_out->array[count_t]),&(vector_in->array[count_t]), &buffer_vector_loc);
		}
	}


}

template <class matrix_type, class vector_type>
void vector_container_operation_H(matrix_type* h_matrix, complex_vector_container<vector_type>* vector_in, complex_vector_container<vector_type>* vector_out)
{
	int count_t;
	int time_size=vector_out->number_of_blocks/2;

	{
		
		vector_type buffer_vector_loc(vector_out->size_block);
		
		for(count_t=0; count_t<time_size; count_t++) {
			matrix_mult_vector(h_matrix, &(vector_out->array[count_t+time_size]), &buffer_vector_loc);
			cv_minus(&(vector_out->array[count_t]),&(vector_in->array[count_t]), &buffer_vector_loc);
		}
	}


}



///////////////////
////modified for BSS
template <class matrix_type, class vector_type>
void  schur_prepare_matrixes(fermionic_determinant_base* lat, int sector_index, int init_container)
{//sector_index gives the number of sector (length is equal to 2^(number_schur_iteration-1))
//init_container=1: initialization of matrix container is not done, shoule be made inside, =0 - container is initialized


	int spatial_size=lat->Nxy2;
	int* time_sizes, *delta_array;
	int count_schur, count_t, count_s;
	int flag_final_stage=0;//=1 if we contract all operator into 1 time slice
	complex_vector_gsl x_test(spatial_size), b_test(spatial_size);

	time_sizes=(int*) calloc (lat->number_schur_iterations+1, sizeof(int));
	delta_array=(int*) calloc (lat->number_schur_iterations+1, sizeof(int));
	time_sizes[0]=lat->Nt;
	delta_array[0]=1;
	for(count_schur=1; count_schur<=lat->number_schur_iterations; count_schur++) {
		time_sizes[count_schur]=time_sizes[count_schur-1]/2;
		delta_array[count_schur]=delta_array[count_schur-1]*2;
	}
	if(time_sizes[lat->number_schur_iterations]==1) {
		flag_final_stage=1;
	}
	//matrix preparation


//for container
	matrix_container<matrix_type>*   matrixes;

/////////////////
	if(_flag_exp_H==0) {;
//		matrixes=(matrix_container<matrix_type>*)lat->matrixes_sparse; //placeholder for speedup using sparse matrixes
	} else {
		matrixes=(matrix_container<matrix_type>*)lat->matrixes_dense;
	}
////////////////////////////
	//preparation of permutations lists - they are prepared in separate function
////////////////////////

	matrix_type*  h_matrix;

	//initial matrix
	count_schur=0;
	if(_flag_exp_H==0) {;
//		h_matrix=(matrix_type*)lat->h_matrix_sparse;//placeholder for speedup using sparse matrixes
	} else {
		h_matrix=(matrix_type*)lat->h_matrix_dense;
	}

	long int number_operations=spatial_size*spatial_size*spatial_size;


	//next iterations
	for(count_schur=1; count_schur<=lat->number_schur_iterations; count_schur++) {
		
		if(count_schur==1) {
			if(init_container)
			    matrix_container_initialization<matrix_type, vector_type>(lat,  &(matrixes[0]), h_matrix,sector_index, time_sizes[lat->number_schur_iterations]);
		} else {
			matrix_matrix_operation<matrix_type>(&(matrixes[count_schur-1]), &(matrixes[count_schur-2]),number_operations,sector_index,time_sizes[lat->number_schur_iterations]);
		}
	}

////////////////////////////
//////////////////////////////////
//solution using suite_sparse library

	count_schur=lat->number_schur_iterations;

//openMP version
	int* Ap;
	int* Ai;
	doublecomplex* Ax;
// rhs vector in suitesparse format (will be overwritten after solution
	doublecomplex* rhs;
	int overall_size;
	int nz;//number of nonzero elements in matrix;
	int blocks_number;
	int block_size;

	blocks_number=time_sizes[lat->number_schur_iterations];
	block_size=spatial_size;
	overall_size=blocks_number*block_size;

	if(flag_final_stage==1) { //blocks_number should be equal to 1 in this case
		nz=block_size*block_size*blocks_number;
	} else {
		nz=block_size*block_size*blocks_number+block_size*blocks_number;
	}
//construction of right-hand-side
	if ( !(rhs = doublecomplexMalloc(overall_size)) ) SUPERLU_ABORT("Malloc fails for rhs.");

	int count_v=0, count_block, count_i;
	complex element=0.0;
	for(count_block=0; count_block<blocks_number; count_block++) {
		for(count_i=0; count_i<block_size; count_i++) {
			rhs[count_v].r=element.re;
			rhs[count_v].i=element.im;
			count_v++;
		}
	}
//construction of matrix


	if ( !(Ax = doublecomplexMalloc(nz)) ) SUPERLU_ABORT("Malloc fails for Ax[].");
	if ( !(Ap = intMalloc(overall_size+1)) ) SUPERLU_ABORT("Malloc fails for Ap.");
	if ( !(Ai = intMalloc(nz)) ) SUPERLU_ABORT("Malloc fails for Ai.");

	int count_j=0, count_k=0, count_x=0;
	int count_block_j, count_block_k;
	int flag_nonzero=0;
	int matrix_number;
	int matrix_j, matrix_k;

	for(count_j=0; count_j<overall_size; count_j++) {
		count_block_j=count_j/block_size;
		Ap[count_j]=count_x;
		for(count_k=0; count_k<overall_size; count_k++) {
			count_block_k=count_k/block_size;
			if(count_block_k==(count_block_j+1)%blocks_number) {
				flag_nonzero=1;
				matrix_number=count_block_j;
				matrix_j=count_j-count_block_j*block_size;
				matrix_k=count_k-count_block_k*block_size;
				element=matrixes[lat->number_schur_iterations-1].array[matrix_number]->get_element(matrix_j, matrix_k);
			} else {
				flag_nonzero=0;
				element=0.0;
			}
			if(count_k==count_j) {
				element=element+1.0;
				flag_nonzero=1;
			}
			if(flag_nonzero) {
				Ax[count_x].r=element.re;
				Ax[count_x].i=element.im; 
				Ai[count_x]=count_k;
				count_x++;
			}
		}
		Ap[count_j+1]=count_x;
	}


	SuperMatrix B;
	int      info;

	int_t      nprocs;
	nprocs= _QMC_openmp_threads;
#ifdef __OPENMP_USAGE
	omp_set_num_threads(nprocs);
#endif

	zCreate_CompCol_Matrix(&(lat->A_calc), overall_size, overall_size, nz,Ax , Ai, Ap, SLU_NC, SLU_Z, SLU_GE);
	zCreate_Dense_Matrix(&B, overall_size, 1, rhs, overall_size, SLU_DN, SLU_Z, SLU_GE);

	if ( !(lat->perm_r_calc = intMalloc(overall_size)) ) SUPERLU_ABORT("Malloc fails for perm_r[].");
	if ( !(lat->perm_c_calc = intMalloc(overall_size)) ) SUPERLU_ABORT("Malloc fails for perm_c[].");


//for _mt_
	int_t permc_spec;
	permc_spec = 0;
	get_perm_c(permc_spec, &(lat->A_calc), lat->perm_c_calc);


	superlumt_options_t options;
	//    options.ColPerm = NATURAL;
	options.ColPerm = COLAMD;
	options.nprocs=nprocs;
	options.fact = EQUILIBRATE;
	options.trans = NOTRANS;
	options.refact = NO;
	options.panel_size = sp_ienv(1);
	options.relax = sp_ienv(2);
	options.usepr = NO;
	options.drop_tol = 0.0;
	options.diag_pivot_thresh = 1.0;
	options.SymmetricMode = NO;
	options.PrintStat = NO;
	options.perm_c = lat->perm_c_calc;
	options.perm_r = lat->perm_r_calc;
	options.work = NULL;
	options.lwork = 0;

	pzgssv(nprocs,&(lat->A_calc), lat->perm_c_calc, lat->perm_r_calc, &(lat->L_calc), &(lat->U_calc), &B, &info);

	Gstat_t statistics;
	StatAlloc(lat->A_calc.ncol, nprocs, sp_ienv(1), sp_ienv(2), &statistics);
	StatInit(lat->A_calc.ncol, nprocs, &statistics);

	SUPERLU_FREE (rhs);
	Destroy_SuperMatrix_Store(&B);
	StatFree(&statistics);

///////////////////////
//freeing the memory

	free(time_sizes);

	free(delta_array);

///////////////////
};

//generates full solution for M operator
template <class matrix_type, class vector_type>
void  schur_solution_using_matrixes(fermionic_determinant_base* lat,double* Phi_in_re, double* Phi_in_im,double* X_in_re,double* X_in_im, int number_rhs)
{
	omp_set_max_active_levels(1);//it is assumed that parallelization is taken care of outside of this function (by proper choice of number_rhs and solving in batches)

	int spatial_size=lat->Nxy2;
	int* time_sizes, *delta_array;
	int count_schur, count_t, count_s, count_rhs;
	int flag_final_stage=0;//=1 if we contract all operator into 1 time slice
	vector_type x_test(spatial_size), b_test(spatial_size);

	complex_vector_container<vector_type>** x_vectors;
	complex_vector_container<vector_type>** xp_vectors;
	complex_vector_container<vector_type>** z_vectors;
	complex_vector_container<vector_type>** zp_vectors;


	time_sizes=(int*) calloc (lat->number_schur_iterations+1, sizeof(int));
	delta_array=(int*) calloc (lat->number_schur_iterations+1, sizeof(int));
	time_sizes[0]=lat->Nt;
	delta_array[0]=1;
	for(count_schur=1; count_schur<=lat->number_schur_iterations; count_schur++) {
		time_sizes[count_schur]=time_sizes[count_schur-1]/2;
		delta_array[count_schur]=delta_array[count_schur-1]*2;
	}

	if(time_sizes[lat->number_schur_iterations]==1)
		flag_final_stage=1;

	x_vectors=new complex_vector_container<vector_type>*[number_rhs];
	xp_vectors=new complex_vector_container<vector_type>*[number_rhs];
	z_vectors=new complex_vector_container<vector_type>*[number_rhs];
	zp_vectors=new complex_vector_container<vector_type>*[number_rhs];

	for(count_rhs=0; count_rhs<number_rhs; count_rhs++) {
		x_vectors[count_rhs]=new complex_vector_container<vector_type>[(lat->number_schur_iterations+1)];
		xp_vectors[count_rhs]=new complex_vector_container<vector_type>[(lat->number_schur_iterations+1)];
		z_vectors[count_rhs]=new complex_vector_container<vector_type>[(lat->number_schur_iterations+1)];
		zp_vectors[count_rhs]=new complex_vector_container<vector_type>[(lat->number_schur_iterations+1)];
	}

	for(count_rhs=0; count_rhs<number_rhs; count_rhs++) {
		for(count_schur=0; count_schur<=lat->number_schur_iterations; count_schur++) {
			x_vectors[count_rhs][count_schur].format(spatial_size,  time_sizes[count_schur]);
			xp_vectors[count_rhs][count_schur].format(spatial_size,  time_sizes[count_schur]);
			z_vectors[count_rhs][count_schur].format(spatial_size,  time_sizes[count_schur]);
			zp_vectors[count_rhs][count_schur].format(spatial_size,  time_sizes[count_schur]);
			z_vectors[count_rhs][count_schur].set_zero();
		}
	}

	//matrix preparation
//for container
	matrix_container<matrix_type>*   matrixes;

/////////////////
	if(_flag_exp_H==0) {;
//		matrixes=(matrix_container<matrix_type>*)lat->matrixes_sparse;//placeholder for speedup using sparse matrixes
	} else {
		matrixes=(matrix_container<matrix_type>*)lat->matrixes_dense;
	}
////////////////////////////
	//preparation of permutations lists - they are prepared in separate function
////////////////////////

	matrix_type*  h_matrix;

	//initial matrix
	count_schur=0;
	if(_flag_exp_H==0) {;
//		h_matrix=(matrix_type*)lat->h_matrix_sparse;//placeholder for speedup using sparse matrixes
	} else {
		h_matrix=(matrix_type*)lat->h_matrix_dense;
	}

 	
/////////////////////////////////
///preparation for rhs for operator
//import x_vectors
	for(count_rhs=0; count_rhs<number_rhs; count_rhs++) {
		x_vectors[count_rhs][0].import_values(Phi_in_re, Phi_in_im, count_rhs*lat->Nxyt2);
		cvc_copy_permutation<vector_type>(&(xp_vectors[count_rhs][0]), &(x_vectors[count_rhs][0]), lat->P_row[0], lat->number_permutations[0]);
	}

	//next iterations
	for(count_schur=1; count_schur<=lat->number_schur_iterations; count_schur++) {

		for(count_rhs=0; count_rhs<number_rhs; count_rhs++) {

			if(count_schur==1) {
				vector_container_operation_D1<vector_type>(lat,
				        &(xp_vectors[count_rhs][count_schur-1]), &(x_vectors[count_rhs][count_schur]));
			} else {
				vector_container_operation<matrix_type, vector_type>(&(matrixes[count_schur-2]),
				        &(xp_vectors[count_rhs][count_schur-1]), &(x_vectors[count_rhs][count_schur]));
			}
			if(count_schur!=lat->number_schur_iterations) {
				cvc_copy_permutation<vector_type>(&(xp_vectors[count_rhs][count_schur]),
				                                  &(x_vectors[count_rhs][count_schur]), lat->P_row[count_schur], lat->number_permutations[count_schur]);
			}
		}
	}

/////////////////////////////////////
/////////////////////////////////
	{

		for(count_rhs=0; count_rhs<number_rhs; count_rhs++) 
		{

			doublecomplex* rhs;
			int overall_size;
			int nz;//number of nonzero elements in matrix;
			int blocks_number;
			int block_size;

			blocks_number=x_vectors[count_rhs][lat->number_schur_iterations].number_of_blocks;
			block_size=x_vectors[count_rhs][lat->number_schur_iterations].size_block;
			overall_size=blocks_number*block_size;

//construction of right-hand-side
			if ( !(rhs = doublecomplexMalloc(overall_size)) ) SUPERLU_ABORT("Malloc fails for rhs.");
			int count_v=0;
			complex element;
			int count_i, count_block;
			for(count_block=0; count_block<blocks_number; count_block++) {
				for(count_i=0; count_i<block_size; count_i++) {
					element=x_vectors[count_rhs][lat->number_schur_iterations].array[count_block].get_element(count_i);
					rhs[count_v].r=element.re;
					rhs[count_v].i=element.im;
					count_v++;
				}
			}
			Gstat_t statistics;
			int      info;
			int_t      nprocs=1;
			SuperMatrix B1;

			zCreate_Dense_Matrix(&B1, overall_size, 1, rhs, overall_size, SLU_DN, SLU_Z, SLU_GE);

			StatAlloc(lat->A_calc.ncol, nprocs, sp_ienv(1), sp_ienv(2), &statistics);
			StatInit(lat->A_calc.ncol, nprocs, &statistics);
			trans_t transpose;
			transpose=TRANS;

			zgstrs (transpose, &(lat->L_calc), &(lat->U_calc),  lat->perm_r_calc,  lat->perm_c_calc, &B1, &statistics, &info);
//solution export
			DNformat* buffer=(DNformat*)B1.Store;
			doublecomplex* buffer_array=(doublecomplex*)buffer->nzval;

			count_v=0;
			for(count_block=0; count_block<blocks_number; count_block++) {
				for(count_i=0; count_i<block_size; count_i++) {
					element=complex(buffer_array[count_v].r,buffer_array[count_v].i);
					count_v++;
					z_vectors[count_rhs][lat->number_schur_iterations].array[count_block].set_element(count_i, element);
				}
			}
			SUPERLU_FREE (rhs);
			Destroy_SuperMatrix_Store(&B1);
			StatFree(&statistics);
		}
	}
/////////////////////////////////////
/////////////////////////////////

//restoration of the final solution
	for(count_schur=lat->number_schur_iterations-1; count_schur>=0; count_schur--) {

		for(count_rhs=0; count_rhs<number_rhs; count_rhs++) {

			for(count_t=time_sizes[count_schur+1]; count_t<time_sizes[count_schur]; count_t++) {
				cv_copy(&(zp_vectors[count_rhs][count_schur].array[count_t]),&(z_vectors[count_rhs][count_schur+1].array[count_t-time_sizes[count_schur+1]]));
			}

			if(count_schur!=0) {
				vector_container_operation_1<matrix_type, vector_type>(&(matrixes[count_schur-1]), &(xp_vectors[count_rhs][count_schur]), &(zp_vectors[count_rhs][count_schur]));
			} else {
				vector_container_operation_H<matrix_type, vector_type>(h_matrix, &(xp_vectors[count_rhs][count_schur]), &(zp_vectors[count_rhs][count_schur]));
			}

			//permutations
			cvc_copy_permutation<vector_type>(&(z_vectors[count_rhs][count_schur]), &(zp_vectors[count_rhs][count_schur]), lat->P_col[count_schur], lat->number_permutations[count_schur],1);
		}
	}
//export
	for(count_rhs=0; count_rhs<number_rhs; count_rhs++) {
		z_vectors[count_rhs][0].export_values(X_in_re, X_in_im, count_rhs*lat->Nxyt2);
	}

///////////////////////
//freeing the memory
	for(count_rhs=0; count_rhs<number_rhs; count_rhs++) {
		delete[] x_vectors[count_rhs];
		delete[] xp_vectors[count_rhs];
		delete[] z_vectors[count_rhs];
		delete[] zp_vectors[count_rhs];
	}
	delete[] x_vectors;
	delete[] xp_vectors;
	delete[] z_vectors;
	delete[] zp_vectors;

	free(time_sizes);
	free(delta_array);
};




//generates full solution for M^{+} operator
template <class matrix_type, class vector_type>
void  schur_solution_using_matrixes_Mplus(fermionic_determinant_base* lat,double* Phi_in_re, double* Phi_in_im,double* X_in_re,double* X_in_im, int number_rhs)
{
	omp_set_max_active_levels(1);
	int spatial_size=lat->Nxy2;
	int* time_sizes, *delta_array;
	int count_schur, count_t, count_s, count_rhs;
	int flag_final_stage=0;//=1 if we contract all operator into 1 time slice
////	vector_type x_test(spatial_size), b_test(spatial_size);

	complex_vector_container<vector_type>** x_vectors;
	complex_vector_container<vector_type>** xp_vectors;
	complex_vector_container<vector_type>** z_vectors;
	complex_vector_container<vector_type>** zp_vectors;
//for phi field vectors
////	complex_vector_container<vector_type> hubbard_field_exp (spatial_size,  lat->Nt/2);

	time_sizes=(int*) calloc (lat->number_schur_iterations+1, sizeof(int));
	delta_array=(int*) calloc (lat->number_schur_iterations+1, sizeof(int));
	time_sizes[0]=lat->Nt;
	delta_array[0]=1;
	for(count_schur=1; count_schur<=lat->number_schur_iterations; count_schur++) {
		time_sizes[count_schur]=time_sizes[count_schur-1]/2;
		delta_array[count_schur]=delta_array[count_schur-1]*2;
	}
	if(time_sizes[lat->number_schur_iterations]==1) {
		flag_final_stage=1;
	}

	x_vectors=new complex_vector_container<vector_type>*[number_rhs];
	xp_vectors=new complex_vector_container<vector_type>*[number_rhs];
	z_vectors=new complex_vector_container<vector_type>*[number_rhs];
	zp_vectors=new complex_vector_container<vector_type>*[number_rhs];

	for(count_rhs=0; count_rhs<number_rhs; count_rhs++) {
		x_vectors[count_rhs]=new complex_vector_container<vector_type>[(lat->number_schur_iterations+1)];
		xp_vectors[count_rhs]=new complex_vector_container<vector_type>[(lat->number_schur_iterations+1)];
		z_vectors[count_rhs]=new complex_vector_container<vector_type>[(lat->number_schur_iterations+1)];
		zp_vectors[count_rhs]=new complex_vector_container<vector_type>[(lat->number_schur_iterations+1)];
	}

	for(count_rhs=0; count_rhs<number_rhs; count_rhs++) {
		for(count_schur=0; count_schur<=lat->number_schur_iterations; count_schur++) {
			x_vectors[count_rhs][count_schur].format(spatial_size,  time_sizes[count_schur]);
			xp_vectors[count_rhs][count_schur].format(spatial_size,  time_sizes[count_schur]);
			z_vectors[count_rhs][count_schur].format(spatial_size,  time_sizes[count_schur]);
			zp_vectors[count_rhs][count_schur].format(spatial_size,  time_sizes[count_schur]);
			z_vectors[count_rhs][count_schur].set_zero();
		}
	}
	//matrix preparation
//for container
	matrix_container<matrix_type>*   matrixes;

/////////////////
	if(_flag_exp_H==0) {
		;////matrixes=(matrix_container<matrix_type>*)lat->matrixes_sparse;//placeholder for speedup using sparse matrixes
	} else {
		matrixes=(matrix_container<matrix_type>*)lat->matrixes_dense;
	}
////////////////////////////
	//preparation of permutations lists - they are prepared in separate function
////////////////////////

	matrix_type*  h_matrix;

	//initial matrix
	count_schur=0;
	if(_flag_exp_H==0) {
		;////h_matrix=(matrix_type*)lat->h_matrix_sparse;//placeholder for speedup using sparse matrixes
	} else {
		h_matrix=(matrix_type*)lat->h_matrix_dense;
	}

/////////////////////////////////
///preparation for rhs for operator
//import x_vectors
	for(count_rhs=0; count_rhs<number_rhs; count_rhs++) {
		x_vectors[count_rhs][0].import_values(Phi_in_re, Phi_in_im, count_rhs*lat->Nxyt2);
		cvc_copy_permutation<vector_type>(&(xp_vectors[count_rhs][0]), &(x_vectors[count_rhs][0]), lat->P_col[0], lat->number_permutations[0]);
	}
	//next iterations
	for(count_schur=1; count_schur<=lat->number_schur_iterations; count_schur++) {

		for(count_rhs=0; count_rhs<number_rhs; count_rhs++) {

			if(count_schur==1) {
				vector_container_initialization_H<matrix_type, vector_type>(h_matrix,
				        &(xp_vectors[count_rhs][count_schur-1]), &(x_vectors[count_rhs][count_schur]) );
			} else {
				vector_container_operation_conj<matrix_type, vector_type>(&(matrixes[count_schur-2]),
				        &(xp_vectors[count_rhs][count_schur-1]), &(x_vectors[count_rhs][count_schur]));
			}
			if(count_schur!=lat->number_schur_iterations) {
				cvc_copy_permutation<vector_type>(&(xp_vectors[count_rhs][count_schur]),
				                                  &(x_vectors[count_rhs][count_schur]), lat->P_col[count_schur], lat->number_permutations[count_schur]);
			}
		}
	}

/////////////////////////////////////
/////////////////////////////////
// rhs vector in suitesparse format (will be overwritten after solution
	{

		for(count_rhs=0; count_rhs<number_rhs; count_rhs++)
		 {

			doublecomplex* rhs;
			int overall_size;
			int nz;//number of nonzero elements in matrix;
			int blocks_number;
			int block_size;

			blocks_number=x_vectors[count_rhs][lat->number_schur_iterations].number_of_blocks;
			block_size=x_vectors[count_rhs][lat->number_schur_iterations].size_block;
			overall_size=blocks_number*block_size;

//construction of right-hand-side
			if ( !(rhs = doublecomplexMalloc(overall_size)) ) SUPERLU_ABORT("Malloc fails for rhs.");
			int count_v=0;
			complex element;
			int count_i, count_block;
			for(count_block=0; count_block<blocks_number; count_block++) {
				for(count_i=0; count_i<block_size; count_i++) {
					element=x_vectors[count_rhs][lat->number_schur_iterations].array[count_block].get_element(count_i);
					rhs[count_v].r=element.re;
					rhs[count_v].i=-element.im;//in order to get solution for hermitian conjugate matrix, we solve it for transpose matrix but perform complex comjugation both on RHS and solution 
					count_v++;
				}
			}
			Gstat_t statistics;
			int      info;
			int_t      nprocs=1;
			SuperMatrix B1;
			zCreate_Dense_Matrix(&B1, overall_size, 1, rhs, overall_size, SLU_DN, SLU_Z, SLU_GE);

			StatAlloc(lat->A_calc.ncol, nprocs, sp_ienv(1), sp_ienv(2), &statistics);
			StatInit(lat->A_calc.ncol, nprocs, &statistics);
			trans_t transpose;
			transpose=NOTRANS;

			zgstrs (transpose, &(lat->L_calc), &(lat->U_calc),  lat->perm_r_calc,  lat->perm_c_calc, &B1, &statistics, &info);
//solution export
			DNformat* buffer=(DNformat*)B1.Store;
			doublecomplex* buffer_array=(doublecomplex*)buffer->nzval;

			count_v=0;
			for(count_block=0; count_block<blocks_number; count_block++) {
				for(count_i=0; count_i<block_size; count_i++) {
					element=complex(buffer_array[count_v].r,-buffer_array[count_v].i);//in order to get solution for hermitian conjugate matrix, we solve it for transpose matrix but perform complex comjugation both on RHS and solution 
					count_v++;
					z_vectors[count_rhs][lat->number_schur_iterations].array[count_block].set_element(count_i, element);
				}
			}
			SUPERLU_FREE (rhs);
			Destroy_SuperMatrix_Store(&B1);
			StatFree(&statistics);
		}
	}
/////////////////////////////////////
/////////////////////////////////

//restoration of the final solution

	for(count_schur=lat->number_schur_iterations-1; count_schur>=0; count_schur--) {

		for(count_rhs=0; count_rhs<number_rhs; count_rhs++) {

			for(count_t=time_sizes[count_schur+1]; count_t<time_sizes[count_schur]; count_t++) {
				cv_copy(&(zp_vectors[count_rhs][count_schur].array[count_t]),&(z_vectors[count_rhs][count_schur+1].array[count_t-time_sizes[count_schur+1]]));
			}

			if(count_schur!=0) {
				vector_container_operation_conj_1<matrix_type, vector_type>(&(matrixes[count_schur-1]), 
					&(xp_vectors[count_rhs][count_schur]), &(zp_vectors[count_rhs][count_schur]));
			} else {
				vector_container_operation_D<vector_type>(lat,  //now this is instead of hubbard_field_exp
					&(xp_vectors[count_rhs][count_schur]), &(zp_vectors[count_rhs][count_schur]));
			}

			//permutations
			cvc_copy_permutation<vector_type>(&(z_vectors[count_rhs][count_schur]), &(zp_vectors[count_rhs][count_schur]), lat->P_row[count_schur], lat->number_permutations[count_schur],1);
		}
	}



//export
	for(count_rhs=0; count_rhs<number_rhs; count_rhs++) {
		z_vectors[count_rhs][0].export_values(X_in_re, X_in_im, count_rhs*lat->Nxyt2);
	}

///////////////////////
//freeing the memory
	for(count_rhs=0; count_rhs<number_rhs; count_rhs++) {
		delete[] x_vectors[count_rhs];
		delete[] xp_vectors[count_rhs];

		delete[] z_vectors[count_rhs];
		delete[] zp_vectors[count_rhs];
	}

	delete[] x_vectors;
	delete[] xp_vectors;
	delete[] z_vectors;
	delete[] zp_vectors;

	free(time_sizes);
	free(delta_array);
};



//generates propagators with timeshift 1 for the calculation of fermionic forces 
template <class matrix_type, class vector_type>
void  schur_calc_propagators1_using_matrixes(fermionic_determinant_base* lat,  complex_square_dense_matrix* propagator, int* time_slices, int number_solutions)//time_slice=0,1,2,3...lat->Nt/2
{
	omp_set_max_active_levels(1);
	int spatial_size=lat->Nxy2;
	int number_rhs=spatial_size;
	int* time_sizes, *delta_array;
	int count_schur;
	int flag_final_stage=0;//=1 if we contract all operator into 1 time slice

/////
//for fast procedure
	int** current_timeslice=(int**) calloc(number_solutions, sizeof(int*));
	for(int count_solutions=0;count_solutions<number_solutions;count_solutions++)
	    current_timeslice[count_solutions]=(int*) calloc(lat->number_schur_iterations+1, sizeof(int));

	int* current_i;
	current_i=(int*) calloc(number_solutions, sizeof(int));


	matrix_type* y_matrixes;
	y_matrixes=new matrix_type[number_solutions];
	for(int count_solutions=0;count_solutions<number_solutions;count_solutions++)
	{
	    y_matrixes[count_solutions].format(spatial_size);
	}


	matrix_type* x_matrixes;
	x_matrixes=new matrix_type[number_solutions];
	for(int count_solutions=0;count_solutions<number_solutions;count_solutions++)
	{
	    x_matrixes[count_solutions].format(spatial_size);
	}

	time_sizes=(int*) calloc (lat->number_schur_iterations+1, sizeof(int));
	delta_array=(int*) calloc (lat->number_schur_iterations+1, sizeof(int));
	time_sizes[0]=lat->Nt;
	delta_array[0]=1;
	for(count_schur=1; count_schur<=lat->number_schur_iterations; count_schur++) {
		time_sizes[count_schur]=time_sizes[count_schur-1]/2;
		delta_array[count_schur]=delta_array[count_schur-1]*2;
	}

	if(time_sizes[lat->number_schur_iterations]==1)
		flag_final_stage=1;

	//matrix preparation
//for container
	matrix_container<matrix_type>*   matrixes;

/////////////////
	if(_flag_exp_H==0) {;
	//	matrixes=(matrix_container<matrix_type>*)lat->matrixes_sparse;//placeholder for speedup using sparse matrixes
	} else {
		matrixes=(matrix_container<matrix_type>*)lat->matrixes_dense;
	}
////////////////////////////
	//preparation of permutations lists - they are prepared in separate function
////////////////////////


	//initial matrix
	count_schur=0;

int number_parallel_threads_local=preferrable_number_threads_linalg(number_solutions, spatial_size*spatial_size*spatial_size);
parallel_for(number_solutions, number_parallel_threads_local, [&](int count_solutions) {

    bool flag_y_init=false;
    current_timeslice[count_solutions][0]=time_slices[count_solutions]*2+1;
    int current_K=lat->Nt;
//1-th iteration
    int current_iteration=0;
    current_timeslice[count_solutions][current_iteration+1]=(current_timeslice[count_solutions][current_iteration]+1)/2-1;
    current_K=current_K/2;
//all next iterations
    while(current_iteration<lat->number_schur_iterations-1)
    {
	current_iteration++;
	current_K/=2;
	if(current_timeslice[count_solutions][current_iteration]%2==1)
	    current_timeslice[count_solutions][current_iteration+1]=(current_timeslice[count_solutions][current_iteration]+1)/2-1;
	else
	{
	    current_timeslice[count_solutions][current_iteration+1]=(current_timeslice[count_solutions][current_iteration]/2-1+current_K)%current_K;
	    if(flag_y_init)
	    {
	        matrix_type buffer_matrix(spatial_size);
	        matrix_mult_matrix(&buffer_matrix, matrixes[current_iteration-1].array[2*current_timeslice[count_solutions][current_iteration+1]+1] ,&(y_matrixes[count_solutions]), -1.0);
	        y_matrixes[count_solutions]=buffer_matrix;
	    }
	    else
	    {
	        y_matrixes[count_solutions]=*(matrixes[current_iteration-1].array[2*current_timeslice[count_solutions][current_iteration+1]+1]);
	        y_matrixes[count_solutions].invert_sign();
	        flag_y_init=true;
	    }
	}
    }


    if(!flag_y_init)
    {
	gsl_vector_complex* i_vector_gsl;
	i_vector_gsl=gsl_vector_complex_calloc(spatial_size);
	gsl_complex buffer_gsl;
	GSL_SET_COMPLEX(&buffer_gsl,1.0,0.0);
	int count_s;
	for(count_s=0; count_s<spatial_size; count_s++)
	{gsl_vector_complex_set(i_vector_gsl,count_s,buffer_gsl);}

	y_matrixes[count_solutions].initialization_from_gsl_vector(i_vector_gsl);
	gsl_vector_complex_free(i_vector_gsl);
    }

  });

/////
//for fast procedure
int current_K_base=lat->Nt/delta_array[lat->number_schur_iterations];
///first iteration (need this number for solution export)
int current_iteration_base=lat->number_schur_iterations-1;
for(int count_solutions=0;count_solutions<number_solutions;count_solutions++)
    current_i[count_solutions]=(current_timeslice[count_solutions][current_iteration_base+1]+1)%current_K_base;
/////////////////////////////////////
/////////////////////////////////
	omp_set_max_active_levels(1);
	for(int count_solutions=0; count_solutions<number_solutions; count_solutions++)
 	{

		gsl_matrix_complex* buffer_matrix_gsl;
		buffer_matrix_gsl=gsl_matrix_complex_calloc (spatial_size,spatial_size);

		number_parallel_threads_local=preferrable_number_threads_linalg(number_rhs, spatial_size*spatial_size*current_K_base);
		parallel_for(number_rhs, number_parallel_threads_local, [&](int count_rhs) {		
			doublecomplex* rhs;
			int overall_size;
			int nz;//number of nonzero elements in matrix;
			int blocks_number;
			int block_size;
			blocks_number=current_K_base;
			block_size=spatial_size;
			overall_size=blocks_number*block_size;
//construction of right-hand-side
			if ( !(rhs = doublecomplexMalloc(overall_size)) ) SUPERLU_ABORT("Malloc fails for rhs.");
			int count_v=0;
			complex element;
			int count_i, count_block;
			for(count_block=0; count_block<blocks_number; count_block++) {
				for(count_i=0; count_i<block_size; count_i++) {
					if(count_block==current_timeslice[count_solutions][lat->number_schur_iterations])
					{
					    element=y_matrixes[count_solutions].get_element(count_i,count_rhs);
					}
					else
					{
					    element=0.0;
					}
					rhs[count_v].r=element.re;
					rhs[count_v].i=element.im;
					count_v++;
				}
			}
			Gstat_t statistics;
			int      info;
			int_t      nprocs=1;
			SuperMatrix B1;
			zCreate_Dense_Matrix(&B1, overall_size, 1, rhs, overall_size, SLU_DN, SLU_Z, SLU_GE);

			StatAlloc(lat->A_calc.ncol, nprocs, sp_ienv(1), sp_ienv(2), &statistics);
			StatInit(lat->A_calc.ncol, nprocs, &statistics);
			trans_t transpose;
			transpose=TRANS;

			zgstrs (transpose, &(lat->L_calc), &(lat->U_calc),  lat->perm_r_calc,  lat->perm_c_calc, &B1, &statistics, &info);
//solution export
			DNformat* buffer=(DNformat*)B1.Store;
			doublecomplex* buffer_array=(doublecomplex*)buffer->nzval;

			count_v=0;
			for(count_block=0; count_block<blocks_number; count_block++) {
				for(count_i=0; count_i<block_size; count_i++) {
					if(count_block==current_i[count_solutions])
					{
					element=complex(buffer_array[count_v].r,buffer_array[count_v].i);
					gsl_complex buffer_local;
					GSL_SET_COMPLEX(&buffer_local,element.re,element.im);
					gsl_matrix_complex_set(buffer_matrix_gsl,count_i ,count_rhs ,buffer_local);
					}
					count_v++;
				}
			}
			SUPERLU_FREE (rhs);
			Destroy_SuperMatrix_Store(&B1);
			StatFree(&statistics);
		});
	        x_matrixes[count_solutions].initialization_from_gsl_matrix(buffer_matrix_gsl);
	        gsl_matrix_complex_free(buffer_matrix_gsl);
	}

/////////////////////////////////
///next iterations


number_parallel_threads_local=preferrable_number_threads_linalg(number_solutions, spatial_size*spatial_size*spatial_size);
parallel_for(number_solutions, number_parallel_threads_local, [&](int count_solutions) {

int current_K=lat->Nt/delta_array[lat->number_schur_iterations];
int current_iteration=lat->number_schur_iterations-1;

while(current_iteration>0)
{
    current_iteration--;
    current_K*=2;
    current_i[count_solutions]=(current_timeslice[count_solutions][current_iteration+1]+1)%current_K;
    if(current_i[count_solutions]%2==1)
    {;}
    else
    {
	int current_i_old=(current_timeslice[count_solutions][current_iteration+2]+1)%(current_K/2);
	matrix_type buffer_matrix(spatial_size);
	matrix_mult_matrix(&buffer_matrix, matrixes[current_iteration].array[2*current_i_old] ,&x_matrixes[count_solutions], -1.0);
	x_matrixes[count_solutions]=buffer_matrix;
    }
}

});

///////final iteration

	matrix_type*  h_matrix;
	if(_flag_exp_H==0) {;
//		h_matrix=(matrix_type*)lat->h_matrix_sparse;//placeholder for speedup using sparse matrixes
	} else {
		h_matrix=(matrix_type*)lat->h_matrix_dense;
	}

    for(int count_solutions=0; count_solutions<number_solutions; count_solutions++)
    {
	{
	matrix_type buffer_matrix1(spatial_size);
	matrix_mult_matrix(&buffer_matrix1, h_matrix ,&x_matrixes[count_solutions], -1.0);
	x_matrixes[count_solutions]=buffer_matrix1;
	}
////////
/////////////////
//////////////////////
//export
    

if(_flag_exp_H==1)
{
    propagator[time_slices[count_solutions]]=*((complex_square_dense_matrix*) (&x_matrixes[count_solutions]));
}
if(_flag_exp_H==0)
{;
	//placeholder for speedup using sparse matrixes
}


    }

///////////////////////
//freeing the memory
	delete[] x_matrixes;
	delete[] y_matrixes;


	for(int count_solutions=0;count_solutions<number_solutions;count_solutions++)
	    free(current_timeslice[count_solutions]);

	free(current_timeslice);
	free(current_i);
	free(time_sizes);
	free(delta_array);

};

void schur_propagators1_wrapper(fermionic_determinant_base* lat, complex_square_dense_matrix* propagators, int* time_slices, int number_solutions )
{
    if(_flag_exp_H==1)
    {
	schur_calc_propagators1_using_matrixes<complex_square_dense_matrix, complex_vector_dense>(lat,propagators, time_slices, number_solutions);
    }
    if(_flag_exp_H==0)
    {;
	//placeholder for speedup using sparse matrixes
    }
};

void schur_propagators1_all_non_iterative(fermionic_determinant_base* lat, complex_square_dense_matrix* propagators)//calculations of 1-shift propagators in all time slices (for exact computation of fermionic force)
{
    int count_t=0;
	{
	    for(count_t=0; count_t<lat->Nt/2; count_t++)
	    {
		int number[1];
		number[0]=count_t;
		schur_propagators1_wrapper(lat,propagators, number, 1);
	    }
	}
};


//goves diagonal propagators at the timeslices after the exp(-delta H). Example: time=0 means that it is propagator between exp(-delta H) and exp(fields_0)
void schur_propagators0_wrapper(fermionic_determinant_base* lat, complex_square_dense_matrix* propagators, int* time_slices, int number_solutions, bool flag_prepared )
{//flag_prepared=true means that non-diagonal blocks are already prepared in propagators
//standart calculation of non-diagonal propagators

    if(!flag_prepared)
    {
	if(_flag_exp_H==1)
	{
	    schur_calc_propagators1_using_matrixes<complex_square_dense_matrix, complex_vector_dense>(lat,propagators, time_slices, number_solutions);
	}
	if(_flag_exp_H==0)
	{;
	  //  schur_calc_propagators1_using_matrixes<complex_square_sparse_matrix, complex_vector_gsl>(lat,propagators, time_slices, number_solutions);
	}
    }
//now calculation of diagonal blocks
    int    spatial_size=lat->Nxy2;

    int count_solutions=0;
    for (count_solutions;count_solutions<number_solutions;count_solutions++)
    {
		lat->interaction_h_product(&(propagators[time_slices[count_solutions]]), time_slices[count_solutions], &(propagators[time_slices[count_solutions]]));
		if(time_slices[count_solutions]!=lat->Nt/2-1)
			propagators[time_slices[count_solutions]].invert_sign();
		
		matrix_subtract_one(&(propagators[time_slices[count_solutions]]));
		propagators[time_slices[count_solutions]].invert_sign();
		
    }

};

//goves diagonal propagators at the timeslices after the exp(fields).  Example: time=0 means that it is propagator after exp(fields_0)
void schur_propagators0_after_fields_wrapper(fermionic_determinant_base* lat, complex_square_dense_matrix* propagators, int* time_slices, int number_solutions )
{
//standart calculation of non-diagonal propagators
    if(_flag_exp_H==1)
    {
	schur_calc_propagators1_using_matrixes<complex_square_dense_matrix, complex_vector_dense>(lat,propagators, time_slices, number_solutions);
    }
    if(_flag_exp_H==0)
    {;
	//placeholder for speedup using sparse matrixes
    }

//now calculation of diagonal blocks
    int    spatial_size=lat->Nxy2;


    for (int count_solutions=0;count_solutions<number_solutions;count_solutions++)
    {
		lat-> matrix_mult_diag_r( &(propagators[time_slices[count_solutions]]), &(propagators[time_slices[count_solutions]]),  time_slices[count_solutions]);   	
	
		matrix_subtract_one(&(propagators[time_slices[count_solutions]]));
		propagators[time_slices[count_solutions]].invert_sign();
	
    }

};



//TODO rewrite as template for sparse matrixes (need conversion dense->sparse for propagator matrixes)
//here the time should be "physical"  0,1,2....lat->Nt/2
void schur_propagators1_iterative(fermionic_determinant_base* lat, complex_square_dense_matrix* propagators, int time_init, int time_fin)
//calculations of 1-shift propagators in all time slices time_init+1... time_fin
{//time_init - hubbard time, time_fin - also, both in the interval 0 ... lat->Nt/2-1
//propagators at tim_init should be already calculated
    int count_t=0;
    int spatial_size=lat->Nxy2;


    complex_square_dense_matrix buffer(spatial_size);
    complex_square_dense_matrix h_matrix(spatial_size);

    if(_flag_exp_H==0) {;
    	//h_matrix.import_from_sparse_matrix(lat->h_matrix_sparse);
    } else {
    	h_matrix=*(lat->h_matrix_dense);
    }

    for(count_t=time_init;count_t<time_fin;count_t++)
    {
    	lat->matrix_mult_diag_r( &(propagators[count_t+1]), &(propagators[count_t]), count_t);
	
	matrix_mult_matrix( &buffer, &(propagators[count_t+1]), &h_matrix, 1.0);
	matrix_mult_matrix( &(propagators[count_t+1]), lat->h_inv, &buffer, 1.0);
	lat->matrix_mult_diag_l_inv( &(propagators[count_t+1]), count_t+1,  &(propagators[count_t+1]));
	
    }
};






void schur_propagators1_all(fermionic_determinant_base* lat, complex_square_dense_matrix* propagators )//calculations of 1-shift propagators in all time slices (for exact computation of fermionic force)
{
	omp_set_max_active_levels(1);
    int count_block=0;
    int maxrange=1;
    {
	int count_r=1;
	for(count_r=1;count_r<=lat->number_schur_iterations;count_r++)
	{
	    maxrange*=2;
	}
    }
    int number_of_blocks=lat->Nt/maxrange;

	int    spatial_size=lat->Nxy2;

	int* initial_times;
	initial_times=(int*) calloc (number_of_blocks, sizeof(int));
	initial_times[0]=0;
	for(count_block=1; count_block<number_of_blocks; count_block++)
	{
	    initial_times[count_block]=initial_times[count_block-1]+maxrange/2;
	}

    schur_propagators1_wrapper(lat,propagators, initial_times, number_of_blocks);
	omp_set_max_active_levels(1);

	int number_parallel_threads_local=preferrable_number_threads_linalg(number_of_blocks,maxrange*spatial_size*spatial_size*spatial_size);
	parallel_for(number_of_blocks, number_parallel_threads_local, [&](int  count_block) 
	{
		schur_propagators1_iterative(lat, propagators, initial_times[count_block], initial_times[count_block]+maxrange/2-1);
	});

	free(initial_times);

};



void schur_propagators0_all(fermionic_determinant_base* lat, complex_square_dense_matrix* propagators )//calculations of 0-shift propagators in all time slices (for exact computation of fermionic force)
{
	schur_propagators1_all(lat, propagators );
	//conversion into shift - 0 propagators
	int    spatial_size=lat->Nxy2;

	omp_set_max_active_levels(1);
	int number_parallel_threads_local=preferrable_number_threads_linalg(lat->Nt/2,spatial_size*spatial_size*spatial_size);
	parallel_for(lat->Nt/2, number_parallel_threads_local, [&](int  count_solutions) 
	{
		lat->interaction_h_product(&(propagators[count_solutions]),count_solutions, &(propagators[count_solutions]));
		if(count_solutions!=lat->Nt/2-1)
			propagators[count_solutions].invert_sign();
		
		matrix_subtract_one(&(propagators[count_solutions]));
		propagators[count_solutions].invert_sign();
		
	
	});


};


#endif


