#include "QMC/dense_matrix_blas.h"


complex_square_dense_matrix::complex_square_dense_matrix(int size_in, int empty_par)
{
		size=size_in;
		size_t size_bytes=((2*size*size*sizeof(double))/_ALIGNMENT_BLOCK+1)*_ALIGNMENT_BLOCK;
		element = static_cast<double*>(std::aligned_alloc(_ALIGNMENT_BLOCK, size_bytes));
}

complex_square_dense_matrix::complex_square_dense_matrix(const complex_square_dense_matrix &A)
{	
		int N=2*A.size*A.size;
		int i;
	    size=A.size;

		element = static_cast<double*>(std::aligned_alloc(64, 2*size*size*sizeof(double)));


		#ifdef __OPENMP_USAGE
		//in order to avoid nesting
		if (!omp_in_parallel()) 
		{
    		#pragma omp parallel for num_threads(_QMC_openmp_threads)
    		for (int i = 0; i < N; i += _MEMCPY_CHUNK_SIZE) { // chunk size ~8KB for _MEMCPY_CHUNK_SIZE=1024
        		int chunk = std::min(_MEMCPY_CHUNK_SIZE, N - i);
        		memcpy(element + i,  A.element + i, chunk * sizeof(double));
    		}
		}
		else
		{
			memcpy(element,  A.element, N*sizeof(double));
		}
		#endif
		#ifndef __OPENMP_USAGE
		memcpy(element,  A.element, N*sizeof(double));
		#endif


}


complex_square_dense_matrix& complex_square_dense_matrix::operator=(const complex_square_dense_matrix& source)
{
	if(this != &source)
	{
		int N=2*source.size*source.size;

		if(size!=source.size)
		{
			std::free(element);
	    	size=source.size;
			element = static_cast<double*>(std::aligned_alloc(64, 2*size*size*sizeof(double)));
		}

		#ifdef __OPENMP_USAGE
		//in order to avoid nesting
		if (!omp_in_parallel()) 
		{
    		#pragma omp parallel for num_threads(_QMC_openmp_threads)
    		for (int i = 0; i < N; i += _MEMCPY_CHUNK_SIZE) { // chunk size ~8KB
        		int chunk = std::min(_MEMCPY_CHUNK_SIZE, N - i);
        		memcpy(element + i, source.element + i, chunk * sizeof(double));
    		}
		}
		else
		{
			memcpy(element, source.element, N*sizeof(double));
		}
		#endif
		#ifndef __OPENMP_USAGE
		memcpy(element, source.element, N*sizeof(double));
		#endif

	}
	return *this;
}


complex_square_dense_matrix::~complex_square_dense_matrix()
{
		std::free(element);
}

void complex_square_dense_matrix::format(int size_in, int empty_par)
{
		std::free(element);
		size=size_in;
		element = static_cast<double*>(std::aligned_alloc(64, 2*size*size*sizeof(double)));
}

void complex_square_dense_matrix::set_to_zero()
{
	std::memset(element, 0, 2*size*size*sizeof(double));
}


double complex_square_dense_matrix::largest_element()
{
	    int i,j;
	    double buffer=-1.0;
	    for(i=0;i<size; i++)
	    for(j=0;j<size; j++)
	    {
		double current_mod=fabs(get_element(i,j));
		if(buffer<current_mod)
		    buffer=current_mod;
	    }
	    return buffer;
}

	//size of the matrix should be the same
void complex_square_dense_matrix::initialization_from_gsl_matrix(gsl_matrix_complex* H)
{
	    int i,j;
	    for(i=0;i<size;i++)
	    for(j=0;j<size;j++)
	    {
		int index_joint=matrix_index(i,j);
		element[index_joint]=GSL_REAL(gsl_matrix_complex_get(H,i,j));
		element[index_joint+1]=GSL_IMAG(gsl_matrix_complex_get(H,i,j));
	    }

}

void complex_square_dense_matrix::initialization_from_gsl_vector(gsl_vector_complex* H)
{
	    int i,j;
	    for(i=0;i<size;i++)
	    for(j=0;j<size;j++)
	    {
		int index_joint=matrix_index(i,j);
		if(i==j)
		{
		    element[index_joint]=GSL_REAL(gsl_vector_complex_get(H,i));
		    element[index_joint+1]=GSL_IMAG(gsl_vector_complex_get(H,i));
		}
		else
		{
		    element[index_joint]=0.0;
		    element[index_joint+1]=0.0;
		}
	    }

}

/*
//placeholder for sparse matrix arithmetics
void complex_square_dense_matrix::import_from_sparse_matrix(complex_square_sparse_matrix* A)
{
	    int row_ind=0, col_ind=0;
	    for(row_ind=0;row_ind<this->size;row_ind++)
	    {
		for(col_ind=0;col_ind<this->size;col_ind++)
		{
		    this->set_element(row_ind, col_ind, A->get_element(row_ind, col_ind));
		}
	    }
}
*/

void complex_square_dense_matrix::export_to_gsl_matrix(gsl_matrix_complex* A)
{
	    int row_ind=0, col_ind=0;
	    complex m_element;
	    gsl_complex buffer;
	    for(row_ind=0;row_ind<this->size;row_ind++)
	    {
		for(col_ind=0;col_ind<this->size;col_ind++)
		{
		    m_element=this->get_element(row_ind, col_ind);
		    GSL_SET_COMPLEX(&buffer,m_element.re,m_element.im);
		    gsl_matrix_complex_set(A, row_ind, col_ind,buffer);
		}
	    }
}


void complex_square_dense_matrix::diagonalize(complex_square_dense_matrix* eigenvectors_out, complex_vector_dense* eigenvalues_out)
{
	gsl_matrix_complex* A=gsl_matrix_complex_calloc(this->size, this->size);
	gsl_matrix_complex* eigenvectors=gsl_matrix_complex_calloc(this->size, this->size);
	gsl_vector* eigenvalues=gsl_vector_calloc(this->size);
	gsl_eigen_hermv_workspace* WA=gsl_eigen_hermv_alloc(this->size);
	this->export_to_gsl_matrix(A);
	int res=gsl_eigen_hermv(A, eigenvalues, eigenvectors, WA);
	gsl_eigen_hermv_sort(eigenvalues, eigenvectors, GSL_EIGEN_SORT_VAL_ASC);
	gsl_matrix_complex_free(A);
	gsl_eigen_hermv_free(WA);
	eigenvectors_out->initialization_from_gsl_matrix(eigenvectors);
	eigenvalues_out->initialization_from_gsl_vector(eigenvalues);
	gsl_matrix_complex_free(eigenvectors);
	gsl_vector_free(eigenvalues);
}

/*
This function computes the eigenvalues and eigenvectors of the complex hermitian matrix A. 
Additional workspace of the appropriate size must be provided in w. 
The diagonal and lower triangular part of A are destroyed during the computation,
 but the strict upper triangular part is not referenced. The imaginary parts of the diagonal are assumed to be zero and are not referenced.
  The eigenvalues are stored in the vector eval and are unordered. 
  The corresponding complex eigenvectors are stored in the columns of the matrix evec.
   For example, the eigenvector in the first column corresponds to the first eigenvalue. 
   The eigenvectors are guaranteed to be mutually orthogonal and normalised to unit magnitude.
*/
	

//output
void complex_square_dense_matrix::print_matrix(FILE* out_file)
{
	    int i,j;
	    fprintf(out_file,"\n\n");fflush(out_file);
	    	for(i=0;i<size;i++)
	    	{
				for(j=0;j<size;j++)
				{	
				    complex buffer=this->get_element(i,j);
		    		fprintf(out_file,"%.5le *exp(I  %.5le)\t", fabs(buffer), phase(buffer)/3.1415926);fflush(out_file);
				}
				fprintf(out_file,"\n");fflush(out_file);

	    	}
}

void complex_square_dense_matrix::print_matrix_re_im(FILE* out_file)
{
	    int i,j;
	    fprintf(out_file,"\n\n");fflush(out_file);
	    	for(i=0;i<size;i++)
	    	{
				for(j=0;j<size;j++)
				{	
				    complex buffer=this->get_element(i,j);
		    		    fprintf(out_file,"%.5le+I  %.5le\t", buffer.re, buffer.im);fflush(out_file);
				}
				fprintf(out_file,"\n");fflush(out_file);

	    	}
}


//divide all values below main diagonal in the i_col-th column by diagonal value (diagonal is untouched)
void complex_square_dense_matrix::divide_by_diagonal(int i_col)
{
	    int i_row;
	    complex diag_element=this->get_element(i_col,i_col);
	    for(i_row=i_col+1;i_row<this->size;i_row++)
	    {
		this->set_element(i_col, i_row, this->get_element(i_col, i_row)/diag_element);
	    }
}


//divide all values in the i_col-th column by  some value
void complex_square_dense_matrix::divide_by_value(int i_col, complex div_element)
{
	    int i_row;
	    for(i_row=0;i_row<this->size;i_row++)
	    {
		this->set_element(i_col, i_row, this->get_element(i_col, i_row)/div_element);
	    }
}

void complex_square_dense_matrix::set_zero()//ell elements to zero
{
	    int i,j;
	    for(i=0;i<size;i++)
	    for(j=0;j<size;j++)
	    {
		this->set_element(i, j, 0.0);
	    }
	
}

void complex_square_dense_matrix::invert_sign()
{
	    for(int count=0;count<2*size*size;count++)
		element[count]=-element[count];
}



complex complex_square_dense_matrix::log_determinant()
{
	gsl_matrix_complex* DD;
	gsl_permutation* p_m;
	int* signes;
	int l=this->size;

	
	DD=gsl_matrix_complex_calloc(l,l);
	p_m=gsl_permutation_calloc(l);
	signes=(int*) malloc(l*sizeof(int));

	this->export_to_gsl_matrix(DD);

	gsl_linalg_complex_LU_decomp(DD,p_m,signes);
	complex det(0.0,0.0);
	for(int diag_index=0;diag_index<l; diag_index++)
	{
		gsl_complex diag_element=gsl_matrix_complex_get(DD, diag_index, diag_index);
		complex d_el(GSL_REAL(diag_element), GSL_IMAG(diag_element));
		det=det+complex(log(fabs(d_el)),phase(d_el));
	}
	det.im=det.im+ ( signes[0]>0 ? 0.0 : __PI );
	complex im1(0.0,1.0);
	complex phase_factor=exp(im1*det.im);
	det.im=phase(phase_factor);

	gsl_matrix_complex_free(DD);
	free(signes);
	gsl_permutation_free(p_m);
	return det;
}


void complex_square_dense_matrix::matrix_reg  ( double tolerance)
{
	complex_square_dense_matrix eigenvectors_out(this->size);
	complex_vector_dense eigenvalues_out(this->size);
	this->diagonalize( &eigenvectors_out, &eigenvalues_out);
	this->set_to_zero();

	for(int eigenvalue_count=0; eigenvalue_count<this->size;eigenvalue_count++)
	{
		complex current_eigenvalue=eigenvalues_out.get_element(eigenvalue_count);

		if(fabs(eigenvalues_out.get_element(eigenvalue_count))< tolerance)
			current_eigenvalue=current_eigenvalue + 1.0*tolerance;

		for(int i=0; i<this->size;i++)
		for(int j=0; j<this->size;j++)
		{
			complex current_element=this->get_element(i,j) + current_eigenvalue*eigenvectors_out.get_element(i, eigenvalue_count)*(~eigenvectors_out.get_element(j, eigenvalue_count));
			this->set_element(i,j, current_element);
		}
	}
}


complex complex_square_dense_matrix::determinant()
{


    std::vector<int> ipiv(size);
    int info;

    zgetrf_(&size, &size,   element, &size,  ipiv.data(),  &info);
	std::complex<double>* A = reinterpret_cast<std::complex<double>*>(element);

	std::complex<double> det = 1.0;

	for (int i = 0; i < size; ++i)
    	det *= A[i*size + i];

	int swaps = 0;
	for (int i = 0; i < size; ++i)
    	if (ipiv[i] != i+1) swaps++;

	if (swaps % 2)
    	det = -det;

	return complex(det.real(),det.imag());

/*

		//old version based on GNU GSL own implementation 

	gsl_matrix_complex* DD;
	gsl_permutation* p_m;
	int* signes;
	int l=this->size;

	
	DD=gsl_matrix_complex_calloc(l,l);
	p_m=gsl_permutation_calloc(l);
	signes=(int*) malloc(l*sizeof(int));

	this->export_to_gsl_matrix(DD);

	gsl_linalg_complex_LU_decomp(DD,p_m,signes);
	complex det(1.0,0.0);
	for(int diag_index=0;diag_index<l; diag_index++)
	{
		gsl_complex diag_element=gsl_matrix_complex_get(DD, diag_index, diag_index);
		complex d_el(GSL_REAL(diag_element), GSL_IMAG(diag_element));
		det=det*d_el;
	}
	det = det *( signes[0]>0 ? 1.0 : -1.0 );

	gsl_matrix_complex_free(DD);
	free(signes);
	gsl_permutation_free(p_m);
	return det;
*/

}

void matrix_copy(complex_square_dense_matrix* dest, complex_square_dense_matrix* source)
{	int i;
	int N;
	N=2*source->size*source->size;
	dest->format(source->size);
    	for(i=0;i<N;i++)
    	{
    		dest->element[i]=source->element[i];
    	}
}



//C=A+B

void matrix_plus (complex_square_dense_matrix* C, complex_square_dense_matrix* A,complex_square_dense_matrix* B)
{
    int i;
    int N;
    N=2*C->size*C->size;
    for(i=0;i<N;i++)
    	C->element[i]=A->element[i]+B->element[i];
}



//C=A-B

void matrix_minus (complex_square_dense_matrix* C, complex_square_dense_matrix* A,complex_square_dense_matrix* B)
{
    int i;
    int N;
    N=2*C->size*C->size;


	int number_parallel_threads_local=preferrable_number_threads_linalg(N, 1);
	parallel_for(N, number_parallel_threads_local, [&](int i) {		
		C->element[i]=A->element[i]-B->element[i];
	});


}


//A=alpha*A

void matrix_mult_double (complex_square_dense_matrix* A, double alpha)
{
    int i;
    int N;
    N=2*A->size*A->size;

    for(i=0;i<N;i++)
    	A->element[i]=alpha*A->element[i];

}




//A=alpha*A

void  matrix_mult_complex (complex_square_dense_matrix* A, complex alpha)
{
	int i,j;
    for(i=0;i<A->size;i++)
    {
	for(j=0;j<A->size;j++)
	{
	    A->set_element(i,j,A->get_element(i,j)*alpha);
	}
    }
}



//C=A*B
//C should be different from both A and B
void  matrix_mult_matrix  (complex_square_dense_matrix* C, complex_square_dense_matrix* A,complex_square_dense_matrix* B, double alpha)
{

    double alpha_arr[2];
    double beta_arr[2];

    alpha_arr[0]=alpha;
    alpha_arr[1]=0.0;

    beta_arr[0]=0.0;
    beta_arr[1]=0.0;
	//calls optimised BLAS if this optimised blas (e.g. MKL) is linked before gslcblas
      cblas_zgemm(  CblasRowMajor,   CblasNoTrans,  CblasNoTrans, A->size,A->size,A->size, alpha_arr, A->element,A->size, B->element,A->size , beta_arr, C->element, A->size);

}



//C=A*B
//C should be different from both A and B
void  matrix_mult_matrix_openmp  (complex_square_dense_matrix* C, complex_square_dense_matrix* A,complex_square_dense_matrix* B)
{//TODO rewrite for general case, when block division is done for any matrix size optimally
#ifdef __OPENMP_USAGE
    double alpha_arr[2];
    double beta_arr[2];
	double beta0_arr[2];

    alpha_arr[0]=1.0;
    alpha_arr[1]=0.0;

    beta_arr[0]=1.0;
    beta_arr[1]=0.0;

	beta0_arr[0]=0.0;
    beta0_arr[1]=0.0;


	bool flag_success=false;
	int number_threads_local=1;
	int number_threads_local_old=1;
	int KB=1;
	int MB=C->size/KB;
	while (!flag_success && _QMC_openmp_threads!=1 && KB<C->size/2)
	{
		KB*=2;
		if(C->size%KB!=0)
		{
			KB/=2;
			break;
		}
		MB=C->size/KB;
		number_threads_local= preferrable_number_threads_linalg( 1LL*KB*KB, 4LL*MB*MB*MB);
		if(number_threads_local==_QMC_openmp_threads)
			flag_success=true;
		else if(number_threads_local<=number_threads_local_old)
			flag_success=true;

		number_threads_local_old=number_threads_local;
	}
	

	if(number_threads_local==1)
		 matrix_mult_matrix  (C, A,B,1.0);
	else
	{
		#pragma omp parallel for num_threads(number_threads_local) schedule(guided)	
		for (int c = 0; c < KB*KB; c++) 
		{
        	int i=c/KB;
			int j=c%KB;
	
			for(int k=0; k<KB; k++)
			{
				//calls optimised BLAS if this optimised blas (e.g. MKL) is linked before gslcblas
     		 	cblas_zgemm(  CblasRowMajor,   CblasNoTrans,  CblasNoTrans, MB,  MB, MB, alpha_arr, A->element + 2*(i*MB *  A->size + k*MB ), A->size, B->element + 2*(k*MB *  B->size + j*MB ) ,B->size , k==0 ? beta0_arr : beta_arr, C->element + 2*(i*MB *  C->size + j*MB ), C->size);
			}
    	}
	}
#else
	 matrix_mult_matrix  (C, A,B,1.0);
#endif	 
}


//C=A*diag(vector)
//multiplication on diagonal matrix(main diagonal is represented by  vector)
void matrix_mult_diag_r (complex_square_dense_matrix* C, complex_square_dense_matrix* A, complex_vector_gsl* diag)
{
    int i, j;
    complex buffer;
	for(j=0;j<C->size;j++)
	{
	    buffer=diag->get_element(j);
	    for(i=0;i<C->size;i++)
	    {
		C->set_element(i,j,A->get_element(i, j)*buffer);
	    }
	}
}
//C=diag(vector)*A
void matrix_mult_diag_l (complex_square_dense_matrix* C,complex_vector_gsl* diag ,complex_square_dense_matrix* A )
{
    int i, j;
    complex buffer;
    for(i=0;i<C->size;i++)
    {
        buffer=diag->get_element(i);
        for(j=0;j<C->size;j++)
        {
		C->set_element(i,j,A->get_element(i, j)*buffer);
	}
    }
}


//b=Cx
void matrix_mult_vector (complex_square_dense_matrix* C, complex_vector_gsl* x, complex_vector_gsl* b)
{
    int ind_col, ind_row;
    complex buffer;
    for(ind_row=0;ind_row<C->size;ind_row++)
    {
	buffer=0.0;
	for(ind_col=0;ind_col<C->size;ind_col++)
	{
	    buffer=buffer+C->get_element(ind_row, ind_col)*x->get_element(ind_col);
	}
	b->set_element(ind_row, buffer);
    }
}
void matrix_mult_vector_conj (complex_square_dense_matrix* C, complex_vector_gsl* x, complex_vector_gsl* b)
{
    int ind_col, ind_row;
    complex buffer;
    for(ind_row=0;ind_row<C->size;ind_row++)
    {
	buffer=0.0;
	for(ind_col=0;ind_col<C->size;ind_col++)
	{
	    buffer=buffer+ ~(C->get_element(ind_col, ind_row))*x->get_element(ind_col);
	}
	b->set_element(ind_row, buffer);
    }
}



//C=A*diag(vector)
//multiplication on diagonal matrix(main diagonal is represented by  vector)
void matrix_mult_diag_r (complex_square_dense_matrix* C, complex_square_dense_matrix* A, complex_vector_dense* diag)
{
    int i, j;
    complex buffer;
	for(j=0;j<C->size;j++)
	{
	    buffer=diag->get_element(j);
	    for(i=0;i<C->size;i++)
	    {
		C->set_element(i,j,A->get_element(i, j)*buffer);
	    }
	}
}
/* alternative version with BLAS functions: marginally faster, but causes segfault sometimes
void matrix_mult_diag_r (complex_square_dense_matrix* C, complex_square_dense_matrix* A, complex_vector_dense* diag)
{
    int i, j;
    double alpha_arr[2];
    for(i=0;i<2*C->size;i+=2)
    {
	alpha_arr[0]=diag->element[i];
	alpha_arr[1]=diag->element[i+1];
	  cblas_zcopy(C->size,A->element+j,C->size, C->element+j,C->size);
	  cblas_zscal(C->size, alpha_arr, C->element+j, C->size);
	j+=2;
    }
}*/

//C=diag(vector)*A
void matrix_mult_diag_l (complex_square_dense_matrix* C,complex_vector_dense* diag ,complex_square_dense_matrix* A )
{
    int i, j=0;
    double alpha_arr[2];

    for(i=0;i<2*C->size;i+=2)
    {
	alpha_arr[0]=diag->element[i];
	alpha_arr[1]=diag->element[i+1];
	  cblas_zcopy(C->size,A->element+j,1, C->element+j,1);
	  cblas_zscal(C->size, alpha_arr, C->element+j, 1);
	j+=2*C->size;
    }
}






//b=Cx

void matrix_mult_vector (complex_square_dense_matrix* C, complex_vector_dense* x, complex_vector_dense* b)
{
    double alpha_arr[2];
    alpha_arr[0]=1.0;
    alpha_arr[1]=0.0;

    double beta_arr[2];
    beta_arr[0]=0.0;
    beta_arr[1]=0.0;

      cblas_zgemv(  CblasRowMajor,  CblasNoTrans, C->size, C->size, alpha_arr, C->element, C->size, x->element,1,beta_arr,b->element, 1);

}
void matrix_mult_vector_conj (complex_square_dense_matrix* C, complex_vector_dense* x, complex_vector_dense* b)
{
    double alpha_arr[2];
    alpha_arr[0]=1.0;
    alpha_arr[1]=0.0;

    double beta_arr[2];
    beta_arr[0]=0.0;
    beta_arr[1]=0.0;


      cblas_zgemv(  CblasRowMajor,  CblasConjTrans, C->size, C->size, alpha_arr, C->element, C->size, x->element,1,beta_arr,b->element, 1);

}

//C=A^{-1}  (A and C can be the same)
void matrix_inv  (complex_square_dense_matrix* A_inv, complex_square_dense_matrix* A)
{
	gsl_matrix_complex* AD = gsl_matrix_complex_calloc(A->size,A->size);
	gsl_matrix_complex* CD = gsl_matrix_complex_calloc(A->size,A->size);

	gsl_permutation* p_m = gsl_permutation_calloc(A->size);
	int* signes=(int*) malloc(A->size*sizeof(int));
	A->export_to_gsl_matrix(AD);

	  gsl_linalg_complex_LU_decomp(AD,p_m,signes);
	  gsl_linalg_complex_LU_invert(AD,p_m,CD);

	A_inv->initialization_from_gsl_matrix(CD);
	
	gsl_matrix_complex_free(AD);
	gsl_matrix_complex_free(CD);
	gsl_permutation_free(p_m);
	free(signes);
}


void matrix_exp  (complex_square_dense_matrix* A_exp, complex_square_dense_matrix* A, complex sigma)
{
	complex_square_dense_matrix eigenvectors_out(A->size);
	complex_vector_dense eigenvalues_out(A->size);
	A->diagonalize( &eigenvectors_out, &eigenvalues_out);
	A_exp->format(A->size);
	A_exp->set_to_zero();

	for(int eigenvalue_count=0; eigenvalue_count<A->size;eigenvalue_count++)
	{
		complex exp_factor=exp(sigma*eigenvalues_out.get_element(eigenvalue_count));
		for(int i=0; i<A->size;i++)
		for(int j=0; j<A->size;j++)
		{
			complex current_element=A_exp->get_element(i,j) + exp_factor*eigenvectors_out.get_element(i, eigenvalue_count)*(~eigenvectors_out.get_element(j, eigenvalue_count));
			A_exp->set_element(i,j, current_element);
		}
	}
}

//C=C-I
void matrix_subtract_one (complex_square_dense_matrix* C)
{
	for(int i=0;i<C->size;i++)
	{
		C->set_element(i,i,C->get_element(i, i)-1.0);
	}
}

//C=C+I
void matrix_add_one (complex_square_dense_matrix* C)
{
	for(int i=0;i<C->size;i++)
	{
		C->set_element(i,i,C->get_element(i, i)+1.0);
	}
}






complex_square_dense_matrix_float::complex_square_dense_matrix_float(int size_in, int empty_par)
{
		size=size_in;
		element = static_cast<float*>(std::aligned_alloc(64, 2*size*size*sizeof(float)));
}

complex_square_dense_matrix_float::complex_square_dense_matrix_float(const complex_square_dense_matrix_float &A)
{	
		int N=2*A.size*A.size;
		int i;
	    size=A.size;

	   element = static_cast<float*>(std::aligned_alloc(64, 2*size*size*sizeof(float)));

	    	for(i=0;i<N;i++)
			{
				element[i]=A.element[i];
			}
}


complex_square_dense_matrix_float& complex_square_dense_matrix_float::operator=(const complex_square_dense_matrix_float& source)
{
	if(this != &source)
	{
		int N=2*source.size*source.size;

		if(size!=source.size)
		{
	    	std::free(element);
	    	size=source.size;
	    	element = static_cast<float*>(std::aligned_alloc(64, 2*size*size*sizeof(float)));
		}
		#ifdef __OPENMP_USAGE
		//in order to avoid nesting
		if (!omp_in_parallel()) 
		{
    		#pragma omp parallel for num_threads(_QMC_openmp_threads)
    		for (int i = 0; i < N; i += _MEMCPY_CHUNK_SIZE) { // chunk size ~4KB for _MEMCPY_CHUNK_SIZE=1024
        		int chunk = std::min(_MEMCPY_CHUNK_SIZE, N - i);
        		memcpy(element + i, source.element + i, chunk * sizeof(float));
    		}
		}
		else
		{
			memcpy(element, source.element, N*sizeof(float));
		}
		#endif
		#ifndef __OPENMP_USAGE
		memcpy(element, source.element, N*sizeof(float));
		#endif

	}
	return *this;
}

complex_square_dense_matrix_float::~complex_square_dense_matrix_float()
{
		std::free(element);
}

void complex_square_dense_matrix_float::format(int size_in, int empty_par)
{
		std::free(element);
		size=size_in;
		element = static_cast<float*>(std::aligned_alloc(64, 2*size*size*sizeof(float)));
}

void complex_square_dense_matrix_float::set_to_zero()
{
	std::memset(element, 0, 2*size*size*sizeof(float));
}

double complex_square_dense_matrix_float::largest_element()
{
	    int i,j;
	    double buffer=-1.0;
	    for(i=0;i<size; i++)
	    for(j=0;j<size; j++)
	    {
		double current_mod=fabs(get_element(i,j));
		if(buffer<current_mod)
		    buffer=current_mod;
	    }
	    return buffer;
}


void matrix_minus (complex_square_dense_matrix_float* C, complex_square_dense_matrix_float* A,complex_square_dense_matrix_float* B)
{
    int i;
    int N;
    N=2*C->size*C->size;

	 int number_parallel_threads_local=preferrable_number_threads_linalg(N, 1);
		parallel_for(N, number_parallel_threads_local, [&](int i) {		
			C->element[i]=A->element[i]-B->element[i];
	});

}