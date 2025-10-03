#include "QMC/dense_vector.h"


//complex vector operations for dense matrixes (BLAS format)
	complex_vector_dense::complex_vector_dense(int size_in)
	{
	    size=size_in;
	    element=new double [2*size];
	    int i;
	    for(i=0;i<2*size;i++)
	    {
		element[i]=0.0;
	    }

	}
	complex_vector_dense::complex_vector_dense(const complex_vector_dense &A)
	{
	    size=A.size;
	    element=new double [2*size];
	    int i;
	    for(i=0;i<2*size;i++)
	    {
		element[i]=A.element[i];
	    }
	}

complex_vector_dense& complex_vector_dense::operator=(const complex_vector_dense& source)
{
	if(this != &source)
	{
	    delete[] element;
		size=source.size;
	    element=new double [2*size];
	    int i;
	    for(i=0;i<2*size;i++)
	    {
		element[i]=source.element[i];
	    }
	}
	return *this;
}

	complex_vector_dense::~complex_vector_dense()
	{
	    delete[] element;
	}
	void complex_vector_dense::format(int size_in)
	{
	    delete[] element;
	    size=size_in;
	    element=new double [2*size];
	    int i;
	    for(i=0;i<2*size;i++)
	    {
		element[i]=0.0;
	    }
	}

	void complex_vector_dense::set_element(int i, double  element_in)
	{
	    element[2*i]=element_in;
	    element[2*i+1]=0.0;
	}
	void complex_vector_dense::set_element(int i, complex  element_in)
	{
	    element[2*i]=element_in.re;
	    element[2*i+1]=element_in.im;
	}
	complex complex_vector_dense::get_element(int i) const
	{
	    return complex(element[2*i],element[2*i+1]);
	}

	//size of the vector should be the same
	void complex_vector_dense::initialization_from_gsl_vector(gsl_vector_complex* H)
	{
	    int i;
	    complex m_element;
	    if(size==H->size)
	    {
	    for(i=0;i<size;i++)
	    {
		m_element=complex(GSL_REAL(gsl_vector_complex_get(H,i)), GSL_IMAG(gsl_vector_complex_get(H,i)) );
		set_element(i,m_element);
	    }
	    }
	}

	void complex_vector_dense::initialization_from_gsl_vector(gsl_vector* H)
	{
		int i;
	    complex m_element;
	    if(size==H->size)
	    {
	    for(i=0;i<size;i++)
	    {
		m_element=complex(gsl_vector_get(H,i), 0.0 );
		set_element(i,m_element);
	    }
	    }
	}

	//size of the vector should be the same
	void complex_vector_dense::export_to_gsl_vector(gsl_vector_complex* H)
	{
	    int i;
	    complex m_element;
	    gsl_complex buffer;
	    if(size==H->size)
	    {
	    for(i=0;i<size;i++)
	    {
		m_element=get_element(i);
		GSL_SET_COMPLEX(&buffer,m_element.re,m_element.im);
		gsl_vector_complex_set(H,i,buffer);
	    }
	    }
	}

//output
	void complex_vector_dense::print_vector(FILE* out_file)
	{
	    int i;
	    complex m_element;
	    fprintf(out_file,"\n\n");fflush(out_file);
	    for(i=0;i<size;i++)
	    {
		m_element=this->get_element(i);
		fprintf(out_file,"%.5le *exp(I  %.5le)\n", fabs(m_element), phase(m_element)/3.1415926);fflush(out_file);
	    }
	}
	void complex_vector_dense::print_vector_re_im(FILE* out_file)
	{
	    int i;
	    complex m_element;
	    fprintf(out_file,"\n\n");fflush(out_file);
	    for(i=0;i<size;i++)
	    {
		m_element=this->get_element(i);
		fprintf(out_file,"%.5le +I %.5le\n", m_element.re, m_element.im);fflush(out_file);
	    }
	}


	//arithmetics
//for all arithmetic functions: size should be the same
	

	//set_zero
	void complex_vector_dense::set_zero()
	{
	    int i=0;
	    for(i=0;i<size;i++)
	    {
		this->set_element(i,0.0);
	    }
	}


void cv_copy(complex_vector_dense* dest, complex_vector_dense* source)
{
      cblas_zcopy(dest->size,source->element,1,dest->element,1);
}


//TODO optimize through BLAS call
complex product(complex_vector_dense* left, complex_vector_dense* right, bool flag_conj=false)
{
	complex result(0.0,0.0);
	if(left->size!=right->size)
		return result;
	if(flag_conj)
	for(int count_el=0; count_el<left->size;count_el++)
		result=result+ ~left->get_element(count_el)*right->get_element(count_el);
	else
	for(int count_el=0; count_el<left->size;count_el++)
		result=result+ left->get_element(count_el)*right->get_element(count_el);	

	return result;
}


//C=A+B
void  cv_plus (complex_vector_dense* C, complex_vector_dense* A, complex_vector_dense* B)
{
    cv_copy(C,A);
    double alpha_arr[2];
    alpha_arr[0]=1.0;
    alpha_arr[1]=0.0;
      cblas_zaxpy(C->size,alpha_arr, B->element,1, C->element,1);
}

//C=A-B
void  cv_minus (complex_vector_dense* C, complex_vector_dense* A,complex_vector_dense* B)
{
    cv_copy(C,A);
    double alpha_arr[2];
    alpha_arr[0]=-1.0;
    alpha_arr[1]=0.0;
      cblas_zaxpy(C->size,alpha_arr, B->element,1, C->element,1);
}


//A=alpha*A
void  cv_mult_double (complex_vector_dense* A, double alpha)
{
    
    double alpha_arr[2];
    alpha_arr[0]=alpha;
    alpha_arr[1]=0.0;
      cblas_zscal(A->size, alpha_arr, A->element, 1);
}

//A=alpha*A
void  cv_mult_complex (complex_vector_dense* A, complex alpha)
{

    double alpha_arr[2];
    alpha_arr[0]=alpha.re;
    alpha_arr[1]=alpha.im;
      cblas_zscal(A->size, alpha_arr, A->element, 1);
}

//A=diag_matrix*B
void  cv_mult_diagonal (complex_vector_dense* A, complex_vector_dense* diag, complex_vector_dense* B)
{
    int j;
    for(j=0;j<A->size;j++)
    {
	A->set_element(j,B->get_element(j)*diag->get_element(j));
    }
}
//A=diag_matrix^{+}*B
void  cv_mult_diagonal_conj (complex_vector_dense* A, complex_vector_dense* diag, complex_vector_dense* B)
{
    int j;
    for(j=0;j<A->size;j++)
    {
	A->set_element(j,B->get_element(j)*(~(diag->get_element(j))));
    }
}
