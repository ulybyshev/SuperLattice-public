#include "QMC/GSL_vector.h"




	complex_vector_gsl::complex_vector_gsl(int size_in) {
		size=size_in;
		Re=gsl_vector_calloc (size);
		Im=gsl_vector_calloc (size);
	}

	complex_vector_gsl::complex_vector_gsl(const complex_vector_gsl &A) {
		gsl_vector_free(Re);
		gsl_vector_free(Im);
		size=A.size;
		Re=gsl_vector_calloc (A.size);
		Im=gsl_vector_calloc (A.size);
		gsl_vector_memcpy(Re, A.Re);
		gsl_vector_memcpy(Im, A.Im);
	}
	complex_vector_gsl::~complex_vector_gsl() {
		gsl_vector_free(Re);
		gsl_vector_free(Im);
	}
	void complex_vector_gsl::format(int size_in) {
		gsl_vector_free(Re);
		gsl_vector_free(Im);
		size=size_in;
		Re=gsl_vector_calloc (size);
		Im=gsl_vector_calloc (size);
	}
	void complex_vector_gsl::set_element(int i, double  element) {
		gsl_vector_set (Re, i, element);
	}
	void complex_vector_gsl::set_element(int i, complex  element) {
		gsl_vector_set(Re, i, element.re);
		gsl_vector_set(Im, i, element.im);
	}
	complex complex_vector_gsl::get_element(int i) {
		complex res;
		res.re=gsl_vector_get (Re, i);
		res.im=gsl_vector_get (Im, i);
		return res;
	}
	//size of the vector should be the same
	void complex_vector_gsl::initialization_from_gsl_vector(gsl_vector_complex* H) {
		int i;
		complex m_element;
		if(size==H->size) {
			for(i=0; i<size; i++) {
				m_element=complex(GSL_REAL(gsl_vector_complex_get(H,i)), GSL_IMAG(gsl_vector_complex_get(H,i)) );
				set_element(i,m_element);
			}
		}
	}
	//size of the vector should be the same
	void complex_vector_gsl::export_to_gsl_vector(gsl_vector_complex* H) {
		int i;
		complex m_element;
		gsl_complex buffer;
		if(size==H->size) {
			for(i=0; i<size; i++) {
				m_element=get_element(i);
				GSL_SET_COMPLEX(&buffer,m_element.re,m_element.im);
				gsl_vector_complex_set(H,i,buffer);
			}
		}
	}
//output
	void complex_vector_gsl::print_vector(FILE* out_file) {
		int i;
		complex m_element;
		fprintf(out_file,"\n\n");
		fflush(out_file);
		for(i=0; i<size; i++) {
			m_element=this->get_element(i);
			fprintf(out_file,"%.5le *exp(I  %.5le)\n", fabs(m_element), phase(m_element)/3.1415926);
			fflush(out_file);
		}
	}
	void complex_vector_gsl::print_vector_re_im(FILE* out_file) {
		int i;
		complex m_element;
		fprintf(out_file,"\n\n");
		fflush(out_file);
		for(i=0; i<size; i++) {
			m_element=this->get_element(i);
			fprintf(out_file,"%.5le +I %.5le\n", m_element.re, m_element.im);
			fflush(out_file);
		}
	}
//arithmetics
//for all arithmetic functions: size should be the same
	complex_vector_gsl& complex_vector_gsl::operator = (const complex_vector_gsl &A) {
		if(size==A.size) {
			gsl_vector_memcpy (Re, A.Re);
			gsl_vector_memcpy (Im, A.Im);
		}
		return *this;
	}
	void complex_vector_gsl::set_zero() {
		int i=0;
		for(i=0; i<size; i++) {
			this->set_element(i,0.0);
		}
	}


void cv_copy(complex_vector_gsl* dest, complex_vector_gsl* source)
{
	dest->format(source->size);
	gsl_vector_memcpy (dest->Re, source->Re);
	gsl_vector_memcpy (dest->Im, source->Im);
}

//C=A+B
void  cv_plus (complex_vector_gsl* C, complex_vector_gsl* A, complex_vector_gsl* B)
{
	cv_copy(C,A);
	gsl_vector_add (C->Re, B->Re);
	gsl_vector_add (C->Im, B->Im);
}

//C=A-B
void  cv_minus (complex_vector_gsl* C, complex_vector_gsl* A,complex_vector_gsl* B)
{
	cv_copy(C,A);
	gsl_vector_scale (B->Re, -1.0);
	gsl_vector_scale (B->Im, -1.0);
	gsl_vector_add (C->Re, B->Re);
	gsl_vector_add (C->Im, B->Im);
	gsl_vector_scale (B->Re, -1.0);
	gsl_vector_scale (B->Im, -1.0);
}

//A=alpha*A
void  cv_mult_double (complex_vector_gsl* A, double alpha)
{
	gsl_vector_scale (A->Re, alpha);
	gsl_vector_scale (A->Im, alpha);
}

//A=alpha*A
void  cv_mult_complex (complex_vector_gsl* A, complex alpha)
{
	complex_vector_gsl buffer(A->size);
	cv_copy(&buffer,A);
	gsl_vector_scale (A->Re, alpha.re);
	gsl_vector_scale (A->Im, -alpha.im);
	gsl_vector_add (A->Re, A->Im);
	gsl_vector_scale (buffer.Re, alpha.im);
	gsl_vector_scale (buffer.Im, alpha.re);

	gsl_vector_memcpy (A->Im, buffer.Re);
	gsl_vector_add (A->Im, buffer.Im);
}

//A=diag_matrix*B
void  cv_mult_diagonal (complex_vector_gsl* A, complex_vector_gsl* diag, complex_vector_gsl* B)
{
	int j;
	for(j=0; j<A->size; j++) {
		A->set_element(j,B->get_element(j)*diag->get_element(j));
	}
}
//A=diag_matrix^{+}*B
void  cv_mult_diagonal_conj (complex_vector_gsl* A, complex_vector_gsl* diag, complex_vector_gsl* B)
{
	int j;
	for(j=0; j<A->size; j++) {
		A->set_element(j,B->get_element(j)*(~(diag->get_element(j))));
	}
}
