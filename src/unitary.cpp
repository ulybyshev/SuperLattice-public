#include "unitary.h"

unitary_matrix::unitary_matrix(int size, double* parameters_input) //initialization by zero parameters
{
	N=size;
	parameters=new double[N*N];
	elements=new complex*[N];
	for(int line_index=0; line_index<N;line_index++)
	{
		elements[line_index]=new complex[N];
	}
	if(parameters_input!=NULL)
	{
		for(int par_index=0; par_index<N*N;par_index++)
		{
			parameters[par_index]=parameters_input[par_index];
		}
	}
	else
	{
		for(int par_index=0; par_index<N*N;par_index++)
		{
			parameters[par_index]=0.0;
		}
	}

	this->compute_elements();
}
unitary_matrix::unitary_matrix(const unitary_matrix &U)
{
	N=U.N;
	parameters=new double[N*N];
	elements=new complex*[N];
	for(int line_index=0; line_index<N;line_index++)
	{
		elements[line_index]=new complex[N];
	}
	for(int par_index=0; par_index<N*N;par_index++)
	{
		parameters[par_index]=U.parameters[par_index];
	}
	this->compute_elements();
}
unitary_matrix::~unitary_matrix()
{
	for(int line_index=0; line_index<N;line_index++)
	{
		delete [] elements[line_index];
	}
	delete[] elements;
	delete[] parameters;
}

void unitary_matrix::read_from_file(FILE* file_input)
{	
	for(int par_index=0; par_index<N*N;par_index++)
	{
		fscanf(file_input, "%le", &(parameters[par_index]));
	}
	this->compute_elements();
}
void unitary_matrix::compute_elements()
{
	gsl_eigen_hermv_workspace* Workspace;
	Workspace=gsl_eigen_hermv_alloc(N);
	gsl_matrix_complex* A=gsl_matrix_complex_calloc(N, N);
	gsl_matrix_complex* U=gsl_matrix_complex_calloc(N, N);
	gsl_matrix_complex* W=gsl_matrix_complex_calloc(N, N);
	gsl_vector* spectrum=gsl_vector_calloc(N);

	//filling of the herimitian matrix A
	int index_parameter_a=0;
	int index_parameter_b=N*(N+1)/2;
	for(int i=0;i<N;i++)
	for(int j=i;j<N;j++)
	{
		gsl_complex buffer, buffer_herm;
		if(i==j)
			GSL_SET_COMPLEX(&buffer,parameters[index_parameter_a],0.0);
		else
		{
			GSL_SET_COMPLEX(&buffer,parameters[index_parameter_a],parameters[index_parameter_b]);
			GSL_SET_COMPLEX(&buffer_herm,parameters[index_parameter_a],-parameters[index_parameter_b]);
			index_parameter_b++;
		}
		gsl_matrix_complex_set(A,i,j,buffer);
		if(i!=j)
			gsl_matrix_complex_set(A,j,i,buffer_herm);
		index_parameter_a++;
	}
	//diagonalization of the hermitian matrix A
	gsl_eigen_hermv(A,spectrum,W,Workspace);
	gsl_eigen_hermv_free(Workspace);

	//computation of the unitary matrix U
	for(int i=0;i<N;i++)
	for(int j=0;j<N;j++)
	{
		elements[i][j]=0.0;
		for(int p=0;p<N;p++)
		{
			complex W_ip=complex(GSL_REAL(gsl_matrix_complex_get(W,i,p)), GSL_IMAG(gsl_matrix_complex_get(W,i,p)));
			complex W_jp=complex(GSL_REAL(gsl_matrix_complex_get(W,j,p)), GSL_IMAG(gsl_matrix_complex_get(W,j,p)));
			complex iD_p=complex(0.0, gsl_vector_get(spectrum,p));
			elements[i][j]=elements[i][j]+W_ip*exp(iD_p)*~W_jp;
		}		

	}
	gsl_matrix_complex_free(A);
	gsl_matrix_complex_free(U);
	gsl_matrix_complex_free(W);
	gsl_vector_free(spectrum);
}

void unitary_matrix::test_unitarity(FILE* test_file_output)
{
	this->compute_elements();
	fprintf(test_file_output, "U matrix:\n");fflush(test_file_output);
	for(int i=0;i<N*N;i++)
	{
		fprintf(test_file_output, "%.15le\n", parameters[i]);
	}
	for(int i=0;i<N;i++)
	{
	for(int j=0;j<N;j++)
	{
		complex current_element=elements[i][j];
		fprintf(test_file_output, "%.5le %.5le\t", current_element.re, current_element.im);
	}
		fprintf(test_file_output, "\n");fflush(test_file_output);
	}
	fprintf(test_file_output, "RESULT OF herm(U)*U product:\n");fflush(test_file_output);
	for(int i=0;i<N;i++)
	{
	for(int j=0;j<N;j++)
	{
		complex current_element=0.0;
		for(int p=0;p<N;p++)
		{
			current_element=current_element+~elements[p][i]*elements[p][j];
		}
		fprintf(test_file_output, "%.5le %.5le\t", current_element.re, current_element.im);
	}
		fprintf(test_file_output, "\n");fflush(test_file_output);
	}
}

void unitary_matrix::initialize_random_parameters()
{
	for(int i=0;i<this->number_parameters();i++)
	{
		set_parameter(i,10.0*((double)rand()/(double)RAND_MAX-0.5));
	}
	this->compute_elements();
}

int unitary_matrix::number_parameters()
{
	return N*N;
}


double unitary_matrix::get_parameter(int index)
{
	if(index<this->number_parameters() && index>=0)
		return parameters[index];
	else
		return 0.0;
}
void unitary_matrix::set_parameter(int index, double value)
{
	if(index<this->number_parameters() && index>=0)
		parameters[index]=value;
}



void orthogonal_matrix::initialize_random_parameters()
{
	for(int i=0;i<this->number_parameters();i++)
	{
		set_parameter(i,10.0*((double)rand()/(double)RAND_MAX-0.5));
	}
	this->compute_elements();
}

int orthogonal_matrix::number_parameters()
{
	return N*(N-1)/2;
}
double orthogonal_matrix::get_parameter(int index)
{
	if(index<this->number_parameters() && index>=0)
		return parameters[index+b_index_shift];
	else
		return 0.0;
}
void orthogonal_matrix::set_parameter(int index, double value)
{
	if(index<this->number_parameters() && index>=0)
		parameters[b_index_shift+index]=value;
}
