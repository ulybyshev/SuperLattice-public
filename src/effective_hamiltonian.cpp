#include "effective_hamiltonian.h"

void block_parameters(int size, int number_threads, int thread_index, int* block_start, int* block_end)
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

void rational_function::add_element(complex coefficient_in, double energy_in)
{
	if(number_nonzero_elements<current_array_size)
	{
		coefficients[number_nonzero_elements]=coefficient_in;
		energies[number_nonzero_elements]=energy_in;
		number_nonzero_elements++;
	}
	else
	{
		increase_size();
		coefficients[number_nonzero_elements]=coefficient_in;
		energies[number_nonzero_elements]=energy_in;
		number_nonzero_elements++;		
	}

}

void rational_function::increase_size()
{
	current_array_size*=2;
	complex* coefficients_new=new complex[current_array_size];
	double* energies_new=new double[current_array_size];
	for(long int i=0;i<number_nonzero_elements;i++)
	{
		coefficients_new[i]=coefficients[i];
		energies_new[i]=energies[i];
	}
	delete[]coefficients;
	delete[]energies;
	coefficients=coefficients_new;
	energies=energies_new;
}
rational_function::rational_function(long int prospected_number_of_elements)
{
	current_array_size=prospected_number_of_elements;
	number_nonzero_elements=0;
	coefficients=new complex[current_array_size];
	energies=new double[current_array_size];
}
rational_function::~rational_function()
{
	delete[]coefficients;
	delete[]energies;
}
complex rational_function::compute (double E)
{
	complex result=0.0;
	for(long int count_element=0;count_element<number_nonzero_elements;count_element++)
		result=result+coefficients[count_element]/(E-energies[count_element]);
	return result;
}

int rational_function::optimize_structure(unsigned long long int Npoints)
{
	if(Npoints>number_nonzero_elements)
		return 0;
	//search for maximal energy
	double e_max=energies[0];
	double e_min=energies[0];
	for(unsigned long long int count_en=0; count_en<number_nonzero_elements;count_en++)
	{
		if(e_max<energies[count_en])
			e_max=energies[count_en];
		if(e_min>energies[count_en])
			e_min=energies[count_en];
	}

	double e_interval=(e_max-e_min)/(double)(Npoints-1);
	complex* coefficients_new=(complex*) calloc(Npoints, sizeof(complex));
	double* energies_new=new double[Npoints];

	for(unsigned long long int count_en=0; count_en<Npoints;count_en++)
	{	
		energies_new[count_en]=e_min+e_interval*0.5+e_interval*(double)count_en;
	}
	for(unsigned long long int count_en=0; count_en<number_nonzero_elements;count_en++)
	{
		unsigned long long int index_interval=(unsigned long long int)floor( (energies[count_en]-e_min)/e_interval  + 0.00001);
		if(index_interval>=Npoints)
			continue;
		coefficients_new[index_interval]=coefficients_new[index_interval] + coefficients[count_en];
	}


	complex* coefficients_final=(complex*) calloc(Npoints, sizeof(complex));
	double* energies_final=new double[Npoints];
	unsigned long long int final_nonzero_count=0;
	for(unsigned long long int count_en=0; count_en<Npoints;count_en++)
	{
		if(fabs(coefficients_new[count_en])>__PRECISION_ED)
		{
			energies_final[final_nonzero_count]=energies_new[count_en];
			coefficients_final[final_nonzero_count]=coefficients_new[count_en];
			final_nonzero_count++;
		}
	}

	delete[]coefficients;
	delete[]energies;

	free(coefficients_new);
	delete[]energies_new;

	coefficients=coefficients_final;
	energies=energies_final;

	number_nonzero_elements=final_nonzero_count;
	current_array_size=Npoints;
	return 1;
}



/*
//old version: simple funding of coinsiding arguments
void rational_function::optimize_structure()
{
    if(number_nonzero_elements>10)
    {
	complex* coefficients_new=new complex[current_array_size];
	double* energies_new=new double[current_array_size];
	
	coefficients_new[0]=coefficients[0];
	energies_new[0]=energies[0];
	long int count_nonequivalent_elements=1;

	for(long int i=1;i<number_nonzero_elements;i++)
	{
		bool flag_coincidence=false;
		long int index_coincidence=-10;
		for(long int j=0;j<count_nonequivalent_elements;j++)
		{
			if(fabs(energies[i] - energies_new[j])<__PRECISION_ED)
			{
				flag_coincidence=true;
				index_coincidence=j;
				break;
			}  
		}
		if(!flag_coincidence)
		{
			coefficients_new[count_nonequivalent_elements]=coefficients[i];
			energies_new[count_nonequivalent_elements]=energies[i];
			count_nonequivalent_elements++;

		}
		else
		{
			coefficients_new[index_coincidence]=coefficients_new[index_coincidence]+coefficients[i];
		}
	}

	delete[]coefficients;
	delete[]energies;
	coefficients=new complex[count_nonequivalent_elements];
	energies=new double[count_nonequivalent_elements];
	for(long int j=0;j<count_nonequivalent_elements;j++)
	{
		coefficients[j]=coefficients_new[j];
		energies[j]=energies_new[j];
	}
	number_nonzero_elements=count_nonequivalent_elements;
	current_array_size=count_nonequivalent_elements;

	delete[]coefficients_new;
	delete[]energies_new;
    }
}
*/

void rational_function::print_rational_function(FILE* file_out)
{
	fprintf(file_out, "%ld\n", number_nonzero_elements);fflush(file_out);
	for(long int count_elements=0; count_elements<number_nonzero_elements;count_elements++)
	{
		fprintf(file_out, "%.15le\t%.15le\t%.15le\n", energies[count_elements], coefficients[count_elements].re,coefficients[count_elements].im);
		fflush(file_out);
	}
	fprintf(file_out, "#%ld (array size=%ld)\n#energy\tcoefficient_re\tcoefficient_im\n", number_nonzero_elements, current_array_size);
}


effective_hamiltonian::effective_hamiltonian(int size_in)
{
	size=size_in;
	functional_elements=new rational_function[size*size];
	ordinary_elements=new complex[size*size];
}
effective_hamiltonian::~effective_hamiltonian()
{
	delete[] functional_elements;
	delete[] ordinary_elements;
}
int effective_hamiltonian::array_index(int ham_row, int ham_col)
{
	return ham_row*size+ham_col;
}
void effective_hamiltonian::add_ratio_in_element(int ham_row, int ham_col, complex coefficient_in, double energy_in)
{
	if(ham_row<size && ham_row>=0 && ham_col<size && ham_col>=0)
	{
		functional_elements[array_index(ham_row,ham_col)].add_element(coefficient_in, energy_in);
	}
}
void effective_hamiltonian::set_ordinary_element(int ham_row, int ham_col, complex matrix_element)
{
	if(ham_row<size && ham_row>=0 && ham_col<size && ham_col>=0)
	{
		ordinary_elements[array_index(ham_row,ham_col)]=matrix_element;
	}
}

int effective_hamiltonian::det_derivative(double E, double* result)
{
	double det_shift_positive=0.0;
	int res1=determinant(E+0.5*derivative_shift, &det_shift_positive);
	double det_shift_negative=0.0;
	int res2=determinant(E-0.5*derivative_shift, &det_shift_negative);
	if(res1<0 || res2<0)
		return -1;
	else
	{
		*result=(det_shift_positive-det_shift_negative)/derivative_shift;
		return 1;
	}
}

complex effective_hamiltonian::compute_element(int ham_row, int ham_col, double E)
{
	return ordinary_elements[array_index(ham_row,ham_col)]+functional_elements[array_index(ham_row, ham_col)].compute(E);	
}

int effective_hamiltonian::determinant(double E, double* result)
{
	*result=1.0;
	gsl_matrix_complex* Hamiltonian_matrix=gsl_matrix_complex_calloc(size, size);

#ifdef __OPENMP_USAGE
omp_set_num_threads(size*size);
#pragma omp parallel
			{int ham_row=omp_get_thread_num()/size; 
			    int ham_col=omp_get_thread_num()%size;
				complex matrix_element=ordinary_elements[array_index(ham_row,ham_col)]+functional_elements[array_index(ham_row, ham_col)].compute(E);	
				if(ham_row==ham_col)
					matrix_element=matrix_element-E;
				gsl_complex buffer;
		    	GSL_SET_COMPLEX(&buffer,matrix_element.re,matrix_element.im);
		    	gsl_matrix_complex_set(Hamiltonian_matrix,ham_row,ham_col,buffer);
			}
#endif

#ifndef __OPENMP_USAGE
	for(int ham_row=0;ham_row<size;ham_row++)
		{
			for(int ham_col=0;ham_col<size;ham_col++)
			{
				complex matrix_element=ordinary_elements[array_index(ham_row,ham_col)]+functional_elements[array_index(ham_row, ham_col)].compute(E);	
				if(ham_row==ham_col)
					matrix_element=matrix_element-E;
				gsl_complex buffer;
		    	GSL_SET_COMPLEX(&buffer,matrix_element.re,matrix_element.im);
		    	gsl_matrix_complex_set(Hamiltonian_matrix,ham_row,ham_col,buffer);
			}
		}
#endif


	//check for hermiticity
	for(int ham_row=0;ham_row<size;ham_row++)
	{
		for(int ham_col=ham_row;ham_col<size;ham_col++)
		{
			complex matrix_element=complex(GSL_REAL(gsl_matrix_complex_get(Hamiltonian_matrix,ham_row,ham_col)),
			 GSL_IMAG(gsl_matrix_complex_get(Hamiltonian_matrix,ham_row,ham_col)) );
			complex matrix_elementT=complex(GSL_REAL(gsl_matrix_complex_get(Hamiltonian_matrix,ham_col,ham_row)),
			 GSL_IMAG(gsl_matrix_complex_get(Hamiltonian_matrix,ham_col,ham_row)) );
			if(fabs(~matrix_elementT-matrix_element)>10.0*__IM_LIMIT_ED)
			{
					gsl_matrix_complex_free(Hamiltonian_matrix);
					return -1;
			}
			else
			{
				complex matrix_average=0.5*(~matrix_elementT + matrix_element);
				gsl_complex buffer;
		    	GSL_SET_COMPLEX(&buffer,matrix_average.re,matrix_average.im);
		    	gsl_matrix_complex_set(Hamiltonian_matrix,ham_row,ham_col,buffer);

		    	GSL_SET_COMPLEX(&buffer,(~matrix_average).re, (~matrix_average).im);
		    	gsl_matrix_complex_set(Hamiltonian_matrix,ham_col,ham_row,buffer);
			}
		}
	}


	gsl_matrix_complex* wavefunctions=gsl_matrix_complex_calloc(size, size);
	gsl_vector* spectrum=gsl_vector_calloc(size);
	gsl_eigen_hermv_workspace* W;
	W=gsl_eigen_hermv_alloc(size);
	gsl_eigen_hermv(Hamiltonian_matrix,spectrum,wavefunctions,W);
	gsl_eigen_hermv_sort(spectrum,wavefunctions,GSL_EIGEN_SORT_ABS_ASC);
	//computation of determinant
	for(int count_eigenvalues=0;count_eigenvalues<size;count_eigenvalues++)
		(*result)*=gsl_vector_get(spectrum,count_eigenvalues);

	gsl_eigen_hermv_free(W);
	gsl_matrix_complex_free(Hamiltonian_matrix);
	gsl_matrix_complex_free(wavefunctions);
	gsl_vector_free(spectrum);

	return 1;
}


int effective_hamiltonian::det_profile(double* array_X, double* array_Y,int N_points,double E_min, double E_max, bool value_or_derivative)
{
	double deltaE=(E_max-E_min)/(double)N_points;
	double E=E_min;
	for(int count_point=0;count_point<N_points;count_point++)
	{
		array_X[count_point]=E;
		double res_det;
		int res;
		if(value_or_derivative)
			res=determinant(E, &res_det);
		else
			res=det_derivative(E, &res_det);
		if(res<0)
			return -1;

		array_Y[count_point]=res_det;
		E+=deltaE;
	}
	return 1;
}

int effective_hamiltonian::import_ordinary_elements(gsl_matrix_complex* initial_Hamiltonian)
{
	for(int ham_row=0;ham_row<size;ham_row++)
	{
		for(int ham_col=ham_row;ham_col<size;ham_col++)
		{
			complex matrix_element=complex(GSL_REAL(gsl_matrix_complex_get(initial_Hamiltonian,ham_row,ham_col)),
			 GSL_IMAG(gsl_matrix_complex_get(initial_Hamiltonian,ham_row,ham_col)) );
			complex matrix_elementT=complex(GSL_REAL(gsl_matrix_complex_get(initial_Hamiltonian,ham_col,ham_row)),
			 GSL_IMAG(gsl_matrix_complex_get(initial_Hamiltonian,ham_col,ham_row)) );
			if(fabs(~matrix_elementT-matrix_element)>10.0*__IM_LIMIT_ED  &&  ham_row==ham_col)
			{
				return -1;
			}
			else
			{
				ordinary_elements[array_index(ham_row, ham_col)]=matrix_element;
				ordinary_elements[array_index(ham_col, ham_row)]=~matrix_element;
			}

		}
	}
	return 1;
}

int effective_hamiltonian::search_for_roots(double E_min, double E_max, FILE* file_out, double** roots, bool** roots_degeneracy)
{

	double zeros_determinant_upper[max_roots];
	double zeros_derivative_upper[max_roots];
	double zeros_determinant_lower[max_roots];
	double zeros_derivative_lower[max_roots];
	double det_at_zeros_derivative[max_roots];
	double previous_det=0.0,previous_derivative=0.0;
	double current_det=0.0,current_derivative=0.0;

	double average_det_at_zeros=0.0;

	double final_zeros_upper[max_roots];
	double final_zeros_lower[max_roots];

	int count_zeros_det=0, count_zeros_derivative=0;

	int count_final_zeros=0;

	determinant(E_min-step_roots_search, &previous_det);
	det_derivative(E_min-step_roots_search, &previous_derivative);
	for(double energy=E_min;energy<E_max;energy+=step_roots_search)
	{
		determinant(energy, &current_det);
		det_derivative(energy, &current_derivative);
		if(current_det*previous_det<0.0)
		{
			zeros_determinant_upper[count_zeros_det]=energy;
			zeros_determinant_lower[count_zeros_det]=energy-step_roots_search;
			count_zeros_det++;
		}
		if(current_derivative*previous_derivative<0.0)
		{
			zeros_derivative_upper[count_zeros_derivative]=energy;
			zeros_derivative_lower[count_zeros_derivative]=energy-step_roots_search;
			determinant(energy-step_roots_search*0.5, &(det_at_zeros_derivative[count_zeros_derivative]));
			average_det_at_zeros+=det_at_zeros_derivative[count_zeros_derivative];
			count_zeros_derivative++;
		}
		previous_derivative=current_derivative;
		previous_det=current_det;
		if(count_zeros_derivative+count_zeros_det>=max_roots)
		{
			fprintf(file_out, "max_roots overload\n");fflush(file_out);
			break;
		}
	}

	if(count_zeros_derivative!=0)
		average_det_at_zeros/=(double)count_zeros_derivative;
	else
		average_det_at_zeros=1.0;
	fprintf(file_out, "\n\naverage_det_at_zeros_derivative=%.15le\n", average_det_at_zeros);
	fprintf(file_out, "\n************Zeros of determinant\n#energy\n");
	for(int i=0;i<count_zeros_det;i++)
	{
		final_zeros_upper[count_final_zeros]=zeros_determinant_upper[i];
		final_zeros_lower[count_final_zeros]=zeros_determinant_lower[i];
		fprintf(file_out, "%.15le\n", 0.5*(zeros_determinant_upper[i]+zeros_determinant_lower[i]));
		count_final_zeros++;
	}
	int number_det_zeros=count_final_zeros;

	fprintf(file_out, "\n\n************Zeros of derivative\n#energy\t determinant\t ratio det/average_det\n");
	for(int i=0;i<count_zeros_derivative;i++)
	{
		fprintf(file_out, "%.15le\t%.15le\t%.15le\n", 0.5*(zeros_derivative_upper[i]+zeros_derivative_lower[i]),
			det_at_zeros_derivative[i], det_at_zeros_derivative[i]/average_det_at_zeros);

		final_zeros_upper[count_final_zeros]=zeros_derivative_upper[i];
		final_zeros_lower[count_final_zeros]=zeros_derivative_lower[i];
		count_final_zeros++;
	
	}
	fprintf(file_out, "\n\n************Final list of zeros\n#Nzero\tTotal_number_of_zeros\tenergy\tdeterminant\n");
	int j=0;
	while(j<count_final_zeros)
	{
	    fprintf(file_out, "%d\t %d\t", j, count_final_zeros);
	    double energy_zero=0.5*(final_zeros_upper[j]+final_zeros_lower[j]);
	    double det_zero;
	    determinant(energy_zero, &det_zero);
	    fprintf(file_out, "%.15le\t %.15le\n", energy_zero, det_zero);fflush(file_out);
	    j++;
	}



	fprintf(file_out, "\n\n************Final zeros after annealing\n#N\tTotal_number_of_zeros\tFlag_value(0 if non-degenerate)\tenergy\tdet_value\tdet_value_before_annealing\tratio_det_det_average\n");
	j=0;
	int number_true_zeros=0;
	double* roots_full_list=new double[count_final_zeros];
	bool* roots_degeneracy_full_list=new bool[count_final_zeros];
	while(j<count_final_zeros)
	{
	    fprintf(file_out, "%d\t %d\t", j, count_final_zeros);fflush(file_out);
	    bool flag_value;
	    if(j<number_det_zeros)
			flag_value=true;
	    else
			flag_value=false;

		double det_initial;
	    determinant( 0.5*(final_zeros_lower[j]+final_zeros_upper[j]), &det_initial);

	    double energy_zero;
	    int res=annealing_single_root(final_zeros_lower[j], final_zeros_upper[j], &energy_zero, flag_value);
	    if(res<0)
	    {
		fprintf(file_out, "root annealing went wrong\n");fflush(file_out);
		return -1;
	    }
	    double det_zero;
	    determinant(energy_zero, &det_zero);
	    fprintf(file_out, "%d\t%.15le\t %.15le\t%.15le\t %.15le\t", !flag_value, energy_zero, det_zero, det_initial, fabs(det_zero/average_det_at_zeros));fflush(file_out);
	    if( j<number_det_zeros || ( j>=number_det_zeros && fabs(det_zero/average_det_at_zeros)<roots_value_precision) )
		{
	    	roots_full_list[number_true_zeros]=energy_zero;
	    	roots_degeneracy_full_list[number_true_zeros]=!flag_value;
	    	number_true_zeros++;
	    	fprintf(file_out, "true zero\n");
	    }
	    else
	    {
	    	fprintf(file_out, "\n");
	    }
	    fflush(file_out);

	    j++;
	}
	*roots=new double[number_true_zeros];
	*roots_degeneracy=new bool[number_true_zeros];
	for(int j1=0;j1<number_true_zeros;j1++)
	{
		(*roots)[j1]=roots_full_list[j1];
		(*roots_degeneracy)[j1]=roots_degeneracy_full_list[j1];
	}
	delete[] roots_full_list;
	delete[] roots_degeneracy_full_list;
	//sorting roots
	for(int j1=0;j1<number_true_zeros;j1++)
	for(int j2=1;j2<number_true_zeros;j2++)
	{
	    double buffer_d;
	    bool buffer_b;
	    if((*roots)[j2-1]>(*roots)[j2])
	    {
		buffer_d=(*roots)[j2-1];
		(*roots)[j2-1]=(*roots)[j2];
		(*roots)[j2]=buffer_d;

		buffer_b=(*roots_degeneracy)[j2-1];
		(*roots_degeneracy)[j2-1]=(*roots_degeneracy)[j2];
		(*roots_degeneracy)[j2]=buffer_b;
	    }
	}
	//sorted roots
	fprintf(file_out, "Sorted true roots\n");fflush(file_out);
	for(int j1=0;j1<number_true_zeros;j1++)
	{
	    fprintf(file_out, "%.15le\t%d\n", (*roots)[j1], (*roots_degeneracy)[j1]);fflush(file_out);
	}
	return number_true_zeros;
}


int effective_hamiltonian::annealing_single_root(double E_min, double E_max, double* root_result, bool value_or_derivative, FILE* log_file)
{
	double value_min,value_max;
	value_or_derivative? determinant(E_min, &value_min) : det_derivative(E_min, &value_min) ;
	value_or_derivative? determinant(E_max, &value_max) : det_derivative(E_max, &value_max) ;
	
	while(fabs(E_max-E_min)>roots_interval_precision)
	{
		double E_middle=0.5*(E_min+E_max);
		double current_value=-1000.0;
		value_or_derivative? determinant(E_middle, &current_value) : det_derivative(E_middle, &current_value) ;

		if(log_file!=NULL)
		{
		    fprintf(log_file, "E_min=%.15le\t E_max=%.15le\t E_middle=%.15le\t value_at_middle=%.15le\n", E_min, E_max, E_middle, current_value);fflush(log_file);
		}
		if(current_value*value_min<0 && current_value*value_max>0)
			E_max=E_middle;
		else if(current_value*value_max<0 &&  current_value*value_min>0)
			E_min=E_middle;
		else
			return -1;
	}
	*root_result=0.5*(E_min+E_max);
	return 1;
}


#ifdef __OPENMP_USAGE
void effective_hamiltonian::optimize_structure(FILE* file_log, unsigned long long int Npoints)
{
	if(file_log!=NULL)
		fprintf(file_log, "\n Optimization of the structure of Effective Hamiltonian with OpenMP parallelization\n Number of elements before:\n");
	for(int ham_row=0;ham_row<size;ham_row++)
	{
		for(int ham_col=0;ham_col<size;ham_col++)
		{
		    if(file_log!=NULL)
		    {
			int number_elements_before=this->functional_elements[this->array_index(ham_row, ham_col)].number_nonzero_elements;
		    	fprintf(file_log, "%d \t", number_elements_before); fflush(file_log);
		    }

		}
		if(file_log!=NULL)
			fprintf(file_log, "\n");
	}


	{
omp_set_num_threads(size*size);
#pragma omp parallel
		{
			this->functional_elements[this->array_index(omp_get_thread_num()/size,omp_get_thread_num()%size)].optimize_structure(Npoints);
		}
	}

	if(file_log!=NULL)
		fprintf(file_log, "\n Number of elements after:\n");

	for(int ham_row=0;ham_row<size;ham_row++)
	{
		for(int ham_col=0;ham_col<size;ham_col++)
		{
		    if(file_log!=NULL)
		    {
			int number_elements_after=this->functional_elements[this->array_index(ham_row, ham_col)].number_nonzero_elements;
		    	fprintf(file_log, "%d \t", number_elements_after); fflush(file_log);
		    }

		}
		if(file_log!=NULL)
			fprintf(file_log, "\n");
	}

}
#endif

#ifndef __OPENMP_USAGE
void effective_hamiltonian::optimize_structure(FILE* file_log, unsigned long long int Npoints)
{
	if(file_log!=NULL)
		fprintf(file_log, "\n Optimization of the structure of Effective Hamiltonian\n");
	for(int ham_row=0;ham_row<size;ham_row++)
	{
		for(int ham_col=0;ham_col<size;ham_col++)
		{
			int number_elements_before=this->functional_elements[this->array_index(ham_row, ham_col)].current_array_size;
			this->functional_elements[this->array_index(ham_row, ham_col)].optimize_structure(Npoints);
			int number_elements_after=this->functional_elements[this->array_index(ham_row, ham_col)].current_array_size;
			if(file_log!=NULL)
			{
				fprintf(file_log, "%d %d \t", number_elements_before, number_elements_after);
				fflush(file_log);
			}
		}
		if(file_log!=NULL)
			fprintf(file_log, "\n");
	}
}
#endif

void effective_hamiltonian::print_effective_hamiltonian(FILE* file_out, double alpha)
{
	static int Ncall=0;
	for(int ham_row=0;ham_row<size;ham_row++)
	{
		for(int ham_col=0;ham_col<size;ham_col++)
		{
			fprintf(file_out, "%.15le %.15le\t\t", ordinary_elements[array_index(ham_row, ham_col)].re, ordinary_elements[array_index(ham_row, ham_col)].im);
		}
		fprintf(file_out, "\n");fflush(file_out);
	}
	fprintf(file_out, "\n");fflush(file_out);


	for(int ham_row=0;ham_row<size;ham_row++)
	{
		for(int ham_col=0;ham_col<size;ham_col++)
		{
			char filename[1024];
			sprintf(filename, "__eff_hamiltonian%d_alpha%.5f_rational_function_%d_%d.txt", Ncall, alpha,ham_row, ham_col);
			FILE* current_file_out=fopen_my(filename, "w");
			fprintf(file_out, "%d %d %s\n", ham_row, ham_col, filename);fflush(file_out);
			functional_elements[array_index(ham_row, ham_col)].print_rational_function(current_file_out);
			fclose(current_file_out);
		}
		fprintf(file_out, "\n");fflush(file_out);
	}
	Ncall++;
}

void effective_hamiltonian::print_sizes(FILE* file_out)
{
	for(int ham_row=0;ham_row<size;ham_row++)
	{
		for(int ham_col=0;ham_col<size;ham_col++)
		{
				fprintf(file_out, "%d  ", functional_elements[array_index(ham_row, ham_col)].number_nonzero_elements);fflush(file_out);
		}
		fprintf(file_out, "\n");fflush(file_out);
	}

}


