#ifndef   __QMC_MA
#define   __QMC_MA
#include <math.h>
#include <stdio.h>
#include "complex.h"
#include "permutations.h"


template <class vector_type>
class complex_vector_container
{
public:
	int size_block;
	int number_of_blocks;
	vector_type* array;

	complex_vector_container(int size_block_in=1, int number_of_blocks_in=1) {
		size_block=size_block_in;
		number_of_blocks=number_of_blocks_in;

		int i;
		array=new vector_type[number_of_blocks];
		for(i=0; i<number_of_blocks; i++) {
			array[i].format(size_block);
		}
	}
	~complex_vector_container() {
		delete[]array;
	}
	void format(int size_block_in, int number_of_blocks_in) {
		delete[]array;
		size_block=size_block_in;
		number_of_blocks=number_of_blocks_in;

		int i;
		array=new vector_type[number_of_blocks];
		for(i=0; i<number_of_blocks; i++) {
			array[i].format(size_block);
		}
	}
	//export and import to double* arrays (all sizes should be checked outside the function)
	//blocks are stored in input arrays one after another;
	void import_values(double* Re, double* Im, int shift=0) {
		int i,j, count=0;
		for(i=0; i<number_of_blocks; i++) {
			for(j=0; j<size_block; j++) {
				array[i].set_element(j,complex(Re[count+shift], Im[count+shift]));
				count++;
			}
		}
	}
	void export_values(double* Re, double* Im, int shift=0) {
		int i,j, count=0;
		complex m_element;
		for(i=0; i<number_of_blocks; i++) {
			for(j=0; j<size_block; j++) {
				m_element=array[i].get_element(j);
				Re[count+shift]=m_element.re;
				Im[count+shift]=m_element.im;
				count++;
			}
		}
	}
	void set_zero() {
		int i=0;
		for(i=0; i<number_of_blocks; i++) {
			array[i].set_zero();
		}
	}
	void print_container(FILE* file_out) {
		int i;
		fprintf(file_out,"\n\n\n\nfull container output\n");
		fflush(file_out);
		for(i=0; i<number_of_blocks; i++) {
			fprintf(file_out,"%d-th block\n", i);
			fflush(file_out);
			this->array[i].print_vector(file_out);
		}
	}

};

//separate copy function  for complex_vector_container
//all sizes should be equal and checked outside the function
template<class vector_type>
void  cvc_copy(complex_vector_container<vector_type>* dest, complex_vector_container<vector_type>* source)
{
	int i;
	for(i=0; i<dest->number_of_blocks; i++) {
		cv_copy(&(dest->array[i]),&(source->array[i]));
	}
}

//copy with permutations according to permutation list
//all sizes should be equal and checked outside the function
//direction==0 - in straight order, otherwise in inverse order
template<class vector_type>
void  cvc_copy_permutation(complex_vector_container<vector_type>* dest, complex_vector_container<vector_type>* source, pair** perm, int N_perm, int direction=0)
{
	int* index;
	int i;
	index=(int*) calloc(dest->number_of_blocks,sizeof(int));
	for(i=0; i<dest->number_of_blocks; i++)
		index[i]=i;
	index_permutation(dest->number_of_blocks, index,perm, N_perm, direction);

	for(i=0; i<dest->number_of_blocks; i++) {
		cv_copy(&(dest->array[i]),&(source->array[index[i]]));
	}
	free(index);
}

template <class matrix_type>
class matrix_container
{
public:
	int size_matrix;
	int number_of_matrixes;
	matrix_type** array;

	matrix_container(int size_matrix_in=1, int number_of_matrixes_in=1) {
		size_matrix=size_matrix_in;
		number_of_matrixes=number_of_matrixes_in;

		int i;
		array=new matrix_type*[number_of_matrixes];
		for(i=0; i<number_of_matrixes; i++) {
			array[i]=new matrix_type(size_matrix, 4*size_matrix);
		}
	}
	~matrix_container() {
		int i;
		for(i=0; i<number_of_matrixes; i++) {
			delete array[i];
		}
		delete[]array;
	}
	void format(int size_matrix_in, int number_of_matrixes_in) {
		int i;
		for(i=0; i<number_of_matrixes; i++) {
			delete array[i];
		}
		delete[]array;

		size_matrix=size_matrix_in;
		number_of_matrixes=number_of_matrixes_in;

		array=new matrix_type*[number_of_matrixes];
		for(i=0; i<number_of_matrixes; i++) {
			array[i]=new matrix_type(size_matrix, 4*size_matrix);
		}
	}
};

#endif
