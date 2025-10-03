#include "optimization_general.h"


unsigned long int factorial(int N)
{
	unsigned long int N_factorial=1;
	for(int i=1; i<=N; i++)
		N_factorial*=i;
	return N_factorial;
}

//returns permutatioin of N numbers 0....N-1 in an array, number_permutation is unique indey of permutation, =0....N!-1
//return value is 1 if everything is OK and 0 otherwise
int permutation(unsigned long int number_permutation, int N_elements, int* array)
{
	unsigned long int N_factorial=factorial(N_elements);
	if(number_permutation>=N_factorial)
		return 0;
	if(N_elements==1)
	{
		array[0]=0;
		return 1;
	}
	else if(N_elements==2)
	{
		if(number_permutation==0)
		{
			array[0]=0;
			array[1]=1;
			return 1;	
		}
		else
		{
			array[0]=1;
			array[1]=0;
			return 1;	
		}
	}
	else
	{
		unsigned long int N_factorial1=factorial(N_elements-1);
		unsigned long int place_largest_element=(number_permutation-number_permutation%N_factorial1)/N_factorial1;
		unsigned long int index_remaining_permutation=number_permutation%N_factorial1;

		int* array_new=new int [N_elements-1];
		permutation(index_remaining_permutation, N_elements-1, array_new);
		int index_element_real=0, index_previous_array=0;
		for(int index_element=0; index_element<N_elements;index_element++)
		{
			if((unsigned long int)index_element==place_largest_element)
			{
				array[index_element_real]=N_elements-1;
				index_element_real++;
			}
			else
			{
				array[index_element_real]=array_new[index_previous_array];
				index_element_real++;
				index_previous_array++;
			}
		}
		delete[] array_new;
		return 1;
	}
}
