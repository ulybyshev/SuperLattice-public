#include "wannier.h"


double distance_to_isolated_states (int number_modes, wavefunction** WF_isolated, wavefunction** WF_with_defects)
{
	double result=0.0;
	for(int count_wf=0; count_wf<number_modes; count_wf++)
	{
		complex current_sc_product=scalar_product(WF_isolated[count_wf],WF_with_defects[count_wf]);
		result+=fabs2(1.0-current_sc_product);
	}
	return result;
}



void print_scalar_products_after_transformation (FILE* file_out, unitary_matrix* U, wavefunction** WF_isolated, wavefunction** WF_with_defects_initial)
{
	int dimensionality=U->N;
	wavefunction* WF_current=new wavefunction[dimensionality];
	wavefunction** WF_with_defects_transformed=new wavefunction*[dimensionality];
	for(int count_wf=0; count_wf<dimensionality;count_wf++)
	{
		WF_current[count_wf].format(WF_with_defects_initial[0]->Plat, -1);
		WF_with_defects_transformed[count_wf]=&(WF_current[count_wf]);
	}
	unitary_transformation (WF_with_defects_initial, WF_with_defects_transformed, U);

	for(int count_wf1=0; count_wf1<dimensionality;count_wf1++)
	{
		for(int count_wf2=0; count_wf2<dimensionality;count_wf2++)
		{
			complex sc_prod_current=scalar_product (WF_isolated[count_wf1], WF_with_defects_transformed[count_wf2]);
			fprintf(file_out, "%.5le %.5le\t", sc_prod_current.re, sc_prod_current.im);
		}
		fprintf(file_out, "\n");fflush(file_out);

	}
	delete[] WF_current;
	delete[] WF_with_defects_transformed;
}
void print_scalar_products (FILE* file_out, int dimensionality, wavefunction** WF_isolated, wavefunction** WF_with_defects)
{
	for(int count_wf1=0; count_wf1<dimensionality;count_wf1++)
	{
		for(int count_wf2=0; count_wf2<dimensionality;count_wf2++)
		{
			complex sc_prod_current=scalar_product (WF_isolated[count_wf1], WF_with_defects[count_wf2]);
			fprintf(file_out, "%.5le %.5le\t", sc_prod_current.re, sc_prod_current.im);
		}
		fprintf(file_out, "\n");fflush(file_out);

	}
}

double difference_between_states (int number_modes, wavefunction** WF_isolated, wavefunction** WF_with_defects)
{
	double result=0.0;
	for(int count_wf1=0; count_wf1<number_modes; count_wf1++)
	{
		for(int count_wf2=0; count_wf2<number_modes; count_wf2++)
		{
			complex current_sc_product1=scalar_product(WF_isolated[count_wf1],WF_with_defects[count_wf1]);
			complex current_sc_product2=scalar_product(WF_isolated[count_wf2],WF_with_defects[count_wf2]);
			result+=fabs2(current_sc_product1-current_sc_product2);
		}
	}
	return result;
}



