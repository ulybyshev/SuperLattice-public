#ifndef   __SUPER_WANNIER
#define   __SUPER_WANNIER
#include "lattice.h"
#include "wavefunction.h"
#include "optimization_general.h"


double distance_to_isolated_states (int number_modes, wavefunction** WF_isolated, wavefunction** WF_with_defects);
template <typename transformation>
double functional_distance_to_isolated (transformation* U, wavefunction** WF_isolated, wavefunction** WF_with_defects_initial)
{
	int dimensionality=U->N;
	wavefunction* WF_current=new wavefunction[dimensionality];
	wavefunction** WF_with_defects_transformed=new wavefunction*[dimensionality];
	for(int count_wf=0; count_wf<dimensionality;count_wf++)
	{
		WF_current[count_wf].format(WF_with_defects_initial[0]->Plat, -1);
		WF_with_defects_transformed[count_wf]=&(WF_current[count_wf]);
	}
	unitary_transformation<transformation> (WF_with_defects_initial, WF_with_defects_transformed, U);

	double result=distance_to_isolated_states (dimensionality, WF_isolated, WF_with_defects_transformed);
	delete[] WF_current;
	delete[] WF_with_defects_transformed;
	return result;
};
//functional, used to minimize the difference between wavefunctions computed in the presence of all defects and the wavefunctions computed for isolated defects
//number_modes is the full number of wavefunctions in the corresponding arrays

double difference_between_states (int number_modes, wavefunction** WF_isolated, wavefunction** WF_with_defects);
//functional, used to iminimize the difference between different wavefunctions

void print_scalar_products_after_transformation (FILE* file_out, unitary_matrix* U, wavefunction** WF_isolated, wavefunction** WF_with_defects_initial);
void print_scalar_products (FILE* file_out, int dimensionality, wavefunction** WF_isolated, wavefunction** WF_with_defects);


template <typename transformation>
double functional_localization (transformation* U, wavefunction** WF_initial, wavefunction** placeholder)
{
	int dimensionality=U->N;
	wavefunction* WF_current=new wavefunction[dimensionality];
	wavefunction** WF_transformed=new wavefunction*[dimensionality];
	for(int count_wf=0; count_wf<dimensionality;count_wf++)
	{
		WF_current[count_wf].format(WF_initial[0]->Plat, -1);
		WF_transformed[count_wf]=&(WF_current[count_wf]);
	}
	unitary_transformation<transformation> (WF_initial, WF_transformed, U);

	double result=0.0;
	for(int count_wf=0; count_wf<dimensionality;count_wf++)
	{
		result+=WF_transformed[count_wf]->spatial_dispersion();
	}
	delete[] WF_current;
	delete[] WF_transformed;
	return result;
};

#endif