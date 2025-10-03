#ifndef   __SUPER_ED_TEST
#define   __SUPER_ED_TEST
#include "flat_band_ED.h"



//test routine
int exact_diagonalization_test(FILE* file_out);
void test_sums(zero_modes* ZM, scattering_states* SC,double alpha, FILE*file_out);
int test_analytics(zero_modes* ZM, scattering_states* SC,double alpha, FILE*file_out);



#endif