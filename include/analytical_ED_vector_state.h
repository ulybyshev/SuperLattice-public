#ifndef   __SUPER_A_ED_VS
#define   __SUPER_A_ED_VS
#include "zero_modes.h"
#include "scattering_states.h"
#include "c_coefficients.h"
#include "exact_diagonalization/general_operator.h"


class general_vector_state_analytic
{
public:
  
    unsigned long long int current_space_dim;//current dimentionality of the state
    bool flag_conjugate;//the same rules as for basis_vector_state
    linear_combination_C* basis_coefficients;//coefficient before basis vectors: indexes are the same as in array of 
    basis_vector_state* basis_vectors;


    //these arrays are only used for the fast multiplication routine
    bool fast_arrays_init;//true if the arrays for fast indexing are filled, false otherwise
    unsigned long long int theoretically_maximal_dim;//theoretically maximal dimensionality: defined by the number of excited states in the diagrams
    bool* filled;//size is theoretically_maximal_dim, true if this basis vector is present in real arrays
    unsigned long long int* real_index;//size of the array is theoretically_maximal_dim, contains indexes in real arrays basis_coefficients and basis_vectors for the data
    unsigned long long int* full_index;//size of the array is current_space_dim, contains full index of the corresponding basis vector in real arrays for fast identification

    general_vector_state_analytic (bool flag_conjugate_in=false);//always starts from current_space_dim=1, dimentionality of basis vectors is defined by  global constants _number_sites
    general_vector_state_analytic (linear_combination_C coefficient_in, basis_vector_state vector_in);
    general_vector_state_analytic (linear_combination_C * coefficient_in, basis_vector_state* vector_in, unsigned long long int current_space_dim_in);
    
    ~general_vector_state_analytic();
    general_vector_state_analytic (const general_vector_state_analytic& A);

    void print_vector_state_analytic(FILE* file_out=NULL);
  
    void remove_zeros();
    void operator = (general_vector_state_analytic A);
    
    general_vector_state compute(zero_modes* ZM, scattering_states* SC,double alpha);

};
#endif

