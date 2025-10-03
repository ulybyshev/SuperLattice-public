#ifndef   __QMC_OBS
#define   __QMC_OBS
#include "QMC/qmc_lattice.h"
#include "QMC/schur_solver.h"
#include <vector> //for std::vector
#include "QMC/errors.h"
#include "observables/operators.h"
#include "observables/operators_from_ED.h"
#ifdef   __QMC_USAGE


#define COMPUTE_AVERAGE_ERROR(vec, average_out, error_out) \
    do { \
        observ_data __tmp_observ_data(&(vec)); \
        __tmp_observ_data.error_average_calc(); \
        average_out = __tmp_observ_data.average; \
        error_out = __tmp_observ_data.error; \
    } while (0)


inline void COMPUTE_AVERAGE_ERROR_SIGN(
    auto& vec, auto& vec_sign,
    complex& average_out, complex& error_out,
    int flag_sign = 0 
) {
    observ_data __tmp_observ_data(&vec, &vec_sign, flag_sign);
    __tmp_observ_data.error_average_calc();
    average_out = __tmp_observ_data.average;
    error_out = __tmp_observ_data.error;
}

#define COUNT_POS_NEG(vec, pos_count, neg_count) \
    do { \
        (pos_count) = 0; \
        (neg_count) = 0; \
        for (const auto& __val : (vec)) { \
            if (__val.re > 0) ++(pos_count); \
            else if (__val.re < 0) ++(neg_count); \
        } \
    } while (0)

extern int  _N_max_solutions_in_batch; //constant which regulates how many solutions are computed simulataneously
//by one OpenMP thread in the calculation of time-displaced green functions


class qmc_observables
{
public:
	qmc_lattice_base* LAT_QMC_current;
	std::vector<complex> sign_equal_time;
	std::vector<complex> sign_time_displaced;


//everything for equal-time formfactors
///////////////////////////////////
	int N_formfactors;//number of formfactors to compute
	std::vector<complex_template<float>>** formfactors;
	//index (includes momentum) is defined by the following function:
	long int index_formfactor(int momentum_index);
	int compute_formfactor(int formfactor_count, complex_square_dense_matrix** equal_time_GF);
	regular_2el_operator** eq_time_op_list; //first index is correlator index,

	//separately - particle number per sublattice per spin (and the last one int the array is for total particle number)
	int N_particle_numbers;
	std::vector<complex_template<float>>* particle_numbers;
	int index_particle_number(int sublattice_index, bool spin);
	int compute_particle_numbers(complex_square_dense_matrix** equal_time_GF);

	//separately - ED-defined equal time operators with nonzero wick decomposition
	int N_ED_equal_time_observables; //only those operator are selected, which have nonzero WIck decomposition
	int* ED_equal_time_observables_indexes;//indexes of these nonzero observables in the ED_operators_observables structure
	std::vector<complex_template<float>>* ED_equal_time_observables;
	int compute_ED_equal_time_obs(complex_square_dense_matrix** equal_time_GF);
///////////////////////////////////
///////////////////////////////////

//everything for single-electron GF
///////////////////////////////////
	std::vector<complex_template<float>>* single_electron_GF;
	//index (includes momentwum, and time) is defined by the following function:
	long int index_single_electron_GF(int momentum_index, bool spin0, bool spin, int sublat0, int sublat, int delta_time);
	int compute_single_electron_GF(int time0, bool spin0, bool spin, complex_square_dense_matrix_float** time_displaced_GF);
	//for time displaced propagators: first index is determinant, second index is physical delta_time
///////////////////////////////////
///////////////////////////////////


//everything for regular 2-electron correlators
///////////////////////////////////
	int N_reg_corr;//number of correlators to compute
	std::vector<complex_template<float>>** double_electron_corr;
	//index (includes  time) is defined by the following function:
	long int index_2electron_corr(int momentum_index, int delta_time);
	int compute_2electron_corr(int correlator_index, int time0, complex_square_dense_matrix_float** time_displaced_GF, complex_square_dense_matrix_float** time_displaced_GF_inv, complex_square_dense_matrix** equal_time_GF);
	regular_2el_operator*** reg_obs_op_list; //first index is correlator index, the second is 0 or 1 - fiorst and second operator in correlator (can be equal)
///////////////////////////////////
///////////////////////////////////


//everything for irregular 2-electron correlators (here it's ust one observable)
///////////////////////////////////
	int N_irreg_corr;
	std::vector<complex_template<float>>** general_electron_corr;
	//index (includes momentwum, spin, sublattice and time) is defined by the following function:
	long int index_general_electron_corr(int delta_time);
	int compute_general_electron_corr(int correlator_index, int time0, complex_square_dense_matrix_float** time_displaced_GF, complex_square_dense_matrix_float** time_displaced_GF_inv, complex_square_dense_matrix** equal_time_GF);
	irregular_2el_operator*** irreg_obs_op_list;
///////////////////////////////////
///////////////////////////////////


//everything for ED-defined Euclidean time correlators 
///////////////////////////////////
	int N_ED_corr;
	std::vector<complex_template<float>>** ED_corr;
	long int index_ED_corr(int delta_time);
	int compute_ED_corr(int correlator_index, int time0, complex_square_dense_matrix_float** time_displaced_GF, complex_square_dense_matrix_float** time_displaced_GF_inv, complex_square_dense_matrix** equal_time_GF);
	complex get_GF_element_wick(Wick_term* wick_term, int index1, int index2, int time0, int end_time, int time_GF, complex_square_dense_matrix_float** time_displaced_GF, complex_square_dense_matrix_float** time_displaced_GF_inv, complex_square_dense_matrix** equal_time_GF);
///////////////////////////////////
///////////////////////////////////




	qmc_observables(qmc_lattice_base* LAT_QMC_in);

	int update_equal_time_observables(complex phase_in, complex_square_dense_matrix** current_GF);
	//number of current GF should be consistent with number of determinants in LT_QMC_current
	int update_time_displaced_observables(complex phase_in, int time0, complex_square_dense_matrix_float** time_displaced_GF, complex_square_dense_matrix_float** time_displaced_GF_inv, complex_square_dense_matrix** equal_time_GF);
	//second index in GF arrays for time displaced GF is delta time. Forthe array for equal time GF the second index is absolute time

	~qmc_observables();

//function which takes another object of class observable and collapses all values of observables in it into osingle values in arrays in the current object (rebinning)
	void rebinning(qmc_observables* bindata);

	//if flag_sign_choice=0 - we take all sign values;
	//if positive - we take only positive sign values
	//if negative - we take only negative sign values
	void data_processing_output(char* filename_template, int flag_sign_choice=0);

	//output of histograms for observables equal_or_displaced=true measn that those are equal time observables (different source of sign for the histogram)
	void histogram_output(std::vector<complex_template<float>>* array_observables, int number_observables, char* filename_template, bool equal_or_displaced);

template <typename matrix_type>
complex element_green_function(matrix_type** general_GF, int general_time, int full_index1, int full_index2)
{
	int result_index1=LAT_QMC_current->Plat_general->array_of_spin_orbitals[full_index1].index_inside_Hamiltonian;
	int	result_index2=LAT_QMC_current->Plat_general->array_of_spin_orbitals[full_index2].index_inside_Hamiltonian;
	if(LAT_QMC_current->Plat_general->array_of_spin_orbitals[full_index1].vacancy || 
			LAT_QMC_current->Plat_general->array_of_spin_orbitals[full_index2].vacancy)
				return complex(0.0,0.0);
	int spin_shift= LAT_QMC_current->Plat_general->total_number_orbitals - LAT_QMC_current->Plat_general->number_vacancies;
	switch(LAT_QMC_current->flag_spin_symmetry)
	{
		case spin_structure::single_det_no_symm:
		{
			complex res=general_GF[0][general_time].get_element(result_index1, result_index2);
			return res;	
		}
		case spin_structure::double_non_symm_det:
		{
				if(!(LAT_QMC_current->Plat_general->array_of_spin_orbitals[full_index1].spin))
					result_index1=result_index1-spin_shift;
				if(!(LAT_QMC_current->Plat_general->array_of_spin_orbitals[full_index2].spin))
					result_index2=result_index2-spin_shift;
				
				if(LAT_QMC_current->Plat_general->array_of_spin_orbitals[full_index1].spin==LAT_QMC_current->Plat_general->array_of_spin_orbitals[full_index2].spin)
				{
					if(LAT_QMC_current->Plat_general->array_of_spin_orbitals[full_index1].spin)
					{
						complex res=general_GF[0][general_time].get_element(result_index1, result_index2);
						return res;
					}
					else
					{
						complex res=general_GF[1][general_time].get_element(result_index1, result_index2);
						return res;
					}
				}
				else
				{
					return complex(0.0,0.0);
				}
		}
		case spin_structure::single_det_up_det_down:
		{
			if(!(LAT_QMC_current->Plat_general->array_of_spin_orbitals[full_index1].spin))
					result_index1=result_index1-spin_shift;
			if(!(LAT_QMC_current->Plat_general->array_of_spin_orbitals[full_index2].spin))
					result_index2=result_index2-spin_shift;
			
			if(LAT_QMC_current->Plat_general->array_of_spin_orbitals[full_index1].spin==LAT_QMC_current->Plat_general->array_of_spin_orbitals[full_index2].spin)
			{
				complex res=general_GF[0][general_time].get_element(result_index1, result_index2);
				return res;
			}
			else
			{
				return complex(0.0,0.0);
			}
		}
		case spin_structure::single_det_up_det_down_conj:
		{
				if(!(LAT_QMC_current->Plat_general->array_of_spin_orbitals[full_index1].spin))
					result_index1=result_index1-spin_shift;
				if(!(LAT_QMC_current->Plat_general->array_of_spin_orbitals[full_index2].spin))
					result_index2=result_index2-spin_shift;
				
				if(LAT_QMC_current->Plat_general->array_of_spin_orbitals[full_index1].spin==LAT_QMC_current->Plat_general->array_of_spin_orbitals[full_index2].spin)
				{
					if(LAT_QMC_current->Plat_general->array_of_spin_orbitals[full_index1].spin)
					{
						complex res=general_GF[0][general_time].get_element(result_index1, result_index2);
						return res;
					}
					else
					{
						complex res=general_GF[0][general_time].get_element(result_index1, result_index2);
						return ~res;
					}
				}
				else
				{
					return complex(0.0,0.0);
				}
		}
	}
	return complex(0.0,0.0);
}




};

#endif
#endif
