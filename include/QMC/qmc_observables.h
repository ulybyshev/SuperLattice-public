#ifndef   __QMC_OBS
#define   __QMC_OBS
#include "QMC/qmc_lattice.h"
#include "QMC/schur_solver.h"
#include <vector> //for std::vector
#include <string> //for std::string
#include "QMC/errors.h"
#include "observables/operators.h"
#include "observables/operators_from_ED.h"
#ifdef   __QMC_USAGE
#ifdef   __HDF5_USAGE
#include <H5Cpp.h>
#endif

class qmc_output_setup;//to resolve circular depency

inline void COMPUTE_AVERAGE_ERROR_SIGN(
    auto& vec, auto& vec_sign,
    complex& average_out, complex& error_out,
    sign_processing flag_sign = sign_processing::full 
) {
    observ_data __tmp_observ_data(&vec, &vec_sign, flag_sign);
    __tmp_observ_data.error_average_calc();
    average_out = __tmp_observ_data.average;
    error_out = __tmp_observ_data.error;
}


inline void COMPUTE_AVERAGE_ERROR(
    auto& vec,
    complex& average_out, complex& error_out,
    sign_processing flag_sign = sign_processing::full 
) {
    observ_data __tmp_observ_data(&vec, flag_sign);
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

//list of observables types saved in different file (different groups in hdf5)
enum class observables_types {
	particle_numbers,
	SP_GF,//single-particle spectral functions
    regular_tau_corr,//regular and irregular 
	irregular_tau_corr,
	spatial_corr,
	ED_spatial_corr,
    ED_tau_corr,
	Count//for automatic counting
};  

inline const std::array<std::string,
    static_cast<size_t>(observables_types::Count)>
observables_type_names = {
    "particle_numbers",
    "SP_GF",
    "regular_tau_corr",
    "irregular_tau_corr",
    "spatial_corr",
    "ED_spatial_corr",
    "ED_tau_corr"
};

class qmc_observables
{
private:
	int spin_shift_obs;//constant for spin shifts in indexes of green functions

public:
	qmc_lattice_base* LAT_QMC_current;
	std::vector<complex> sign_equal_time;
	std::vector<complex> sign_time_displaced;


//everything for equal-time formfactors
///////////////////////////////////
	int N_formfactors;//number of formfactors to compute
	std::vector<complex_template<float>>** formfactors;
 //these arrays ar eonly used before rebinning
    std::vector<complex_template<float>>** formfactors_signless;
    std::vector<complex_template<float>>** formfactors_only_positive;
    std::vector<complex_template<float>>** formfactors_only_negative;

	//index (includes momentum) is defined by the following function:
	long int index_formfactor(int momentum_index);
	int compute_formfactor(int formfactor_count, complex_square_dense_matrix** equal_time_GF, complex current_sign);
	regular_2el_operator** eq_time_op_list; //first index is correlator index,
//for speedup: spatial correlations first

    //cumulative averages for spatial correlators[corr_index][T][X][Y] - only used before rebonning
    cumulative_observ_data<float>* spatial_formfactors;

    //the following arrays are only used if the correspoding sign-options of the QMC process are set as true
    cumulative_observ_data<float>* spatial_formfactors_signless;
    cumulative_observ_data<float>* spatial_formfactors_only_positive;    
    cumulative_observ_data<float>* spatial_formfactors_only_negative;

    //final fourier transformation
    void compute_formfactors_fourier(int formfactor_count, std::vector<complex_template<float>>** current_formfactors_corr,cumulative_observ_data<float>* current_spatial_formfactor);
////////////////////////////////////////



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
    //these arrays ar eonly used before rebinning
    std::vector<complex_template<float>>** double_electron_corr_signless;
    std::vector<complex_template<float>>** double_electron_corr_only_positive;
    std::vector<complex_template<float>>** double_electron_corr_only_negative;
	//index (includes  time) is defined by the following function:
	long int index_2electron_corr(int momentum_index, int delta_time);
	int compute_2electron_corr(int correlator_index, int time0, complex_square_dense_matrix_float** time_displaced_GF, complex_square_dense_matrix_float** time_displaced_GF_inv, complex_square_dense_matrix** equal_time_GF, complex current_sign);
	regular_2el_operator*** reg_obs_op_list; //first index is correlator index, the second is 0 or 1 - fiorst and second operator in correlator (can be equal)

    //cumulative averages for spatial correlators[corr_index][T][X][Y] - only used before rebonning
    cumulative_observ_data<float>* spatial_double_electron_corr;

    //the following arrays are only used if the correspoding sign-options of the QMC process are set as true
    cumulative_observ_data<float>* spatial_double_electron_corr_signless;
    cumulative_observ_data<float>* spatial_double_electron_corr_only_positive;    
    cumulative_observ_data<float>* spatial_double_electron_corr_only_negative;


    //final fourier transformation
    void compute_2electron_corr_fourier(int correlator_index, std::vector<complex_template<float>>** current_double_electron_corr,cumulative_observ_data<float>* current_spatial_correlator);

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

    //preparations for bin simulation
    void memory_allocation_one_bin();
    void postprocessing_one_bin();

	int update_equal_time_observables(complex phase_in, complex_square_dense_matrix** current_GF);
	//number of current GF should be consistent with number of determinants in LT_QMC_current
	int update_time_displaced_observables(complex phase_in, int time0, complex_square_dense_matrix_float** time_displaced_GF, complex_square_dense_matrix_float** time_displaced_GF_inv, complex_square_dense_matrix** equal_time_GF);
	//second index in GF arrays for time displaced GF is delta time. Forthe array for equal time GF the second index is absolute time

	~qmc_observables();

//function which takes another object of class observable and collapses all values of observables in it into osingle values in arrays in the current object (rebinning)
	int rebinning(qmc_observables* bindata, sign_processing flag_sign_choice=sign_processing::full);
//flag_final_processing ==true - if it is final processing for cumulative average - errors are computed through the fluctuations of averages over bins, not through takin into account the erro fo sign explicitly. 
//otherwise - normal computation of errors
	void data_processing_output(char* filename_template, bool flag_final_processing,  sign_processing flag_sign_choice=sign_processing::full);
#ifdef   __HDF5_USAGE
	void data_processing_output_hdf5(H5::H5File* file_output,std::vector<H5::Group>* groups_output, bool flag_final_processing,  sign_processing flag_sign_choice=sign_processing::full);
#endif

	//output of histograms for observables equal_or_displaced=true measn that those are equal time observables (different source of sign for the histogram)
	void histogram_output(std::vector<complex_template<float>>* array_observables, int number_observables, char* filename_template, bool equal_or_displaced);


	
template <typename matrix_type>
inline complex element_green_function(
    matrix_type** __restrict general_GF,
    int general_time,
    int full_index1,
    int full_index2
) noexcept
{
    // Cache global pointers ONCE
    const auto* __restrict orbitals =
        LAT_QMC_current->Plat_general->array_of_spin_orbitals;
    const auto symmetry = LAT_QMC_current->flag_spin_symmetry;

    const spin_orbital& o1 = orbitals[full_index1];
    const spin_orbital& o2 = orbitals[full_index2];

    // Fast zero-path
    if (o1.vacancy | o2.vacancy)
        return {};

    int i1 = o1.index_inside_Hamiltonian;
    int i2 = o2.index_inside_Hamiltonian;

    // Fastest case first
    if (symmetry == spin_structure::single_det_no_symm)
        return general_GF[0][general_time].get_element(i1, i2);

    // Spin logic
    const bool s1 = o1.spin;
    const bool s2 = o2.spin;

    if (s1 != s2)
        return {};

    // Branch-free index shift
    const int shift = spin_shift_obs;
    i1 -= (!s1) * shift;
    i2 -= (!s2) * shift;

    auto& GF0 = general_GF[0][general_time];

    if (symmetry == spin_structure::double_non_symm_det) {
        return s1
            ? GF0.get_element(i1, i2)
            : general_GF[1][general_time].get_element(i1, i2);
    }

    if (symmetry == spin_structure::single_det_up_det_down)
        return GF0.get_element(i1, i2);

    // single_det_up_det_down_conj
    complex val = GF0.get_element(i1, i2);
    return s1 ? val : ~val;
}









};

#endif
#endif
