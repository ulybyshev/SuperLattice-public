#ifndef   __QMC_OUT
#define   __QMC_OUT
#include "constants.h"
#include "input_output.h"
#include "complex.h"
#include "QMC/errors.h"
#include <vector>


#ifdef   __QMC_USAGE
#ifdef   __HDF5_USAGE
#include <H5Cpp.h>
#endif


enum class output_regime {
	full,//output of all information: sign full, signless, plus amd minus
    only_sign_full,//only sign full output
    only_sign_less//only signless output
};  

class qmc_observables;//to resolve circular depency

//structure which contains setup for the output of bindata: 
class qmc_output_setup
{
public:
    const char* const full_av_filename_template;
    const char* const plus_av_filename_template;
    const char* const minus_av_filename_template;
    const char* const signless_av_filename_template;
    
    bool local_hdf5_flag;
    bool bin_number_addition;
    output_regime local_output_regime;

    qmc_output_setup(const char* full_av_filename_template, const char* plus_av_filename_template, const char* minus_av_filename_template, const char* signless_av_filename_template,
             bool local_hdf5_flag_in, bool bin_number_addition_in, output_regime local_output_regime_in, qmc_observables* observables_example);
    
    void get_filename(char* filename, sign_processing flag_sign, int bin_number=0);

#ifdef   __HDF5_USAGE
    H5::H5File full_av_hdf5;
    std::vector<H5::Group>* full_av_hdf5_groups;
    H5::H5File plus_av_hdf5;
    std::vector<H5::Group>* plus_av_hdf5_groups;
    H5::H5File minus_av_hdf5;
    std::vector<H5::Group>* minus_av_hdf5_groups;
    H5::H5File signless_av_hdf5;
    std::vector<H5::Group>* signless_av_hdf5_groups;

    void prepare_hdf5_file(const char* filename_template, H5::H5File* file_to_prepare, std::vector<H5::Group>*& groups_to_prepare,  qmc_observables* observables_example);
    int create_bin_groups( H5::H5File* file_to_prepare, std::vector<H5::Group>* root_groups, std::vector<H5::Group>* bin_groups, int bin_number=0);
#endif

    ~qmc_output_setup();

};


/*
structure of hdf5 file:
/particle_numbers
    /particle_numbers_bin1
    /particle_numbers_bin2
    ....

/SP_GF
    /SP_GF_bin1
        dataset "av_sign_time_displaced"
        /K1_X_K2_Y
            dataset "GF_DATA"
        .....(loop over all computed K1 and K2 values)
    /SP_GF_bin2
    ....

/regular_tau_corr0
    /regular_tau_corr0_bin1
    .....

/regular_tau_corr1
    /regular_tau_corr1_bin1
    .....

(and so on - see the list observables_type_names in qmc_observables.h)
*/



#endif
#endif