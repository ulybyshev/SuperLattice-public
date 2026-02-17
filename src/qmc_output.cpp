#include "QMC/qmc_output.h"
#include "QMC/qmc_observables.h"
#ifdef   __QMC_USAGE




qmc_output_setup::qmc_output_setup(const char* full_av_filename_template_in, const char* plus_av_filename_template_in, const char* minus_av_filename_template_in, const char* signless_av_filename_template_in,
             bool local_hdf5_flag_in, bool bin_number_addition_in, output_regime local_output_regime_in,  qmc_observables* observables_example):full_av_filename_template(full_av_filename_template_in), plus_av_filename_template(plus_av_filename_template_in),
                                                                     minus_av_filename_template(minus_av_filename_template_in), signless_av_filename_template(signless_av_filename_template_in),
             local_hdf5_flag(local_hdf5_flag_in), bin_number_addition(bin_number_addition_in), local_output_regime(local_output_regime_in)
{
#ifdef   __HDF5_USAGE
if(local_hdf5_flag)
{
    full_av_hdf5_groups=NULL;
    plus_av_hdf5_groups=NULL;
    minus_av_hdf5_groups=NULL;
    signless_av_hdf5_groups=NULL;

    //preparation for hdf5 output
    if(local_output_regime!=output_regime::only_sign_less)
	{
        char filename_template[1024];
        this->get_filename(filename_template, sign_processing::full);
        prepare_hdf5_file(filename_template, &full_av_hdf5, full_av_hdf5_groups, observables_example);			
	}
	if(local_output_regime==output_regime::full)
	{
		if(_QMC_plus_minus) //separate ouput of averages over positive and negative sign configurations
		{
		    {              
                char filename_template[1024];
                 this->get_filename(filename_template, sign_processing::only_positive);	
                prepare_hdf5_file(filename_template, &plus_av_hdf5,plus_av_hdf5_groups, observables_example);
			}
			{                
                char filename_template[1024];
                 this->get_filename(filename_template, sign_processing::only_negative);	
                prepare_hdf5_file(filename_template, &minus_av_hdf5, minus_av_hdf5_groups,observables_example);
			}
		}
	}
	if(_QMC_no_sign && (local_output_regime==output_regime::only_sign_less || local_output_regime==output_regime::full)) //separate output for signless averages 
	{
        char filename_template[1024];
        this->get_filename(filename_template, sign_processing::signless);	
        prepare_hdf5_file(filename_template, &signless_av_hdf5, signless_av_hdf5_groups, observables_example);
	}
}
#endif
}

#ifdef   __HDF5_USAGE
    void qmc_output_setup::prepare_hdf5_file(const char* filename_template, H5::H5File* file_to_prepare, std::vector<H5::Group>*& groups_to_prepare,  qmc_observables* observables_example)
    {
        char filename_template_full[1024];
        full_filename_my(filename_template, filename_template_full);
        char filename[1024];
        sprintf(filename, "%s.h5", filename_template_full);
		*file_to_prepare=H5::H5File(filename, H5F_ACC_EXCL);	
        groups_to_prepare=new  std::vector<H5::Group> [static_cast<size_t>(observables_types::Count)];
        //creation of groups for all observables
        for (size_t count_type = 0;  count_type < static_cast<size_t>(observables_types::Count); ++count_type)
        {
            observables_types current_type = static_cast<observables_types>(count_type);
            std::string group_name_template = "/" + observables_type_names[count_type];
            int number_groups=0;
            switch(current_type) {
            case observables_types::particle_numbers:
                number_groups=1;
            break;

            case observables_types::SP_GF:
                if(_QMC_corr1)
                    number_groups=1;
                else
                    number_groups=0;
            break;

            case observables_types::regular_tau_corr:
                number_groups= observables_example->N_reg_corr;
            break;

            case observables_types::irregular_tau_corr:
                number_groups= observables_example->N_irreg_corr;
            break;

            case observables_types::spatial_corr:
                number_groups= observables_example->N_formfactors;
            break;

            case observables_types::ED_spatial_corr:
                number_groups= observables_example-> N_ED_equal_time_observables;
             break;

            case observables_types::ED_tau_corr:
                number_groups= observables_example->N_ED_corr;
             break;

            case observables_types::Count:
                number_groups=0;
            break;
            }

            if(current_type==observables_types::particle_numbers || (current_type==observables_types::SP_GF && number_groups>0))
            {
                groups_to_prepare[count_type].push_back(file_to_prepare->createGroup(group_name_template));
            }
            else
            {
                for(int group_index=0; group_index<number_groups; group_index++)
                {
                    groups_to_prepare[count_type].push_back(file_to_prepare->createGroup(group_name_template + std::to_string(group_index)));
                }
            }
        }
    }
    int qmc_output_setup::create_bin_groups( H5::H5File* file_to_prepare, std::vector<H5::Group>* root_groups, std::vector<H5::Group>* bin_groups, int bin_number)
    {
        if(root_groups==NULL)
            return 0;
        for (size_t count_type = 0;  count_type < static_cast<size_t>(observables_types::Count); ++count_type)
        {
            for(int group_index=0; group_index<root_groups[count_type].size(); group_index++)
            {
                    std::string name_root = root_groups[count_type][group_index].getObjName();
                    bin_groups[count_type].push_back(file_to_prepare->createGroup(name_root + name_root + "_bin" + std::to_string(bin_number) ));
            }
        }
        return 1;
    }
#endif
    

qmc_output_setup::~qmc_output_setup()
{
#ifdef   __HDF5_USAGE
    if(full_av_hdf5_groups!=NULL)
        delete[] full_av_hdf5_groups;
    
    if(plus_av_hdf5_groups!=NULL)
        delete[] plus_av_hdf5_groups;

    if(minus_av_hdf5_groups!=NULL)
        delete[] minus_av_hdf5_groups;

    if(signless_av_hdf5_groups!=NULL)
        delete[] signless_av_hdf5_groups;
#endif
}

void qmc_output_setup::get_filename(char* filename, sign_processing flag_sign, int bin_number)
{
    switch (flag_sign) {
    case sign_processing::full:
        // full sign processing
        if(bin_number_addition)
        {
            sprintf(filename, "%s%d", full_av_filename_template , bin_number);			
        }
        else
        {
            sprintf(filename, "%s", full_av_filename_template);	
        }
        break;

    case sign_processing::only_positive:
        // only configurations with positive sign
        if(bin_number_addition)
        {
            sprintf(filename, "%s%d", plus_av_filename_template , bin_number);			
        }
        else
        {
            sprintf(filename, "%s", plus_av_filename_template);	
        }
        break;

    case sign_processing::only_negative:
        // only configurations with negative sign
        if(bin_number_addition)
        {
            sprintf(filename, "%s%d", minus_av_filename_template , bin_number);			
        }
        else
        {
            sprintf(filename, "%s", minus_av_filename_template);	
        }
        break;

    case sign_processing::signless:
        // sign is not taken into account
        if(bin_number_addition)
        {
            sprintf(filename, "%s%d", signless_av_filename_template , bin_number);			
        }
        else
        {
            sprintf(filename, "%s", signless_av_filename_template);	
        }
        break;

    default:
        break;
    }

}





#endif