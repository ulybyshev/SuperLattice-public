#include "QMC/qmc_output.h"
#include "QMC/qmc_observables.h"
#ifdef   __QMC_USAGE




qmc_output_setup::qmc_output_setup(const char* full_av_filename_template_in, const char* plus_av_filename_template_in, const char* minus_av_filename_template_in, const char* signless_av_filename_template_in,
             bool local_hdf5_flag_in, bool bin_number_addition_in, output_regime local_output_regime_in,  qmc_observables* observables_example):full_av_filename_template(full_av_filename_template_in), plus_av_filename_template(plus_av_filename_template_in),
                                                                     minus_av_filename_template(minus_av_filename_template_in), signless_av_filename_template(signless_av_filename_template_in),
             local_hdf5_flag(local_hdf5_flag_in), bin_number_addition(bin_number_addition_in), local_output_regime(local_output_regime_in)
{
    internal_bin_count=0;
#ifdef   __HDF5_USAGE
    full_av_hdf5_groups=NULL;
    plus_av_hdf5_groups=NULL;
    minus_av_hdf5_groups=NULL;
    signless_av_hdf5_groups=NULL;

if(local_hdf5_flag)
{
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



//non-hdf5 functions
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


void qmc_output_setup::get_filename(char* filename, sign_processing flag_sign)
{
    int bin_number=internal_bin_count;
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
    void qmc_output_setup::flush()
    {
        #ifdef   __HDF5_USAGE
        if(full_av_hdf5_groups!=NULL)
        full_av_hdf5.flush(H5F_SCOPE_GLOBAL);
    
        if(plus_av_hdf5_groups!=NULL)
        plus_av_hdf5.flush(H5F_SCOPE_GLOBAL);

        if(minus_av_hdf5_groups!=NULL)
        minus_av_hdf5.flush(H5F_SCOPE_GLOBAL);

        if(signless_av_hdf5_groups!=NULL)
        signless_av_hdf5.flush(H5F_SCOPE_GLOBAL);
        #endif
    }




void qmc_output_setup::output_preparations(observables_types current_type,  qmc_observables* observables_example, output_point* current_output, const char* filename_template, sign_processing flag_sign_choice, complex av_sign_time_displaced, complex err_sign_time_displaced,complex av_sign_eq_time, complex err_sign_eq_time, int index_observable)
{
	if(!local_hdf5_flag)
	{
		char filename[1024];

        switch(current_type)
        {
            case observables_types::particle_numbers:
                sprintf(filename, "%s_part_numbers.txt", filename_template);
            break;

            case observables_types::SP_GF:
                sprintf(filename, "%s_1el.txt", filename_template);		
            break;

            case observables_types::regular_tau_corr:
               sprintf(filename, "%s_2el_reg%d.txt", filename_template, index_observable);
            break;

            case observables_types::irregular_tau_corr:
                sprintf(filename, "%s_2el_irreg%d.txt", filename_template, index_observable);
            break;

            case observables_types::spatial_corr:
                 sprintf(filename, "%s_eq_time%d.txt", filename_template, index_observable);
            break;

            case observables_types::ED_spatial_corr:
                sprintf(filename, "%s_ED_equal_time_obs.txt", filename_template);
             break;

            case observables_types::ED_tau_corr:
                sprintf(filename, "%s_ED_corr%d.txt", filename_template, index_observable);
             break;

            case observables_types::Count:
                {;}
            break;
        }
		current_output->file_out=fopen_my(filename, "w");

		fprintf(current_output->file_out, "av_sign_eq_time:\nRE\t%.15le\t%.15le\nIM\t%.15le\t%.15le\n", 
			av_sign_eq_time.re, err_sign_eq_time.re,
			av_sign_eq_time.im, err_sign_eq_time.im);

        if(current_type==observables_types::SP_GF || 
            current_type==observables_types::regular_tau_corr || 
            current_type==observables_types::irregular_tau_corr || 
            current_type==observables_types::ED_tau_corr )
        {
		fprintf(current_output->file_out, "av_sign_time_displaced:\nRE\t%.15le\t%.15le\nIM\t%.15le\t%.15le\n", 
			av_sign_time_displaced.re, err_sign_time_displaced.re,
			av_sign_time_displaced.im, err_sign_time_displaced.im);
        }

		fflush(current_output->file_out);

        switch(current_type)
        {
            case observables_types::particle_numbers:
                fprintf(current_output->file_out, "Particle numbers:\n#sublattice\t spin\t particle_number_re\t particle_number_re_err \t particle_number_im \t particle_number_im_err\n");
            break;

            case observables_types::SP_GF:
                fprintf(current_output->file_out, "Single particle GF\n");
            break;

            case observables_types::regular_tau_corr:
                fprintf(current_output->file_out, "Regular 2-electron correlator\n");
            break;

            case observables_types::irregular_tau_corr:
                fprintf(current_output->file_out, "Irregular 2-electron correlator\n");
            break;

            case observables_types::spatial_corr:
                fprintf(current_output->file_out, "FormFactor\n");
            break;

            case observables_types::ED_spatial_corr:
                fprintf(current_output->file_out, "ED defined equal time observables\n#index\t obs_re\tobs_re_err \t obs_im \t obs_im_err\t caption \n");
             break;

            case observables_types::ED_tau_corr:
                fprintf(current_output->file_out, "ED-defined corelator\n");
             break;

            case observables_types::Count:
                {;}
            break;
        }


	}
	else
	{
        #ifdef   __HDF5_USAGE
		current_output->current_group=this->hdf5_group( flag_sign_choice, current_type, index_observable)->openGroup("data");
		std::string dataset_name;
	
        switch(current_type)
        {
            case observables_types::particle_numbers:
                dataset_name=std::string(filename_template) + "_part_numbers";
            break;

            case observables_types::SP_GF:
              dataset_name=std::string(filename_template) + "_1el";
            break;

            case observables_types::regular_tau_corr:
                dataset_name=std::string(filename_template) + "_2el_reg" + std::to_string(index_observable);
            break;

            case observables_types::irregular_tau_corr:
                dataset_name=std::string(filename_template) + "_2el_irreg" + std::to_string(index_observable);
            break;

            case observables_types::spatial_corr:
                 dataset_name=std::string(filename_template) + "_eq_time" + std::to_string(index_observable);
            break;

            case observables_types::ED_spatial_corr:
                 dataset_name=std::string(filename_template) + "_ED_equal_time_obs";
             break;

            case observables_types::ED_tau_corr:
                dataset_name=std::string(filename_template) + "_ED_corr" + std::to_string(index_observable);
             break;

            case observables_types::Count:
                {;}
            break;
        }
        complex current_sign_average, current_sign_error;
         if(current_type==observables_types::SP_GF || 
            current_type==observables_types::regular_tau_corr || 
            current_type==observables_types::irregular_tau_corr || 
            current_type==observables_types::ED_tau_corr )
            {
                current_sign_average=av_sign_time_displaced;
                current_sign_error=err_sign_time_displaced;
            }
            else
            {
                current_sign_average=av_sign_eq_time;
                current_sign_error=err_sign_eq_time;
            }

        this->output_sign(&(current_output->current_group), dataset_name,  (flag_sign_choice== sign_processing::only_positive || flag_sign_choice== sign_processing::only_negative) ? 1.0  : current_sign_average, current_sign_error);
		hsize_t* dimensions;
		current_output->Ndim=this->get_dimensions(current_type, dimensions, observables_example);
		H5::DataSpace space(current_output->Ndim,  dimensions);
    	current_output->current_dataset=current_output->current_group.createDataSet( dataset_name, H5::PredType::NATIVE_DOUBLE, space);
	
        current_output->start_point =new hsize_t[current_output->Ndim];
        current_output->slab_shape =new hsize_t[current_output->Ndim];
        current_output->mem_shape =new hsize_t[2];

        for(int dim_count=0; dim_count<current_output->Ndim; dim_count++)
        {
            if(dim_count==current_output->Ndim-1)
                current_output->slab_shape[dim_count]=dimensions[dim_count];
            else if(dim_count==current_output->Ndim-2)
                current_output->slab_shape[dim_count]=dimensions[dim_count];
            else 
                current_output->slab_shape[dim_count]=1;
        }
        current_output->mem_shape[0]=dimensions[current_output->Ndim-2];
        current_output->mem_shape[1]=dimensions[current_output->Ndim-1];
        delete[] dimensions;
        current_output->values_for_hd5.resize(current_output->mem_shape[0]);
	    current_output->count_k=0;
        #endif
    }
}


void qmc_output_setup::data_buffer_or_output(observables_types current_type, output_point* current_output, int index_for_storage, complex average, complex error, int i1, int i2, int i3, int i4, int i5, const char* caption)
{
    if(!local_hdf5_flag)
	{
         switch(current_type)
        {
            case observables_types::particle_numbers:
		    {
                if(i1==-1 || i2==-1)
                fprintf(current_output->file_out, "total_particle_number: %.15le\t%.15le\t%.15le\t%.15le\n", average.re,  error.re,  average.im,  error.im);   
                else
                fprintf(current_output->file_out, "%d\t%d\t%.15le\t%.15le\t%.15le\t%.15le\n", i1, i2, average.re,  error.re,  average.im,  error.im);
	             break;
            }	
            case observables_types::SP_GF:
		    {
				fprintf(current_output->file_out, "%d\t%d\t%d\t%d\t%d\t%.15le\t%.15le\t%.15le\t%.15le\n", i1,i2,i3,i4,i5, average.re,  error.re,  average.im,  error.im);
	            break;
            }	
            case observables_types::regular_tau_corr:
		    {
				fprintf(current_output->file_out, "%d\t%d\t%d\t%d\t%d\t%.15le\t%.15le\t%.15le\t%.15le\n", i1,i2,i3,i4,i5, average.re,  error.re,  average.im,  error.im);
	            break;
            }	

            case observables_types::irregular_tau_corr:
		    {
				fprintf(current_output->file_out, "%d\t%d\t%d\t%d\t%d\t%.15le\t%.15le\t%.15le\t%.15le\n", i1,i2,i3,i4,i5, average.re,  error.re,  average.im,  error.im);
	            break;
            }	

            case observables_types::spatial_corr:
		    {
                fprintf(current_output->file_out, "%d\t%d\t%.15le\t%.15le\t%.15le\t%.15le\n", i1,i2,  average.re,  error.re,  average.im,  error.im);
	             break;
            }	

            case observables_types::ED_spatial_corr:
		    {
                fprintf(current_output->file_out, "%d\t%.15le\t%.15le\t%.15le\t%.15le\t %s\n", i1, average.re,  error.re,  average.im,  error.im, caption);
	             break;
            }	

            case observables_types::ED_tau_corr:
		    {
				fprintf(current_output->file_out, "%d\t%d\t%d\t%d\t%d\t%.15le\t%.15le\t%.15le\t%.15le\n", i1,i2,i3,i4,i5, average.re,  error.re,  average.im,  error.im);
	            break;
            }	

            case observables_types::Count:
                {;}
            break;
        }
    }
    else
    {
    #ifdef   __HDF5_USAGE
        if(index_for_storage>=0)
        {
    		current_output->values_for_hd5[index_for_storage][0]=average.re;
			current_output->values_for_hd5[index_for_storage][1]=error.re;
			current_output->values_for_hd5[index_for_storage][2]=average.im;
			current_output->values_for_hd5[index_for_storage][3]=error.im;
        }
    #endif
    }
}

void qmc_output_setup::increase_counter(output_point* current_output)
{
     #ifdef   __HDF5_USAGE
    current_output->count_k++;
    #endif
}

void qmc_output_setup::output_header(observables_types current_type,output_point* current_output, int index1, int index2)
{
    if(!local_hdf5_flag)
	{
        switch(current_type)
        {
            case observables_types::particle_numbers:
		    {
	             break;
            }	
            case observables_types::SP_GF:
		    {
			    fprintf(current_output->file_out, "%d %d \n", index1, index2);
			    fprintf(current_output->file_out, "#time\t spin0\t spin\t sublat0\t sublat\t GF_RE_av_err\t GF_IM_av_err\n");
                break;
            }	
            case observables_types::regular_tau_corr:
		    {
			    fprintf(current_output->file_out, "%d %d \n", index1, index2);
			    fprintf(current_output->file_out, "#time\t spin0\t spin\t sublat0\t sublat\t GF_RE_av_err\t GF_IM_av_err\n");
                break;
            }	

            case observables_types::irregular_tau_corr:
		    {
				fprintf(current_output->file_out, "%d %d \n", index1, index2);
			    fprintf(current_output->file_out, "#time\t spin0\t spin\t sublat0\t sublat\t GF_RE_av_err\t GF_IM_av_err\n");
             break;
            }	

            case observables_types::spatial_corr:
		    {
	             break;
            }	

            case observables_types::ED_spatial_corr:
		    {
	             break;
            }	

            case observables_types::ED_tau_corr:
		    {
				fprintf(current_output->file_out, "%d %d \n", index1, index2);
			    fprintf(current_output->file_out, "#time\t spin0\t spin\t sublat0\t sublat\t GF_RE_av_err\t GF_IM_av_err\n");
               break;
            }	

            case observables_types::Count:
                {;}
            break;
        }
    }
}

void qmc_output_setup::output_finalize(output_point* current_output)
{
    if(!local_hdf5_flag)
	{
        fclose(current_output->file_out);
    }
    else
    {
    #ifdef   __HDF5_USAGE
    delete[] current_output->start_point;
    delete[] current_output->slab_shape;
    delete[] current_output->mem_shape;
    #endif
    }
}



//hdf5 functions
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
                number_groups= 1;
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

        //create separate group for general information and filling it 
        H5::Group general_info=file_to_prepare->createGroup("/general_info");
        auto add_file_as_string = [&](const std::string& filename,
                              const std::string& dataset_name)
        {
            FILE* input_file = fopen(filename.c_str(), "r");

        /*check can be skipped: qmc_output_setup is launched at the moment when all input files are already checked
        if (!input) {
            throw std::runtime_error(
                "Cannot open file: " + filename);
        }*/

             // Read the complete file
            std::string content;
            char buffer[4096];
            size_t n;

            while ((n = fread(buffer, 1, sizeof(buffer), input_file)) > 0) {
                content.append(buffer, n);
              }

            fclose(input_file);

             // HDF5 variable-length string
             H5::StrType string_type(H5::PredType::C_S1, H5T_VARIABLE);

             // One string = scalar dataset
             H5::DataSpace scalar_space(H5S_SCALAR);

            H5::DataSet dataset = general_info.createDataSet(dataset_name, string_type,scalar_space);
            dataset.write(content, string_type);
        };
        add_file_as_string(_geometry_description_file, "geometry");    
        add_file_as_string(_hoppings_description_file, "hoppings");
        if(_QMC_potentialsD)
            add_file_as_string(_QMC_potentialsD_file, "potentialsD");  

        if(_QMC_potentialsC1)
            add_file_as_string(_QMC_potentialsC1_file, "potentialsC1");  
        
        if(_QMC_potentialsC2)
            add_file_as_string(_QMC_potentialsC1_file, "potentialsC2");

        if(_QMC_corrR)
            add_file_as_string(_QMC_corrR_file, "Regular_2el_tau_correlators");

        if(_QMC_corrI)
            add_file_as_string(_QMC_corrI_file, "Irregular_2el_tau_correlators");
        
        if(_QMC_eq_corr)
            add_file_as_string(_QMC_eq_corr_file, "Equal-time_correlators");


        //addtion of technical info, format - dataset name correspond to variable name, value inside (scalar) correspond to its value
        {
            H5::DataSpace scalar_space(H5S_SCALAR);

            // beta
            {
                H5::DataSet dataset = general_info.createDataSet("inverse_temperature",H5::PredType::NATIVE_DOUBLE, scalar_space);
                dataset.write(&_inverse_temperature, H5::PredType::NATIVE_DOUBLE);
            }
            // Nt
            {
                H5::DataSet dataset =general_info.createDataSet("euclidean_time_Nt", H5::PredType::NATIVE_INT, scalar_space);
                dataset.write(&_euclidean_time_Nt, H5::PredType::NATIVE_INT);
            }
            // N_sweeps
            {
                H5::DataSet dataset = general_info.createDataSet("QMC_Nsweeps", H5::PredType::NATIVE_INT, scalar_space);
                dataset.write(& _QMC_Nsweeps, H5::PredType::NATIVE_INT);
            }
        }
        
        {
            //create subgroups for data and description for each observable
            for (size_t count_type = 0;  count_type < static_cast<size_t>(observables_types::Count); ++count_type)
            {
                for(int group_index=0; group_index<groups_to_prepare[count_type].size(); group_index++)
                {
                    H5::Group data = groups_to_prepare[count_type][group_index].createGroup("data");
                    H5::Group description = groups_to_prepare[count_type][group_index].createGroup("description");

                    //now we are creating description section for each observable
                    
                    switch(count_type){
                         case 0:
                            create_description_particle_numbers(&description, observables_example);
                         break;
                        case 1:
                            create_description_SP_GF(&description, observables_example);
                         break;
                         case 2:
                            create_description_regular_tau_corr(&description, observables_example);
                         break;
                         case 3:
                            create_description_irregular_tau_corr(&description, observables_example);
                         break;
                         case 4:
                            create_description_spatial_corr(&description, observables_example);
                         break;
                         case 5:
                            create_description_ED_spatial_corr(&description, observables_example);
                         break;
                         case 6:
                            create_description_ED_tau_corr(&description, observables_example);
                         break;
                    }

                }
            }
        }

        file_to_prepare->flush(H5F_SCOPE_GLOBAL);

    }


    void qmc_output_setup::save_spin_dimensionality(H5::Group* description,  const std::string& dim_group_name )
    {
            H5::Group dim_group = description->createGroup(dim_group_name);

            H5::StrType string_type(H5::PredType::C_S1, H5T_VARIABLE);
            H5::DataSpace scalar_space(H5S_SCALAR);
            std::string dimension_name="spin";
            H5::DataSet dataset_name = dim_group.createDataSet("name", string_type,scalar_space);
            dataset_name.write(dimension_name, string_type);

            hsize_t dims[1] = {2};
            H5::DataSpace space(1, dims);
            int spins[2];
            spins[0]=0; spins[1]=1;
            H5::DataSet dataset = dim_group.createDataSet( "values", H5::PredType::NATIVE_INT, space);
            dataset.write( spins , H5::PredType::NATIVE_INT); 
    }

     void qmc_output_setup::save_sublattice_dimensionality(H5::Group* description,   qmc_observables* observables_example, const std::string& dim_group_name )
     {
            H5::Group dim_group = description->createGroup(dim_group_name);

            H5::StrType string_type(H5::PredType::C_S1, H5T_VARIABLE);
            H5::DataSpace scalar_space(H5S_SCALAR);
            std::string dimension_name="sublattice";
            H5::DataSet dataset_name = dim_group.createDataSet("name", string_type,scalar_space);
            dataset_name.write(dimension_name, string_type);

            hsize_t dims[1] = { observables_example->LAT_QMC_current->Plat_general->number_repeated_orbitals};
            H5::DataSpace space(1,  dims);
            int* sublattices=new int[ observables_example->LAT_QMC_current->Plat_general->number_repeated_orbitals];
            for(int sublat_count=0; sublat_count<observables_example->LAT_QMC_current->Plat_general->number_repeated_orbitals; ++sublat_count)
                sublattices[sublat_count]=sublat_count;
            H5::DataSet dataset = dim_group.createDataSet( "values", H5::PredType::NATIVE_INT, space);
            dataset.write( sublattices , H5::PredType::NATIVE_INT); 
            delete[]sublattices; 
     }

      void qmc_output_setup::save_time_dimensionality(H5::Group* description,   qmc_observables* observables_example, const std::string& dim_group_name )
     {
            H5::Group dim_group = description->createGroup(dim_group_name);

            H5::StrType string_type(H5::PredType::C_S1, H5T_VARIABLE);
            H5::DataSpace scalar_space(H5S_SCALAR);
            std::string dimension_name="time";
            H5::DataSet dataset_name = dim_group.createDataSet("name", string_type,scalar_space);
            dataset_name.write(dimension_name, string_type);

            hsize_t dims[1] = { observables_example-> LAT_QMC_current->Nt};
            H5::DataSpace space(1,  dims);
            int* times=new int[ observables_example-> LAT_QMC_current->Nt];
            for(int time_count=0; time_count<observables_example->LAT_QMC_current->Nt; ++time_count)
                times[time_count]=time_count;
            H5::DataSet dataset = dim_group.createDataSet( "values", H5::PredType::NATIVE_INT, space);
            dataset.write( times , H5::PredType::NATIVE_INT); 
            delete[]times; 
     }

     void qmc_output_setup::save_kpoints_dimensionality(H5::Group* description,   qmc_observables* observables_example, const std::string& dim_group_name )
     {
            H5::Group dim_group = description->createGroup(dim_group_name);

            H5::StrType string_type(H5::PredType::C_S1, H5T_VARIABLE);
            H5::DataSpace scalar_space(H5S_SCALAR);
            std::string dimension_name="K_points";
            H5::DataSet dataset_name = dim_group.createDataSet("name", string_type,scalar_space);
            dataset_name.write(dimension_name, string_type);

             hsize_t dims[1] = { 4*global_k_values_storage.N_k};
             H5::DataSpace space(1, dims);
            double* k_points=new double[4*global_k_values_storage.N_k];
            int k_point_index=0;
            for(int k1=0; k1<observables_example->LAT_QMC_current->Plat_general->N1; k1++)
	        for(int k2=0; k2<observables_example->LAT_QMC_current->Plat_general->N2; k2++)
	        {
		        int true_index=check_if_in_k_values(&global_k_values_storage, k1,k2);
                if(true_index<0) 
                    continue;
                
                k_points[k_point_index*4 + 0]=(double)k1;
                k_points[k_point_index*4 + 1]=(double)k2;
                double k_x, k_y;
		        observables_example->LAT_QMC_current->Plat_general->momentum_coordinates((double)k1/(double)observables_example->LAT_QMC_current->Plat_general->N1,  (double)k2/(double)observables_example->LAT_QMC_current->Plat_general->N2, &k_x, &k_y );
                k_points[k_point_index*4 + 2]=k_x;
                k_points[k_point_index*4 + 3]=k_y;

                k_point_index++;
            }
        
            H5::DataSet dataset = dim_group.createDataSet( "values", H5::PredType::NATIVE_DOUBLE, space);
            dataset.write( k_points , H5::PredType::NATIVE_DOUBLE); 
            delete[]k_points;
        
     }

    void qmc_output_setup::create_description_particle_numbers(H5::Group* description,  qmc_observables* observables_example)
    {
        //number of dimensions
        //both indexes -1 correspond to total number of particles processed separately
        save_general_dimensionality(description, 2*observables_example->LAT_QMC_current->Plat_general->number_repeated_orbitals+1); //spin and sublattice index
 
        H5::Group dim_group = description->createGroup("dimension0");

            H5::StrType string_type(H5::PredType::C_S1, H5T_VARIABLE);
            H5::DataSpace scalar_space(H5S_SCALAR);
            std::string dimension_name="joint_spin_sublattice";
            H5::DataSet dataset_name = dim_group.createDataSet("name", string_type,scalar_space);
            dataset_name.write(dimension_name, string_type);

             hsize_t dims[1] = { 2*(2*observables_example->LAT_QMC_current->Plat_general->number_repeated_orbitals+1)};
             H5::DataSpace space(1, dims);
            double* spin_sublat_points=new double[dims[0]];
            int spin_sublat_index=0;
            for(int spin=0; spin<=1; spin++)
	        for(int sublat_index=0; sublat_index<observables_example->LAT_QMC_current->Plat_general->number_repeated_orbitals; sublat_index++)
	        {
		        spin_sublat_points[spin_sublat_index*2 + 0]=(double)spin;
                spin_sublat_points[spin_sublat_index*2 + 1]=(double)sublat_index;
                spin_sublat_index++;
            }
            spin_sublat_points[spin_sublat_index*2 + 0]=-1.0;
            spin_sublat_points[spin_sublat_index*2 + 1]=-1.0;
        
            H5::DataSet dataset = dim_group.createDataSet( "values", H5::PredType::NATIVE_DOUBLE, space);
            dataset.write( spin_sublat_points , H5::PredType::NATIVE_DOUBLE); 
            delete[]spin_sublat_points;
  
    }

    void qmc_output_setup::create_description_SP_GF(H5::Group* description,  qmc_observables* observables_example)
    {

        if(_QMC_nondiag_corr1)
        {
            save_general_dimensionality(description,global_k_values_storage.N_k, 2, 2, observables_example->LAT_QMC_current->Plat_general->number_repeated_orbitals, observables_example->LAT_QMC_current->Plat_general->number_repeated_orbitals, observables_example->LAT_QMC_current->Nt);
       
            save_kpoints_dimensionality(description, observables_example, "dimension0");
            save_spin_dimensionality(description, "dimension1");
            save_spin_dimensionality(description, "dimension2");
            save_sublattice_dimensionality(description,observables_example, "dimension3");
            save_sublattice_dimensionality(description,observables_example, "dimension4");
            save_time_dimensionality(description,observables_example, "dimension5");
        }
        else
        {
            save_general_dimensionality(description,global_k_values_storage.N_k, 2, observables_example->LAT_QMC_current->Plat_general->number_repeated_orbitals, observables_example->LAT_QMC_current->Nt);
       
            save_kpoints_dimensionality(description, observables_example, "dimension0");
            save_spin_dimensionality(description, "dimension1");
            save_sublattice_dimensionality(description,observables_example, "dimension2");
            save_time_dimensionality(description,observables_example, "dimension3");
        }
       
    }

    void qmc_output_setup::create_description_regular_tau_corr(H5::Group* description,  qmc_observables* observables_example)
    {
         save_general_dimensionality(description,global_k_values_storage.N_k, observables_example->LAT_QMC_current->Nt);
       
        save_kpoints_dimensionality(description, observables_example, "dimension0");
        save_time_dimensionality(description,observables_example, "dimension1");
    }

    void qmc_output_setup::create_description_irregular_tau_corr(H5::Group* description,  qmc_observables* observables_example)
    {
        save_general_dimensionality(description, observables_example->LAT_QMC_current->Nt);
    
        save_time_dimensionality(description,observables_example, "dimension0");
    }

    void qmc_output_setup::create_description_spatial_corr(H5::Group* description,  qmc_observables* observables_example)
    {
        save_general_dimensionality(description,global_k_values_storage.N_k);
       
        save_kpoints_dimensionality(description, observables_example, "dimension0");
    }


    void qmc_output_setup::create_description_ED_spatial_corr(H5::Group* description,  qmc_observables* observables_example)
    {
        save_general_dimensionality(description, observables_example->N_ED_equal_time_observables);

        H5::Group dim_group = description->createGroup("dimension0");

        H5::StrType string_type(H5::PredType::C_S1, H5T_VARIABLE);
        H5::DataSpace scalar_space(H5S_SCALAR);
        std::string dimension_name="Equal_time_ED_observables_names";
        H5::DataSet dataset_name = dim_group.createDataSet("name", string_type,scalar_space);
        dataset_name.write(dimension_name, string_type);

        hsize_t dims[1] = {  observables_example->N_ED_equal_time_observables};
        H5::DataSpace space(1, dims);
        std::vector<std::string> captions( observables_example->N_ED_equal_time_observables);

        for(int obs_count=0; obs_count< observables_example->N_ED_equal_time_observables; obs_count++)
        {
            captions[obs_count]=ED_operators_observables.ED_operators_captions[ observables_example->ED_equal_time_observables_indexes[obs_count]];
        }
        
        H5::DataSet dataset = dim_group.createDataSet( "values", string_type, space);

        std::vector<const char*> caption_ptrs(captions.size()) ;
        for (size_t i = 0; i < captions.size(); ++i)
        {
            caption_ptrs[i] = captions[i].c_str();
        }


        dataset.write( caption_ptrs.data() , string_type); 
    }


    void qmc_output_setup::create_description_ED_tau_corr(H5::Group* description,  qmc_observables* observables_example)
    {
       save_general_dimensionality(description,observables_example->LAT_QMC_current->Nt);
    
        save_time_dimensionality(description,observables_example, "dimension0");
    }


    //last dimension is always 4 numbers for re and im averages with errors
    int qmc_output_setup::get_dimensions(observables_types current_type, hsize_t*& dimensions, qmc_observables* observables_example)
    {
        switch(current_type) {
            case observables_types::particle_numbers:
            {
                int N_dim=2;
                dimensions = new hsize_t[N_dim];
                dimensions[0] = static_cast<hsize_t>( 2*observables_example->LAT_QMC_current->Plat_general->number_repeated_orbitals +1);
                dimensions[1] = 4;
                return N_dim;
            }
            case observables_types::SP_GF:
            {
                 if(_QMC_nondiag_corr1)
                {
                    int N_dim=7;
                    dimensions = new hsize_t[N_dim];
       
                    dimensions[0] = static_cast<hsize_t>(  global_k_values_storage.N_k);
                    dimensions[1] = 2;
                    dimensions[2] = 2;
                    dimensions[3] = static_cast<hsize_t>( observables_example->LAT_QMC_current->Plat_general->number_repeated_orbitals);
                    dimensions[4] = static_cast<hsize_t>( observables_example->LAT_QMC_current->Plat_general->number_repeated_orbitals);
                    dimensions[5] = static_cast<hsize_t>(observables_example->LAT_QMC_current->Nt);
                    dimensions[6] = 4;
                    return N_dim;
                }
                else
                {
                    int N_dim=5;
                    dimensions = new hsize_t[N_dim];
       
                    dimensions[0] = static_cast<hsize_t>(  global_k_values_storage.N_k);
                    dimensions[1] = 2;
                    dimensions[2] = static_cast<hsize_t>( observables_example->LAT_QMC_current->Plat_general->number_repeated_orbitals);
                    dimensions[3] = static_cast<hsize_t>(observables_example->LAT_QMC_current->Nt);
                    dimensions[4] = 4;
                    return N_dim;
                }                    
            }
            case observables_types::regular_tau_corr:
            {
                int N_dim=3;
                dimensions = new hsize_t[N_dim];
                dimensions[0] =static_cast<hsize_t>(global_k_values_storage.N_k);
                dimensions[1] = static_cast<hsize_t>( observables_example->LAT_QMC_current->Nt);
                dimensions[2] = 4;
                return N_dim;
            }
            case observables_types::irregular_tau_corr:
            {
                int N_dim=2;
                dimensions = new hsize_t[N_dim];
                dimensions[0] = static_cast<hsize_t>( observables_example->LAT_QMC_current->Nt);
                dimensions[1] = 4;
                return N_dim;
            }
            case observables_types::spatial_corr:
            {
                int N_dim=2;
                dimensions = new hsize_t[N_dim];
                dimensions[0] =  static_cast<hsize_t>(  global_k_values_storage.N_k);
                dimensions[1] = 4;
                return N_dim;
            }
            case observables_types::ED_spatial_corr:
            {
                int N_dim=2;
                dimensions = new hsize_t[N_dim];
                dimensions[0] = static_cast<hsize_t>(  observables_example->N_ED_equal_time_observables);
                dimensions[1] = 4;
                return N_dim;
            }
            case observables_types::ED_tau_corr:
            {
                int N_dim=2;
                dimensions = new hsize_t[N_dim];
                dimensions[0] = static_cast<hsize_t>(observables_example->LAT_QMC_current->Nt);
                dimensions[1] = 4;
                return N_dim;
            }
            case observables_types::Count:
            {
                dimensions = new hsize_t[0];
               return 0;
            }
        }
    }




    H5::Group* qmc_output_setup::hdf5_group(sign_processing sign, observables_types observable, int index_obs)
    {
        std::vector<H5::Group>* output_group_vec;
        switch(sign){
            case sign_processing::full:
                output_group_vec=full_av_hdf5_groups;
            break;
            case sign_processing::only_positive:
                output_group_vec=plus_av_hdf5_groups;
            break;
            case sign_processing::only_negative:
                output_group_vec=minus_av_hdf5_groups;
            break;
            case sign_processing::signless:
                output_group_vec=signless_av_hdf5_groups;
            break;
        }

        H5::Group* output_group;
        switch(observable) {
            case observables_types::particle_numbers:
                output_group=&(output_group_vec[0][0]);
            break;

            case observables_types::SP_GF:
                if(_QMC_corr1)
                   output_group=&(output_group_vec[1][0]);
                else
                   output_group=NULL;
            break;

            case observables_types::regular_tau_corr:
                 output_group=&(output_group_vec[2][index_obs]);
            break;

            case observables_types::irregular_tau_corr:
                 output_group=&(output_group_vec[3][index_obs]);
            break;

            case observables_types::spatial_corr:
                output_group=&(output_group_vec[4][index_obs]);
            break;

            case observables_types::ED_spatial_corr:
                output_group=&(output_group_vec[5][index_obs]);
             break;

            case observables_types::ED_tau_corr:
                 output_group=&(output_group_vec[6][index_obs]);
             break;

            case observables_types::Count:
                output_group=NULL;
            break;
            }
        return output_group;
    }



 void qmc_output_setup::output_sign(H5::Group* current_group,const std::string& dataset_name, complex average, complex error)
 {
    //output of sign and create bindata dataset
	hsize_t dims[1] = {4};
    H5::DataSpace space(1,  dims);
   
    double sign_data[4] = {
        average.re,
        error.re,
        average.im,
        error.im
    };

    std::string dataset_name_sign = dataset_name + "_sign";
	H5::DataSet dataset = current_group->createDataSet( dataset_name_sign, H5::PredType::NATIVE_DOUBLE, space);
    dataset.write( sign_data , H5::PredType::NATIVE_DOUBLE);  
 }



#endif
    

#endif