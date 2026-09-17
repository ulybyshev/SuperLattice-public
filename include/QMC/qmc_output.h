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
enum class observables_types;


struct output_point
{
    FILE* file_out;
    #ifdef   __HDF5_USAGE
    H5::Group current_group;
	H5::DataSet current_dataset;
    int Ndim;//dimensionality of the dataset
    hsize_t* start_point;//starting point wher to write hypeslab
    hsize_t* slab_shape;//slab for writing always includes last 2 dimensions
    hsize_t* mem_shape;//dimensions of array going into slab
    std::vector<std::array<double, 4>> values_for_hd5;
    #endif
    int count_k;
};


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
    int internal_bin_count;
    output_regime local_output_regime;

    qmc_output_setup(const char* full_av_filename_template, const char* plus_av_filename_template, const char* minus_av_filename_template, const char* signless_av_filename_template,
             bool local_hdf5_flag_in, bool bin_number_addition_in, output_regime local_output_regime_in, qmc_observables* observables_example);
    
    void get_filename(char* filename, sign_processing flag_sign);
    ~qmc_output_setup();
    void flush();
    void output_preparations(observables_types current_type,qmc_observables* observables_example, output_point* current_output, const char* filename_template, sign_processing flag_sign_choice, complex av_sign_time_displaced, complex err_sign_time_displaced,complex av_sign_eq_time, complex err_sign_eq_time, int index_observable=0);
    void output_finalize(output_point* current_output);
    void output_header(observables_types current_type,output_point* current_output, int index1, int index2);
    void increase_counter(output_point* current_output);
    void data_buffer_or_output(observables_types current_type, output_point* current_output, int index_for_storage, complex average, complex error, int i1, int i2, int i3, int i4, int i5, const char* caption);


template <typename... indexes>
void slab_output(observables_types current_type, output_point* current_output, indexes... current_indexes)
{
    if(local_hdf5_flag)
    {
    #ifdef   __HDF5_USAGE
     //number of dimensions
      int dimension_input_index = sizeof...(current_indexes); //number of arguments
      std::vector<int> input_index = {current_indexes...};
      if(dimension_input_index==current_output->Ndim-2)
      {
        for(int dim_count=0; dim_count<current_output->Ndim; dim_count++)
        {
            if(dim_count==current_output->Ndim-1)
                current_output->start_point[dim_count]=0;
            else if(dim_count==current_output->Ndim-2)
                current_output->start_point [dim_count]=0;
            else 
                current_output->start_point [dim_count]=static_cast<hsize_t>(input_index[dim_count]);
        }
         H5::DataSpace file_space = current_output->current_dataset.getSpace();
         file_space.selectHyperslab(H5S_SELECT_SET, current_output->slab_shape,  current_output->start_point);
         H5::DataSpace mem_space(2, current_output->mem_shape);

         current_output->current_dataset.write(current_output->values_for_hd5.data(), H5::PredType::NATIVE_DOUBLE,mem_space, file_space );
      }
    #endif
    }
}


#ifdef   __HDF5_USAGE
    H5::H5File full_av_hdf5;
    std::vector<H5::Group>* full_av_hdf5_groups; //index of the vector-type of observable, number of elements of the vector - number of observable of a given group
    H5::H5File plus_av_hdf5;
    std::vector<H5::Group>* plus_av_hdf5_groups;
    H5::H5File minus_av_hdf5;
    std::vector<H5::Group>* minus_av_hdf5_groups;
    H5::H5File signless_av_hdf5;
    std::vector<H5::Group>* signless_av_hdf5_groups;


    void prepare_hdf5_file(const char* filename_template, H5::H5File* file_to_prepare, std::vector<H5::Group>*& groups_to_prepare,  qmc_observables* observables_example);
    H5::Group* hdf5_group(sign_processing sign, observables_types observable, int index_obs);//returns group depending on type of sign processin, type of observable and observable index within the type

    void create_description_particle_numbers(H5::Group* description,  qmc_observables* observables_example);
    void create_description_SP_GF(H5::Group* description,  qmc_observables* observables_example);
    void create_description_regular_tau_corr(H5::Group* description,  qmc_observables* observables_example);
    void create_description_irregular_tau_corr(H5::Group* description,  qmc_observables* observables_example);
    void create_description_spatial_corr(H5::Group* description,  qmc_observables* observables_example);
    void create_description_ED_spatial_corr(H5::Group* description,  qmc_observables* observables_example);
    void create_description_ED_tau_corr(H5::Group* description,  qmc_observables* observables_example);



    template <typename... dim_sizes>
    void save_general_dimensionality(H5::Group* description, dim_sizes... dim_sizes_in)
    {
         //number of dimensions
        int number_of_dimensions = sizeof...(dim_sizes_in); //number of arguments
        std::vector<int> dimension_sizes = {dim_sizes_in...};

        {
            H5::DataSpace space(H5S_SCALAR);
            H5::DataSet dataset =  description->createDataSet( "number_of_dimensions", H5::PredType::NATIVE_INT, space);
            dataset.write( &number_of_dimensions, H5::PredType::NATIVE_INT);
        }

        {
            hsize_t dims[1] = {static_cast<hsize_t>(number_of_dimensions)};
            H5::DataSpace space(1, dims);//dimension 1 with 2 elements

            H5::DataSet dataset = description->createDataSet( "dimension_sizes", H5::PredType::NATIVE_INT, space);
            dataset.write(dimension_sizes.data(), H5::PredType::NATIVE_INT);  
        }
    }



    void save_spin_dimensionality(H5::Group* description,  const std::string& dim_group_name );
    void save_sublattice_dimensionality(H5::Group* description,   qmc_observables* observables_example, const std::string& dim_group_name );
    void save_time_dimensionality(H5::Group* description,   qmc_observables* observables_example, const std::string& dim_group_name );
    void save_kpoints_dimensionality(H5::Group* description,   qmc_observables* observables_example, const std::string& dim_group_name );

    void output_sign(H5::Group* current_group,const std::string& dataset_name, complex average, complex error);
    int get_dimensions(observables_types current_type, hsize_t*& dimensions, qmc_observables* observables_example);
   
#endif



};


/*
structure of hdf5 file:
/general_info_group-damp here geometry, hoppings, potentials, and command line options information
/observables_name_group
    /data_group
        contains data for the observable bin-by-bin. One bin contains sign(complex number of two doubles) then the data set with number of dimensions, their sizes and names described by the info. 
    /info_group
        contains the information on: number of dimensions of the data (for one bin), size of  each dimension, name of each dimension, and additional index values associated with each dimension: can be array of types type.getClass() == H5T_INTEGER, type.getClass() == H5T_DOUBLE 
        or type.getClass() == H5T_STRING. The index values are stored in one array with size (dimension of value)*(dimension size), with indexing (dimension of value)*index_number + index_inside_value 
        (can be used for k1 k2 k_X k_y coordinates and for captions for ED defined observables). Indexing can be reconstructed because the size of dimension is known

obsevables_names:
(taken from the observables_type_names )
    "particle_numbers",
    "SP_GF",
    "regular_tau_corrX",
    "irregular_tau_corrX",
    "spatial_corrX",
    "ED_spatial_corrX",
    "ED_tau_corrX" - X index of observeable amoervables of current type. 

general_info group structure; 
    dumps of geometry, hoppings,  and files describing interactions

the smallest quantum of data are 4 double precision numbers: RE_Average, RE_err, IM_Average, IM_err (error is not always computed, both average and error are computed within bin)
*/



#endif
#endif