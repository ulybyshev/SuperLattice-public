#ifndef   __QMC_SIM
#define   __QMC_SIM
#include "QMC/qmc_lattice.h"
#include "QMC/qmc_observables.h"
#include "QMC/schur_solver.h"
#include "QMC/qmc_output.h"
#include <variant>
#ifdef   __QMC_USAGE
//#define __DEBUG_OUTPUT
#define __DEBUG_ERROR_TOLERANCE 1.0e-8


enum class global_update_type {
	empty,//no update
    global_HMC,//global update of continuous fields using HMC
    global_Langevin//global update of continuous fields using Langevin 
};  


enum class Tlocal_update_type {
	empty,
    Tlocal_basic,//gaussian proposal distribution for continuous fields
    Tlocal_HMC,//Tlocal update of continuous fields using HMC
   Tlocal_Langevin//Tlocal update of continuous fields using Langevin 
};


enum class STlocal_update_type {
	empty,
	STlocal_basic //single field for single time slice is updated
};


using update_type_variant = std::variant<global_update_type, Tlocal_update_type, STlocal_update_type>;


//table of correspondence between update typs and field types
const std::vector<field_type>& get_supported_fields(global_update_type type);
const std::vector<field_type>& get_supported_fields(Tlocal_update_type type);
const std::vector<field_type>& get_supported_fields(STlocal_update_type type);


bool contains_field(const std::vector<field_type>& vec, field_type target);




class qmc_simulation
{
public:
int N_current_sweeps;
qmc_lattice_base* LAT_QMC_current;
qmc_observables* LAT_OBS_current;

static int current_id;

bool compute_observables;//false if observables are not updated, e.g. if we are only thermalize (true by default)

int block_corr_measuring_interval;//for measurement of time displacement observblaes

update_type_variant update_value;
template<typename T>
void set_update_type(T value)
{
	update_value=value;
}
FILE* file_for_import=NULL;//source for import of configurations (==NULL if no import)

qmc_output_setup* current_output_setup;

qmc_simulation(int N_sweeps_in, qmc_lattice_base* LAT_QMC_in,  qmc_output_setup* current_output_setup_in=NULL);

~qmc_simulation();


//all sweeps for one bin
//TODO create input for the construction of the updates combining differente types of updates for different fields
//returns acceptance rate
double one_bin();

int output(int count_bins=0);//general routine for output which chooses between text and HDF5

private:

//for stabilization:
int number_of_blocks;
int* initial_times;
int maxrange;

FILE* log_file;
FILE* conf_file;///only activated if  _QMC_save_configurations==true

//whole bin for corresponding updates: returns acceptance rate
double global_bin(std::vector<global_update_type> current_update_list, std::vector<field_type> current_field_list);
double Tlocal_bin(std::vector<Tlocal_update_type> current_update_list, std::vector<field_type> current_field_list);
double STlocal_bin(std::vector<STlocal_update_type> current_update_list, std::vector<field_type> current_field_list);

//separate function for possible interplay between different combinations of updates
//returns acceptance rate (0.0 or 1.0 for global update)
double global_sweep(global_update_type*types_of_updates);
double Tlocal_sweep(Tlocal_update_type* types_of_updates);

double STlocal_sweep(STlocal_update_type* types_of_updates, complex_square_dense_matrix* initial_final_GF, double* maximum_inconsistency, complex* last_phase, int* number_skipped_blocks);
//in the beginning, initial evolved GF is provided, in the end it is replaced by the evolved final green function 

//preparation of time displaced propagator for the computation of observables
int compute_time_displaced_GF(complex_square_dense_matrix_float**propagators_time_displaced, int time0, bool flag_inverse);
//flag_inverse==true means inverted Euclidean delta_time in time displaced propagator

int output_text(int count_bins);//output of processed data in text files

void set_output_properties( qmc_output_setup* current_output_setup_in=NULL);

#ifdef   __HDF5_USAGE
int output_hdf5(int bin_number);//output of processed data in text files
#endif

//data structure for the stabilization
//TODO standardize an interface to stablization, so that qmc_simulation can be a template for different stabilization types
stabilization_schur <complex_square_dense_matrix, complex_vector_dense>* STAB_current; //separate for eaxh fermionic determinant


};




#endif
#endif