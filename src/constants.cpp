#include "constants.h"
//Naming convention: __DOUBLE_UNFERSCOPE_WITH_CAPITALLETTERS - for preprocessor definitions; _one_underscope_and_lowercase  - for global constants
//real definition of global constants and default values
bool _executable_QMC_projection=false;

char _log_output_directory[1024];
char _geometry_description_file[1024];
char _hoppings_description_file[1024];
char _potentials_description_file[1024];


bool _test_geometry=false;
bool _compute_eigenvalues=false;
bool _compute_eigenstates=false;

int _input_error_code=0;

double _energy_limit_min=-10.0;
double _energy_limit_max=1.0;

double _alpha_limit_min=-1.0;
double _alpha_limit_max=1.0;
int _number_points_alpha=50;

bool _flag_alpha_max_optimization=false;
bool _flag_B_optimization=false;
double _alpha_for_B_optimization=0.0;
double _initial_step_optimization=0.05;
bool _flag_optimize_im_hoppings=false;

bool _potentials_input_or_optimization=true;
bool _flag_optimize_flatbands=false;

bool _flag_wannier_optimization=false;
bool _flag_manual_optimization=false;
bool _flag_original_wf=false;
char _filename_U_matrix_input[1024];
bool _full_table_C=false;


bool _ED_calculation=false;
bool _ED_numerical=false;
bool _ED_save_RAM=false;
bool  _no_C_database=false;
bool _ED_upper_lower_band_interaction=false;
bool _ED_zero_modes_interaction=false;
bool _ED_full_subspace_analysis=false;
bool _ED_no_H_eff_opt=true;
unsigned long long int _ED_Heff_Npoints=0; 
bool _ED_energy_limit_flag=false;
double _ED_energy_limit=0.0;
bool _ED_output_H_eff=false;
bool _ED_consistency_check=false;
bool _ED_only_1_el=true;

bool _dispersion_output=false;
int _dispersion_resolution=100;
double _dispersion_b1_offset=0.0;
double _dispersion_b2_offset=0.0;
bool _compute_berry_phase=false;
bool _compute_berry_number=false;
char _berry_number_file[1024];
double _berry_contour_center_b1_share=0.0;
double _berry_contour_center_b2_share=0.0;
double _berry_contour_radius=1.0;

double _alpha_table=0.0;
double _alpha_ED=0.0;

bool _TB_corrR=false;
char _TB_corrR_file[1024];
bool _TB_corrI=false;
bool _TB_corrI_output=false;
char _TB_corrI_file[1024];
bool _TB_eq_corr=false;
char _TB_eq_corr_file[1024];
bool _observables_calculation=false;
double _inverse_temperature=1.0;
int _euclidean_time_Nt=64;

double _observablesOmega_min=0.0;
double  _observablesOmega_max=-100.0; 
double  _observablesEnergy_min=-100.0;

bool _observables_k_values_selection=false;
char _observables_k_values_file[1024];

bool _QMC_calculation=false;
int _QMC_Nsweeps=100;
int _QMC_Nbins=100;
int _QMC_therm_Nsweeps=10;
QMC_initialization _QMC_init=QMC_initialization::vacuum;
char _QMC_init_conf_file[1024];
bool _QMC_potentialsD=false;
char _QMC_potentialsD_file[1024];
bool _QMC_potentialsC1=false;
char _QMC_potentialsC1_file[1024];
bool _QMC_potentialsC2=false;
char _QMC_potentialsC2_file[1024];
bool _QMC_complex_fields=false;
double _QMC_complex_shiftC1=0.0;
bool _QMC_save_configurations=false;
bool _QMC_import_configurations=false;
char _QMC_import_conf_file[1024];
double _tolerance_GF_inconsystency=1.0e-5;
bool _QMC_corr1=false;
bool _QMC_corrR=false;
char _QMC_corrR_file[1024];
bool _QMC_corrI=false;
char _QMC_corrI_file[1024];
bool _QMC_eq_corr=false;
char _QMC_eq_corr_file[1024];
bool _QMC_ED_obs=false;
char _QMC_ED_file[1024];
bool _QMC_ED_obs_file_input=false;
bool _QMC_ED_obs_file_output=false;
bool _QMC_ED_obs_ignore_zero=false;
bool _QMC_ED_corr=false;
bool _QMC_obs_histograms=false;
bool _QMC_plus_minus=false;
double  _global_factor_qmc_potential=1.0;
int _QMC_openmp_threads=1;
int _QMC_corr_skip_blocks=-1;
int _QMC_no_sign=false;
bool _QMC_nondiag_corr1=false;
//double _QMC_max_runtime=-1.0;
bool _HDF5_output=false;


bool _flag_kinetic_theory=false;

bool _flag_only_spectrum=false;

double _potentials_rescale=1.0;


int _fixed_number_schur_iterations=-1;

bool _dry_run=false;


bool _executable_an_cont=false;
char _an_cont_correlator_file[1024];
bool _an_cont_flag_substraction=false;
char _an_cont_subtract_correlator_file[1024];
char _an_cont_parameters_file[1024];
bool _an_cont_flag_checkpoint=false;
char _an_cont_checkpoint_file[1024];
char _an_cont_covariance_file[1024];
bool _an_use_full_covariance=false;
int _AC_openmp_threads=8;
bool _an_cont_verbose=false;