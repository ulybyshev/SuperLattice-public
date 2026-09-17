 //declaration of global constants and default values 
 //Naming convention: __DOUBLE_UNFERSCOPE_WITH_CAPITALLETTERS - for preprocessor definitions; _one_underscope_and_lowercase  - for global constants
#ifndef   __SL_CONSTANTS
#define   __SL_CONSTANTS


enum class QMC_initialization {//how QMC is initialized
	vacuum, //allfields start from zero, except discrete opnes - those start from random
    chaos,//all fields start from random values, dispersion 1.0 for all continuous fields
    initial_conf//all fields start from provided initial configuration
};

extern QMC_initialization _QMC_init;
extern char _QMC_init_conf_file[1024];

extern bool _dry_run;
extern bool _executable_QMC_projection;//should be turned true in QMC and projection routine to select the mandatory command line options

extern char _log_output_directory[1024];
extern char _geometry_description_file[1024];
extern char _hoppings_description_file[1024];
extern char _potentials_description_file[1024];


extern bool _test_geometry;
extern bool _compute_eigenvalues;
extern bool _compute_eigenstates;

extern int _input_error_code; //==0 if everything is OK, negative in case of log directory error (no log file can be created, error code output with printf), positive if log file can be created, but some error happened
extern double _energy_limit_min;
extern double _energy_limit_max;
extern double _alpha_limit_min;
extern double _alpha_limit_max;
extern int _number_points_alpha;


extern bool _flag_alpha_max_optimization;
extern bool _flag_B_optimization;
extern double _alpha_for_B_optimization;

extern double _initial_step_optimization;
extern bool _flag_optimize_im_hoppings;


extern bool _potentials_input_or_optimization;
extern bool _flag_optimize_flatbands;
extern bool _flag_wannier_optimization;
extern bool _flag_manual_optimization;
extern bool _flag_original_wf;
extern char _filename_U_matrix_input[1024];
extern bool _full_table_C;

extern bool _ED_calculation;
extern bool _ED_numerical;
extern bool _ED_save_RAM;
extern bool  _no_C_database;
extern bool _ED_upper_lower_band_interaction;
extern bool _ED_zero_modes_interaction;
extern bool _ED_full_subspace_analysis;
extern bool _ED_no_H_eff_opt;
extern unsigned long long int _ED_Heff_Npoints; 
extern bool _ED_energy_limit_flag;
extern double _ED_energy_limit;
extern bool _ED_output_H_eff;
extern bool _ED_consistency_check;
extern bool _ED_only_1_el;


extern bool _flag_only_spectrum;
extern bool _dispersion_output;
extern int _dispersion_resolution;
extern double _dispersion_b1_offset;
extern double _dispersion_b2_offset;
extern bool _compute_berry_phase;
extern bool _compute_berry_number;
extern char _berry_number_file[1024];
extern double _berry_contour_center_b1_share;
extern double _berry_contour_center_b2_share;
extern double _berry_contour_radius;

extern double _alpha_table;
extern double _alpha_ED;

extern bool _TB_corrR;
extern char _TB_corrR_file[1024];
extern bool _TB_corrI;
extern bool _TB_corrI_output;//if false (and it is false by default) - EUclidean correators are not computed in TB regime, goes directly to spectral functions
extern char _TB_corrI_file[1024];
extern bool _TB_eq_corr;
extern char _TB_eq_corr_file[1024];
extern bool _observables_calculation;
extern double _inverse_temperature;
extern int _euclidean_time_Nt;


extern double _observablesOmega_min;
extern double  _observablesOmega_max; 
extern double  _observablesEnergy_min;

//for both TB and QMC part: of only particular lattice momenta are interesting
extern bool _observables_k_values_selection;
extern char _observables_k_values_file[1024];

extern bool _QMC_calculation;
extern int _QMC_Nsweeps;
extern int _QMC_Nbins;
extern int _QMC_therm_Nsweeps;
extern bool _QMC_potentialsD;
extern char _QMC_potentialsD_file[1024];
extern bool _QMC_potentialsC1;
extern char _QMC_potentialsC1_file[1024];
extern bool _QMC_potentialsC2;
extern char _QMC_potentialsC2_file[1024];
extern bool _QMC_complex_fields;//if true, turns on complex fields e.g. for  complex langevin, thimbles or GF solutions (right now used for the import of complex saddle point field configurations)
extern double _QMC_complex_shiftC1; //complex shift for C1 fields
extern bool _QMC_save_configurations;
extern bool _QMC_import_configurations;//if true, configurations are imported from files,
extern char _QMC_import_conf_file[1024];//list of file names for each bin of imported configurations
extern double _tolerance_GF_inconsystency; //blocks in sweeps are skipped if GF error is larger than this number (1.0e-5 by default)
//For QMC observables
extern bool _QMC_corr1;
extern bool _QMC_corrR;
extern char _QMC_corrR_file[1024];
extern bool _QMC_corrI;
extern char _QMC_corrI_file[1024];
extern bool _QMC_eq_corr;
extern char _QMC_eq_corr_file[1024];
extern bool _QMC_ED_obs;
extern bool _QMC_ED_obs_file_input;
extern char _QMC_ED_file[1024];
extern bool _QMC_ED_obs_file_output;
extern bool _QMC_ED_obs_ignore_zero;
extern bool _QMC_ED_corr;
extern bool _QMC_obs_histograms;
extern bool _QMC_plus_minus;
extern double _global_factor_qmc_potential;
extern int _QMC_openmp_threads; //maximum number of openMP threads in QMC calculations if openMP is allowed (if OPWNMP_USAGE option is ised in makefile during compilation); 1 by default
extern int _QMC_corr_skip_blocks;//All time-displaced correlators can in principle be computed at the beginning of each stabilization block.
//however, it is too costly and probably not beneficial due to autocorrelations if not all fields are updated. 
//thus certain amount of blocks can be skipped. Default value  -1 corresponds to computation of correlators only after full sweep
extern int _QMC_no_sign;//if true, both sign-full and sign-less data procesings are provided in QMC run
extern bool _QMC_nondiag_corr1;//if true, compute spin and sublattice-nodiagonal single electron correlations ( false by default)
//extern double _QMC_max_runtime;//maximum runtime in seconds for QMC calculation; if -1, no time limit is enforced (default: -1)
extern bool _HDF5_output;//bindata output in hdf5 format


//for kinetic theory
extern bool _flag_kinetic_theory;//if true - switch to kinetic theory calculation
// for lattice defined in general geometry and hopping files and potentials defined using QMC potentials 


//for analytical continuation - command line parameters
extern bool _executable_an_cont;//should be turned true in analytical continuation routine to select the mandatory command line options
extern char _an_cont_correlator_file[1024];//input file for correlator
extern bool _an_cont_flag_substraction; //true if there is correlator to subtract
extern char _an_cont_subtract_correlator_file[1024];//input for correaltor to subtract
extern char _an_cont_parameters_file[1024];//parameters file
extern bool _an_cont_flag_checkpoint;//true if launch from already thermalized configurations
extern char _an_cont_checkpoint_file[1024];//checkpoint file if start fro already thermalized configurations
extern char _an_cont_covariance_file[1024];//file for the covariance matrix
extern bool _an_use_full_covariance; //usage of covariance matrix
extern int _AC_openmp_threads;
extern bool _an_cont_verbose; //verbose mode of abalytical continuation with more detailed logs saved

const double _spin_symmetry_precision=1.0e-10;

const double my_pi=3.14159265358979323846;

extern double _potentials_rescale;


///for qmc
extern int _fixed_number_schur_iterations;

//to reduce number of non-zero elements in the Hamiltonian matrix
#define _TOLERANCE_ZERO_HOPPING 1.0e-10


#endif




