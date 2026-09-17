#include "constants.h"
#include "input_output.h"
#include <vector>

//summary of all options:
/*

TODO: Properly sort options in  input_output.cpp file
Debug options:
  -dry_run              - Enable "dry_run" mode: SuperLattice does all steps which it would do before starting a simulation. Use dry run mode, to check whether your launch-flags are properly recognized. Generates also 'general_log.txt'.
General Options:
  -test_geometry        - output of files suitable for gnuplot scripts depicting the geometrical structure of the lattice and hoppings   
  -logs                 - path to directory to place logsfiles and output (MANDATORY)
  -geometry_input       - file contaning the description of the geometry of the lattice (MANDATORY)
  -hoppings_input       - file contaning the description of the hoppings on the lattice (MANDATORY)
  
  Potentials·Options·(one·of·-potentials_input·or·-potentials_opt·is·MANDATORY):
  -potentials_input     - file contaning the description of the interactions on the lattice (one of these two options is MANDATORY)
  -potentials_opt       - file contaning the description of the optimized interactions (if potentials are being optimized, pther optimization options do not work)
  -potentials_opt_f     - same, but potentials are optimized for the flatband terms: minimization of the ratio (spin-spin interaction to onsite interaction)
  -potentials_rescale   - global rescaling factor for potentials;
  
  Wavefunction·and·Optimization·Options:
  -wannier              - additional refinement of the zero modes: maximally localized Wannier functions are used (without this option: just wavefunction around isolated defect)
  -manual_opt           - manual unitary transformation of the states inside flat band (filename with unitary matrix parameters required)
  -original_wf          -usage of original wavefunctions, obtained from diagonalization of Hamiltonian

Eigenvalues and Eigenstates Options:
  -compute_eigenvalues  - diagonalization of the Hamiltonian and output of eigenvalues
  -compute_eigenstates  - computation and output of eigenstates in addition to the output of eigenvalues
  -e_min                - minimal energy for output of wavefunction
  -e_max                - maximal energy for output of wavefunction
  -a_min                - minimal alpha for interaction
  -a_max                - maximal alpha for interaction
  -a_points             - number of points in alpha profile
  -alpha_max_opt        - minimization of alpha value, at which B turns to be positive(no parameters)
  -b_opt                - maximization of B value at given alpha
  -init_step_opt        - initial step in any optimization routine
  -full_table_C         - print full table of C coefficients at given alpha (balance between Hubbard and long range interactions)
                         doesn't work if even one of the optimization options is turned on
 -only_spectrum         - no study of effective interactions, only output of spectrum and wavefunctions and computation of observables
 -dispersion            -output of the dispersion relation
 -dispersion_resolution - change the dispersion resolution for the output (100 by default)
 -dispersion_b1_offset  - offsets for dispersion plot in units of B1 and b2 reciprocal lattice vectors
 -dispersion_b2_offset
 -berry_phase            -compute Berry phase for the circle of Radius (provided as parameter)
 -berry_number           - in addition to Berry phase from eigenvector, also compute winding number using the file with sublattice structure for Hamiltonian (see lattice.h for filestructure)
 -berry_center_b1        -center of contour to get Berry phase in shares of b1 and b2 reciiprocal lattice vectors
 -berry_center_b2


 Exact·Diagonalization·(ED)·Options:
 -ED			        -computes energy levels making exact diagonalization for effective Hamiltonian including inter-band and intra-band terms (at given alpha). Doesn't work if optimization is turned on
                        normally only takes into account 1-electron excitations to upper and lower bands (this is the best variant if only charge-charge interactions are present)
                        if also squared kinetic energy interactions are present, the best variant is complete ED, when 2,3 and 4-electron excitations are taken into account (see the next option)
    -ED_full            - 2,3, and 4-electron excitations are taken into account
    -ED_numerical       -analytical expressions for quantum operators are skipped and all interaction integrals are computed immediately (slower regime, but requires less RAM) 
    -ED_int_up_down     - takes into account interaction terms in upper and lower band, otherwise these terms are ignored
    -ED_int_zero        - takes into account interaction terms in zero modes band, otherwise these terms are ignored and only kinetic energy is taken into account
    -no_C_data		    - prohibits the computation of C coefficient using database (should be turned on if RAM is limited) 
    -ED_full_subspace   - for two defects: includes not only spin-spin-dwn, but also two spin-upm one spin-up and empty subspace, anaöysis of effective Hamiltonian is also made afterwards
    -ED_save_RAM        - reduction of the RAM usage paying the price by increasing CPu usage
    -ED_energy_limit    - energy limit for intermediate states (should be given as parameter)
    -ED_Heff_opt        - optimization of the structure of effective Hamiltonian, number of points should be provided
    -ED_output_H_eff    - printing H_eff into file
    -ED_check           - checks for indexing consistency


Observables·in·Tight-Binding·(TB)·Model:
-observablesTB          -switched to the regime of the computation of the observables in free TB model
                                inverse temperature is 1.0 by default, Euclidean time resolution is 100 points by default
     -TB_corrI         - computation of irregular correlator of two 2-particle operators, operators are defined in the provided file (format same as in QMC)
     -TB_corrI_output  - if true, output of Euclidean time correlators for the TB case, if false (default value) - no correlators, only spectral functions
    -obervablesNt      - updates  resolution in euclidean time  
    -obervablesBeta    - updates  inverse temperature value
    -observablesOmega_min - limits for the frequencies for spectral functions assosiated with the correlator
    -observablesOmega_max - 
    -observablesEnergy_min - minimal absolute value of energy included in the calculation of the observable and corresponding spectral function

    -observables_k_values - values of lattice momentum are selected from the provided file


Quantum·Monte·Carlo·(QMC)·Options:
    -QMC                    - turns on QMC regime, Nbins should be provided, it uses the same Nt and beta as in the calculation of observables, 
    -QMC_import             -turns on QMC regime, but with import of configuratios instead of real updates, parameter: filename, contaning number of bins and list of file names contaning configurations for each bin
                            -potentials should be provided even in QMC_import regime, since potentials define number of auxiliary fields and coefficients in front of them
                            if both QMC and QMC_import are present, QMC_import takes precedence
    -QMC_Nsweeps         - Nsweeps (can be reduced in QMC_import regime of there are no more configurations in files)
   -QMC_Nsweeps_therm   -changes number of sweeps spent on thermalization before the first bin starts (ignored in QMC_import regime)
   -QMC_schur 			-fixes number of Schur iterations  (number of schur iterations provided)
                        at least one of QMC potentials should be defined:
   -QMC_init_conf        -QMC starts from designated configuration (filename provided)
   -QMC_init_random      -QMC starts from random configuration (by default QMC starts from vacuum configuration)
   -QMC_potentialsD     -file of potentials for QMC, with operators coupled to discrete field
   -QMC_potentialsC1    -file of potentials for QMC, with operators coupled to continuous field with eigenvectors of potentials matrix
   -QMC_potentialsC2    -file of potentials for QMC, with operators coupled to continuous field without eigenvectors of potentials matrix
   -QMC_save            -save configurations of auxiliary field for further processing (one file for each bin with bunch of configurations after each sweep)   
   -QMC_tolerance_GF    -maximum inconsystency in GF in QMC (if inconsystency is larger, blocks are skipped)
   -QMC_corr1           -computation of single particle spectral functions (only diagonal in spin and sublattice index)
   -QMC_corr1_nondiag    -computation of single particle spectral functions (also including non-diagonal in spin and sublattice)
   -QMC_corrR           -computation of regular correlator of two 2-particle operators (translation symmetry is implied), operators are defined in the provided file
   -QMC_corrI           -computation of irregular correlator of two 2-particle operators (translation symmetry is NOT implied), operator sare defined in the provided file
   -QMC_eq_corr        -computation of formfactors of correlators listed in the provided file
   -QMC_ED_obs         -computation of observables defined in "observables_ED_operators.cpp" file (initiate_ED_operator_observables function), optional parameter - filename, this file willl be opened and passed to initialization function
   -QMC_ED_obs_output - output of ED observbles with their wick decomoposition into file 
   -QMC_ED_obs_ignore_zero - ignore zero time in ED-defined Euclidean time correlators (helps with too large observables)
   -QMC_obs_histograms    -  output of historgams of equal time observables
   -QMC_plus_minus    -  separate ouput for the observables when sign is positive and negative (analysis of the sign problem)
   -QMC_p_rescale       -global rescaling of potential (double precision number should be provided)
   -QMC_openmp          - provides maximum number of OpenMp threads in QMC part of the code
   -QMC_corr_skip_blocks - skips provided  amount of stabilization blocks in the computation of time-displaced correlators (e.g. 1 skipped block measn that measurement is made in each 2nd block)
    -QMC_no_sign        - if this option is provided, both sign-full and sign-less data procesings are provided in QMC run
    -QMC_complex        - allows for auxiliary fields to be complex (optimization of the sign problem), parameter - IM shift of C1 fields (constant, applied for all C1 fields)
    -QMC_complexM        - same for negative shift
    -MAX_RUNTIME        - maximum runtime in seconds for QMC calculation; stops before starting a new bin if estimated to exceed this time (default: -1, no limit)
   -HDF5_output        - output of bindata in HDF5 format
   
   
   -kinetic            -switches the code to kinetic theory computations (potentials are taken from -QMC_potentialsC2)


    analytical continuation command line parameters
    -AC_input_corr     - input Euclidean correlator (mandatory, filename must be provided)
    -AC_subtract_corr     -  Euclidean correlator to subtract from the input one (filename should be provided, optional)
    -AC_parameters    - parameters file for analytical continuation (mandatory, filename must be provided)
    -AC_checkpoint    - to start from already thermalized configurations (optoinal, filename should be provided)
    -AC_covariance    - full covariance matrix file for weighted chi-square calculation (optional, filename should be provided)
    -AC_openmp        -  number of openMP threads in SAC (8 by default)
    -AC_verbose      - turns on verbose mode opf analytical continuation with more detailed logs

 */

//table of errors
/*
    _input_error_code
    1 - error in reading -logs parameter
    2 - no logs parameter
    3 - error in reading -geometry_input parameter
    4 - no geometry_input parameter
    5 - error in reading -hoppings_input parameter
    6 - no hoppings_input parameter
    7 - error in reading -e_min parameter
    8 - error in reading -e_max parameter
    9 - error in reading -a_min parameter
    10 - error in reading -a_max parameter
    11 - error in reading -b_opt parameter
    .
    .
    .
*/

bool option_exists (char** start, char** stop, const std::string& option)
{
    return std::find(start, stop, option)!=stop;
}

/*
char* option_parameter (char** start, char** stop, const std::string& option)
{
    char ** parameter = std::find(start, stop, option);
   if (parameter != stop && ++parameter != stop && (*parameter)[0] != '-') {
    return *parameter;
    }
    return NULL;
}
    */

char* option_parameter(char** start, char** stop, const std::string& option)
{
char** parameter = std::find(start, stop, option);

// Option was not found
if (parameter == stop)
    return NULL;

// Move to the argument following the option
++parameter;

// There is no argument following the option
if (parameter == stop)
    return NULL;

char* value = *parameter;

// Try to parse the entire string as a double
char* endptr = NULL;
errno = 0;

std::strtod(value, &endptr);

// Accept valid numbers, including negative numbers:
// -1.0
// -0.5
// -2.3e-4
// +1.2
//
// The entire string must be consumed.
if (endptr != value && *endptr == '\0' && errno != ERANGE)
    return value;

// If it does not start with '-', it can still be a
// non-numeric parameter, such as a filename or string.
if (value[0] != '-')
    return value;

// Starts with '-' but is not a valid number:
// treat it as another option.
return NULL;

}




// Check whether a string is a valid number
bool is_number(const char* value)
{
    if (value == nullptr || *value == '\0')
        return false;

    char* endptr = nullptr;
    errno = 0;

    std::strtod(value, &endptr);

    // Valid only if:
    // 1. At least one character was converted
    // 2. The entire string was consumed
    // 3. No range error occurred
    return endptr != value && *endptr == '\0' && errno != ERANGE;
}

bool parse_cmd_line(const int& argc, char ** argv)
{
//common options start
////////////////
    if(option_exists(argv, argv+argc,"-logs"))
    {
	char *N_string = option_parameter(argv, argv+argc, "-logs");
	if(!N_string) 
	{
    	    printf("Error in reading -logs parameter\n");
    	    _input_error_code=-1;
    	    return false;
	}
	else 
	{
	     sprintf(_log_output_directory,"%s",option_parameter( argv, argv+argc,"-logs"));
	}
    }
    else
    {
    	_input_error_code=-2;
	    return false;
    }

//common options end
////////////////


if(_executable_QMC_projection)
{//_executable_QMC_projection
    if(option_exists(argv, argv+argc, "-test_geometry")) 
    {
	_test_geometry=true;
    }


    if(option_exists(argv, argv+argc, "-compute_eigenvalues")) 
    {
	_compute_eigenvalues=true;
    }


    if(option_exists(argv, argv+argc, "-compute_eigenstates")) 
    {
	_compute_eigenvalues=true;
	_compute_eigenstates=true;
    }

    if(option_exists(argv, argv+argc, "-wannier")) 
    {
        _flag_wannier_optimization=true;
    }
    if(option_exists(argv, argv+argc, "-original_wf")) 
    {
        _flag_original_wf=true;
    }

    if(option_exists(argv, argv+argc,"-manual_opt"))
    {
	char *N_string = option_parameter(argv, argv+argc, "-manual_opt");
        if(!N_string) 
        {
            printf("Error in reading -manual_opt parameter\n");
            _input_error_code=104;
	}   
        else 
	{
            sprintf(_filename_U_matrix_input,"%s",option_parameter( argv, argv+argc,"-manual_opt"));
            _flag_manual_optimization=true;
	}
    }


    if(option_exists(argv, argv+argc, "-no_C_data")) 
    {
	_no_C_database=true;
    }

    if(option_exists(argv, argv+argc, "-only_spectrum")) 
    {
    _flag_only_spectrum=true;
    }
     if(option_exists(argv, argv+argc, "-dispersion")) 
    {
    _dispersion_output=true;
    }

    if(option_exists(argv, argv+argc,"-geometry_input"))
    {
	char *N_string = option_parameter(argv, argv+argc, "-geometry_input");
	if(!N_string) 
	{
    	    printf("Error in reading -geometry_input parameter\n");
    	    _input_error_code=3;
	}	
	else 
	{
    	    sprintf(_geometry_description_file,"%s",option_parameter( argv, argv+argc,"-geometry_input"));
	}
    }
    else
    {
	_input_error_code=4;
    }


    if(option_exists(argv, argv+argc,"-hoppings_input"))
    {
	char *N_string = option_parameter(argv, argv+argc, "-hoppings_input");
	if(!N_string) 
	{
		printf("Error in reading -hoppings_input parameter\n");
    	    _input_error_code=5;
	}
	else 
	{
    	    sprintf(_hoppings_description_file,"%s",option_parameter( argv, argv+argc,"-hoppings_input"));
	}
    }
    else
    {
	_input_error_code=6;
    }


    if(option_exists(argv, argv+argc,"-e_min"))
    {
	char *N_string = option_parameter(argv, argv+argc, "-e_min");
	if(!N_string) 
	{
    	    printf("Error in reading -e_min parameter\n");
    	    _input_error_code=7;
    	    return false;
	}
	else 
	{
	     _energy_limit_min=atof(option_parameter( argv, argv+argc,"-e_min"));
	}
    }

    if(option_exists(argv, argv+argc,"-ED_energy_limit"))
    {
    char *N_string = option_parameter(argv, argv+argc, "-ED_energy_limit");
    if(!N_string) 
    {
            printf("Error in reading -ED_energy_limit parameter\n");
            _input_error_code=123;
            return false;
    }
    else 
    {
        _ED_energy_limit_flag=true;
        _ED_energy_limit=atof(option_parameter( argv, argv+argc,"-ED_energy_limit"));
    }
    }


    if(option_exists(argv, argv+argc,"-e_max"))
    {
	char *N_string = option_parameter(argv, argv+argc, "-e_max");
	if(!N_string) 
	{
    	    printf("Error in reading -e_max parameter\n");
    	    _input_error_code=8;
    	    return false;
	}
	else 
	{
	     _energy_limit_max=atof(option_parameter( argv, argv+argc,"-e_max"));
	}
    }



    if(option_exists(argv, argv+argc,"-a_min"))
    {
	char *N_string = option_parameter(argv, argv+argc, "-a_min");
	if(!N_string) 
	{
    	    printf("Error in reading -a_min parameter\n");
    	    _input_error_code=9;
    	    return false;
	}
	else 
	{
	     _alpha_limit_min=atof(option_parameter( argv, argv+argc,"-a_min"));
	}
    }

    if(option_exists(argv, argv+argc,"-a_max"))
    {
	char *N_string = option_parameter(argv, argv+argc, "-a_max");
	if(!N_string) 
	{
    	    printf("Error in reading -a_max parameter\n");
    	    _input_error_code=10;
    	    return false;
	}
	else 
	{
	     _alpha_limit_max=atof(option_parameter( argv, argv+argc,"-a_max"));
	}
    }

    if(option_exists(argv, argv+argc,"-a_points"))
    {
    char *N_string = option_parameter(argv, argv+argc, "-a_points");
    if(!N_string) 
    {
            printf("Error in reading -a_max parameter\n");
            _input_error_code=10;
            return false;
    }
    else 
    {
         _number_points_alpha=atoi(option_parameter( argv, argv+argc,"-a_points"));
    }
    }



    if(option_exists(argv, argv+argc, "-alpha_max_opt")) 
    {
	_flag_alpha_max_optimization=true;
    }

    if(option_exists(argv, argv+argc,"-b_opt"))
    {
	_flag_B_optimization=true;
	char *N_string = option_parameter(argv, argv+argc, "-b_opt");
	if(!N_string) 
	{
    	    printf("Error in reading -b_opt parameter\n");
    	    _input_error_code=11;
    	    return false;
	}
	else 
	{
	     _alpha_for_B_optimization=atof(option_parameter( argv, argv+argc,"-b_opt"));
	}
    }



    if(option_exists(argv, argv+argc,"-init_step_opt"))
    {
	char *N_string = option_parameter(argv, argv+argc, "-init_step_opt");
	if(!N_string) 
	{
    	    printf("Error in reading -init_step_opt parameter\n");
    	    _input_error_code=12;
    	    return false;
	}
	else 
	{
	     _initial_step_optimization=atof(option_parameter( argv, argv+argc,"-init_step_opt"));
	}
    }


    if(option_exists(argv, argv+argc,"-dispersion_resolution"))
    {
    char *N_string = option_parameter(argv, argv+argc, "-dispersion_resolution");
    if(!N_string) 
    {
            printf("Error in reading -dispersion_resolution parameter\n");
            _input_error_code=35;
            return false;
    }
    else 
    {
        _dispersion_resolution=atoi(option_parameter( argv, argv+argc,"-dispersion_resolution"));
    }
    }

    if(option_exists(argv, argv+argc,"-dispersion_b1_offset"))
    {
    char *N_string = option_parameter(argv, argv+argc, "-dispersion_b1_offset");
    if(!N_string) 
    {
            printf("Error in reading -dispersion_b1_offset parameter\n");
            _input_error_code=36;
            return false;
    }
    else 
    {
        _dispersion_b1_offset=atof(option_parameter( argv, argv+argc,"-dispersion_b1_offset"));
    }
    }


    if(option_exists(argv, argv+argc,"-dispersion_b2_offset"))
    {
    char *N_string = option_parameter(argv, argv+argc, "-dispersion_b2_offset");
    if(!N_string) 
    {
            printf("Error in reading -dispersion_b2_offset parameter\n");
            _input_error_code=37;
            return false;
    }
    else 
    {
        _dispersion_b2_offset=atof(option_parameter( argv, argv+argc,"-dispersion_b2_offset"));
    }
    }

    if(option_exists(argv, argv+argc,"-berry_phase"))
    {
    char *N_string = option_parameter(argv, argv+argc, "-berry_phase");
    if(!N_string) 
    {
            printf("Error in reading -berry_phase parameter\n");
            _input_error_code=37;
            return false;
    }
    else 
    {
        _berry_contour_radius=atof(option_parameter( argv, argv+argc,"-berry_phase"));
        _compute_berry_phase=true;
    }
    }



    if(option_exists(argv, argv+argc,"-berry_number"))
    {
    char *N_string = option_parameter(argv, argv+argc, "-berry_number");
    if(!N_string) 
    {
            printf("Error in reading -berry_number parameter\n");
            _input_error_code=38;
            return false;
    }
    else 
    {
        sprintf(_berry_number_file,"%s",option_parameter( argv, argv+argc,"-berry_number"));
        _compute_berry_number=true;
    }
    }
    

    if(option_exists(argv, argv+argc,"-berry_center_b1"))
    {
    char *N_string = option_parameter(argv, argv+argc, "-berry_center_b1");
    if(!N_string) 
    {
            printf("Error in reading -berry_center_b1 parameter\n");
            _input_error_code=38;
            return false;
    }
    else 
    {
        _berry_contour_center_b1_share=atof(option_parameter( argv, argv+argc,"-berry_center_b1"));
    }
    }


    if(option_exists(argv, argv+argc,"-berry_center_b2"))
    {
    char *N_string = option_parameter(argv, argv+argc, "-berry_center_b2");
    if(!N_string) 
    {
            printf("Error in reading -berry_center_b2 parameter\n");
            _input_error_code=38;
            return false;
    }
    else 
    {
        _berry_contour_center_b2_share=atof(option_parameter( argv, argv+argc,"-berry_center_b2"));
    }
    }



    bool flag_p_input=false;
    if(option_exists(argv, argv+argc,"-potentials_input"))
    {
	char *N_string = option_parameter(argv, argv+argc, "-potentials_input");
	if(!N_string) 
	{
		printf("Error in reading -potentials_input parameter\n");
    	    _input_error_code=13;
	}
	else 
	{
    	    sprintf(_potentials_description_file,"%s",option_parameter( argv, argv+argc,"-potentials_input"));
	        _potentials_input_or_optimization=true;
            flag_p_input=true;
    }
    }



    bool flag_p_opt=false;
    if(option_exists(argv, argv+argc,"-potentials_opt"))
    {
        char *N_string = option_parameter(argv, argv+argc, "-potentials_opt");
        if(!N_string) 
        {
            printf("Error in reading -potentials_opt parameter\n");
            _input_error_code=15;
        }
        else 
        {
            sprintf(_potentials_description_file,"%s",option_parameter( argv, argv+argc,"-potentials_opt"));
            _potentials_input_or_optimization=false;
            flag_p_opt=true;;
        }
    }
    if(option_exists(argv, argv+argc,"-potentials_opt_f"))
    {
        char *N_string = option_parameter(argv, argv+argc, "-potentials_opt_f");
        if(!N_string) 
        {
            printf("Error in reading -potentials_opt_f parameter\n");
            _input_error_code=15;
        }
        else 
        {
            sprintf(_potentials_description_file,"%s",option_parameter( argv, argv+argc,"-potentials_opt_f"));
            _potentials_input_or_optimization=false;
            _flag_optimize_flatbands=true;
            flag_p_opt=true;;
        }
    }



    if(option_exists(argv, argv+argc,"-potentials_rescale"))
    {
    char *N_string = option_parameter(argv, argv+argc, "-potentials_rescale");
    if(!N_string) 
    {
            printf("Error in reading -potentials_rescale parameter\n");
            _input_error_code=7;
            return false;
    }
    else 
    {
         _potentials_rescale=atof(option_parameter( argv, argv+argc,"-potentials_rescale"));
    }
    }

   if(option_exists(argv, argv+argc,"-full_table_C"))
    {
    char *N_string = option_parameter(argv, argv+argc, "-full_table_C");
    if(!N_string) 
    {
            printf("Error in reading -full_table_C parameter\n");
            _input_error_code=18;
            return false;
    }
    else if(!_flag_alpha_max_optimization  && !_flag_B_optimization && _potentials_input_or_optimization) 
    {
        _full_table_C=true;
         _alpha_table=atof(option_parameter( argv, argv+argc,"-full_table_C"));
    }
    }

   if(option_exists(argv, argv+argc,"-ED"))
    {
    char *N_string = option_parameter(argv, argv+argc, "-ED");
    if(!N_string) 
    {
            printf("Error in reading -ED\n");
            _input_error_code=18;
            return false;
    }
    else if(!_flag_alpha_max_optimization  && !_flag_B_optimization && _potentials_input_or_optimization) 
    {
        _ED_calculation=true;
         _alpha_ED=atof(option_parameter( argv, argv+argc,"-ED"));
    }
    }

    if(option_exists(argv, argv+argc,"-ED_numerical"))
    {
        _ED_numerical=true;
    }

    if(option_exists(argv, argv+argc, "-ED_int_up_down")) 
    {
    _ED_upper_lower_band_interaction=true;
    }

    if(option_exists(argv, argv+argc, "-ED_full")) 
    {
       _ED_only_1_el=false;
    }


    if(option_exists(argv, argv+argc, "-ED_int_zero")) 
    {
    _ED_zero_modes_interaction=true;
    }


    if(option_exists(argv, argv+argc, "-ED_full_subspace")) 
    {
            _ED_full_subspace_analysis=true;
    }

    if(option_exists(argv, argv+argc, "-ED_save_RAM")) 
    {
            _ED_save_RAM=true;
    }


   if(option_exists(argv, argv+argc, "-ED_Heff_opt")) 
    {
        char *N_string = option_parameter(argv, argv+argc, "-ED_Heff_opt");
        if(!N_string) 
        {
            printf("Error in reading -ED_Heff_opt\n");
            _input_error_code=222;
            return false;
        }
        else 
        {
            _ED_no_H_eff_opt=false;
            _ED_Heff_Npoints=atoi(option_parameter( argv, argv+argc,"-ED_Heff_opt"));
        }

    }

   if(option_exists(argv, argv+argc, "-ED_output_H_eff")) 
    {
        _ED_output_H_eff=true;
    }


   if(option_exists(argv, argv+argc, "-ED_check")) 
    {
        _ED_consistency_check=true;
    }

    if( !_potentials_input_or_optimization && (_flag_B_optimization || _flag_alpha_max_optimization ) )
    {
        printf("Combined optimization of potentials and hoppings is not implemented yet\n");
            _input_error_code=101;
            return false; 
    }
 
    if(flag_p_opt && flag_p_input)
    {
        printf("Both static potentials and potentials for optimizations are defined, please choose only one option\n");
            _input_error_code=102; 
            return false;
    }
    
    if(!flag_p_opt && !flag_p_input)
    {
        printf("Projection potentials are not defined, replaced by dummy potentials\n");
        sprintf(_potentials_description_file,"%s/dummy_potentials.txt",_log_output_directory);
        FILE* dummy_potentials=fopen(_potentials_description_file, "w");
        fprintf(dummy_potentials, "0\n1\n0   0   0   0   0   0   0   0.0 0.0\n");
/*
0
1
0   0   0   0   0   0   0   0.0 0.0
*/
        fclose(dummy_potentials);
        _potentials_input_or_optimization=true;
    }


////////////////////////////////
////////////////////////////////
////////////////////////////////
//observables   
    if(option_exists(argv, argv+argc,"-TB_corrI_output"))
    {
           _TB_corrI_output=true;
    }

     if(option_exists(argv, argv+argc,"-observablesTB"))
    {
           _observables_calculation=true;
    }

     if(option_exists(argv, argv+argc,"-TB_corrI"))
    {
	    char *N_string = option_parameter(argv, argv+argc, "-TB_corrI");
	    if(!N_string) 
	    {
    	    printf("Error in reading -TB_corrI parameter\n");
    	    _input_error_code=200;
	    }	
	    else 
	    {
    	    sprintf(_TB_corrI_file,"%s",option_parameter( argv, argv+argc,"-TB_corrI"));
            _TB_corrI=true;
	    }
    }
    if(option_exists(argv, argv+argc,"-observablesBeta"))
    {
    char *N_string = option_parameter(argv, argv+argc, "-observablesBeta");
    if(!N_string) 
    {
            printf("Error in reading -observablesBeta parameter\n");
            _input_error_code=201;
            return false;
    }
    else 
    {
        _inverse_temperature=atof(option_parameter( argv, argv+argc,"-observablesBeta"));
    }
    }

   if(option_exists(argv, argv+argc,"-observablesNt"))
    {
    char *N_string = option_parameter(argv, argv+argc, "-observablesNt");
    if(!N_string) 
    {
            printf("Error in reading -observablesNt parameter\n");
            _input_error_code=202;
            return false;
    }
    else 
    {
        _euclidean_time_Nt=atoi(option_parameter( argv, argv+argc,"-observablesNt"));
    }
    }


    if(option_exists(argv, argv+argc,"-observablesOmega_min"))
    {
    char *N_string = option_parameter(argv, argv+argc, "-observablesOmega_min");
    if(!N_string) 
    {
            printf("Error in reading -observablesOmega_min parameter\n");
            _input_error_code=203;
            return false;
    }
    else 
    {
        _observablesOmega_min=atof(option_parameter( argv, argv+argc,"-observablesOmega_min"));
    }
    }


    if(option_exists(argv, argv+argc,"-observablesOmega_max"))
    {
    char *N_string = option_parameter(argv, argv+argc, "-observablesOmega_max");
    if(!N_string) 
    {
            printf("Error in reading -observablesOmega_max parameter\n");
            _input_error_code=204;
            return false;
    }
    else 
    {
        _observablesOmega_max=atof(option_parameter( argv, argv+argc,"-observablesOmega_max"));
    }
    }


    if(option_exists(argv, argv+argc,"-observablesEnergy_min"))
    {
    char *N_string = option_parameter(argv, argv+argc, "-observablesEnergy_min");
    if(!N_string) 
    {
            printf("Error in reading -observablesEnergy_min parameter\n");
            _input_error_code=205;
            return false;
    }
    else 
    {
        _observablesEnergy_min=atof(option_parameter( argv, argv+argc,"-observablesEnergy_min"));
    }
    }

    if(option_exists(argv, argv+argc,"-observables_k_values"))
    {
        char *N_string = option_parameter(argv, argv+argc, "-observables_k_values");
        if(!N_string) 
        {
            printf("Error in reading -observables_k_values parameter\n");
            _input_error_code=206;
            return false;
        }   
        else 
        {
            sprintf(_observables_k_values_file,"%s",option_parameter( argv, argv+argc,"-observables_k_values"));
            _observables_k_values_selection=true;
        }
    }

//observables
////////////////////////////////
////////////////////////////////
////////////////////////////////


////////////////////////////////
////////////////////////////////
////////////////////////////////
//QMC
    if(option_exists(argv, argv+argc,"-QMC"))
    {
    char *N_string = option_parameter(argv, argv+argc, "-QMC");
    if(!N_string) 
    {
            printf("Error in reading -QMC parameter\n");
            _input_error_code=302;
            return false;
    }
    else 
    {
        _QMC_calculation=true;
        _QMC_Nbins=atoi(option_parameter( argv, argv+argc,"-QMC"));
    }
    }

    if(option_exists(argv, argv+argc,"-QMC_init_conf"))
    {
	char *N_string = option_parameter(argv, argv+argc, "-QMC_init_conf");
	if(!N_string) 
	{
		printf("Error in reading -QMC_init_conf parameter\n");
    	    _input_error_code=351;
	}
	else 
	{
            _QMC_init=QMC_initialization::initial_conf;
    	    sprintf(_QMC_init_conf_file,"%s",option_parameter( argv, argv+argc,"-QMC_init_conf"));
	}
    }


    if(option_exists(argv, argv+argc,"-QMC_init_random"))
    {
            _QMC_init=QMC_initialization::chaos;
    }
    

    if(option_exists(argv, argv+argc,"-QMC_import"))
    {
    char *N_string = option_parameter(argv, argv+argc, "-QMC_import");
    if(!N_string) 
    {
            printf("Error in reading -QMC_import parameter\n");
            _input_error_code=322;
            return false;
    }
    else 
    {
        _QMC_calculation=true;
        _QMC_import_configurations=true;
        sprintf(_QMC_import_conf_file, "%s", option_parameter( argv, argv+argc,"-QMC_import"));
        FILE* input_conf_list=fopen(_QMC_import_conf_file, "r");
        if(input_conf_list==NULL)
        {
            printf("Error in reading  list of configurations for import\n");
            _input_error_code=322;
            return false;
        }
        else
        {
            fscanf(input_conf_list, "%d",  &_QMC_Nbins);fclose(input_conf_list);
        }
    }
    }



    if(option_exists(argv, argv+argc,"-QMC_Nsweeps"))
    {
    char *N_string = option_parameter(argv, argv+argc, "-QMC_Nsweeps");
    if(!N_string) 
    {
            printf("Error in reading -QMC_Nsweeps parameter\n");
            _input_error_code=303;
            return false;
    }
    else 
    {
         _QMC_Nsweeps=atoi(option_parameter( argv, argv+argc,"-QMC_Nsweeps"));
    }
    }

    if(option_exists(argv, argv+argc,"-QMC_Nsweeps_therm"))
    {
    char *N_string = option_parameter(argv, argv+argc, "-QMC_Nsweeps_therm");
    if(!N_string) 
    {
            printf("Error in reading -QMC_Nsweeps_therm parameter\n");
            _input_error_code=304;
            return false;
    }
    else 
    {
         _QMC_therm_Nsweeps=atoi(option_parameter( argv, argv+argc,"-QMC_Nsweeps_therm"));
    }
    }
    else
    {
        _QMC_therm_Nsweeps=0;
    }



    if(option_exists(argv, argv+argc,"-QMC_schur"))
    {
	char *N_string = option_parameter(argv, argv+argc, "-QMC_schur");
	if(!N_string) 
	{
    	    printf("Error in reading -QMC_schur parameter\n");
    	    _input_error_code=305;
    	    return false;
	}
	else 
	{
	     _fixed_number_schur_iterations=atoi(option_parameter( argv, argv+argc,"-QMC_schur"));
	}
    }



    if(option_exists(argv, argv+argc,"-QMC_potentialsD"))
    {
        char *N_string = option_parameter(argv, argv+argc, "-QMC_potentialsD");
        if(!N_string) 
        {
            printf("Error in reading -QMC_potentialsD parameter\n");
            _input_error_code=313;
        }   
        else 
        {
            sprintf(_QMC_potentialsD_file,"%s",option_parameter( argv, argv+argc,"-QMC_potentialsD"));
            _QMC_potentialsD=true;
        }
    }

    if(option_exists(argv, argv+argc,"-QMC_potentialsC1"))
    {
        char *N_string = option_parameter(argv, argv+argc, "-QMC_potentialsC1");
        if(!N_string) 
        {
            printf("Error in reading -QMC_potentialsC1 parameter\n");
            _input_error_code=314;
        }   
        else 
        {
            sprintf(_QMC_potentialsC1_file,"%s",option_parameter( argv, argv+argc,"-QMC_potentialsC1"));
            _QMC_potentialsC1=true;
        }
    }

    if(option_exists(argv, argv+argc,"-QMC_potentialsC2"))
    {
        char *N_string = option_parameter(argv, argv+argc, "-QMC_potentialsC2");
        if(!N_string) 
        {
            printf("Error in reading -QMC_potentialsC2 parameter\n");
            _input_error_code=315;
        }   
        else 
        {
            sprintf(_QMC_potentialsC2_file,"%s",option_parameter( argv, argv+argc,"-QMC_potentialsC2"));
            _QMC_potentialsC2=true;
        }
    }

    if(option_exists(argv, argv+argc, "-QMC_save")) 
    {
	    _QMC_save_configurations=true;
    }

    if(option_exists(argv, argv+argc,"-QMC_tolerance_GF"))
    {
        char *N_string = option_parameter(argv, argv+argc, "-QMC_tolerance_GF");
        if(!N_string) 
        {
            printf("Error in reading -QMC_tolerance_GF parameter\n");
            _input_error_code=316;
            return false;
        }
        else 
        {
            _tolerance_GF_inconsystency=atof(option_parameter( argv, argv+argc,"-QMC_tolerance_GF"));
        }
    }


    if(option_exists(argv, argv+argc,"-QMC_corr1"))
    {
	   _QMC_corr1=true;
	    _QMC_nondiag_corr1=false;
    }

    if(option_exists(argv, argv+argc,"-QMC_corr1_nondiag"))
    {
	   _QMC_corr1=true;
	    _QMC_nondiag_corr1=true;
    }

    if(option_exists(argv, argv+argc,"-HDF5_output"))
    {
	   _HDF5_output=true;
    }

    if(option_exists(argv, argv+argc,"-QMC_corrR"))
    {
	    char *N_string = option_parameter(argv, argv+argc, "-QMC_corrR");
	    if(!N_string) 
	    {
    	    printf("Error in reading -QMC_corrR parameter\n");
    	    _input_error_code=317;
	    }	
	    else 
	    {
    	    sprintf(_QMC_corrR_file,"%s",option_parameter( argv, argv+argc,"-QMC_corrR"));
            _QMC_corrR=true;
	    }
    }

    if(option_exists(argv, argv+argc,"-QMC_corrI"))
    {
	    char *N_string = option_parameter(argv, argv+argc, "-QMC_corrI");
	    if(!N_string) 
	    {
    	    printf("Error in reading -QMC_corrI parameter\n");
    	    _input_error_code=318;
	    }	
	    else 
	    {
    	    sprintf(_QMC_corrI_file,"%s",option_parameter( argv, argv+argc,"-QMC_corrI"));
            _QMC_corrI=true;
	    }
    }
    
    if(option_exists(argv, argv+argc,"-QMC_eq_corr"))
    {
	    char *N_string = option_parameter(argv, argv+argc, "-QMC_eq_corr");
	    if(!N_string) 
	    {
    	    printf("Error in reading -QMC_eq_corr parameter\n");
    	    _input_error_code=319;
	    }	
	    else 
	    {
    	    sprintf(_QMC_eq_corr_file,"%s",option_parameter( argv, argv+argc,"-QMC_eq_corr"));
            _QMC_eq_corr=true;
	    }
    }
    
    if(option_exists(argv, argv+argc,"-QMC_p_rescale"))
    {
	char *N_string = option_parameter(argv, argv+argc, "-QMC_p_rescale");
	if(!N_string) 
	{
    	    printf("Error in reading -QMC_p_rescale parameter\n");
    	    _input_error_code=319;
    	    return false;
	}
	else 
	{
	     _global_factor_qmc_potential=atof(option_parameter( argv, argv+argc,"-QMC_p_rescale"));
	}
    }

    if(option_exists(argv, argv+argc, "-QMC_ED_obs")) 
    {
        _QMC_ED_obs=true;
    
        char *N_string = option_parameter(argv, argv+argc, "-QMC_ED_obs");
	    if(!N_string) 
	    {
    	    _QMC_ED_obs_file_input=false;
	    }
	    else 
	    {
            _QMC_ED_obs_file_input=true;
            sprintf(_QMC_ED_file, "%s",  option_parameter( argv, argv+argc,"-QMC_ED_obs"));
    	}
    }


    if(option_exists(argv, argv+argc, "-QMC_ED_obs_output"))
    {
            _QMC_ED_obs_file_output=true;
    }
    if(option_exists(argv, argv+argc, "-QMC_ED_obs_ignore_zero"))
    {
            _QMC_ED_obs_ignore_zero=true;
    }

    if(option_exists(argv, argv+argc, "-QMC_obs_histograms"))
    {
            _QMC_obs_histograms=true;
    }

    if(option_exists(argv, argv+argc, "-QMC_plus_minus"))
    {
            _QMC_plus_minus=true;
    }

    if(option_exists(argv, argv+argc,"-QMC_openmp"))
    {
    char *N_string = option_parameter(argv, argv+argc, "-QMC_openmp");
    if(!N_string) 
    {
            printf("Error in reading -QMC_openmp parameter\n");
            _input_error_code=320;
            return false;
    }
    else 
    {
        _QMC_openmp_threads=atoi(option_parameter( argv, argv+argc,"-QMC_openmp"));
        if(_QMC_openmp_threads<1)
            _QMC_openmp_threads=1;
    }
    }

    if(option_exists(argv, argv+argc,"-QMC_corr_skip_blocks"))
    {
    char *N_string = option_parameter(argv, argv+argc, "-QMC_corr_skip_blocks");
    if(!N_string) 
    {
            printf("Error in reading -QMC_corr_skip_blocks parameter\n");
            _input_error_code=321;
            return false;
    }
    else 
    {
         _QMC_corr_skip_blocks=atoi(option_parameter( argv, argv+argc,"-QMC_corr_skip_blocks"));
    }
    }

   if(option_exists(argv, argv+argc, "-QMC_no_sign"))
    {
            _QMC_no_sign=true;
    }

    if(option_exists(argv, argv+argc, "-QMC_complex"))
    {
            _QMC_complex_fields=true;

            char *N_string = option_parameter(argv, argv+argc, "-QMC_complex");
            if(!N_string) 
            {
                printf("Error in reading -QMC_complex parameter\n");
                _input_error_code=322;
                _QMC_complex_fields=false;
            }
            else 
            {
                 _QMC_complex_shiftC1=atof(option_parameter( argv, argv+argc,"-QMC_complex"));
             }
    }


    if(option_exists(argv, argv+argc, "-QMC_complexM"))
    {
            _QMC_complex_fields=true;

            char *N_string = option_parameter(argv, argv+argc, "-QMC_complexM");
            if(!N_string) 
            {
                printf("Error in reading -QMC_complexM parameter\n");
                _input_error_code=322;
                _QMC_complex_fields=false;
            }
            else 
            {
                 _QMC_complex_shiftC1=-atof(option_parameter( argv, argv+argc,"-QMC_complexM"));
             }
    }

    // if(option_exists(argv, argv+argc,"-MAX_RUNTIME"))
    // {
    // char *N_string = option_parameter(argv, argv+argc, "-MAX_RUNTIME");
    // if(!N_string) 
    // {
    //         printf("Error in reading -MAX_RUNTIME parameter\n");
    //         _input_error_code=323;
    //         return false;
    // }
    // else 
    // {
    //      _QMC_max_runtime=atof(option_parameter( argv, argv+argc,"-MAX_RUNTIME"));
    // }
    // }
    if(option_exists(argv,argv+argc,"-dry_run"))
    {       _dry_run=true;}

//QMC
////////////////////////////////
////////////////////////////////
////////////////////////////////

////////////////////////////////
////////////////////////////////
////////////////////////////////
//kinetic theory
    if(option_exists(argv, argv+argc, "-kinetic")) 
    {
        _flag_kinetic_theory=true;
    }


////////////////////////////////
////////////////////////////////
////////////////////////////////

}//_executable_QMC_projection

////////////////////////////////
////////////////////////////////
////////////////////////////////
//analytical continuation

if(_executable_an_cont)
{
  if(option_exists(argv, argv+argc,"-AC_input_corr"))
    {
	    char *N_string = option_parameter(argv, argv+argc, "-AC_input_corr");
	    if(!N_string) 
	    {
    	    printf("Error in reading -AC_input_corr parameter\n");
    	    _input_error_code=901;
    	    return false;
	    }
    	else 
	    {
	         sprintf(_an_cont_correlator_file,"%s",option_parameter( argv, argv+argc,"-AC_input_corr"));
	    }
    }
    else//mandatory only in analytical continuation
    {
    	_input_error_code=902;
	    return false;
    }


  if(option_exists(argv, argv+argc,"-AC_parameters"))
    {
	    char *N_string = option_parameter(argv, argv+argc, "-AC_parameters");
	    if(!N_string) 
	    {
    	    printf("Error in reading -AC_parameters parameter\n");
    	    _input_error_code=903;
    	        return false;
	    }
    	else 
	    {
	         sprintf(_an_cont_parameters_file,"%s",option_parameter( argv, argv+argc,"-AC_parameters"));
	    }
    }
    else//mandatory only in analytical continuation
    {
    	_input_error_code=904;
	        return false;
    }


  if(option_exists(argv, argv+argc,"-AC_subtract_corr"))
    {
	    char *N_string = option_parameter(argv, argv+argc, "-AC_subtract_corr");
	    if(!N_string) 
	    {
    	    printf("Error in reading -AC_subtract_corr parameter\n");
    	    _an_cont_flag_substraction=false;
            _input_error_code=905;
            return false;
	    }
    	else 
	    {
             _an_cont_flag_substraction=true;
	         sprintf(_an_cont_subtract_correlator_file,"%s",option_parameter( argv, argv+argc,"-AC_subtract_corr"));
	    }
    }
    else
    {
    	_an_cont_flag_substraction=false;
    }


  if(option_exists(argv, argv+argc,"-AC_checkpoint"))
    {
	    char *N_string = option_parameter(argv, argv+argc, "-AC_checkpoint");
	    if(!N_string) 
	    {
    	    printf("Error in reading  -AC_checkpoint parameter\n");
    	    _an_cont_flag_checkpoint=false;
            _input_error_code=907;
            return false;
	    }
    	else 
	    {
             _an_cont_flag_checkpoint=true;
	         sprintf(_an_cont_checkpoint_file,"%s",option_parameter( argv, argv+argc,"-AC_checkpoint"));
	    }
    }
    else
    {
    	_an_cont_flag_checkpoint=false;
    }


    if(option_exists(argv, argv+argc,"-AC_covariance"))
    {
	    char *N_string = option_parameter(argv, argv+argc, "-AC_covariance");
	    if(!N_string) 
	    {
    	    printf("Error in reading  -AC_covariance parameter\n");
    	    _an_use_full_covariance=false;
            _input_error_code=908;
            return false;
	    }
    	else 
	    {
             _an_use_full_covariance=true;
	         sprintf(_an_cont_covariance_file,"%s",option_parameter( argv, argv+argc,"-AC_covariance"));
	    }
    }
    else
    {
    	_an_use_full_covariance=false;
    }

    if(option_exists(argv, argv+argc,"-AC_openmp"))
    {
    char *N_string = option_parameter(argv, argv+argc, "-AC_openmp");
    if(!N_string) 
    {
            printf("Error in reading -AC_openmp parameter\n");
            _input_error_code=910;
            return false;
    }
    else 
    {
        _AC_openmp_threads=atoi(option_parameter( argv, argv+argc,"-AC_openmp"));
        if(_AC_openmp_threads<1)
            _AC_openmp_threads=1;
    }
    }


    if(option_exists(argv, argv+argc, "-AC_verbose")) 
    {
        _an_cont_verbose=true;
    }

}
//analytical continuation
////////////////////////////////
////////////////////////////////
////////////////////////////////



// Check for unrecognized options
std::vector<std::string> valid_options = {
"-test_geometry",
"-compute_eigenvalues",
"-compute_eigenstates",
"-wannier",
"-original_wf",
"-manual_opt",
"-no_C_data",
"-only_spectrum",
"-dispersion",
"-dispersion_b1_offset",
"-dispersion_b2_offset",
"-berry_phase",
"-berry_number",
"-berry_center_b1",
"-berry_center_b2",
"-logs",
"-geometry_input",
"-hoppings_input",
"-e_min",
"-ED_energy_limit",
"-e_max",
"-a_min",
"-a_max",
"-a_points",
"-alpha_max_opt",
"-b_opt",
"-init_step_opt",
"-dispersion_resolution",
"-potentials_input",
"-potentials_opt",
"-potentials_opt_f",
"-potentials_rescale",
"-full_table_C",
"-ED",
"-ED_numerical",
"-ED_int_up_down",
"-ED_full",
"-ED_int_zero",
"-ED_full_subspace",
"-ED_save_RAM",
"-ED_Heff_opt",
"-ED_output_H_eff",
"-ED_check",
"-observablesTB",
"-TB_corrI",
"-TB_corrI_output",
"-observablesBeta",
"-observablesNt",
"-observablesOmega_min",
"-observablesOmega_max",
"-observablesEnergy_min",
"-observables_k_values",
"-QMC",
"-QMC_import",
"-QMC_Nsweeps",
"-QMC_Nsweeps_therm",
"-QMC_init_conf",
"-QMC_init_random",
"-QMC_schur",
"-QMC_potentialsD",
"-QMC_potentialsC1",
"-QMC_potentialsC2",
"-QMC_save",
"-QMC_tolerance_GF",
"-QMC_corr1",
"-QMC_corr1_nondiag",
"-QMC_corrR",
"-QMC_corrI",
"-QMC_eq_corr",
"-QMC_p_rescale",
"-QMC_ED_obs",
"-QMC_ED_obs_output",
"-QMC_ED_obs_ignore_zero",
"-QMC_obs_histograms",
"-QMC_plus_minus",
"-QMC_p_rescale",
"-QMC_openmp",
"-QMC_corr_skip_blocks",
"-QMC_no_sign",
"-QMC_complex",
"-QMC_complexM",
"-dry_run",
// "-MAX_RUNTIME",
"-HDF5_output", 
"-kinetic",
"-AC_input_corr",
"-AC_subtract_corr",
"-AC_parameters",
"-AC_checkpoint",
"-AC_covariance",
"-AC_openmp",
"-AC_verbose"
};


for (int i = 1; i < argc; i++) {

        // Negative numbers are NOT options
    if (is_number(argv[i])) {
        continue;
    }

    if (argv[i][0] == '-') {
        // This is an option
        bool found = false;
        for (const auto& opt : valid_options) {
            if (opt == argv[i]) {
                found = true;
                break;
            }
        }
        if (!found) {
            printf("Error: Unrecognized option '%s'\n", argv[i]);
            _input_error_code = 999; // Use a specific error code for unknown options
            return 0;
        }
    }
}

return true;

} 

FILE* general_log_creation(const char* general_log_file_name)
{
    FILE* general_log=fopen_my(general_log_file_name, "w");
    if(general_log!=NULL)    
    {
	return general_log;
    }
    else
    {
	printf("Specified directory for logs does not exist\n");
	return NULL;
    }
}

int print_log_errors()
{
    if(_input_error_code==1)
    {
	printf("Unable to read the parameter for -logs option\n");
	return 0;
    }
    if(_input_error_code==2)
    {
	printf("Absent -logs option\n");
	return 0;
    }
    return 0;
}

int print_input_errors(FILE* general_log)
{
    if(general_log!=NULL)    
    {
        if(_input_error_code!=0)
            fprintf(general_log, "Some errors were detected during input:\n");
	if(_input_error_code==3)
	{
	    fprintf(general_log, "Unable to read the parameter for -geometry_input option\n");
 	   
	}
	if(_input_error_code==4)
	{
	    fprintf(general_log, "Absent -geometry_input option\n");
	    
	}

	if(_input_error_code==5)
	{
	    fprintf(general_log, "Unable to read the parameter for -hoppings_input option\n");
	   
	}
	if(_input_error_code==6)
	{
	    fprintf(general_log, "Absent -hoppings_input option\n");
	   
	}
	if(_input_error_code==7)
	{
	    fprintf(general_log, "Unable to read the parameter for -e_min option\n");
	 
	}
	if(_input_error_code==8)
	{
	    fprintf(general_log, "Unable to read the parameter for -e_max option\n");

	}
	if(_input_error_code==9)
	{
	    fprintf(general_log, "Unable to read the parameter for -a_min option\n");
	 
	}
	if(_input_error_code==10)
	{
	    fprintf(general_log, "Unable to read the parameter for -a_max option\n");
	   
	}
	if(_input_error_code==11)
	{
	    fprintf(general_log, "Unable to read the parameter for -b_opt option\n");
	   
	}
    if(_input_error_code==901 || _input_error_code==902)
    {
	    printf("No input correlator file in analytical continuation\n");
	  
    }
    if(_input_error_code==903 || _input_error_code==904)
    {
    	printf("No parameter file in analytical continuation\n");
	  
    }

    }
    else
    {
	printf("Unable to write to general_log file\n");
	return 0;
    }
    return 0;
}

void print_parameters(FILE* file_out)
{
  if(file_out==NULL)
  {
    printf("\nCODE VERSION:\n Commit: %s\n", __GIT_COMMIT_HASH);
    printf("Full Hash: %s\n", __GIT_COMMIT_HASH_FULL);
    printf("Date: %s\n", __GIT_COMMIT_DATE);
    printf("Branch: %s\n\n", __GIT_BRANCH);
    printf(" Status: %s\n", __GIT_MODIFIED);


    if(_test_geometry)
	printf("test_geometry=true\n");
    else
	printf("test_geometry=false\n");
    if(_compute_eigenvalues)
	printf("compute_eigenvalues=true\n");
    else
	printf("compute_eigenvalues=false\n");
    if(_compute_eigenstates)
	printf("compute_eigenstates=true\n");
    else
	printf("compute_eigenstates=false\n");

    if(_input_error_code!=1 && _input_error_code!=2)
	printf("directory for logs and data: %s\n", _log_output_directory);

    if(_input_error_code!=3 && _input_error_code!=4)
	printf("description of geometry: %s\n", _geometry_description_file);
    
    if(_input_error_code!=5 && _input_error_code!=6)
	printf("description of hoppings: %s\n", _hoppings_description_file);

    if(_input_error_code!=7)
	printf("energy_limit_min (for input of wavefunctions)=%.15le\n", _energy_limit_min);
    if(_input_error_code!=8)
	printf("energy_limit_max (for input of wavefunctions)=%.15le\n", _energy_limit_max);
    if(_input_error_code!=9)
	printf("alpha_limit_min (for nn-interaction)=%.15le\n", _alpha_limit_min);
    if(_input_error_code!=10)
	printf("alpha_limit_max (for nn-interactions)=%.15le\n", _alpha_limit_max);

    if(_QMC_calculation)
        printf("QMC calculation with %d OpenMP threads\n",  _QMC_openmp_threads);

  } 
  else
  {
    fprintf(file_out,"\nCODE VERSION:\nCommit: %s\n",__GIT_COMMIT_HASH);
    fprintf(file_out,"Full Hash: %s\n", __GIT_COMMIT_HASH_FULL);
    fprintf(file_out,"Date: %s\n", __GIT_COMMIT_DATE);
    fprintf(file_out,"Branch: %s\n", __GIT_BRANCH);
    fprintf(file_out, "Status: %s\n\n", __GIT_MODIFIED);

    if(_test_geometry)
	fprintf(file_out,"test_geometry=true\n");
    else
	fprintf(file_out,"test_geometry=false\n");
    if(_compute_eigenvalues)
	fprintf(file_out,"compute_eigenvalues=true\n");
    else
	fprintf(file_out,"compute_eigenvalues=false\n");
    if(_compute_eigenstates)
	fprintf(file_out,"compute_eigenstates=true\n");
    else
	fprintf(file_out,"compute_eigenstates=false\n");

    if(_input_error_code!=1 && _input_error_code!=2 )
	fprintf(file_out,"directory for logs and data: %s\n", _log_output_directory);

    if(_input_error_code!=3 && _input_error_code!=4)
	fprintf(file_out,"description of geometry: %s\n", _geometry_description_file);
    
    if(_input_error_code!=5 && _input_error_code!=6)
	fprintf(file_out,"description of hoppings: %s\n", _hoppings_description_file);
    if(_input_error_code!=7)
	fprintf(file_out, "energy_limit_min (for input of wavefunctions)=%.15le\n", _energy_limit_min);
    if(_input_error_code!=8)
	fprintf(file_out, "energy_limit_max (for input of wavefunctions)=%.15le\n", _energy_limit_max);
    if(_input_error_code!=9)
	fprintf(file_out, "alpha_limit_min (for nn-interaction)=%.15le\n", _alpha_limit_min);
    if(_input_error_code!=10)
	fprintf(file_out, "alpha_limit_max (for nn-interactions)=%.15le\n", _alpha_limit_max);

    if(_QMC_calculation)
        fprintf(file_out, "QMC calculation with %d OpenMP threads\n",  _QMC_openmp_threads);

    if(_QMC_no_sign)
        fprintf(file_out, "additional QMC data processing without sign\n");

    if(_QMC_complex_fields)
        fprintf(file_out, "QMC fields are allowed to be complex\n");

    fflush(file_out);

  }
}


FILE* fopen_my(char const* filename, char const* aim)
{
    char full_filename[1024];
    sprintf(full_filename,"%s/%s",_log_output_directory,filename);
    return fopen(full_filename,aim);
}


void full_filename_my(const char* filename, char* full_filename)
{
    sprintf(full_filename,"%s/%s",_log_output_directory,filename);
}


//initialization of the program: command line parser call, input error processing, creation of general log file
bool initialization(int argc, char ** argv, const char* general_log_file_name, FILE** general_log_file)
{
    bool input_success=parse_cmd_line(argc, argv);
    if(_input_error_code<0)
	{
            *general_log_file=NULL;
			print_log_errors();
	    	return false;
	}
	else
	{
	    	*general_log_file=general_log_creation(general_log_file_name);
	    	if(*general_log_file==NULL)
			{
				print_log_errors();
	    		return false;
			}
    }
    print_input_errors(*general_log_file);
    fflush(*general_log_file);

	if(!input_success) //critical error
    {
        fprintf(*general_log_file, "Input errors were critical, unable to proceeed\n");fflush(*general_log_file);
		return false;
    }

    return true;
}


void initialize_timer() 
{
    gettimeofday(&program_start_time, NULL);
}

void print_elapsed_time(FILE* file_out)
{
    struct timeval now;
    gettimeofday(&now, NULL);
    
    long elapsed_seconds = now.tv_sec - program_start_time.tv_sec;
    long elapsed_useconds = now.tv_usec - program_start_time.tv_usec;
    
    if (elapsed_useconds < 0) {
        elapsed_seconds--;
        elapsed_useconds += 1000000;
    }
    
    int hours = elapsed_seconds / 3600;
    int minutes = (elapsed_seconds % 3600) / 60;
    int seconds = elapsed_seconds % 60;
    int milliseconds = elapsed_useconds / 1000;
    
    fprintf(file_out, "[%02d:%02d:%02d.%03d] \n", hours, minutes, seconds, milliseconds);
}


