#ifndef   __QMC_QL
#define   __QMC_QL
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <sys/time.h>
#include <type_traits>
#include "complex.h"
#include "constants.h"
#include "input_output.h"
#include "lattice.h"
#include "QMC/dense_matrix_blas.h"
#include "QMC/matrix_algebra.h"
#include "QMC/errors.h"
#include "QMC/exp_operators.h"
#include "QMC/qmc_potentials.h"
#include <gsl/gsl_complex.h>
#include <gsl/gsl_complex_math.h>
#include <gsl/gsl_block.h>
#include <gsl/gsl_vector.h>
#include <gsl/gsl_matrix.h>
#include <gsl/gsl_permutation.h>
#include <gsl/gsl_eigen.h>
#include <gsl/gsl_sort_vector.h>
#include <gsl/gsl_blas.h>
#include <gsl/gsl_linalg.h>
#include <gsl/gsl_rng.h>

//for seeds for random number generator
#include <unistd.h>
#include <functional>
#include <string>
#include <ctime>

#ifdef   __QMC_USAGE
#include "slu_mt_zdefs.h"
#endif

//for the QMC test mode, without initializhation of pseudorandom number generator
//#define __TESTMODE 

#define __BSS_QMC
#define __BSS_QMC_HS

extern int _flag_exp_H;
extern int  _number_schur_limit;


extern double _one_third;
extern double _two_thirds;


unsigned long generate_unique_seed();


enum class field_type {
	discrete_field,
    continuous_eigenvalues,//  - 2 fermionic determiants, but different for spin up and spin down
    continuous_matrix
};


class fermionic_determinant_base 
{
public:
//legacy variables needed for the Schur solver
	int Nxy2;//spatial size
	int Nxyt2;//full size
	int Nxyt;//full size with physical number of timeslices
	int Nt;//number of timeslices in EUclidean time INCLUDING non-physical doubling due to interaction timeslices
	double beta;//inverse ttemperature;
	double delta_t;//step in EUclidean time

//storage for Schur solver
////////////////////////////
//allocated in prepare_permutations, dealocated in kill_permutations
	//for schur solver (permutations) - they are not allocated in constructor and should be killed separately!!
	pair*** P_col, ***P_row;
	int* number_permutations;
	int number_schur_iterations;

	//contains (-exp(-dt H_tb)) and inverse to that
	complex_square_dense_matrix* h_matrix_dense;//used and initialized only if flag_shur and _flag_exp_H==1; (included into prepare_permutations)
	complex_square_dense_matrix* h_inv;//inverse transfer matrix (aways dense)

	complex_vector_container<complex_vector_dense>* y_vectors_dense;
	complex_vector_container<complex_vector_dense>* yp_vectors_dense;
	complex_vector_container<complex_vector_dense>* x_vectors_dense;
	complex_vector_container<complex_vector_dense>* xp_vectors_dense;
	complex_vector_container<complex_vector_dense>* z_vectors_dense;
	complex_vector_container<complex_vector_dense>* zp_vectors_dense;
	matrix_container<complex_square_dense_matrix>*   matrixes_dense;


#ifdef   __QMC_USAGE
	SuperMatrix A_calc, L_calc, U_calc;
	int      *perm_r_calc;
	int      *perm_c_calc;
	int* Ap;
	int* Ai;
	doublecomplex* Ax;
#endif
////////////////////////////
////////////////////////////

	fermionic_determinant_base(int spatial_size_in, int physical_time_in, double beta_input)
	{
		Nxy2=spatial_size_in;
		Nt=2*physical_time_in;
		beta=beta_input;
		delta_t=beta/(double)physical_time_in;
		Nxyt2=Nxy2*Nt;
		Nxyt=Nxy2*Nt/2;
	}

	void prepare_permutations();
	void kill_permutations();

#ifdef   __QMC_USAGE
	void schur_kill_matrixes(int flag_kill_a=0);
//calculation of log of full matrix (M^{+}M)  determinant
//(works only if schur matrix LUn decomposition  is already done
	double schur_log_full_determinant(FILE* log_file=NULL);
	int schur_log_el_determinant(double* ln_det_modulus, double* det_phase, FILE* log_file=NULL);
#endif

    virtual void interaction_h_product(complex_square_dense_matrix* mult_result, int time_slice, complex_square_dense_matrix* E_H) = 0; //function to initialize Schur solver:interaction_matrix*E_H
    virtual void cv_mult_diagonal(complex_vector_dense* vector_out, int time_slice ,complex_vector_dense* vector_in)=0;//interaction matrix*vector  function
    virtual void cv_mult_diagonal_conj(complex_vector_dense* vector_out, int time_slice ,complex_vector_dense* vector_in)=0;//interaction matrix_hermitian_conjugated*vector  function
    
	virtual void matrix_mult_diag_r( complex_square_dense_matrix* mult_result, complex_square_dense_matrix*left_multiplier, int time_slice)=0; //left_multiplier*interaction_matrix
	virtual void matrix_mult_diag_l_inv( complex_square_dense_matrix* mult_result, int time_slice, complex_square_dense_matrix*right_multiplier)=0; //interaction_matrix_inverted * right_multiplier

	//functions for debugging
	virtual void debug_equal_time_GF(complex_square_dense_matrix*mult_result, int time_slice)=0;
	//time is physical time
	virtual void debug_equal_time_GF(complex_square_dense_matrix*mult_result, int exp_index, int time_slice)=0;
	//time is physical time and exponent index is for continuous matrix-couled fields only


    virtual ~fermionic_determinant_base() = default;


    //virtual function to access fields' indexes
    int get_number_exponents(field_type field_for_update);
    int get_index_field(field_type field_for_update, int index_exponent);

    virtual int get_number_discrete_exponents()=0;
    virtual int get_number_cont1_exponents()=0;
	virtual int get_number_cont2_exponents()=0;

	virtual int get_index_discrete_field(int index_exponent)=0;
	virtual int get_index_cont1_field(int index_exponent)=0;
	virtual int get_index_cont2_field(int index_exponent)=0;

	//fields for update are taken from _old and _new field in corresponding qmc_lattice array
	virtual void update_attempt (complex* R_det,field_type field_for_update, int time_index, int exponent_index, complex_square_dense_matrix* GF)=0;
 	//GF evolution is made with old fields
	virtual void GF_evolution (field_type field_for_update, int time_index, int exponent_index, complex_square_dense_matrix* GF)=0; 
    ////////////////////////////////////

 };


class qmc_lattice_base 
{
public:
	gsl_rng *mtrand;//random number generator from gnu gsl

	int Nt;//number of physical timeslices
	spin_structure flag_spin_symmetry; 
	general_lattice* Plat_general;

	qmc_lattice_base ()
	{;}
    virtual	void print_configuration(FILE* file_out, complex phase_factor=1.0) = 0;
	virtual	int import_configuration(FILE* file_in, complex* phase_factor_in) = 0; //returns 0 if error, 1 if success
	virtual void prepare_permutations()= 0;
	virtual void kill_permutations() = 0;
    virtual ~qmc_lattice_base() = default;

	virtual void init_vacuum()=0;
	virtual void init_chaos(double dispersion_cont1, double dispersion_cont2)=0;

    //virtual functions for updates of the fields
	//returns factor which should be taken into account in accept-reject
    virtual double local_proposal_field (field_type field_for_update, int time_index, int space_index)=0;
    virtual void new_field_to_old_field(field_type field_for_update, int time_index, int space_index)=0;
    /////////////////////////////////////////////

    //virtual functions to get information about fermionic determinants
    virtual int get_number_fermionic_determinants()=0;
    virtual fermionic_determinant_base* get_fermionic_det(int n_det)=0;

    complex delta_bosonic_action(field_type field_for_update, int time_index, int space_index);

 	virtual complex bosonic_action(bool flag_new=false)=0;//true if computed for new fields
    virtual complex delta_bosonic_action_d(int time_index, int space_index)=0; //action_new-action_old
	virtual complex delta_bosonic_action_c1(int time_index, int space_index)=0; //action_new-action_old
	virtual complex delta_bosonic_action_c2(int time_index, int space_index)=0; //action_new-action_old
    //new fields are taken from new_fields_arrays
    /////////////////////

};


template <typename cont_field_type1, typename cont_field_type2>
class qmc_lattice : public qmc_lattice_base
{
protected:

	FILE* log_file;

public:
	
	int number_of_det;
	fermionic_determinant_base**  determinants; //1 or 2 fermionic determinants

	int spatial_size;//spatial size of matrixes in determinant(s)-the same in bth since vacancies affect both spin states
	double delta_time;//step in Euclidean time

	

	qmc_lattice(general_lattice* Plat_in, qmc_potentials_squares* pot_d, qmc_potentials_squares* pot_c1, qmc_potentials_matrix* pot_c2, double beta_input, int Nt_input);
	~qmc_lattice();
//to store fields data
	//all coefficients are now arrays with number of elements=number of nonzero eigenvalues in potentials matrix
	int** discrete_field;//first index - time, second index - charge index (includes also RE and IM degree of freedom)
	int** discrete_field_new; // - same field after MC update
	int N_discrete_fields;
	
	cont_field_type1** cont1_field;//first index - time, second index - charge index (includes also RE and IM part)
	cont_field_type1** cont1_field_new;
	int N_cont1_fields;


	cont_field_type2** cont2_field;//first index - time, second index - matrix of potentials index (again includes RE and IM index)
	cont_field_type2** cont2_field_new;
	int N_cont2_fields;


//coefficients for discrete fields
	//VALUES OF DISCRETE FIELD ARE REARRANGED TO BE 0,1,2,3. (correspond to -2, -1, 1 2)
	double gamma_d[4]; 
	double ln_gamma_d[4]; 
	double ksi_d[4];


//for bososnic action calculation 
	complex_square_dense_matrix bosonic_action_matrix; //indexing in bosonic action matrix is the same as indexing of matrix-coupled continous fields
	complex* discrete_field_factor; //complex shift for particular discrete field - index is the same as index of the field in arrray for the fields
	//size of indexing arrays is equal to number of fields
	int* discrete_eigenvalue_index; //indexing arrays: contains index of eigenvalue for a given field
	bool* discrete_RE_or_IM;//is this field for RE or IM operator
	complex* cont1_field_factor; //complex shift for particular cont1 field
	int* cont1_eigenvalue_index;//the same indexing as for discrete fields
	bool* cont1_RE_or_IM;
	complex* cont2_field_factor; //complex shift for particular cont2 field (equal to zero for imaginary field)
	int* cont2_operator_index;//gives index of operator in potentials object which current continuous auxiliary field is coupled to 
	//in case of spin-symmetrical systems, only spin up operators are taken into account
	//(for plus field and for minus field, the opertor index is the same, since it can be also used to associate field with matrix element for bosonic action)
	int* cont2_fieldRE_index;//inverse array - gives plus field index for operator exponents in fermionic determinant; 
	int N_cont2_operators;//size of this array
	bool* cont2_RE_or_IM;//redundant array for control purposes: plus or minus field attribute


//functions dealing with bosonic par of the action (including part for the discrete field)
	complex bosonic_action(bool flag_new=false) override;//true if computed for new fields
	complex bosonic_d_action(bool flag_new=false) ;
	complex bosonic_c1_action(bool flag_new=false) ;
	complex bosonic_c2_action(bool flag_new=false) ;


	complex delta_bosonic_action_d(int time_index, int space_index, int new_field); //action_new-action_old
	complex delta_bosonic_action_c1(int time_index, int space_index, cont_field_type1 new_field); //action_new-action_old
	complex delta_bosonic_action_c2(int time_index, int space_index, cont_field_type2 new_field); //action_new-action_old


    complex delta_bosonic_action_d(int time_index, int space_index) override; //action_new-action_old
	complex delta_bosonic_action_c1(int time_index, int space_index) override; //action_new-action_old
	complex delta_bosonic_action_c2(int time_index, int space_index) override; //action_new-action_old

	complex delta_bosonic_action_d(int time_index); //action_new-action_old, new field is taken into account only in the specific time slice
	complex delta_bosonic_action_c1(int time_index); //action_new-action_old
	complex delta_bosonic_action_c2(int time_index); //action_new-action_old

	complex derivative_bosonic_action_c1(int time_index, int space_index);
	complex derivative_bosonic_action_c2(int time_index, int space_index);

	void init_vacuum() override;//vacuum initalization of all fields
	void init_chaos(double dispersion_cont1, double dispersion_cont2) override;//initialization if the lattice with random
	void print_configuration(FILE* file_out, complex phase_factor=1.0) override;
	int import_configuration(FILE* file_in, complex* phase_factor_in) override;

	double get_field_discrete( bool flag_new, int time_slice, int spatial_index);
	cont_field_type1 get_field_cont1( bool flag_new, int time_slice, int spatial_index);
	cont_field_type2 get_field_cont2( bool flag_new, int time_slice, int spatial_index);

	void field_indexing_output();//output of all indexing array for fields for control purposes

	void prepare_permutations() override;
	void kill_permutations() override;

	//overriding functions for update of the fields
	double local_proposal_field (field_type field_for_update, int time_index, int space_index) override;
	void new_field_to_old_field(field_type field_for_update, int time_index, int space_index) override;

	int get_number_fermionic_determinants() override;
    fermionic_determinant_base* get_fermionic_det(int n_det) override;
};


template <typename cont_field_type1, typename cont_field_type2>
class fermionic_determinant : public fermionic_determinant_base
{
public:
	
//to store operator data
	full_exponent<double>** discrete_exponents;  //because fields which actually appear in the exponents are double-valued ksi_d[discrete_field] coefficients
	int number_discrete_exponents;
	int* spatial_index_of_discrete_field;// index of corresponding auxiliary field for a given full exponent (number_discrete_exponents - size of array)

	full_exponent<cont_field_type1>** cont1_exponents;
	int number_cont1_exponents;
	int* spatial_index_of_cont1_field;//s index of corresponding auxiliary field for a given full exponent

	full_exponent<cont_field_type2>** cont2_exponents;
	int number_cont2_exponents;
	int* spatial_index_of_cont2_field;// index of corresponding auxiliary field for a given full exponent
	//we save indexes of fields instead of indexes of exponents, because one field can be in several exponents


	qmc_lattice<cont_field_type1, cont_field_type2>* LAT_QMC;
	bool current_det_spin;//only plays a role if LAT_QMC->flag_spin_symmetry!=single_det_no_symm

	FILE* log_file;

	fermionic_determinant(qmc_lattice<cont_field_type1, cont_field_type2>* Plat_qmc_in, qmc_potentials_squares* pot_d, qmc_potentials_squares* pot_c1,qmc_potentials_matrix* pot_c2, double beta_input, int Nt_input, bool spin);
	//spin dpesn't matter if Plat_qmc_in->flag_spin_symmetry==single_det_no_symm
	~fermionic_determinant();


	void interaction_h_product(complex_square_dense_matrix*mult_result, int time_slice, complex_square_dense_matrix* E_H) override;
	void cv_mult_diagonal(complex_vector_dense* vector_out, int time_slice ,complex_vector_dense* vector_in) override;
 	void cv_mult_diagonal_conj(complex_vector_dense* vector_out, int time_slice ,complex_vector_dense* vector_in) override;
	void matrix_mult_diag_r( complex_square_dense_matrix*mult_result, complex_square_dense_matrix*left_multiplier, int time_slice) override;
 	void matrix_mult_diag_l_inv( complex_square_dense_matrix* mult_result, int time_slice, complex_square_dense_matrix*right_multiplier) override;

	//for exp(H_tb) construction
	void fermion_operator_exp_form(gsl_matrix_complex* exp_H, gsl_matrix_complex* D);

	void setup_number_of_schur_iterations( const int Nt_in );

	//functions for debugging
	void debug_equal_time_GF(complex_square_dense_matrix*mult_result, int time_slice) override;
	void debug_equal_time_GF(complex_square_dense_matrix*mult_result, int exp_index, int time_slice) override;

    //virtual function to access fields' indexes
    int get_number_discrete_exponents() override;
 	int get_number_cont1_exponents() override;
	int get_number_cont2_exponents() override;

	int get_index_discrete_field(int index_exponent) override;
	int get_index_cont1_field(int index_exponent) override;
	int get_index_cont2_field(int index_exponent) override;

	
	void update_attempt (complex* R_det, field_type field_for_update, int time_index, int exponent_index, complex_square_dense_matrix* GF) override;
	void GF_evolution (field_type field_for_update, int time_index, int exponent_index, complex_square_dense_matrix* GF) override; 
    ////////////////////////////////////


private:
	template <typename FieldType>
	int create_exponents_squares(qmc_potentials_squares* pot_current, full_exponent<FieldType>**& current_exponents, int* number_exponents, int*& index_fields, bool flag_discrete); //if flag_discrete==true - creation of exponents for discrete field
	//otherwise, creation of exponents for continuous fields 
	template <typename FieldType>
	int create_exponents_matrix(qmc_potentials_matrix* pot_current, full_exponent<FieldType>**& current_exponents, int* number_exponents, int*& index_fields); //only deals with cont2_exponents;
	//both functions return 1 if success, 0 otherwise

};


#include "QMC/fermionic_determinant_initialization.tpp"



#endif


