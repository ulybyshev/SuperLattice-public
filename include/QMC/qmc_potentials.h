#ifndef   __QMC_POT
#define   __QMC_POT
#include <math.h>
#include <stdio.h>
#include <vector> //for std::vector
#include "complex.h"
#include "lattice.h"
#include "input_output.h"
#include "QMC/dense_matrix_blas.h"


extern double _tolerance_zero_potential;

enum class spin_structure {
	single_det_no_symm,//if no spin symmetry (single fermionic determinant due to presence of non-spin-diag terms);
    double_non_symm_det,//  - 2 fermionic determiants, but different for spin up and spin down
    single_det_up_det_down,//  - 1 fermionic det, and det_up=det_spin_down;
    single_det_up_det_down_conj//  - 3 if det_up=~det_down
};


void print_spin_structure(FILE* file_out=NULL, spin_structure sp_str=spin_structure::single_det_no_symm);

struct bilinear_operator
{//corresponds to the expression c*a_orb_index1^\dag*a_orb_index2 + h.c
	complex c;
	double b; //background - is not taken into account when comparing operators
	long int orbital_index1; //indexes are same as index_inside_hamiltonian (thus excluding vacancies)
	long int orbital_index2;
	long int unique_operator_index;//not taken into account while comparing operators - index in the final form of potentials matrix

	bool operator==(const bilinear_operator& other) const {
         // Check if 'c' and 'b' are equal within the tolerance
        if ((std::fabs(c.re - other.c.re) >= _TOLERANCE_ZERO_HOPPING) ||
        	  (std::fabs(c.im - other.c.im) >= _TOLERANCE_ZERO_HOPPING) || 
        	  	(std::fabs(b  - other.b) >= _TOLERANCE_ZERO_HOPPING) ){
            return false;
        }
 
        return (orbital_index1 == other.orbital_index1) && (orbital_index2 == other.orbital_index2);
   }

   //indexes are the same, but coeffecients are different
	bool operator^(const bilinear_operator& other) const {
         // Check if indexes are the same
		bool flag_difference=false;
		 if ((std::fabs(c.re - other.c.re) >= _TOLERANCE_ZERO_HOPPING) ||
        	  (std::fabs(c.im - other.c.im) >= _TOLERANCE_ZERO_HOPPING) || 
        	  	(std::fabs(b  - other.b) >= _TOLERANCE_ZERO_HOPPING) ){
            flag_difference=true;
        }
         return flag_difference && (orbital_index1 == other.orbital_index1) && (orbital_index2 == other.orbital_index2);
   }

};
//_TOLERANCE_ZERO_HOPPING is used to distinguish the operators (it is used for the c coefficient)

void print_bilinear_operator(bilinear_operator* A, FILE* file_out, general_lattice* Plat_general);

int relaxed_comparison(bilinear_operator* A, bilinear_operator* B, general_lattice* Plat_general);
//returns 1 if A.c=B.c
//returns 2 if A.c=~B.c
//returns 3 if A.c=-B.c
//returns 4 if A.c=-~B.c
//return 0 otherwise; 
//shift b is not taken into account 



class qmc_potentials_base //includes list of operators and matrix of interactions;
{
public:

	complex_square_dense_matrix potentials_matrix;
	bilinear_operator* all_operators; //indexing of bilinear operators is same as indexing in potentials_matrix, and the same as indexing in unique_oeprator_index
	general_lattice* Plat_general; //contains general indexing of orbitals
	bool flag_init;//true if initialized with format function

	bool format(FILE* file_input, general_lattice* Plat_in, FILE* log_file); //only input, no spin symmetry judgement 
	//returns true if success, falsa otherwise

	qmc_potentials_base();
	~qmc_potentials_base();

	void print_potentials(FILE* file_out); //only prints matrix of potentials
	void print_potentials_for_plot(FILE* file_out); //prints potentials in a form convienent for plotting

	virtual bool are_spins_separated()=0;//returns true if there are no spin-non-diagonal terms 
	virtual	bool are_spins_equal() = 0;

	spin_structure res_spin_str;//only initialized after format call in derived classes (if flag_init==true)
};


//also includes diagonalization of the matrix of potentials
class qmc_potentials_squares:public qmc_potentials_base
{
public:
	long int N_nonzero_potential_eigenvalues;
	double* nonzero_potential_eigenvalues;//only nonzero eigenvalues
	int* N_RE_nonzero_eigenvector_elements;//number of nonzero eigenvector elements, for each eigenvalue, separately for Re and IM values
	int* N_IM_nonzero_eigenvector_elements;
	double** RE_nonzero_eigenvector_elements;//first index - index of nonzero eigenvalue, second index - index of nonzero RE or IM element for eigenvector for given eigenvalue
	double** IM_nonzero_eigenvector_elements;
	int** true_index_RE_eigenvector_element;//index of nonzero eigenvector element in the initial eigenvector (to make connection to the operator)
	int** true_index_IM_eigenvector_element;
	bool format(FILE* file_input, general_lattice* Plat_in, FILE* log_file); 
	bool dummy_format(general_lattice* Plat_in); 
	qmc_potentials_squares();
	~qmc_potentials_squares(); 
	void print_potentials(FILE* file_out); //in addition to the base class, prints eigenvalues and eigenvectors (nonzero elements)

private:
	//block for spin symmetry
	bool are_spins_separated() override;//checks complete Q matrixes
	bool are_spins_equal() override;//returns true normally, false if some error occurred; sets res_spin_str structure in case if previous separation of spins is detected
	bool Q_matrix(bool RE_or_IM, int index_eigenvalue, complex_square_dense_matrix* Q_matrix);//construction of INCOMPLETE matrix for Q Re or Im (Re if true) for a given eigenvalue
	//returns true if repetitions are detected in Q matrix
	//indexing in Q matrix is the same as in spin-full Hamiltonian 
	//Q matrix in INCOMPLETE in a sence that factors like 0.5 and delta_t are not taken into account, so IT SHOULD NOT BE directly used for  coupling with auxiliary fields

};




//also includes diagonalization of the matrix of potentials
class qmc_potentials_matrix:public qmc_potentials_base
{
public:
	bool format(FILE* file_input, general_lattice* Plat_in, FILE* log_file); 

	qmc_potentials_matrix();
	~qmc_potentials_matrix();

	int flag_all_positive; //=1 ig all eigenvalues are positive; -1 if all negative; 0 if mixed; -10 if something went wrong
	int flag_plus_minus;//defines block-structure of the matrix in spin space, 1 if sign plus for off-diagonal blocks of potentials matrix, -1 if minus sign, 0 if no symmetry
	//no symmetry case includes also the situation when operators can not  be divided into equal number of (different) spin up and spin down operators
	//if flag_plus_minus!=0, number of fields is reduced in two times, and only upper left quarter of the matrix is used 

	bool flag_real;//true is matrix of potentials is real
	void print_potentials(FILE* file_out); //in addition to the base class output, prints matrix of potentials in rearrangenged spin up - spin-down format 
	//(if res_spin_str!=single_det_no_symm)

private:
	//block for spin symmetry
	bool flag_plus_minus_calc(); //computes flag_plus_minus and plag_positive, return value senseless
	void flag_real_calc(); //computes flag_plus_minus and plag_positive, return value senseless
	//if flag_plus_minus!=0, matrix of potentials and operators are sorted in spin up and spin down blocks

	bool are_spins_separated() override;//checks operators
	bool are_spins_equal() override;//returns true normally, false if some error occurred; sets res_spin_str structure in case if previous separation of spins is detected

	
};

#endif


