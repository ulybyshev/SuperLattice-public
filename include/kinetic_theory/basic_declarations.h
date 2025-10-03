//this is a header for kinetic theory code
//arithmetics: 
 /*
 1)complex numbers: complex A; - complex number with all operators overloaded: +,-, etc  and complex conjugation is ~:

 x=1+i:

 complex x;
 complex i(0,1);
 x=1+i;

 result:
 x.re=1;
 x.im=1;

 file - complex.h file.

 2) class complex_square_dense_matrix:

 matrix on top of complex numbers: access to elements: 
 complex get_element(int row, int column); set_element(int row, int column, complex What_to_place);

all in /QMC/dense_matrix_blas file. 

3) example of providing lattice data:


int dim_eigenvector(); - //just gives N

double function_energy(double b1_share, double b2_share, int band) // b1_share and b2_share are momentum in terms of reciprocal lattice vectors, should be between 0 and 1 for the 1st BZ
                                                                //band includes spin index too (e.g. we have 2 bands + 2spin components means that abnd index is 0,1,2,3)
complex function_eigenvector(double b1_share, double b2_share, int band, int index_inside_eigenvector)


4) save the changes:
-save on the disk
-"make clean" - removes technical files files
-"git status" - shows modified files
-"git add ./modified_file" - adds this modified file in the version control system
-"git commit" - creation of the new subversion of the code (new point on the branch)
- "I" - to edit, insert the description of changes; "esc" ":"  "wq" - to save the changes and exit
-"git push" - to upload to GitHub
-"git pull"  - to get changes from remote repository

function
*/


#ifndef __KIN_BASIC
#define __KIN_BASIC
#include "lattice.h"
#include "QMC/qmc_potentials.h"
#include "input_output.h"


//structure to store the information about input for the kinetic theory
struct kinetic_theory_input
{
    //info about lattice structures
    general_lattice* lattice;
    qmc_potentials_matrix* potentials;
    //temperature
    double T;

    //technical storage to speedup the calculations
    int* list_indexes_base; //result of zero_unit_cel_orbitals() function member of general_lattice class
    double** energies;//storage of energies in the points in BZ defined by the KIN_resolution_initial (first index - combined for k1, k2, second index is for band)
    complex*** wavefunction_elements;//storage for the elements of wavefunctions in the same points in BZ (first index - combined for k1, k2, second for band, third for )

};

//structure to store the information about output for the kinetic theory
struct kinetic_theory_output
{
    //TODO
    //new members should be added into this structure to store results of kinetic theory calculations
    complex result;
};


//functions according to the description above
int KIN_dim_eigenvector();
double KIN_energy(double b1_share, double b2_share, int band);
complex KIN_eigenvector(double b1_share, double b2_share, int band, int index_inside_eigenvector);
//indexing inside eigenvector:the largest index is spin.

int kinetic_theory_calculation();
//here the actual computation should be written, with output stored in the global kinetic_calculation_output variable (see above for its definition)

//possibly new functions shoudl be added here for convenience

void print_kinetic_theory_results();
    //prints all results in the file kinetic_theory_output







//technical functions and storage which run in the background
/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////
extern int KIN_resolution_initial; //initial resolution for storage of energies and wavefunctions in BZ
extern kinetic_theory_input  kinetic_calculation_input;
extern kinetic_theory_output kinetic_calculation_output;
int initiate_kinetic_theory_calculation(general_lattice* Plat, qmc_potentials_matrix* Ppot);
int finish_kinetic_theory_calculation();//deallocates all memory allocated in global variables, performs output
void KIN_full_calc(double b1_share, double b2_share, double* energy, complex** wavefunction);
struct k_parameter
{
    double k_x;
    double k_y;
    complex parameter;
};
//triangulation functions
int get_trangle(double b1_share, double b2_share, int band, int element_index, k_parameter* vertexes);
//returns 0 if parameters are out of the 1st BZ
//returns -1 if band or element index are wrong
void get_parameter(k_parameter* point, k_parameter* vertexes);
//element_index=-1....KIN_dim_eigenvector()-1; where -1 corresponds to the energy
#endif



