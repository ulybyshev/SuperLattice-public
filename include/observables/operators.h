#ifndef   __OBS_OP
#define   __OBS_OP
#include "lattice.h"
#include "input_output.h"
#include <vector> //for std::vector


struct regular_link
{
    int dir1_start;  //start - for creation (or just first operator)
    int dir2_start;
    int sublat_start;
    int spin_start;

    int dir1_end;  //end - for annihilation (or just second operator)
    int dir2_end;
    int sublat_end;
    int spin_end;

    complex c;
};

class regular_2el_operator
{
public:
    regular_2el_operator(){;} //contructor is empty since initialization is made in function reading files
    ~regular_2el_operator(){;}
    std::vector<regular_link> link_list;
    complex b_shift;
    bool is_cooper; 
    void print_operator(general_lattice* Plat, FILE* file_out);
};


struct irregular_link
{
    int index1_full; //coresponds to creation operator of just the first operator if cooper channel is used
    int index2_full;
    complex J;
};

class irregular_2el_operator
{
public:
    irregular_2el_operator(){;} //contructor is empty since initialization is made in function reading files
    ~irregular_2el_operator(){;}
    bool is_cooper;
    std::vector<irregular_link> link_list;
    void print_operator(general_lattice* Plat,FILE* file_out);
};

//initilizes data for operators in observables
//data files  and the fact of presence of observables is taken from global constants
//returns number of initilized observables
int initiate_regular_2el_operators(general_lattice* Plat, regular_2el_operator** obs_op_list, FILE* operators_file); //initilized them with NULL if no input file is provided
int initiate_irregular_2el_operators(general_lattice* Plat, irregular_2el_operator** obs_op_list, FILE* operators_file); //operators file must be read to the point where list of operators starts

//must be called in the end
void kill_regular_2el_operators(regular_2el_operator* obs_op_list);
void kill_irregular_2el_operators(irregular_2el_operator* obs_op_list);


struct operators_observables_info
{
    //info about operators
    int N_regular; 
    int N_irregular; 
    regular_2el_operator* reg_time_obs_op_list;
    irregular_2el_operator* irreg_time_obs_op_list;
    //info about correlators
    int N_corr_regular;
    int* corr_reg_op1_list;//list of first operators in correlatora <A_i1 A_i2^\dag> for regular operators (0...N_regular-1)
    int* corr_reg_op2_list;//list of second operators in correlatora <A_i1 A_i2^\dag> for regular operators
    //same for irregular operators
    int N_corr_irregular;
    int* corr_irreg_op1_list;//list of first operators in correlatora <A_i1 A_i2^\dag> for regular operators (0... N_irregular-1)
    int* corr_irreg_op2_list;//list of second operators in correlatora <A_i1 A_i2^\dag> for regular operators
};


struct eq_time_operators_observables_info
{
    //info about operators
    int N_correlators;//number of correlators
    int N_regular; //number of operators
    int* corr_reg_op1_list;//list of first operators in correlatora <O_i1 O_i2^\dag> for regular operators (0...N_regular-1)
    int* corr_reg_op2_list;//list of second operators in correlatora <O_i1 O_i2^\dag> for regular operators
     regular_2el_operator* reg_time_obs_op_list;
};

struct k_values
{
    //values of lattice momentum
    int N_k;//number of momentum points
    int * k1;//arrays for momentum values
    int* k2;
};

//general storage of k_values
extern k_values global_k_values_storage;
void initiate_k_values_storage(general_lattice* Plat);
void print_k_values_storage(FILE* f_out);
void kill_k_values_storage();
//returns index of this particular pair of momentum points, id they are in the set. Otherwise returns -10
int check_if_in_k_values(k_values* current_k_values, int k1, int k2);

//for QMC specifically
extern operators_observables_info  qmc_operators_observables;
extern eq_time_operators_observables_info  qmc_eq_time_operators_observables;
int initiate_operators_observables(operators_observables_info* collection_operators, bool flag_QMC, general_lattice* Plat);//using input files from global constants; returns 0 if there was a mistake in the input file
//flag_QMC==true - uses global constants for QMC; otherwise uses global constants for TB
void kill_operators_observables(operators_observables_info* collection_operators);
int initiate_eq_time_operators_observables(eq_time_operators_observables_info* collection_operators, bool flag_QMC, general_lattice* Plat);//using input files from global constants; returns 0 if there was a mistake in the input file
//flag_QMC==true - uses global constants for QMC; otherwise uses global constants for TB
void kill_eq_time_operators_observables(eq_time_operators_observables_info* collection_operators);



//for TB calculations
extern operators_observables_info  TB_operators_observables;
extern eq_time_operators_observables_info  TB_eq_time_operators_observables;

#endif