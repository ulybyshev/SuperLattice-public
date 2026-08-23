#ifndef   __OBS_ED
#define   __OBS_ED

//interface between exact diagonalization and operators used in QMC and TB calculations
#include "lattice.h"
#include "QMC/qmc_lattice.h"
#include "exact_diagonalization/general_operator.h"
#include <cstdint>


//object to keep information about a single term in Wick theorem expansion for given time-displaced correlator or equal-time observable
class Wick_term
{
private:
    //unsigned long int* GF_index1;//first index - changes from row to row
    //unsigned long int* GF_index2;//second index of GF - chenges from column to column
    //bool* time_index1;//true if smaller one, false if larger one - time associated with row index
    //bool* time_index2;//true if smaller one, false if larger one - time associated with column index

    bool* time_indexes; //true if smaller one, false if larger one - first det_size times associated with row index, second bunch associated with column index
    uint16_t* GF_indexes;//first det_size indexes - changes from row to row, second bunch. - changes from column to column
    complex_template<float> constant_factor;//coefficient in front of determinant
public: 
    int det_size;

    Wick_term(operator_product* operator_input_smaller_time=NULL,operator_product* operator_input_larger_time=NULL, bool* success_flag=NULL);//it is assumed that both operators are inversely normally ordered, otherwise flag_success is false and det_size is zero
    Wick_term(const  Wick_term& source);
    Wick_term& operator=(const  Wick_term& source);
    void create_zero_object( bool* success_flag=NULL);
    ~Wick_term();   
    void export_to_file(FILE* file_out); 
    
   
inline complex return_complex_factor() noexcept
{
   return complex(constant_factor.re, constant_factor.im);
}
inline bool time_index1(const int& row_number) noexcept
{
    return time_indexes[row_number];
}

inline bool time_index2(const int& column_number) noexcept
{
    return time_indexes[det_size+column_number];
}

inline int GF_index1(const int& row_number) noexcept
{
    return GF_indexes[row_number];
}

inline  int GF_index2(const int& column_number) noexcept
{
    return GF_indexes[det_size+column_number];
}


};

//information about full wick decomposition for 
template <typename Wick_term_type>
class Wick_decomposition
{
public:
    unsigned long long int N_terms;
    std::vector<Wick_term_type>  GF_determinants;
    Wick_decomposition()//for new operator
    {
        N_terms=0;
    }
    //actual creation of data 
    //it is assumed that operators are normally ordered, non-normally ordered terms are simply ignored
    //of the second operator is not provided - we are deling with equal time expression, if it is provided - Euclidean time correlator
    void format(general_operator* operator_input_smaller_time, general_operator* operator_input_larger_time=NULL)
    {     
        GF_determinants = std::vector<Wick_term_type>();
        if(operator_input_smaller_time==NULL)
        {
             N_terms=0;
        }
        else
        {
            N_terms=0;
            general_operator operator_input_larger_time_local(1.0);
            if(operator_input_larger_time==NULL)
            {//we heve equal time observable
                operator_input_larger_time=&operator_input_larger_time_local;
            }
            for(unsigned long long int count_terms_sm=0; count_terms_sm<operator_input_smaller_time->number_terms; count_terms_sm++)
            for(unsigned long long int count_terms_l=0; count_terms_l<operator_input_larger_time->number_terms; count_terms_l++)
            {
                bool flag_success=false;
                Wick_term_type current_determinant(&(operator_input_smaller_time->list_terms[count_terms_sm]),&(operator_input_larger_time->list_terms[count_terms_l]), &flag_success);
                if(flag_success)
                {
                    N_terms++;
                    GF_determinants.push_back(current_determinant);
                }
            }
        }
    }
    ~Wick_decomposition()
    {;}
    void export_to_file(FILE* file_out)
    {
        if(file_out!=NULL)
         {
            fprintf(file_out, "\n\n--------\nN %llu\n", N_terms);
            for(unsigned long long int count_terms=0; count_terms<N_terms; count_terms++)
            {
                fprintf(file_out, "\n\nT %llu\n", count_terms);
                GF_determinants[count_terms].export_to_file(file_out);
            }
        }
    }
    int average_det3_size() //average det_size^3 number - needed for the OpenMP parallelization
    {
        long int sum=0;
        for(unsigned long long int count_terms=0; count_terms<N_terms; count_terms++)
        {
            sum+=GF_determinants[count_terms].det_size*GF_determinants[count_terms].det_size*GF_determinants[count_terms].det_size;
        }
        return sum/N_terms;
    }
};



//structure to store general information
struct operators_from_ED_USER_DEFINITION
{
    std::vector<general_operator> ED_eq_time_observables;
    std::vector<std::string> ED_eq_time_captions;  //important - should not be destroied, because captions are not copied, and poitners are used up until the end for output of observables

    //IMPORTANT: unlike file-defined correlators, here we DO NOT assume hermitian conjugation of the second operator
    std::vector<int> op_index1;//first and second operator index 
    std::vector<int> op_index2;
};
extern operators_from_ED_USER_DEFINITION user_defined_ED_operators;
void user_definition_ED_operators(const general_lattice* Plat, const qmc_potentials_squares* pot_d,const  qmc_potentials_squares* pot_c1, const qmc_potentials_matrix* pot_c2, FILE* input_file);


//structure to store general information
struct operators_from_ED_info
{
    general_lattice* Plat;
    int N_eq_time_operators;
    general_operator* ED_eq_time_observables; 
    Wick_decomposition<Wick_term>* ED_eq_time_observables_wick;
    const char** ED_operators_captions; //captions used for the output of operators

    int N_correlators;//number of Euclidean time correlators computed from equal-time correlators defined above
    int* op_index1;//first and second operator index 
    int* op_index2;
    //IMPORTANT: unlike file-defined correlators, here we DO NOT assume hermitian conjugation of the second operator
    Wick_decomposition<Wick_term>* ED_correlators_wick_direct_order;// <op_1(t1)*op_2(t2)>, second is <op_2(t1)*op_1(t2)> 
    Wick_decomposition<Wick_term>* ED_correlators_wick_inverse_order;//t1<t2
    Wick_decomposition<Wick_term>* ED_correlators_wick_zero_time;//separate decomposition for t1=t2 
};
extern operators_from_ED_info ED_operators_observables;


//initialization and release of the memory and variables needed for the computations
void initiate_ED_operators_observables(qmc_lattice_base* LAT_QMC, FILE* file_log, qmc_potentials_squares* pot_d, qmc_potentials_squares* pot_c1, qmc_potentials_matrix* pot_c2);
void kill_ED_operators_observables();
void inverse_normal_ordering_ED_operators_observables(FILE* file_log);
void wick_theorem_decomposition_eq_time(FILE* file_log, spin_structure flag_spin_symmetry);
void wick_theorem_decomposition_time_displaced(FILE* file_log, spin_structure flag_spin_symmetry);

general_operator a_plus(int dir1, int dir2, int sublat, bool spin);//creation-annihilation operators for unit cell, sublttice and spin
general_operator a_minus(int dir1, int dir2, int sublat, bool spin);

general_operator a_plus_K(int Kdir1, int Kdir2, int sublat, bool spin);//creation-annihilation operators for point in momentum space, sublttice and spin
general_operator a_minus_K(int Kdir1, int Kdir2, int sublat, bool spin);

//and inverse transformation
unsigned long int full_orbital_index(operator_create_annihilate* p_a);

//inverse transformation from cretion-annihilation to full index of orbital (including spin)
long int full_index_orbital(operator_create_annihilate* p_a);

//for user_defined operators
inline void PUSH_OBSERVABLE_IN_STORAGE(
    const general_operator& obs,
    const std::string& cap = ""    // default value
) {
    user_defined_ED_operators.ED_eq_time_observables.push_back(obs);
    user_defined_ED_operators.ED_eq_time_captions.push_back(cap);
}


#define PUSH_CORR_INDEXES_IN_STORAGE(idx1, idx2) \
    do { \
        user_defined_ED_operators.op_index1.push_back(idx1); \
        user_defined_ED_operators.op_index2.push_back(idx2); \
    } while (0)






#endif