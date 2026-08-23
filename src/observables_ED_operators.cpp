#include "exact_diagonalization/general_operator.h"
#include "observables/operators_from_ED.h"
#include "input_output.h"

operators_from_ED_info ED_operators_observables;


void Wick_term::create_zero_object( bool* success_flag)
{
        det_size=0;
        if(success_flag!=NULL)
            *success_flag=false;
        constant_factor=0.0;
        GF_indexes=new uint16_t [2*det_size];
        time_indexes=new bool [2*det_size];
}

Wick_term::Wick_term(operator_product* operator_input_smaller_time, operator_product* operator_input_larger_time,  bool* success_flag)
{
    if((operator_input_smaller_time==NULL  && operator_input_larger_time==NULL) || (operator_input_smaller_time==NULL  && operator_input_larger_time!=NULL) )
    {
       create_zero_object(success_flag);
       return;
    }
    //at least operator_input_smaller_time!=NULL
    operator_product operator_input_larger_time_local(1.0);
    if(!check_inverse_normal_order(operator_input_smaller_time)|| fabs(operator_input_smaller_time->constant_factor)<_TOLERANCE_ZERO_HOPPING)
    {
        create_zero_object(success_flag);
        return;
    }
    else
    {
        if(operator_input_larger_time==NULL)
        {//single-operator regime - equal time observable
            operator_input_larger_time=&operator_input_larger_time_local;//trivial second operator
        }
        else
        {//two-operator regime - EUclidean time correlator
            if(!check_inverse_normal_order(operator_input_larger_time) || fabs(operator_input_larger_time->constant_factor)<_TOLERANCE_ZERO_HOPPING)
            {
                create_zero_object(success_flag);
                return;
            }
        }
    }
    int number_creation_smaller=0, number_annihilation_smaller=0,
         number_creation_larger=0, number_annihilation_larger=0;

    bool buffer=check_inverse_normal_order_equal(operator_input_smaller_time, &number_creation_smaller);
    number_annihilation_smaller=operator_input_smaller_time->number_operators-1-number_creation_smaller;

    buffer=check_inverse_normal_order_equal(operator_input_larger_time, &number_creation_larger);
    number_annihilation_larger=operator_input_larger_time->number_operators-1-number_creation_larger;

    int number_creation_total=number_creation_smaller + number_creation_larger;
    int number_annihilation_total=number_annihilation_smaller + number_annihilation_larger;

    if(number_creation_total!=number_annihilation_total)
    {
        create_zero_object(success_flag);
        return;
    }
    else 
    {
        det_size=(number_creation_total);
        GF_indexes=new uint16_t [2*det_size];
        time_indexes=new bool [2*det_size];
        
        constant_factor=complex_template<float>( (operator_input_smaller_time->constant_factor* operator_input_larger_time->constant_factor).re, (operator_input_smaller_time->constant_factor* operator_input_larger_time->constant_factor).im);
        int total_sign_count=number_creation_smaller*number_annihilation_larger;
        for(int det_i=0; det_i<det_size; det_i++)
        {
            total_sign_count+=det_size-det_i-1;
            if(det_i<number_annihilation_smaller)
            {
                GF_indexes[det_i]=full_orbital_index(&(operator_input_smaller_time->list_operators[det_i+1]));
                time_indexes[det_i]=0;
            }
            else
            {
                GF_indexes[det_i]=full_orbital_index(&(operator_input_larger_time->list_operators[det_i-number_annihilation_smaller+1]));
                time_indexes[det_i]=1;
            }
            if(det_i<number_creation_smaller)
            {
                GF_indexes[det_i+det_size]=full_orbital_index(&(operator_input_smaller_time->list_operators[det_i+1+number_annihilation_smaller]));
                time_indexes[det_i+det_size]=0;
            }
            else
            {
                GF_indexes[det_i+det_size]=full_orbital_index(&(operator_input_larger_time->list_operators[det_i-number_creation_smaller+1+number_annihilation_larger]));
                time_indexes[det_i + det_size]=1;
            }
        }
        constant_factor=total_sign_count%2==0 ? constant_factor : -constant_factor;
        if(success_flag!=NULL)
            *success_flag=true;
    }

}

Wick_term& Wick_term::operator=(const  Wick_term& source)
{
    if (this == &source)  
            return *this;
    
    constant_factor=source.constant_factor;
    det_size=source.det_size;

    uint16_t* GF_indexes_new=new uint16_t [2*det_size];
    bool* time_indexes_new=new bool [2*det_size];

    for(int det_i=0; det_i<2*det_size; det_i++)
    {
        GF_indexes_new[det_i]=source.GF_indexes[det_i];
        time_indexes_new[det_i]=source.time_indexes[det_i];
    }
    delete[] GF_indexes;
    delete[] time_indexes;

    GF_indexes=GF_indexes_new;
    time_indexes=time_indexes_new;

}


Wick_term::Wick_term(const  Wick_term& source)
{

    constant_factor=source.constant_factor;
    det_size=source.det_size;

    GF_indexes=new uint16_t [2*det_size];
    time_indexes=new bool [2*det_size];

    for(int det_i=0; det_i<2*det_size; det_i++)
    {
        GF_indexes[det_i]=source.GF_indexes[det_i];
        time_indexes[det_i]=source.time_indexes[det_i];
    }

}

Wick_term::~Wick_term()
{
    delete[] GF_indexes;
    delete[] time_indexes;
}

void Wick_term::export_to_file(FILE* file_out)
{
    if(file_out!=NULL)
    {
        fprintf(file_out, "C %.15le %.15le\nS %d\n", constant_factor.re, constant_factor.im, det_size);
        for(int det_i=0; det_i<det_size; det_i++)
        {
            fprintf(file_out, "%d G %lu %lu T %d %d\n",det_i, GF_index1(det_i), GF_index2(det_i),  time_index1(det_i), time_index2(det_i));
            ED_operators_observables.Plat->array_of_spin_orbitals[GF_index1(det_i)].print_spin_orbital(file_out);
            ED_operators_observables.Plat->array_of_spin_orbitals[GF_index2(det_i)].print_spin_orbital(file_out);
        }
    }
}



void initiate_ED_operators_observables(qmc_lattice_base* LAT_QMC, FILE* file_log, qmc_potentials_squares* pot_d, qmc_potentials_squares* pot_c1, qmc_potentials_matrix* pot_c2)
{
    _number_sites=LAT_QMC->Plat_general->total_number_orbitals - LAT_QMC->Plat_general->number_vacancies;
    ED_operators_observables.Plat=LAT_QMC->Plat_general;


    FILE* ED_input_parameters=NULL;
    if(_QMC_ED_obs_file_input)
    {
        fprintf(file_log, "There is parameter file for ED observables \n");
        fflush(file_log);
         ED_input_parameters=fopen(_QMC_ED_file , "r");
    }
    user_definition_ED_operators(LAT_QMC->Plat_general,  pot_d,  pot_c1, pot_c2, ED_input_parameters);
    if(_QMC_ED_obs_file_input)
    {
        fclose(ED_input_parameters);
    }

    ED_operators_observables.N_eq_time_operators=user_defined_ED_operators.ED_eq_time_observables.size();
    ED_operators_observables.ED_eq_time_observables=new general_operator[ED_operators_observables.N_eq_time_operators];
    ED_operators_observables.ED_eq_time_observables_wick=new Wick_decomposition<Wick_term>[ED_operators_observables.N_eq_time_operators];
    ED_operators_observables.ED_operators_captions=new const char*[ED_operators_observables.N_eq_time_operators];

   
    for(int count_op=0; count_op<ED_operators_observables.N_eq_time_operators; count_op++)
    {
        ED_operators_observables.ED_eq_time_observables[count_op]=user_defined_ED_operators.ED_eq_time_observables[count_op];
         ED_operators_observables.ED_operators_captions[count_op]=user_defined_ED_operators.ED_eq_time_captions[count_op].c_str();
    }

    inverse_normal_ordering_ED_operators_observables(file_log);

    ED_operators_observables.N_correlators=user_defined_ED_operators.op_index1.size();
    if(ED_operators_observables.N_correlators>0)
        _QMC_ED_corr=true;

    ED_operators_observables.op_index1=new int [ED_operators_observables.N_correlators];
    ED_operators_observables.op_index2=new int [ED_operators_observables.N_correlators];
    
    for(int count_corr=0; count_corr<ED_operators_observables.N_correlators; count_corr++)
    {
        ED_operators_observables.op_index1[count_corr]=user_defined_ED_operators.op_index1[count_corr];
        ED_operators_observables.op_index2[count_corr]=user_defined_ED_operators.op_index2[count_corr];
    }

    ED_operators_observables.ED_correlators_wick_direct_order=new Wick_decomposition<Wick_term>[ED_operators_observables.N_correlators];
    ED_operators_observables.ED_correlators_wick_inverse_order=new Wick_decomposition<Wick_term>[ED_operators_observables.N_correlators];
    ED_operators_observables.ED_correlators_wick_zero_time=new Wick_decomposition<Wick_term>[ED_operators_observables.N_correlators];

    wick_theorem_decomposition_eq_time(file_log, LAT_QMC->flag_spin_symmetry);
    wick_theorem_decomposition_time_displaced(file_log, LAT_QMC->flag_spin_symmetry);
    
}

void kill_ED_operators_observables()
{
    delete[]  ED_operators_observables.ED_eq_time_observables;
     delete[] ED_operators_observables.ED_eq_time_observables_wick;
     delete[] ED_operators_observables.ED_operators_captions;
    delete[] ED_operators_observables.op_index1;
    delete[] ED_operators_observables.op_index2;
}

general_operator a_plus(int dir1, int dir2, int sublat, bool spin)
//creation-annihilation operators for unit cell, sublttice and spin
{
    long int index_site_in;
    int dir1_norm=(dir1%ED_operators_observables.Plat->N1+ED_operators_observables.Plat->N1)%ED_operators_observables.Plat->N1;//periodical boundary conditions 
    int dir2_norm=(dir2%ED_operators_observables.Plat->N2+ED_operators_observables.Plat->N2)%ED_operators_observables.Plat->N2;
    index_site_in=ED_operators_observables.Plat->array_of_spin_orbitals[ED_operators_observables.Plat->index_spin_orbital(dir1_norm, dir2_norm, sublat,spin)].index_inside_Hamiltonian;
    if((spin!=0 && spin!=1) || sublat<0 || sublat>=ED_operators_observables.Plat->array_of_spin_orbitals[ED_operators_observables.Plat->index_spin_orbital(dir1_norm, dir2_norm, 0,0)].number_atoms_inside_cell
                    || ED_operators_observables.Plat->array_of_spin_orbitals[ED_operators_observables.Plat->index_spin_orbital(dir1_norm, dir2_norm, sublat,spin)].vacancy )///check for vacant site
    {
        return 0.0;
    }
    if(!spin)
        index_site_in-=ED_operators_observables.Plat->total_number_orbitals - ED_operators_observables.Plat->number_vacancies;
    return  operator_create_annihilate (index_site_in, spin, true);
}

general_operator a_minus(int dir1, int dir2, int sublat, bool spin)
{
    return ~a_plus(dir1, dir2, sublat,  spin);
}


general_operator a_plus_K(int Kdir1, int Kdir2, int sublat, bool spin)
{
    complex pi_exp(0.0,-2.0*my_pi);	
    general_operator a_K;
    for(int dir1=0; dir1<ED_operators_observables.Plat->N1; dir1++)
    for(int dir2=0; dir2<ED_operators_observables.Plat->N2; dir2++)
	{
		complex exponent_factor=exp(pi_exp*( (double)Kdir1*(double)dir1/(double)(ED_operators_observables.Plat->N1) +  (double)Kdir2*(double)dir2/(double)(ED_operators_observables.Plat->N2)  ));
        a_K=a_K + exponent_factor * a_plus(dir1, dir2, sublat, spin);
    }
    return a_K/sqrt((double)(ED_operators_observables.Plat->N1*ED_operators_observables.Plat->N2));
}
general_operator a_minus_K(int Kdir1, int Kdir2, int sublat, bool spin)
{
     return ~a_plus_K(Kdir1, Kdir2, sublat,  spin);
}

unsigned long int full_orbital_index(operator_create_annihilate* p_a)
{
    unsigned long int result=ED_operators_observables.Plat->index_spin_orbital(p_a->index_site);
    if(!(p_a->spin))
        result=result+ED_operators_observables.Plat->total_number_orbitals;//we are interested in full orbital index here, where vacancies are also counted (vacancies are excluded in a_plus function and there is an additional check in getting GF elements while computing observables)
    return result;
}



void inverse_normal_ordering_ED_operators_observables(FILE* file_log)
{
    fprintf(file_log, "\n\n Inverse normal ordering of operators for observables\n");fflush(file_log);
    for(int count_operators=0; count_operators<ED_operators_observables.N_eq_time_operators; count_operators++)
    {
        fprintf(file_log, "\n ------------ Operator %d (%s) initial form (%llu terms):\n", count_operators, ED_operators_observables.ED_operators_captions[count_operators],
                ED_operators_observables.ED_eq_time_observables[count_operators].number_terms);fflush(file_log);
        
        if(_QMC_ED_obs_file_output)
            ED_operators_observables.ED_eq_time_observables[count_operators].print_operator(file_log);
        fflush(file_log);
        
        general_operator current_op1=inverse_normal_ordering( &(ED_operators_observables.ED_eq_time_observables[count_operators]));
        fprintf(file_log, "\n Operator %d  -(%s) after inverse normal ordering (%llu terms):\n", count_operators, ED_operators_observables.ED_operators_captions[count_operators],
             current_op1.number_terms);fflush(file_log);
        
        if(_QMC_ED_obs_file_output)
            current_op1.print_operator(file_log);
        fflush(file_log);
   
        ED_operators_observables.ED_eq_time_observables[count_operators]=current_op1;
    
          fprintf(file_log, "\n\n\n");
        fflush(file_log);
        
    }
}

void wick_theorem_decomposition_eq_time(FILE* file_log, spin_structure flag_spin_symmetry)
{
    fprintf(file_log, "\n\n Wick decomposition for equal time observables\n");fflush(file_log);
    for(int count_operators=0; count_operators<ED_operators_observables.N_eq_time_operators; count_operators++)
    {
        general_operator current_op=remove_non_equal_terms(&(ED_operators_observables.ED_eq_time_observables[count_operators]),
                 flag_spin_symmetry==spin_structure::single_det_no_symm ? false : true );
        fprintf(file_log, "\n Operator %d (%s) after removing terms with non-equal number of creation and annihilation operators (%llu terms):\n", count_operators, ED_operators_observables.ED_operators_captions[count_operators],
             current_op.number_terms);fflush(file_log);
        
        if(_QMC_ED_obs_file_output)
            current_op.print_operator(file_log);
        fflush(file_log);

        ED_operators_observables.ED_eq_time_observables_wick[count_operators].format(&current_op);
         fprintf(file_log, "\nOperator %d (%s) Wick decomposition (equal time) finished\n", count_operators, ED_operators_observables.ED_operators_captions[count_operators]);fflush(file_log);
    
        //export of decomposition into file
        if(_QMC_ED_obs_file_output)
        {
        char export_file_name[1024];
        sprintf(export_file_name, "qmc_ED_eq_time_observables_operators%d.txt", count_operators);
        FILE* export_file=fopen_my(export_file_name, "w");
        ED_operators_observables.ED_eq_time_observables_wick[count_operators].export_to_file(export_file);
        fclose(export_file);
        }
     }
}

void wick_theorem_decomposition_time_displaced(FILE* file_log, spin_structure flag_spin_symmetry)
{
   fprintf(file_log, "\n\n Wick decomposition for time displaced correlators\n");fflush(file_log);
    for(int count_correlators=0; count_correlators<ED_operators_observables.N_correlators; count_correlators++)
    {
        ED_operators_observables.ED_correlators_wick_direct_order[count_correlators].format(&(ED_operators_observables.ED_eq_time_observables[ED_operators_observables.op_index1[count_correlators]]),
                 &(ED_operators_observables.ED_eq_time_observables[ED_operators_observables.op_index2[count_correlators]]));
    
         fprintf(file_log, "\nCorrelator %d Wick decomposition (direct order) finished with %ld terms\n", count_correlators,ED_operators_observables.ED_correlators_wick_direct_order[count_correlators].N_terms );fflush(file_log);

         if(_QMC_ED_obs_file_output)
         {
             //export of decomposition into file
             char export_file_name[1024];
             sprintf(export_file_name, "qmc_ED_time_displaced_corr_direct%d.txt", count_correlators);
             FILE* export_file=fopen_my(export_file_name, "w");
             ED_operators_observables.ED_correlators_wick_direct_order[count_correlators].export_to_file(export_file);
             fclose(export_file);
         }
    

        if(ED_operators_observables.op_index1[count_correlators]!=ED_operators_observables.op_index2[count_correlators])
        {
            ED_operators_observables.ED_correlators_wick_inverse_order[count_correlators].format(&(ED_operators_observables.ED_eq_time_observables[ED_operators_observables.op_index2[count_correlators]]),
                 &(ED_operators_observables.ED_eq_time_observables[ED_operators_observables.op_index1[count_correlators]]));
        }
        else
        {
            ED_operators_observables.ED_correlators_wick_inverse_order[count_correlators]=ED_operators_observables.ED_correlators_wick_direct_order[count_correlators];
        }
         fprintf(file_log, "\nCorrelator %d Wick decomposition (inverse order) finished with %ld terms \n", count_correlators, ED_operators_observables.ED_correlators_wick_inverse_order[count_correlators].N_terms);fflush(file_log);

         if(_QMC_ED_obs_file_output)
         {
             //export of decomposition into file
             char export_file_name[1024];
             sprintf(export_file_name, "qmc_ED_time_displaced_corr_inverse%d.txt", count_correlators);
             FILE* export_file=fopen_my(export_file_name, "w");
             ED_operators_observables.ED_correlators_wick_inverse_order[count_correlators].export_to_file(export_file);
             fclose(export_file);
         }


         if(!_QMC_ED_obs_ignore_zero)
         {
            general_operator eq_time_product=inverse_normal_ordering_2op(&(ED_operators_observables.ED_eq_time_observables[ED_operators_observables.op_index1[count_correlators]]),
                &(ED_operators_observables.ED_eq_time_observables[ED_operators_observables.op_index2[count_correlators]]) );

            fprintf(file_log, "\nCorrelator %d zero time inverse normal ordering finished\n", count_correlators);fflush(file_log);

            fprintf(file_log, "\nCorrelator %d zero time final form (%llu terms):\n", count_correlators, eq_time_product.number_terms);fflush(file_log);
        
            if(_QMC_ED_obs_file_output)
                eq_time_product.print_operator(file_log);
            fflush(file_log);
        
            ED_operators_observables.ED_correlators_wick_zero_time[count_correlators].format(&eq_time_product);
         
            fprintf(file_log, "\nCorrelator %d Wick decomposition (zero time) finished\n", count_correlators);fflush(file_log);
         }
         else
         {
            general_operator eq_time_product(-1.0);
             ED_operators_observables.ED_correlators_wick_zero_time[count_correlators].format(&eq_time_product);
         
            fprintf(file_log, "\nCorrelator %d Wick decomposition (zero time) IGNORED\n", count_correlators);fflush(file_log);
         }
            if(_QMC_ED_obs_file_output)
            {
                 //export of decomposition into file
                char export_file_name[1024];
                sprintf(export_file_name, "qmc_ED_time_displaced_corr_zero_time%d.txt", count_correlators);
                FILE* export_file=fopen_my(export_file_name, "w");
                ED_operators_observables.ED_correlators_wick_zero_time[count_correlators].export_to_file(export_file);
                fclose(export_file);
            }


    }
}