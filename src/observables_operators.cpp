#include "observables/operators.h"

//for QMC
operators_observables_info  qmc_operators_observables;
eq_time_operators_observables_info  qmc_eq_time_operators_observables;

//for TB calculations
operators_observables_info  TB_operators_observables;
eq_time_operators_observables_info  TB_eq_time_operators_observables;

//
k_values global_k_values_storage;

void initiate_k_values_storage(general_lattice* Plat)
{
    if(_observables_k_values_selection)
    {//reading from file
        FILE* f_in=fopen(_observables_k_values_file, "r");
        fscanf(f_in, "%d", &( global_k_values_storage.N_k));
        int global_count=0;
        global_k_values_storage.k1=new int [global_k_values_storage.N_k];
        global_k_values_storage.k2=new int [global_k_values_storage.N_k];
        for(int count_k=0; count_k<global_k_values_storage.N_k; count_k++)
        {
            int k1_current, k2_current;
            fscanf(f_in, "%d%d", &k1_current, &k2_current);
             //check for repeated values:
             bool flag_repetition=false;
             for(int count_k_repeated=0; count_k_repeated<count_k; count_k_repeated++)
             {
                if(global_k_values_storage.k1[count_k_repeated]==k1_current &&  global_k_values_storage.k2[count_k_repeated]==k2_current)
                {
                    flag_repetition=true;
                    break;
                }
             }
             if(flag_repetition)
             {
                ;
             }
             else
             {
                global_k_values_storage.k1[global_count]=k1_current; global_k_values_storage.k2[global_count]=k2_current; 
                global_count++;
             }
        }
        fclose(f_in);
        global_k_values_storage.N_k=global_count;
    }
    else
    {//all values
        global_k_values_storage.N_k=Plat->N1*Plat->N2;
        global_k_values_storage.k1=new int [global_k_values_storage.N_k];
        global_k_values_storage.k2=new int [global_k_values_storage.N_k];
        for(int count_k=0; count_k<global_k_values_storage.N_k; count_k++)
        {
            global_k_values_storage.k2[count_k]=count_k/Plat->N1;
			global_k_values_storage.k1[count_k]=count_k%Plat->N1;
        }
    }
}

int check_if_in_k_values(k_values* current_k_values, int k1, int k2)
{
    for(int count_k=0; count_k<current_k_values->N_k; count_k++)
    {
        if(current_k_values->k1[count_k]==k1 && current_k_values->k2[count_k]==k2)
            return count_k;
    }
    return -10;
}
void kill_k_values_storage()
{
    delete[] global_k_values_storage.k1;
    delete[] global_k_values_storage.k2;
}
void print_k_values_storage(FILE* f_out)
{
    fprintf(f_out, "Momentum space points:\n");
    if(_observables_k_values_selection)
    {
        fprintf(f_out, "%d\n", global_k_values_storage.N_k);fflush(f_out);
        for(int count_k=0; count_k<global_k_values_storage.N_k; count_k++)
        {
             fprintf(f_out, "%d %d\n", (global_k_values_storage.k1[count_k]), (global_k_values_storage.k2[count_k]));
        }
    }
    else
    {
        fprintf(f_out, "All points\n");fflush(f_out);
    }
}


int initiate_regular_2el_operators(general_lattice* Plat,regular_2el_operator** obs_op_list, FILE* operators_file)
{
    if(operators_file==NULL)
    {
        *obs_op_list=NULL;
        return 0;
    }
    else
    { 
        int N_op;
        fscanf(operators_file, "%d", &N_op);
        *obs_op_list=new regular_2el_operator[N_op];
        for(int count_operator=0; count_operator<N_op; count_operator++)
        {
            fscanf(operators_file, "%d", &((*obs_op_list)[count_operator].is_cooper));
            int N_links;
            fscanf(operators_file, "%d", &(N_links));
            fscanf(operators_file, "%le%le", &((*obs_op_list)[count_operator].b_shift.re), &((*obs_op_list)[count_operator].b_shift.im));
            for(int link_count=0; link_count<N_links; link_count++)
            {
                int buffer;
                fscanf(operators_file, "%d", &buffer);
                regular_link current_link;
                fscanf(operators_file, "%d%d%d%d%d%d%d%d%le%le", &(current_link.dir1_start),  &(current_link.dir2_start),  &(current_link.sublat_start),  &(current_link.spin_start), 
                             &(current_link.dir1_end),  &(current_link.dir2_end),  &(current_link.sublat_end),  &(current_link.spin_end),  
                              &(current_link.c.re),  &(current_link.c.im) );
                (*obs_op_list)[count_operator].link_list.push_back(current_link); 
            }
        }
        return N_op;
    }
}



int initiate_irregular_2el_operators(general_lattice* Plat, irregular_2el_operator** obs_op_list, FILE* operators_file)
{
    if(operators_file==NULL)
    {
        *obs_op_list=NULL;
        return 0;
    }
    else
    {
        int N_op;
        fscanf(operators_file, "%d", &N_op);
        *obs_op_list=new irregular_2el_operator[N_op];
        for(int count_operator=0; count_operator<N_op; count_operator++)
        {
            fscanf(operators_file, "%d", &( (*obs_op_list)[count_operator].is_cooper));
            int N_reg_links;
            fscanf(operators_file, "%d", &(N_reg_links));
            for(int link_count=0; link_count<N_reg_links; link_count++)
            {
                int inside_index_start, inside_index_stop, spin_start, spin_stop, shiftDir1, shiftDir2;
		        double J_re, J_im;
		        int buffer_int;
		        fscanf(operators_file, "%d%d%d%d%d%d%d%le%le", &buffer_int, &inside_index_start, &spin_start, &shiftDir1, &shiftDir2,
				&inside_index_stop, &spin_stop, &J_re, &J_im);

                for(int dir1_cell=0;dir1_cell<Plat->N1;dir1_cell++)
		        for(int dir2_cell=0;dir2_cell<Plat->N2;dir2_cell++)
		        {
			        int index_start=Plat->index_spin_orbital(dir1_cell, dir2_cell, inside_index_start, spin_start);
			        int index_end=Plat->index_spin_orbital((dir1_cell+shiftDir1+Plat->N1)%Plat->N1, (dir2_cell+shiftDir2+Plat->N2)%Plat->N2, inside_index_stop, spin_stop);
                    int ham_index_start=Plat->array_of_spin_orbitals[index_start].index_inside_Hamiltonian;
                    int ham_index_end=Plat->array_of_spin_orbitals[index_end].index_inside_Hamiltonian;

                    if(ham_index_start==-100 || ham_index_end==-100 || Plat->array_of_spin_orbitals[index_start].vacancy || Plat->array_of_spin_orbitals[index_end].vacancy)
                        continue;

                    irregular_link current_link;
                    current_link.index1_full=index_start;
                    current_link.index2_full=index_end;
                    current_link.J=complex(J_re, J_im);
                     (*obs_op_list)[count_operator].link_list.push_back(current_link); 
	            }
            }
            fscanf(operators_file, "%d", &(N_reg_links));
            for(int link_count=0; link_count<N_reg_links; link_count++)
            {
                int inside_index_start, inside_index_stop, spin_start, spin_stop, shiftDir1, shiftDir2;
		        double J_re, J_im;
		        int buffer_int;
		        int dir1_cell, dir2_cell;
		        fscanf(operators_file, "%d%d%d%d%d%d%d%d%d%le%le", &buffer_int, &dir1_cell, &dir2_cell, &inside_index_start, &spin_start, &shiftDir1, &shiftDir2,
				&inside_index_stop, &spin_stop, &J_re, &J_im);

               
		        {
                    int index_start=Plat->index_spin_orbital(dir1_cell, dir2_cell, inside_index_start, spin_start);
			        int index_end=Plat->index_spin_orbital((dir1_cell+shiftDir1+Plat->N1)%Plat->N1, (dir2_cell+shiftDir2+Plat->N2)%Plat->N2, inside_index_stop, spin_stop);
                    int ham_index_start=Plat->array_of_spin_orbitals[index_start].index_inside_Hamiltonian;
                    int ham_index_end=Plat->array_of_spin_orbitals[index_end].index_inside_Hamiltonian;

                    if(ham_index_start==-100 || ham_index_end==-100 || Plat->array_of_spin_orbitals[index_start].vacancy || Plat->array_of_spin_orbitals[index_end].vacancy)
                        continue;

                    irregular_link current_link;
                    current_link.index1_full=index_start;
                    current_link.index2_full=index_end;
                    current_link.J=complex(J_re, J_im);
                     (*obs_op_list)[count_operator].link_list.push_back(current_link); 
	            }
            }
        }
        return N_op;
    }
}


void kill_regular_2el_operators(regular_2el_operator* obs_op_list)
{
    if(obs_op_list!=NULL)
        delete[] obs_op_list;
}
void kill_irregular_2el_operators(irregular_2el_operator* obs_op_list)
{
    if(obs_op_list!=NULL)
        delete[] obs_op_list;
}

int initiate_eq_time_operators_observables(eq_time_operators_observables_info* collection_operators, bool flag_QMC, general_lattice* Plat)
{
    FILE* qmc_obs_op_log;
    if(flag_QMC)
        qmc_obs_op_log=fopen_my("qmc_eq_time_observables_operators.txt", "w");
    else
        qmc_obs_op_log=fopen_my("TB_eq_time_observables_operators.txt", "w");
  
    if ( (_QMC_eq_corr && flag_QMC) || (_TB_eq_corr && !flag_QMC))
    {
        FILE* operators_file;

        if(flag_QMC)
            operators_file=fopen(_QMC_eq_corr_file, "r");
        else
            operators_file=fopen(_TB_eq_corr_file, "r");

        fscanf(operators_file, "%d", &(collection_operators->N_correlators));
        collection_operators->corr_reg_op1_list=new int [collection_operators->N_correlators];
        collection_operators->corr_reg_op2_list=new int [collection_operators->N_correlators];
        for(int count_corr=0; count_corr<collection_operators->N_correlators; count_corr++)
        {
            int buffer;
             fscanf(operators_file, "%d%d%d", &buffer, &(collection_operators->corr_reg_op1_list[count_corr]), &(collection_operators->corr_reg_op2_list[count_corr]));
        }
        collection_operators->N_regular = initiate_regular_2el_operators (Plat, &(collection_operators->reg_time_obs_op_list), operators_file);    
        fprintf(qmc_obs_op_log, "N_correlators=%d N_reg_op=%d\n",  collection_operators->N_correlators ,collection_operators->N_regular);fflush(qmc_obs_op_log);
         fprintf(qmc_obs_op_log, "Op_index1 Op_index2\n");
        for(int count_corr=0; count_corr<collection_operators->N_correlators; count_corr++)
        {
             fprintf(qmc_obs_op_log, "%d %d\n", collection_operators->corr_reg_op1_list, collection_operators->corr_reg_op2_list);
        }
        fflush(qmc_obs_op_log);
        for(int count_op=0; count_op< collection_operators->N_regular; count_op++)
        {
            collection_operators->reg_time_obs_op_list[count_op].print_operator(Plat, qmc_obs_op_log);
            fprintf(qmc_obs_op_log, "\n-------------\n");fflush(qmc_obs_op_log);
        }
        fclose(operators_file);
    }
    else
    {
       collection_operators->N_correlators=0;
       collection_operators->corr_reg_op1_list=NULL;
       collection_operators->corr_reg_op2_list=NULL;
       collection_operators->N_regular = initiate_regular_2el_operators (Plat, &(collection_operators->reg_time_obs_op_list), NULL);    
    }
    fclose(qmc_obs_op_log);
    return 1;
}

int initiate_operators_observables(operators_observables_info* collection_operators, bool flag_QMC, general_lattice* Plat)
{
    FILE* qmc_obs_op_log;
    if(flag_QMC)
        qmc_obs_op_log=fopen_my("qmc_observables_operators.txt", "w");
    else
        qmc_obs_op_log=fopen_my("TB_observables_operators.txt", "w");


    if ( (_QMC_corrR && flag_QMC) || (_TB_corrR && !flag_QMC))
    {
        FILE* operators_fileR;

        if(flag_QMC)
            operators_fileR=fopen(_QMC_corrR_file, "r");
        else
            operators_fileR=fopen(_TB_corrR_file, "r");


        fscanf(operators_fileR, "%d", &(collection_operators->N_corr_regular));
       collection_operators->corr_reg_op1_list=new int [collection_operators->N_corr_regular];
       collection_operators->corr_reg_op2_list=new int [collection_operators->N_corr_regular];
        for(int count_corr=0; count_corr<collection_operators->N_corr_regular; count_corr++)
        {
            int buffer;
             fscanf(operators_fileR, "%d%d%d", &buffer, &(collection_operators->corr_reg_op1_list[count_corr]), &(collection_operators->corr_reg_op2_list[count_corr]));
        }
       collection_operators->N_regular = initiate_regular_2el_operators (Plat, &collection_operators->reg_time_obs_op_list, operators_fileR);    
        for(int count_corr=0; count_corr<collection_operators->N_corr_regular; count_corr++)
        {
            if(collection_operators->corr_reg_op1_list[count_corr]>=collection_operators->N_corr_regular ||collection_operators->corr_reg_op2_list[count_corr]>=collection_operators->N_corr_regular)
            {
                 fprintf(qmc_obs_op_log, "ERROR IN REG OPERATOR INDEXING\n");fflush(qmc_obs_op_log);
                    return 0;
            }
        } 
        fprintf(qmc_obs_op_log, "N_reg_op=%d\n",collection_operators->N_regular);fflush(qmc_obs_op_log);
        for(int count_op=0; count_op<collection_operators->N_regular; count_op++)
        {
           collection_operators->reg_time_obs_op_list[count_op].print_operator(Plat, qmc_obs_op_log);
            fprintf(qmc_obs_op_log, "\n-------------\n");fflush(qmc_obs_op_log);
        }
        fclose(operators_fileR);
        fprintf(qmc_obs_op_log, "Correlator pairs:");
        for(int count_corr=0; count_corr<collection_operators->N_corr_regular; count_corr++)
        {
            fprintf(qmc_obs_op_log, "%d-%d;   ",collection_operators->corr_reg_op1_list[count_corr],collection_operators->corr_reg_op2_list[count_corr]);
        }
         fprintf(qmc_obs_op_log, "\n");fflush(qmc_obs_op_log);
    }
    else
    {
       collection_operators->N_corr_regular=0;
       collection_operators->corr_reg_op1_list=NULL;
       collection_operators->corr_reg_op2_list=NULL;
       collection_operators->N_regular = initiate_regular_2el_operators (Plat, &collection_operators->reg_time_obs_op_list, NULL);    
    }

    if ( (_QMC_corrI && flag_QMC) || (_TB_corrI && !flag_QMC))
    {
        FILE* operators_fileI;
        if(flag_QMC)
            operators_fileI=fopen(_QMC_corrI_file, "r");
        else
            operators_fileI=fopen(_TB_corrI_file, "r");

        fscanf(operators_fileI, "%d", &(collection_operators->N_corr_irregular));
       collection_operators->corr_irreg_op1_list=new int [collection_operators->N_corr_irregular];
       collection_operators->corr_irreg_op2_list=new int [collection_operators->N_corr_irregular];
        for(int count_corr=0; count_corr<collection_operators->N_corr_irregular; count_corr++)
        {
              int buffer;
             fscanf(operators_fileI, "%d%d%d", &buffer, &(collection_operators->corr_irreg_op1_list[count_corr]), &(collection_operators->corr_irreg_op2_list[count_corr]));
        }

       collection_operators->N_irregular = initiate_irregular_2el_operators (Plat, &collection_operators->irreg_time_obs_op_list,  operators_fileI);
        for(int count_corr=0; count_corr<collection_operators->N_corr_irregular; count_corr++)
        {
            if(collection_operators->corr_irreg_op1_list[count_corr]>=collection_operators->N_corr_irregular ||collection_operators->corr_irreg_op2_list[count_corr]>=collection_operators->N_corr_irregular)
            {
                 fprintf(qmc_obs_op_log, "ERROR IN IRREG OPERATOR INDEXING\n");fflush(qmc_obs_op_log);
                    return 0;
            }
        } 
        fprintf(qmc_obs_op_log, "N_irreg_op=%d\n",collection_operators->N_irregular);fflush(qmc_obs_op_log);
        for(int count_op=0; count_op<collection_operators->N_irregular; count_op++)
        {
           collection_operators->irreg_time_obs_op_list[count_op].print_operator(Plat, qmc_obs_op_log);
            fprintf(qmc_obs_op_log, "\n-------------\n");fflush(qmc_obs_op_log);
        }
        fclose(operators_fileI);
          fprintf(qmc_obs_op_log, "Correlator pairs:");
        for(int count_corr=0; count_corr<collection_operators->N_corr_irregular; count_corr++)
        {
            fprintf(qmc_obs_op_log, "%d-%d;   ",collection_operators->corr_irreg_op1_list[count_corr],collection_operators->corr_irreg_op2_list[count_corr]);
        }
         fprintf(qmc_obs_op_log, "\n");fflush(qmc_obs_op_log);
    }
    else
    {
       collection_operators->N_corr_irregular=0;
       collection_operators->corr_irreg_op1_list=NULL;
       collection_operators->corr_irreg_op2_list=NULL;
       collection_operators->N_irregular = initiate_irregular_2el_operators (Plat, &collection_operators->irreg_time_obs_op_list, NULL);    

    }
    fclose(qmc_obs_op_log);
    return 1;
}

void kill_operators_observables(operators_observables_info* collection_operators)
{
    if(collection_operators->corr_irreg_op1_list!=NULL)
        delete[] collection_operators->corr_irreg_op1_list;
    if(collection_operators->corr_irreg_op2_list!=NULL)
        delete[] collection_operators->corr_irreg_op2_list;
    if(collection_operators->corr_reg_op1_list!=NULL)
        delete[] collection_operators->corr_reg_op1_list;
    if(collection_operators->corr_reg_op2_list!=NULL)
        delete[] collection_operators->corr_reg_op2_list;

    kill_regular_2el_operators(collection_operators->reg_time_obs_op_list);
    kill_irregular_2el_operators(collection_operators->irreg_time_obs_op_list);
}


void kill_eq_time_operators_observables(eq_time_operators_observables_info* collection_operators)
{
    if(collection_operators->corr_reg_op1_list!=NULL)
        delete[] collection_operators->corr_reg_op1_list;
    if(collection_operators->corr_reg_op2_list!=NULL)
        delete[] collection_operators->corr_reg_op2_list;

    kill_regular_2el_operators(collection_operators->reg_time_obs_op_list);
}


void irregular_2el_operator::print_operator(general_lattice* Plat, FILE* file_out)
{
    fprintf(file_out, "Cooper=%d\n", is_cooper);
    for(int count_link=0; count_link<link_list.size(); count_link++)
    {
        fprintf(file_out, "%d ind_full1=%d ind_full2=%d\t J=%.15le  + I %.15le\n", count_link,
             link_list[count_link].index1_full,  link_list[count_link].index2_full,
            link_list[count_link].J.re, link_list[count_link].J.im );

        Plat->array_of_spin_orbitals[link_list[count_link].index1_full].print_spin_orbital(file_out);
       fprintf(file_out, "\n");
         Plat->array_of_spin_orbitals[link_list[count_link].index2_full].print_spin_orbital(file_out);
       fprintf(file_out, "\n");
    }
}



void regular_2el_operator::print_operator(general_lattice* Plat, FILE* file_out)
{
    fprintf(file_out, "Cooper=%d\n", is_cooper);
    fprintf(file_out, "b=%.15le  + I %.15le\n", b_shift.re, b_shift.im);
    for(int count_link=0; count_link<link_list.size(); count_link++)
    {

        fprintf(file_out, "%d\t c=%.15le + I %.15le\n", count_link,
             link_list[count_link].c.re,  link_list[count_link].c.im );
        fprintf(file_out, "dir1_st=%d  dir2_st=%d  sublat_st=%d  spin_st=%d \n",
             link_list[count_link].dir1_start, link_list[count_link].dir2_start,
             link_list[count_link].sublat_start, link_list[count_link].spin_start);

        fprintf(file_out, "dir1_end=%d  dir2_end=%d  sublat_end=%d  spin_end=%d \n",
             link_list[count_link].dir1_end, link_list[count_link].dir2_end,
             link_list[count_link].sublat_end, link_list[count_link].spin_end);
    }
}