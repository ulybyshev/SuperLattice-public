#include  "lattice.h"

general_lattice::general_lattice(FILE* geometry_in, FILE* hoppings_in, FILE* potentials_in, FILE* general_log)
{
	fscanf(geometry_in, "%d%d", &N1, &N2);
	fscanf(geometry_in, "%le%le%le",&a1x,&a1y,&a1z);
	fscanf(geometry_in, "%le%le%le",&a2x,&a2y,&a2z);
	fscanf(geometry_in, "%le%le%le",&a3x,&a3y,&a3z);

	double cell_volume=a1x*a2y-a1y*a2x;

	b1x=2.0*my_pi*a2y/cell_volume;
	b1y=2.0*my_pi*(-a2x)/cell_volume;

	b2x=2.0*my_pi*(-a1y)/cell_volume;
	b2y=2.0*my_pi*a1x/cell_volume;


	{//lattice geometry
	    fscanf(geometry_in, "%d", &number_repeated_orbitals);
	    //temporary storage for the data for regular orbitals
	    double* sc_prod1=(double*) calloc(number_repeated_orbitals, sizeof(double));
	    double* sc_prod2=(double*) calloc(number_repeated_orbitals, sizeof(double));
	    double* sc_prod3=(double*) calloc(number_repeated_orbitals, sizeof(double));
	    
	    for(int i=0; i<number_repeated_orbitals;i++)
	    {
		int buffer_int;
		fscanf(geometry_in, "%d%le%le%le",&buffer_int,&(sc_prod1[i]),&(sc_prod2[i]),&(sc_prod3[i]));
	    }

	    fscanf(geometry_in, "%d", &number_cells_with_adatoms);
	    //temporary storage for the data for adatoms
	    double** ad_sc_prod1=(double**) calloc(number_cells_with_adatoms, sizeof(double*));
	    double** ad_sc_prod2=(double**) calloc(number_cells_with_adatoms, sizeof(double*));
	    double** ad_sc_prod3=(double**) calloc(number_cells_with_adatoms, sizeof(double*));
	    int* Dir1_cell=(int*) calloc(number_cells_with_adatoms, sizeof(int));
	    int* Dir2_cell=(int*) calloc(number_cells_with_adatoms, sizeof(int));
	    int* number_of_adatoms_in_cell=(int*) calloc(number_cells_with_adatoms, sizeof(int));

	    for(int index_cell_with_adatoms=0;index_cell_with_adatoms<number_cells_with_adatoms;index_cell_with_adatoms++)
	    {
		fscanf(geometry_in, "%d%d", &(Dir1_cell[index_cell_with_adatoms]), &(Dir2_cell[index_cell_with_adatoms]));
		fscanf(geometry_in, "%d", &(number_of_adatoms_in_cell[index_cell_with_adatoms]));
	        //temporary storage for the data for regular orbitals
		ad_sc_prod1[index_cell_with_adatoms]=(double*) calloc(number_of_adatoms_in_cell[index_cell_with_adatoms], sizeof(double));
		ad_sc_prod2[index_cell_with_adatoms]=(double*) calloc(number_of_adatoms_in_cell[index_cell_with_adatoms], sizeof(double));
		ad_sc_prod3[index_cell_with_adatoms]=(double*) calloc(number_of_adatoms_in_cell[index_cell_with_adatoms], sizeof(double));

		for(int j=0; j<number_of_adatoms_in_cell[index_cell_with_adatoms];j++)
		{
		    int buffer_int;
		    fscanf(geometry_in, "%d%le%le%le",&buffer_int,&(ad_sc_prod1[index_cell_with_adatoms][j]),&(ad_sc_prod2[index_cell_with_adatoms][j]),&(ad_sc_prod3[index_cell_with_adatoms][j]));
		}
	    }
 

	    total_number_orbitals=N1*N2*number_repeated_orbitals;
	    number_adatoms=0;

	    for(int index_cell_with_adatoms=0;index_cell_with_adatoms<number_cells_with_adatoms;index_cell_with_adatoms++)
	    {
		total_number_orbitals+=number_of_adatoms_in_cell[index_cell_with_adatoms];
	    }

	    array_of_spin_orbitals=new spin_orbital[2*total_number_orbitals];
	    int full_index_orbital=0;
	    for(int x_index=0;x_index<N1;x_index++)
	    for(int y_index=0;y_index<N2;y_index++)
	    {
		double base_cart_x=a1x*(double)x_index+ a2x*(double)y_index;
		double base_cart_y=a1y*(double)x_index+ a2y*(double)y_index;
		double base_cart_z=a1z*(double)x_index+ a2z*(double)y_index;

		//regular orbitals
		int index_inside_cell=0;
		for(index_inside_cell=0;index_inside_cell<number_repeated_orbitals;index_inside_cell++)
		{
		    array_of_spin_orbitals[full_index_orbital].Dir1=x_index;
		    array_of_spin_orbitals[full_index_orbital].Dir2=y_index;
		    array_of_spin_orbitals[full_index_orbital].index_inside_cell=index_inside_cell;
		    array_of_spin_orbitals[full_index_orbital].index_inside_lattice=full_index_orbital;
		    array_of_spin_orbitals[full_index_orbital].cart_x=base_cart_x+a1x*sc_prod1[index_inside_cell]+a2x*sc_prod2[index_inside_cell]+a3x*sc_prod3[index_inside_cell];
		    array_of_spin_orbitals[full_index_orbital].cart_y=base_cart_y+a1y*sc_prod1[index_inside_cell]+a2y*sc_prod2[index_inside_cell]+a3y*sc_prod3[index_inside_cell];
		    array_of_spin_orbitals[full_index_orbital].cart_z=base_cart_z+a1z*sc_prod1[index_inside_cell]+a2z*sc_prod2[index_inside_cell]+a3z*sc_prod3[index_inside_cell];
		    array_of_spin_orbitals[full_index_orbital].adatom_or_regular=true;
		    array_of_spin_orbitals[full_index_orbital].spin=true;
			

		    array_of_spin_orbitals[full_index_orbital+total_number_orbitals].Dir1=x_index;
		    array_of_spin_orbitals[full_index_orbital+total_number_orbitals].Dir2=y_index;
		    array_of_spin_orbitals[full_index_orbital+total_number_orbitals].index_inside_cell=index_inside_cell;
		    array_of_spin_orbitals[full_index_orbital+total_number_orbitals].index_inside_lattice=full_index_orbital+total_number_orbitals;
		    array_of_spin_orbitals[full_index_orbital+total_number_orbitals].cart_x=base_cart_x+a1x*sc_prod1[index_inside_cell]+a2x*sc_prod2[index_inside_cell]+a3x*sc_prod3[index_inside_cell];
		    array_of_spin_orbitals[full_index_orbital+total_number_orbitals].cart_y=base_cart_y+a1y*sc_prod1[index_inside_cell]+a2y*sc_prod2[index_inside_cell]+a3y*sc_prod3[index_inside_cell];
		    array_of_spin_orbitals[full_index_orbital+total_number_orbitals].cart_z=base_cart_z+a1z*sc_prod1[index_inside_cell]+a2z*sc_prod2[index_inside_cell]+a3z*sc_prod3[index_inside_cell];
		    array_of_spin_orbitals[full_index_orbital+total_number_orbitals].adatom_or_regular=true;
		    array_of_spin_orbitals[full_index_orbital+total_number_orbitals].spin=false;

			array_of_spin_orbitals[full_index_orbital].number_atoms_inside_cell=number_repeated_orbitals;
		    array_of_spin_orbitals[full_index_orbital+total_number_orbitals].number_atoms_inside_cell=number_repeated_orbitals;

			for(int index_cell_with_adatoms=0;index_cell_with_adatoms<number_cells_with_adatoms;index_cell_with_adatoms++)
			{
				if(x_index==Dir1_cell[index_cell_with_adatoms] && y_index==Dir2_cell[index_cell_with_adatoms])
		    	{
		    		array_of_spin_orbitals[full_index_orbital].number_atoms_inside_cell=number_repeated_orbitals+number_of_adatoms_in_cell[index_cell_with_adatoms];
					array_of_spin_orbitals[full_index_orbital+total_number_orbitals].number_atoms_inside_cell=number_repeated_orbitals+number_of_adatoms_in_cell[index_cell_with_adatoms];	
				}
			}

		    full_index_orbital++;
		}
		//contains adatoms or not: 
		for(int index_cell_with_adatoms=0;index_cell_with_adatoms<number_cells_with_adatoms;index_cell_with_adatoms++)
		{
		    if(x_index==Dir1_cell[index_cell_with_adatoms] && y_index==Dir2_cell[index_cell_with_adatoms])
		    {
			for(;index_inside_cell<number_repeated_orbitals+number_of_adatoms_in_cell[index_cell_with_adatoms];index_inside_cell++)
			{
			    array_of_spin_orbitals[full_index_orbital].Dir1=x_index;
			    array_of_spin_orbitals[full_index_orbital].Dir2=y_index;
			    array_of_spin_orbitals[full_index_orbital].index_inside_cell=index_inside_cell;
			    array_of_spin_orbitals[full_index_orbital].index_inside_lattice=full_index_orbital;
			    array_of_spin_orbitals[full_index_orbital].cart_x=base_cart_x+a1x*ad_sc_prod1[index_cell_with_adatoms][index_inside_cell-number_repeated_orbitals]+a2x*ad_sc_prod2[index_cell_with_adatoms][index_inside_cell-number_repeated_orbitals]+a3x*ad_sc_prod3[index_cell_with_adatoms][index_inside_cell-number_repeated_orbitals];
			    array_of_spin_orbitals[full_index_orbital].cart_y=base_cart_y+a1y*ad_sc_prod1[index_cell_with_adatoms][index_inside_cell-number_repeated_orbitals]+a2y*ad_sc_prod2[index_cell_with_adatoms][index_inside_cell-number_repeated_orbitals]+a3y*ad_sc_prod3[index_cell_with_adatoms][index_inside_cell-number_repeated_orbitals];
			    array_of_spin_orbitals[full_index_orbital].cart_z=base_cart_z+a1z*ad_sc_prod1[index_cell_with_adatoms][index_inside_cell-number_repeated_orbitals]+a2z*ad_sc_prod2[index_cell_with_adatoms][index_inside_cell-number_repeated_orbitals]+a3z*ad_sc_prod3[index_cell_with_adatoms][index_inside_cell-number_repeated_orbitals];
			    array_of_spin_orbitals[full_index_orbital].adatom_or_regular=false;
			    array_of_spin_orbitals[full_index_orbital].spin=true;
			    array_of_spin_orbitals[full_index_orbital].number_atoms_inside_cell=number_repeated_orbitals+number_of_adatoms_in_cell[index_cell_with_adatoms];

			    array_of_spin_orbitals[full_index_orbital+total_number_orbitals].Dir1=x_index;
			    array_of_spin_orbitals[full_index_orbital+total_number_orbitals].Dir2=y_index;
			    array_of_spin_orbitals[full_index_orbital+total_number_orbitals].index_inside_cell=index_inside_cell;
			    array_of_spin_orbitals[full_index_orbital+total_number_orbitals].index_inside_lattice=full_index_orbital+total_number_orbitals;
			    array_of_spin_orbitals[full_index_orbital+total_number_orbitals].cart_x=base_cart_x+a1x*ad_sc_prod1[index_cell_with_adatoms][index_inside_cell-number_repeated_orbitals]+a2x*ad_sc_prod2[index_cell_with_adatoms][index_inside_cell-number_repeated_orbitals]+a3x*ad_sc_prod3[index_cell_with_adatoms][index_inside_cell-number_repeated_orbitals];
			    array_of_spin_orbitals[full_index_orbital+total_number_orbitals].cart_y=base_cart_y+a1y*ad_sc_prod1[index_cell_with_adatoms][index_inside_cell-number_repeated_orbitals]+a2y*ad_sc_prod2[index_cell_with_adatoms][index_inside_cell-number_repeated_orbitals]+a3y*ad_sc_prod3[index_cell_with_adatoms][index_inside_cell-number_repeated_orbitals];
			    array_of_spin_orbitals[full_index_orbital+total_number_orbitals].cart_z=base_cart_z+a1z*ad_sc_prod1[index_cell_with_adatoms][index_inside_cell-number_repeated_orbitals]+a2z*ad_sc_prod2[index_cell_with_adatoms][index_inside_cell-number_repeated_orbitals]+a3z*ad_sc_prod3[index_cell_with_adatoms][index_inside_cell-number_repeated_orbitals];
			    array_of_spin_orbitals[full_index_orbital+total_number_orbitals].adatom_or_regular=false;
			    array_of_spin_orbitals[full_index_orbital+total_number_orbitals].spin=false;
			    array_of_spin_orbitals[full_index_orbital+total_number_orbitals].number_atoms_inside_cell=number_repeated_orbitals+number_of_adatoms_in_cell[index_cell_with_adatoms];
			    number_adatoms++;
			    full_index_orbital++;
			    
			}
		    }
		}
    
	    }
		index_orbitals_array_filling();
	    //reading the data on vacancies
	    fscanf(geometry_in, "%d", &number_vacancies);
	    for(int index_vacancy=0;index_vacancy<number_vacancies;index_vacancy++)
	    {
	    	int X_vacancy, Y_vacancy, I_vacancy, buffer_int;
	    	fscanf(geometry_in, "%d%d%d%d", &buffer_int , &X_vacancy, &Y_vacancy, &I_vacancy);
	    	{
	    		int full_index_vacancy=index_spin_orbital(X_vacancy, Y_vacancy, I_vacancy, true);
	    		array_of_spin_orbitals[full_index_vacancy].vacancy=true;
	    	}
	    	{
	    		int full_index_vacancy=index_spin_orbital(X_vacancy, Y_vacancy, I_vacancy, false);
	    		array_of_spin_orbitals[full_index_vacancy].vacancy=true;
	    	}
	    }

	    //fill indexes for Hamiltonian
	    int full_hamiltonian_size=rearrange_hamiltonian_indexes();
		index_orbitals_ham_array_filling(full_hamiltonian_size);


	    free(sc_prod1);
	    free(sc_prod2);
	    free(sc_prod3);
	    for(int index_cell=0;index_cell<number_cells_with_adatoms;index_cell++)
	    {
		free(ad_sc_prod1[index_cell]);
		free(ad_sc_prod2[index_cell]);
		free(ad_sc_prod3[index_cell]);
	    }
	    free(ad_sc_prod1);
	    free(ad_sc_prod2);
	    free(ad_sc_prod3);
	}

	{//lattice hoppings
		fscanf(hoppings_in, "%d", &number_repeated_hoppings);
		for(int regular_hopping_index=0; regular_hopping_index<number_repeated_hoppings;regular_hopping_index++)
		{
		    int inside_index_start, inside_index_stop, spin_start, spin_stop, shiftDir1, shiftDir2;
		    double hopping_re, hopping_im;
		    int buffer_int;
		    fscanf(hoppings_in, "%d%d%d%d%d%d%d%le%le", &buffer_int, &inside_index_start, &spin_start, &shiftDir1, &shiftDir2,
				&inside_index_stop, &spin_stop, &hopping_re, &hopping_im);
		    complex hopping_to_add(hopping_re, hopping_im);
		    for(int dir1_cell=0;dir1_cell<N1;dir1_cell++)
		    for(int dir2_cell=0;dir2_cell<N2;dir2_cell++)
		    {
			int index_source=index_spin_orbital(dir1_cell, dir2_cell, inside_index_start, spin_start);
			int index_sink=index_spin_orbital((dir1_cell+shiftDir1+N1)%N1, (dir2_cell+shiftDir2+N2)%N2, inside_index_stop, spin_stop);
			array_of_spin_orbitals[index_source].add_hopping(hopping_to_add, index_sink, true, true);
			if(index_sink!=index_source)
				array_of_spin_orbitals[index_sink].add_hopping(~hopping_to_add, index_source, false, true);
		    }
		}

		fscanf(hoppings_in, "%d", &number_special_hoppings);
		for(int special_hopping_index=0; special_hopping_index<number_special_hoppings;special_hopping_index++)
		{
		    int inside_index_start, inside_index_stop, spin_start, spin_stop, shiftDir1, shiftDir2;
		    double hopping_re, hopping_im;
		    int buffer_int;
		    int dir1_cell, dir2_cell;
		    fscanf(hoppings_in, "%d%d%d%d%d%d%d%d%d%le%le", &buffer_int, &dir1_cell, &dir2_cell, &inside_index_start, &spin_start, &shiftDir1, &shiftDir2,
				&inside_index_stop, &spin_stop, &hopping_re, &hopping_im);
		    complex hopping_to_add(hopping_re, hopping_im);
		    {
			int index_source=index_spin_orbital(dir1_cell, dir2_cell, inside_index_start, spin_start);
			int index_sink=index_spin_orbital((dir1_cell+shiftDir1+N1)%N1, (dir2_cell+shiftDir2+N2)%N2, inside_index_stop, spin_stop);
			array_of_spin_orbitals[index_source].add_hopping(hopping_to_add, index_sink, true, false);
			if(index_sink!=index_source)
			    array_of_spin_orbitals[index_sink].add_hopping(~hopping_to_add, index_source, false, false);
		    }
		}

	}
	if(_potentials_input_or_optimization)
	{//lattice potentials
		initialization_from_file<general_lattice>(potentials_in, &all_potentials_base, this);
		potentials_to_use=&all_potentials_base;
	}
	else
	{
		init_table_sites<general_lattice>(potentials_in, &density_density_potentials_optimized, this);
		density_density_potentials_optimized.update_potentials_array();
		potentials_to_use=&density_density_potentials_optimized;
	}
	Hamiltonian=gsl_matrix_complex_calloc(2*(total_number_orbitals-number_vacancies), 2*(total_number_orbitals-number_vacancies));
	wavefunctions=gsl_matrix_complex_calloc(2*(total_number_orbitals-number_vacancies), 2*(total_number_orbitals-number_vacancies));
	spectrum=gsl_vector_calloc(2*(total_number_orbitals-number_vacancies));

	berry_winding_number_structure=NULL;
}


bool general_lattice::is_spin_separated()
{
	bool result=true;
	for(int index_site=0;index_site<2*total_number_orbitals; index_site++)
    {
    	for (int index_local_hopping=0;  index_local_hopping<array_of_spin_orbitals[index_site].number_nonzero_hoppings; index_local_hopping++)
    	{
 			
			int index1=index_site;
			int index2=array_of_spin_orbitals[index_site].array_indexes_nonzero_hoppings[index_local_hopping];

			if(array_of_spin_orbitals[index2].spin!=array_of_spin_orbitals[index1].spin)
    		{
    			return false;
    		}
    	}
    }
    return result;
}

bool general_lattice::spin_symmetry_detection(bool conj_check)
{
	bool result=true;
	for(int index_site=0;index_site<2*total_number_orbitals; index_site++)
    {
    	for (int index_local_hopping=0;  index_local_hopping<array_of_spin_orbitals[index_site].number_nonzero_hoppings; index_local_hopping++)
    	{

		int index1=index_site;
		int index2=array_of_spin_orbitals[index_site].array_indexes_nonzero_hoppings[index_local_hopping];


		if(array_of_spin_orbitals[index2].spin!=array_of_spin_orbitals[index1].spin)
    	{
    		result=false;
    		break;
    	}

		int source_index, sink_index;
		complex hopping_one_spin;
		if(array_of_spin_orbitals[index_site].source_sink_hoppings[index_local_hopping])
		{
		    source_index=index1;
		    sink_index=index2;
    		    hopping_one_spin=array_of_spin_orbitals[source_index].hoppings[index_local_hopping];
		}
		else
		{
		    source_index=index2;
		    sink_index=index1;
		    hopping_one_spin=~array_of_spin_orbitals[sink_index].hoppings[index_local_hopping];
		}
		
    		int sink_index_opposite_spin=this->index_spin_orbital(array_of_spin_orbitals[sink_index].Dir1, 
		    array_of_spin_orbitals[sink_index].Dir2,
			 array_of_spin_orbitals[sink_index].index_inside_cell, 
				!array_of_spin_orbitals[sink_index].spin);

    		int source_index_opposite_spin=this->index_spin_orbital(array_of_spin_orbitals[source_index].Dir1, 
		    array_of_spin_orbitals[source_index].Dir2,
			 array_of_spin_orbitals[source_index].index_inside_cell, 
				!array_of_spin_orbitals[source_index].spin);


    		
    		bool flag_coincidence=false;
        	for (int index_check=0;  index_check<array_of_spin_orbitals[source_index_opposite_spin].number_nonzero_hoppings; index_check++)
    		{
    				if(array_of_spin_orbitals[source_index_opposite_spin].array_indexes_nonzero_hoppings[index_check]==sink_index_opposite_spin &&
    					array_of_spin_orbitals[source_index_opposite_spin].source_sink_hoppings[index_check])
    				{
    					complex hopping_opposite_spin=array_of_spin_orbitals[source_index_opposite_spin].hoppings[index_check];
    					if(fabs(hopping_opposite_spin.re-hopping_one_spin.re)<_spin_symmetry_precision)
    					{
    						if(fabs(hopping_opposite_spin.im- (conj_check? -1.0 : 1.0) * hopping_one_spin.im)<_spin_symmetry_precision)
    						{
    							flag_coincidence=true;
    							break;
    						}
      					}
    				} 
    		}
    		if(!flag_coincidence)
    		{
    			result=false;
    			break;
    		}
    	}
    	
    	if(!result)
    		break;
    }	
    return result;
}

int general_lattice::rearrange_hamiltonian_indexes()
{
	//fill indexes for Hamiltonian
	int hamiltonian_index=0;
	for(int index_site=0;index_site<2*total_number_orbitals; index_site++)
    	{
    		if( array_of_spin_orbitals[index_site].vacancy)
    			array_of_spin_orbitals[index_site].index_inside_Hamiltonian=-100;
    		else
    		{
    			array_of_spin_orbitals[index_site].index_inside_Hamiltonian=hamiltonian_index;
    			hamiltonian_index++;
    		}
	}
	return hamiltonian_index;
}


int general_lattice::index_spin_orbital(int x_coordinate, int y_coordinate, int index_inside_cell, bool spin) const
{
	return index_orbitals_array[x_coordinate][y_coordinate][index_inside_cell][spin];
}


int general_lattice::index_spin_orbital_initial(int x_coordinate, int y_coordinate, int index_inside_cell, bool spin)
{
    int index_spin_orbital_start=(x_coordinate*N2+y_coordinate)*number_repeated_orbitals+index_inside_cell+(1-spin)*total_number_orbitals;
    for(int delta_spin_orbital=0;delta_spin_orbital<=total_number_orbitals; delta_spin_orbital++)
    {
	int index_site=0;
	for(int dir=0;dir<2;dir++)
	{
	    if(dir==0)
		index_site=index_spin_orbital_start-delta_spin_orbital;
	    else
		index_site=index_spin_orbital_start+delta_spin_orbital;
		
	    if(index_site<0)
		index_site+=2*total_number_orbitals;
	    else if(index_site>=2*total_number_orbitals)
		index_site-=2*total_number_orbitals;
	    
	    if(array_of_spin_orbitals[index_site].Dir1==x_coordinate && 
		array_of_spin_orbitals[index_site].Dir2==y_coordinate &&
		    array_of_spin_orbitals[index_site].index_inside_cell==index_inside_cell &&
		    	array_of_spin_orbitals[index_site].spin==spin )
	    {
		    return array_of_spin_orbitals[index_site].index_inside_lattice;
	    } 
	}
    }
    return -100;
}



void general_lattice::index_orbitals_array_filling()
{
	index_orbitals_array=new int***[N1];
	for(int dir1=0; dir1<N1;dir1++)
	{
		index_orbitals_array[dir1]=new int**[N2];
		for(int dir2=0; dir2<N2;dir2++)
		{
			int current_number_orbitals=array_of_spin_orbitals[index_spin_orbital_initial(dir1, dir2, 0, 0)].number_atoms_inside_cell;
			index_orbitals_array[dir1][dir2]=new int*[current_number_orbitals];
			for(int orbital=0; orbital<current_number_orbitals;orbital++)
			{
				index_orbitals_array[dir1][dir2][orbital]=new int [2];
				for(int spin=0; spin<2; spin++)
				{
					index_orbitals_array[dir1][dir2][orbital][spin]=index_spin_orbital_initial(dir1, dir2, orbital, spin);
				}
			}
		}
	}
}

void general_lattice::index_orbitals_array_killing()
{
	for(int dir1=0; dir1<N1;dir1++)
	{
		for(int dir2=0; dir2<N2;dir2++)
		{
			int current_number_orbitals=array_of_spin_orbitals[index_spin_orbital(dir1, dir2, 0, 0)].number_atoms_inside_cell;
			for(int orbital=0; orbital<current_number_orbitals;orbital++)
			{
				delete[] index_orbitals_array[dir1][dir2][orbital];
			}
			delete[] index_orbitals_array[dir1][dir2];
		}
		delete[] index_orbitals_array[dir1];
	}
	delete[]  index_orbitals_array;
}


void general_lattice::index_orbitals_ham_array_filling(int hamiltonian_size)
{
	index_orbitals_ham_array=new int[hamiltonian_size];
	for(int ham_count=0; ham_count<hamiltonian_size; ham_count++)
	{
		index_orbitals_ham_array[ham_count]=index_spin_orbital_initial(ham_count);
	}
}

void general_lattice::index_orbitals_ham_array_killing()
{
	delete[] index_orbitals_ham_array;
}

int general_lattice::index_spin_orbital_initial(int hamiltonian_index) //return index of spin orbital in the fill 1D array of orbitals
{
	for(int index_site=0;index_site<2*total_number_orbitals; index_site++)
    {
    	if(array_of_spin_orbitals[index_site].index_inside_Hamiltonian==hamiltonian_index)
    		return array_of_spin_orbitals[index_site].index_inside_lattice;
    }
    return -100;
}


int general_lattice::index_spin_orbital(int hamiltonian_index)  const//return index of spin orbital in the fill 1D array of orbitals
{
	return hamiltonian_index!=-100 ? index_orbitals_ham_array[hamiltonian_index] : -100;
}


general_lattice::~general_lattice()
{
	delete[] array_of_spin_orbitals;
	if (Hamiltonian!=NULL)
	{
	    gsl_matrix_complex_free(Hamiltonian);
	}
	if (wavefunctions!=NULL)
	{
	    gsl_matrix_complex_free(wavefunctions);
	}
	if (spectrum!=NULL)
	{
	    gsl_vector_free(spectrum);
	}
	index_orbitals_array_killing();
	index_orbitals_ham_array_killing();

	if(berry_winding_number_structure!=NULL)
		delete berry_winding_number_structure;
}

void general_lattice::print_lattice_geometry(FILE* file_out)
{

	fprintf(file_out, "#number_vacancies=%d  number_adatoms=%d\n", number_vacancies, number_adatoms);
	fprintf(file_out, "#Dir1 Dir2 index_inside_cell orbitals_inside_cell lattice_index cartX cartY cartZ spin regular_or_adatom vacancy index_hamiltonian\n");

	for(int general_orbital_index=0;general_orbital_index<2*total_number_orbitals;general_orbital_index++)
	{
		if(!array_of_spin_orbitals[general_orbital_index].vacancy)
	    	array_of_spin_orbitals[general_orbital_index].print_spin_orbital(file_out);
	    fflush(file_out);
	}
}

void general_lattice::print_full_list(FILE* file_out)
{
	fprintf(file_out, "#Dir1 Dir2 index_inside_cell orbitals_inside_cell lattice_index cartX cartY cartZ spin regular_or_adatom vacancy index_hamiltonian\n");
	for(int general_orbital_index=0;general_orbital_index<2*total_number_orbitals;general_orbital_index++)
	{
		array_of_spin_orbitals[general_orbital_index].print_spin_orbital(file_out);
	    fflush(file_out);
	}
}

void general_lattice::print_potentials(FILE* file_out_potentials_all, FILE* file_out_potentials_special)
{
    fprintf(file_out_potentials_all, "#X1\t Y1\t Z1\t X2\t Y2\t Z2\t Potential\n");
    fprintf(file_out_potentials_special, "#X1\t Y1\t Z1\t X2\t Y2\t Z2\t Potential\n");
    fflush(file_out_potentials_all);
    fflush(file_out_potentials_special);


    for(int count_link=0; count_link<potentials_to_use->number_potential_links;count_link++)
    {
		double Xstart=this->array_of_spin_orbitals[potentials_to_use->potential_links_array[count_link].index1].cart_x;
		double Ystart=this->array_of_spin_orbitals[potentials_to_use->potential_links_array[count_link].index1].cart_y;
		double Zstart=this->array_of_spin_orbitals[potentials_to_use->potential_links_array[count_link].index1].cart_z;

		double Xstop=this->array_of_spin_orbitals[potentials_to_use->potential_links_array[count_link].index2].cart_x;
		double Ystop=this->array_of_spin_orbitals[potentials_to_use->potential_links_array[count_link].index2].cart_y;
		double Zstop=this->array_of_spin_orbitals[potentials_to_use->potential_links_array[count_link].index2].cart_z;

		fprintf(file_out_potentials_all, "%.15le\t%.15le\t%.15le\t%.15le\t%.15le\t%.15le\t%.15le\t%.15le\n", Xstart, Ystart,Zstart,Xstop, Ystop, Zstop, potentials_to_use->potential_links_array[count_link].potential_Q, potentials_to_use->potential_links_array[count_link].potential_S);
		fflush(file_out_potentials_all);

		if((this->array_of_spin_orbitals[potentials_to_use->potential_links_array[count_link].index1].Dir1==N1/2  && this->array_of_spin_orbitals[potentials_to_use->potential_links_array[count_link].index1].Dir2==N2/2)  || 
                (this->array_of_spin_orbitals[potentials_to_use->potential_links_array[count_link].index2].Dir1==N1/2  && this->array_of_spin_orbitals[potentials_to_use->potential_links_array[count_link].index2].Dir2==N2/2) )
		{
	  	  fprintf(file_out_potentials_special, "%.15le\t%.15le\t%.15le\t%.15le\t%.15le\t%.15le\t%.15le\t%.15le\n", Xstart, Ystart,Zstart,Xstop, Ystop, Zstop, potentials_to_use->potential_links_array[count_link].potential_Q, potentials_to_use->potential_links_array[count_link].potential_S);
	   	 fflush(file_out_potentials_special);
		}
	
    }
}


void general_lattice::print_potentials_two_fermion(FILE* file_out_potentials_all, FILE* file_out_potentials_special)
{
    fprintf(file_out_potentials_all, "#X1\t Y1\t Z1\t X2\t Y2\t Z2\t hopping re and im\n");
    fprintf(file_out_potentials_special, "#X1\t Y1\t Z1\t X2\t Y2\t Z2\t hopping re and im\n");
    fflush(file_out_potentials_all);
    fflush(file_out_potentials_special);


    for(int count_link=0; count_link<potentials_to_use->number_two_fermion_links;count_link++)
    {
		double Xstart=this->array_of_spin_orbitals[potentials_to_use->two_fermion_links_array[count_link].index1].cart_x;
		double Ystart=this->array_of_spin_orbitals[potentials_to_use->two_fermion_links_array[count_link].index1].cart_y;
		double Zstart=this->array_of_spin_orbitals[potentials_to_use->two_fermion_links_array[count_link].index1].cart_z;

		double Xstop=this->array_of_spin_orbitals[potentials_to_use->two_fermion_links_array[count_link].index2].cart_x;
		double Ystop=this->array_of_spin_orbitals[potentials_to_use->two_fermion_links_array[count_link].index2].cart_y;
		double Zstop=this->array_of_spin_orbitals[potentials_to_use->two_fermion_links_array[count_link].index2].cart_z;

		fprintf(file_out_potentials_all, "%.15le\t%.15le\t%.15le\t%.15le\t%.15le\t%.15le\t%.15le\t%.15le\n", Xstart, Ystart,Zstart,Xstop, Ystop, Zstop,
				 potentials_to_use->two_fermion_links_array[count_link].hopping.re, potentials_to_use->two_fermion_links_array[count_link].hopping.im);
		fflush(file_out_potentials_all);

		if((this->array_of_spin_orbitals[potentials_to_use->two_fermion_links_array[count_link].index1].Dir1==N1/2  && this->array_of_spin_orbitals[potentials_to_use->two_fermion_links_array[count_link].index1].Dir2==N2/2)  || 
                (this->array_of_spin_orbitals[potentials_to_use->two_fermion_links_array[count_link].index2].Dir1==N1/2  && this->array_of_spin_orbitals[potentials_to_use->two_fermion_links_array[count_link].index2].Dir2==N2/2) )
		{
	  	  fprintf(file_out_potentials_special, "%.15le\t%.15le\t%.15le\t%.15le\t%.15le\t%.15le\t%.15le\t%.15le\n", Xstart, Ystart,Zstart,Xstop, Ystop, Zstop,
	  	  			 potentials_to_use->two_fermion_links_array[count_link].hopping.re, potentials_to_use->two_fermion_links_array[count_link].hopping.im);
	   	 fflush(file_out_potentials_special);
		}
	
    }
}



void general_lattice::print_potentials_kin(FILE* file_out_potentials_all, FILE* file_out_potentials_special)
{
    fprintf(file_out_potentials_all, "#AX1\t AY1\t AZ1\t AX2\t AY2\t AZ2\t BX1\t BY1\t BZ1\t BX2\t BY2\t BZ2\t Potential\n");
    fprintf(file_out_potentials_special, "#AX1\t AY1\t AZ1\t AX2\t AY2\t AZ2\t BX1\t BY1\t BZ1\t BX2\t BY2\t BZ2\t Potential\n");
     fflush(file_out_potentials_all);
    fflush(file_out_potentials_special);


    for(int count_link=0; count_link<potentials_to_use->number_kinetic_links;count_link++)
    {
		double XstartA=this->array_of_spin_orbitals[potentials_to_use->kinetic_links_array[count_link].Aindex1].cart_x;
		double YstartA=this->array_of_spin_orbitals[potentials_to_use->kinetic_links_array[count_link].Aindex1].cart_y;
		double ZstartA=this->array_of_spin_orbitals[potentials_to_use->kinetic_links_array[count_link].Aindex1].cart_z;

		double XstopA=this->array_of_spin_orbitals[potentials_to_use->kinetic_links_array[count_link].Aindex2].cart_x;
		double YstopA=this->array_of_spin_orbitals[potentials_to_use->kinetic_links_array[count_link].Aindex2].cart_y;
		double ZstopA=this->array_of_spin_orbitals[potentials_to_use->kinetic_links_array[count_link].Aindex2].cart_z;

		double XstartB=this->array_of_spin_orbitals[potentials_to_use->kinetic_links_array[count_link].Bindex1].cart_x;
		double YstartB=this->array_of_spin_orbitals[potentials_to_use->kinetic_links_array[count_link].Bindex1].cart_y;
		double ZstartB=this->array_of_spin_orbitals[potentials_to_use->kinetic_links_array[count_link].Bindex1].cart_z;

		double XstopB=this->array_of_spin_orbitals[potentials_to_use->kinetic_links_array[count_link].Bindex2].cart_x;
		double YstopB=this->array_of_spin_orbitals[potentials_to_use->kinetic_links_array[count_link].Bindex2].cart_y;
		double ZstopB=this->array_of_spin_orbitals[potentials_to_use->kinetic_links_array[count_link].Bindex2].cart_z;


		fprintf(file_out_potentials_all, "%.15le\t%.15le\t%.15le\t%.15le\t%.15le\t%.15le\t%.15le\t%.15le\t%.15le\t%.15le\t%.15le\t%.15le\t%.15le\n", 
			XstartA, YstartA,ZstartA,XstopA, YstopA, ZstopA, XstartB, YstartB,ZstartB,XstopB, YstopB, ZstopB, potentials_to_use->kinetic_links_array[count_link].potential);
		fflush(file_out_potentials_all);

		if((this->array_of_spin_orbitals[potentials_to_use->kinetic_links_array[count_link].Aindex1].Dir1==N1/2  && this->array_of_spin_orbitals[potentials_to_use->kinetic_links_array[count_link].Aindex1].Dir2==N2/2)  || 
                (this->array_of_spin_orbitals[potentials_to_use->kinetic_links_array[count_link].Aindex2].Dir1==N1/2  && this->array_of_spin_orbitals[potentials_to_use->kinetic_links_array[count_link].Aindex2].Dir2==N2/2)  || 
             (this->array_of_spin_orbitals[potentials_to_use->kinetic_links_array[count_link].Bindex1].Dir1==N1/2  && this->array_of_spin_orbitals[potentials_to_use->kinetic_links_array[count_link].Bindex1].Dir2==N2/2)  || 
                (this->array_of_spin_orbitals[potentials_to_use->kinetic_links_array[count_link].Bindex2].Dir1==N1/2  && this->array_of_spin_orbitals[potentials_to_use->kinetic_links_array[count_link].Bindex2].Dir2==N2/2)  )
		{
		fprintf(file_out_potentials_special, "%.15le\t%.15le\t%.15le\t%.15le\t%.15le\t%.15le\t%.15le\t%.15le\t%.15le\t%.15le\t%.15le\t%.15le\t%.15le\n", 
			XstartA, YstartA,ZstartA,XstopA, YstopA, ZstopA, XstartB, YstartB,ZstartB,XstopB, YstopB, ZstopB, potentials_to_use->kinetic_links_array[count_link].potential);
		fflush(file_out_potentials_special);
		}
	
    }
}


void general_lattice::print_potentials_machine_read(FILE* file_out_potentials_all)
{
	fprintf(file_out_potentials_all, "0\n%d\n", potentials_to_use->number_potential_links );
    for(int count_link=0; count_link<potentials_to_use->number_potential_links;count_link++)
    {
		int dir1_start=this->array_of_spin_orbitals[potentials_to_use->potential_links_array[count_link].index1].Dir1;
		int dir2_start=this->array_of_spin_orbitals[potentials_to_use->potential_links_array[count_link].index1].Dir2;
		int sublat_start=this->array_of_spin_orbitals[potentials_to_use->potential_links_array[count_link].index1].index_inside_cell;

		int dir1_stop=this->array_of_spin_orbitals[potentials_to_use->potential_links_array[count_link].index2].Dir1;
		int dir2_stop=this->array_of_spin_orbitals[potentials_to_use->potential_links_array[count_link].index2].Dir2;
		int sublat_stop=this->array_of_spin_orbitals[potentials_to_use->potential_links_array[count_link].index2].index_inside_cell;

		fprintf(file_out_potentials_all, "%d\t%d %d %d\t%d %d\t%d\t%.15le\t%.15le\n", count_link,
			dir1_start, dir2_start, sublat_start, dir1_stop-dir1_start, dir2_stop-dir2_start, sublat_stop, potentials_to_use->potential_links_array[count_link].potential_Q, potentials_to_use->potential_links_array[count_link].potential_S);
		fflush(file_out_potentials_all);
	}
	fprintf(file_out_potentials_all, "0\n%d\n", potentials_to_use->number_kinetic_links );
  	for(int count_link=0; count_link<potentials_to_use->number_kinetic_links;count_link++)
    {
		int Adir1_start=this->array_of_spin_orbitals[potentials_to_use->kinetic_links_array[count_link].Aindex1].Dir1;
		int Adir2_start=this->array_of_spin_orbitals[potentials_to_use->kinetic_links_array[count_link].Aindex1].Dir2;
		int Asublat_start=this->array_of_spin_orbitals[potentials_to_use->kinetic_links_array[count_link].Aindex1].index_inside_cell;

		int Adir1_stop=this->array_of_spin_orbitals[potentials_to_use->kinetic_links_array[count_link].Aindex2].Dir1;
		int Adir2_stop=this->array_of_spin_orbitals[potentials_to_use->kinetic_links_array[count_link].Aindex2].Dir2;
		int Asublat_stop=this->array_of_spin_orbitals[potentials_to_use->kinetic_links_array[count_link].Aindex2].index_inside_cell;

		int Bdir1_start=this->array_of_spin_orbitals[potentials_to_use->kinetic_links_array[count_link].Bindex1].Dir1;
		int Bdir2_start=this->array_of_spin_orbitals[potentials_to_use->kinetic_links_array[count_link].Bindex1].Dir2;
		int Bsublat_start=this->array_of_spin_orbitals[potentials_to_use->kinetic_links_array[count_link].Bindex1].index_inside_cell;

		int Bdir1_stop=this->array_of_spin_orbitals[potentials_to_use->kinetic_links_array[count_link].Bindex2].Dir1;
		int Bdir2_stop=this->array_of_spin_orbitals[potentials_to_use->kinetic_links_array[count_link].Bindex2].Dir2;
		int Bsublat_stop=this->array_of_spin_orbitals[potentials_to_use->kinetic_links_array[count_link].Bindex2].index_inside_cell;


		fprintf(file_out_potentials_all, "%d\t%d %d %d\t%d %d\t%d\t%d %d %d\t%d %d\t%d\t%.15le\n", count_link,
			Adir1_start, Adir2_start, Asublat_start, Adir1_stop-Adir1_start, Adir2_stop-Adir2_start, Asublat_stop,
			Bdir1_start, Bdir2_start, Bsublat_start, Bdir1_stop-Bdir1_start, Bdir2_stop-Bdir2_start, Bsublat_stop,
			 potentials_to_use->kinetic_links_array[count_link].potential);
		fflush(file_out_potentials_all);
	}
}



void general_lattice::find_closest_copy(double *fin_x, double* fin_y, double* fin_z, long int index_start, long int index_end) const
{
    *fin_x=array_of_spin_orbitals[index_end].cart_x;
    *fin_y=array_of_spin_orbitals[index_end].cart_y;
    *fin_z=array_of_spin_orbitals[index_end].cart_z;

		    //if(fabs(*fin_x-array_of_spin_orbitals[index_start].cart_x)>(double)N1/2.0*a1x + (double)N2/2.0*a2x
			//|| fabs(*fin_y-array_of_spin_orbitals[index_start].cart_y)>(double)N1/2.0*a1y + (double)N2/2.0*a2y)
			{//we check all possible shifts minimizing the hopping distance
			    double hopping_distances[3][3];
			    double minimal_hopping=0.0;
			    int minimal_hopping_index=0;
			    for(int global_dir1_shift=-1;global_dir1_shift<=1;global_dir1_shift++)
			    for(int global_dir2_shift=-1;global_dir2_shift<=1;global_dir2_shift++)
			    {
				hopping_distances[1+global_dir1_shift][1+global_dir2_shift]=sqrt(pow(*fin_x+(double)(global_dir1_shift*N1)*a1x+(double)(global_dir2_shift*N2)*a2x-array_of_spin_orbitals[index_start].cart_x, 2.0) 
						    + pow( *fin_y+(double)(global_dir1_shift*N1)*a1y+(double)(global_dir2_shift*N2)*a2y-array_of_spin_orbitals[index_start].cart_y ,2.0) );
				if(global_dir1_shift==-1 && global_dir2_shift==-1)
				{
				    minimal_hopping=hopping_distances[1+global_dir1_shift][1+global_dir2_shift];
				    minimal_hopping_index=0;
				}
				else
				{
				    if(hopping_distances[1+global_dir1_shift][1+global_dir2_shift]<minimal_hopping)
				    {
					minimal_hopping=hopping_distances[1+global_dir1_shift][1+global_dir2_shift];
					minimal_hopping_index=(1+global_dir1_shift)*3+1+global_dir2_shift;
				    }
				}
			    }
			    int global_dir1_shift=minimal_hopping_index/3-1;
			    int global_dir2_shift=minimal_hopping_index%3-1;
			    *fin_x=*fin_x+(double)(global_dir1_shift*N1)*a1x+(double)(global_dir2_shift*N2)*a2x;
			    *fin_y=*fin_y+(double)(global_dir1_shift*N1)*a1y+(double)(global_dir2_shift*N2)*a2y;
			}
}


void general_lattice::print_hoppings(FILE* file_out_spin0, FILE* file_out_spin1, FILE* file_out_spin0_1,  FILE* file_out_spin1_0)
{
	fprintf(file_out_spin0, "#X_start\tY_start\tZ_start\tX_stop\tY_stop\tZ_stop\thopping_re\thopping_im\n");
	fprintf(file_out_spin1, "#X_start\tY_start\tZ_start\tX_stop\tY_stop\tZ_stop\thopping_re\thopping_im\n");
	fprintf(file_out_spin0_1, "#X_start\tY_start\tZ_start\tX_stop\tY_stop\tZ_stop\thopping_re\thopping_im\n");
	fprintf(file_out_spin1_0, "#X_start\tY_start\tZ_start\tX_stop\tY_stop\tZ_stop\thopping_re\thopping_im\n");

	for(int general_orbital_index=0;general_orbital_index<2*total_number_orbitals;general_orbital_index++)
	{
		if(array_of_spin_orbitals[general_orbital_index].vacancy)
			continue;
	    FILE* current_file_output;
	    for(int hopping_index=0; hopping_index<array_of_spin_orbitals[general_orbital_index].number_nonzero_hoppings; hopping_index++)
	    {
		if (array_of_spin_orbitals[general_orbital_index].source_sink_hoppings[hopping_index])
		{
			complex current_hopping=array_of_spin_orbitals[general_orbital_index].hoppings[hopping_index];
			if(fabs(current_hopping)<_TOLERANCE_ZERO_HOPPING)
				continue;

		    int sink_index=array_of_spin_orbitals[general_orbital_index].array_indexes_nonzero_hoppings[hopping_index];
		    if(array_of_spin_orbitals[sink_index].vacancy)
		    		continue;

		    if(array_of_spin_orbitals[general_orbital_index].spin && array_of_spin_orbitals[sink_index].spin )
				current_file_output=file_out_spin1;
		    if(!array_of_spin_orbitals[general_orbital_index].spin && !array_of_spin_orbitals[sink_index].spin )
				current_file_output=file_out_spin0;
		    if(array_of_spin_orbitals[general_orbital_index].spin && !array_of_spin_orbitals[sink_index].spin )
				current_file_output=file_out_spin1_0;
		    if(!array_of_spin_orbitals[general_orbital_index].spin && array_of_spin_orbitals[sink_index].spin )
				current_file_output=file_out_spin0_1;

			double fin_x, fin_y, fin_z;
			find_closest_copy(&fin_x, &fin_y, &fin_z, general_orbital_index, sink_index);

		    fprintf(current_file_output, "%.15le\t%.15le\t%.15le\t%.15le\t%.15le\t%.15le\t%.15le\t%.15le\n",
			    array_of_spin_orbitals[general_orbital_index].cart_x, 
			    array_of_spin_orbitals[general_orbital_index].cart_y, 
			    array_of_spin_orbitals[general_orbital_index].cart_z, 
			    fin_x, fin_y, fin_z, current_hopping.re, current_hopping.im);
		    fflush(current_file_output);
		}
	    }
	}
}




void general_lattice::fill_hamiltonian()
{
	if (Hamiltonian!=NULL)
	{
	    gsl_matrix_complex_free(Hamiltonian);
	}
	if (wavefunctions!=NULL)
	{
	    gsl_matrix_complex_free(wavefunctions);
	}
	if (spectrum!=NULL)
	{
	    gsl_vector_free(spectrum);
	}

	Hamiltonian=gsl_matrix_complex_calloc(2*(total_number_orbitals-number_vacancies), 2*(total_number_orbitals-number_vacancies));
	wavefunctions=gsl_matrix_complex_calloc(2*(total_number_orbitals-number_vacancies), 2*(total_number_orbitals-number_vacancies));
	spectrum=gsl_vector_calloc(2*(total_number_orbitals-number_vacancies));

	for(int general_orbital_index=0;general_orbital_index<2*total_number_orbitals;general_orbital_index++)
	{
		if(array_of_spin_orbitals[general_orbital_index].vacancy)
			continue;
	    for(int hopping_index=0; hopping_index<array_of_spin_orbitals[general_orbital_index].number_nonzero_hoppings; hopping_index++)
	    {
		if (array_of_spin_orbitals[general_orbital_index].source_sink_hoppings[hopping_index])
		{
			int unique_sink_index=array_of_spin_orbitals[general_orbital_index].array_indexes_nonzero_hoppings[hopping_index];
			if(!array_of_spin_orbitals[unique_sink_index].vacancy)
		    {
		    	complex current_hopping=array_of_spin_orbitals[general_orbital_index].hoppings[hopping_index];
		    	int sink_index=array_of_spin_orbitals[unique_sink_index].index_inside_Hamiltonian;
		    	int source_index=array_of_spin_orbitals[general_orbital_index].index_inside_Hamiltonian;
		    	gsl_complex buffer;
		    	GSL_SET_COMPLEX(&buffer,current_hopping.re,current_hopping.im);
		    	gsl_matrix_complex_set(Hamiltonian,source_index,sink_index,buffer);
		    	GSL_SET_COMPLEX(&buffer,current_hopping.re,-current_hopping.im);
		    	gsl_matrix_complex_set(Hamiltonian,sink_index,source_index,buffer);
			}
		}
	    }
	}
	
}


void general_lattice::spin_up_hamiltonian (gsl_matrix_complex* Hamiltonian_one_spin)
{
	this->rearrange_hamiltonian_indexes();
	this->fill_hamiltonian();
	for(int general_orbital_index1=0;general_orbital_index1<(total_number_orbitals-number_vacancies);general_orbital_index1++)
	for(int general_orbital_index2=0;general_orbital_index2<(total_number_orbitals-number_vacancies);general_orbital_index2++)
	{
		complex current_hopping=complex(GSL_REAL(gsl_matrix_complex_get(Hamiltonian,general_orbital_index1,general_orbital_index2)), 
										GSL_IMAG(gsl_matrix_complex_get(Hamiltonian,general_orbital_index1,general_orbital_index2)));
		gsl_complex buffer;
		GSL_SET_COMPLEX(&buffer,current_hopping.re,current_hopping.im);
	    gsl_matrix_complex_set(Hamiltonian_one_spin,general_orbital_index1,general_orbital_index2,buffer);
	}
}


void general_lattice::spin_full_hamiltonian (gsl_matrix_complex* Hamiltonian_full_spin)
{
	this->rearrange_hamiltonian_indexes();
	this->fill_hamiltonian();
	for(int general_orbital_index1=0;general_orbital_index1<2*(total_number_orbitals-number_vacancies);general_orbital_index1++)
	for(int general_orbital_index2=0;general_orbital_index2<2*(total_number_orbitals-number_vacancies);general_orbital_index2++)
	{
		complex current_hopping=complex(GSL_REAL(gsl_matrix_complex_get(Hamiltonian,general_orbital_index1,general_orbital_index2)), 
										GSL_IMAG(gsl_matrix_complex_get(Hamiltonian,general_orbital_index1,general_orbital_index2)));
		gsl_complex buffer;
		GSL_SET_COMPLEX(&buffer,current_hopping.re,current_hopping.im);
	    gsl_matrix_complex_set(Hamiltonian_full_spin,general_orbital_index1,general_orbital_index2,buffer);
	}
}

void general_lattice::spin_down_hamiltonian (gsl_matrix_complex* Hamiltonian_one_spin)
{
	this->rearrange_hamiltonian_indexes();
	this->fill_hamiltonian();
	for(int general_orbital_index1=(total_number_orbitals-number_vacancies);general_orbital_index1<2*(total_number_orbitals-number_vacancies);general_orbital_index1++)
	for(int general_orbital_index2=(total_number_orbitals-number_vacancies);general_orbital_index2<2*(total_number_orbitals-number_vacancies);general_orbital_index2++)
	{
		complex current_hopping=complex(GSL_REAL(gsl_matrix_complex_get(Hamiltonian,general_orbital_index1,general_orbital_index2)), 
										GSL_IMAG(gsl_matrix_complex_get(Hamiltonian,general_orbital_index1,general_orbital_index2)));
		gsl_complex buffer;
		GSL_SET_COMPLEX(&buffer,current_hopping.re,current_hopping.im);
	    gsl_matrix_complex_set(Hamiltonian_one_spin,general_orbital_index1-(total_number_orbitals-number_vacancies),general_orbital_index2-(total_number_orbitals-number_vacancies),buffer);
	}
}

void general_lattice::spin_up_wavefunctions (gsl_matrix_complex* wavefunctions_one_spin, gsl_vector* spectrum_one_spin)
{
	for(int general_orbital_index2=0;general_orbital_index2<(total_number_orbitals-number_vacancies);general_orbital_index2++)
	{
		for(int general_orbital_index1=0;general_orbital_index1<(total_number_orbitals-number_vacancies);general_orbital_index1++)
		{
			complex current_wf=complex(GSL_REAL(gsl_matrix_complex_get(wavefunctions,general_orbital_index1,2*general_orbital_index2)), 
											GSL_IMAG(gsl_matrix_complex_get(wavefunctions,general_orbital_index1,2*general_orbital_index2)));
			gsl_complex buffer;
			GSL_SET_COMPLEX(&buffer,current_wf.re,current_wf.im);
	    	gsl_matrix_complex_set(wavefunctions_one_spin,general_orbital_index1,general_orbital_index2,buffer);
		}
		gsl_vector_set(spectrum_one_spin, general_orbital_index2,gsl_vector_get(spectrum, 2*general_orbital_index2));
	}
}



void general_lattice::diagonalize_hamiltonian ()
{
//if no spin symmetry is detected
	if(!spin_symmetry_detection())
	{
		gsl_eigen_hermv_workspace* W;
		W=gsl_eigen_hermv_alloc(2*(total_number_orbitals-number_vacancies));

		gsl_eigen_hermv(Hamiltonian,spectrum,wavefunctions,W);

		gsl_eigen_hermv_sort(spectrum,wavefunctions,GSL_EIGEN_SORT_ABS_ASC);
	
		gsl_eigen_hermv_free(W);
	}
	else //spin symmetry is detected
	{
		gsl_matrix_complex* Hamiltonian_one_spin=gsl_matrix_complex_calloc((total_number_orbitals-number_vacancies), (total_number_orbitals-number_vacancies));
		gsl_matrix_complex* wavefunctions_one_spin=gsl_matrix_complex_calloc((total_number_orbitals-number_vacancies), (total_number_orbitals-number_vacancies));
		gsl_vector* spectrum_one_spin=gsl_vector_calloc((total_number_orbitals-number_vacancies));
		for(int general_orbital_index1=0;general_orbital_index1<(total_number_orbitals-number_vacancies);general_orbital_index1++)
		for(int general_orbital_index2=0;general_orbital_index2<(total_number_orbitals-number_vacancies);general_orbital_index2++)
		{
			complex current_hopping=complex(GSL_REAL(gsl_matrix_complex_get(Hamiltonian,general_orbital_index1,general_orbital_index2)), 
											GSL_IMAG(gsl_matrix_complex_get(Hamiltonian,general_orbital_index1,general_orbital_index2)));
			gsl_complex buffer;
			GSL_SET_COMPLEX(&buffer,current_hopping.re,current_hopping.im);
		    gsl_matrix_complex_set(Hamiltonian_one_spin,general_orbital_index1,general_orbital_index2,buffer);
		}
		
		gsl_eigen_hermv_workspace* W;
		W=gsl_eigen_hermv_alloc((total_number_orbitals-number_vacancies));
		gsl_eigen_hermv(Hamiltonian_one_spin,spectrum_one_spin,wavefunctions_one_spin,W);
		gsl_eigen_hermv_sort(spectrum_one_spin,wavefunctions_one_spin,GSL_EIGEN_SORT_ABS_ASC);
		gsl_eigen_hermv_free(W);

		for(int general_orbital_index2=0;general_orbital_index2<(total_number_orbitals-number_vacancies);general_orbital_index2++)
		{
		for(int general_orbital_index1=0;general_orbital_index1<(total_number_orbitals-number_vacancies);general_orbital_index1++)
		{
			complex current_wf=complex(GSL_REAL(gsl_matrix_complex_get(wavefunctions_one_spin,general_orbital_index1,general_orbital_index2)), 
											GSL_IMAG(gsl_matrix_complex_get(wavefunctions_one_spin,general_orbital_index1,general_orbital_index2)));
			gsl_complex buffer, buffer1;
			GSL_SET_COMPLEX(&buffer,current_wf.re,current_wf.im);
			GSL_SET_COMPLEX(&buffer1,0.0,0.0);
			
		    gsl_matrix_complex_set(wavefunctions,general_orbital_index1,2*general_orbital_index2,buffer);//spin-up wavefunction
		    gsl_matrix_complex_set(wavefunctions,general_orbital_index1+(total_number_orbitals-number_vacancies),2*general_orbital_index2,buffer1);
		    
		    gsl_matrix_complex_set(wavefunctions,general_orbital_index1+(total_number_orbitals-number_vacancies),2*general_orbital_index2+1,buffer);
		    gsl_matrix_complex_set(wavefunctions,general_orbital_index1,2*general_orbital_index2+1,buffer1);//spin-down wavefunction

		}
			gsl_vector_set(spectrum, 2*general_orbital_index2,gsl_vector_get(spectrum_one_spin, general_orbital_index2));
			gsl_vector_set(spectrum, 2*general_orbital_index2+1,gsl_vector_get(spectrum_one_spin, general_orbital_index2));
		}
	    gsl_matrix_complex_free(Hamiltonian_one_spin);
	    gsl_matrix_complex_free(wavefunctions_one_spin);
	    gsl_vector_free(spectrum_one_spin);
	
	

	}
}



void general_lattice::spectrum_output (FILE* file_out)
{
	//calculation of average energy using  _inverse_temperature
	double av_energy=0.0;
    fprintf(file_out,"#Energy\n");fflush(file_out);
    for(int i=0;i<2*(total_number_orbitals-number_vacancies);i++)
    {
	fprintf(file_out,"%.15le\n",gsl_vector_get(spectrum,i));
    	av_energy+=gsl_vector_get(spectrum,i)/(1.0+exp(gsl_vector_get(spectrum,i)*_inverse_temperature));
    }
    fprintf(file_out, "#av_en=%.15le\n", av_energy);fflush(file_out);
}


int* general_lattice::zero_unit_cel_orbitals()
{
	//forming list of regular orbitals in 0 unit cell
	int* list_indexes_base=new int[2*number_repeated_orbitals];
	{
		int index_in_local_list=0;
		for(int count_orbitals=0; count_orbitals<2*total_number_orbitals; count_orbitals++)
		{
			if(array_of_spin_orbitals[count_orbitals].Dir1==0 && array_of_spin_orbitals[count_orbitals].Dir2==0 && array_of_spin_orbitals[count_orbitals].adatom_or_regular)
			{
				list_indexes_base[index_in_local_list]=count_orbitals;
				index_in_local_list++;
			}
		}
	}
	return list_indexes_base;
}

gsl_matrix_complex* general_lattice::hamiltonian_current_k(int* list_indexes_base, double k1_share, double k2_share)
{
	gsl_matrix_complex* ham_res=gsl_matrix_complex_calloc( 2*number_repeated_orbitals, 2*number_repeated_orbitals );
	for(int count_p=0; count_p<2*number_repeated_orbitals; count_p++)
	for(int count_q=0; count_q<2*number_repeated_orbitals; count_q++)
	{
			complex ham_element(0.0,0.0);
			gsl_complex buffer;
		    GSL_SET_COMPLEX(&buffer,ham_element.re,ham_element.im);
		    gsl_matrix_complex_set(ham_res,count_p,count_q,buffer);
	}


	for(int count_local=0; count_local<2*number_repeated_orbitals; count_local++)
	{
		for(int count_local_hopping=0; count_local_hopping<array_of_spin_orbitals[list_indexes_base[count_local]].number_nonzero_hoppings;count_local_hopping++)
		{
		
			if(  array_of_spin_orbitals[list_indexes_base[count_local]].regular_or_not[count_local_hopping] 
			 && array_of_spin_orbitals[array_of_spin_orbitals[list_indexes_base[count_local]].array_indexes_nonzero_hoppings[count_local_hopping]].adatom_or_regular    )
			{
				int count_q=array_of_spin_orbitals[list_indexes_base[count_local]].index_inside_cell + number_repeated_orbitals*(array_of_spin_orbitals[list_indexes_base[count_local]].spin ? 1 : 0);
				int count_p=array_of_spin_orbitals[array_of_spin_orbitals[list_indexes_base[count_local]].array_indexes_nonzero_hoppings[count_local_hopping]].index_inside_cell 
						+ number_repeated_orbitals*(array_of_spin_orbitals[array_of_spin_orbitals[list_indexes_base[count_local]].array_indexes_nonzero_hoppings[count_local_hopping]].spin ? 1 : 0);

				int coord1=array_of_spin_orbitals[array_of_spin_orbitals[list_indexes_base[count_local]].array_indexes_nonzero_hoppings[count_local_hopping]].Dir1;
				int coord2=array_of_spin_orbitals[array_of_spin_orbitals[list_indexes_base[count_local]].array_indexes_nonzero_hoppings[count_local_hopping]].Dir2;
				if (coord1>N1/2)
				{
					coord1=coord1-N1;
				}
				if (coord2>N2/2)
				{
					coord2=coord2-N2;
				}
				complex current_hopping=array_of_spin_orbitals[list_indexes_base[count_local]].hoppings[count_local_hopping];

				complex ham_element(  GSL_REAL(gsl_matrix_complex_get(ham_res, count_p , count_q)), GSL_IMAG(gsl_matrix_complex_get(ham_res, count_p , count_q) ) );
				complex minus_2pi_i(0.0,-2.0*my_pi);
				complex fourier_factor=exp( minus_2pi_i*(  ((double)coord1)*k1_share  +  ((double)coord2)*k2_share )  );
				ham_element=ham_element+  current_hopping*fourier_factor;

				gsl_complex buffer;
		    	GSL_SET_COMPLEX(&buffer,ham_element.re,ham_element.im);
		    	gsl_matrix_complex_set(ham_res,count_p,count_q,buffer);

		
			}
		}
	}
	return ham_res;
}


void general_lattice::momentum_coordinates(double b1_share, double b2_share, double* k_x, double* k_y )
{
	*k_x=b1_share*b1x+b2_share*b2x;
	*k_y=b1_share*b1y+b2_share*b2y;
}



void general_lattice::dispersion_output (FILE* file_out, int n_points1, int n_points2)
{
	int* list_indexes_base=zero_unit_cel_orbitals();
	//definition of reciprocal lattice vectors

	fprintf(file_out, "#k1\tk2\tkx\tky\tenergies\n");
 

	//high resolution profile
	for(int b1_count=0;b1_count<n_points1; b1_count++)
	{
	for(int b2_count=0;b2_count<n_points2; b2_count++)
	{
		double b1_share=(double)b1_count/(double)n_points1+  _dispersion_b1_offset;
		double b2_share=(double)b2_count/(double)n_points2 + _dispersion_b2_offset;

		gsl_matrix_complex* current_wavefunctions=gsl_matrix_complex_calloc( 2*number_repeated_orbitals, 2*number_repeated_orbitals );
		gsl_vector* current_spectrum=gsl_vector_calloc(2*number_repeated_orbitals);

		dispersion_point (b1_share, b2_share, current_spectrum, current_wavefunctions, list_indexes_base );

		double k_x, k_y;
		momentum_coordinates(b1_share, b2_share, &k_x, &k_y );
		fprintf(file_out, "%d\t%d\t%.15le\t%.15le\t",b1_count, b2_count,  k_x, k_y);

		for(int count_band=0; count_band<2*number_repeated_orbitals; count_band++)
		{
			fprintf(file_out, "%.15le\t", gsl_vector_get(current_spectrum,count_band));
		}
		fprintf(file_out, "\n");fflush(file_out);

		gsl_matrix_complex_free(current_wavefunctions);
		gsl_vector_free(current_spectrum);

	}
	fprintf(file_out, "\n");
	}

	delete[] list_indexes_base;
}



void general_lattice::dispersion_point (const double b1_share, const double b2_share, gsl_vector* current_spectrum, gsl_matrix_complex* current_wavefunctions,int* list_indexes_base )
{
		bool flag_list=false;
		if(list_indexes_base==NULL)
		{
			list_indexes_base=zero_unit_cel_orbitals();
			flag_list=true;
		}
		gsl_matrix_complex* current_hamiltonian=hamiltonian_current_k(list_indexes_base, b1_share, b2_share);

		gsl_eigen_hermv_workspace* W;
		W=gsl_eigen_hermv_alloc(2*number_repeated_orbitals);

		gsl_eigen_hermv(current_hamiltonian,current_spectrum,current_wavefunctions,W);
		gsl_eigen_hermv_sort(current_spectrum,current_wavefunctions,GSL_EIGEN_SORT_VAL_ASC);
		gsl_eigen_hermv_free(W);

		gsl_matrix_complex_free(current_hamiltonian);

		if(flag_list)
			delete[] list_indexes_base;
}

void general_lattice::berry_phase (const double center_b1_share, const double center_b2_share,const double radius, FILE* file_out)
{
	int* list_indexes_base=zero_unit_cel_orbitals();
	

	double* berry_phases=new double[2*number_repeated_orbitals];
	for(int count_band=0; count_band<2*number_repeated_orbitals;++count_band)
		berry_phases[count_band]=0.0;
	
	
	double winding_number=0.0;
	gsl_matrix_complex* current_wavefunctions=gsl_matrix_complex_calloc( 2*number_repeated_orbitals, 2*number_repeated_orbitals );
	gsl_vector* current_spectrum=gsl_vector_calloc(2*number_repeated_orbitals);	

	gsl_matrix_complex* current_wavefunctions1=gsl_matrix_complex_calloc( 2*number_repeated_orbitals, 2*number_repeated_orbitals );
	gsl_vector* current_spectrum1=gsl_vector_calloc(2*number_repeated_orbitals);	


	if(file_out!=NULL)
	{
		fprintf(file_out, "#Berry phase calculation center_b1_share=%.15le. center_b2_share=%.15le Radius=%.15le\n", center_b1_share, center_b2_share, radius);
		fprintf(file_out, "#count \t k_x \t k_y \t Berry phase_integrand_for_band....\n");
	}

	for(int count_phase=0; count_phase<_dispersion_resolution; ++count_phase)
	{
		double contour_phase=__PI*2.0*(double)count_phase/(double)_dispersion_resolution;
		double contour_phase_next=__PI*2.0*(double)(count_phase+1)/(double)_dispersion_resolution;
		double b1_share=center_b1_share + cos(contour_phase)*radius;
		double b2_share=center_b2_share + sin(contour_phase)*radius;

		double b1_share_next=center_b1_share + cos(contour_phase_next)*radius;
		double b2_share_next=center_b2_share + sin(contour_phase_next)*radius;

		double k_x, k_y, k_x_next, k_y_next;
		momentum_coordinates(b1_share, b2_share, &k_x, &k_y );
		momentum_coordinates(b1_share_next, b2_share_next, &k_x_next, &k_y_next );

		double delta_k=sqrt( pow( k_x - k_x_next, 2.0) + pow(k_y-k_y_next, 2.0));

		if(count_phase==0)
			dispersion_point (b1_share, b2_share, current_spectrum, current_wavefunctions, list_indexes_base );
		else
		{
			gsl_matrix_complex_memcpy(current_wavefunctions, current_wavefunctions1);
			gsl_vector_memcpy(current_spectrum, current_spectrum1);
		}

		dispersion_point (b1_share_next, b2_share_next, current_spectrum1, current_wavefunctions1, list_indexes_base );

		if(file_out!=NULL)
		{
				fprintf(file_out, "%d \t %.15le \t %.15le \t ", count_phase, 0.5*(k_x + k_x_next), 0.5*(k_y + k_y_next));
		}

		for(int count_band=0; count_band<2*number_repeated_orbitals; ++count_band)
		{

			complex scalar_product=0.0;

			for(int count_sc=0; count_sc<2*number_repeated_orbitals;++count_sc)
			{
				gsl_complex vector_el=gsl_matrix_complex_get(current_wavefunctions, count_sc  ,count_band ); 
				gsl_complex vector_el1=gsl_matrix_complex_get(current_wavefunctions1, count_sc  ,count_band );
				scalar_product = scalar_product + complex(GSL_REAL(vector_el), -GSL_IMAG(vector_el))*complex(GSL_REAL(vector_el1), GSL_IMAG(vector_el1));
			}
			if(file_out!=NULL)
			{
				fprintf(file_out, "%.15le \t", -(log(scalar_product)).im); fflush(file_out);
			}
			berry_phases[count_band]+= -(log(scalar_product)).im;
		}

		//additional computation of winding number
		if(berry_winding_number_structure!=NULL)
		{
			complex_square_dense_matrix  H_upper_half(berry_winding_number_structure->sublat_size);
			complex_square_dense_matrix  H_upper_half1(berry_winding_number_structure->sublat_size);
			gsl_matrix_complex* H_k=hamiltonian_current_k(list_indexes_base,b1_share, b2_share);
			gsl_matrix_complex* H_k1=hamiltonian_current_k(list_indexes_base,b1_share_next, b2_share_next);
			{//filling of the half-Hamiltonian - from sublattices 0,2,4 to sublattices 1,3,5, same spin - so left top quadrant of matrix
				for(int count_band1=0; count_band1<berry_winding_number_structure->sublat_size; ++count_band1)
				for(int count_band2=0; count_band2<berry_winding_number_structure->sublat_size; ++count_band2)
				{
					int row_index=berry_winding_number_structure->sublat1_sites[count_band1] + number_repeated_orbitals* (berry_winding_number_structure->sublat1_spins[count_band1]  ? 1 : 0);
					 int column_index=berry_winding_number_structure->sublat2_sites[count_band2] + number_repeated_orbitals*(berry_winding_number_structure->sublat2_spins[count_band2]  ? 1 : 0);
					gsl_complex vector_el=gsl_matrix_complex_get(H_k, row_index, column_index);
					gsl_complex vector_el1=gsl_matrix_complex_get(H_k1, row_index, column_index);
					H_upper_half.set_element(count_band1, count_band2,complex(GSL_REAL(vector_el), GSL_IMAG(vector_el)));
					H_upper_half1.set_element(count_band1, count_band2,complex(GSL_REAL(vector_el1), GSL_IMAG(vector_el1)));
				}
				winding_number+=phase(H_upper_half1.determinant()*~H_upper_half.determinant());
			}
			gsl_matrix_complex_free(H_k);
			gsl_matrix_complex_free(H_k1);
		}


		if(file_out!=NULL)
		{
			fprintf(file_out, "\n");
			fflush(file_out);
		}
	}

	gsl_matrix_complex_free(current_wavefunctions);
	gsl_vector_free(current_spectrum);

	gsl_matrix_complex_free(current_wavefunctions1);
	gsl_vector_free(current_spectrum1);
	
	if(file_out!=NULL)
	{
		double total_berry_phase=0.0;
		fprintf(file_out, "#band_index, berry_phase/pi\n");
		for(int count_band=0; count_band<2*number_repeated_orbitals;++count_band)
		{
			total_berry_phase+= berry_phases[count_band];
			berry_phases[count_band]=phase(exp(complex(0.0,1.0)*berry_phases[count_band]));
			fprintf(file_out, "%d \t %.15le\n", count_band, berry_phases[count_band]/__PI);
		}
		total_berry_phase=phase(exp(complex(0.0,1.0)*total_berry_phase));
		fprintf(file_out, "total/pi \t %.15le\n", total_berry_phase/__PI);
		if(berry_winding_number_structure!=NULL)
			fprintf(file_out, "winding_number/2pi \t %.15le\n", 0.5*winding_number/__PI);
		fflush(file_out);
	}

	delete[] list_indexes_base;
	delete[] berry_phases;
}




void general_lattice::wavefunctions_output (FILE* file_out, double energy_min, double energy_max)
{
    fprintf(file_out, "#cartX\tcartY\tcartZ\tWF1_spin_up_mod\tWF1_spin_up_phase\tWF1_spin_down_mod\tWF1_spin_down_phase\t...\n#Energy_list:");

    for(int level_count=0;level_count<2*(total_number_orbitals-number_vacancies);level_count++)
    {
        if(energy_min<gsl_vector_get(spectrum,level_count) && energy_max>gsl_vector_get(spectrum,level_count) )
    	    fprintf(file_out, "%.15le\t", gsl_vector_get(spectrum,level_count));
    }
    fprintf(file_out, "\n");fflush(file_out);
    	    
    for(int orbital_count=0;orbital_count<total_number_orbitals;orbital_count++)
    {
    	if(array_of_spin_orbitals[orbital_count].vacancy)
    		continue;
    	fprintf(file_out,"%.15le\t%.15le\t%.15le\t", 
    	    array_of_spin_orbitals[orbital_count].cart_x, array_of_spin_orbitals[orbital_count].cart_y,
    	    array_of_spin_orbitals[orbital_count].cart_z);fflush(file_out);
    	int hamiltonian_count=array_of_spin_orbitals[orbital_count].index_inside_Hamiltonian;
		for(int level_count=0;level_count<2*(total_number_orbitals-number_vacancies);level_count++)
		{
	    	if(energy_min<gsl_vector_get(spectrum,level_count) && energy_max>gsl_vector_get(spectrum,level_count) )
	    	{
			complex spin_up_component(GSL_REAL(gsl_matrix_complex_get(wavefunctions,hamiltonian_count,level_count)), GSL_IMAG(gsl_matrix_complex_get(wavefunctions,hamiltonian_count,level_count)) );
			complex spin_down_component(GSL_REAL(gsl_matrix_complex_get(wavefunctions,hamiltonian_count+total_number_orbitals-number_vacancies,level_count)), GSL_IMAG(gsl_matrix_complex_get(wavefunctions,hamiltonian_count+total_number_orbitals-number_vacancies,level_count)) );
			fprintf(file_out,"%.15le\t%.15le\t%.15le\t%.15le\t",fabs(spin_up_component),phase(spin_up_component),fabs(spin_down_component),phase(spin_down_component));
	    	}
		}	
		fprintf(file_out, "\n");fflush(file_out);
    }
}
/*
number  X  Y index spin deltaX deltaY index spin Re Im
0 1 2 0 0    0 0 2 0 1.5 0.0
1 1 2 0 1    0 0 2 1 1.5 0.0
2 4 2 0 0    0 0 2 0 1.5 0.0
3 4 2 0 1    0 0 2 1 1.5 0.0
*/

void general_lattice::print_hoppings_for_reuse(FILE* file_out_hoppings)
{
    int full_count_hoppings=0;
    	for(int orbital_count=0;orbital_count<2*this->total_number_orbitals;orbital_count++)
	{
	    for(int hopping_count=0;hopping_count<this->array_of_spin_orbitals[orbital_count].number_nonzero_hoppings;hopping_count++)
	    {
		if(!this->array_of_spin_orbitals[orbital_count].source_sink_hoppings[hopping_count])
		    continue;
		fprintf(file_out_hoppings, "%d\t%d\t%d\t%d\t%d\t", full_count_hoppings ,this->array_of_spin_orbitals[orbital_count].Dir1, this->array_of_spin_orbitals[orbital_count].Dir2,
		    this->array_of_spin_orbitals[orbital_count].index_inside_cell, this->array_of_spin_orbitals[orbital_count].spin);fflush(file_out_hoppings);
		
		int sink_index=this->array_of_spin_orbitals[orbital_count].array_indexes_nonzero_hoppings[hopping_count];
		int deltaX=this->array_of_spin_orbitals[sink_index].Dir1-this->array_of_spin_orbitals[orbital_count].Dir1;
		int deltaY=this->array_of_spin_orbitals[sink_index].Dir2-this->array_of_spin_orbitals[orbital_count].Dir2;

		if(deltaX>N1/2)
		    deltaX-=N1;
		if(deltaX<-N1/2)
		    deltaX+=N1;

		if(deltaY>N2/2)
		    deltaY-=N2;
		if(deltaY<-N2/2)
		    deltaY+=N2;
		    
		fprintf(file_out_hoppings, "%d\t%d\t%d\t%d\t%.15le\t%.15le\n", deltaX, deltaY,
		    this->array_of_spin_orbitals[sink_index].index_inside_cell, this->array_of_spin_orbitals[sink_index].spin,
			this->array_of_spin_orbitals[orbital_count].hoppings[hopping_count].re, this->array_of_spin_orbitals[orbital_count].hoppings[hopping_count].im);fflush(file_out_hoppings);
		
		full_count_hoppings++;
	    }
	}

    
}


cartesian_3d closest_copy(cartesian_3d source, cartesian_3d sink, general_lattice* Plat)
{
	cartesian_3d shifted_sinks[5];
	for(int count_shifts=0; count_shifts<5;count_shifts++)
	{
		shifted_sinks[count_shifts]=sink;
		switch(count_shifts) {
  		case 0:
    	{
    		shifted_sinks[count_shifts].cart_x+=(double)(Plat->N1)*Plat->a1x;
    		shifted_sinks[count_shifts].cart_y+=(double)(Plat->N1)*Plat->a1y;
			shifted_sinks[count_shifts].cart_z+=(double)(Plat->N1)*Plat->a1z;
    		break;
    	}
 		case 1:
    	{
    		shifted_sinks[count_shifts].cart_x-=(double)(Plat->N1)*Plat->a1x;
    		shifted_sinks[count_shifts].cart_y-=(double)(Plat->N1)*Plat->a1y;
			shifted_sinks[count_shifts].cart_z-=(double)(Plat->N1)*Plat->a1z;
    		break;
    	}
   		case 2:
    	{
    		shifted_sinks[count_shifts].cart_x+=(double)(Plat->N2)*Plat->a2x;
    		shifted_sinks[count_shifts].cart_y+=(double)(Plat->N2)*Plat->a2y;
			shifted_sinks[count_shifts].cart_z+=(double)(Plat->N2)*Plat->a2z;
    		break;
    	}
 		case 3:
    	{
    		shifted_sinks[count_shifts].cart_x-=(double)(Plat->N2)*Plat->a2x;
    		shifted_sinks[count_shifts].cart_y-=(double)(Plat->N2)*Plat->a2y;
			shifted_sinks[count_shifts].cart_z-=(double)(Plat->N2)*Plat->a2z;
    		break;
    	}
   		default:
    	{
    		break;
    	}
		}
	}
	int index_min_distance=4;
	double min_distance=distance(sink, source);
	for(int count_shifts=0; count_shifts<5;count_shifts++)
	{
		if(min_distance>distance(shifted_sinks[count_shifts], source))
		{
			index_min_distance=count_shifts;
			min_distance=distance(shifted_sinks[count_shifts], source);
		}
	}
	return shifted_sinks[index_min_distance];
}









