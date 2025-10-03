#include  "spin_orbital.h"


double fabs(cartesian_3d D)
{
	return sqrt(D.cart_x*D.cart_x+D.cart_y*D.cart_y+D.cart_z*D.cart_z);
}
double fabs2 (cartesian_3d D)
{
	return D.cart_x*D.cart_x+D.cart_y*D.cart_y+D.cart_z*D.cart_z;
}

double distance(cartesian_3d R1, cartesian_3d R2)
{
	cartesian_3d delta;
	delta.cart_x=R1.cart_x-R2.cart_x;
	delta.cart_y=R1.cart_y-R2.cart_y;
	delta.cart_z=R1.cart_z-R2.cart_z;
	return fabs(delta);
}


spin_orbital::spin_orbital(int number_nonzero_hoppings_in)
{
	vacancy=false;
	number_nonzero_hoppings=number_nonzero_hoppings_in;
	if(number_nonzero_hoppings>0)
	{
	    array_indexes_nonzero_hoppings=(int*) calloc(number_nonzero_hoppings, sizeof(int));
	    hoppings=(complex*) calloc(number_nonzero_hoppings, sizeof(complex));
	    source_sink_hoppings=(bool*) calloc(number_nonzero_hoppings, sizeof(bool));
	    regular_or_not=(bool*) calloc(number_nonzero_hoppings, sizeof(bool));
	}
}
spin_orbital::spin_orbital(const spin_orbital& A)
{

	Dir1=A.Dir1;
	Dir2=A.Dir2;
	index_inside_cell=A.index_inside_cell;
	number_atoms_inside_cell=A.number_atoms_inside_cell;

	index_inside_lattice=A.index_inside_lattice;
	index_inside_Hamiltonian=A.index_inside_Hamiltonian;
    
	cart_x=A.cart_x;
	cart_y=A.cart_y;
	cart_z=A.cart_z;
	
	spin=A.spin;
	vacancy=A.vacancy;
	
	adatom_or_regular=A.adatom_or_regular;
	
	number_nonzero_hoppings=A.number_nonzero_hoppings;
	
	if(number_nonzero_hoppings>0)
	{
	    array_indexes_nonzero_hoppings=(int*) calloc(number_nonzero_hoppings, sizeof(int));
	    hoppings=(complex*) calloc(number_nonzero_hoppings, sizeof(complex));
	    source_sink_hoppings=(bool*) calloc(number_nonzero_hoppings, sizeof(bool));
	    regular_or_not=(bool*) calloc(number_nonzero_hoppings, sizeof(bool));
	}
}
spin_orbital::~spin_orbital()
{
	if(number_nonzero_hoppings>0)
	{
	    free(array_indexes_nonzero_hoppings);
	    free(hoppings);
	    free(source_sink_hoppings);
	    free(regular_or_not);
	}
}
void spin_orbital::operator = (spin_orbital A)
{
	if(number_nonzero_hoppings>0)
	{
	    free(array_indexes_nonzero_hoppings);
	    free(hoppings);
	    free(source_sink_hoppings);
	    free(regular_or_not);
	}

	Dir1=A.Dir1;
	Dir2=A.Dir2;
	index_inside_cell=A.index_inside_cell;
	number_atoms_inside_cell=A.number_atoms_inside_cell;

	index_inside_lattice=A.index_inside_lattice;
	index_inside_Hamiltonian=A.index_inside_Hamiltonian;
    
	cart_x=A.cart_x;
	cart_y=A.cart_y;
	cart_z=A.cart_z;
	
	spin=A.spin;
	vacancy=A.vacancy;
	
	adatom_or_regular=A.adatom_or_regular;
	
	number_nonzero_hoppings=A.number_nonzero_hoppings;
	
	if(number_nonzero_hoppings>0)
	{
	    array_indexes_nonzero_hoppings=(int*) calloc(number_nonzero_hoppings, sizeof(int));
	    hoppings=(complex*) calloc(number_nonzero_hoppings, sizeof(complex));
	    source_sink_hoppings=(bool*) calloc(number_nonzero_hoppings, sizeof(bool));
	    regular_or_not=(bool*) calloc(number_nonzero_hoppings, sizeof(bool));
	}

}

int spin_orbital::add_hopping(complex hopping_to_add, int index_aim, bool source_or_sink, bool regular_or_not_in)
{

	//first it checks if the same hopping is already present. If it is present, the old hopping is ovewritten
	if(number_nonzero_hoppings>0)
	for(int index_hoppings=0;index_hoppings<number_nonzero_hoppings;index_hoppings++)
	{
		if(array_indexes_nonzero_hoppings[index_hoppings]==index_aim)
		{
			source_sink_hoppings[index_hoppings]=source_or_sink;
			regular_or_not[index_hoppings]=regular_or_not_in;
			hoppings[index_hoppings]=hopping_to_add;
			return 0;
		}
	}


    int* array_indexes_nonzero_hoppings_old=array_indexes_nonzero_hoppings;
	complex* hoppings_old=hoppings;
	bool* source_sink_hoppings_old=source_sink_hoppings;
	bool* regular_or_not_old=regular_or_not;

	
	array_indexes_nonzero_hoppings=(int*) calloc(number_nonzero_hoppings+1, sizeof(int));
	hoppings=(complex*) calloc(number_nonzero_hoppings+1, sizeof(complex));
	source_sink_hoppings=(bool*) calloc(number_nonzero_hoppings+1, sizeof(bool));
	regular_or_not=(bool*) calloc(number_nonzero_hoppings+1, sizeof(bool));
	
	for(int index_hoppings=0;index_hoppings<number_nonzero_hoppings;index_hoppings++)
	{
	    array_indexes_nonzero_hoppings[index_hoppings]=array_indexes_nonzero_hoppings_old[index_hoppings];
	    hoppings[index_hoppings]=hoppings_old[index_hoppings];
	    source_sink_hoppings[index_hoppings]=source_sink_hoppings_old[index_hoppings];
	    regular_or_not[index_hoppings]=regular_or_not_old[index_hoppings];
	}

	array_indexes_nonzero_hoppings[number_nonzero_hoppings]=index_aim;
	hoppings[number_nonzero_hoppings]=hopping_to_add;
	source_sink_hoppings[number_nonzero_hoppings]=source_or_sink;
	regular_or_not[number_nonzero_hoppings]=regular_or_not_in;
	
	if(number_nonzero_hoppings>0)
	{
	    free(array_indexes_nonzero_hoppings_old);
	    free(hoppings_old);
	    free(source_sink_hoppings_old);
	    free(regular_or_not_old);
	}
	number_nonzero_hoppings++;
	return 1;
}


void spin_orbital::print_spin_orbital(FILE* file_out)
{
	if(file_out!=NULL)
	{
		fprintf(file_out,"%d\t%d\t%d\t%d\t%d\t%.15le\t%.15le\t%.15le\t%d\t%d\t%d\t%d\n",
		    Dir1,Dir2,index_inside_cell,number_atoms_inside_cell, index_inside_lattice,cart_x, cart_y, cart_z,spin,adatom_or_regular, vacancy, index_inside_Hamiltonian);
		fflush(file_out);
	}
	else
	{
		printf("%d\t%d\t%d\t%d\t%d\t%.15le\t%.15le\t%.15le\t%d\t%d\t%d\t%d\n",
		    Dir1,Dir2,index_inside_cell,number_atoms_inside_cell, index_inside_lattice,cart_x, cart_y, cart_z,spin,adatom_or_regular, vacancy, index_inside_Hamiltonian);
	}
}


