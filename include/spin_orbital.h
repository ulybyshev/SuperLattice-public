#ifndef   __SUPER_SO
#define   __SUPER_SO
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include "complex.h"
#include "constants.h"

struct  cartesian_3d
{
	double cart_x;//cartesian coordinates of the lattice site
	double cart_y;
	double cart_z;
};

double fabs(cartesian_3d D);
double fabs2 (cartesian_3d D);
double distance(cartesian_3d R1, cartesian_3d R2);


class spin_orbital
{
public:
	int Dir1;//lattice coordinates of the unit cell, which contains current orbital
	int Dir2;
	int index_inside_cell;//index of orbital inside unit cell
	int number_atoms_inside_cell;

	int index_inside_lattice;//index inside full 1D array for the whole lattice (including vacan sites)
	int index_inside_Hamiltonian;//index inside partial 1D array for Hamiltonian (excluding vacant sites)
    
	double cart_x;//cartesian coordinates of the current orbital
	double cart_y;
	double cart_z;
	
	bool spin;//spin of current spin-orbital
	bool vacancy;//true if the site is vacant
	
	bool adatom_or_regular;//regular atom or adatom (true if regular)
	
	int number_nonzero_hoppings;
	int* array_indexes_nonzero_hoppings;//indexes inside full 1D array for the whole lattice for spin orbitals with non-zero hoppings
	complex* hoppings;//corresponding hoppings
	bool* source_sink_hoppings;//source or sink for current hopping

	bool* regular_or_not;//true if regular, false if irregular
	
	spin_orbital(int number_nonzero_hoppings_in=0);
	spin_orbital(const spin_orbital& A);
	~spin_orbital();

	//returns  number of added hoppings: 0 if the hopping is already there and is simply ovewridden, and 1 if new hopping is added
	int add_hopping(complex hopping_to_add, int index_aim, bool source_or_sink, bool regular_or_not_in);
	void operator = (spin_orbital A);

	void print_spin_orbital(FILE* file_out=NULL);


    bool operator % (const spin_orbital& other) const //equal without spin
    {
       if (Dir1==other.Dir1  && Dir2==other.Dir2 && index_inside_cell==other.index_inside_cell)
       {
            return true;
       }
       else
       		return false;
    }


   bool operator == (const spin_orbital& other) const //equal with spin
    {
       if (Dir1==other.Dir1  && Dir2==other.Dir2 && index_inside_cell==other.index_inside_cell && spin==other.spin)
       {
            return true;
       }
       else
       	return false;
    }


};




#endif