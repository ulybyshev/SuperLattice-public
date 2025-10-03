#include "analytical_operators.h"


int upper_limit_in_zone(int zone_index, zero_modes* ZM, scattering_states* SC)
{
	if(zone_index==0)
		return ZM->number_modes;
	else if(zone_index==-1)
		return SC->number_modes_minus_up;
	else if(zone_index==1)
		return SC->number_modes_plus_up;
	else
		return 0;
}
int full_index_operator(int zone_index, int index_operator_in_zone, zero_modes* ZM, scattering_states* SC)
{
	if(zone_index==-1)
       return index_operator_in_zone;
    else if(zone_index==1)
       return SC->number_modes_minus_up+ZM->number_modes + index_operator_in_zone;
    else if(zone_index==0)
       return SC->number_modes_minus_up + index_operator_in_zone;
   	else 
   		return 0;

}


bool are_operators_different(int* flags, int*indexes, zero_modes* ZM, scattering_states* SC)
{
	int i1=full_index_operator(flags[0], indexes[0], ZM, SC);
	int i2=full_index_operator(flags[1], indexes[1], ZM, SC);
	int i3=full_index_operator(flags[2], indexes[2], ZM, SC);
	int i4=full_index_operator(flags[3], indexes[3], ZM, SC);

	if(i1!=i2 && i1!=i3 && i1!=i4 && i2!=i3 && i2!=i4  && i3!=i4)
		return true;
	else
		return false;	
}


bool is_single_excitation(int* flags, int*indexes, bool spin_structure)
{
	if(spin_structure)
	{
		if(flags[0]!=0 && flags[1]==0 && ( (flags[2]==0 && flags[3]==0) || (flags[2]==flags[3] && indexes[2]==indexes[3]) ) )
			return true;
		if(flags[1]!=0 && flags[0]==0 && ( (flags[2]==0 && flags[3]==0) || (flags[2]==flags[3] && indexes[2]==indexes[3]) ) )
			return true;
		
		if(flags[2]!=0 && flags[3]==0 && ( (flags[0]==0 && flags[1]==0) || (flags[0]==flags[1] && indexes[0]==indexes[1]) ) )
			return true;
		if(flags[3]!=0 && flags[2]==0 && ( (flags[0]==0 && flags[1]==0) || (flags[0]==flags[1] && indexes[0]==indexes[1]) ) )
			return true;

		return false;
	}
	else
	{
		if(flags[0]!=0 && flags[1]==0 && ( (flags[2]==0 && flags[3]==0) || (flags[2]==flags[3] && indexes[2]==indexes[3]) ) )
			return true;
		if(flags[1]!=0 && flags[0]==0 && ( (flags[2]==0 && flags[3]==0) || (flags[2]==flags[3] && indexes[2]==indexes[3]) ) )
			return true;
		
		if(flags[2]!=0 && flags[3]==0 && ( (flags[0]==0 && flags[1]==0) || (flags[0]==flags[1] && indexes[0]==indexes[1]) ) )
			return true;
		if(flags[3]!=0 && flags[2]==0 && ( (flags[0]==0 && flags[1]==0) || (flags[0]==flags[1] && indexes[0]==indexes[1]) ) )
			return true;
		


		if(flags[1]!=0 && flags[2]==0 && ( (flags[0]==0 && flags[3]==0) || (flags[0]==flags[3] && indexes[0]==indexes[3]) ) )
			return true;
		if(flags[2]!=0 && flags[1]==0 && ( (flags[0]==0 && flags[3]==0) || (flags[0]==flags[3] && indexes[0]==indexes[3]) ) )
			return true;


		if(flags[0]!=0 && flags[3]==0 && ( (flags[1]==0 && flags[2]==0) || (flags[1]==flags[2] && indexes[1]==indexes[2]) ) )
			return true;
		if(flags[3]!=0 && flags[0]==0 && ( (flags[1]==0 && flags[2]==0) || (flags[1]==flags[2] && indexes[1]==indexes[2]) ) )
			return true;

		return false;
	}

}

bool is_single_excitation_2d(int* flags, int*indexes)
{
	if(flags[0]!=0 && flags[1]==0)
		return true;

	if(flags[1]!=0 && flags[0]==0)
		return true;
	

	return false;
}


