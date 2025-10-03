#include "computational_routines.h"

complex C_coefficient_nn(zero_modes* ZM, scattering_states* SC, short int* indexes, signed char* flags, double alpha)
{
	int indexes_int[4];
	int flags_int[4];
	for(int i=0;i<=3;i++)
	{
		indexes_int[i]=indexes[i];
		flags_int[i]=flags[i];
	}
	return C_coefficient_nn(ZM, SC,  indexes_int,flags_int, alpha);
}


complex C_coefficient_nn(zero_modes* ZM, scattering_states* SC, int* indexes, int* flags, double alpha)
{
	complex result=0.0;
{//charge-charge interactions
    wavefunction* wf[4];
    for(int index_position=0; index_position<4; index_position++)
    {
	bool spin=true;//corresponds to spin up
	if(index_position<=1)
	    spin=true;
	else
	    spin=false;
	
	if(flags[index_position]==-1)
	{
	    if(spin)
		wf[index_position]=&(SC->WFS_minus_up[indexes[index_position]]);
	    else
		wf[index_position]=&(SC->WFS_minus_down[indexes[index_position]]);
		
	}
	else if(flags[index_position]==1)
	{
	    if(spin)
		wf[index_position]=&(SC->WFS_plus_up[indexes[index_position]]);
	    else
		wf[index_position]=&(SC->WFS_plus_down[indexes[index_position]]);
	}
	else if(flags[index_position]==0)
	{
	    if(spin)
		wf[index_position]=ZM->WF0_spin_up[indexes[index_position]];
	    else
		wf[index_position]=ZM->WF0_spin_down[indexes[index_position]];
	}
	else
	    return 0.0;
    }
    for(int count_links=0; count_links<ZM->Plat->potentials_to_use->number_potential_links;count_links++)
    {//it is guaranteed that the links are not repeated in potentials
	int orbital_count=ZM->Plat->potentials_to_use->potential_links_array[count_links].index1;
	int orbital_count_delta=ZM->Plat->potentials_to_use->potential_links_array[count_links].index2;
	double current_potential_Q=ZM->Plat->potentials_to_use->potential_links_array[count_links].potential_Q;
	double current_potential_S=ZM->Plat->potentials_to_use->potential_links_array[count_links].potential_S;
	
	if(orbital_count==orbital_count_delta)
	{
	    complex w[4];
	    w[0]=wf[0]->WFvalues[orbital_count];
	    w[1]=wf[1]->WFvalues[orbital_count];
    	w[2]=wf[2]->WFvalues[orbital_count+wf[0]->size()/2];
	    w[3]=wf[3]->WFvalues[orbital_count+wf[0]->size()/2];
	    result=result+current_potential_Q*w[0]*(~w[1])*w[2]*(~w[3]);
	}
	else
	{
	    complex w[4];
	    w[0]=wf[0]->WFvalues[orbital_count_delta];
    	w[1]=wf[1]->WFvalues[orbital_count_delta];
    	w[2]=wf[2]->WFvalues[orbital_count+wf[0]->size()/2];
	    w[3]=wf[3]->WFvalues[orbital_count+wf[0]->size()/2];
	    result=result+alpha*(current_potential_Q-current_potential_S)*w[0]*(~w[1])*w[2]*(~w[3]);

    	w[0]=wf[0]->WFvalues[orbital_count];
	    w[1]=wf[1]->WFvalues[orbital_count];
    	w[2]=wf[2]->WFvalues[orbital_count_delta+wf[0]->size()/2];
	    w[3]=wf[3]->WFvalues[orbital_count_delta+wf[0]->size()/2];
	    result=result+alpha*(current_potential_Q-current_potential_S)*w[0]*(~w[1])*w[2]*(~w[3]);
	}
    }
}
{//squared kinetic energy interactions
    wavefunction* wf[4];
    for(int index_position=0; index_position<4; index_position++)
    {
	bool spin=true;//corresponds to spin up
	if(index_position<=1)
	    spin=true;
	else
	    spin=false;
	
	if(flags[index_position]==-1)
	{
	    if(spin)
		wf[index_position]=&(SC->WFS_minus_up[indexes[index_position]]);
	    else
		wf[index_position]=&(SC->WFS_minus_down[indexes[index_position]]);
		
	}
	else if(flags[index_position]==1)
	{
	    if(spin)
		wf[index_position]=&(SC->WFS_plus_up[indexes[index_position]]);
	    else
		wf[index_position]=&(SC->WFS_plus_down[indexes[index_position]]);
	}
	else if(flags[index_position]==0)
	{
	    if(spin)
		wf[index_position]=ZM->WF0_spin_up[indexes[index_position]];
	    else
		wf[index_position]=ZM->WF0_spin_down[indexes[index_position]];
	}
	else
	    return 0.0;
    }
    for(int count_links=0; count_links<ZM->Plat->potentials_to_use->number_kinetic_links;count_links++)
    {//it is guaranteed that the links are not repeated in potentials
	int Aorbital_count=ZM->Plat->potentials_to_use->kinetic_links_array[count_links].Aindex1;
	int Aorbital_count_delta=ZM->Plat->potentials_to_use->kinetic_links_array[count_links].Aindex2;
	int Borbital_count=ZM->Plat->potentials_to_use->kinetic_links_array[count_links].Bindex1;
	int Borbital_count_delta=ZM->Plat->potentials_to_use->kinetic_links_array[count_links].Bindex2;

	double current_potential=ZM->Plat->potentials_to_use->kinetic_links_array[count_links].potential;
	
	if(Aorbital_count==Aorbital_count_delta || Borbital_count==Borbital_count_delta )
	{
		;
	}
	else
	{
		if( (Aorbital_count==Borbital_count && Aorbital_count_delta==Borbital_count_delta) || (Aorbital_count==Borbital_count_delta && Aorbital_count_delta==Borbital_count))
	    {
	    //squared kinetic energy at one link
	    	complex w[4];
	    	w[0]=wf[0]->WFvalues[Aorbital_count];
    		w[1]=wf[1]->WFvalues[Aorbital_count_delta];
    		w[2]=wf[2]->WFvalues[Aorbital_count+wf[0]->size()/2];
	    	w[3]=wf[3]->WFvalues[Aorbital_count_delta+wf[0]->size()/2];
	    	result=result+2.0*alpha*current_potential*w[0]*(~w[1])*w[2]*(~w[3]);

    		w[0]=wf[0]->WFvalues[Aorbital_count];
	    	w[1]=wf[1]->WFvalues[Aorbital_count_delta];
    		w[2]=wf[2]->WFvalues[Aorbital_count_delta+wf[0]->size()/2];
	    	w[3]=wf[3]->WFvalues[Aorbital_count+wf[0]->size()/2];
	    	result=result+2.0*alpha*current_potential*w[0]*(~w[1])*w[2]*(~w[3]);

	    	w[0]=wf[0]->WFvalues[Aorbital_count_delta];
    		w[1]=wf[1]->WFvalues[Aorbital_count];
    		w[2]=wf[2]->WFvalues[Aorbital_count+wf[0]->size()/2];
	    	w[3]=wf[3]->WFvalues[Aorbital_count_delta+wf[0]->size()/2];
	    	result=result+2.0*alpha*current_potential*w[0]*(~w[1])*w[2]*(~w[3]);

    		w[0]=wf[0]->WFvalues[Aorbital_count_delta];
	    	w[1]=wf[1]->WFvalues[Aorbital_count];
    		w[2]=wf[2]->WFvalues[Aorbital_count_delta+wf[0]->size()/2];
	    	w[3]=wf[3]->WFvalues[Aorbital_count+wf[0]->size()/2];
	    	result=result+2.0*alpha*current_potential*w[0]*(~w[1])*w[2]*(~w[3]);
		}
		else
		{//all other links
	    	complex w[4];
	    	w[0]=wf[0]->WFvalues[Aorbital_count];
    		w[1]=wf[1]->WFvalues[Aorbital_count_delta];
    		w[2]=wf[2]->WFvalues[Borbital_count+wf[0]->size()/2];
	    	w[3]=wf[3]->WFvalues[Borbital_count_delta+wf[0]->size()/2];
	    	result=result+2.0*alpha*current_potential*w[0]*(~w[1])*w[2]*(~w[3]);

    		w[0]=wf[0]->WFvalues[Aorbital_count];
	    	w[1]=wf[1]->WFvalues[Aorbital_count_delta];
    		w[2]=wf[2]->WFvalues[Borbital_count_delta+wf[0]->size()/2];
	    	w[3]=wf[3]->WFvalues[Borbital_count+wf[0]->size()/2];
	    	result=result+2.0*alpha*current_potential*w[0]*(~w[1])*w[2]*(~w[3]);

	    	w[0]=wf[0]->WFvalues[Aorbital_count_delta];
    		w[1]=wf[1]->WFvalues[Aorbital_count];
    		w[2]=wf[2]->WFvalues[Borbital_count+wf[0]->size()/2];
	    	w[3]=wf[3]->WFvalues[Borbital_count_delta+wf[0]->size()/2];
	    	result=result+2.0*alpha*current_potential*w[0]*(~w[1])*w[2]*(~w[3]);

    		w[0]=wf[0]->WFvalues[Aorbital_count_delta];
	    	w[1]=wf[1]->WFvalues[Aorbital_count];
    		w[2]=wf[2]->WFvalues[Borbital_count_delta+wf[0]->size()/2];
	    	w[3]=wf[3]->WFvalues[Borbital_count+wf[0]->size()/2];
	    	result=result+2.0*alpha*current_potential*w[0]*(~w[1])*w[2]*(~w[3]);



	    	w[0]=wf[0]->WFvalues[Borbital_count];
    		w[1]=wf[1]->WFvalues[Borbital_count_delta];
    		w[2]=wf[2]->WFvalues[Aorbital_count+wf[0]->size()/2];
	    	w[3]=wf[3]->WFvalues[Aorbital_count_delta+wf[0]->size()/2];
	    	result=result+2.0*alpha*current_potential*w[0]*(~w[1])*w[2]*(~w[3]);

    		w[0]=wf[0]->WFvalues[Borbital_count];
	    	w[1]=wf[1]->WFvalues[Borbital_count_delta];
    		w[2]=wf[2]->WFvalues[Aorbital_count_delta+wf[0]->size()/2];
	    	w[3]=wf[3]->WFvalues[Aorbital_count+wf[0]->size()/2];
	    	result=result+2.0*alpha*current_potential*w[0]*(~w[1])*w[2]*(~w[3]);

	    	w[0]=wf[0]->WFvalues[Borbital_count_delta];
    		w[1]=wf[1]->WFvalues[Borbital_count];
    		w[2]=wf[2]->WFvalues[Aorbital_count+wf[0]->size()/2];
	    	w[3]=wf[3]->WFvalues[Aorbital_count_delta+wf[0]->size()/2];
	    	result=result+2.0*alpha*current_potential*w[0]*(~w[1])*w[2]*(~w[3]);

    		w[0]=wf[0]->WFvalues[Borbital_count_delta];
	    	w[1]=wf[1]->WFvalues[Borbital_count];
    		w[2]=wf[2]->WFvalues[Aorbital_count_delta+wf[0]->size()/2];
	    	w[3]=wf[3]->WFvalues[Aorbital_count+wf[0]->size()/2];
	    	result=result+2.0*alpha*current_potential*w[0]*(~w[1])*w[2]*(~w[3]);


		}
	}
    }
}
return result;
}

complex C_coefficient_spin_nn(zero_modes* ZM, scattering_states* SC, short int* indexes, signed char* flags, bool spin, double alpha)
{
	int indexes_int[4];
	int flags_int[4];
	for(int i=0;i<=3;i++)
	{
		indexes_int[i]=indexes[i];
		flags_int[i]=flags[i];
	}
	return C_coefficient_spin_nn(ZM, SC,  indexes_int,flags_int, spin, alpha);
}

complex C_coefficient_spin_nn(zero_modes* ZM, scattering_states* SC, int* indexes, int* flags, bool spin, double alpha)
{
    complex result=0.0;
{//charge-charge interactions
    wavefunction* wf[4];
    for(int index_position=0; index_position<4; index_position++)
    {
	
	if(flags[index_position]==-1)
	{
	    if(spin)
		wf[index_position]=&(SC->WFS_minus_up[indexes[index_position]]);
	    else
		wf[index_position]=&(SC->WFS_minus_down[indexes[index_position]]);
		
	}
	else if(flags[index_position]==1)
	{
	    if(spin)
		wf[index_position]=&(SC->WFS_plus_up[indexes[index_position]]);
	    else
		wf[index_position]=&(SC->WFS_plus_down[indexes[index_position]]);
	}
	else if(flags[index_position]==0)
	{
	    if(spin)
		wf[index_position]=ZM->WF0_spin_up[indexes[index_position]];
	    else
		wf[index_position]=ZM->WF0_spin_down[indexes[index_position]];
	}
	else
	    return 0.0;
    }
    for(int count_links=0; count_links<ZM->Plat->potentials_to_use->number_potential_links;count_links++)
    {//it is guaranteed that the links are not repeated in potentials
	int orbital_count=ZM->Plat->potentials_to_use->potential_links_array[count_links].index1;
	int orbital_count_delta=ZM->Plat->potentials_to_use->potential_links_array[count_links].index2;
	double current_potential_Q=ZM->Plat->potentials_to_use->potential_links_array[count_links].potential_Q;
	double current_potential_S=ZM->Plat->potentials_to_use->potential_links_array[count_links].potential_S;
	
	if(orbital_count==orbital_count_delta)
	{
	    complex w[4];
	    if(spin)
	    {
	    	w[0]=wf[0]->WFvalues[orbital_count];
	    	w[1]=wf[1]->WFvalues[orbital_count];
    		w[2]=wf[2]->WFvalues[orbital_count];
	    	w[3]=wf[3]->WFvalues[orbital_count];
	    }
	    else
	    {
	    	w[0]=wf[0]->WFvalues[orbital_count+wf[0]->size()/2];
	    	w[1]=wf[1]->WFvalues[orbital_count+wf[0]->size()/2];
    		w[2]=wf[2]->WFvalues[orbital_count+wf[0]->size()/2];
	    	w[3]=wf[3]->WFvalues[orbital_count+wf[0]->size()/2];
 	   }
	   result=result+0.5*current_potential_Q*w[0]*(~w[1])*w[2]*(~w[3]);
	}
	else
	{
	    complex w[4];
	    if(spin)
	    {
	    	w[0]=wf[0]->WFvalues[orbital_count_delta];
    		w[1]=wf[1]->WFvalues[orbital_count_delta];
    		w[2]=wf[2]->WFvalues[orbital_count];
	    	w[3]=wf[3]->WFvalues[orbital_count];
	    }
	    else
	    {
	    	w[0]=wf[0]->WFvalues[orbital_count_delta+wf[0]->size()/2];
    		w[1]=wf[1]->WFvalues[orbital_count_delta+wf[0]->size()/2];
    		w[2]=wf[2]->WFvalues[orbital_count+wf[0]->size()/2];
	    	w[3]=wf[3]->WFvalues[orbital_count+wf[0]->size()/2];
	    }
	    result=result+0.5*alpha*(current_potential_Q+current_potential_S)*w[0]*(~w[1])*w[2]*(~w[3]);

	    if(spin)
	    {
	    	w[0]=wf[0]->WFvalues[orbital_count];
    		w[1]=wf[1]->WFvalues[orbital_count];
    		w[2]=wf[2]->WFvalues[orbital_count_delta];
	    	w[3]=wf[3]->WFvalues[orbital_count_delta];
	    }
	    else
	    {
	    	w[0]=wf[0]->WFvalues[orbital_count+wf[0]->size()/2];
    		w[1]=wf[1]->WFvalues[orbital_count+wf[0]->size()/2];
    		w[2]=wf[2]->WFvalues[orbital_count_delta+wf[0]->size()/2];
	    	w[3]=wf[3]->WFvalues[orbital_count_delta+wf[0]->size()/2];
	    }
	    result=result+0.5*alpha*(current_potential_Q+current_potential_S)*w[0]*(~w[1])*w[2]*(~w[3]);

    	
	}
    }
}
{//squared kinetic energy interactions
    wavefunction* wf[4];
    for(int index_position=0; index_position<4; index_position++)
    {
	
	if(flags[index_position]==-1)
	{
	    if(spin)
		wf[index_position]=&(SC->WFS_minus_up[indexes[index_position]]);
	    else
		wf[index_position]=&(SC->WFS_minus_down[indexes[index_position]]);
		
	}
	else if(flags[index_position]==1)
	{
	    if(spin)
		wf[index_position]=&(SC->WFS_plus_up[indexes[index_position]]);
	    else
		wf[index_position]=&(SC->WFS_plus_down[indexes[index_position]]);
	}
	else if(flags[index_position]==0)
	{
	    if(spin)
		wf[index_position]=ZM->WF0_spin_up[indexes[index_position]];
	    else
		wf[index_position]=ZM->WF0_spin_down[indexes[index_position]];
	}
	else
	    return 0.0;
    }
    for(int count_links=0; count_links<ZM->Plat->potentials_to_use->number_kinetic_links;count_links++)
    {//it is guaranteed that the links are not repeated in potentials
	int Aorbital_count=ZM->Plat->potentials_to_use->kinetic_links_array[count_links].Aindex1;
	int Aorbital_count_delta=ZM->Plat->potentials_to_use->kinetic_links_array[count_links].Aindex2;
	int Borbital_count=ZM->Plat->potentials_to_use->kinetic_links_array[count_links].Bindex1;
	int Borbital_count_delta=ZM->Plat->potentials_to_use->kinetic_links_array[count_links].Bindex2;

	double current_potential=ZM->Plat->potentials_to_use->kinetic_links_array[count_links].potential;
	
	if(Aorbital_count==Aorbital_count_delta || Borbital_count==Borbital_count_delta )
	{;
	}
	else
	{
		if( (Aorbital_count==Borbital_count && Aorbital_count_delta==Borbital_count_delta) || (Aorbital_count==Borbital_count_delta && Aorbital_count_delta==Borbital_count))
	    {//squared inetic energy at one link
	    	complex w[4];
	    	if(spin)
	    	{
	    		w[0]=wf[0]->WFvalues[Aorbital_count];
    			w[1]=wf[1]->WFvalues[Aorbital_count_delta];
    			w[2]=wf[2]->WFvalues[Aorbital_count_delta];
	    		w[3]=wf[3]->WFvalues[Aorbital_count];
	    	}
	    	else
	    	{
	    		w[0]=wf[0]->WFvalues[Aorbital_count+wf[0]->size()/2];
    			w[1]=wf[1]->WFvalues[Aorbital_count_delta+wf[0]->size()/2];
    			w[2]=wf[2]->WFvalues[Aorbital_count_delta+wf[0]->size()/2];
	    		w[3]=wf[3]->WFvalues[Aorbital_count+wf[0]->size()/2];
	    	}
	    	result=result+alpha*current_potential*w[0]*(~w[1])*w[2]*(~w[3]);

	    	if(spin)
	    	{
	    		w[0]=wf[0]->WFvalues[Aorbital_count_delta];
    			w[1]=wf[1]->WFvalues[Aorbital_count];
    			w[2]=wf[2]->WFvalues[Aorbital_count];
	    		w[3]=wf[3]->WFvalues[Aorbital_count_delta];
	    	}
	    	else
	   	 	{
	    		w[0]=wf[0]->WFvalues[Aorbital_count_delta+wf[0]->size()/2];
    			w[1]=wf[1]->WFvalues[Aorbital_count+wf[0]->size()/2];
    			w[2]=wf[2]->WFvalues[Aorbital_count+wf[0]->size()/2];
	    		w[3]=wf[3]->WFvalues[Aorbital_count_delta+wf[0]->size()/2];
	    	}
	    	result=result+alpha*current_potential*w[0]*(~w[1])*w[2]*(~w[3]);
  		
  			if(spin)
	    	{
	    		w[0]=wf[0]->WFvalues[Aorbital_count];
    			w[1]=wf[1]->WFvalues[Aorbital_count_delta];
    			w[2]=wf[2]->WFvalues[Aorbital_count];
	    		w[3]=wf[3]->WFvalues[Aorbital_count_delta];
	    	}
	    	else
	    	{
	    		w[0]=wf[0]->WFvalues[Aorbital_count+wf[0]->size()/2];
    			w[1]=wf[1]->WFvalues[Aorbital_count_delta+wf[0]->size()/2];
    			w[2]=wf[2]->WFvalues[Aorbital_count+wf[0]->size()/2];
	    		w[3]=wf[3]->WFvalues[Aorbital_count_delta+wf[0]->size()/2];
	    	}
	    	result=result+alpha*current_potential*w[0]*(~w[1])*w[2]*(~w[3]);

	    	if(spin)
	    	{
	    		w[0]=wf[0]->WFvalues[Aorbital_count_delta];
    			w[1]=wf[1]->WFvalues[Aorbital_count];
    			w[2]=wf[2]->WFvalues[Aorbital_count_delta];
	    		w[3]=wf[3]->WFvalues[Aorbital_count];
	    	}
	    	else
	    	{
	    		w[0]=wf[0]->WFvalues[Aorbital_count_delta+wf[0]->size()/2];
    			w[1]=wf[1]->WFvalues[Aorbital_count+wf[0]->size()/2];
    			w[2]=wf[2]->WFvalues[Aorbital_count_delta+wf[0]->size()/2];
	    		w[3]=wf[3]->WFvalues[Aorbital_count+wf[0]->size()/2];
	    	}
	    	result=result+alpha*current_potential*w[0]*(~w[1])*w[2]*(~w[3]);
	    }
	    else
	    {//all other  links
	    	complex w[4];
	    	if(spin)
	    	{
	    		w[0]=wf[0]->WFvalues[Aorbital_count];
    			w[1]=wf[1]->WFvalues[Aorbital_count_delta];
    			w[2]=wf[2]->WFvalues[Borbital_count_delta];
	    		w[3]=wf[3]->WFvalues[Borbital_count];
	    	}
	    	else
	    	{
	    		w[0]=wf[0]->WFvalues[Aorbital_count+wf[0]->size()/2];
    			w[1]=wf[1]->WFvalues[Aorbital_count_delta+wf[0]->size()/2];
    			w[2]=wf[2]->WFvalues[Borbital_count_delta+wf[0]->size()/2];
	    		w[3]=wf[3]->WFvalues[Borbital_count+wf[0]->size()/2];
	    	}
	    	result=result+alpha*current_potential*w[0]*(~w[1])*w[2]*(~w[3]);

	    	if(spin)
	    	{
	    		w[0]=wf[0]->WFvalues[Aorbital_count_delta];
    			w[1]=wf[1]->WFvalues[Aorbital_count];
    			w[2]=wf[2]->WFvalues[Borbital_count];
	    		w[3]=wf[3]->WFvalues[Borbital_count_delta];
	    	}
	    	else
	   	 	{
	    		w[0]=wf[0]->WFvalues[Aorbital_count_delta+wf[0]->size()/2];
    			w[1]=wf[1]->WFvalues[Aorbital_count+wf[0]->size()/2];
    			w[2]=wf[2]->WFvalues[Borbital_count+wf[0]->size()/2];
	    		w[3]=wf[3]->WFvalues[Borbital_count_delta+wf[0]->size()/2];
	    	}
	    	result=result+alpha*current_potential*w[0]*(~w[1])*w[2]*(~w[3]);
  		
  			if(spin)
	    	{
	    		w[0]=wf[0]->WFvalues[Aorbital_count];
    			w[1]=wf[1]->WFvalues[Aorbital_count_delta];
    			w[2]=wf[2]->WFvalues[Borbital_count];
	    		w[3]=wf[3]->WFvalues[Borbital_count_delta];
	    	}
	    	else
	    	{
	    		w[0]=wf[0]->WFvalues[Aorbital_count+wf[0]->size()/2];
    			w[1]=wf[1]->WFvalues[Aorbital_count_delta+wf[0]->size()/2];
    			w[2]=wf[2]->WFvalues[Borbital_count+wf[0]->size()/2];
	    		w[3]=wf[3]->WFvalues[Borbital_count_delta+wf[0]->size()/2];
	    	}
	    	result=result+alpha*current_potential*w[0]*(~w[1])*w[2]*(~w[3]);

	    	if(spin)
	    	{
	    		w[0]=wf[0]->WFvalues[Aorbital_count_delta];
    			w[1]=wf[1]->WFvalues[Aorbital_count];
    			w[2]=wf[2]->WFvalues[Borbital_count_delta];
	    		w[3]=wf[3]->WFvalues[Borbital_count];
	    	}
	    	else
	    	{
	    		w[0]=wf[0]->WFvalues[Aorbital_count_delta+wf[0]->size()/2];
    			w[1]=wf[1]->WFvalues[Aorbital_count+wf[0]->size()/2];
    			w[2]=wf[2]->WFvalues[Borbital_count_delta+wf[0]->size()/2];
	    		w[3]=wf[3]->WFvalues[Borbital_count+wf[0]->size()/2];
	    	}
	    	result=result+alpha*current_potential*w[0]*(~w[1])*w[2]*(~w[3]);


	    	//inverse A<->B order
	    	if(spin)
	    	{
	    		w[0]=wf[0]->WFvalues[Borbital_count];
    			w[1]=wf[1]->WFvalues[Borbital_count_delta];
    			w[2]=wf[2]->WFvalues[Aorbital_count_delta];
	    		w[3]=wf[3]->WFvalues[Aorbital_count];
	    	}
	    	else
	    	{
	    		w[0]=wf[0]->WFvalues[Borbital_count+wf[0]->size()/2];
    			w[1]=wf[1]->WFvalues[Borbital_count_delta+wf[0]->size()/2];
    			w[2]=wf[2]->WFvalues[Aorbital_count_delta+wf[0]->size()/2];
	    		w[3]=wf[3]->WFvalues[Aorbital_count+wf[0]->size()/2];
	    	}
	    	result=result+alpha*current_potential*w[0]*(~w[1])*w[2]*(~w[3]);

	    	if(spin)
	    	{
	    		w[0]=wf[0]->WFvalues[Borbital_count_delta];
    			w[1]=wf[1]->WFvalues[Borbital_count];
    			w[2]=wf[2]->WFvalues[Aorbital_count];
	    		w[3]=wf[3]->WFvalues[Aorbital_count_delta];
	    	}
	    	else
	   	 	{
	    		w[0]=wf[0]->WFvalues[Borbital_count_delta+wf[0]->size()/2];
    			w[1]=wf[1]->WFvalues[Borbital_count+wf[0]->size()/2];
    			w[2]=wf[2]->WFvalues[Aorbital_count+wf[0]->size()/2];
	    		w[3]=wf[3]->WFvalues[Aorbital_count_delta+wf[0]->size()/2];
	    	}
	    	result=result+alpha*current_potential*w[0]*(~w[1])*w[2]*(~w[3]);
  		
  			if(spin)
	    	{
	    		w[0]=wf[0]->WFvalues[Borbital_count];
    			w[1]=wf[1]->WFvalues[Borbital_count_delta];
    			w[2]=wf[2]->WFvalues[Aorbital_count];
	    		w[3]=wf[3]->WFvalues[Aorbital_count_delta];
	    	}
	    	else
	    	{
	    		w[0]=wf[0]->WFvalues[Borbital_count+wf[0]->size()/2];
    			w[1]=wf[1]->WFvalues[Borbital_count_delta+wf[0]->size()/2];
    			w[2]=wf[2]->WFvalues[Aorbital_count+wf[0]->size()/2];
	    		w[3]=wf[3]->WFvalues[Aorbital_count_delta+wf[0]->size()/2];
	    	}
	    	result=result+alpha*current_potential*w[0]*(~w[1])*w[2]*(~w[3]);

	    	if(spin)
	    	{
	    		w[0]=wf[0]->WFvalues[Borbital_count_delta];
    			w[1]=wf[1]->WFvalues[Borbital_count];
    			w[2]=wf[2]->WFvalues[Aorbital_count_delta];
	    		w[3]=wf[3]->WFvalues[Aorbital_count];
	    	}
	    	else
	    	{
	    		w[0]=wf[0]->WFvalues[Borbital_count_delta+wf[0]->size()/2];
    			w[1]=wf[1]->WFvalues[Borbital_count+wf[0]->size()/2];
    			w[2]=wf[2]->WFvalues[Aorbital_count_delta+wf[0]->size()/2];
	    		w[3]=wf[3]->WFvalues[Aorbital_count+wf[0]->size()/2];
	    	}
	    	result=result+alpha*current_potential*w[0]*(~w[1])*w[2]*(~w[3]);

	    }
    	
	}
    }

    

}
return result;
}


complex D_coefficient_spin_nn(zero_modes* ZM, scattering_states* SC, short int* indexes, signed char* flags, bool spin, double alpha)
{
	int indexes_int[2];
	int flags_int[2];
	for(int i=0;i<=1;i++)
	{
		indexes_int[i]=indexes[i];
		flags_int[i]=flags[i];
	}
	return D_coefficient_spin_nn(ZM, SC,  indexes_int,flags_int, spin, alpha);
}

complex D_coefficient_spin_nn(zero_modes* ZM, scattering_states* SC, int* indexes, int* flags, bool spin, double alpha)
{
    complex result=0.0;
{//charge-charge interactions
    wavefunction* wf[2];
    for(int index_position=0; index_position<2; index_position++)
    {
	
	if(flags[index_position]==-1)
	{
	    if(spin)
		wf[index_position]=&(SC->WFS_minus_up[indexes[index_position]]);
	    else
		wf[index_position]=&(SC->WFS_minus_down[indexes[index_position]]);
		
	}
	else if(flags[index_position]==1)
	{
	    if(spin)
		wf[index_position]=&(SC->WFS_plus_up[indexes[index_position]]);
	    else
		wf[index_position]=&(SC->WFS_plus_down[indexes[index_position]]);
	}
	else if(flags[index_position]==0)
	{
	    if(spin)
		wf[index_position]=ZM->WF0_spin_up[indexes[index_position]];
	    else
		wf[index_position]=ZM->WF0_spin_down[indexes[index_position]];
	}
	else
	    return 0.0;
    }
    for(int count_links=0; count_links<ZM->Plat->potentials_to_use->number_potential_links;count_links++)
    {//it is guaranteed that the links are not repeated in potentials
	int orbital_count=ZM->Plat->potentials_to_use->potential_links_array[count_links].index1;
	int orbital_count_delta=ZM->Plat->potentials_to_use->potential_links_array[count_links].index2;
	double current_potential=ZM->Plat->potentials_to_use->potential_links_array[count_links].potential_Q;
	
	if(orbital_count==orbital_count_delta)
	{
	    complex w[2];
	    if(spin)
	    {
	    	w[0]=wf[0]->WFvalues[orbital_count];
	    	w[1]=wf[1]->WFvalues[orbital_count];
	    }
	    else
	    {
	    	w[0]=wf[0]->WFvalues[orbital_count+wf[0]->size()/2];
	    	w[1]=wf[1]->WFvalues[orbital_count+wf[0]->size()/2];
 	   }
	   result=result+current_potential*w[0]*(~w[1]);
	}
	else
	{
	    complex w[4];
	    if(spin)
	    {
	    	w[0]=wf[0]->WFvalues[orbital_count];
	    	w[1]=wf[1]->WFvalues[orbital_count];
	    	w[2]=wf[0]->WFvalues[orbital_count_delta];
    		w[3]=wf[1]->WFvalues[orbital_count_delta];
	    }
	    else
	    {

	    	w[0]=wf[0]->WFvalues[orbital_count+wf[0]->size()/2];
	    	w[1]=wf[1]->WFvalues[orbital_count+wf[0]->size()/2];
	    	w[2]=wf[0]->WFvalues[orbital_count_delta+wf[0]->size()/2];
    		w[3]=wf[1]->WFvalues[orbital_count_delta+wf[0]->size()/2];

	    }
	    result=result+alpha*current_potential*(w[0]*(~w[1])+w[2]*(~w[3]));
  	
	}
    }
}

{//additional two-fermion links
    wavefunction* wf[2];
    for(int index_position=0; index_position<2; index_position++)
    {
	
	if(flags[index_position]==-1)
	{
	    if(spin)
		wf[index_position]=&(SC->WFS_minus_up[indexes[index_position]]);
	    else
		wf[index_position]=&(SC->WFS_minus_down[indexes[index_position]]);
		
	}
	else if(flags[index_position]==1)
	{
	    if(spin)
		wf[index_position]=&(SC->WFS_plus_up[indexes[index_position]]);
	    else
		wf[index_position]=&(SC->WFS_plus_down[indexes[index_position]]);
	}
	else if(flags[index_position]==0)
	{
	    if(spin)
		wf[index_position]=ZM->WF0_spin_up[indexes[index_position]];
	    else
		wf[index_position]=ZM->WF0_spin_down[indexes[index_position]];
	}
	else
	    return 0.0;
    }
    for(int count_links=0; count_links<ZM->Plat->potentials_to_use->number_two_fermion_links;count_links++)
    {//it is guaranteed that the links are not repeated in potentials
	int orbital_count=ZM->Plat->potentials_to_use->two_fermion_links_array[count_links].index1;
	int orbital_count_delta=ZM->Plat->potentials_to_use->two_fermion_links_array[count_links].index2;
	complex current_hopping=ZM->Plat->potentials_to_use->two_fermion_links_array[count_links].hopping;
	
	if(orbital_count==orbital_count_delta)
	{
	    complex w[2];
	    if(spin)
	    {
	    	w[0]=wf[0]->WFvalues[orbital_count];
	    	w[1]=wf[1]->WFvalues[orbital_count];
	    }
	    else
	    {
	    	w[0]=wf[0]->WFvalues[orbital_count+wf[0]->size()/2];
	    	w[1]=wf[1]->WFvalues[orbital_count+wf[0]->size()/2];
 	   }
	   result=result+current_hopping.re*w[0]*(~w[1]);
	}
	else
	{
	    complex w[4];
	    if(spin)
	    {
	    	w[0]=wf[0]->WFvalues[orbital_count];
	    	w[1]=wf[1]->WFvalues[orbital_count_delta];

	    	w[2]=wf[0]->WFvalues[orbital_count_delta];
	    	w[3]=wf[1]->WFvalues[orbital_count];
	    }
	    else
	    {

	    	w[0]=wf[0]->WFvalues[orbital_count+wf[0]->size()/2];
	    	w[1]=wf[1]->WFvalues[orbital_count_delta+wf[0]->size()/2];

	    	w[2]=wf[0]->WFvalues[orbital_count_delta+wf[0]->size()/2];
	    	w[3]=wf[1]->WFvalues[orbital_count+wf[0]->size()/2];
	    }
	    complex im1(0.0,1.0);
	    result=result+alpha*current_hopping.re*(w[0]*(~w[1])+w[2]*(~w[3])) + im1*alpha*current_hopping.im*(w[0]*(~w[1])-w[2]*(~w[3]));
  	
	}
    }


}



{//squared kinetic energy - no addition to two-fermion terms
	return result;
}
}

/*
//for kinetic energy
complex D_coefficient_spin_nn(zero_modes* ZM, scattering_states* SC, int* indexes, int* flags, bool spin, double alpha)
{
    complex result=0.0;
	return result;
}
*/

double charge_onsite_interaction(zero_modes* ZM, scattering_states* SC,int index_zero_mode, double alpha)
{
	    int indexes [4];
	    int flags [4];
	    indexes[0]=index_zero_mode;
	    indexes[1]=index_zero_mode;
	    indexes[2]=index_zero_mode;
	    indexes[3]=index_zero_mode;
	    flags[0]=0;
	    flags[1]=0;
	    flags[2]=0;
	    flags[3]=0;
	    return C_coefficient_nn(ZM, SC, indexes, flags, alpha).re;
}


double charge_nn_interaction(zero_modes* ZM, scattering_states* SC,int index_zero_mode1,int index_zero_mode2, double alpha)
{
	    int indexes [4];
	    int flags [4];
	    indexes[0]=index_zero_mode1;
	    indexes[1]=index_zero_mode1;
	    indexes[2]=index_zero_mode2;
	    indexes[3]=index_zero_mode2;
	    flags[0]=0;
	    flags[1]=0;
	    flags[2]=0;
	    flags[3]=0;
	    int indexes1 [4];
	    int flags1 [4];
	    indexes1[0]=index_zero_mode1;
	    indexes1[1]=index_zero_mode2;
	    indexes1[2]=index_zero_mode2;
	    indexes1[3]=index_zero_mode1;
	    flags1[0]=0;
	    flags1[1]=0;
	    flags1[2]=0;
	    flags1[3]=0;
	    return C_coefficient_nn(ZM, SC, indexes, flags, alpha).re-0.5*(C_coefficient_spin_nn(ZM, SC, indexes1, flags1, true, alpha).re + C_coefficient_spin_nn(ZM, SC, indexes1, flags1, false, alpha).re);
}

complex single_band_Cijkk (zero_modes* ZM, scattering_states* SC, int index_zero_mode1, int index_zero_mode2,double alpha, int band)
{//band==0  - zero modes, -1 - lower band, 1-  upper band
	complex result=0.0;
	int band_limit=0;
	if(band==0)
		band_limit=ZM->number_modes;
	else if(band==-1)
		band_limit=SC->number_modes_minus_up;
	else if(band==1)
		band_limit=SC->number_modes_plus_up;
	else
		return result;

	for(int count_band=0; count_band<band_limit; count_band++)
	{
		int indexes [4];
	    int flags [4];
	    flags[0]=0;
	    flags[1]=0;
	    flags[2]=band;
	    flags[3]=band;
	    ////////////////////////
	    indexes[0]=index_zero_mode1;
	    indexes[1]=index_zero_mode2;
	    indexes[2]=count_band;
	    indexes[3]=count_band;
		complex C_current=C_coefficient_nn(ZM, SC, indexes, flags, alpha);
		result=result+C_current;
	}
	return result;
}
complex single_band_Cikkj (zero_modes* ZM, scattering_states* SC, int index_zero_mode1, int index_zero_mode2,double alpha, int band)
{//band==0  - zero modes, -1 - lower band, 1-  upper band
	complex result=0.0;
	int band_limit=0;
	if(band==0)
		band_limit=ZM->number_modes;
	else if(band==-1)
		band_limit=SC->number_modes_minus_up;
	else if(band==1)
		band_limit=SC->number_modes_plus_up;
	else
		return result;

	for(int count_band=0; count_band<band_limit; count_band++)
	{
		int indexes [4];
	    int flags [4];
	    flags[0]=0;
	    flags[1]=band;
	    flags[2]=band;
	    flags[3]=0;
	    ////////////////////////
	    indexes[0]=index_zero_mode1;
	    indexes[1]=count_band;
	    indexes[2]=count_band;
	    indexes[3]=index_zero_mode2;
		complex C_current=C_coefficient_nn(ZM, SC, indexes, flags, alpha);
		result=result+C_current;
	}
	return result;
}
complex single_band_Ckijk (zero_modes* ZM, scattering_states* SC, int index_zero_mode1, int index_zero_mode2,double alpha, int band)
{//band==0  - zero modes, -1 - lower band, 1-  upper band
	complex result=0.0;
	int band_limit=0;
	if(band==0)
		band_limit=ZM->number_modes;
	else if(band==-1)
		band_limit=SC->number_modes_minus_up;
	else if(band==1)
		band_limit=SC->number_modes_plus_up;
	else
		return result;

	for(int count_band=0; count_band<band_limit; count_band++)
	{
		int indexes [4];
	    int flags [4];
	    flags[0]=band;
	    flags[1]=0;
	    flags[2]=0;
	    flags[3]=band;
	    ////////////////////////
	    indexes[0]=count_band;
	    indexes[1]=index_zero_mode1;
	    indexes[2]=index_zero_mode2;
	    indexes[3]=count_band;
		complex C_current=C_coefficient_nn(ZM, SC, indexes, flags, alpha);
		result=result+C_current;
	}
	return result;
}


////////////////////////////////
////////////////////////////////
////////////////////////////////
////////////////////////////////
////////////////////////////////

complex single_band_spin_Cijkk (zero_modes* ZM, scattering_states* SC, int index_zero_mode1, int index_zero_mode2,double alpha, int band, bool spin)
{//band==0  - zero modes, -1 - lower band, 1-  upper band
	complex result=0.0;
	int band_limit=0;
	if(band==0)
		band_limit=ZM->number_modes;
	else if(band==-1)
		band_limit=SC->number_modes_minus_up;
	else if(band==1)
		band_limit=SC->number_modes_plus_up;
	else
		return result;

	for(int count_band=0; count_band<band_limit; count_band++)
	{
		int indexes [4];
	    int flags [4];
	    flags[0]=0;
	    flags[1]=0;
	    flags[2]=band;
	    flags[3]=band;
	    ////////////////////////
	    indexes[0]=index_zero_mode1;
	    indexes[1]=index_zero_mode2;
	    indexes[2]=count_band;
	    indexes[3]=count_band;
		complex C_current=C_coefficient_spin_nn(ZM, SC, indexes, flags, spin, alpha);
		result=result+C_current;
	}
	return result;
}
complex single_band_spin_Cikkj (zero_modes* ZM, scattering_states* SC, int index_zero_mode1, int index_zero_mode2,double alpha, int band, bool spin)
{//band==0  - zero modes, -1 - lower band, 1-  upper band
	complex result=0.0;
	int band_limit=0;
	if(band==0)
		band_limit=ZM->number_modes;
	else if(band==-1)
		band_limit=SC->number_modes_minus_up;
	else if(band==1)
		band_limit=SC->number_modes_plus_up;
	else
		return result;

	for(int count_band=0; count_band<band_limit; count_band++)
	{
		int indexes [4];
	    int flags [4];
	    flags[0]=0;
	    flags[1]=band;
	    flags[2]=band;
	    flags[3]=0;
	    ////////////////////////
	    indexes[0]=index_zero_mode1;
	    indexes[1]=count_band;
	    indexes[2]=count_band;
	    indexes[3]=index_zero_mode2;
		complex C_current=C_coefficient_spin_nn(ZM, SC, indexes, flags, spin, alpha);
		result=result+C_current;
	}
	return result;
}
complex single_band_spin_Ckijk (zero_modes* ZM, scattering_states* SC, int index_zero_mode1, int index_zero_mode2,double alpha, int band, bool spin)
{//band==0  - zero modes, -1 - lower band, 1-  upper band
	complex result=0.0;
	int band_limit=0;
	if(band==0)
		band_limit=ZM->number_modes;
	else if(band==-1)
		band_limit=SC->number_modes_minus_up;
	else if(band==1)
		band_limit=SC->number_modes_plus_up;
	else
		return result;

	for(int count_band=0; count_band<band_limit; count_band++)
	{
		int indexes [4];
	    int flags [4];
	    flags[0]=band;
	    flags[1]=0;
	    flags[2]=0;
	    flags[3]=band;
	    ////////////////////////
	    indexes[0]=count_band;
	    indexes[1]=index_zero_mode1;
	    indexes[2]=index_zero_mode2;
	    indexes[3]=count_band;
		complex C_current=C_coefficient_spin_nn(ZM, SC, indexes, flags, spin, alpha);
		result=result+C_current;
	}
	return result;
}



void normalization_check(zero_modes* ZM, scattering_states* SC, bool spin, int index_orbital_without_spin, double* norm_lower, double* norm_upper, double* norm_zero)
{ 
	*norm_lower=0.0;
	*norm_upper=0.0;
	*norm_zero=0.0;

	int band_limit=0;
	if(spin)
		band_limit=SC->number_modes_minus_up;
	else
		band_limit=SC->number_modes_minus_down;
	for(int wf_count=0; wf_count<band_limit;wf_count++)
	{
		if(spin)
			*norm_lower+=fabs2(SC->WFS_minus_up[wf_count].WFvalues[index_orbital_without_spin]);
		else
			*norm_lower+=fabs2(SC->WFS_minus_down[wf_count].WFvalues[index_orbital_without_spin+SC->WFS_minus_down[wf_count].size()/2]);
	}

	if(spin)
		band_limit=SC->number_modes_plus_up;
	else
		band_limit=SC->number_modes_plus_down;
	for(int wf_count=0; wf_count<band_limit;wf_count++)
	{
		if(spin)
			*norm_upper+=fabs2(SC->WFS_plus_up[wf_count].WFvalues[index_orbital_without_spin]);
		else
			*norm_upper+=fabs2(SC->WFS_plus_down[wf_count].WFvalues[index_orbital_without_spin+SC->WFS_plus_down[wf_count].size()/2]);
	}

	band_limit=ZM->number_modes;
	for(int wf_count=0; wf_count<band_limit;wf_count++)
	{
		if(spin)
			*norm_zero+=fabs2(ZM->WF0_spin_up[wf_count]->WFvalues[index_orbital_without_spin]);
		else
			*norm_zero+=fabs2(ZM->WF0_spin_down[wf_count]->WFvalues[index_orbital_without_spin+ZM->WF0_spin_down[wf_count]->size()/2]);
	}




}


void average_onsite_nn_interaction(zero_modes* ZM, scattering_states* SC,double alpha, double* onsite, double* nn_interaction)
{
		int indexes [4];
	    int flags [4];
	    flags[0]=0;
	    flags[1]=0;
	    flags[2]=0;
	    flags[3]=0;
	    *onsite=0.0;
	    ////////////////////////
	    for(int index_zero_mode=0; index_zero_mode<ZM->number_modes;index_zero_mode++)
	    {
	    	indexes[0]=index_zero_mode;
	    	indexes[1]=index_zero_mode;
	    	indexes[2]=index_zero_mode;
	    	indexes[3]=index_zero_mode;
	    	*onsite+=(C_coefficient_nn(ZM, SC, indexes, flags, alpha)).re;
	    }
	    *onsite/=(double)(ZM->number_modes);
	    *nn_interaction=0.0;
	    int count=0;
	    for(int index_zero_mode1=0; index_zero_mode1<ZM->number_modes;index_zero_mode1++)
	    for(int index_zero_mode2=index_zero_mode1+1; index_zero_mode2<ZM->number_modes;index_zero_mode2++)
	    {
	    	indexes[0]=index_zero_mode1;
	    	indexes[1]=index_zero_mode1;
	    	indexes[2]=index_zero_mode2;
	    	indexes[3]=index_zero_mode2;
	    	*nn_interaction+=(C_coefficient_nn(ZM, SC, indexes, flags, alpha)).re;
	    	indexes[0]=index_zero_mode1;
	    	indexes[1]=index_zero_mode2;
	    	indexes[2]=index_zero_mode2;
	    	indexes[3]=index_zero_mode1;
	    	*nn_interaction-=0.5*(C_coefficient_spin_nn(ZM, SC, indexes, flags, true, alpha).re + C_coefficient_spin_nn(ZM, SC, indexes, flags, false, alpha).re);
	    	count++;
	    }
	    *nn_interaction/=(double)count;
}




//computes all flat band terms and puts them into results array
//the content of the results array (see notes):
/*
0- tilde C_iiii

1- tilde C_iijj 
2- C_spinup_iijj
3- C_spindown_iijj

4- tilde C_ijji
5- C_spinup_ijjj
6- C_spindpwn_ijji

7- tilde C_iiij
8- C_spinup_iiij
9- C_spindown_iiij
10- tilde C_jjji
11- C_spinup_jjji
12- C_spindown_jjji

13- tilde C_ijkk
14- C_spinup_ijkk
15- C_spindown_ijkk

16- tilde C_ikkj
17- C_spinup_ikkj
18- C_spindown_ikkj

19- onsite charge-charge interaction (written as n_spinup n_spindown)
20- nn charge-charge interaction (nn interaction is written as sum over pairs of sites, thus no 1/2 in front of it)
21- effective onsite charge-charge interaction
22- effective frustrated spin-spin coupling
23- effective non-frustrated XX-YY spin-spin coupling
24- effective non-frustrated ZZ spin-spin coupling
*/
void flat_band_terms(zero_modes* ZM, scattering_states* SC, int index_zero_mode1, int index_zero_mode2, int index_zero_mode3,double alpha, complex* results)
{
		int indexes [4];
	    int flags [4];
	    flags[0]=0;
	    flags[1]=0;
	    flags[2]=0;
	    flags[3]=0;
	    ////////////////////////
	    indexes[0]=index_zero_mode1;
	    indexes[1]=index_zero_mode1;
	    indexes[2]=index_zero_mode1;
	    indexes[3]=index_zero_mode1;
	    results[0]=C_coefficient_nn(ZM, SC, indexes, flags, alpha);
	    indexes[0]=index_zero_mode2;
	    indexes[1]=index_zero_mode2;
	    indexes[2]=index_zero_mode2;
	    indexes[3]=index_zero_mode2;
	    results[0]=results[0]+C_coefficient_nn(ZM, SC, indexes, flags, alpha);
	    results[0]=0.5*results[0];

	  

	    ////////////////////////
	    indexes[0]=index_zero_mode1;
	    indexes[1]=index_zero_mode1;
	    indexes[2]=index_zero_mode2;
	    indexes[3]=index_zero_mode2;
	    results[1]=C_coefficient_nn(ZM, SC, indexes, flags, alpha);
	   	////////////////////////
	    indexes[0]=index_zero_mode1;
	    indexes[1]=index_zero_mode1;
	    indexes[2]=index_zero_mode2;
	    indexes[3]=index_zero_mode2;
	    results[2]=C_coefficient_spin_nn(ZM, SC, indexes, flags, true, alpha);
	    ////////////////////////
	    indexes[0]=index_zero_mode1;
	    indexes[1]=index_zero_mode1;
	    indexes[2]=index_zero_mode2;
	    indexes[3]=index_zero_mode2;
	    results[3]=C_coefficient_spin_nn(ZM, SC, indexes, flags, false, alpha);



	    ////////////////////////
	    indexes[0]=index_zero_mode1;
	    indexes[1]=index_zero_mode2;
	    indexes[2]=index_zero_mode2;
	    indexes[3]=index_zero_mode1;
	    results[4]=C_coefficient_nn(ZM, SC, indexes, flags, alpha);
	   	////////////////////////
	    indexes[0]=index_zero_mode1;
	    indexes[1]=index_zero_mode2;
	    indexes[2]=index_zero_mode2;
	    indexes[3]=index_zero_mode1;
	    results[5]=C_coefficient_spin_nn(ZM, SC, indexes, flags, true, alpha);
	    ////////////////////////
	    indexes[0]=index_zero_mode1;
	    indexes[1]=index_zero_mode2;
	    indexes[2]=index_zero_mode2;
	    indexes[3]=index_zero_mode1;
	    results[6]=C_coefficient_spin_nn(ZM, SC, indexes, flags, false, alpha);



	    ////////////////////////
	    indexes[0]=index_zero_mode1;
	    indexes[1]=index_zero_mode1;
	    indexes[2]=index_zero_mode1;
	    indexes[3]=index_zero_mode2;
	    results[7]=C_coefficient_nn(ZM, SC, indexes, flags, alpha);
	   	////////////////////////
	    indexes[0]=index_zero_mode1;
	    indexes[1]=index_zero_mode1;
	    indexes[2]=index_zero_mode1;
	    indexes[3]=index_zero_mode2;
	    results[8]=C_coefficient_spin_nn(ZM, SC, indexes, flags, true, alpha);
	    ////////////////////////
	    indexes[0]=index_zero_mode1;
	    indexes[1]=index_zero_mode1;
	    indexes[2]=index_zero_mode1;
	    indexes[3]=index_zero_mode2;
	    results[9]=C_coefficient_spin_nn(ZM, SC, indexes, flags, false, alpha);
	           ////////////////////////
	    indexes[0]=index_zero_mode2;
	    indexes[1]=index_zero_mode2;
	    indexes[2]=index_zero_mode2;
	    indexes[3]=index_zero_mode1;
	    results[10]=C_coefficient_nn(ZM, SC, indexes, flags, alpha);
	   	////////////////////////
	    indexes[0]=index_zero_mode2;
	    indexes[1]=index_zero_mode2;
	    indexes[2]=index_zero_mode2;
	    indexes[3]=index_zero_mode1;
	    results[11]=C_coefficient_spin_nn(ZM, SC, indexes, flags, true, alpha);
	    ////////////////////////
	    indexes[0]=index_zero_mode2;
	    indexes[1]=index_zero_mode2;
	    indexes[2]=index_zero_mode2;
	    indexes[3]=index_zero_mode1;
	    results[12]=C_coefficient_spin_nn(ZM, SC, indexes, flags, false, alpha);


	    ////////////////////////
	    indexes[0]=index_zero_mode1;
	    indexes[1]=index_zero_mode2;
	    indexes[2]=index_zero_mode3;
	    indexes[3]=index_zero_mode3;
	    results[13]=C_coefficient_nn(ZM, SC, indexes, flags, alpha);
	   	////////////////////////
	    indexes[0]=index_zero_mode1;
	    indexes[1]=index_zero_mode2;
	    indexes[2]=index_zero_mode3;
	    indexes[3]=index_zero_mode3;
	    results[14]=C_coefficient_spin_nn(ZM, SC, indexes, flags, true, alpha);
	    ////////////////////////
	    indexes[0]=index_zero_mode1;
	    indexes[1]=index_zero_mode2;
	    indexes[2]=index_zero_mode3;
	    indexes[3]=index_zero_mode3;
	    results[15]=C_coefficient_spin_nn(ZM, SC, indexes, flags, false, alpha);


	    ////////////////////////
	    indexes[0]=index_zero_mode1;
	    indexes[1]=index_zero_mode3;
	    indexes[2]=index_zero_mode3;
	    indexes[3]=index_zero_mode2;
	    results[16]=C_coefficient_nn(ZM, SC, indexes, flags, alpha);
	   	////////////////////////
	    indexes[0]=index_zero_mode1;
	    indexes[1]=index_zero_mode3;
	    indexes[2]=index_zero_mode3;
	    indexes[3]=index_zero_mode2;
	    results[17]=C_coefficient_spin_nn(ZM, SC, indexes, flags, true, alpha);
	    ////////////////////////
	    indexes[0]=index_zero_mode1;
	    indexes[1]=index_zero_mode3;
	    indexes[2]=index_zero_mode3;
	    indexes[3]=index_zero_mode2;
	    results[18]=C_coefficient_spin_nn(ZM, SC, indexes, flags, false, alpha);



	    //additional terms in effective frustrated spinspin coupling if number of defects id larger than 3)
	    double additionSS;
	    if(index_zero_mode3==index_zero_mode1 || index_zero_mode3==index_zero_mode2)
	    	additionSS=0.0;
	    else
	    	additionSS=fabs2(results[17]);
	    
	    if(ZM->number_modes>3)
	    {
	    	for(int index_mode=0;index_mode<ZM->number_modes;index_mode++)
	    	{
	    		if(index_mode==index_zero_mode1 || index_mode==index_zero_mode2 || index_mode==index_zero_mode3)
	    			continue;
	    		else
	    		{
	    			indexes[0]=index_zero_mode1;
	    			indexes[1]=index_mode;
	    			indexes[2]=index_mode;
	    			indexes[3]=index_zero_mode2;
	    			additionSS=additionSS+fabs2(C_coefficient_spin_nn(ZM, SC, indexes, flags, true, alpha));
	    		}

	    	}
	    }


	    results[19]=results[0];
	    results[20]=results[1]-0.5*(results[4]);
	    results[21]=results[19]-results[20];
	    results[22]=4.0*(fabs2(results[8]-results[11])+additionSS)/results[21];
	    results[23]=-2.0*results[4];
	    results[24]=-2.0*(results[5]+results[6]);
}

complex zero_modes_triple_interaction(zero_modes* ZM, scattering_states* SC,int index_zero_mode1,int index_zero_mode2, int index_zero_mode3, double alpha)
{
	int indexes [4];
	int flags [4];
	flags[0]=0;
	flags[1]=0;
	flags[2]=0;
	flags[3]=0;
	////////////////////////
	indexes[0]=index_zero_mode1;
	indexes[1]=index_zero_mode1;
	indexes[2]=index_zero_mode2;
	indexes[3]=index_zero_mode3;
	    
	return C_coefficient_nn(ZM, SC, indexes, flags, alpha);
}


double flatband_optimization(zero_modes* ZM, scattering_states* SC,int index_zero_mode1,int index_zero_mode2, int index_zero_mode3, double alpha)
{//ratio of frustrated coupling to non-frustrated coupling (for maximization of this ratio)
	complex results1[25];
	complex results2[25];
	complex results3[25];
	flat_band_terms(ZM,  SC,  index_zero_mode1, index_zero_mode2,  index_zero_mode3, alpha, results1);
	flat_band_terms(ZM,  SC,  index_zero_mode2, index_zero_mode3,  index_zero_mode1, alpha, results2);
	flat_band_terms(ZM,  SC,  index_zero_mode3, index_zero_mode1,  index_zero_mode2, alpha, results3);

	
	//return   results[0].re/fabs(results[22].re+0.5*(results[23].re+results[24].re));
	return    ( (results1[22].re+0.5*(results1[23].re+results1[24].re)) +  (results2[22].re+0.5*(results2[23].re+results2[24].re)) + (results3[22].re+0.5*(results3[23].re+results3[24].re)) )/3.0;
	//return  -0.3*(results1[21].re + results2[21].re + results3[21].re);
}





