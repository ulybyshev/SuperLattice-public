#include "wavefunction.h"

wavefunction::wavefunction(general_lattice* Plat_in, int wavefunction_index)
{
	if(Plat_in==NULL)
	{
	    Plat=NULL;
	    WFvalues=new complex[1];
	}   
	else
	{ 
    	    Plat=Plat_in;
	    WFvalues=new complex[2*Plat->total_number_orbitals];
	    //import of values of wavefunction
    	    
	    for(int orbital_count=0;orbital_count<Plat->total_number_orbitals;orbital_count++)
	    {
			complex spin_up_component=0.0;
			complex spin_down_component=0.0;

			int spin_up_index=Plat->array_of_spin_orbitals[orbital_count].index_inside_lattice;
			int spin_down_index=Plat->array_of_spin_orbitals[orbital_count+Plat->total_number_orbitals].index_inside_lattice;

    		if(!Plat->array_of_spin_orbitals[orbital_count].vacancy && wavefunction_index>=0)
    		{
		    	int level_count=wavefunction_index;
		    	int hamiltonian_count=Plat->array_of_spin_orbitals[orbital_count].index_inside_Hamiltonian;
		    	spin_up_component=complex(GSL_REAL(gsl_matrix_complex_get(Plat->wavefunctions,hamiltonian_count,level_count)), GSL_IMAG(gsl_matrix_complex_get(Plat->wavefunctions,hamiltonian_count,level_count)) );
		    	spin_down_component=complex(GSL_REAL(gsl_matrix_complex_get(Plat->wavefunctions,hamiltonian_count+Plat->total_number_orbitals-Plat->number_vacancies,level_count)), GSL_IMAG(gsl_matrix_complex_get(Plat->wavefunctions,hamiltonian_count+Plat->total_number_orbitals-Plat->number_vacancies,level_count)) );

			}
	    	WFvalues[spin_up_index]=spin_up_component;
			WFvalues[spin_down_index]=spin_down_component;
	    }
	}
}

void wavefunction::format(general_lattice* Plat_in, int wavefunction_index)
{
	if(Plat_in!=NULL)
	{ 
	    delete[]WFvalues;
    	    Plat=Plat_in;
	    WFvalues=new complex[2*Plat->total_number_orbitals];
	    //import of values of wavefunction
    	    
	    for(int orbital_count=0;orbital_count<Plat->total_number_orbitals;orbital_count++)
	    {
			complex spin_up_component=0.0;
			complex spin_down_component=0.0;

			int spin_up_index=Plat->array_of_spin_orbitals[orbital_count].index_inside_lattice;
			int spin_down_index=Plat->array_of_spin_orbitals[orbital_count+Plat->total_number_orbitals].index_inside_lattice;

    		if(!Plat->array_of_spin_orbitals[orbital_count].vacancy && wavefunction_index>=0)
    		{
		    	int level_count=wavefunction_index;
		    	int hamiltonian_count=Plat->array_of_spin_orbitals[orbital_count].index_inside_Hamiltonian;
		    	spin_up_component=complex(GSL_REAL(gsl_matrix_complex_get(Plat->wavefunctions,hamiltonian_count,level_count)), GSL_IMAG(gsl_matrix_complex_get(Plat->wavefunctions,hamiltonian_count,level_count)) );
		    	spin_down_component=complex(GSL_REAL(gsl_matrix_complex_get(Plat->wavefunctions,hamiltonian_count+Plat->total_number_orbitals-Plat->number_vacancies,level_count)), GSL_IMAG(gsl_matrix_complex_get(Plat->wavefunctions,hamiltonian_count+Plat->total_number_orbitals-Plat->number_vacancies,level_count)) );

			}
	        WFvalues[spin_up_index]=spin_up_component;
			WFvalues[spin_down_index]=spin_down_component;
	    }
	}
}


wavefunction::~wavefunction()
{
        delete[] WFvalues;
}

int wavefunction::size()
{
    return 2*Plat->total_number_orbitals;
}


void wavefunction::wavefunction_output (FILE* file_out)
{
    fprintf(file_out, "#cartX\tcartY\tcartZ\tWF1_spin_up_mod\tWF1_spin_up_phase\tWF1_spin_down_mod\tWF1_spin_down_phase\n");
    	    
    for(int orbital_count=0;orbital_count<Plat->total_number_orbitals;orbital_count++)
    {
    	fprintf(file_out,"%.15le\t%.15le\t%.15le\t", 
    	    Plat->array_of_spin_orbitals[orbital_count].cart_x, Plat->array_of_spin_orbitals[orbital_count].cart_y,
    	    Plat->array_of_spin_orbitals[orbital_count].cart_z);fflush(file_out);

	int spin_up_index=Plat->array_of_spin_orbitals[orbital_count].index_inside_lattice;
	int spin_down_index=Plat->array_of_spin_orbitals[orbital_count+Plat->total_number_orbitals].index_inside_lattice;
	complex spin_up_component=WFvalues[spin_up_index];
	complex spin_down_component=WFvalues[spin_down_index];

	fprintf(file_out,"%.15le\t%.15le\t%.15le\t%.15le\t",fabs(spin_up_component),phase(spin_up_component),fabs(spin_down_component),phase(spin_down_component));
	fprintf(file_out, "\n");fflush(file_out);
    }
}


double wavefunction::spin_up_modulus()
{
    double result=0.0;
    for(int orbital_count=0;orbital_count<2*Plat->total_number_orbitals;orbital_count++)
    {
	if(Plat->array_of_spin_orbitals[orbital_count].spin)
	    result+=fabs(WFvalues[Plat->array_of_spin_orbitals[orbital_count].index_inside_lattice])*fabs(WFvalues[Plat->array_of_spin_orbitals[orbital_count].index_inside_lattice]);
    }
    return result;
}

double wavefunction::spin_down_modulus()
{
    double result=0.0;
    for(int orbital_count=0;orbital_count<2*Plat->total_number_orbitals;orbital_count++)
    {
	if(!Plat->array_of_spin_orbitals[orbital_count].spin)
	    result+=fabs(WFvalues[Plat->array_of_spin_orbitals[orbital_count].index_inside_lattice])*fabs(WFvalues[Plat->array_of_spin_orbitals[orbital_count].index_inside_lattice]);
    }
    return result;
}

int wavefunction::define_spin()
{
    if(spin_up_modulus()>spin_down_modulus())
    {
	if(spin_down_modulus()/spin_up_modulus()<spin_threshold)
	 return 1;
    } 
    if(spin_up_modulus()<spin_down_modulus())
    {	
	if(spin_up_modulus()/spin_down_modulus()<spin_threshold)
	     return -1;
    }
    
    return 0;
}


cartesian_3d wavefunction::max_coordinate()
{
	cartesian_3d result;
	result.cart_x=0.0;
	result.cart_y=0.0;
	result.cart_z=0.0;
	double density_max=0.0;
	for(int orbital_count=0;orbital_count<2*Plat->total_number_orbitals;orbital_count++)
    {
    	double density_current=fabs2(WFvalues[Plat->array_of_spin_orbitals[orbital_count].index_inside_lattice]);
    	if(density_current>density_max)
    	{
    		result.cart_x=Plat->array_of_spin_orbitals[orbital_count].cart_x;
    		result.cart_y=Plat->array_of_spin_orbitals[orbital_count].cart_y;
    		result.cart_z=Plat->array_of_spin_orbitals[orbital_count].cart_z;
    		density_max=density_current;
    	}
    }
    return result;
}


cartesian_3d wavefunction::center_coordinate(bool compensate_boundary)
{
	cartesian_3d reference_point=this->max_coordinate();
	cartesian_3d result;
	result.cart_x=0.0;
	result.cart_y=0.0;
	result.cart_z=0.0;
	double norm_check=0.0;
	for(int orbital_count=0;orbital_count<2*Plat->total_number_orbitals;orbital_count++)
    {
    	double density_current=fabs2(WFvalues[Plat->array_of_spin_orbitals[orbital_count].index_inside_lattice]);
    	norm_check+=density_current;

    	cartesian_3d point_current;
		point_current.cart_x=Plat->array_of_spin_orbitals[orbital_count].cart_x;
    	point_current.cart_y=Plat->array_of_spin_orbitals[orbital_count].cart_y;
    	point_current.cart_z=Plat->array_of_spin_orbitals[orbital_count].cart_z;
    	if(compensate_boundary)
    		point_current=closest_copy(reference_point, point_current, Plat);

    	result.cart_x+=density_current*point_current.cart_x;
    	result.cart_y+=density_current*point_current.cart_y;
    	result.cart_z+=density_current*point_current.cart_z;
    }
    result.cart_x/=norm_check;
	result.cart_y/=norm_check;
	result.cart_z/=norm_check;
	return result;
}

double wavefunction::spatial_dispersion(bool compensate_boundary)
{
	cartesian_3d center=this->center_coordinate();
	double result=0.0, norm_check=0.0;
	for(int orbital_count=0;orbital_count<2*Plat->total_number_orbitals;orbital_count++)
    {
    	double density_current=fabs2(WFvalues[Plat->array_of_spin_orbitals[orbital_count].index_inside_lattice]);
    	norm_check+=density_current;
 		
 		cartesian_3d point_current;
		point_current.cart_x=Plat->array_of_spin_orbitals[orbital_count].cart_x;
    	point_current.cart_y=Plat->array_of_spin_orbitals[orbital_count].cart_y;
    	point_current.cart_z=Plat->array_of_spin_orbitals[orbital_count].cart_z;
    	if(compensate_boundary)
    		point_current=closest_copy(center, point_current, Plat);

    	cartesian_3d distance;
      	distance.cart_x=(point_current.cart_x-center.cart_x);
     	distance.cart_y=(point_current.cart_y-center.cart_y);
    	distance.cart_z=(point_current.cart_z-center.cart_z);
    	result+=fabs2(distance)*density_current;
    }
    result/=norm_check;
    return result;
}
double wavefunction::sum_squared_imaginary_parts()
{
	double result=0.0;
	for(int orbital_count=0;orbital_count<2*Plat->total_number_orbitals;orbital_count++)
    {
    	double im_value=WFvalues[Plat->array_of_spin_orbitals[orbital_count].index_inside_lattice].im;
    	result+=im_value*im_value;
    }
    return result;
}

complex scalar_product (wavefunction* WF_left, wavefunction* WF_right)
{
	if(WF_left->size()!= WF_right->size())
		return complex(0.0,0.0);
	else
	{
		complex result=0.0;
		for(int count_orbitals=0;count_orbitals<WF_left->size();count_orbitals++)
		{
			result=result+ (~WF_left->WFvalues[count_orbitals]* WF_right->WFvalues[count_orbitals]);
		}
		return result;
	}
}




