#include "QMC/qmc_lattice.h"



template double qmc_lattice<double, double>::local_proposal_field(field_type field_for_update, int time_index, int space_index);
template double qmc_lattice<complex, complex>::local_proposal_field(field_type field_for_update, int time_index, int space_index);



template <typename cont_field_type1, typename cont_field_type2>
double qmc_lattice<cont_field_type1, cont_field_type2>::local_proposal_field (field_type field_for_update, int time_index, int space_index)
{
	if(time_index<this->Nt && time_index>=0 && space_index>=0)
	{
   	switch (field_for_update)
    {
		case field_type::discrete_field: 
		{
			if(space_index<this->N_discrete_fields)
			{
//first we define which of the last tree variants 
		    	double factor_choice=gsl_rng_uniform(this->mtrand);
				double z_local=0.0;
				double partial_z_local[4];
				for(int local_field=0; local_field<4; local_field++)
				{
					z_local=z_local+gamma_d[local_field]*exp(ksi_d[local_field]*discrete_field_factor[space_index].re);
					partial_z_local[local_field]=z_local;
				}
				for(int local_field=0; local_field<4; local_field++)
				{
					partial_z_local[local_field]/=z_local;
				}//control:partial_z_local[3]==1
				if(factor_choice<partial_z_local[0])
					discrete_field_new[time_index][space_index]=0;
				else if(factor_choice<partial_z_local[1])
					discrete_field_new[time_index][space_index]=1;
				else if(factor_choice<partial_z_local[2])
					discrete_field_new[time_index][space_index]=2;
				else 
					discrete_field_new[time_index][space_index]=3;

				return exp(delta_bosonic_action(field_for_update, time_index, space_index).re);
	    	}
	    	break;
		} 
		case field_type::continuous_eigenvalues: 
		{//gaussian distribution with dispersion 1 around old value of the field
			if(space_index<this->N_cont1_fields)
			{				
				if constexpr (std::is_same<cont_field_type1, complex>::value)
				{//update both real and imaginary time value; only simple Gaussian update
					cont_field_type1 old_field=cont1_field[time_index][space_index];
					double number1=gsl_rng_uniform(this->mtrand);
					double number2=gsl_rng_uniform(this->mtrand);
					double gauss_number_re=cos(2.0*my_pi*number1)*sqrt(-2.0*log(number2));
					double gauss_number_im=0.0;//for now, we do not have any updates of imaginary part of the fields
					complex new_field (old_field.re + gauss_number_re, old_field.im + gauss_number_im);
					cont1_field_new[time_index][space_index]=new_field;
					return 1.0;
				}
				else
				{//here we take into account bosonic action for the update
					double number1=gsl_rng_uniform(this->mtrand);
					double number2=gsl_rng_uniform(this->mtrand);
					cont_field_type1 gauss_number=cos(2.0*my_pi*number1)*sqrt(-2.0*log(number2));
					cont1_field_new[time_index][space_index]=gauss_number+cont1_field_factor[space_index].re;
					return exp(delta_bosonic_action(field_for_update, time_index, space_index).re);
				}
			}
	    	break;
		} 
		case field_type::continuous_matrix: 
		{//gaussian distribution with dispersion 1 around old value of the field
		if(space_index<this->N_cont2_fields)
		{
			if constexpr (std::is_same<cont_field_type1, complex>::value)
			{
				//update both real and imaginary time value
				cont_field_type2 old_field=cont2_field[time_index][space_index];
				double number1=gsl_rng_uniform(this->mtrand);
				double number2=gsl_rng_uniform(this->mtrand);
				double gauss_number_re=cos(2.0*my_pi*number1)*sqrt(-2.0*log(number2));
				double gauss_number_im=0.0;//for now, we do not have any updates of imaginary part of the fields
				complex new_field (old_field.re + gauss_number_re, old_field.im + gauss_number_im);
				cont2_field_new[time_index][space_index]=new_field;
				return 1.0;
			}
			else
			{
				bool flag_gaussian_update=false;
				if(N_cont2_fields==bosonic_action_matrix.size && (bosonic_action_matrix.get_element(space_index, space_index).re)>_tolerance_zero_potential)
				{
					flag_gaussian_update=false;
				}
				else
				{
					flag_gaussian_update=true;
				}
			

				if(flag_gaussian_update)
				{
					cont_field_type2 old_field=cont2_field[time_index][space_index];
					double number1=gsl_rng_uniform(this->mtrand);
					double number2=gsl_rng_uniform(this->mtrand);
					double gauss_number=cos(2.0*my_pi*number1)*sqrt(-2.0*log(number2));
					cont2_field_new[time_index][space_index]=old_field+gauss_number;
					return 1.0;
				}
				else
				{
					double number1=gsl_rng_uniform(this->mtrand);
					double number2=gsl_rng_uniform(this->mtrand);
					cont_field_type2 gauss_number=cos(2.0*my_pi*number1)*sqrt(-2.0*log(number2));
					double dispersion=1.0/sqrt(bosonic_action_matrix.get_element(space_index, space_index).re);
					double shift=cont2_field_factor[space_index].re;

					
					int number_parallel_threads_local=preferrable_number_threads_linalg(N_cont2_fields, 1);

					if(number_parallel_threads_local==1)
					{
						for(int field_index=0; field_index<N_cont2_fields; field_index++)
						{
							if(field_index==space_index)
								continue;
							shift-=0.5*(bosonic_action_matrix.get_element(space_index, field_index).re + bosonic_action_matrix.get_element(field_index, space_index).re)*
								cont2_field[time_index][field_index];	
						}
					}
					else
					{
						#ifdef __OPENMP_USAGE
						double local_shift=0.0;
						#pragma omp parallel for num_threads(number_parallel_threads_local) schedule(guided) reduction(+:local_shift)
						for(int field_index=0; field_index<N_cont2_fields; field_index++)
						{
							if(field_index==space_index)
								continue;
							local_shift+=0.5*(bosonic_action_matrix.get_element(space_index, field_index).re + bosonic_action_matrix.get_element(field_index, space_index).re)*
								cont2_field[time_index][field_index];	
						}
						shift=shift-local_shift;
						#endif
						#ifndef __OPENMP_USAGE
						for(int field_index=0; field_index<N_cont2_fields; field_index++)
						{
							if(field_index==space_index)
								continue;
							shift-=0.5*(bosonic_action_matrix.get_element(space_index, field_index).re + bosonic_action_matrix.get_element(field_index, space_index).re)*
								cont2_field[time_index][field_index];	
						}
						#endif
					}


					shift/=bosonic_action_matrix.get_element(space_index, space_index).re;
					cont2_field_new[time_index][space_index]=dispersion*(gauss_number)+shift;

					return exp(delta_bosonic_action(field_for_update, time_index, space_index).re);
				}
			}


		}
	    break;
		} 
		default: 
		{
			return 0.0;
		}
	}
	}	
	return 0.0;
}


