#ifndef   __QMC_F_DET
#define   __QMC_F_DET


template <typename cont_field_type1, typename cont_field_type2>
template <typename FieldType>
int fermionic_determinant<cont_field_type1, cont_field_type2>::create_exponents_squares(qmc_potentials_squares* pot_current, full_exponent<FieldType>**& current_exponents,  int* number_exponents, int*& index_fields, bool flag_discrete)
{
//spin should be already stored in this->current_det_spin
//spin symmetry should be already stored in this->LAT_QMC->flag_spin_symmetry
	complex im1(0.0,1.0);
	if(this->LAT_QMC->flag_spin_symmetry==spin_structure::single_det_no_symm)
	{
		int res=1;
		//setup exponents
		*number_exponents=flag_discrete ? this->LAT_QMC->N_discrete_fields : this->LAT_QMC->N_cont1_fields ;
		index_fields=new int [*number_exponents];
		
		current_exponents = new full_exponent<FieldType>*[*number_exponents];

		if(*number_exponents == 0)
		{
			fprintf(log_file, "WARNING: no exponents for flag_discrete=%d fields\n", flag_discrete);fflush(log_file);
			return 1;
		}
		int count_exponent=0;
		for(int index_current_field=0; index_current_field<(flag_discrete ? this->LAT_QMC->N_discrete_fields : this->LAT_QMC->N_cont1_fields); index_current_field++)
		{
			bool RE_or_IM_current_field=flag_discrete ? this->LAT_QMC->discrete_RE_or_IM[index_current_field] : this->LAT_QMC->cont1_RE_or_IM[index_current_field];
			int current_eval_number=flag_discrete ?  this->LAT_QMC->discrete_eigenvalue_index[index_current_field]  :  this->LAT_QMC->cont1_eigenvalue_index[index_current_field] ;
			int current_elementary_exponent_number=RE_or_IM_current_field ?  pot_current->N_RE_nonzero_eigenvector_elements[current_eval_number]  :  pot_current->N_IM_nonzero_eigenvector_elements[current_eval_number] ;
			double current_eigenvalue=pot_current->nonzero_potential_eigenvalues[current_eval_number];

			if(current_elementary_exponent_number==0)
			{
				fprintf(log_file, "ERROR: no nonzero eigenvector elements for eigenvalue in no-symmetry case of single fermionic determinant, flag_discrete=%d\n",flag_discrete );
				fflush(log_file);
				return 0;
			}

			index_fields[count_exponent]=index_current_field;
			current_exponents[count_exponent]=new full_exponent<FieldType>(current_elementary_exponent_number);

			for(int count_evec_element=0; count_evec_element<current_elementary_exponent_number;count_evec_element++)
			{
				complex coeff(0.0,0.0);
				if(flag_discrete)
					coeff=im1*sqrt_c(0.5*delta_t*current_eigenvalue)*  ( RE_or_IM_current_field ? pot_current->RE_nonzero_eigenvector_elements[current_eval_number][count_evec_element] :  pot_current->IM_nonzero_eigenvector_elements[current_eval_number][count_evec_element]  );
				else
					coeff=im1*sqrt_c(delta_t*current_eigenvalue)*  ( RE_or_IM_current_field ? pot_current->RE_nonzero_eigenvector_elements[current_eval_number][count_evec_element] :  pot_current->IM_nonzero_eigenvector_elements[current_eval_number][count_evec_element]  );
				
				complex m_elem(0.0,0.0);
				int m1_in=0, m2_in=0;
				bilinear_operator A_current=RE_or_IM_current_field ? 
							pot_current->all_operators[pot_current->true_index_RE_eigenvector_element[current_eval_number][count_evec_element]]
							: pot_current->all_operators[pot_current->true_index_IM_eigenvector_element[current_eval_number][count_evec_element]];
				bool flag_diag=true;
				if(A_current.orbital_index1==A_current.orbital_index2)
				{
					flag_diag=true;
					m1_in=A_current.orbital_index1;
					m2_in=A_current.orbital_index2;
					m_elem=A_current.c;
				}
				else
				{
					flag_diag=false;
					if(A_current.orbital_index1>A_current.orbital_index2)
					{
						m1_in=A_current.orbital_index1;
						m2_in=A_current.orbital_index2;
						m_elem=A_current.c;
					}
					else
					{
						m1_in=A_current.orbital_index2;
						m2_in=A_current.orbital_index1;
						m_elem=~A_current.c;						
					}
				}
				current_exponents[count_exponent]->exponents[count_evec_element]=individual_exponent<FieldType>(flag_diag, coeff, m_elem, m1_in, m2_in);			
			}

			count_exponent++;
		}
		return res;
	}
	else if ( (this->LAT_QMC->flag_spin_symmetry==spin_structure::double_non_symm_det) || (this->LAT_QMC->flag_spin_symmetry==spin_structure::single_det_up_det_down  || this->LAT_QMC->flag_spin_symmetry==spin_structure::single_det_up_det_down_conj))
	{
		int res=1;
		//definition of the number of exponents
		*number_exponents=0;
		for(int index_current_field=0; index_current_field<(flag_discrete ? this->LAT_QMC->N_discrete_fields : this->LAT_QMC->N_cont1_fields); index_current_field++)
		{
			bool RE_or_IM_current_field=flag_discrete ? this->LAT_QMC->discrete_RE_or_IM[index_current_field] : this->LAT_QMC->cont1_RE_or_IM[index_current_field];
			int current_eval_number=flag_discrete ?  this->LAT_QMC->discrete_eigenvalue_index[index_current_field]  :  this->LAT_QMC->cont1_eigenvalue_index[index_current_field] ;
			int current_elementary_exponent_number=RE_or_IM_current_field ?  pot_current->N_RE_nonzero_eigenvector_elements[current_eval_number]  :  pot_current->N_IM_nonzero_eigenvector_elements[current_eval_number] ;

			for(int count_evec_element=0; count_evec_element<current_elementary_exponent_number;count_evec_element++)
			{
				bilinear_operator A_current=RE_or_IM_current_field ? 
					pot_current->all_operators[pot_current->true_index_RE_eigenvector_element[current_eval_number][count_evec_element]]
						: pot_current->all_operators[pot_current->true_index_IM_eigenvector_element[current_eval_number][count_evec_element]];
			
				if(this->LAT_QMC->Plat_general->array_of_spin_orbitals[this->LAT_QMC->Plat_general->index_spin_orbital(A_current.orbital_index1)].spin==current_det_spin  &&
						 this->LAT_QMC->Plat_general->array_of_spin_orbitals[this->LAT_QMC->Plat_general->index_spin_orbital(A_current.orbital_index2)].spin==current_det_spin)
				{
					*number_exponents=(*number_exponents)+1;
					break;
				}
			}
		}

		index_fields=new int [*number_exponents];		
		current_exponents = new full_exponent<FieldType>*[*number_exponents];

		if(*number_exponents == 0)
		{
			fprintf(log_file, "WARNING: no exponents for flag_discrete=%d fields\n", flag_discrete);fflush(log_file);
			return 1;
		}

		int index_exponent=0;
		for(int index_current_field=0; index_current_field<(flag_discrete ? this->LAT_QMC->N_discrete_fields : this->LAT_QMC->N_cont1_fields); index_current_field++)
		{
			bool RE_or_IM_current_field=flag_discrete ? this->LAT_QMC->discrete_RE_or_IM[index_current_field] : this->LAT_QMC->cont1_RE_or_IM[index_current_field];
			int current_eval_number=flag_discrete ?  this->LAT_QMC->discrete_eigenvalue_index[index_current_field]  :  this->LAT_QMC->cont1_eigenvalue_index[index_current_field] ;
			int current_initial_elementary_exponent_number=RE_or_IM_current_field ?  pot_current->N_RE_nonzero_eigenvector_elements[current_eval_number]  :  pot_current->N_IM_nonzero_eigenvector_elements[current_eval_number] ;
			double current_eigenvalue=pot_current->nonzero_potential_eigenvalues[current_eval_number];

			int current_elementary_exponent_number=0;
			for(int count_evec_element=0; count_evec_element<current_initial_elementary_exponent_number;count_evec_element++)
			{
				bilinear_operator A_current=RE_or_IM_current_field ? 
					pot_current->all_operators[pot_current->true_index_RE_eigenvector_element[current_eval_number][count_evec_element]]
						: pot_current->all_operators[pot_current->true_index_IM_eigenvector_element[current_eval_number][count_evec_element]];
			
				if(this->LAT_QMC->Plat_general->array_of_spin_orbitals[this->LAT_QMC->Plat_general->index_spin_orbital(A_current.orbital_index1)].spin==current_det_spin  &&
						 this->LAT_QMC->Plat_general->array_of_spin_orbitals[this->LAT_QMC->Plat_general->index_spin_orbital(A_current.orbital_index2)].spin==current_det_spin)
				{
					current_elementary_exponent_number++;
				}
			}

			if(current_elementary_exponent_number!=0)
			{
			
				index_fields[index_exponent]=index_current_field;
				current_exponents[index_exponent]=new full_exponent<FieldType>(current_elementary_exponent_number);
				
				int count_evec_element=0;
				for(int count_initial_evec_element=0; count_initial_evec_element<current_initial_elementary_exponent_number;count_initial_evec_element++)
				{
					bilinear_operator A_check=RE_or_IM_current_field ? 
						pot_current->all_operators[pot_current->true_index_RE_eigenvector_element[current_eval_number][count_initial_evec_element]]
							: pot_current->all_operators[pot_current->true_index_IM_eigenvector_element[current_eval_number][count_initial_evec_element]];
			
					if(this->LAT_QMC->Plat_general->array_of_spin_orbitals[this->LAT_QMC->Plat_general->index_spin_orbital(A_check.orbital_index1)].spin==current_det_spin  &&
						 this->LAT_QMC->Plat_general->array_of_spin_orbitals[this->LAT_QMC->Plat_general->index_spin_orbital(A_check.orbital_index2)].spin==current_det_spin)
					{
				
						complex coeff(0.0,0.0);
						if(flag_discrete)
							coeff=im1*sqrt_c(0.5*delta_t*current_eigenvalue)*  ( RE_or_IM_current_field ? pot_current->RE_nonzero_eigenvector_elements[current_eval_number][count_initial_evec_element] :  pot_current->IM_nonzero_eigenvector_elements[current_eval_number][count_initial_evec_element]  );
						else
							coeff=im1*sqrt_c(delta_t*current_eigenvalue)*  ( RE_or_IM_current_field ? pot_current->RE_nonzero_eigenvector_elements[current_eval_number][count_initial_evec_element] :  pot_current->IM_nonzero_eigenvector_elements[current_eval_number][count_initial_evec_element]  );
				
						complex m_elem(0.0,0.0);
						int m1_in=0, m2_in=0;
						bilinear_operator A_current=pot_current->all_operators[pot_current->true_index_RE_eigenvector_element[current_eval_number][count_initial_evec_element]];
						unsigned long int delta_index=this->current_det_spin ?  0 : LAT_QMC->Plat_general->total_number_orbitals-LAT_QMC->Plat_general->number_vacancies ;
						bool flag_diag=true;
						if(A_current.orbital_index1==A_current.orbital_index2)
						{
							flag_diag=true;
							m1_in=A_current.orbital_index1-delta_index;
							m2_in=A_current.orbital_index2-delta_index;
							m_elem=A_current.c;
						}
						else 
						{
							flag_diag=false;
							if(A_current.orbital_index1>A_current.orbital_index2)
							{
								m1_in=A_current.orbital_index1-delta_index;
								m2_in=A_current.orbital_index2-delta_index;
								m_elem=A_current.c;
							}
							else
							{
								m1_in=A_current.orbital_index2-delta_index;
								m2_in=A_current.orbital_index1-delta_index;
								m_elem=~A_current.c;						
							}
						}
						current_exponents[index_exponent]->exponents[count_evec_element]=individual_exponent<FieldType>(flag_diag, coeff, m_elem, m1_in, m2_in);	
						count_evec_element++;
					}
				}
				index_exponent++;
			}

		}


		return res;
	}
	return 0;
}





template <typename cont_field_type1, typename cont_field_type2>
template <typename FieldType>
int fermionic_determinant<cont_field_type1, cont_field_type2>::create_exponents_matrix(qmc_potentials_matrix* pot_current, full_exponent<FieldType>**& current_exponents,  int* number_exponents, int*& index_fields)
{
//spin should be already stored in this->current_det_spin
//spin symmetry should be already stored in this->LAT_QMC->flag_spin_symmetry
	complex im1(0.0,1.0);
	if(this->LAT_QMC->flag_spin_symmetry==spin_structure::single_det_no_symm)
	{
		int res=1;
		//setup exponents
		{
			*number_exponents=pot_current->flag_real ? this->LAT_QMC->N_cont2_fields  :  this->LAT_QMC->N_cont2_fields/2 ;
			index_fields=new int [*number_exponents];
		}
		current_exponents = new full_exponent<FieldType>*[* number_exponents];
		int N_elementary_Exp=0;
		double factor_sign=1.0;
		if(pot_current->flag_plus_minus==1 || pot_current->flag_plus_minus==-1)
		{
			N_elementary_Exp=2;
			if(pot_current->flag_plus_minus==1)
			{
				factor_sign=1.0;
			}
			else
			{
				factor_sign=-1.0;
			}	
		}
		else
		{
			N_elementary_Exp=1;
		}
		int count_exponent=0;
		for(int count_field=0; count_field<* number_exponents; count_field++) //we only create exponent for plus fields
		{
			current_exponents[count_exponent]=new full_exponent<FieldType>(N_elementary_Exp);
			index_fields[count_exponent]=count_field;
			for(int count_elementary_exp=0; count_elementary_exp<N_elementary_Exp ; count_elementary_exp++)
			{
		
					complex coeff(1.0,0.0);
					if(pot_current->flag_all_positive==1)
						coeff=im1;
				
					complex m_elem(0.0,0.0);
					int m1_in=0, m2_in=0;
					bilinear_operator A_current;
					if(count_elementary_exp==0)
						A_current=pot_current->all_operators[this->LAT_QMC->cont2_operator_index[count_field]];
					else
						A_current=pot_current->all_operators[this->LAT_QMC->cont2_operator_index[count_field]+pot_current->potentials_matrix.size/2];
					bool flag_diag=true;
					if(A_current.orbital_index1==A_current.orbital_index2)
					{
						flag_diag=true;
						m1_in=A_current.orbital_index1;
						m2_in=A_current.orbital_index2;
						m_elem=factor_sign*A_current.c;
					}
					else
					{
						flag_diag=false;
						if(A_current.orbital_index1>A_current.orbital_index2)
						{
							m1_in=A_current.orbital_index1;
							m2_in=A_current.orbital_index2;
							m_elem=factor_sign*A_current.c;
						}
						else
						{
							m1_in=A_current.orbital_index2;
							m2_in=A_current.orbital_index1;
							m_elem=~(factor_sign*A_current.c);						
						}
					}
					current_exponents[count_exponent]->exponents[count_elementary_exp]=individual_exponent<FieldType>(flag_diag, coeff, m_elem, m1_in, m2_in);
					count_exponent++;	
			}
		}
		return res;
	}
	else if ( (this->LAT_QMC->flag_spin_symmetry==spin_structure::double_non_symm_det) || (this->LAT_QMC->flag_spin_symmetry==spin_structure::single_det_up_det_down  || this->LAT_QMC->flag_spin_symmetry==spin_structure::single_det_up_det_down_conj))
	{
		int res=1;
		{//finding number of exponents - number of operators with correct spin structure
			*number_exponents=0;
			for(int count_operator=0; count_operator<pot_current->potentials_matrix.size; count_operator++)
			{
				if( this->LAT_QMC->Plat_general->array_of_spin_orbitals[this->LAT_QMC->Plat_general->index_spin_orbital(pot_current->all_operators[count_operator].orbital_index1)].spin==this->current_det_spin &&
				    this->LAT_QMC->Plat_general->array_of_spin_orbitals[this->LAT_QMC->Plat_general->index_spin_orbital(pot_current->all_operators[count_operator].orbital_index2)].spin==this->current_det_spin  )
				{
					*number_exponents=*number_exponents+1;
				}
			}
		}
		if(*number_exponents!=pot_current->potentials_matrix.size/2  && this->LAT_QMC->flag_spin_symmetry!=spin_structure::double_non_symm_det)
		{
			fprintf(log_file, "WARNING: mismatch in number of exponents for determinant spin=%d\n", this->current_det_spin);fflush(log_file);
		}

		//setup exponents
		{
			index_fields=new int [*number_exponents];
		}
		current_exponents = new full_exponent<FieldType>*[*number_exponents];
		
		double factor_sign=1.0;
		unsigned long int delta_index=this->current_det_spin ?  0 : LAT_QMC->Plat_general->total_number_orbitals-LAT_QMC->Plat_general->number_vacancies ;
		if((pot_current->flag_plus_minus==1 || pot_current->flag_plus_minus==-1) && !(this->current_det_spin))
		{
			if(pot_current->flag_plus_minus==1)
			{
				factor_sign=1.0;
			}
			else
			{
				factor_sign=-1.0;
			}	
		}

		int index_exponent=0;
		for(int count_operator=0; count_operator<pot_current->potentials_matrix.size; count_operator++)
		{
			if( this->LAT_QMC->Plat_general->array_of_spin_orbitals[this->LAT_QMC->Plat_general->index_spin_orbital(pot_current->all_operators[count_operator].orbital_index1)].spin==this->current_det_spin &&
			    this->LAT_QMC->Plat_general->array_of_spin_orbitals[this->LAT_QMC->Plat_general->index_spin_orbital(pot_current->all_operators[count_operator].orbital_index2)].spin==this->current_det_spin  )
			{
				current_exponents[index_exponent]=new full_exponent<FieldType>(1);
				index_fields[index_exponent]=this->LAT_QMC->cont2_fieldRE_index[count_operator];
				{
		
					complex coeff(1.0,0.0);
					if(pot_current->flag_all_positive==1)
						coeff=im1;
				
					complex m_elem(0.0,0.0);
					int m1_in=0, m2_in=0;
					bilinear_operator A_current=pot_current->all_operators[count_operator];
					bool flag_diag=true;
					if(A_current.orbital_index1==A_current.orbital_index2)
					{
						flag_diag=true;
						m1_in=A_current.orbital_index1-delta_index;
						m2_in=A_current.orbital_index2-delta_index;
						m_elem=factor_sign*A_current.c;
					}
					else
					{
						flag_diag=false;
						if(A_current.orbital_index1>A_current.orbital_index2)
						{
							m1_in=A_current.orbital_index1-delta_index;
							m2_in=A_current.orbital_index2-delta_index;
							m_elem=factor_sign*A_current.c;
						}
						else
						{
							m1_in=A_current.orbital_index2-delta_index;
							m2_in=A_current.orbital_index1-delta_index;
							m_elem=~(factor_sign*A_current.c);						
						}
					}
					current_exponents[index_exponent]->exponents[0]=individual_exponent<FieldType>(flag_diag, coeff, m_elem, m1_in, m2_in);
				
				}
				index_exponent++;
			}
		}


		
		return res;

	}
	return 0;
}


#endif
