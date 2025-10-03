#include "flat_band_ED_test.h"


int exact_diagonalization_test(FILE* file_out)
{
	double test_lambda=1.0;
	double test_U=0.1;
	double test_Delta=1.0;

	_number_sites=3;
	basis_vector_state empty_lattice;
	general_vector_state dirac_vacuum(1.0,empty_lattice);
	general_vector_state* basis_vectors=new general_vector_state[9];

	operator_create_annihilate a0_up(1,true);
	operator_create_annihilate a0_down(1,false);

	operator_create_annihilate aM_up(0,true);
	operator_create_annihilate aM_down(0,false);

	operator_create_annihilate aP_up(2,true);
	operator_create_annihilate aP_down(2,false);

	basis_vectors[0]=~aM_up*~aM_down*~a0_up*dirac_vacuum;
	basis_vectors[1]=~aM_up*~a0_down*~a0_up*dirac_vacuum;
	basis_vectors[2]=~aM_up*~aP_down*~a0_up*dirac_vacuum;

	basis_vectors[3]=~aM_up*~aM_down*~aP_up*dirac_vacuum;
	basis_vectors[4]=~aM_up*~a0_down*~aP_up*dirac_vacuum;
	basis_vectors[5]=~aM_up*~aP_down*~aP_up*dirac_vacuum;

	basis_vectors[6]=~aP_up*~aM_down*~a0_up*dirac_vacuum;
	basis_vectors[7]=~aP_up*~a0_down*~a0_up*dirac_vacuum;
	basis_vectors[8]=~aP_up*~aP_down*~a0_up*dirac_vacuum;

	fprintf(file_out, "basis\n");
	for(int i=0;i<9;i++)
	{
		basis_vectors[i].print_vector_state(file_out);
		fprintf(file_out, "\n");fflush(file_out);
	}
	fprintf(file_out, "\n");fflush(file_out);

	general_operator H;
	general_operator charge0=(~a0_up*a0_up+~a0_down*a0_down-1.0);
	general_operator H_dirac_sea=test_Delta*(~aP_up*aP_up  + ~aP_down*aP_down - ~aM_up*aM_up  - ~aM_down*aM_down);
	general_operator H_interband=test_lambda*(~aP_up* a0_up + ~aM_up* a0_up + ~aP_down* a0_down + ~aM_down* a0_down +
		~a0_up* aP_up + ~a0_up* aM_up + ~a0_down* aP_down + ~a0_down* aM_down );
	H=H_interband + H_dirac_sea + 0.5*test_U*charge0*charge0;

	fprintf(file_out, "H:\n");
	H.print_operator(file_out);
	fprintf(file_out, "\n-------------------\n");

	gsl_matrix_complex* Hamiltonian_matrix=gsl_matrix_complex_calloc(9, 9);


	for(int i=0;i<9;i++)
	{
	for(int j=0;j<9;j++)
	{
		complex matrix_element=~basis_vectors[i]^(H*basis_vectors[j]);
		gsl_complex buffer;
		GSL_SET_COMPLEX(&buffer,matrix_element.re,matrix_element.im);
		gsl_matrix_complex_set( Hamiltonian_matrix,i,j,buffer);
		fprintf(file_out, "%.3le+I%.3le\t", matrix_element.re, matrix_element.im);
	}
	fprintf(file_out, "\n");fflush(file_out);
	}	

	general_vector_state* eigenstates_initial=new general_vector_state[9];
	double* spectrum_out=new double[9];
	diagonalize_and_print_hamiltonian(Hamiltonian_matrix, basis_vectors,eigenstates_initial,file_out, spectrum_out);
	delete[] spectrum_out;

	gsl_matrix_complex_free(Hamiltonian_matrix);
	delete[] basis_vectors;
	delete[] eigenstates_initial;
	ED_default_setup();
	return 1;
}


int test_analytics(zero_modes* ZM, scattering_states* SC,double alpha, FILE*file_out)
{

	_number_sites=3;
	basis_vector_state empty_lattice;
	general_vector_state dirac_vacuum(1.0,empty_lattice);
	general_vector_state* basis_vectors=new general_vector_state[9];

	operator_create_annihilate a0_up(1,true);
	operator_create_annihilate a0_down(1,false);

	operator_create_annihilate aM_up(0,true);
	operator_create_annihilate aM_down(0,false);

	operator_create_annihilate aP_up(2,true);
	operator_create_annihilate aP_down(2,false);

	basis_vectors[0]=~aM_up*~aM_down*~a0_up*dirac_vacuum;
	basis_vectors[1]=~aM_up*~a0_down*~a0_up*dirac_vacuum;
	basis_vectors[2]=~aM_up*~aP_down*~a0_up*dirac_vacuum;

	basis_vectors[3]=~aM_up*~aM_down*~aP_up*dirac_vacuum;
	basis_vectors[4]=~aM_up*~a0_down*~aP_up*dirac_vacuum;
	basis_vectors[5]=~aM_up*~aP_down*~aP_up*dirac_vacuum;

	basis_vectors[6]=~aP_up*~aM_down*~a0_up*dirac_vacuum;
	basis_vectors[7]=~aP_up*~a0_down*~a0_up*dirac_vacuum;
	basis_vectors[8]=~aP_up*~aP_down*~a0_up*dirac_vacuum;

	fprintf(file_out, "basis\n");
	for(int i=0;i<9;i++)
	{
		basis_vectors[i].print_vector_state(file_out);
		fprintf(file_out, "\n");fflush(file_out);
	}
	fprintf(file_out, "\n");fflush(file_out);

//C_coefficient C_tilde(flags,indexes, bool D_switch_in, int spin_structure_in, bool flag_conjugate_in)

	int flags[4];
	int indexes[4];
	flags[0]=-1;
	flags[1]=-1;
	flags[2]=-1;
	flags[3]=-1;
	indexes[0]=0;
	indexes[1]=1;
	indexes[2]=2;
	indexes[3]=3;
	C_coefficient C_tildeM_up(flags,indexes, false, 1, false);
	C_coefficient C_tildeM_down(flags,indexes, false, -1, false);
	flags[0]=1;
	flags[1]=1;
	flags[2]=1;
	flags[3]=1;
	indexes[0]=3;
	indexes[1]=2;
	indexes[2]=1;
	indexes[3]=0;
	C_coefficient C_tildeP_up(flags,indexes, false, 1, false);
	C_coefficient C_tildeP_down(flags,indexes, false, -1, false);
	flags[0]=0;
	flags[1]=1;
	flags[2]=1;
	flags[3]=1;
	indexes[0]=10;
	indexes[1]=10;
	indexes[2]=1;
	indexes[3]=0;
	C_coefficient D_hopping_up(flags,indexes, true, 1, false);



	general_operator_analytic H;
	general_operator_analytic H_dirac_sea=C_tildeP_up*(~aP_up*aP_up) + C_tildeP_down*(~aP_down*aP_down) - C_tildeM_up*(~aM_up*aM_up)  - C_tildeM_down*(~aM_down*aM_down);
	general_operator_analytic H_interband=D_hopping_up*(~aP_up* a0_up);// + D_hopping_up*(~aM_up* a0_up) + D_hopping_up*(~aP_down* a0_down )+ D_hopping_up*(~aM_down* a0_down) +
//		D_hopping_up*(~a0_up* aP_up) + D_hopping_up*(~a0_up* aM_up )+ D_hopping_up*(~a0_down* aP_down) + D_hopping_up*(~a0_down* aM_down );
	H=H_interband+H_dirac_sea;

	fprintf(file_out, "H:\n");
	H.print_operator_analytic(file_out);
	fprintf(file_out, "\n-------------------\n");

	for(int count_basis=0;count_basis<9;count_basis++)
	{
		fprintf(file_out, "\n\nresult_vector %d:\n", count_basis);fflush(file_out);
		general_vector_state_analytic result=H*basis_vectors[count_basis];
		result.print_vector_state_analytic(file_out);
		fprintf(file_out, "\n-------------------\n");fflush(file_out);
	}

	delete[] basis_vectors;
	ED_default_setup();
	return 1;
}

void test_sums(zero_modes* ZM, scattering_states* SC,double alpha, FILE*file_out)
{
		//test for sums
		{
		complex sum=0.0;
		linear_combination_C analytical_sum;
		int index_test[4];
		int flag_test[4];
		flag_test[0]=0;
		flag_test[1]=1;
		flag_test[2]=1;
		flag_test[3]=0;
		index_test[0]=0;
		index_test[3]=0;
		for(index_test[1]=0;index_test[1]<SC->number_modes_plus_up;index_test[1]++)
		{
		    index_test[2]=index_test[1];
		    sum=sum+C_coefficient_nn(ZM, SC, index_test, flag_test, alpha);
		    analytical_sum=analytical_sum+C_coefficient(flag_test, index_test, false, 0, false);
		
		}
		flag_test[0]=0;
		flag_test[1]=-1;
		flag_test[2]=-1;
		flag_test[3]=0;
		index_test[0]=0;
		index_test[3]=0;
		for(index_test[1]=0;index_test[1]<SC->number_modes_minus_up;index_test[1]++)
		{
		    index_test[2]=index_test[1];
		    sum=sum+C_coefficient_nn(ZM, SC, index_test, flag_test, alpha);
		    analytical_sum=analytical_sum+C_coefficient(flag_test, index_test, false, 0, false);
		}
		complex sum1=0.0;
		linear_combination_C analytical_sum1;
		flag_test[0]=0;
		flag_test[1]=0;
		flag_test[2]=0;
		flag_test[3]=0;
		index_test[0]=0;
		index_test[3]=0;
		for(index_test[1]=0;index_test[1]<ZM->number_modes;index_test[1]++)
		{
		    index_test[2]=index_test[1];
		    if(index_test[2]==index_test[0])
			continue;
		    sum1=sum1+C_coefficient_nn(ZM, SC, index_test, flag_test, alpha);
		    analytical_sum1=analytical_sum1+C_coefficient(flag_test, index_test, false, 0, false);
		}

		fprintf(file_out, "test_sum=%.15le + I %.15le\n", sum.re, sum.im);fflush(file_out);
		fprintf(file_out, "test_sum1=%.15le + I %.15le\n", sum1.re, sum1.im);fflush(file_out);
		complex analytical_result=analytical_sum.compute(ZM, SC,alpha);
		complex analytical_result1=analytical_sum1.compute(ZM, SC,alpha);
		fprintf(file_out, "analytical_sum=%.15le + I %.15le\n", analytical_result.re, analytical_result.im);fflush(file_out);
		fprintf(file_out, "analytical_sum1=%.15le + I %.15le\n", analytical_result1.re, analytical_result1.im);fflush(file_out);

		}


		{
		complex sum=0.0;
		linear_combination_C analytical_sum;
		int index_test[4];
		int flag_test[4];
		flag_test[0]=0;
		flag_test[1]=0;
		flag_test[2]=-1;
		flag_test[3]=-1;
		index_test[0]=1;
		index_test[1]=2;
		for(index_test[2]=0;index_test[2]<SC->number_modes_minus_up;index_test[2]++)
		{
		    index_test[3]=index_test[2];
		    sum=sum+C_coefficient_nn(ZM, SC, index_test, flag_test, alpha);
		    analytical_sum=analytical_sum+C_coefficient(flag_test, index_test, false, 0, false);
		}
		flag_test[0]=0;
		flag_test[1]=0;
		flag_test[2]=0;
		flag_test[3]=0;
		index_test[0]=1;
		index_test[1]=2;
		for(index_test[2]=0;index_test[2]<ZM->number_modes;index_test[2]++)
		{
		    index_test[3]=index_test[2];
		    sum=sum+0.5*C_coefficient_nn(ZM, SC, index_test, flag_test, alpha);
		    analytical_sum=analytical_sum+0.5*C_coefficient(flag_test, index_test, false, 0, false);
		}
		int flag_test2[2];
		int index_test2[2];
		flag_test2[0]=0;
		flag_test2[1]=0;
		index_test2[0]=1;
		index_test2[1]=2;
		sum=sum-0.5*D_coefficient_spin_nn(ZM, SC, index_test2, flag_test2, true, alpha);
		flag_test[0]=0;
		flag_test[1]=0;
		index_test[0]=1;
		index_test[1]=2;
		analytical_sum=analytical_sum-0.5*C_coefficient(flag_test, index_test, true, 1, false);
		fprintf(file_out, "test_sum2=%.15le + I %.15le\n", sum.re, sum.im);fflush(file_out);
		complex analytical_result=analytical_sum.compute(ZM, SC,alpha);
		fprintf(file_out, "analytical_sum=%.15le + I %.15le\n", analytical_result.re, analytical_result.im);fflush(file_out);
		}


}
