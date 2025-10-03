#include "potentials.h"

potentials::potentials()
{
    number_potential_links=1;
    potential_links_array=new potential_connection[number_potential_links];
    potential_links_array[0].potential_Q=0.0;
    potential_links_array[0].potential_S=0.0;
    potential_links_array[0].index1=0;
    potential_links_array[0].index2=0;


    number_kinetic_links=1;
    kinetic_links_array=new kinetic_connection[number_kinetic_links];
    kinetic_links_array[0].potential=0.0;
    kinetic_links_array[0].Aindex1=0;
    kinetic_links_array[0].Aindex2=0;
    kinetic_links_array[0].Bindex1=0;
    kinetic_links_array[0].Bindex2=0;

    number_two_fermion_links=1;
    two_fermion_links_array=new two_fermion_connection[number_two_fermion_links];
    two_fermion_links_array[0].hopping=0.0;
    two_fermion_links_array[0].index1=0;
    two_fermion_links_array[0].index2=0;
}
potentials::~potentials()
{
    delete[] potential_links_array;
    delete[] kinetic_links_array;
    delete[] two_fermion_links_array;
}

int potentials::add_potential_connection(int index1_in, int index2_in, double potential_in_Q, double potential_in_S)
// checks whether the suggested potential link exists in the array. If yes -  adds the value to existing link, if no - returns 1 and adds the link in the end of the array, adjusting its size
{
    if(flag_initiated_potential)
    {
		for(int count_links=0;count_links<number_potential_links; count_links++)
		{
	    	if((index1_in==potential_links_array[count_links].index1 && index2_in==potential_links_array[count_links].index2) ||  (index1_in==potential_links_array[count_links].index2 && index2_in==potential_links_array[count_links].index1) )
			{
					potential_links_array[count_links].potential_Q+=potential_in_Q;
					potential_links_array[count_links].potential_S+=potential_in_S;
					return 1;
			}
		}
		potential_connection* new_potential_links_array=new potential_connection[number_potential_links+1];

		for(int count_links=0;count_links<number_potential_links; count_links++)
		{
	    	new_potential_links_array[count_links]=potential_links_array[count_links];
		}
		new_potential_links_array[number_potential_links].index1=index1_in;
		new_potential_links_array[number_potential_links].index2=index2_in;
		new_potential_links_array[number_potential_links].potential_Q=potential_in_Q;
		new_potential_links_array[number_potential_links].potential_S=potential_in_S;
		number_potential_links++;

		delete[] potential_links_array;
		potential_links_array=new_potential_links_array;
		return 1;
    }
    else
    {
		number_potential_links=1;
		potential_links_array[number_potential_links-1].index1=index1_in;
		potential_links_array[number_potential_links-1].index2=index2_in;
		potential_links_array[number_potential_links-1].potential_Q=potential_in_Q;
		potential_links_array[number_potential_links-1].potential_S=potential_in_S;
		flag_initiated_potential=true;
		return 1;
    }
}


int potentials::add_two_fermion_connection(int index1_in, int index2_in, complex hopping_in)
// checks whether the suggested potential link exists in the array. If yes -  adds the value to existing link, if no - returns 1 and adds the link in the end of the array, adjusting its size
{
    if(flag_initiated_two_fermion)
    {
		for(int count_links=0;count_links<number_two_fermion_links; count_links++)
		{
	    	if((index1_in==two_fermion_links_array[count_links].index1 && index2_in==two_fermion_links_array[count_links].index2) ||  (index1_in==two_fermion_links_array[count_links].index2 && index2_in==two_fermion_links_array[count_links].index1) )
			{
					two_fermion_links_array[count_links].hopping=two_fermion_links_array[count_links].hopping+hopping_in;
					return 1;
			}
		}
		two_fermion_connection* new_two_fermion_links_array=new two_fermion_connection[number_two_fermion_links+1];

		for(int count_links=0;count_links<number_two_fermion_links; count_links++)
		{
	    	new_two_fermion_links_array[count_links]=two_fermion_links_array[count_links];
		}
		new_two_fermion_links_array[number_two_fermion_links].index1=index1_in;
		new_two_fermion_links_array[number_two_fermion_links].index2=index2_in;
		new_two_fermion_links_array[number_two_fermion_links].hopping=hopping_in;
		number_two_fermion_links++;

		delete[] two_fermion_links_array;
		two_fermion_links_array=new_two_fermion_links_array;
		return 1;
    }
    else
    {
		number_two_fermion_links=1;
		two_fermion_links_array[number_two_fermion_links-1].index1=index1_in;
		two_fermion_links_array[number_two_fermion_links-1].index2=index2_in;
		two_fermion_links_array[number_two_fermion_links-1].hopping=hopping_in;
		flag_initiated_two_fermion=true;
		return 1;
    }
}

int potentials::add_kinetic_connection(int Aindex1_in, int Aindex2_in, int Bindex1_in, int Bindex2_in, double potential_in)
// checks whether the suggested potential link exists in the array. If yes -  adds the value to existing link, if no - returns 1 and adds the link in the end of the array, adjusting its size
{
    if(flag_initiated_kinetic)
    {
		for(int count_links=0;count_links<number_kinetic_links; count_links++)
		{
	    	if( (Aindex1_in==kinetic_links_array[count_links].Aindex1 && Aindex2_in==kinetic_links_array[count_links].Aindex2 &&  Bindex1_in==kinetic_links_array[count_links].Bindex1 && Bindex2_in==kinetic_links_array[count_links].Bindex2) ||
	    	    (Aindex1_in==kinetic_links_array[count_links].Aindex2 && Aindex2_in==kinetic_links_array[count_links].Aindex1 &&  Bindex1_in==kinetic_links_array[count_links].Bindex1 && Bindex2_in==kinetic_links_array[count_links].Bindex2) ||
	    	    (Aindex1_in==kinetic_links_array[count_links].Aindex1 && Aindex2_in==kinetic_links_array[count_links].Aindex2 &&  Bindex1_in==kinetic_links_array[count_links].Bindex2 && Bindex2_in==kinetic_links_array[count_links].Bindex1) ||
	    	    (Aindex1_in==kinetic_links_array[count_links].Aindex2 && Aindex2_in==kinetic_links_array[count_links].Aindex1 &&  Bindex1_in==kinetic_links_array[count_links].Bindex2 && Bindex2_in==kinetic_links_array[count_links].Bindex1) ||
	    	    (Bindex1_in==kinetic_links_array[count_links].Aindex1 && Bindex2_in==kinetic_links_array[count_links].Aindex2 &&  Aindex1_in==kinetic_links_array[count_links].Bindex1 && Aindex2_in==kinetic_links_array[count_links].Bindex2) ||
	    	    (Bindex1_in==kinetic_links_array[count_links].Aindex2 && Bindex2_in==kinetic_links_array[count_links].Aindex1 &&  Aindex1_in==kinetic_links_array[count_links].Bindex1 && Aindex2_in==kinetic_links_array[count_links].Bindex2) ||
	    	    (Bindex1_in==kinetic_links_array[count_links].Aindex1 && Bindex2_in==kinetic_links_array[count_links].Aindex2 &&  Aindex1_in==kinetic_links_array[count_links].Bindex2 && Aindex2_in==kinetic_links_array[count_links].Bindex1) ||
	    	    (Bindex1_in==kinetic_links_array[count_links].Aindex2 && Bindex2_in==kinetic_links_array[count_links].Aindex1 &&  Aindex1_in==kinetic_links_array[count_links].Bindex2 && Aindex2_in==kinetic_links_array[count_links].Bindex1) )
			{
					kinetic_links_array[count_links].potential+=potential_in;
					return 1;
			}
		}
		kinetic_connection* new_kinetic_links_array=new kinetic_connection[number_kinetic_links+1];

		for(int count_links=0;count_links<number_kinetic_links; count_links++)
		{
	    	new_kinetic_links_array[count_links]=kinetic_links_array[count_links];
		}
		new_kinetic_links_array[number_kinetic_links].Aindex1=Aindex1_in;
		new_kinetic_links_array[number_kinetic_links].Aindex2=Aindex2_in;
		new_kinetic_links_array[number_kinetic_links].Bindex1=Bindex1_in;
		new_kinetic_links_array[number_kinetic_links].Bindex2=Bindex2_in;
		new_kinetic_links_array[number_kinetic_links].potential=potential_in;
		number_kinetic_links++;

		delete[] kinetic_links_array;
		kinetic_links_array=new_kinetic_links_array;
		return 1;
    }
    else
    {
		number_kinetic_links=1;
		kinetic_links_array[number_kinetic_links-1].Aindex1=Aindex1_in;
		kinetic_links_array[number_kinetic_links-1].Aindex2=Aindex2_in;
		kinetic_links_array[number_kinetic_links-1].Bindex1=Bindex1_in;
		kinetic_links_array[number_kinetic_links-1].Bindex2=Bindex2_in;
		kinetic_links_array[number_kinetic_links-1].potential=potential_in;
		flag_initiated_kinetic=true;
		return 1;
    }
}

//functions for the potentials_optimization class
potentials_optimization::potentials_optimization()
{
	size_block=2;
	Nblocks=1;
	lambda=(double*)calloc(size_block, sizeof(double));
	theta_parameters=(double*) calloc(size_block-1, sizeof(double));
	X_parameters=(double*) calloc(size_block*(size_block-1)/2, sizeof(double));
	global_indexes=new int*[Nblocks];
	for(int count_blocks=0;count_blocks<Nblocks;count_blocks++)
	{
	 	global_indexes[count_blocks]=(int*)calloc(size_block, sizeof(int));
	}
	U=gsl_matrix_calloc(size_block, size_block);
	V=gsl_matrix_calloc(size_block, size_block);
	X=gsl_matrix_calloc(size_block, size_block);
	R=1.0;
}
potentials_optimization::~potentials_optimization()
{
	free(lambda);
	free(X_parameters);
	free(theta_parameters);
	for(int count_blocks=0;count_blocks<Nblocks;count_blocks++)
	{
	 	free(global_indexes[count_blocks]);
	}
	delete [] global_indexes;
	gsl_matrix_free(U);
	gsl_matrix_free(V);
	gsl_matrix_free(X);
}

void potentials_optimization::update_potentials_array(bool flag_V_computed)
{
	compute_U(flag_V_computed);
	delete[] potential_links_array;
	number_potential_links=Nblocks*size_block*(size_block+1)/2;
	potential_links_array=new potential_connection[number_potential_links];
	
	delete[] kinetic_links_array;
	number_kinetic_links=0;
	kinetic_links_array=new kinetic_connection[1];
	kinetic_links_array[0].potential= 0.0;
	
	{
		int full_index_link=0;
		for(int count_blocks=0;count_blocks<Nblocks;count_blocks++)
		{
			for(int count_links1=0;count_links1<size_block;count_links1++)
			{
				for(int count_links2=count_links1;count_links2<size_block;count_links2++)
				{
		    		potential_links_array[full_index_link].index1=global_indexes[count_blocks][count_links1];
					potential_links_array[full_index_link].index2=global_indexes[count_blocks][count_links2];
					potential_links_array[full_index_link].potential_Q= 0.0;
					potential_links_array[full_index_link].potential_S= 0.0;
					full_index_link++;
				}
			}
		}
	}
	{
		int full_index_link=0;
		for(int count_blocks=0;count_blocks<Nblocks;count_blocks++)
		{
			for(int count_links1=0;count_links1<size_block;count_links1++)
			{
				for(int count_links2=count_links1;count_links2<size_block;count_links2++)
				{
		    		potential_links_array[full_index_link].index1=global_indexes[count_blocks][count_links1];
					potential_links_array[full_index_link].index2=global_indexes[count_blocks][count_links2];
					potential_links_array[full_index_link].potential_Q+= gsl_matrix_get(U, count_links1, count_links2);
					full_index_link++;
				}
			}
		}
	}
	;
}

void potentials_optimization::compute_U(bool flag_V_computed)
{
	compute_X_lambda(flag_V_computed);
	if(!flag_V_computed)
	{
		gsl_matrix* IPX=gsl_matrix_calloc(size_block, size_block);
		gsl_matrix* IMX=gsl_matrix_calloc(size_block, size_block);

		for(int i=0;i<size_block;i++)
		for(int j=0;j<size_block;j++)
		{
			double Xelement=gsl_matrix_get(X, i, j);
			if(i==j)
			{
				gsl_matrix_set(IPX, i, j,1.0+Xelement);
				gsl_matrix_set(IMX, i, j,1.0-Xelement);
			}
			else
			{
				gsl_matrix_set(IPX, i, j,Xelement);
				gsl_matrix_set(IMX, i, j,-Xelement);			
			}
		}

//inversion of IPX matrix
		gsl_matrix* IPX1 = gsl_matrix_calloc(size_block,size_block);
		gsl_permutation* p_m = gsl_permutation_calloc(size_block);
		int* signes=(int*) malloc(size_block*sizeof(int));

		gsl_linalg_LU_decomp(IPX,p_m,signes);
		gsl_linalg_LU_invert(IPX,p_m,IPX1);

		gsl_permutation_free(p_m);
		free(signes);
//multiplication to get V
		gsl_blas_dgemm(CblasNoTrans, CblasNoTrans, 1.0, IMX, IPX1, 0.0, V);
		gsl_matrix_free(IPX1);
		gsl_matrix_free(IPX);
		gsl_matrix_free(IMX);
	}
// multiplication to get U
	gsl_matrix* DV=gsl_matrix_calloc(size_block, size_block);
	for(int i=0;i<size_block;i++)
	{
	for(int j=0;j<size_block;j++)
	{
		double Velement=gsl_matrix_get(V, i, j);
		gsl_matrix_set(DV, i, j,lambda[i]*Velement);
	}	
	}
	gsl_blas_dgemm(CblasTrans, CblasNoTrans, 1.0, V, DV, 0.0, U);
	gsl_matrix_free(DV);
}

void potentials_optimization::compute_X_lambda(bool flag_compute_only_lambda)
{
	if(!flag_compute_only_lambda)
	{
		int array_index=0;
		for(int i=0;i<size_block;i++)
		{
			gsl_matrix_set(X, i, i,0.0);
			for(int j=i+1;j<size_block;j++)
			{
				gsl_matrix_set(X, i, j,X_parameters[array_index]);
				gsl_matrix_set(X, j, i,-X_parameters[array_index]);
				array_index++;
			}
		}
	}
	for(int i=0;i<size_block;i++)
	{		
		double product=1.0;
		for(int j=0;j<i;j++)
		{
			product*=sin(theta_parameters[j]);
		}
		if(i!=size_block-1)
			lambda[i]=R*product*cos(theta_parameters[i]);
		else
			lambda[i]=R*product;
		if(flag_only_positive)
		{
			lambda[i]=lambda[i]*lambda[i];
		}
	}

}
void potentials_optimization::random_initialization_theta()//lambdas are initialized by random numbers from 0 to 1
{
	R=1.0;
	for(int i=0;i<size_block-1;i++)
		theta_parameters[i]=2.0*my_pi*(double)rand()/(double)RAND_MAX;
}
void potentials_optimization::uniform_initialization_theta()
{
	R=1.0;
	for(int i=0;i<size_block-1;i++)
		theta_parameters[i]=acos(1.0/sqrt((double)(size_block-i)));
}
void potentials_optimization::uniform_initialization_X()
{
	for(int i=0;i<size_block*(size_block-1)/2;i++)
		X_parameters[i]=0.0;
}
void potentials_optimization::random_initialization_X()//X elements are initialized by random numbers from -10 to 10
{
	for(int i=0;i<size_block*(size_block-1)/2;i++)
		X_parameters[i]=40.0*(double)rand()/(double)RAND_MAX-20.0;
}
void potentials_optimization::test_output(FILE* file_out)
{
	fprintf(file_out, "LAMBDAs\n");
	for(int i=0;i<size_block;i++)
		fprintf(file_out, "%.15le\n", lambda[i]);
	fprintf(file_out, "X_parameters\n");
	for(int i=0;i<size_block*(size_block-1)/2;i++)
		fprintf(file_out, "%.15le\n", X_parameters[i]);
	fprintf(file_out, "Xmatrix\n");
	for(int i=0;i<size_block;i++)
	{
		for(int j=0;j<size_block;j++)
		{
			fprintf(file_out, "%.15le\t", gsl_matrix_get(X, i, j));
		}
		fprintf(file_out, "\n");
	}
	fprintf(file_out, "Vmatrix\n");
	for(int i=0;i<size_block;i++)
	{
		for(int j=0;j<size_block;j++)
		{
			fprintf(file_out, "%.15le\t", gsl_matrix_get(V, i, j));
		}
		fprintf(file_out, "\n");
	}
	fprintf(file_out, "Umatrix\n");
	for(int i=0;i<size_block;i++)
	{
		for(int j=0;j<size_block;j++)
		{
			fprintf(file_out, "%.15le\t", gsl_matrix_get(U, i, j));
		}
		fprintf(file_out, "\n");
	}


}




