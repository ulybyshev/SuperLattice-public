//checks the anticommutation of T operators
//T operatotrs are written as sigma_i tau_j eta_k K
//where K is complex conjugate operator
//sigma tau eta are modified Pauli matrixes (1st and 3d are same, but second is multipied by I(complex unity)
//indexes i,j,k = 0,1 2 3 where 0 means unity matrix
//input: Number_of_matrixes    i1 j1 k1    i2 j2 k2    ..... 


#include <stdlib.h>
#include <stdio.h>
#include <gsl/gsl_complex.h>
#include <gsl/gsl_complex_math.h>
#include <gsl/gsl_block.h>
#include <gsl/gsl_vector.h>
#include <gsl/gsl_matrix.h>
#include <gsl/gsl_permutation.h>
#include <gsl/gsl_eigen.h>
#include <gsl/gsl_sort_vector.h>
#include <gsl/gsl_blas.h>
#include <gsl/gsl_linalg.h>
#include <time.h>   

const int Nvar=4;
const int Msize=8;

bool are_equal(gsl_matrix* A,  gsl_matrix* B)
{
    if(A->size1!=B->size1 || A->size2!=B->size2)
	return false;
    for(int i=0; i<A->size1;i++)
    for(int j=0; j<A->size2;j++)
    {
	if(gsl_matrix_get(A, i, j)!=gsl_matrix_get(B, i, j))
	    return false;
    }
    return true;
} 

void print_matrix(gsl_matrix* A, FILE* file_out)
{
    
    for(int i=0; i<A->size1;i++)
    {
	for(int j=0; j<A->size2;j++)
	{
	    fprintf(file_out, "%.15le\t", gsl_matrix_get(A, i, j));fflush(file_out); 
	}
	fprintf(file_out, "\n");fflush(file_out); 
    }
}

int main(int argc, char ** argv)
{
	FILE* file_out=fopen("output3S.txt", "w");
	int system_size=atoi(argv[1]);
	int* index1=(int*) calloc(system_size, sizeof(int));
	int* index2=(int*) calloc(system_size, sizeof(int));
	int* index3=(int*) calloc(system_size, sizeof(int));
	int global_count=2;
	for(int count=0; count<system_size; count++)
	{
	    index1[count]=atoi(argv[global_count]);
	    global_count++;
	    index2[count]=atoi(argv[global_count]);
	    global_count++;
	    index3[count]=atoi(argv[global_count]);
	    global_count++;
	}
	
//index1  - sigma (spin) degree of freedom (0,1,2,3)
//index2  - tau (majorana) degree of freedom  (0,1,2,3)
//index3  - eta (majorana) degree of freedom  (0,1,2,3)


	gsl_matrix* sigma[Nvar];
	for(int i=0;i<Nvar;i++)
	{
	    sigma[i]=gsl_matrix_calloc(2, 2);
	    if(i==0)
	    {
	    	gsl_matrix_set(sigma[i], 0, 0, 1.0);
	    	gsl_matrix_set(sigma[i], 1, 1, 1.0);
	    }
	    if(i==1)
	    {
	    	gsl_matrix_set(sigma[i], 0, 1, 1.0);
	    	gsl_matrix_set(sigma[i], 1, 0, 1.0);
	    }
	    if(i==2)
	    {
	    	gsl_matrix_set(sigma[i], 0, 1, 1.0);
	    	gsl_matrix_set(sigma[i], 1, 0, -1.0);
	    }
	    if(i==3)
	    {
	    	gsl_matrix_set(sigma[i], 0, 0, 1.0);
	    	gsl_matrix_set(sigma[i], 1, 1, -1.0);
	    }
	}    
	gsl_matrix* T[Nvar][Nvar][Nvar];
	bool  p_or_m[Nvar][Nvar][Nvar];
	for(int alpha=0; alpha<Nvar;alpha++)
	for(int beta=0; beta<Nvar;beta++)
	for(int gamma=0; gamma<Nvar;gamma++)
	{
	    T[alpha][beta][gamma]=gsl_matrix_calloc(Msize, Msize);
	    for(int i1=0; i1<Msize/4;i1++)
	    for(int i2=0; i2<Msize/4;i2++)
	    for(int i3=0; i3<Msize/4;i3++)
	    for(int j1=0; j1<Msize/4;j1++)
	    for(int j2=0; j2<Msize/4;j2++)
	    for(int j3=0; j3<Msize/4;j3++)
	    {
		gsl_matrix_set(T[alpha][beta][gamma], i1*(Msize/2)+i2*(Msize/4)+i3,  j1*(Msize/2)+j2*(Msize/4)+j3, 
		     gsl_matrix_get(sigma[alpha], i3, j3)*gsl_matrix_get(sigma[beta], i2, j2)*gsl_matrix_get(sigma[gamma], i1, j1));
	    }
 	    fprintf(file_out, "alpha=%d  beta=%d gamma=%d\n", alpha, beta, gamma);
	    print_matrix(T[alpha][beta][gamma], file_out);fflush(file_out);
	    fprintf(file_out, "\n\n\n\n");
	}
	gsl_matrix* IM;
	IM=gsl_matrix_calloc(Msize, Msize);
	for(int i=0; i<Msize;i++)
	    gsl_matrix_set(IM, i,i,-1.0);

	gsl_matrix* IP;
	IP=gsl_matrix_calloc(Msize, Msize);
	for(int i=0; i<Msize;i++)
	    gsl_matrix_set(IP, i,i,1.0);
	
	for(int alpha=0; alpha<Nvar;alpha++)
	for(int beta=0;  beta<Nvar; beta++)
	for(int gamma=0; gamma<Nvar;gamma++)
	{
	    fprintf(file_out, "alpha=%d  beta=%d\t gamma=%d\t", alpha, beta, gamma);
	    gsl_matrix* UU;
	    UU=gsl_matrix_calloc(Msize, Msize);
	    int res=gsl_blas_dgemm(CblasNoTrans, CblasNoTrans, 1.0, T[alpha][beta][gamma] ,T[alpha][beta][gamma] , 0.0, UU);
	    if(are_equal(UU, IP))
	    {
		p_or_m[alpha][beta][gamma]=true;
		fprintf(file_out, "T+\n");
	    }
	    else if(are_equal(UU, IM))
	    {
		p_or_m[alpha][beta][gamma]=false;
		fprintf(file_out, "T-\n");
	    }
	    else
	    {
		p_or_m[alpha][beta][gamma]=false;
		fprintf(file_out, "N\n");
	    }
	    
	    gsl_matrix_free(UU);
	}
	
	
	for(int count=0; count<system_size; count++)
	{
	    fprintf(file_out, "matrix to check %d:  sigma%d tau%d eta%d K \n", count,index1[count], index2[count], index3[count]);
	}    
	

	for(int count1=0; count1<system_size; count1++)
	{
	for(int count2=0; count2<system_size; count2++)
	{
		gsl_matrix* Left;
		Left=gsl_matrix_calloc(Msize, Msize);
		gsl_matrix* Right;
		Right=gsl_matrix_calloc(Msize, Msize);
		gsl_matrix* Right1;
		Right1=gsl_matrix_calloc(Msize, Msize);

		int res=gsl_blas_dgemm(CblasNoTrans, CblasNoTrans, 1.0, T[index1[count1]][index2[count1]][index3[count1]] , T[index1[count2]][index2[count2]][index3[count2]]  , 0.0, Left);
		res=gsl_blas_dgemm(CblasNoTrans, CblasNoTrans, 1.0, T[index1[count2]][index2[count2]][index3[count2]] , T[index1[count1]][index2[count1]][index3[count1]]  , 0.0, Right1);
		res=gsl_blas_dgemm(CblasNoTrans, CblasNoTrans, 1.0, Right1 , IM , 0.0, Right);
		if(count1!=count2)
		{
		    if(are_equal(Right, Left))
		    {
			fprintf(file_out, "0\t");
		    }
		    else
		    {
			fprintf(file_out, "N\t");
		    }
		}
		else 
		{
		    if(are_equal(Left, IM))
			fprintf(file_out, "-\t");
		    else if(are_equal(Left, IP))
			fprintf(file_out, "+\t");
		    else
		    	fprintf(file_out, "N\t");
		}
		
		
		gsl_matrix_free(Left);
		gsl_matrix_free(Right);
		gsl_matrix_free(Right1);
	}
	    	fprintf(file_out, "\n");
	}


	gsl_matrix_free(IM);
	gsl_matrix_free(IP);
	for(int alpha=0; alpha<Nvar;alpha++)
	for(int beta=0; beta<Nvar;beta++)
	for(int gamma=0; gamma<Nvar;gamma++)
	{
	    gsl_matrix_free(T[alpha][beta][gamma]);
	}
	for(int i=0;i<Nvar;i++)
	    gsl_matrix_free(sigma[i]);




    free(index1);
    free(index2);
    fclose(file_out);    
    return 0;
}