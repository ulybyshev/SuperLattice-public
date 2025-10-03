#ifndef   __QMC_PM
#define   __QMC_PM
#include <math.h>
#include <stdio.h>
#include <stdlib.h>


class pair
{
public:
	int n1;
	int n2;
	pair(int n1_in=0, int n2_in=0);
	~pair();
};


void permutation_from_sequence(int* permutations, int* sequence, int size);

class map
{
private:
    int* elements;
    int const_1;
    int const_h;
    int const_d;

    int index(int i, int j);

public:
    int N_elements;
    map(int N_in=2);
   
    ~map();
  
    
    int element_read(int i,int j);
    
    void element_write(int i, int j, int element);
   

    void initialize();
  
    void transpose();
   


    int detect_d(int row_number);//returns column number (second index) of the first D-element in current row
  

    int detect_h(int row_number);//returns column number (second index) of the first h-element in current row
   


    int d_number(int i, int j);//return index of d_element (if (i,j) is not a d-element, returns -1)
  


    int h_number(int i, int j);//return index of h_element (if (i,j) is not a d-element, returns -1)
   

    
    void print_map(FILE* file_out);
   

    void permutation_row(pair* A);
   


    void permutation_column(pair* A);
    

    int d_right_position(int i, int j); //return 0 if  false position, -1 if not d at current position, 1 if right position
   

    int h_right_position(int i, int j); //return 0 if  false position, -1 if not d at current position, 1 if right position
   
    int d_row(int d_number);//d_number - with const_d, returns -1 if it is not d
   

    int d_column(int d_number);//d_number - with const_d, returns -1 if it is not d
 

    int h_row(int h_number);//d_number - with const_d, returns -1 if it is not d
 

    int h_column(int h_number);//d_number - with const_d, returns -1 if it is not d
   

};


    int permute_d(map* A, pair** P, pair** Q, int start,  FILE* file_output=NULL);
   


    int permute_h(map* A, pair** P, pair** Q, int start, FILE* file_output=NULL);
    

    //indexes array should be already filled (by 0-1-2-3-... for example)
//direction==0 - in straight order, otherwise in inverse order
    void index_permutation(int vector_size, int* indexes, pair** P, int number_permutations, int direction=0);
    


/*example of usage
int main ()
{
    int count=0;
    FILE* log_file;
    map matrix(T_program);
    pair** P_col, **P_row;

    P_col=new pair*[2*T_program];
    P_row=new pair*[2*T_program];
    for(count=0;count<2*T_program;count++)
    {
	P_col[count]=new pair(0,0);
	P_row[count]=new pair(0,0);
    }


    matrix.initialize();

    log_file=fopen("maps_permutations.txt","w");
    count=0;
    count=permute_d(&matrix, P_col, P_row,count, log_file);
    fprintf(log_file,"\ncount=%d\n", count);
    fprintf(log_file,"\n\n+++++++++++++++++++++++++++++\n\n");fflush(log_file);
    count=permute_h(&matrix, P_col, P_row,count,log_file);

    fprintf(log_file,"\ncount=%d\n", count);
    fprintf(log_file,"\n\n+++++++++Permuations_column+++++++++++\n\n");fflush(log_file);
    for(count=0;count<2*T_program;count++)
    {
	fprintf(log_file, "%d\t%d\n", P_col[count]->n1, P_col[count]->n2);fflush(log_file);
    }

    fprintf(log_file,"\n\n+++++++++Permuations_row+++++++++++\n\n");fflush(log_file);
    for(count=0;count<2*T_program;count++)
    {
	fprintf(log_file, "%d\t%d\n", P_row[count]->n1, P_row[count]->n2);fflush(log_file);
    }

    fclose(log_file);
    for(count=0;count<2*T_program;count++)
    { delete P_col[count]; delete P_row[count];}
    delete[] P_col;
    delete[] P_row;
    return 0;
}

*/

 #endif