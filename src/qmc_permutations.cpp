#include "QMC/permutations.h"
#include "complex.h"

pair::pair(int n1_in, int n2_in)
{
	n1=n1_in;
	n2=n2_in;
}
pair::~pair()
{;}


void permutation_from_sequence(int* permutations, int* sequence, int size)
{//memory should be initialized in advance (numeration in sequence is starting from 1, not from 0 !!!!)
    int count_seq;
    for(count_seq=0;count_seq<size;count_seq++)
	permutations[count_seq]=count_seq;
    for(count_seq=0;count_seq<size;count_seq++)
    {
	int res;
	res=permutations[sequence[count_seq]-1];
	permutations[sequence[count_seq]-1]=permutations[count_seq];
	permutations[count_seq]=res;
    }
}


int map::index(int i, int j)
    {return  i*N_elements+j;}

map::map(int N_in)
    {
	N_elements=N_in;
	elements=(int*) calloc(N_in*N_in, sizeof(int));
	const_1=1;
	const_h=-10;
	const_d=10;
    }
map::~map()
    {
	free(elements);
    }
    
int map::element_read(int i,int j)
    {return elements[index(i,j)];}
void map::element_write(int i, int j, int element)
    {elements[index(i,j)]=element;}

void map::initialize()
    {
	int i,j;
	for(i=0;i<N_elements;i++)
	for(j=0;j<N_elements;j++)
	{
	    element_write(i,j,0);
	}

	for(i=0;i<N_elements;i++)
	for(j=0;j<N_elements;j++)
	{
	    if(i==j)
	    element_write(i,j,const_1);
	    if(j==i+1  &&  i%2==0)
    	    element_write(i,j,const_h-i/2);
	    if(j==i+1  &&  i%2==1)
    	    element_write(i,j,const_d+i/2);

	    if(i==N_elements-1   && j==0)
    	    element_write(i,j,const_d+i/2);
	}
    }
void map::transpose()
    {
	int i,j;
	int buffer;
	for(i=0;i<N_elements;i++)
	for(j=0;j<N_elements;j++)
	{
	    buffer=element_read(i, j);
	    element_write(i,j,buffer);
	}
    }


int map::detect_d(int row_number)//returns column number (second index) of the first D-element in current row
    {//return -1 if no d in this row
	int  j=0;
	int element;
	int result=-1;
	for(j=0;j<N_elements;j++)
	{
	    element=element_read(row_number, j);
	    if(element>=const_d)
	    {result=j; break;}
	}
	return result;
    }

int map::detect_h(int row_number)//returns column number (second index) of the first h-element in current row
    {//return -1 if no h in this row
	int  j=0;
	int element;
	int result=-1;
	for(j=0;j<N_elements;j++)
	{
	    element=element_read(row_number, j);
	    if(element<=const_h)
	    {result=j; break;}
	}
	return result;
    }


int map::d_number(int i, int j)//return index of d_element (if (i,j) is not a d-element, returns -1)
    {
	if(element_read(i,j)>=const_d)
	    return element_read(i,j)-const_d;
	else
	    return -1;
    }


int map::h_number(int i, int j)//return index of h_element (if (i,j) is not a d-element, returns -1)
    {
	if(element_read(i,j)<=const_h)
	    return -element_read(i,j)+const_h;
	else
	    return -1;
    }

    
void map::print_map(FILE* file_out)
    {
	int i,j;
	for(i=0;i<N_elements;i++)
	{
    	    for(j=0;j<N_elements;j++)
	    {
		if(element_read(i,j)==0)
		{fprintf(file_out,"0\t"); fflush(file_out);}

		if(element_read(i,j)==const_1)
		{fprintf(file_out,"1\t"); fflush(file_out);}

		if(element_read(i,j)<=const_h)
		{fprintf(file_out,"h%d\t", h_number(i,j)); fflush(file_out);}

		if(element_read(i,j)>=const_d)

		{fprintf(file_out,"d%d\t",d_number(i,j) ); fflush(file_out);}
	    }
	    {fprintf(file_out,"\n"); fflush(file_out);}
	}
    }

void map::permutation_row(pair* A)
    {
	int i, buffer;
	if(A->n1!=A->n2)
	{
	for(i=0;i<N_elements;i++)
	{
	    buffer=element_read(A->n2,i);
	    element_write(A->n2,i,element_read(A->n1,i));
	    element_write(A->n1,i,buffer);
	}
	}
    }


void map::permutation_column(pair* A)
    {
	int i, buffer;
	if(A->n1!=A->n2)
	{
	for(i=0;i<N_elements;i++)
	{
	    buffer=element_read(i,A->n2);
	    element_write(i,A->n2,element_read(i,A->n1));
	    element_write(i,A->n1,buffer);
	}
	}
    }

int map::d_right_position(int i, int j) //return 0 if  false position, -1 if not d at current position, 1 if right position
    {
	int d_number=element_read(i,j);
	
	if(d_number<const_d)
	    return -1;

	d_number-=const_d;
	if( (i==d_number+N_elements/2   &&  j==d_number+1) ||  (i==N_elements-1  && j==0 && d_number==N_elements/2-1) )
	    return 1;
	else
	    return 0;
    }

int map::h_right_position(int i, int j) //return 0 if  false position, -1 if not d at current position, 1 if right position
    {
	int h_number=element_read(i,j);
	
	if(h_number>const_h)
	    return -1;

	h_number-=const_h;
	h_number=-h_number;
	if( (j==h_number+N_elements/2   &&  i==h_number) )
	    return 1;
	else
	    return 0;
    }

int map::d_row(int d_number)//d_number - with const_d, returns -1 if it is not d
    {
	if(d_number<const_d)
	    return -1;
	d_number-=const_d;
	return d_number+N_elements/2;
    }

int map::d_column(int d_number)//d_number - with const_d, returns -1 if it is not d
    {
	if(d_number<const_d)
	    return -1;
	d_number-=const_d;
	if(d_number!=N_elements/2-1)
	    return d_number+1;
	else
	    return 0;
    }

int map::h_row(int h_number)//d_number - with const_d, returns -1 if it is not d
    {
	if(h_number>const_h)
	    return -1;

	h_number-=const_h;
	h_number=-h_number;
	return h_number;
    }

int map::h_column(int h_number)//d_number - with const_d, returns -1 if it is not d
    {
	if(h_number>const_h)
	    return -1;
	h_number-=const_h;
	h_number=-h_number;
	return h_number+N_elements/2;
    }



    int permute_d(map* A, pair** P, pair** Q, int start,  FILE* file_output)
    {
	int i, number, output;
	int count=start;

	if(file_output!=NULL)
	{
	    fprintf(file_output,"initial matrix\n");
	    A->print_map(file_output);
	    fflush(file_output);
	}

	for(i=0;i<A->N_elements;i++)
	{
	    while(1)
	    {
		number=A->detect_d(i);
		if(number==-1)
		    break;
		
		output=A->d_right_position(i, number);
		if (output==0)
		{

		    P[count]->n1=number;
		    P[count]->n2=A->d_column(A->element_read(i,number));
		    Q[count]->n1=i;
		    Q[count]->n2=A->d_row(A->element_read(i,number));

		    A->permutation_column(P[count]);
		    if(file_output!=NULL)
		    {
			fprintf(file_output,"\n\n after permutaiton of columns %d %d\n", P[count]->n1, P[count]->n2);
			A->print_map(file_output);
			fflush(file_output);
		    }

		    A->permutation_row(Q[count]);
		    if(file_output!=NULL)
		    {
			fprintf(file_output,"\n\n after permutation of rows %d %d\n", Q[count]->n1, Q[count]->n2);
			A->print_map(file_output);
			fflush(file_output);
		    }
		    count++;
		}
		else
		    break;
	    }

	}
	return count;
    }


    int permute_h(map* A, pair** P, pair** Q, int start, FILE* file_output)
    {
	int i, number, output;
	int count=start;

	if(file_output!=NULL)
	{
	    fprintf(file_output,"initial matrix\n");
	    A->print_map(file_output);
	    fflush(file_output);
	}
	
	for(i=0;i<A->N_elements;i++)
	{
	    while(1)
	    {
		number=A->detect_h(i);
		if(number==-1)
		    break;
		
		output=A->h_right_position(i, number);
		if (output==0)
		{
		    P[count]->n1=number;
		    P[count]->n2=A->h_column(A->element_read(i,number));
		    Q[count]->n1=i;
		    Q[count]->n2=A->h_row(A->element_read(i,number));

		    A->permutation_column(P[count]);
		    if(file_output!=NULL)
		    {
			fprintf(file_output,"\n\n after permutation of columns %d %d\n", P[count]->n1, P[count]->n2);
			A->print_map(file_output);
			fflush(file_output);
		    }

		    A->permutation_row(Q[count]);
		    if(file_output!=NULL)
		    {
			fprintf(file_output,"\n\n after permutation of rows %d %d\n", Q[count]->n1, Q[count]->n2);
			A->print_map(file_output);
			fflush(file_output);
		    }
		    count++;

		}
		else
		    break;
	    }

	}
	return count;
    }

    //indexes array should be already filled (by 0-1-2-3-... for example)
//direction==0 - in straight order, otherwise in inverse order
    void index_permutation(int vector_size, int* indexes, pair** P, int number_permutations, int direction)
    {
	int i, buffer;
	if(direction==0)
	{
	    for(i=0;i<number_permutations;i++)
	    {
		buffer=indexes[P[i]->n1];
		indexes[P[i]->n1]=indexes[P[i]->n2];
		indexes[P[i]->n2]=buffer;
	    }
	}
	else
	{
	    for(i=number_permutations-1;i>=0;i--)
	    {
		buffer=indexes[P[i]->n1];
		indexes[P[i]->n1]=indexes[P[i]->n2];
		indexes[P[i]->n2]=buffer;
	    }
	}
    }

