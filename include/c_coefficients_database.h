#ifndef   __SUPER_C_DATA
#define   __SUPER_C_DATA
#include "computational_routines.h"


class C_coefficients_database
{
public:
	unsigned long int* index;
	bool* flag_computed;
	complex* coefficient_up_down;
	complex* coefficient_up;
	complex* coefficient_down;
	
	bool no_save_data;//if true, prevents the modifications of the database (used in parallel regime)


	zero_modes* ZM;
	scattering_states* SC;

	bool flag_initialized;

	unsigned long int N_m;
	unsigned long int N_p;
	
	unsigned long int full_number_elements;
	unsigned long int number_computed_elements;
	unsigned long int current_array_size;

	C_coefficients_database();//empty constructor, all pointers set to zero, flag_initialized - false
	~C_coefficients_database();

	void format(zero_modes* ZM_in, scattering_states* SC_in);
	void increase_size();

	unsigned long int unique_index(int* flags, int* indexes);
	complex compute_from_database(int* flags, int* indexes, int spin_structure, double alpha);
	unsigned long int unique_index(signed char* flags, short int* indexes);
	complex compute_from_database(signed char* flags, short int* indexes, int spin_structure, double alpha);

//for statistics
	double count_from_memory;
	double count_total;
	void print_statistics(FILE* file_out);
};

extern C_coefficients_database  Global_C_database;



#endif


