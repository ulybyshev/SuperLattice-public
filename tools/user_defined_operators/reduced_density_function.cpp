void  user_definition_ED_operators(general_lattice* Plat, qmc_potentials_squares* pot_d, qmc_potentials_squares* pot_c1, qmc_potentials_matrix* pot_c2, FILE* input_file)
{
//if function is empty- no observables are defined (no default ED observables)
//FOR USER DEFINITION - here we define each observable
   
    //safeguards to check that potentials are initiated:
    /*
    if(pot_d->flag_init )
    if(pot_c1->flag_init)
    if(pot_c2->flag_init)
    */

    //example - loop opver the whole lattice
    //for(int x_coordinate=0; x_coordinate<Plat->N1; x_coordinate++ )
    //for(int y_coordinate=0; y_coordinate<Plat->N2; y_coordinate++ )
    //for(int sublat=0; sublat<Plat->number_repeated_orbitals; sublat++ )

    //for density matrix of N_sites;
    /*
    Input file format:
    Nsites
    x y sublat - for each site
    .....
    offset - if any of this numbers is negative - default option of scanning through all operators
    operators per process
    process index
    */

    int N_sites_rho=2;

     if(input_file!=NULL)
     {
        fscanf(input_file, "%d", &N_sites_rho);
     }

    int* x_coordinates=new int[N_sites_rho];
    int* y_coordinates=new int[N_sites_rho];
    int* sublattices=new int[N_sites_rho];

    //sites definitions for reduced density matrix
    x_coordinates[0]=0;y_coordinates[0]=0;sublattices[0]=0;
    x_coordinates[1]=1;y_coordinates[1]=0;sublattices[1]=0;

    if(input_file!=NULL)
     {
            for(int index_point=0; index_point<N_sites_rho; index_point++)
            {
                fscanf(input_file, "%d%d%d",   &(x_coordinates[index_point]), &(y_coordinates[index_point]), &(sublattices[index_point]));
            }  
     }


    //array or creation-annihilation operators, organised in pairs - spin-up and spin down for each consequitive site
    general_operator* a_operators=new general_operator[N_sites_rho*2];//takes into account spin
    int operator_count=0;
    //projector to emty sites:
    general_operator P0_preliminary=1.0;
    //dimensionality of Hilbert space
    int  hilbert_space_dim=1;
    for(int index_site=0; index_site<N_sites_rho; index_site++)
    {
        a_operators[operator_count]=a_minus(x_coordinates[index_site], y_coordinates[index_site], sublattices[index_site], true);
        P0_preliminary=P0_preliminary*(~a_operators[operator_count]* a_operators[operator_count]);operator_count++;
        a_operators[operator_count]=a_minus(x_coordinates[index_site], y_coordinates[index_site], sublattices[index_site], false);
         P0_preliminary=P0_preliminary*( ~a_operators[operator_count]* a_operators[operator_count]);operator_count++;

         hilbert_space_dim=hilbert_space_dim*4;
    }
    general_operator P0=inverse_normal_ordering(&P0_preliminary);

    //global limitation on the number of operators:
    long int global_operator_min=0;
    long int global_operator_max=( (hilbert_space_dim*(hilbert_space_dim  +1  ))/2 );
    
    if(input_file!=NULL)
    {
        long int offset;
        long int operators_per_process;
        long int current_process_number;
        fscanf(input_file, "%ld%ld%ld", &offset,  &operators_per_process, &current_process_number);
        if(offset>=0  && operators_per_process>=0 && current_process_number>=0)
        {
         global_operator_min=offset+operators_per_process * current_process_number;
         global_operator_max=offset+operators_per_process * (current_process_number + 1);
        }
    }

    //double loop over indexes of vectors in Hilbert space
    long int global_operator_count=0;
    for(int vector_number1=0; vector_number1<hilbert_space_dim; vector_number1++)
    {
        bool* vector1=new bool[2*N_sites_rho];
        {
            int vector_res=vector_number1;
            int vector_factor=hilbert_space_dim/2;
            for(int local_index=0; local_index<2*N_sites_rho; local_index++)
            {
                vector1[local_index]=vector_res/vector_factor;
                vector_res=vector_res%vector_factor;
                vector_factor/=2;
            }
        }
        for(int vector_number2=vector_number1; vector_number2<hilbert_space_dim; vector_number2++) //upper triangle only - density matrix is hermitian
        {
            bool* vector2=new bool[2*N_sites_rho];
            {
                 int vector_res=vector_number2;
                int vector_factor=hilbert_space_dim/2;
                for(int local_index=0; local_index<2*N_sites_rho; local_index++)
                {
                    vector2[local_index]=vector_res/vector_factor;
                    vector_res=vector_res%vector_factor;
                    vector_factor/=2;
                }
            }
            //now construction of operator and its caption according to two binary arrays
            general_operator current_operator1=1.0;
            std::string current_caption;
            //creation operators relying on vector1
            int total_sign=0;
             for(int local_index=0; local_index<2*N_sites_rho; local_index++)
             {
                if(!vector1[local_index])
                {
                    current_operator1=current_operator1*a_operators[local_index];
                    total_sign+=local_index;
                }
                current_caption.push_back(vector1[local_index] ? '1' : '0');
             }
             if(total_sign%2==0)
                current_operator1=current_operator1*P0;
            else
                current_operator1=(-1.0)*current_operator1*P0;
             current_caption.push_back('_');
              //annihilation operators relying on vector2
             total_sign=0;
             for(int local_index=2*N_sites_rho-1; local_index>=0; local_index--)
             {
                if(!vector2[local_index])
                {
                    current_operator1=current_operator1*~a_operators[local_index];
                    total_sign+=local_index;
                }
                current_caption.push_back(vector2[2*N_sites_rho-1-local_index] ? '1' : '0'); //inverse order of operators after conjugation
             }
            if(total_sign%2==1)
                current_operator1=(-1.0)*current_operator1;

             //combining two parts together (except the main diagonal)   
              general_operator current_operator;
             if(vector_number1!=vector_number2)
             {
                general_operator current_operator2=~current_operator1;
                current_operator=1.0/sqrt(2.0) *(current_operator1 + current_operator2);
             }
             else
             {
                current_operator=current_operator1;
             }
            if(global_operator_count>=global_operator_min && global_operator_count<global_operator_max)
                PUSH_IN_STORAGE(current_operator, current_caption);
            global_operator_count++;

            delete[] vector2;
        }
        delete[] vector1;
    }

    //PUSH_IN_STORAGE(user_observable_Q0Q3, "Q0Q3");//push   into storage, caption in optional

    //possible  repetition for the next observable


//FOR USER DEFINITION - how many and which Euclidean time correlators to compute
    //PUSH_INDICES_IN_STORAGE(0,0);//first and second operator index (among previously defined equal time operators) for a correlator

    //possible repetition for the next correlator

  
}
