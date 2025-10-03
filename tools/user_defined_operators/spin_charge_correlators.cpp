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

    general_operator user_observable_part_number; //declaration of observable
    general_operator user_observable_kin_en;
    general_operator user_observable_pot_en;
    
    general_operator user_observable_S0S1;
    general_operator user_observable_S0S2;
    general_operator user_observable_S0S3;
    
    general_operator user_observable_Q0Q1;
    general_operator user_observable_Q0Q2;
    general_operator user_observable_Q0Q3;

    for(int x_coordinate=0; x_coordinate<Plat->N1; x_coordinate++ )
    for(int y_coordinate=0; y_coordinate<Plat->N2; y_coordinate++ )
    {
    
        general_operator a0[2];
        general_operator a1[2];
        general_operator a2[2];
        general_operator a3[2];

        for(int spin=0; spin<2; spin++)
        {
            //unit cell R0
            a0[spin]=a_minus(x_coordinate, y_coordinate, 0, spin);
            a1[spin]=a_minus((x_coordinate+1)%Plat->N1, y_coordinate, 0, spin);
            a2[spin]=a_minus(x_coordinate,(y_coordinate+1)%Plat->N2, 0, spin);
            a3[spin]=a_minus((x_coordinate+1)%Plat->N1,(y_coordinate+1)%Plat->N2, 0, spin);
        }
        
        user_observable_part_number=user_observable_part_number+ ~a0[0]*a0[0] + ~a0[1]*a0[1];
        user_observable_kin_en=user_observable_kin_en + (1.0/(double)(Plat->N1*Plat->N2)) * (~a0[0]*a1[0] + ~a0[1]*a1[1] + ~a1[0]*a0[0] + ~a1[1]*a0[1]   + 
                                                                      ~a0[0]*a2[0] + ~a0[1]*a2[1] + ~a2[0]*a0[0] + ~a2[1]*a0[1]  );
        user_observable_pot_en=user_observable_pot_en +  (1.0/(double)(Plat->N1*Plat->N2)) * ~a0[0]*a0[0] * ~a0[1]*a0[1];

        general_operator Sz_X0= ~a0[0]*a0[0] - ~a0[1]*a0[1];
        general_operator Sz_X1= ~a1[0]*a1[0] - ~a1[1]*a1[1];
        general_operator Sz_X2= ~a2[0]*a2[0] - ~a2[1]*a2[1];
        general_operator Sz_X3= ~a3[0]*a3[0] - ~a3[1]*a3[1];

        general_operator Q_X0= ~a0[0]*a0[0] + ~a0[1]*a0[1]-1;
        general_operator Q_X1= ~a1[0]*a1[0] + ~a1[1]*a1[1]-1;
        general_operator Q_X2= ~a2[0]*a2[0] + ~a2[1]*a2[1]-1;
        general_operator Q_X3= ~a3[0]*a3[0] + ~a3[1]*a3[1]-1;


        user_observable_S0S1=user_observable_S0S1 + (1.0/(double)(Plat->N1*Plat->N2)) * Sz_X0 * Sz_X1;
        user_observable_S0S2=user_observable_S0S2 + (1.0/(double)(Plat->N1*Plat->N2)) *  Sz_X0 * Sz_X2;
        user_observable_S0S3=user_observable_S0S3 + (1.0/(double)(Plat->N1*Plat->N2)) * Sz_X0 * Sz_X3;

        user_observable_Q0Q1=user_observable_Q0Q1 +(1.0/(double)(Plat->N1*Plat->N2)) *  Q_X0 * Q_X1;
        user_observable_Q0Q2=user_observable_Q0Q2 +(1.0/(double)(Plat->N1*Plat->N2)) * Q_X0 * Q_X2;
        user_observable_Q0Q3=user_observable_Q0Q3 +(1.0/(double)(Plat->N1*Plat->N2)) * Q_X0 * Q_X3;

    }

    PUSH_IN_STORAGE(user_observable_part_number, "part_number");//push   into storage 
    PUSH_IN_STORAGE(user_observable_kin_en, "kin_en");//push   into storage 
    PUSH_IN_STORAGE(user_observable_pot_en, "pot_en");//push   into storage 
    PUSH_IN_STORAGE( user_observable_S0S1, "S0S1");//push   into storage 
    PUSH_IN_STORAGE( user_observable_S0S2, "S0S2");//push   into storage 
    PUSH_IN_STORAGE( user_observable_S0S3, "S0S3");//push   into storage 
    PUSH_IN_STORAGE(user_observable_Q0Q1, "Q0Q1");//push   into storage 
    PUSH_IN_STORAGE(user_observable_Q0Q2, "Q0Q2");//push   into storage 
    PUSH_IN_STORAGE(user_observable_Q0Q3, "Q0Q3");//push   into storage 

    //possible  repetition for the next observable


//FOR USER DEFINITION - how many and which Euclidean time correlators to compute
    //PUSH_INDICES_IN_STORAGE(0,0);//first and second operator index (among previously defined equal time operators) for a correlator

    //possible repetition for the next correlator



}
