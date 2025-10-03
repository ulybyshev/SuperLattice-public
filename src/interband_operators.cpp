#include "interband_operators.h"


int H_1el_excitations_complete_analytic(general_operator_analytic* operator_for_output, int index_zone, int index_state, zero_modes* ZM, scattering_states* SC)
{
		int indexes[4];
		int flags[4];
		for(int i=0; i<4;i++)
			flags[i]=0;


				//preparation of the interaction Hamiltonian
					bool flag_initiated=false;
					
					//4-fermionic terms
					int indexes_delta[4];
					for(int count_place=0;count_place<4;count_place++)
					{
						flags[0]=0;
						flags[1]=0;
						flags[2]=0;
						flags[3]=0;
						flags[count_place]=index_zone;
						for(int count1=0;count1<ZM->number_modes;count1++)
						for(int count2=0;count2<ZM->number_modes;count2++)
						for(int count3=0;count3<ZM->number_modes;count3++)
						{
							switch (count_place)
							{
    						case 0:
        					{
        						indexes[0]=index_state;
        						indexes[1]=count1;
        						indexes[2]=count2;
        						indexes[3]=count3;

        						if(index_zone<0)
        							indexes_delta[0]=0;
        						else
        							indexes_delta[0]=SC->number_modes_minus_up+ZM->number_modes;
        						
        						indexes_delta[1]=SC->number_modes_minus_up;
        						indexes_delta[2]=SC->number_modes_minus_up;
        						indexes_delta[3]=SC->number_modes_minus_up;
        						break;
							}
							case 1:
        					{
        						indexes[0]=count1;
        						indexes[1]=index_state;
        						indexes[2]=count2;
        						indexes[3]=count3;

        						if(index_zone<0)
        							indexes_delta[1]=0;
        						else
        							indexes_delta[1]=SC->number_modes_minus_up+ZM->number_modes;
        						
        						indexes_delta[0]=SC->number_modes_minus_up;
        						indexes_delta[2]=SC->number_modes_minus_up;
        						indexes_delta[3]=SC->number_modes_minus_up;
	       						break;
							}
      						case 2:
        					{
        						indexes[0]=count1;
        						indexes[1]=count2;
        						indexes[2]=index_state;
        						indexes[3]=count3;

        						if(index_zone<0)
        							indexes_delta[2]=0;
        						else
        							indexes_delta[2]=SC->number_modes_minus_up+ZM->number_modes;
        						
        						indexes_delta[0]=SC->number_modes_minus_up;
        						indexes_delta[1]=SC->number_modes_minus_up;
        						indexes_delta[3]=SC->number_modes_minus_up;        				
        						break;
							}
      						case 3:
        					{
        						indexes[0]=count1;
        						indexes[1]=count2;
        						indexes[2]=count3;
        						indexes[3]=index_state;

        						if(index_zone<0)
        							indexes_delta[3]=0;
        						else
        							indexes_delta[3]=SC->number_modes_minus_up+ZM->number_modes;
        						
        						indexes_delta[0]=SC->number_modes_minus_up;
        						indexes_delta[1]=SC->number_modes_minus_up;
        						indexes_delta[2]=SC->number_modes_minus_up;        				
        						break;
							}
       						default:
       						{
								return -6;
							}	
							}
							C_coefficient C_tilde(flags,indexes, false, 0, false);
							C_coefficient C_spin_up(flags,indexes, false, 1, false);
							C_coefficient C_spin_down(flags,indexes, false, -1, false);
			
                			operator_create_annihilate a1_spin_up(indexes_delta[0] + indexes[0],true);
                			operator_create_annihilate a1_spin_down(indexes_delta[0] + indexes[0],false);

                			operator_create_annihilate a2_spin_up(indexes_delta[1] + indexes[1],true);
                			operator_create_annihilate a2_spin_down(indexes_delta[1] + indexes[1],false);

                			operator_create_annihilate a3_spin_up(indexes_delta[2] + indexes[2],true);
                			operator_create_annihilate a3_spin_down(indexes_delta[2] + indexes[2],false);

                			operator_create_annihilate a4_spin_up(indexes_delta[3] + indexes[3],true);
                			operator_create_annihilate a4_spin_down(indexes_delta[3] + indexes[3],false);

                	
							general_operator_analytic tilde_term;
            				general_operator_analytic spin_up_term;
            				general_operator_analytic spin_down_term;

                			tilde_term=C_tilde*(~a1_spin_up*a2_spin_up*~a3_spin_down*a4_spin_down);
                			spin_up_term=C_spin_up*(~a1_spin_up*a2_spin_up*~a3_spin_up*a4_spin_up);
                			spin_down_term=C_spin_down*(~a1_spin_down*a2_spin_down*~a3_spin_down*a4_spin_down);

                			if(!flag_initiated)
                			{
                				*operator_for_output=tilde_term+spin_up_term+spin_down_term;
                				flag_initiated=true;
                			}
							else
							{
                				*operator_for_output=(*operator_for_output)+tilde_term+spin_up_term+spin_down_term;
							}
						}

					}

					//special 4-fermionic terms spin up -spin dpwn
					for(int count_place=0;count_place<4;count_place++)
					{
						for(int count1=0;count1<ZM->number_modes;count1++)
						for(int count_zone_ext=-1;count_zone_ext<2;count_zone_ext+=2)
						for(int count_ext=0;count_ext<(count_zone_ext<0 ? SC->number_modes_minus_up : SC->number_modes_plus_up);count_ext++)
						{
							switch (count_place)
							{
    						case 0:
        					{
        						flags[0]=index_zone;
        						flags[1]=0;
        						flags[2]=count_zone_ext;
        						flags[3]=count_zone_ext;

        						indexes[0]=index_state;
        						indexes[1]=count1;
        						indexes[2]=count_ext;
        						indexes[3]=count_ext;

        						indexes_delta[0]= (index_zone<0 ? 0 : SC->number_modes_minus_up+ZM->number_modes);
        						indexes_delta[1]=SC->number_modes_minus_up;
        						indexes_delta[2]=(count_zone_ext<0 ? 0 : SC->number_modes_minus_up+ZM->number_modes);
        						indexes_delta[3]=(count_zone_ext<0 ? 0 : SC->number_modes_minus_up+ZM->number_modes);
        						break;
							}
							case 1:
        					{
        						flags[0]=0;
        						flags[1]=index_zone;
        						flags[2]=count_zone_ext;
        						flags[3]=count_zone_ext;

        						indexes[0]=count1;
        						indexes[1]=index_state;
        						indexes[2]=count_ext;
        						indexes[3]=count_ext;

        						indexes_delta[0]= SC->number_modes_minus_up;
        						indexes_delta[1]=(index_zone<0 ? 0 : SC->number_modes_minus_up+ZM->number_modes);
        						indexes_delta[2]=(count_zone_ext<0 ? 0 : SC->number_modes_minus_up+ZM->number_modes);
        						indexes_delta[3]=(count_zone_ext<0 ? 0 : SC->number_modes_minus_up+ZM->number_modes);
        	
	       						break;
							}
      						case 2:
        					{
           						flags[0]=count_zone_ext;
        						flags[1]=count_zone_ext;
        						flags[2]=index_zone;
        						flags[3]=0;

        						indexes[0]=count_ext;
        						indexes[1]=count_ext;
        						indexes[2]=index_state;
        						indexes[3]=count1;

        						indexes_delta[0]=(count_zone_ext<0 ? 0 : SC->number_modes_minus_up+ZM->number_modes);
        						indexes_delta[1]=(count_zone_ext<0 ? 0 : SC->number_modes_minus_up+ZM->number_modes);
        						indexes_delta[2]=(index_zone<0 ? 0 : SC->number_modes_minus_up+ZM->number_modes);
        						indexes_delta[3]=SC->number_modes_minus_up;
        	   					break;
							}
      						case 3:
        					{
          						flags[0]=count_zone_ext;
        						flags[1]=count_zone_ext;
        						flags[2]=0;
        						flags[3]=index_zone;

        						indexes[0]=count_ext;
        						indexes[1]=count_ext;
        						indexes[2]=count1;
        						indexes[3]=index_state;

        						indexes_delta[0]=(count_zone_ext<0 ? 0 : SC->number_modes_minus_up+ZM->number_modes);
        						indexes_delta[1]=(count_zone_ext<0 ? 0 : SC->number_modes_minus_up+ZM->number_modes);
        						indexes_delta[2]=SC->number_modes_minus_up;
        						indexes_delta[3]=(index_zone<0 ? 0 : SC->number_modes_minus_up+ZM->number_modes);
         	     				break;
							}
       						default:
       						{
								return -6;
							}	
							}
							C_coefficient C_tilde(flags,indexes, false, 0, false);
			
                			operator_create_annihilate a1_spin_up(indexes_delta[0] + indexes[0],true);
                			operator_create_annihilate a1_spin_down(indexes_delta[0] + indexes[0],false);

                			operator_create_annihilate a2_spin_up(indexes_delta[1] + indexes[1],true);
                			operator_create_annihilate a2_spin_down(indexes_delta[1] + indexes[1],false);

                			operator_create_annihilate a3_spin_up(indexes_delta[2] + indexes[2],true);
                			operator_create_annihilate a3_spin_down(indexes_delta[2] + indexes[2],false);

                			operator_create_annihilate a4_spin_up(indexes_delta[3] + indexes[3],true);
                			operator_create_annihilate a4_spin_down(indexes_delta[3] + indexes[3],false);

							general_operator_analytic tilde_term;
            				tilde_term=C_tilde*(~a1_spin_up*a2_spin_up*~a3_spin_down*a4_spin_down);
          	
                			*operator_for_output=(*operator_for_output)+tilde_term;
							
						}

					}

					//special 4-fermionic terms spin up -spin up and spin down -spin down  (type 1)
					for(int count_place=0;count_place<4;count_place++)
					{
						for(int count1=0;count1<ZM->number_modes;count1++)
						for(int count_zone_ext=-1;count_zone_ext<2;count_zone_ext+=2)
						for(int count_ext=0;count_ext<(count_zone_ext<0 ? SC->number_modes_minus_up : SC->number_modes_plus_up);count_ext++)
						for(int current_spin=0;current_spin<=1;current_spin++)
						{
							switch (count_place)
							{
    						case 0:
        					{
        						flags[0]=index_zone;
        						flags[1]=0;
        						flags[2]=count_zone_ext;
        						flags[3]=count_zone_ext;

        						indexes[0]=index_state;
        						indexes[1]=count1;
        						indexes[2]=count_ext;
        						indexes[3]=count_ext;

        						indexes_delta[0]= (index_zone<0 ? 0 : SC->number_modes_minus_up+ZM->number_modes);
        						indexes_delta[1]=SC->number_modes_minus_up;
        						indexes_delta[2]=(count_zone_ext<0 ? 0 : SC->number_modes_minus_up+ZM->number_modes);
        						indexes_delta[3]=(count_zone_ext<0 ? 0 : SC->number_modes_minus_up+ZM->number_modes);
        						break;
							}
							case 1:
        					{
        						flags[0]=0;
        						flags[1]=index_zone;
        						flags[2]=count_zone_ext;
        						flags[3]=count_zone_ext;

        						indexes[0]=count1;
        						indexes[1]=index_state;
        						indexes[2]=count_ext;
        						indexes[3]=count_ext;

        						indexes_delta[0]= SC->number_modes_minus_up;
        						indexes_delta[1]=(index_zone<0 ? 0 : SC->number_modes_minus_up+ZM->number_modes);
        						indexes_delta[2]=(count_zone_ext<0 ? 0 : SC->number_modes_minus_up+ZM->number_modes);
        						indexes_delta[3]=(count_zone_ext<0 ? 0 : SC->number_modes_minus_up+ZM->number_modes);
        	
	       						break;
							}
      						case 2:
        					{
           						flags[0]=count_zone_ext;
        						flags[1]=count_zone_ext;
        						flags[2]=index_zone;
        						flags[3]=0;

        						indexes[0]=count_ext;
        						indexes[1]=count_ext;
        						indexes[2]=index_state;
        						indexes[3]=count1;

        						indexes_delta[0]=(count_zone_ext<0 ? 0 : SC->number_modes_minus_up+ZM->number_modes);
        						indexes_delta[1]=(count_zone_ext<0 ? 0 : SC->number_modes_minus_up+ZM->number_modes);
        						indexes_delta[2]=(index_zone<0 ? 0 : SC->number_modes_minus_up+ZM->number_modes);
        						indexes_delta[3]=SC->number_modes_minus_up;
        	   					break;
							}
      						case 3:
        					{
          						flags[0]=count_zone_ext;
        						flags[1]=count_zone_ext;
        						flags[2]=0;
        						flags[3]=index_zone;

        						indexes[0]=count_ext;
        						indexes[1]=count_ext;
        						indexes[2]=count1;
        						indexes[3]=index_state;

        						indexes_delta[0]=(count_zone_ext<0 ? 0 : SC->number_modes_minus_up+ZM->number_modes);
        						indexes_delta[1]=(count_zone_ext<0 ? 0 : SC->number_modes_minus_up+ZM->number_modes);
        						indexes_delta[2]=SC->number_modes_minus_up;
        						indexes_delta[3]=(index_zone<0 ? 0 : SC->number_modes_minus_up+ZM->number_modes);
         	     				break;
							}
       						default:
       						{
								return -6;
							}	
							}
							C_coefficient C_spin(flags,indexes, false, current_spin? 1 : -1, false);
			
                			operator_create_annihilate a1_spin(indexes_delta[0] + indexes[0],current_spin);
                			operator_create_annihilate a2_spin(indexes_delta[1] + indexes[1],current_spin);
                			operator_create_annihilate a3_spin(indexes_delta[2] + indexes[2],current_spin);
                			operator_create_annihilate a4_spin(indexes_delta[3] + indexes[3],current_spin);
                		              

            				general_operator_analytic spin_term;
             		
                			spin_term=C_spin*(~a1_spin*a2_spin*~a3_spin*a4_spin);

                			*operator_for_output=(*operator_for_output)+spin_term;
													
						}

					}
					//special 4-fermionic terms spin up -spin up and spin down -spin down  (type 2)
					for(int count_place=0;count_place<4;count_place++)
					{
						for(int count1=0;count1<ZM->number_modes;count1++)
						for(int count_zone_ext=-1;count_zone_ext<2;count_zone_ext+=2)
						for(int count_ext=0;count_ext<(count_zone_ext<0 ? SC->number_modes_minus_up : SC->number_modes_plus_up);count_ext++)
						for(int current_spin=0;current_spin<=1;current_spin++)
						{
							switch (count_place)
							{
    						case 0:
        					{
        						flags[0]=index_zone;
        						flags[1]=count_zone_ext;
        						flags[2]=count_zone_ext;
        						flags[3]=0;

        						indexes[0]=index_state;
        						indexes[1]=count_ext;
        						indexes[2]=count_ext;
        						indexes[3]=count1;

        						indexes_delta[0]= (index_zone<0 ? 0 : SC->number_modes_minus_up+ZM->number_modes);
        						indexes_delta[1]=(count_zone_ext<0 ? 0 : SC->number_modes_minus_up+ZM->number_modes);
        						indexes_delta[2]=(count_zone_ext<0 ? 0 : SC->number_modes_minus_up+ZM->number_modes);
        						indexes_delta[3]=SC->number_modes_minus_up;
        						break;
							}
							case 1:
        					{
        						flags[0]=count_zone_ext;
        						flags[1]=index_zone;
        						flags[2]=0;
        						flags[3]=count_zone_ext;

        						indexes[0]=count_ext;
        						indexes[1]=index_state;
        						indexes[2]=count1;
        						indexes[3]=count_ext;
	
        						indexes_delta[0]=(count_zone_ext<0 ? 0 : SC->number_modes_minus_up+ZM->number_modes);
        						indexes_delta[1]=(index_zone<0 ? 0 : SC->number_modes_minus_up+ZM->number_modes);
        						indexes_delta[2]= SC->number_modes_minus_up;
        						indexes_delta[3]=(count_zone_ext<0 ? 0 : SC->number_modes_minus_up+ZM->number_modes);
        	
	       						break;
							}
      						case 2:
        					{
         						flags[0]=count_zone_ext;
        						flags[1]=0;
        						flags[2]=index_zone;
        						flags[3]=count_zone_ext;

        						indexes[0]=count_ext;
        						indexes[1]=count1;
        						indexes[2]=index_state;
        						indexes[3]=count_ext;
	
        						indexes_delta[0]=(count_zone_ext<0 ? 0 : SC->number_modes_minus_up+ZM->number_modes);
        						indexes_delta[1]= SC->number_modes_minus_up;
        						indexes_delta[2]= (index_zone<0 ? 0 : SC->number_modes_minus_up+ZM->number_modes);
        						indexes_delta[3]=(count_zone_ext<0 ? 0 : SC->number_modes_minus_up+ZM->number_modes);
        	
	         	   				break;
							}
      						case 3:
        					{
      							flags[0]=0;
        						flags[1]=count_zone_ext;
        						flags[2]=count_zone_ext;
        						flags[3]=index_zone;

        						indexes[0]=count1;
        						indexes[1]=count_ext;
        						indexes[2]=count_ext;
        						indexes[3]=index_state;

        						indexes_delta[0]= SC->number_modes_minus_up;
        						indexes_delta[1]=(count_zone_ext<0 ? 0 : SC->number_modes_minus_up+ZM->number_modes);
        						indexes_delta[2]=(count_zone_ext<0 ? 0 : SC->number_modes_minus_up+ZM->number_modes);
        						indexes_delta[3]=(index_zone<0 ? 0 : SC->number_modes_minus_up+ZM->number_modes);
        	  	     				break;
							}
       						default:
       						{
								return -6;
							}	
							}
							C_coefficient C_spin(flags,indexes, false, current_spin? 1 : -1, false);
			
                			operator_create_annihilate a1_spin(indexes_delta[0] + indexes[0],current_spin);
                			operator_create_annihilate a2_spin(indexes_delta[1] + indexes[1],current_spin);
                			operator_create_annihilate a3_spin(indexes_delta[2] + indexes[2],current_spin);
                			operator_create_annihilate a4_spin(indexes_delta[3] + indexes[3],current_spin);
                		             

            				general_operator_analytic spin_term;
             		
                			spin_term=C_spin*(~a1_spin*a2_spin*~a3_spin*a4_spin);

                			*operator_for_output=(*operator_for_output)+spin_term;
													
						}

					}



					//two-fermionic terms
					int indexes2d_delta[2];
					int indexes2d[4];
					int flags2d[4];
					indexes2d[2]=0;
					indexes2d[3]=0;
					flags2d[2]=0;
					flags2d[3]=0;

					for(int count_place=0;count_place<2;count_place++)
					{
						flags2d[0]=0;
						flags2d[1]=0;
						flags2d[count_place]=index_zone;
						for(int count1=0;count1<ZM->number_modes;count1++)
						{
							switch (count_place)
							{
    						case 0:
        					{
        						indexes2d[0]=index_state;
        						indexes2d[1]=count1;

        						if(index_zone<0)
        							indexes2d_delta[0]=0;
        						else
        							indexes2d_delta[0]=SC->number_modes_minus_up+ZM->number_modes;
        						
        						indexes2d_delta[1]=SC->number_modes_minus_up;
        						break;
							}
							case 1:
        					{
        						indexes2d[0]=count1;
        						indexes2d[1]=index_state;


        						if(index_zone<0)
        							indexes2d_delta[1]=0;
        						else
        							indexes2d_delta[1]=SC->number_modes_minus_up+ZM->number_modes;
        						
        						indexes2d_delta[0]=SC->number_modes_minus_up;
	       						break;
							}
       						default:
       						{
								return -6;
							}	
							}
							C_coefficient D_spin_up(flags2d,indexes2d, true, 1, false);
							C_coefficient D_spin_down(flags2d,indexes2d, true, -1, false);


                			operator_create_annihilate a1_spin_up(indexes2d_delta[0] + indexes2d[0],true);
                			operator_create_annihilate a1_spin_down(indexes2d_delta[0] + indexes2d[0],false);

                			operator_create_annihilate a2_spin_up(indexes2d_delta[1] + indexes2d[1],true);
                			operator_create_annihilate a2_spin_down(indexes2d_delta[1] + indexes2d[1],false);


            				general_operator_analytic spin_up_term;
            				general_operator_analytic spin_down_term;

                			spin_up_term=D_spin_up*~a1_spin_up*a2_spin_up;
                			spin_down_term=D_spin_down*~a1_spin_down*a2_spin_down;

                			*operator_for_output=(*operator_for_output)-spin_up_term-spin_down_term;
							
						}
					}			


					return 1;
}



int H_2el_excitations_equalP_analytic(general_operator_analytic* operator_for_output, int index_zone, int index_state, zero_modes* ZM, scattering_states* SC)
{
	*operator_for_output=0.0;	
	int indexes[4];
	int indexes_delta[4];
	int flags[4];
	for(int i=0; i<4;i++)
		flags[i]=0;

	for(int count1=0;count1<ZM->number_modes;count1++)
	for(int count2=0;count2<ZM->number_modes;count2++)
	{
		    flags[0]=0;
        	flags[1]=index_zone;
        	flags[2]=0;
        	flags[3]=index_zone;

        	indexes[0]=count1;
        	indexes[1]=index_state;
        	indexes[2]=count2;
        	indexes[3]=index_state;

        	indexes_delta[0]= SC->number_modes_minus_up;
        	indexes_delta[1]=(index_zone<0 ? 0 : SC->number_modes_minus_up+ZM->number_modes);
        	indexes_delta[2]=SC->number_modes_minus_up;
        	indexes_delta[3]=(index_zone<0 ? 0 : SC->number_modes_minus_up+ZM->number_modes);
    

        	{
  					C_coefficient C_tilde(flags,indexes, false, 0, false);
			
                	operator_create_annihilate a1_spin_up(indexes_delta[0] + indexes[0],true);
                	operator_create_annihilate a2_spin_up(indexes_delta[1] + indexes[1],true);
                	operator_create_annihilate a3_spin_down(indexes_delta[2] + indexes[2],false);
              		operator_create_annihilate a4_spin_down(indexes_delta[3] + indexes[3],false);

					general_operator_analytic tilde_term;
            		tilde_term=C_tilde*(~a1_spin_up*a2_spin_up*~a3_spin_down*a4_spin_down);
          	
                	*operator_for_output=(*operator_for_output)+tilde_term;          

            }


		    flags[0]=index_zone;
        	flags[1]=0;
        	flags[2]=index_zone;
        	flags[3]=0;

        	indexes[0]=index_state;
        	indexes[1]=count1;
        	indexes[2]=index_state;
        	indexes[3]=count2;

         	indexes_delta[0]= (index_zone<0 ? 0 : SC->number_modes_minus_up+ZM->number_modes);
        	indexes_delta[1]= SC->number_modes_minus_up;
        	indexes_delta[2]= (index_zone<0 ? 0 : SC->number_modes_minus_up+ZM->number_modes);
        	indexes_delta[3]= SC->number_modes_minus_up;
   
        	{
  					C_coefficient C_tilde(flags,indexes, false, 0, false);
			
                	operator_create_annihilate a1_spin_up(indexes_delta[0] + indexes[0],true);
                	operator_create_annihilate a2_spin_up(indexes_delta[1] + indexes[1],true);
                	operator_create_annihilate a3_spin_down(indexes_delta[2] + indexes[2],false);
              		operator_create_annihilate a4_spin_down(indexes_delta[3] + indexes[3],false);

					general_operator_analytic tilde_term;
            		tilde_term=C_tilde*(~a1_spin_up*a2_spin_up*~a3_spin_down*a4_spin_down);
          	
                	*operator_for_output=(*operator_for_output)+tilde_term;          

            }
	}

	return 1;
}


int H_2el_excitations_up_down_analytic(general_operator_analytic* operator_for_output, int index_zoneP, int index_stateP,int index_zoneQ, int index_stateQ, zero_modes* ZM, scattering_states* SC,double alpha)
{
	* operator_for_output=0.0;	
	int indexes_PQ[4];
	int indexes_delta_PQ[4];
	int flags_PQ[4];


	int indexes_QP[4];
	int indexes_delta_QP[4];
	int flags_QP[4];

	for(int count_term_type=0; count_term_type<4;count_term_type++)
	{
		if(index_zoneP==index_zoneQ && index_stateP==index_stateQ)
			continue;

		for(int count1=0;count1<ZM->number_modes;count1++)
		for(int count2=0;count2<ZM->number_modes;count2++)
		{
			switch (count_term_type)
			{
    			case 0:
        		{
        			indexes_PQ[0]=count1;
        			indexes_PQ[1]=index_stateP;
        			indexes_PQ[2]=count2;
        			indexes_PQ[3]=index_stateQ;

          			indexes_QP[0]=count1;
        			indexes_QP[1]=index_stateQ;
        			indexes_QP[2]=count2;
        			indexes_QP[3]=index_stateP;      			

        			flags_PQ[0]=0;
        			flags_PQ[1]=index_zoneP;
        			flags_PQ[2]=0;
        			flags_PQ[3]=index_zoneQ;

       				flags_QP[0]=0;
        			flags_QP[1]=index_zoneQ;
        			flags_QP[2]=0;
        			flags_QP[3]=index_zoneP;

        			indexes_delta_PQ[0]=SC->number_modes_minus_up;
        			indexes_delta_PQ[1]=index_zoneP<0 ? 0 :  SC->number_modes_minus_up+ZM->number_modes;
        			indexes_delta_PQ[2]=SC->number_modes_minus_up;
        			indexes_delta_PQ[3]=index_zoneQ<0 ? 0 :  SC->number_modes_minus_up+ZM->number_modes;

        			indexes_delta_QP[0]=SC->number_modes_minus_up;
        			indexes_delta_QP[1]=index_zoneQ<0 ? 0 :  SC->number_modes_minus_up+ZM->number_modes;
        			indexes_delta_QP[2]=SC->number_modes_minus_up;
        			indexes_delta_QP[3]=index_zoneP<0 ? 0 :  SC->number_modes_minus_up+ZM->number_modes;


        			break;
				}
				case 1:
        		{
        			indexes_PQ[0]=index_stateP;
        			indexes_PQ[1]=count1;
        			indexes_PQ[2]=count2;
        			indexes_PQ[3]=index_stateQ;

          			indexes_QP[0]=index_stateQ;
        			indexes_QP[1]=count1;
        			indexes_QP[2]=count2;
        			indexes_QP[3]=index_stateP;      			

        			flags_PQ[0]=index_zoneP;
        			flags_PQ[1]=0;
        			flags_PQ[2]=0;
        			flags_PQ[3]=index_zoneQ;

       				flags_QP[0]=index_zoneQ;
        			flags_QP[1]=0;
        			flags_QP[2]=0;
        			flags_QP[3]=index_zoneP;

        			indexes_delta_PQ[0]=index_zoneP<0 ? 0 :  SC->number_modes_minus_up+ZM->number_modes;
        			indexes_delta_PQ[1]=SC->number_modes_minus_up;
        			indexes_delta_PQ[2]=SC->number_modes_minus_up;
        			indexes_delta_PQ[3]=index_zoneQ<0 ? 0 :  SC->number_modes_minus_up+ZM->number_modes;

        			indexes_delta_QP[0]=index_zoneQ<0 ? 0 :  SC->number_modes_minus_up+ZM->number_modes;
        			indexes_delta_QP[1]=SC->number_modes_minus_up;
        			indexes_delta_QP[2]=SC->number_modes_minus_up;
        			indexes_delta_QP[3]=index_zoneP<0 ? 0 :  SC->number_modes_minus_up+ZM->number_modes;

        			break;
				}
				 case 2:
        		{
        			indexes_PQ[0]=count1;
        			indexes_PQ[1]=index_stateP;
        			indexes_PQ[2]=index_stateQ;
        			indexes_PQ[3]=count2;

          			indexes_QP[0]=count1;
        			indexes_QP[1]=index_stateQ;
        			indexes_QP[2]=index_stateP;    
        			indexes_QP[3]=count2;		

        			flags_PQ[0]=0;
        			flags_PQ[1]=index_zoneP;
        			flags_PQ[2]=index_zoneQ;
        			flags_PQ[3]=0;

       				flags_QP[0]=0;
        			flags_QP[1]=index_zoneQ;
        			flags_QP[2]=index_zoneP;
        			flags_QP[3]=0;

        			indexes_delta_PQ[0]=SC->number_modes_minus_up;
        			indexes_delta_PQ[1]=index_zoneP<0 ? 0 :  SC->number_modes_minus_up+ZM->number_modes;
        			indexes_delta_PQ[2]=index_zoneQ<0 ? 0 :  SC->number_modes_minus_up+ZM->number_modes;
        			indexes_delta_PQ[3]=SC->number_modes_minus_up;

       				indexes_delta_QP[0]=SC->number_modes_minus_up;
        			indexes_delta_QP[1]=index_zoneQ<0 ? 0 :  SC->number_modes_minus_up+ZM->number_modes;
        			indexes_delta_QP[2]=index_zoneP<0 ? 0 :  SC->number_modes_minus_up+ZM->number_modes;
        			indexes_delta_QP[3]=SC->number_modes_minus_up;

        			break;
				}
				case 3:
        		{
        			indexes_PQ[0]=index_stateP;
        			indexes_PQ[1]=count1;
        			indexes_PQ[2]=index_stateQ;
        			indexes_PQ[3]=count2;

            			indexes_QP[0]=index_stateQ;
        			indexes_QP[1]=count1;
        			indexes_QP[2]=index_stateP;
        			indexes_QP[3]=count2;
			

        			flags_PQ[0]=index_zoneP;
        			flags_PQ[1]=0;
        			flags_PQ[2]=index_zoneQ;
        			flags_PQ[3]=0;

        			flags_QP[0]=index_zoneQ;
        			flags_QP[1]=0;
        			flags_QP[2]=index_zoneP;
        			flags_QP[3]=0;

        			indexes_delta_PQ[0]=index_zoneP<0 ? 0 :  SC->number_modes_minus_up+ZM->number_modes;
        			indexes_delta_PQ[1]=SC->number_modes_minus_up;
        			indexes_delta_PQ[2]=index_zoneQ<0 ? 0 :  SC->number_modes_minus_up+ZM->number_modes;
        			indexes_delta_PQ[3]=SC->number_modes_minus_up;

       				indexes_delta_QP[0]=index_zoneQ<0 ? 0 :  SC->number_modes_minus_up+ZM->number_modes;
        			indexes_delta_QP[1]=SC->number_modes_minus_up;
        			indexes_delta_QP[2]=index_zoneP<0 ? 0 :  SC->number_modes_minus_up+ZM->number_modes;
        			indexes_delta_QP[3]=SC->number_modes_minus_up;

        			break;
				}
				default:
       			{
					return -6;
				}	
			}
			C_coefficient C_tilde_PQ(flags_PQ,indexes_PQ, false, 0, false);
			C_coefficient C_tilde_QP(flags_QP,indexes_QP, false, 0, false);

 			general_operator_analytic tilde_term_PQ;
        	general_operator_analytic tilde_term_QP;
	        {
	        	operator_create_annihilate a1_spin_up(indexes_delta_PQ[0] + indexes_PQ[0],true);
            	operator_create_annihilate a2_spin_up(indexes_delta_PQ[1] + indexes_PQ[1],true);
            	operator_create_annihilate a3_spin_down(indexes_delta_PQ[2] + indexes_PQ[2],false);
            	operator_create_annihilate a4_spin_down(indexes_delta_PQ[3] + indexes_PQ[3],false);
            	
        	    tilde_term_PQ=C_tilde_PQ*~a1_spin_up*a2_spin_up*~a3_spin_down*a4_spin_down;
            }

	        {
	        	operator_create_annihilate a1_spin_up(indexes_delta_QP[0] + indexes_QP[0],true);
            	operator_create_annihilate a2_spin_up(indexes_delta_QP[1] + indexes_QP[1],true);
            	operator_create_annihilate a3_spin_down(indexes_delta_QP[2] + indexes_QP[2],false);
            	operator_create_annihilate a4_spin_down(indexes_delta_QP[3] + indexes_QP[3],false);
            	
        	    tilde_term_QP=C_tilde_QP*~a1_spin_up*a2_spin_up*~a3_spin_down*a4_spin_down;
            }

        	*operator_for_output=(*operator_for_output)+(tilde_term_PQ+tilde_term_QP);

		}


	}

	return 1;
}

int H_2el_excitations_one_spin_analytic(general_operator_analytic* operator_for_output, int index_zoneP, int index_stateP,int index_zoneQ, int index_stateQ, zero_modes* ZM, scattering_states* SC,double alpha, bool spin)
{
	* operator_for_output=0.0;	
	if(index_zoneP==index_zoneQ && index_stateP==index_stateQ)
		return 1;

	int indexes_PQ[4];
	int indexes_delta_PQ[4];
	int flags_PQ[4];


	int indexes_QP[4];
	int indexes_delta_QP[4];
	int flags_QP[4];

	for(int count_term_type=0; count_term_type<7;count_term_type++)
	for(int count1=0;count1<ZM->number_modes;count1++)
	for(int count2=0;count2<ZM->number_modes;count2++)
	{

		if(count_term_type==0 && spin)
		{
			indexes_PQ[2]=count1;
        	indexes_PQ[3]=count2;
        	indexes_PQ[0]=index_stateP;
        	indexes_PQ[1]=index_stateQ;

          	indexes_QP[2]=count1;
        	indexes_QP[3]=count2;
        	indexes_QP[0]=index_stateQ;
        	indexes_QP[1]=index_stateP;      			

        	flags_PQ[2]=0;
        	flags_PQ[3]=0;
        	flags_PQ[0]=index_zoneP;
        	flags_PQ[1]=index_zoneQ;

       		flags_QP[2]=0;
        	flags_QP[3]=0;
        	flags_QP[0]=index_zoneQ;
        	flags_QP[1]=index_zoneP;

        	indexes_delta_PQ[2]=SC->number_modes_minus_up;
        	indexes_delta_PQ[3]=SC->number_modes_minus_up;
        	indexes_delta_PQ[0]=index_zoneP<0 ? 0 :  SC->number_modes_minus_up+ZM->number_modes;
        	indexes_delta_PQ[1]=index_zoneQ<0 ? 0 :  SC->number_modes_minus_up+ZM->number_modes;

        	indexes_delta_QP[2]=SC->number_modes_minus_up;
        	indexes_delta_QP[3]=SC->number_modes_minus_up;
        	indexes_delta_QP[0]=index_zoneQ<0 ? 0 :  SC->number_modes_minus_up+ZM->number_modes;
        	indexes_delta_QP[1]=index_zoneP<0 ? 0 :  SC->number_modes_minus_up+ZM->number_modes;

        	C_coefficient C_tilde_PQ(flags_PQ,indexes_PQ, false, 0, false);
        	C_coefficient C_tilde_QP(flags_QP,indexes_QP, false, 0, false);
        	
 			general_operator_analytic tilde_term_PQ;
        	general_operator_analytic tilde_term_QP;
	    	{
	        	operator_create_annihilate a1(indexes_delta_PQ[0] + indexes_PQ[0],true);
            	operator_create_annihilate a2(indexes_delta_PQ[1] + indexes_PQ[1],true);
               	operator_create_annihilate a3(indexes_delta_PQ[2] + indexes_PQ[2],false);
            	operator_create_annihilate a4(indexes_delta_PQ[3] + indexes_PQ[3],false);
            	
        	    tilde_term_PQ=C_tilde_PQ*~a1*a2*~a3*a4;
       		 }
       		 {
	        	operator_create_annihilate a1(indexes_delta_QP[0] + indexes_QP[0],true);
            	operator_create_annihilate a2(indexes_delta_QP[1] + indexes_QP[1],true);
               	operator_create_annihilate a3(indexes_delta_QP[2] + indexes_QP[2],false);
            	operator_create_annihilate a4(indexes_delta_QP[3] + indexes_QP[3],false);
            	
        	    tilde_term_QP=C_tilde_QP*~a1*a2*~a3*a4;
       		 }

	   		*operator_for_output=(*operator_for_output)+(tilde_term_PQ+tilde_term_QP);

		}
		else if (count_term_type==0 && !spin)
		{
			indexes_PQ[0]=count1;
        	indexes_PQ[1]=count2;
        	indexes_PQ[2]=index_stateP;
        	indexes_PQ[3]=index_stateQ;

          	indexes_QP[0]=count1;
        	indexes_QP[1]=count2;
        	indexes_QP[2]=index_stateQ;
        	indexes_QP[3]=index_stateP;      			

        	flags_PQ[0]=0;
        	flags_PQ[1]=0;
        	flags_PQ[2]=index_zoneP;
        	flags_PQ[3]=index_zoneQ;

       		flags_QP[0]=0;
        	flags_QP[1]=0;
        	flags_QP[2]=index_zoneQ;
        	flags_QP[3]=index_zoneP;

        	indexes_delta_PQ[0]=SC->number_modes_minus_up;
        	indexes_delta_PQ[1]=SC->number_modes_minus_up;
        	indexes_delta_PQ[2]=index_zoneP<0 ? 0 :  SC->number_modes_minus_up+ZM->number_modes;
        	indexes_delta_PQ[3]=index_zoneQ<0 ? 0 :  SC->number_modes_minus_up+ZM->number_modes;

        	indexes_delta_QP[0]=SC->number_modes_minus_up;
        	indexes_delta_QP[1]=SC->number_modes_minus_up;
        	indexes_delta_QP[2]=index_zoneQ<0 ? 0 :  SC->number_modes_minus_up+ZM->number_modes;
        	indexes_delta_QP[3]=index_zoneP<0 ? 0 :  SC->number_modes_minus_up+ZM->number_modes;


			C_coefficient C_tilde_PQ(flags_PQ,indexes_PQ, false, 0, false);
			C_coefficient C_tilde_QP(flags_QP,indexes_QP, false, 0, false);
        	
 			general_operator_analytic tilde_term_PQ;
        	general_operator_analytic tilde_term_QP;
	    	{
	        	operator_create_annihilate a1(indexes_delta_PQ[0] + indexes_PQ[0],true);
            	operator_create_annihilate a2(indexes_delta_PQ[1] + indexes_PQ[1],true);
               	operator_create_annihilate a3(indexes_delta_PQ[2] + indexes_PQ[2],false);
            	operator_create_annihilate a4(indexes_delta_PQ[3] + indexes_PQ[3],false);
            	
        	    tilde_term_PQ=C_tilde_PQ*~a1*a2*~a3*a4;
       		 }
       		 {
	        	operator_create_annihilate a1(indexes_delta_QP[0] + indexes_QP[0],true);
            	operator_create_annihilate a2(indexes_delta_QP[1] + indexes_QP[1],true);
               	operator_create_annihilate a3(indexes_delta_QP[2] + indexes_QP[2],false);
            	operator_create_annihilate a4(indexes_delta_QP[3] + indexes_QP[3],false);
            	
        	    tilde_term_QP=C_tilde_QP*~a1*a2*~a3*a4;
       		 }

	   		*operator_for_output=(*operator_for_output)+(tilde_term_PQ+tilde_term_QP);

		}
		else
		{
			int place_P=0, place_Q=0;
			int place_1=0, place_2=0;
			switch (count_term_type)
			{
    			case 1:
        		{
        			place_P=2;place_Q=3;
        			place_1=0;place_2=1;
        			break;
        		}
        		case 2:
        		{
        			place_P=1;place_Q=3;
        			place_1=0;place_2=2;
        			break;
        		}
        		case 3:
        		{
        			place_P=0;place_Q=3;
        			place_1=1;place_2=2;
        			break;
        		}
        		case 4:
        		{
        			place_P=1;place_Q=2;
        			place_1=0;place_2=3;
        			break;
        		}
        		case 5:
        		{
        			place_P=0;place_Q=2;
        			place_1=1;place_2=3;
        			break;
        		}
        		case 6:
        		{
        			place_P=0;place_Q=1;
        			place_1=2;place_2=3;
        			break;
        		}
        		default:
       			{
					return -6;
				}
			}
			indexes_PQ[place_P]=index_stateP;
        	indexes_PQ[place_Q]=index_stateQ;
        	indexes_PQ[place_1]=count1;
        	indexes_PQ[place_2]=count2;

			indexes_QP[place_P]=index_stateQ;
        	indexes_QP[place_Q]=index_stateP;
        	indexes_QP[place_1]=count1;
        	indexes_QP[place_2]=count2;
			
			flags_PQ[place_P]=index_zoneP;
        	flags_PQ[place_Q]=index_zoneQ;
        	flags_PQ[place_1]=0;
        	flags_PQ[place_2]=0;

        	flags_QP[place_P]=index_zoneQ;
        	flags_QP[place_Q]=index_zoneP;
        	flags_QP[place_1]=0;
        	flags_QP[place_2]=0;

        	indexes_delta_PQ[place_P]=index_zoneP<0 ? 0 :  SC->number_modes_minus_up+ZM->number_modes;
        	indexes_delta_PQ[place_Q]=index_zoneQ<0 ? 0 :  SC->number_modes_minus_up+ZM->number_modes;
        	indexes_delta_PQ[place_1]=SC->number_modes_minus_up;
        	indexes_delta_PQ[place_2]=SC->number_modes_minus_up;

        	indexes_delta_QP[place_P]=index_zoneQ<0 ? 0 :  SC->number_modes_minus_up+ZM->number_modes;
        	indexes_delta_QP[place_Q]=index_zoneP<0 ? 0 :  SC->number_modes_minus_up+ZM->number_modes;
        	indexes_delta_QP[place_1]=SC->number_modes_minus_up;
        	indexes_delta_QP[place_2]=SC->number_modes_minus_up;
        		

        	C_coefficient C_spin_PQ(flags_PQ,indexes_PQ, false, spin? 1 : -1, false);
        	C_coefficient C_spin_QP(flags_QP,indexes_QP, false, spin? 1 : -1, false);

 			general_operator_analytic spin_term_PQ;
        	general_operator_analytic spin_term_QP;
	    	{
	        	operator_create_annihilate a1(indexes_delta_PQ[0] + indexes_PQ[0],spin);
            	operator_create_annihilate a2(indexes_delta_PQ[1] + indexes_PQ[1],spin);
               	operator_create_annihilate a3(indexes_delta_PQ[2] + indexes_PQ[2],spin);
            	operator_create_annihilate a4(indexes_delta_PQ[3] + indexes_PQ[3],spin);
            	
        	    spin_term_PQ=C_spin_PQ*~a1*a2*~a3*a4;
       		 }
       		 {
	        	operator_create_annihilate a1(indexes_delta_QP[0] + indexes_QP[0],spin);
            	operator_create_annihilate a2(indexes_delta_QP[1] + indexes_QP[1],spin);
               	operator_create_annihilate a3(indexes_delta_QP[2] + indexes_QP[2],spin);
            	operator_create_annihilate a4(indexes_delta_QP[3] + indexes_QP[3],spin);
            	
        	    spin_term_QP=C_spin_QP*~a1*a2*~a3*a4;
       		 }

	   		*operator_for_output=(*operator_for_output)+(spin_term_PQ+spin_term_QP);
		}
	}

	
					//two-fermionic terms
					int indexes2d_delta[2];
					int indexes2d[4];
					int flags2d[4];
					indexes2d[2]=0;
					indexes2d[3]=0;
					flags2d[2]=0;
					flags2d[3]=0;

					{
						flags2d[0]=index_zoneP;
						flags2d[1]=index_zoneQ;
        					indexes2d[0]=index_stateP;
        					indexes2d[1]=index_stateQ;
        					if(index_zoneP<0)
        						indexes2d_delta[0]=0;
        					else
        						indexes2d_delta[0]=SC->number_modes_minus_up+ZM->number_modes;

        					if(index_zoneQ<0)
        						indexes2d_delta[1]=0;
        					else
        						indexes2d_delta[1]=SC->number_modes_minus_up+ZM->number_modes;

						C_coefficient D_spin(flags2d,indexes2d, true, spin? 1 : -1, false);


                				operator_create_annihilate a1_spin(indexes2d_delta[0] + indexes2d[0],spin);
                				operator_create_annihilate a2_spin(indexes2d_delta[1] + indexes2d[1],spin);


            					general_operator_analytic spin_term;

                				spin_term=D_spin*~a1_spin*a2_spin;
                				*operator_for_output=(*operator_for_output)-spin_term;
							
						
					}

					{
						flags2d[0]=index_zoneQ;
						flags2d[1]=index_zoneP;
        					indexes2d[0]=index_stateQ;
        					indexes2d[1]=index_stateP;
        					if(index_zoneQ<0)
        						indexes2d_delta[0]=0;
        					else
        						indexes2d_delta[0]=SC->number_modes_minus_up+ZM->number_modes;

        					if(index_zoneP<0)
        						indexes2d_delta[1]=0;
        					else
        						indexes2d_delta[1]=SC->number_modes_minus_up+ZM->number_modes;

						C_coefficient D_spin(flags2d,indexes2d, true, spin? 1 : -1, false);

                				operator_create_annihilate a1_spin(indexes2d_delta[0] + indexes2d[0],spin);
                				operator_create_annihilate a2_spin(indexes2d_delta[1] + indexes2d[1],spin);

            					general_operator_analytic spin_term;

                				spin_term=D_spin*~a1_spin*a2_spin;
                				*operator_for_output=(*operator_for_output)-spin_term;
							
						
					}


//special (vacuum) 4-fermionic terms
	for(int count_zone_ext=-1;count_zone_ext<2;count_zone_ext+=2)
	for(int count_ext=0;count_ext<(count_zone_ext<0 ? SC->number_modes_minus_up : SC->number_modes_plus_up);count_ext++)
	for(int count_term=0; count_term<5;count_term++)
	{

	    
		if(count_term==0 && spin)
		{
		    
		indexes_PQ[2]=count_ext;
        	indexes_PQ[3]=count_ext;
        	indexes_PQ[0]=index_stateP;
        	indexes_PQ[1]=index_stateQ;

          	indexes_QP[2]=count_ext;
        	indexes_QP[3]=count_ext;
        	indexes_QP[0]=index_stateQ;
        	indexes_QP[1]=index_stateP;      			

        	flags_PQ[2]=count_zone_ext;
        	flags_PQ[3]=count_zone_ext;
        	flags_PQ[0]=index_zoneP;
        	flags_PQ[1]=index_zoneQ;

       		flags_QP[2]=count_zone_ext;
        	flags_QP[3]=count_zone_ext;
        	flags_QP[0]=index_zoneQ;
        	flags_QP[1]=index_zoneP;

        	indexes_delta_PQ[2]=count_zone_ext<0 ? 0 :  SC->number_modes_minus_up+ZM->number_modes;
        	indexes_delta_PQ[3]=count_zone_ext<0 ? 0 :  SC->number_modes_minus_up+ZM->number_modes;
        	indexes_delta_PQ[0]=index_zoneP<0 ? 0 :  SC->number_modes_minus_up+ZM->number_modes;
        	indexes_delta_PQ[1]=index_zoneQ<0 ? 0 :  SC->number_modes_minus_up+ZM->number_modes;

        	indexes_delta_QP[2]=count_zone_ext<0 ? 0 :  SC->number_modes_minus_up+ZM->number_modes;
        	indexes_delta_QP[3]=count_zone_ext<0 ? 0 :  SC->number_modes_minus_up+ZM->number_modes;
        	indexes_delta_QP[0]=index_zoneQ<0 ? 0 :  SC->number_modes_minus_up+ZM->number_modes;
        	indexes_delta_QP[1]=index_zoneP<0 ? 0 :  SC->number_modes_minus_up+ZM->number_modes;

        	C_coefficient C_tilde_PQ(flags_PQ,indexes_PQ, false, 0, false);
        	C_coefficient C_tilde_QP(flags_QP,indexes_QP, false, 0, false);
        	
 		general_operator_analytic tilde_term_PQ;
        	general_operator_analytic tilde_term_QP;
	    	{
	    	    operator_create_annihilate a1(indexes_delta_PQ[0] + indexes_PQ[0],true);
            	    operator_create_annihilate a2(indexes_delta_PQ[1] + indexes_PQ[1],true);
               	    operator_create_annihilate a3(indexes_delta_PQ[2] + indexes_PQ[2],false);
            	    operator_create_annihilate a4(indexes_delta_PQ[3] + indexes_PQ[3],false);
            	    tilde_term_PQ=C_tilde_PQ*~a1*a2*~a3*a4;
       		 }
       		 {
	        	operator_create_annihilate a1(indexes_delta_QP[0] + indexes_QP[0],true);
            		operator_create_annihilate a2(indexes_delta_QP[1] + indexes_QP[1],true);
               		operator_create_annihilate a3(indexes_delta_QP[2] + indexes_QP[2],false);
            		operator_create_annihilate a4(indexes_delta_QP[3] + indexes_QP[3],false);
            		tilde_term_QP=C_tilde_QP*~a1*a2*~a3*a4;
       		 }

	   	*operator_for_output=(*operator_for_output)+(tilde_term_PQ+tilde_term_QP);
		}
		else if (count_term==0 && !spin) 
		{
		indexes_PQ[0]=count_ext;
        	indexes_PQ[1]=count_ext;
        	indexes_PQ[2]=index_stateP;
        	indexes_PQ[3]=index_stateQ;

          	indexes_QP[0]=count_ext;
        	indexes_QP[1]=count_ext;
        	indexes_QP[2]=index_stateQ;
        	indexes_QP[3]=index_stateP;      			

        	flags_PQ[0]=count_zone_ext;
        	flags_PQ[1]=count_zone_ext;
        	flags_PQ[2]=index_zoneP;
        	flags_PQ[3]=index_zoneQ;

       		flags_QP[0]=count_zone_ext;
        	flags_QP[1]=count_zone_ext;
        	flags_QP[2]=index_zoneQ;
        	flags_QP[3]=index_zoneP;

        	indexes_delta_PQ[0]=count_zone_ext<0 ? 0 :  SC->number_modes_minus_up+ZM->number_modes;
        	indexes_delta_PQ[1]=count_zone_ext<0 ? 0 :  SC->number_modes_minus_up+ZM->number_modes;
        	indexes_delta_PQ[2]=index_zoneP<0 ? 0 :  SC->number_modes_minus_up+ZM->number_modes;
        	indexes_delta_PQ[3]=index_zoneQ<0 ? 0 :  SC->number_modes_minus_up+ZM->number_modes;

        	indexes_delta_QP[0]=count_zone_ext<0 ? 0 :  SC->number_modes_minus_up+ZM->number_modes;
        	indexes_delta_QP[1]=count_zone_ext<0 ? 0 :  SC->number_modes_minus_up+ZM->number_modes;
        	indexes_delta_QP[2]=index_zoneQ<0 ? 0 :  SC->number_modes_minus_up+ZM->number_modes;
        	indexes_delta_QP[3]=index_zoneP<0 ? 0 :  SC->number_modes_minus_up+ZM->number_modes;

        	C_coefficient C_tilde_PQ(flags_PQ,indexes_PQ, false, 0, false);
        	C_coefficient C_tilde_QP(flags_QP,indexes_QP, false, 0, false);
        	
 		general_operator_analytic tilde_term_PQ;
        	general_operator_analytic tilde_term_QP;
	    	{
	    	    operator_create_annihilate a1(indexes_delta_PQ[0] + indexes_PQ[0],true);
            	    operator_create_annihilate a2(indexes_delta_PQ[1] + indexes_PQ[1],true);
               	    operator_create_annihilate a3(indexes_delta_PQ[2] + indexes_PQ[2],false);
            	    operator_create_annihilate a4(indexes_delta_PQ[3] + indexes_PQ[3],false);
            	    tilde_term_PQ=C_tilde_PQ*~a1*a2*~a3*a4;
       		 }
       		 {
	        	operator_create_annihilate a1(indexes_delta_QP[0] + indexes_QP[0],true);
            		operator_create_annihilate a2(indexes_delta_QP[1] + indexes_QP[1],true);
               		operator_create_annihilate a3(indexes_delta_QP[2] + indexes_QP[2],false);
            		operator_create_annihilate a4(indexes_delta_QP[3] + indexes_QP[3],false);
            		tilde_term_QP=C_tilde_QP*~a1*a2*~a3*a4;
       		 }

	   	*operator_for_output=(*operator_for_output)+(tilde_term_PQ+tilde_term_QP);

		}
		else
		{
			int place_P=0, place_Q=0;
			int placeK_1=0, placeK_2=0;
			switch (count_term)
			{
        		case 1:
        		{
        			place_P=2;place_Q=3;
        			placeK_1=0;placeK_2=1;
        			break;
        		}
        		case 2:
        		{
        			place_P=0;place_Q=3;
        			placeK_1=1;placeK_2=2;
        			break;
        		}
        		case 3:
        		{
        			place_P=1;place_Q=2;
        			placeK_1=0;placeK_2=3;
        			break;
        		}
        		case 4:
        		{
        			place_P=0;place_Q=1;
        			placeK_1=2;placeK_2=3;
        			break;
        		}
        		default:
       			{
				return -6;
			}
			}
			indexes_PQ[place_P]=index_stateP;
        		indexes_PQ[place_Q]=index_stateQ;
        		indexes_PQ[placeK_1]=count_ext;
        		indexes_PQ[placeK_2]=count_ext;

			indexes_QP[place_P]=index_stateQ;
        		indexes_QP[place_Q]=index_stateP;
        		indexes_QP[placeK_1]=count_ext;
        		indexes_QP[placeK_2]=count_ext;
			
			flags_PQ[place_P]=index_zoneP;
        		flags_PQ[place_Q]=index_zoneQ;
        		flags_PQ[placeK_1]=count_zone_ext;
        		flags_PQ[placeK_2]=count_zone_ext;

        		flags_QP[place_P]=index_zoneQ;
        		flags_QP[place_Q]=index_zoneP;
        		flags_QP[placeK_1]=count_zone_ext;
        		flags_QP[placeK_2]=count_zone_ext;

        		indexes_delta_PQ[place_P]=index_zoneP<0 ? 0 :  SC->number_modes_minus_up+ZM->number_modes;
        		indexes_delta_PQ[place_Q]=index_zoneQ<0 ? 0 :  SC->number_modes_minus_up+ZM->number_modes;
        		indexes_delta_PQ[placeK_1]=count_zone_ext<0 ? 0 :  SC->number_modes_minus_up+ZM->number_modes;
        		indexes_delta_PQ[placeK_2]=count_zone_ext<0 ? 0 :  SC->number_modes_minus_up+ZM->number_modes;

        		indexes_delta_QP[place_P]=index_zoneQ<0 ? 0 :  SC->number_modes_minus_up+ZM->number_modes;
        		indexes_delta_QP[place_Q]=index_zoneP<0 ? 0 :  SC->number_modes_minus_up+ZM->number_modes;
        		indexes_delta_QP[placeK_1]=count_zone_ext<0 ? 0 :  SC->number_modes_minus_up+ZM->number_modes;
        		indexes_delta_QP[placeK_2]=count_zone_ext<0 ? 0 :  SC->number_modes_minus_up+ZM->number_modes;



        		C_coefficient C_spin_PQ(flags_PQ,indexes_PQ, false, spin? 1 : -1, false);
        		C_coefficient C_spin_QP(flags_QP,indexes_QP, false, spin? 1 : -1, false);

 			general_operator_analytic spin_term_PQ;
        		general_operator_analytic spin_term_QP;
	    		{
	        	    operator_create_annihilate a1(indexes_delta_PQ[0] + indexes_PQ[0],spin);
        		    operator_create_annihilate a2(indexes_delta_PQ[1] + indexes_PQ[1],spin);
               		    operator_create_annihilate a3(indexes_delta_PQ[2] + indexes_PQ[2],spin);
            		    operator_create_annihilate a4(indexes_delta_PQ[3] + indexes_PQ[3],spin);
            	            spin_term_PQ=C_spin_PQ*~a1*a2*~a3*a4;
       			}
       			{
	        	    operator_create_annihilate a1(indexes_delta_QP[0] + indexes_QP[0],spin);
            		    operator_create_annihilate a2(indexes_delta_QP[1] + indexes_QP[1],spin);
               		    operator_create_annihilate a3(indexes_delta_QP[2] + indexes_QP[2],spin);
        		    operator_create_annihilate a4(indexes_delta_QP[3] + indexes_QP[3],spin);
            	
        		    spin_term_QP=C_spin_QP*~a1*a2*~a3*a4;
       			}

	   		*operator_for_output=(*operator_for_output)+(spin_term_PQ+spin_term_QP);
		}
    }

	return 1;
}




int H_3el_excitations_equalP_analytic(general_operator_analytic* operator_for_output, int index_zoneP, int index_stateP,int index_zoneQ, int index_stateQ, zero_modes* ZM, scattering_states* SC,double alpha)
{
	* operator_for_output=0.0;	
	int indexes[4];
	int indexes_delta[4];
	int flags[4];


	for(int count_term=0; count_term<4;count_term++)
	{
		if(index_zoneP==index_zoneQ && index_stateP==index_stateQ)
			continue;

		for(int count1=0;count1<ZM->number_modes;count1++)
		{
			int placeC,placeP_1,placeP_2,placeQ;
			switch (count_term)
			{
        		case 0:
        		{
        			placeC=0;placeQ=2;
        			placeP_1=1;placeP_2=3;
        			break;
        		}
        		case 1:
        		{
        			placeC=1;placeQ=3;
        			placeP_1=0;placeP_2=2;
       			break;
        		}
        		case 2:
        		{
         			placeC=2;placeQ=0;
        			placeP_1=1;placeP_2=3;
       			break;
        		}
        		case 3:
        		{
         			placeC=3;placeQ=1;
        			placeP_1=0;placeP_2=2;
        			break;
        		}
        		default:
       			{
					return -6;
				}
			}

			indexes[placeP_1]=index_stateP;
        	indexes[placeP_2]=index_stateP;
        	indexes[placeQ]=index_stateQ;
        	indexes[placeC]=count1;

			
			flags[placeP_1]=index_zoneP;
        	flags[placeP_2]=index_zoneP;
        	flags[placeQ]=index_zoneQ;
        	flags[placeC]=0;

      		indexes_delta[placeP_1]=index_zoneP<0 ? 0 :  SC->number_modes_minus_up+ZM->number_modes;
        	indexes_delta[placeP_2]=index_zoneP<0 ? 0 :  SC->number_modes_minus_up+ZM->number_modes;
        	indexes_delta[placeQ]=index_zoneQ<0 ? 0 :  SC->number_modes_minus_up+ZM->number_modes;;
        	indexes_delta[placeC]=SC->number_modes_minus_up;

			{
  					C_coefficient C_tilde(flags,indexes, false, 0, false);
			
                	operator_create_annihilate a1_spin_up(indexes_delta[0] + indexes[0],true);
                	operator_create_annihilate a2_spin_up(indexes_delta[1] + indexes[1],true);
                	operator_create_annihilate a3_spin_down(indexes_delta[2] + indexes[2],false);
              		operator_create_annihilate a4_spin_down(indexes_delta[3] + indexes[3],false);

					general_operator_analytic tilde_term;
            		tilde_term=C_tilde*(~a1_spin_up*a2_spin_up*~a3_spin_down*a4_spin_down);
          	
                	*operator_for_output=(*operator_for_output)+tilde_term;          
            }


		}
	}

	return 1;
}

int H_3el_excitations_up_down_analytic(general_operator_analytic* operator_for_output, 
	int index_zoneP, int index_stateP,int index_zoneQ, int index_stateQ,int index_zoneR, int index_stateR, 
		zero_modes* ZM, scattering_states* SC,double alpha)
{
	* operator_for_output=0.0;	
	int indexes[4];
	int indexes_delta[4];
	int flags[4];



	if( (index_zoneP==index_zoneQ && index_stateP==index_stateQ) ||  
		(index_zoneP==index_zoneR && index_stateP==index_stateR) ||
		(index_zoneQ==index_zoneR && index_stateQ==index_stateR) )
			return 1;
	
	for(int count1=0;count1<ZM->number_modes;count1++)
	{
		for(int count_term_type=0; count_term_type<4;count_term_type++)
		{	
	
			int place_P, place_Q, place_R, place0;
			switch (count_term_type)
			{
    			case 0:
        		{
      				place0=0;place_P=1;place_Q=2; place_R=3; 
        			break;
				}
				case 1:
        		{
  					place_P=0;place0=1;place_Q=2; place_R=3; 
        			break;
				}
				 case 2:
        		{
     				place_P=0;place_Q=1;place0=2; place_R=3; 
        			break;
				}
				case 3:
        		{
    				place_P=0;place_Q=1; place_R=2;  place0=3;   
        			break;
				}
				default:
       			{
					return -6;
				}	
			}
			for(int count_permutation=0;count_permutation<6;count_permutation++)
			{
				int place_chi1, place_chi2, place_chi3;
				switch (count_permutation)
				{
    				case 0:
        			{place_chi1=place_P;place_chi2=place_Q; place_chi3=place_R; break;}
        			case 1:
        			{place_chi3=place_P;place_chi1=place_Q; place_chi2=place_R; break;}
        			case 2:
        			{place_chi2=place_P;place_chi3=place_Q; place_chi1=place_R; break;}
        			case 3:
        			{place_chi3=place_P;place_chi2=place_Q; place_chi1=place_R; break;}
        			case 4:
        			{place_chi1=place_P;place_chi3=place_Q; place_chi2=place_R; break;}
        			case 5:
        			{place_chi2=place_P;place_chi1=place_Q; place_chi3=place_R; break;}
					default:
       				{
						return -6;
					}	
				}
				indexes[place0]=count1;
				indexes[place_chi1]=index_stateP;
				indexes[place_chi2]=index_stateQ;
				indexes[place_chi3]=index_stateR;

				flags[place0]=0;
				flags[place_chi1]=index_zoneP;
				flags[place_chi2]=index_zoneQ;
				flags[place_chi3]=index_zoneR;

				indexes_delta[place0]=SC->number_modes_minus_up;
				indexes_delta[place_chi1]=index_zoneP<0 ? 0 :  SC->number_modes_minus_up+ZM->number_modes;
				indexes_delta[place_chi2]=index_zoneQ<0 ? 0 :  SC->number_modes_minus_up+ZM->number_modes;
				indexes_delta[place_chi3]=index_zoneR<0 ? 0 :  SC->number_modes_minus_up+ZM->number_modes;

				C_coefficient C_tilde(flags,indexes, false, 0, false);
				general_operator_analytic tilde_term;
	        	{
	        		operator_create_annihilate a1_spin_up(indexes_delta[0] + indexes[0],true);
            		operator_create_annihilate a2_spin_up(indexes_delta[1] + indexes[1],true);
            		operator_create_annihilate a3_spin_down(indexes_delta[2] + indexes[2],false);
            		operator_create_annihilate a4_spin_down(indexes_delta[3] + indexes[3],false);
            	
        	    	tilde_term=C_tilde*~a1_spin_up*a2_spin_up*~a3_spin_down*a4_spin_down;
           		}
           		*operator_for_output=(*operator_for_output)+tilde_term;

			}
		}

	}
	return 1;
}






int H_3el_excitations_one_spin_analytic(general_operator_analytic* operator_for_output, 
	int index_zoneP, int index_stateP,int index_zoneQ, int index_stateQ,int index_zoneR, int index_stateR, 
		zero_modes* ZM, scattering_states* SC,double alpha, bool spin)
{
	* operator_for_output=0.0;	
	int indexes[4];
	int indexes_delta[4];
	int flags[4];



	if( (index_zoneP==index_zoneQ && index_stateP==index_stateQ) ||  
		(index_zoneP==index_zoneR && index_stateP==index_stateR) ||
		(index_zoneQ==index_zoneR && index_stateQ==index_stateR) )
			return 1;
	
	for(int count1=0;count1<ZM->number_modes;count1++)
	{
		for(int count_term_type=0; count_term_type<4;count_term_type++)
		{	
	
			int place_P, place_Q, place_R, place0;
			switch (count_term_type)
			{
    			case 0:
        		{
      				place0=0;place_P=1;place_Q=2; place_R=3; 
        			break;
				}
				case 1:
        		{
  					place_P=0;place0=1;place_Q=2; place_R=3; 
        			break;
				}
				 case 2:
        		{
     				place_P=0;place_Q=1;place0=2; place_R=3; 
        			break;
				}
				case 3:
        		{
    				place_P=0;place_Q=1; place_R=2;  place0=3;   
        			break;
				}
				default:
       			{
					return -6;
				}	
			}
			for(int count_permutation=0;count_permutation<6;count_permutation++)
			{
				int place_chi1, place_chi2, place_chi3;
				switch (count_permutation)
				{
    				case 0:
        			{place_chi1=place_P;place_chi2=place_Q; place_chi3=place_R; break;}
        			case 1:
        			{place_chi3=place_P;place_chi1=place_Q; place_chi2=place_R; break;}
        			case 2:
        			{place_chi2=place_P;place_chi3=place_Q; place_chi1=place_R; break;}
        			case 3:
        			{place_chi3=place_P;place_chi2=place_Q; place_chi1=place_R; break;}
        			case 4:
        			{place_chi1=place_P;place_chi3=place_Q; place_chi2=place_R; break;}
        			case 5:
        			{place_chi2=place_P;place_chi1=place_Q; place_chi3=place_R; break;}
					default:
       				{
						return -6;
					}	
				}
				indexes[place0]=count1;
				indexes[place_chi1]=index_stateP;
				indexes[place_chi2]=index_stateQ;
				indexes[place_chi3]=index_stateR;

				flags[place0]=0;
				flags[place_chi1]=index_zoneP;
				flags[place_chi2]=index_zoneQ;
				flags[place_chi3]=index_zoneR;

				indexes_delta[place0]=SC->number_modes_minus_up;
				indexes_delta[place_chi1]=index_zoneP<0 ? 0 :  SC->number_modes_minus_up+ZM->number_modes;
				indexes_delta[place_chi2]=index_zoneQ<0 ? 0 :  SC->number_modes_minus_up+ZM->number_modes;
				indexes_delta[place_chi3]=index_zoneR<0 ? 0 :  SC->number_modes_minus_up+ZM->number_modes;

				C_coefficient C_spin(flags,indexes, false, spin? 1 : -1, false);
				general_operator_analytic spin_term;
	        	{
	        		operator_create_annihilate a1_spin(indexes_delta[0] + indexes[0],spin);
            		operator_create_annihilate a2_spin(indexes_delta[1] + indexes[1],spin);
            		operator_create_annihilate a3_spin(indexes_delta[2] + indexes[2],spin);
            		operator_create_annihilate a4_spin(indexes_delta[3] + indexes[3],spin);
            	
        	    	spin_term=C_spin*~a1_spin*a2_spin*~a3_spin*a4_spin;
           		}
           		*operator_for_output=(*operator_for_output)+spin_term;

			}
		}

	}
	return 1;
}


