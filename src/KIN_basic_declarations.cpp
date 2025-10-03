#include "kinetic_theory/basic_declarations.h"

kinetic_theory_input  kinetic_calculation_input;
kinetic_theory_output kinetic_calculation_output;




int kinetic_theory_calculation()
{//here the actual computation should be written, with output stored in the global kinetic_calculation_output variable (see above for its definition)
    complex our_great_result=0;

//TODO

    //example calculation - integral along some line in momentum space
        for(int count=0; count<1000; count++)
        {
            double b1_share=sin((double)count/1000.0) * 0.334653;
            double b2_share=((double)count/1000.0) * 0.454652;
    
            for(int band=0; band< KIN_dim_eigenvector(); band++)
            {
                our_great_result=our_great_result+1.0/(exp(KIN_energy(b1_share, b2_share, band)/kinetic_calculation_input.T)+1.0);
//kinetic_calculation_input.T. goves access to temperature
            }
        }

    kinetic_calculation_output.result=complex(our_great_result.re, our_great_result.im);
    return 1; //returns 1 if everything was successful, 0 otherwise
}


void print_kinetic_theory_results()
{
    //prints all results in the file kinetic_theory_output
    FILE* kinetic_theory_file_output=fopen_my("kinetic_theory_output.txt", "w");
    {
        //TODO
        //example output
        fprintf(kinetic_theory_file_output, "result=%.15le + I %.15le\n", kinetic_calculation_output.result.re,
            kinetic_calculation_output.result.im);

    }
    fclose(kinetic_theory_file_output);
}
