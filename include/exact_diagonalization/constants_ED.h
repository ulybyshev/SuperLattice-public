#ifndef __ED_CONST
#define __ED_CONST

#define __PRECISION_ED 1.0e-12
#define __IM_LIMIT_ED 1.0e-8

//this constant should be defined before start of usage of ED library. It should be kept constant though the complete series of computations. 
extern long int _number_sites;

void ED_default_setup();

#endif



