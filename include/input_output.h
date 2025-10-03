#ifndef __SL_PARSER_CMDLINE
#define __SL_PARSER_CMDLINE

#include <stdlib.h>
#include <stdio.h>
#include <string>
#include <algorithm>

//true if option exists, false otherwise
bool option_exists (char** start, char** stop, const std::string& option);

//returns option parameter (only 1 peremter is assumed)
char* option_parameter (char** start, char** stop, const std::string& option);

//parser for the whole command line returns true if everything is correct, false otherwise
bool parse_cmd_line(const int& argc, char ** argv);

//creation of the log file at specified directory
FILE* general_log_creation();

//print errors in log location if input for logs failed
int print_log_errors();

//print errors in input if input failed
int print_input_errors(FILE* general_log);

//prints all parameters
void print_parameters(FILE* file_out=NULL);

//open file in _log_directory
FILE* fopen_my(char const* filename, char const* aim);
//gives full filename used in the above function
void full_filename_my(char* filename, char* full_filename);

#endif