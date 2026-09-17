#ifndef __SL_PARSER_CMDLINE
#define __SL_PARSER_CMDLINE

#include <stdlib.h>
#include <stdio.h>
#include <string>
#include <sys/time.h>
#include <ctime>
#include <algorithm>

//true if option exists, false otherwise
bool option_exists (char** start, char** stop, const std::string& option);

//returns option parameter (only 1 peremter is assumed)
char* option_parameter (char** start, char** stop, const std::string& option);

//checks if something starting from "-" is a number
bool is_number(const char* value);

//parser for the whole command line returns true if there were no critical errors(preventing from further execution), false if there were some critical errors
bool parse_cmd_line(const int& argc, char ** argv);

//creation of the log file at specified directory
FILE* general_log_creation(const char* general_log_file_name);

//initialization of the program: command line parser call, input error processing, creation of general log file
bool initialization(int argc, char ** argv,const char* general_log_file_name, FILE** general_log_file);//return true if success otherwise

//print errors in log location if input for logs failed
int print_log_errors();

//print errors in input if input failed
int print_input_errors(FILE* general_log);

//prints all parameters
void print_parameters(FILE* file_out=NULL);

//open file in _log_directory
FILE* fopen_my(char const* filename, char const* aim);
//gives full filename used in the above function
void full_filename_my(const char* filename, char* full_filename);

//for printing the timestamp
//to store initial time when code started 
static struct timeval program_start_time;
void initialize_timer();
void print_elapsed_time(FILE* file_out);

#endif