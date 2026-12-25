/*
  <Option.h>
*/


#define MAX_OPTION 512 
#define MAX_COMMAND_EXAMPLES 512 
#define MAXNUM_MODES 100
#define MAXLEN_MODENAME         8 
#define MAXLEN_MODE_STRING  1024 


typedef enum {
    OPT_STRING,
    OPT_CHAR,
    OPT_INT,
    OPT_DOUBLE,
    OPT_FLOAT,
    OPT_BOOL
} OPTION_TYPE;

typedef struct {
  const char *option;        // option string starts with '-': "-if", "-pA", "-oava" 
  const char modes[MAXNUM_MODES][MAXLEN_MODENAME];  // modes = {"D","E","C","O","P","p","M", "V","CV","LCV","PRT","MPRT",...}
						// Number of items is any number, although it should be less than MAXNUM_MODES.
						// Length of each item should be less than MAXLEN_MODENAME.
  OPTION_TYPE type;          //  type of data: OPT_STRING, OPT_CHAR, OPT_INT, ... 
  void *variable;            // valiable name 
  const char *default_value; // string of default value 
  const char *argument;      // "['T' or 'F']","[*.bssp, *.pdb, *.ent,*.cif]" 
  const char *description;   //  Description string
} OPTION_INFO;

extern OPTION_INFO option_table[MAX_OPTION];


typedef struct {
  const char *mode;     // mode = {"D","E","C","O","P","p","M", "V","CV","LCV","PRT","MPRT",...}
  const char *command;  // command of ghecom, such as "ghecom E -ipdb 3WZ8.pdb -ogpdb out.pdb -ogmap out.map -rl 1.6"
} COMMAND_EXAMPLE;

extern COMMAND_EXAMPLE command_examples[MAX_COMMAND_EXAMPLES];



extern int  N_MODES;
extern char MODES[MAXNUM_MODES][MAXLEN_MODENAME];
extern char MODE_DESCRIPTIONS[MAXNUM_MODES][MAXLEN_MODE_STRING];
extern char MODE_USAGES[MAXNUM_MODES][MAXLEN_MODE_STRING];




/** GLOBAL VARIABLES **/
extern void setup_command_string_from_arguments();
extern void print_modes_information();
extern void print_help_option_table();
extern void assign_global_variables_by_option_table_default_values();
extern void assign_global_variables_by_argc_argv();
extern void output_usage_and_options_for_given_mode();
extern void output_option_table_in_text();
extern void output_assigned_values_in_text();
extern void output_option_table_in_html();
extern void output_option_table_in_markdown();
extern int exist_mode_and_option_in_option_table();
extern void output_command_examples_in_text();
extern void write_ChimeraX_for_3wz8_DECO();
extern void write_ChimeraX_for_3wz8_P();
extern void write_ChimeraX_for_3wz8_M();
extern void write_ChimeraX_for_1aon_CV_P_CP();
extern void write_RasMol_for_3wz8_XDECO();

