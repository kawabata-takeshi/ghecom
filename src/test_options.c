#include <stdio.h>
#include <stdlib.h>

#define MAX_OPTION 512 
#define MAX_MODE 100
#define MAX_MODE_NAME         8 
#define MAX_MODE_DESCRIPTION  512

struct PARAMETERS{
 char ipdbfile[1024];
 char  ReadAtmHetType;
 float RprobeS;
 float RprobeL;
 float RprobeLmin;
 float RprobeLmax;
};

struct PARAMETERS PAR;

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
    /* const char *mode;          //  MODE  ={ 'P','M','L','A','G','K'}; */
    const char mode[MAX_MODE][MAX_MODE_NAME];     //  MODE  = {"D","E","C","O","P","p","M", "V","CV","LCV","PRT","MPRT", "eP", "CPKG",...}
    OPTION_TYPE type;          //  type of data: OPT_STRING, OPT_CHAR, OPT_INT, ... 
    void *variable;            // valiable name 
    const char *default_value; // default value 
    const char *argument;      // "['T' or 'F']","[*.bssp, *.pdb, *.ent,*.cif]" 
    const char *description;   //  Description string
} OPTION_INFO;

OPTION_INFO option_table[MAX_OPTION];

OPTION_INFO option_table[] = {
  {"-ipdb",{"X"}, OPT_STRING, PAR.ipdbfile, "","string", "input PDB file"},
  {"-atmhet",{"X"}, OPT_CHAR, &PAR.ReadAtmHetType, "A","['A','H','B']", "Read only ATOM 'A', only HETATM 'H', both 'B' "},
  {"-rs",{"P","p","M"}, OPT_FLOAT, &PAR.RprobeS, "1.87","float", "Radius for small probe sphere"},
  {"-rli",{"M","MPRT"}, OPT_FLOAT, &PAR.RprobeLmin, "2.0", "float", "Radius for minimum large probe sphere"},
  {"-rlx",{"M","MPRT"}, OPT_FLOAT, &PAR.RprobeLmin, "10.0", "float", "Radius for maximum large probe sphere"},
  {NULL,{""}, 0, NULL, NULL,NULL,NULL}
};


int main(argc, argv)
  int argc;
  char **argv;
{
  int i;

  for(i=0; option_table[i].option!=NULL; i++){
        printf("  %-10s %-8s %s '%s'\n",
               option_table[i].option,
               option_table[i].argument,
               option_table[i].description,
               option_table[i].default_value);
    }

}
