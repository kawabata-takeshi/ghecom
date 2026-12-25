/*

   <Option.c>

*/ 
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <strings.h>
#include "globalvar.h" 
#include "Option.h" 
#include "OptionDefn.h" 

/*** VARIABLES (GLOBAL) **/
int  N_MODES = 30;

char MODES[MAXNUM_MODES][MAXLEN_MODENAME] = {"A","V","L",
     "D","E","C","O","P","M",
     "CV","CP","LCV","PRT","MPRT", 
     "CVcmv","CPKG", "CorP","CSph", "CH","IP","G","g",
      "GcmpS", "GcmpL", "GcmpG", "GtoV", "Gsurf", "LcmpG","COMP","H"};

char MODE_DESCRIPTIONS[MAXNUM_MODES][MAXLEN_MODE_STRING] = {
/* A   */  "reading protein atomic structure",
/* V   */  "reading 3D VOXEL map",
/* L   */  "reading ligand protein atomic structure",
/* D   */  "Dilation(+): X + P", 
/* E   */  "Erosion(-):  X - P", 
/* C   */  "Closing(cls):  X cls P = (X + P)-P", 
/* O   */  "Opening(opn):  X opn P = (X - P)+P", 
/* P   */  "Pocket:  [(X cls P) and X^c)] opn S", 
/* M   */  "Multiscale-pocket : argmin_k { [(X cls Pk) and X^c] opn S}",
/* CV  */  "cavity: U_k{I_X(C_k[(X^c - P)])} + P", 
/* CP  */  "Cave-pocket: (Outer[(X + P)^c] + P and  X)^c opn S",
/* LCV */  "Ligand-Contacting-Volume: [(X + 2P ) and X^c] opn S)",
/* PRT */  "Protrusion: {[(X cls S)^c cls P] and (X cls S) } opn S ",
/* MPRT */   "Multi-scale protrusion: argmin_k {[(X cls S)^c cls Pk] and (X cls S) } opn S",
/* CVcmv */  "cavity(complement of molecular volume): U_k{I_X(C_k[(X cls P)^c])}",
/* CPKG */   "Cave-pocket(KG-like definition)",
/* CorP */   "CavityOrPocket",
/* CSph */   "Contacting-spheres",
/* CH */     "Channel",
/* IP  */   "Interface_pocket_bwn_tro_chains",
/* G   */   "Grid_comparison_binary",
/* g   */   "Grid_comparison_multiscale",
/* GcmpS */   "Grid-vs-Sphere comparison",
/* GcmpL */   "Grid-vs-Ligand comparison",
/* GcmpG */   "Grid-vs-Grid   comparison",
/* GtoV  */   "Grid-to-Volume_map conversion",
/* Gsurf */   "Surfacizaton of Grid",
/* LcmpG */   "Ligand-grid comparison (-ilg and -igA are required)",
/* COMP */    "Computation setup",
/* H */       "Help,tutorial,test",
};



char MODE_USAGES[MAXNUM_MODES][MAXLEN_MODE_STRING] = {
/* A   */  "",
/* V   */  "",
/* L   */  "",
/* D   */  "ghecom D -ipdb [PDBfile] -rs [radius_of_small] -ogpdb [out_pocket_grid_pdbfile]", 
/* E   */  "ghecom E -ipdb [PDBfile] -rs [radius_of_small] -ogpdb [out_pocket_grid_pdbfile]", 
/* C   */  "ghecom C -ipdb [PDBfile] -rs [radius_of_small] -ogpdb [out_molecular_volume_pdbfile]", 
/* O   */  "ghecom O -ipdb [PDBfile] -rs [radius_of_small] -ogpdb [out_grid_pdbfile]", 
/* P   */  "ghecom P -ipdb [PDBfile] -rl [radius_large_probe] -opocpdb [out_pocket_grid_pdbfile]", 
/* M   */  "ghecom M -ipdb [PDBfile] -opocpdb [out_pocket_grid_pdbfile] -opocmap [out_pocket 3D map file] -opropdb [out_rereceptor_file] -ores [residue-based summary file]",
/* CV  */   "", 
/* CP  */   "",
/* LCV */  "ghecom LCV -ipdb [PDBfile] -rs [radius_small:1.87] -rl [radius_large:6.74373] -opocpdb [output_grid_pdb] -opocmap [output 3D map]",
/* PRT */  "ghecom PRT -ipdb [PDBfile] -rsprt [radius_of_small:1.40] -rl [radius_of_large:6.0] -opocpdb [out_pocket_grid_pdbfile] -opocmap [out_pocket 3D map file] -opropdb [out_rereceptor_file]",
/* MPRT */   "ghecom MPRT -ipdb [PDBfile] -rsprt [radius_of_small:1.40]  -opocpdb [out_pocket_grid_pdbfile] -opocmap [out_pocket 3D map file] -opropdb [out_rereceptor_file] -ores [residue-based summary file]",
/* CVcmv */  "cavity(complement of molecular volume)",
/* PMD  */   ""
/* CPKG */   "",
/* CorP */   "",
/* CSph */   "",
/* CH   */   "ghecom CH -ipdb [PDBfile] -rl [radius_of_large_probe] -opocpdb [out_pocket_grid_pdbfile]",
/* IP  */   "",
/* G   */   "",
/* g   */   "",
/* GcmpS */  "",
/* GcmpL */  "",
/* GcmpG */  "",
/* GtoV  */  "",
/* Gsurf */  "",
/* COMP */   "",
/* H */      "ghecom H -ohtml_options [output html file for options]"
};


/*** FUNCTIONS (GLOBAL) **/
void setup_command_string_from_arguments();
void print_modes_information();
void print_help_option_table();
void assign_global_variables_by_option_table_default_values();
void assign_global_variables_by_argc_argv();
void output_usage_and_options_for_given_mode();
void output_option_table_in_text();
void output_assigned_values_in_text();
void output_option_table_in_html();
void output_option_table_in_markdown();
int exist_mode_and_option_in_option_table();
void output_command_examples_in_text();
void write_ChimeraX_for_3wz8_DECO();
void write_ChimeraX_for_3wz8_P();
void write_ChimeraX_for_3wz8_M();
void write_ChimeraX_for_1aon_CV_P_CP();
void write_RasMol_for_3wz8_XDECO();

/*** FUNCTIONS (LOCAL) **/
static void print_ghecom_title();
static int item_in_list();



void setup_command_string_from_arguments(argc,argv,command)
  int argc;   /* (input) */
  char **argv; /* (input) */
  char   *command;   /* (to be assigned) */
{
  int k;
  
  command[0] = '\0';
  for (k=0;k<argc;++k){
    if (k>0){
      strcat(command," ");
    }
    strcat(command,argv[k]);
  }

} /* end of setup_command_string_from_arguments() */


void print_ghecom_title(fpo)
  FILE *fpo;
{
  fprintf(fpo,"## ghecom :'Grid-based HECOMi finder'.  Program for pocket detection by Mathematical Morphology.##\n");
}


void print_modes_information(){
  int m, n_modes;

  n_modes = 0;
  printf(" MODE :DESCRIPTION\n");
  for(m=0; MODES[m][0] != '\0'; m++){
    printf(" %s :%s\n",  MODES[m], MODE_DESCRIPTIONS[m]);
    n_modes += 1; 
  }
  /*
  printf("#n_modes %d N_MODES %d\n",n_modes, N_MODES);
  */
  if (n_modes != N_MODES){
    printf("#ERROR: n_modes %d is not equal to N_MODES %d.\n",n_modes, N_MODES);
    exit(1);
  } 
} /* end of print_modes_information() */


void print_help_option_table(void)
{
    int i;

    printf("print_help_option_table()\n");
    printf("*Usage:\n");
    printf("  ghecom [options]\n\n");

    printf("Options:\n");

    for(i=0; option_table[i].option!=NULL; i++){
        printf("  %-10s %-8s %s '%s'\n",
               option_table[i].option,
               option_table[i].argument,
               option_table[i].description,
               option_table[i].default_value);
    }
} /* end of print_help_option_table() */



void assign_global_variables_by_option_table_default_values(void)
{
    int i;

    /* printf("#assign_global_variables_by_option_table_default_values()\n"); */
 /*
   How to assign value onto "void *variable" in option_table[] ?
   For example, when variable is "double":
     (1)  "(double *) option_table[i].variable"  is the pointer of double variable.
     (2)  "*(double *) option_table[i].variable" is double variable !!
  */ 
    for(i=0; option_table[i].option!=NULL; i++){
     /*
      printf("#[%d] '%s' '%s' '%s'\n",i, option_table[i].option,option_table[i].argument, option_table[i].default_value);
       printf("#[i %d] PARR.PockClusterType '%c'\n",i,PAR.ClusPocketType);
     */
      if (option_table[i].type == OPT_STRING){
         strcpy((char *)option_table[i].variable, option_table[i].default_value);
      }
      else if (option_table[i].type == OPT_DOUBLE){
         *(double *)option_table[i].variable = atof(option_table[i].default_value);
      }
      else if (option_table[i].type == OPT_FLOAT){
         *(float *)option_table[i].variable = atof(option_table[i].default_value);
      }
      else if (option_table[i].type == OPT_INT){
         *(int *)option_table[i].variable = atoi(option_table[i].default_value);
      }
      else if (option_table[i].type == OPT_CHAR){
         if (option_table[i].default_value[0] != '\0'){
           *(char *)option_table[i].variable = option_table[i].default_value[0];
	 }
         else{
           *(char *)option_table[i].variable = '?';
	 }
         /* 
         if (strcmp(option_table[i].option,"-cluspock")==0){
           printf(">>OPT_CHAR %d %d <<\n",option_table[i].type, OPT_CHAR);
           printf("#option_vable[%d].option '%s'\n",i,option_table[i].option);
           printf("#option_vable[%d].default_value '%s'\n",i,option_table[i].default_value);
           printf("#option_vable[%d].default_value[0] '%c'\n",i,option_table[i].default_value[0]);
           printf("#*(char *)option_table[%d].variable  '%c'\n",i,*(char *)option_table[i].variable);
	   printf("####### PAR.PockClusterType '%c'\n",PAR.ClusPocketType);
	 }
         */
      }
      else if (option_table[i].type == OPT_BOOL){
         *(char *)option_table[i].variable = atoi(option_table[i].default_value);
      }
       /* printf("#[i %d] PARR.PockClusterType '%c'\n",i,PAR.ClusPocketType); */
    }

} /* end of assign_global_variables_by_option_table_default_values() */



void assign_global_variables_by_argc_argv(argc, argv)
  int argc;
  char **argv;
{
  int i,k,hit;

  /* printf("#assign_global_variables_by_argc_argv(argc, argv)\n"); */
  k = 1;
  i = 0;

  while (k < argc){
    /* printf("k %d '%s'\n",k, argv[k]); fflush(stdout);  */
    hit = 0;
    for(i=0;option_table[i].option!=NULL; i++){
      if (strcmp(option_table[i].option, argv[k]) == 0){
        if (option_table[i].type == OPT_STRING){
          strcpy((char *)option_table[i].variable, argv[++k]);
          hit = 1; 
        } 
        else if (option_table[i].type == OPT_DOUBLE){
          *(double *)option_table[i].variable = atof(argv[++k]);
          hit = 1; 
        } 
        else if (option_table[i].type == OPT_FLOAT){
          *(float *)option_table[i].variable = atof(argv[++k]);
          hit = 1; 
        } 
        else if (option_table[i].type == OPT_INT){
          *(int *)option_table[i].variable = atoi(argv[++k]);
          hit = 1; 
        } 
        else if (option_table[i].type == OPT_CHAR){
          *(char *)option_table[i].variable = argv[++k][0]; 
          hit = 1; 
         /*
         printf(">>OPT_CHAR %d %d <<\n",option_table[i].type, OPT_CHAR);
         printf("#option_vable[i].default_value '%s'\n",option_table[i].default_value);
         printf("#option_vable[i].default_value[0] '%c'\n",option_table[i].default_value[0]);
         printf("#*(char *)option_table[i].variable  '%c'\n",*(char *)option_table[i].variable);
         */
        } 
        else if (option_table[i].type == OPT_BOOL){
          *(char *)option_table[i].variable = 1;
          hit = 1; 
        }
      }
    }
    if ((argv[k][0]=='-')&&(hit==0)){
      printf("#ERROR: cannot interpret the option '%s'\n",argv[k]);
    }
    k += 1;
  }
} /* end of assign_global_variables_by_argc_argv() */


void output_usage_and_options_for_given_mode(mode)
  char *mode;   /* (input) {"D","E","C","O","P","p","M", "V","CV","LCV","PRT","MPRT",...}* */
{
  int m, n, hit, num_atomic_model;
  char mode_atomic_model[MAXLEN_MODENAME];

  /* printf("#output_usage_and_options_for_given_mode(mode:'%s')\n",mode); */
  print_ghecom_title(stdout);

  sprintf(mode_atomic_model,"A");
  num_atomic_model = item_in_list(mode_atomic_model,  MODES);

  hit = 0;
  m = 0;
  while ((hit==0) && (m<N_MODES)){
    if (strcmp(mode,MODES[m])==0){
      hit = 1;
    }
    else{
      m += 1;
    }
  }

  if (hit == 0){
    printf("#ERROR: MODE '%s' is not proper.\n",mode);
    exit(1);
  }

  if (MODE_DESCRIPTIONS[m][0] != '\0'){
    printf("MODE '%s': %s\n",MODES[m], MODE_DESCRIPTIONS[m]);
  }
  if (MODE_USAGES[m][0] != '\0'){
    printf("*Usage\n");
    printf("  %s\n",MODE_USAGES[m]);
  }

  printf("*Options for MODE '%s'\n",mode);
  for(n=0; option_table[n].option!=NULL; n++){
    if (item_in_list(mode, option_table[n].modes)>=0){ 
      printf("  %s: %s (%s) [%s]\n",
        option_table[n].option, option_table[n].description, option_table[n].argument, option_table[n].default_value);
    }
  }

 /** output MODE 'A' options **/
  if ((strcmp(mode,"H") != 0) && (strcmp(mode,"COMP") != 0)){
    printf("*Options for %s\n",MODE_DESCRIPTIONS[num_atomic_model]);
    for(n=0; option_table[n].option!=NULL; n++){
      if (item_in_list(mode_atomic_model, option_table[n].modes)>=0){ 
        printf("  %s: %s (%s) [%s]\n",
          option_table[n].option, option_table[n].description, option_table[n].argument, option_table[n].default_value);
      }
    }
  }

  printf("\n");

} /* end of output_usage_and_options_for_given_mode() */




void output_option_table_in_text(ofname)
  char *ofname;
{
  int n, m;
  FILE *fpo;

  if (ofname[0] == '-'){
    fpo = stdout;
  }
  else{
    fpo = fopen(ofname,"w");
    printf("#output_option_table_in_text() --> '%s'\n", ofname);
  }
  fprintf(fpo,"### -options:  descriptions  (type)[default]\n");
  for (m=0;m<N_MODES;++m){
    printf("<%s:%s>\n",MODES[m],MODE_DESCRIPTIONS[m]);
    for(n=0; option_table[n].option!=NULL; n++){
      /* if (strcmp(option_table[n].mode,MODES[m])==0){ */
      if (item_in_list(MODES[m], option_table[n].modes)>=0){ 
        fprintf(fpo,"%s: %s (%s) [%s]\n",
          option_table[n].option, option_table[n].description, option_table[n].argument, option_table[n].default_value);
      }
    }
    printf("\n");
  }
  if (ofname[0] != '-'){
    fclose(fpo);
  }
} /* end of output_option_table_in_text() */


void output_assigned_values_in_text(ofname)
  char *ofname;
{
  int n, m;
  FILE *fpo;

  if (ofname[0] == '-'){
    fpo = stdout;
  }
  else{
    fpo = fopen(ofname,"w");
    printf("#output_assigned_values_in_text() --> '%s'\n", ofname);
  }
  fprintf(fpo,"#COMMAND %s\n",PAR.COMMAND);
  fprintf(fpo,"#DATE    %s\n",PAR.START_DATE);
  fprintf(fpo,"### -options:  descriptions  (type)[assigned_values] \n");
  for (m=0;m<N_MODES;++m){
    fprintf(fpo,"<%s:%s>\n",MODES[m],MODE_DESCRIPTIONS[m]);
    for(n=0; option_table[n].option!=NULL; n++){
      if (item_in_list(MODES[m], option_table[n].modes)>=0){ 
        fprintf(fpo,"%s: %s (%s) ",
          option_table[n].option, option_table[n].description, option_table[n].argument);
             if (option_table[n].type == OPT_STRING){ fprintf(fpo,"[%s]",(char *)option_table[n].variable);}
	else if (option_table[n].type == OPT_DOUBLE){ fprintf(fpo,"[%lf]",*(double *)option_table[n].variable);}
        else if (option_table[n].type == OPT_FLOAT) { fprintf(fpo,"[%f]",*(float *)option_table[n].variable);}
	else if (option_table[n].type == OPT_INT)   { fprintf(fpo,"[%d]",*(int *)option_table[n].variable);}
	else if (option_table[n].type == OPT_CHAR)  { fprintf(fpo,"[%c]",*(char *)option_table[n].variable);}
	else if (option_table[n].type == OPT_BOOL)  { fprintf(fpo,"[%d]",*(char *)option_table[n].variable);}
        fprintf(fpo,"\n"); 
      }
    }
    fprintf(fpo,"\n");
  }
  if (ofname[0] != '-'){
    fclose(fpo);
  }
} /* end of output_option_table_in_text() */



void output_option_table_in_html(ofname)
  char *ofname; /* (input) output filename (*.html) */
{
  FILE *fpo;
  int n,m;

  if (ofname[0] == '-'){
    fpo = stdout;
  }
  else{
    fpo = fopen(ofname,"w");
    printf("#output_option_table_in_html() --> '%s'\n", ofname);
  }
  fprintf(fpo,"<HTML>\n");
  fprintf(fpo,"<TITLE>Options for ghecom </TITLE>\n");
  fprintf(fpo,"<!--\n");
  fprintf(fpo,"#COMMAND %s\n",PAR.COMMAND);
  fprintf(fpo,"#DATE    %s\n",PAR.START_DATE);
  fprintf(fpo,"#LAST_MOD_DATE  %s\n",LAST_MOD_DATE);
  fprintf(fpo,"-->\n");
  fprintf(fpo,"<STYLE>\n");
  fprintf(fpo,"CODE {\n");
  fprintf(fpo,"background-color : #F0F0F0;\n");
  fprintf(fpo,"font-family:monospace;\n");
  fprintf(fpo,"}\n");
  fprintf(fpo,"</STYLE>\n");
  fprintf(fpo,"<BODY>\n");

  fprintf(fpo,"<CENTER><H2>Options for ghecom</H2></CENTER>\n");
  fprintf(fpo,"<CENTER><I>%s</I></CENTER>\n",LAST_MOD_DATE);
  fprintf(fpo,"<UL>\n");
  fprintf(fpo,"<LI>Contact:Takeshi KAWABATA\n");
  fprintf(fpo,"<LI>Department of Information Sciences, Tohoku University\n");
  fprintf(fpo,"<LI>Email : takeshi.kawabata.b8@tohoku.ac.jp\n");
  fprintf(fpo,"</UL>\n");
  fprintf(fpo,"<P>\n");

  fprintf(fpo,"<HR>\n");
  /*
  fprintf(fpo,"<H4>Simple Usages</H4>\n");
  fprintf(fpo,"<PRE>\n");
  fprintf(fpo,"</PRE>\n");
  fprintf(fpo,"<HR>\n");
 */
  for (m=0;m<N_MODES;++m){
    fprintf(fpo,"<H4>MODE '%s' :options for %s</H4>\n",MODES[m],MODE_DESCRIPTIONS[m]);
    fprintf(fpo,"<TABLE BORDER=\"1\">\n");
    fprintf(fpo,"<TR BGCOLOR=\"D0D0D0\"><TD>option</TD><TD>type</TD><TD>default</TD><TD>description</TD></TR>\n");
    for(n=0; option_table[n].option!=NULL; n++){
      /* if (option_table[n].mode == MODES[m]){ */
      if (item_in_list(MODES[m],option_table[n].modes)>=0){ 
         /*
          fprintf(fpo,"<TR><TD><CODE>-%s</CODE></TD><TD>%s</TD><TD>%s</TD><TD>%s</TD></TR>\n",K[n],T[n],F[n],D[n]);
         */
          fprintf(fpo,"<TR><TD><CODE>%s</CODE></TD><TD>%s</TD><TD>%s</TD><TD>%s</TD></TR>\n",
		  option_table[n].option, option_table[n].argument, option_table[n].default_value,option_table[n].description);
        }
    }
    fprintf(fpo,"</TABLE>\n");
    fprintf(fpo,"<P>\n");
  }


  fprintf(fpo,"</BODY>\n");
  fprintf(fpo,"</HTML>\n");

  if (ofname[0] != '-'){
    fclose(fpo);
  }
} /* end of output_option_table_in_html() */





void output_option_table_in_markdown(ofname)
  char *ofname; /* (input) output filename (*.md) */
{
  FILE *fpo;
  int n,m;

  if (ofname[0] == '-'){
    fpo = stdout;
  }
  else{
    fpo = fopen(ofname,"w");
    printf("#output_option_table_in_markdown() --> '%s'\n", ofname);
  }
  fprintf(fpo,"# Options for ghecom\n");
  fprintf(fpo,"<!--\n");
  fprintf(fpo,"#COMMAND %s\n",PAR.COMMAND);
  fprintf(fpo,"#DATE    %s\n",PAR.START_DATE);
  fprintf(fpo,"#LAST_MOD_DATE  %s\n",LAST_MOD_DATE);
  fprintf(fpo,"-->\n");

  fprintf(fpo,"*%s*\n",LAST_MOD_DATE);
  fprintf(fpo,"- Contact:Takeshi KAWABATA\n");
  fprintf(fpo,"- Department of Information Sciences, Tohoku University\n");
  fprintf(fpo,"- Email : takeshi.kawabata.b8@tohoku.ac.jp\n");

  fprintf(fpo,"# Simple Usages\n");
  fprintf(fpo,"```\n");
  /* output_simple_usages(fpo,1,""); */
  fprintf(fpo,"```\n");

  for (m=0;m<N_MODES;++m){
    fprintf(fpo,"## Options for %s\n",MODE_DESCRIPTIONS[m]);
    fprintf(fpo,"|option|type|default|description\n");
    fprintf(fpo,"|---|---|---|---\n");
    for(n=0; option_table[n].option!=NULL; n++){
      /* if (option_table[n].mode == MODES[m]){ */
      if (item_in_list(MODES[m],option_table[n].modes)>=0){
        fprintf(fpo,"|%s|%s|%s|%s\n",
           option_table[n].option, option_table[n].argument, option_table[n].default_value,option_table[n].description);
        }
    }
  }

  if (ofname[0] != '-'){
    fclose(fpo);
  }
} /* end of output_option_table_in_markdown() */


int item_in_list(item, list)
  char *item;                                /* (input) string */
  char list[MAXNUM_MODES][MAXLEN_MODENAME];  /* (input) list of string. It may have less than MAXNUM_NODES item. */
/*
 If the string 'item[]' is identical to  k-th string list[k] in the list of strings 'list[][]',
   then, return(k),
   otherwise return(-1).
*/
{
  int n, n_match;

 /*
  printf("#item_in_list(item '%s' list[",item);
  for(n=0; list[n][0]!='\0'; n++){
    printf("'%s' ",list[n]);
  }
  printf("])");
 */

  n_match = -1;
  for(n=0; list[n][0]!='\0'; n++){
     if (strcmp(item,list[n])==0){
        n_match = n;
     }
  }
  /* printf(" --> match %d\n", match); */
  return(n_match);
} /* end item_in_list() */


int exist_mode_and_option_in_option_table(mode, option)
  char *mode;
  char *option;
{
  int i,m;

  for(i=0; option_table[i].option!=NULL; i++){
    if (strcmp(option, option_table[i].option)==0){
      for(m=0; option_table[i].modes[m][0]!='\0'; m++){
        if (strcmp(mode, option_table[i].modes[m])==0){
           return(1);
        } 
      } 
    }
  }
  return(0);
} /* end of exist_mode_and_option_in_option_table() */


void output_command_examples_in_text(ofname)
  char *ofname;
{
  int n;
  FILE *fpo;

  if (ofname[0] == '-'){
    fpo = stdout;
  }
  else{
    fpo = fopen(ofname,"w");
    printf("#output_command_examples_in_text() --> '%s'\n", ofname);
  }
  fprintf(fpo,"#!/usr/bin/bash\n");
  fprintf(fpo,"#COMMAND %s\n",PAR.COMMAND);
  fprintf(fpo,"#DATE    %s\n",PAR.START_DATE);
  fprintf(fpo,"#LAST_MOD_DATE  %s\n",LAST_MOD_DATE);
  for (n=0; command_examples[n].mode[0]!='\0'; n++){
    fprintf(fpo,"#%s\n",command_examples[n].mode);
    fprintf(fpo,"%s\n",command_examples[n].command); 
  }
  if (ofname[0] != '-'){
    fclose(fpo);
  }
} /* end of output_command_examples_in_text() */


void write_ChimeraX_for_3wz8_DECO(ofname)
  char *ofname;
{
  FILE *fp;

  if (ofname[0] == '-'){
    fp = stdout;  
  }
  else{
    fp = fopen(ofname,"w");  
    printf("#write_ChimeraX_for_3wz8_DECO() --> '%s'\n",ofname);
  }


  fprintf(fp,"#UCSF ChimeraX script file '%s'\n",ofname);
  fprintf(fp,"#COMMAND %s\n",PAR.COMMAND);
  fprintf(fp,"#DATE    %s\n",PAR.START_DATE);
  fprintf(fp,"open 3wz8.pdb\n");
  fprintf(fp,"open IXV_3wz8.pdb\n");
  fprintf(fp,"open X_3wz8.pdb\n");
  fprintf(fp,"open prb1.6.pdb\n");
  fprintf(fp,"open D_3wz8.pdb\n");
  fprintf(fp,"open E_3wz8.pdb\n");
  fprintf(fp,"open C_3wz8.pdb\n");
  fprintf(fp,"open O_3wz8.pdb\n");
  fprintf(fp,"windowsize 1000 800\n");
  fprintf(fp,"set bgcolor white\n");
  fprintf(fp,"camera ortho\n");
  fprintf(fp,"lighting simple\n");
  fprintf(fp,"lighting depthCue false\n");
  fprintf(fp,"turn y 60\n");
  fprintf(fp,"turn x -30\n");
  fprintf(fp,"turn z 20\n");
  fprintf(fp,"display :GRD\n");
  fprintf(fp,"style :GRD sphere\n");
  fprintf(fp,"size :GRD atomRadius 0.5\n");
  fprintf(fp,"color :GRD gray\n");
  if (ofname[0] != '-'){
    fclose(fp);
  }

} /* end of write_ChimeraX_for_3wz8_DECO() */




void write_ChimeraX_for_3wz8_P(ofname)
  char *ofname;
{
  FILE *fp;

  if (ofname[0] == '-'){
    fp = stdout;  
  }
  else{
    fp = fopen(ofname,"w");  
    printf("#write_ChimeraX_for_3wz8_P() --> '%s'\n",ofname);
  }


  fprintf(fp,"#UCSF ChimeraX script file '%s'\n",ofname);
  fprintf(fp,"#COMMAND %s\n",PAR.COMMAND);
  fprintf(fp,"#DATE    %s\n",PAR.START_DATE);
  fprintf(fp,"#1\n");
  fprintf(fp,"open 3wz8.pdb\n");
  fprintf(fp,"#2\n");
  fprintf(fp,"open IXV_3wz8.pdb\n");
  fprintf(fp,"#3\n");
  fprintf(fp,"open X_3wz8.pdb\n");
  fprintf(fp,"#4\n");
  fprintf(fp,"open prb6.0.pdb\n");
  fprintf(fp,"#5\n");
  fprintf(fp,"open prb1.87.pdb\n");
  fprintf(fp,"#6\n");
  fprintf(fp,"open P_3wz8_rs0.pdb\n");
  fprintf(fp,"#7\n");
  fprintf(fp,"open P_3wz8.pdb\n");
  fprintf(fp,"#8\n");
  fprintf(fp,"open P_3wz8_cls.pdb\n");
  fprintf(fp,"#9\n");
  fprintf(fp,"open P_3wz8_cls_S4.pdb\n");
  fprintf(fp,"windowsize 1000 800\n");
  fprintf(fp,"set bgcolor white\n");
  fprintf(fp,"camera ortho\n");
  fprintf(fp,"lighting simple\n");
  fprintf(fp,"lighting depthCue false\n");
  fprintf(fp,"turn y 90\n");
  fprintf(fp,"turn x -30\n");
  fprintf(fp,"turn z 20\n");
  fprintf(fp,"display :GRD\n");
  fprintf(fp,"style :GRD sphere\n");
  fprintf(fp,"size :GRD atomRadius 0.5\n");
  fprintf(fp,"color :GRD gray\n");
  fprintf(fp,"color #4 lightgreen\n");
  fprintf(fp,"color #5 salmon\n");
  fprintf(fp,"color #6 lightgreen\n");
  fprintf(fp,"color #7 salmon\n");
  fprintf(fp,"rainbow #8 structure\n");
  fprintf(fp,"color #9 blue\n");

  if (ofname[0] != '-'){
    fclose(fp);
  }

} /* end of write_ChimeraX_for_3wz8_P() */

void write_ChimeraX_for_3wz8_M(ofname)
  char *ofname;
{
  FILE *fp;

  if (ofname[0] == '-'){
    fp = stdout;  
  }
  else{
    fp = fopen(ofname,"w");  
    printf("#write_ChimeraX_for_3wz8_P() --> '%s'\n",ofname);
  }


  fprintf(fp,"#UCSF ChimeraX script file '%s'\n",ofname);
  fprintf(fp,"#COMMAND %s\n",PAR.COMMAND);
  fprintf(fp,"#DATE    %s\n",PAR.START_DATE);
  fprintf(fp,"open 3wz8.pdb\n");
  fprintf(fp,"open IXV_3wz8.pdb\n");
  fprintf(fp,"open prb1.87.pdb\n");
  fprintf(fp,"open mprobe.pdb\n");
  fprintf(fp,"open M_3wz8_poc.pdb\n");
  fprintf(fp,"open M_3wz8_res.pdb\n");
  fprintf(fp,"open M_IXV_3wz8.pdb\n");
  fprintf(fp,"windowsize 1000 800\n");
  fprintf(fp,"set bgcolor white\n");
  fprintf(fp,"camera ortho\n");
  fprintf(fp,"lighting simple\n");
  fprintf(fp,"lighting depthCue false\n");
  fprintf(fp,"turn y 60\n");
  fprintf(fp,"turn x -30\n");
  fprintf(fp,"turn z 20\n");
  fprintf(fp,"display :GRD\n");
  fprintf(fp,"style :GRD sphere\n");
  fprintf(fp,"size :GRD atomRadius 0.5\n");
  fprintf(fp,"size #5:GRD atomRadius 0.5\n");
  fprintf(fp,"color :GRD gray\n");
  fprintf(fp,"color byattribute bfactor #4 palette red:white:blue\n");
  fprintf(fp,"color byattribute bfactor #5 palette blue:white:red\n");
  fprintf(fp,"color byattribute bfactor #6 palette blue:white:red\n");
  fprintf(fp,"color byattribute bfactor #7 palette red:white:blue\n");
  fprintf(fp,"#NOTE: crosss-ection of mprobe.pdb is drawn by \"clip\", and reset by \"clip off\".\n");
  if (ofname[0] != '-'){
    fclose(fp);
  }

} /* end of write_ChimeraX_for_3wz8_M() */


void write_ChimeraX_for_1aon_CV_P_CP(ofname)
  char *ofname;
{
  FILE *fp;

  if (ofname[0] == '-'){
    fp = stdout;  
  }
  else{
    fp = fopen(ofname,"w");  
    printf("#write_ChimeraX_for_3wz8_CV_P_CP() --> '%s'\n",ofname);
  }


  fprintf(fp,"#UCSF ChimeraX script file '%s'\n",ofname);
  fprintf(fp,"#COMMAND %s\n",PAR.COMMAND);
  fprintf(fp,"#DATE    %s\n",PAR.START_DATE);
  fprintf(fp,"open 1aon.cif\n");
  fprintf(fp,"open CV_1aon_pock.pdb\n");
  fprintf(fp,"open P_1aon_pock.pdb\n");
  fprintf(fp,"open CP_1aon_pock.pdb \n");
  fprintf(fp,"windowsize 800 1000\n");
  fprintf(fp,"set bgcolor white\n");
  fprintf(fp,"camera ortho\n");
  fprintf(fp,"lighting simple\n");
  fprintf(fp,"lighting depthCue false\n");
  fprintf(fp,"turn x 95\n");
  fprintf(fp,"turn y 5 \n");
  fprintf(fp,"~display #1\n");
  fprintf(fp,"cartoon #1\n");
  fprintf(fp,"display :GRD\n");
  fprintf(fp,"style :GRD sphere\n");
  fprintf(fp,"size :GRD atomRadius 2.0\n");
  fprintf(fp,"color :GRD gray\n");
  fprintf(fp,"color /A,B,C,D,E,F,G,H,I,J,K,L,M,N gray\n");
  fprintf(fp,"color /O,P,Q,R,S,T,U gray\n");
  fprintf(fp,"color #2 blue\n");
  fprintf(fp,"color #3 green \n");
  fprintf(fp,"color #4 red \n");

  if (ofname[0] != '-'){
    fclose(fp);
  }

} /* end of write_ChimeraX_for_1aon_CV_P_CP() */




void write_RasMol_for_3wz8_XDECO(ofname, type)
  char *ofname;
  char type;  /* 'X', 'D', 'E', 'C','O' */
{
  FILE *fp;

  if (ofname[0] == '-'){
    fp = stdout;  
  }
  else{
    fp = fopen(ofname,"w");  
    printf("#write_RasMol_for_3wz8_XDECO(type '%c') --> '%s'\n",type,ofname);
  }

  fprintf(fp,"#RasMol script file '%s' type '%c'\n",ofname, type);

  fprintf(fp,"#COMMAND %s\n",PAR.COMMAND);
  fprintf(fp,"#DATE    %s\n",PAR.START_DATE);
  fprintf(fp,"#Recommended_RasMol_command: rasmol -width 1000 -height 1000 -script %s\n",ofname);
  if (type == 'X'){
    fprintf(fp,"load X_3wz8.pdb\n");
  }
  else if (type == 'D'){
    fprintf(fp,"load D_3wz8.pdb\n");
  }
  else if (type == 'E'){
    fprintf(fp,"load vdw_E_3wz8.pdb\n");
  }
  else if (type == 'C'){
    fprintf(fp,"load C_3wz8.pdb\n");
  }
  else if (type == 'O'){
    fprintf(fp,"load vdw_O_3wz8.pdb\n");
  }

  fprintf(fp,"background white\n");
  fprintf(fp,"set specular true\n");
  fprintf(fp,"rotate x 180\n");
  fprintf(fp,"rotate y 90\n");
  fprintf(fp,"rotate x -30\n");
  fprintf(fp,"rotate z -20\n");
  fprintf(fp,"wireframe false\n");
  fprintf(fp,"spacefill 120\n");
  if (type == 'X'){
    fprintf(fp,"color gray\n");
  }
  else if (type == 'D'){
    fprintf(fp,"select temperature==300\n");
    fprintf(fp,"color gray\n");
    fprintf(fp,"select temperature==200\n");
    fprintf(fp,"color orange\n");
  }
  else if (type == 'E'){
    fprintf(fp,"select temperature==100\n");
    fprintf(fp,"color gray\n");
    fprintf(fp,"select temperature==300\n");
    fprintf(fp,"color blue\n");
  }
  else if (type == 'C'){
    fprintf(fp,"select temperature==700\n");
    fprintf(fp,"color gray\n");
    fprintf(fp,"select temperature==600\n");
    fprintf(fp,"color magenta\n");
  }
  else if (type == 'O'){
    fprintf(fp,"select temperature<400\n");
    fprintf(fp,"color gray\n");
    fprintf(fp,"select temperature>=400\n");
    fprintf(fp,"color cyan\n");
  }
  else{
    printf("#ERROR(write_RasMol_for_3wz8_XDECO): Improper type '%c'.\n",type);
    exit(1);
  }
  fprintf(fp,"slab 50\n");

  if (ofname[0] != '-'){
    fclose(fp);
  }

} /* end of write_ChimeraX_for_3wz8_XDECO() */
