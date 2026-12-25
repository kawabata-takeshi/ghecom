/*

<globalvar.h>

Definition of basic structures

*/

#define MAX_UNSIGNED_CHAR     256
#define MAX_FILE_NAME         1024
#define MAX_FILE_NAME_LONG    2048
#define MAX_STRING_NODE_LINE  100

#define LAST_MOD_DATE     "2026/12/25"
#define CODED_BY          "coded by Takeshi Kawabata."



#define MIN(i, j) (((i) < (j)) ? (i) : (j))
#define MAX(i, j) (((i) > (j)) ? (i) : (j))


struct OPTION_VALUE{
  char *opt;   /* key string   of option */
  char *val;   /* value string of option */
  int  Lopt;   /* Length of opt[] string */
  int  num;
  char accept; /* accept = 1, this is already translated */
  struct OPTION_VALUE *next,*prev;
};



/** PARAMETERS: for globally defined important parameters **/
struct PARAMETERS{
 char   COMMAND[MAX_FILE_NAME];
 char   HOSTNAME[MAX_FILE_NAME];
 struct OPTION_VALUE OptValHead;  
 char   pdbidPro[8];
 char   radfile[MAX_FILE_NAME];  /* radius file */

 /** Variables for Atomic model for 'A' **/
 char  ipdbfile[MAX_FILE_NAME];
 char  iciffile[MAX_FILE_NAME];
 char  ChainIDStr[32];
 char  asym_id_Str[32];
 char  assembly_id[MAX_FILE_NAME];
 int   MaxAtomForAll; /*  maximum allowed number of atoms for '-atmsel A'. If over '-maxatm', then change '-atmsel R' */
 char  ReadAtmHetType; 
 char  MODELtype;
 char  select_model_num_str[64];

 char   vdwRadiusType;
 float  Runified;
 
 char   Change_N_CA_C_O_Hetatom_to_Atom;  /* 'T' or 'F' */
 char   IgnoreHydrogen; /* 'T': ignore hydrogen atoms.  Skip to read hydrogen atoms or assign zero weight. */

  char OccupType;
  char tFactorType;


 float  grid_width;    
 
 /** Variables for 3D VOXEL for 'A' **/
 char imapfile[MAX_FILE_NAME];
 float CutoffDensity;


 /** parameters for probes */
 float RprobeS;
 float RprobeL;
 float RprobeLmin;
 float RprobeLmax;
 float RprobeSprotrusion;
 float Bin_of_RprobeL;
 char  oprbSpdbfile[MAX_FILE_NAME];
 char  oprbLpdbfile[MAX_FILE_NAME];
 char  omprobfile[MAX_FILE_NAME];

 /* output files */
 char ogrid_pdbfile[MAX_FILE_NAME];
 char ogrid_mapfile[MAX_FILE_NAME];
 char oVdWpdbfile[MAX_FILE_NAME];
 char oVdWmapfile[MAX_FILE_NAME];
 char opocpdbfile[MAX_FILE_NAME];
 char opocmapfile[MAX_FILE_NAME];
 char opropdbfile[MAX_FILE_NAME];
 char orestxtfile[MAX_FILE_NAME];
 char orespdbfile[MAX_FILE_NAME];
  
 /** Variables for Atomic model for Ligand **/
 char  iligpdbfile[MAX_FILE_NAME];
 char  iligciffile[MAX_FILE_NAME];
 char  lig_ReadAtmHetType; 
 char  lig_ChainIDStr[32], lig_asym_id_Str[32], lig_comp_id_Str[32];
 char  lig_assembly_id[MAX_FILE_NAME];
 char  lig_tFactorType;
 char  lig_OccupType;
 char  lig_vdwRadiusType;
 float ligRunified;
 char  oligpdbfile[MAX_FILE_NAME];
 char  oligpdbfile_inp[MAX_FILE_NAME];

 /** Variables for two chains A and B **/
 char ipdbfileA[MAX_FILE_NAME];
 char ipdbfileB[MAX_FILE_NAME];
 char ChainIDStrA[32];
 char ChainIDStrB[32]; 
 
 /** Properties for input molecules **/
 int   N_RESIDUE;    /* number of RESIDUEs */
 int   N_ATOM;       /* number of ATOMs */
 int   N_MODEL;      /* number of MODELs */
 int   N_CHAIN;      /* number of CHAINs */
 float VOL_VDW;      /* VdW volume (A^3) */

 /** Variables for spherical probes **/
 char  GenSphePrb;
 char  osphe_pdbfile[MAX_FILE_NAME];
 char  osphe_dockfile[MAX_FILE_NAME];
 float Dclus_SpheProbe;

 /*** Computational settings ***/
 int    NeighborNum;    /* 6 or 18 or 26 */
 int    NeighX[26],NeighY[26],NeighZ[26];   /* for neighbor voxels */
 int    Nmax_cluster;   /* Number of maximum cluster number */ 
 char   RecursiveQueue;  /* 'R'ecursive call or 'Q'ueur for 'Flood-fill' or 'labeling'  */
 char   ClusPocketType;
 char   opdbfile_inp[MAX_FILE_NAME];  /* output PDB file, just after read PDB file (mainly for debug) */
 float  Min_Pocket_ProbeS; /*  Min small probe number of pocket cluster */
 int    RankKeepCluster;   /* rank keep for large cluster. */

  int   CHNeighborNum;    /* 6 or 18 or 26 */
  char  CHAlgoType;       /* 'B'FS or 'D'ijkstra */
  char  CHStaEnd[MAX_FILE_NAME];  /* start and end point setting */



 /* Others */
 float  MAX_MEMORY_MEGA;  /* Maximum memory size (MEGA BYTE) for one voxel */
 char   SubType[64];    /* Type for Various Purpuse */
 char   Vtype;          /* Visible for progress of calculation */ 
 char   OutCalProcess;  


 /*** for help/manual documents **/
 char   show_help;                    /* 1 or 0: show help */
 char   ohtml_options[MAX_FILE_NAME]; /* output HTML file for options */
 char   otxt_options[MAX_FILE_NAME];  /* output TEXT file for options */
 char   omd_options[MAX_FILE_NAME];   /* output MD   file for options */
 char   otxt_values[MAX_FILE_NAME];   /* output TEXT file for assigned values */
 char   otxt_commands[MAX_FILE_NAME];   /* output TEXT file for command examples */

 /** Date and Computation time **/
 char   START_DATE[MAX_FILE_NAME];  /* Start Date */
 char   END_DATE[MAX_FILE_NAME];    /* End   Date */
 double START_TIME_SEC;   /* Date on starting time ( in second) */
 double COMP_TIME_SEC_PROGRESS;  /* Computation time in progress (in second); */
 double COMP_TIME_SEC;           /* Final Computation time (in second); */
};


/** GLOBAL VARIABLES **/

extern struct PARAMETERS PAR;

