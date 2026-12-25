/*

 <ghecom.c> 

 "Grid-based HECOMi finder"


 Program for pocket detection based on the operations
 of Mathematical Morphology

=========== "ghecom" program ===========

Copyright 2018  Takeshi Kawabata.  All rights reserved.

This software is released under
the GNU Lesser General Public License (LGPL) version 3, see LICENSE.txt.

=========== Installation and Usage ===========

See html file under the "doc/" directory.

=========== Citing "ghecom" program ===========

Please cite:

1) Kawabata T. (2010) Detection of multi-scale pockets on protein surfaces using mathematical morphology. Proteins,78, 1195-1121.

*/

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <strings.h>
#include <math.h>
#include "globalvar.h"
#include "pdbstruct.h"
#include "BasicIO.h"
#include "PdbIO.h"
#include "Radius.h"
#include "Grid3D.h"
#include "VecFunc.h"
#include "OpeMMorph.h"
#include "OpeStd3DPr.h"
#include "OpeClus3DPr.h"
#include "MscShPrb.h"
#include "MscLabelAtm.h"
#include "MscLabelRes.h"
#include "MscPockClus.h"
#include "MscSkelClus.h"
#include "HeapSort.h"
#include "OpnRotPrb.h"
#include "TauOpnRotPrb.h"
#include "MapCCP4_CHAR.h"
#include "MapCCP4.h"
#include "LigsitePSP.h"
#include "GenSphePrb.h"
#include "ClusSphePrb.h"
#include "TreeSphePrb.h"
#include "FldFillQue.h"
#include "ReadOpt.h"
#include "ClusBinPock.h"
#include "C3mapMergeSort.h"
#include "ConSpheres.h"
#include "ShortestPath.h"
#include "ATOMs_ghecom_from_PDBmmCIF.h"
#include "Option.h"



struct PARAMETERS PAR;

/*** FUNCTIONS (LOCAL) ***/

int main(argc,argv)
  int argc;
  char **argv;
{
 /*
 printf("'%s' '%s' --> %d\n",argv[1], argv[2], exist_mode_and_option_in_option_table(argv[1], argv[2]));
 exit(1);
 */
 char MODE[8]; 
 int i,k, NatomPdb;
 char oMoVpdbfile[MAX_FILE_NAME], oMoVmapfile[MAX_FILE_NAME];
 char omapfile[MAX_FILE_NAME]; 


 char comment[MAX_FILE_NAME_LONG];
 struct STRING_NODE ComStrHead;
 /* for probe spheres */
 int    Ngrid_probeS,Ngrid_probeP; 
 struct CHAR3DMAP MapS;
 struct CHAR3DMAP MapP;
 float margin_width, voxel_volume;

 /* for multiscale probe sphere */
 struct MULSC_SHELL_PRB  MSprb;
 float  Wshell;   /* Width of shell. (default 2.0*PAR.RprobeS) */


 /* for multiscale pocket clustering  */
 struct GRID_CLUSTER Gclus;
 int    threCluster_char_min;
 int    threCluster_char_max;

 /* for protein molecules  */
 struct CHAR3DMAP MapX;  /* 3D map for protein shape */
 struct CHAR3DMAP MapY;  /* Additional 3D map for multi-scale probes    */
 struct CHAR3DMAP MapZ;  /* Additional 3D map for clustering of pockets */
 struct CHAR3DMAP ClusterMapHead;  /* Head of linked list of Cluster (small) maps  */
 struct ATOM ProAtomHead;
 struct RESIDUE ProResHead;
 float MinP[3],MaxP[3];  /* Min and Maximum XYZ Values for ordinates of protein */
 int   MinN[3],MaxN[3];  /* Min and Maximum Grid Int   for foreground of the map */
 float MinL[3],MaxL[3];  /* Min and Maximum XYZ Values for ordinates of ligand  */
 int   Ngrid_VdW,Ngrid;
 struct FLOAT2DMAP DisMapPro;
 char   pdbidPro[8],pdbidProA[8],pdbidProB[8];
 double M[3],CovM[3][3],PCaxis[3][3],PCvar[3],Psta[3],Pend[3];

 /* for ligand molecule  */
 struct ATOM LigAtomHead;
 int    NatomLig;
 
 char   pdbidLig[8];

 /* for 3D density map  */
 struct VOXEL Voxel;

 /* for spherical probes  */
 struct ATOM ProbeAtomHead;
 struct RESIDUE ProbeClusHead;

 /** For detected pockets **/
 int  Ngrid_pocket;
 int  Ncluster, Nbit_cluster[MAX_UNSIGNED_CHAR];
 int    Min_Pocket_GridNum;
 char  cluster_success; 
 char  OrigPosString[MAX_FILE_NAME], NgridString[MAX_FILE_NAME];
 int   Nword, Wsta[10],Wend[10];
 char  buffstr[MAX_FILE_NAME];

 /** For Interface Between Two Chains  **/
 struct ATOM ProAtomHeadA;
 struct ATOM ProAtomHeadB;
 int NatomPdbA, NatomPdbB;
 float MinA[3],MaxA[3];  /* Min and Maximum Values for XYZ cordinates of protein A */ 
 float MinB[3],MaxB[3];  /* Min and Maximum Values for XYZ cordinates of protein B */
 int   Ngrid_VdW_A,Ngrid_VdW_B;
 int   Ngrid_gapAB;
 int Natom_interA, Natom_interB;

 /*** MODE=CSph (Contacting Spheres) ***/
 int Nconspheres;
 struct ATOM ConSpheAtomHead;
 char  ConSphe_RGBTstr[MAX_FILE_NAME];
 char icen_pdbfile[MAX_FILE_NAME], isphe_pdbfile[MAX_FILE_NAME],osphe_wrlfile[MAX_FILE_NAME];
 int PCnum_ConSphe;
 float Rmin_ConSphe; 
 char ExcludeEscapeConSphe;

 Nconspheres = 10;
 sprintf(ConSphe_RGBTstr,"0:1:0:0.5");
 icen_pdbfile[0] = '\0';
 isphe_pdbfile[0] = '\0';
 sprintf(osphe_wrlfile,"consphe.wrl");
 PCnum_ConSphe = 0;
 Rmin_ConSphe = -1.0;
 ExcludeEscapeConSphe = 'F';

 /*** Other variables ***/
 char igridfile[MAX_FILE_NAME], igridfileA[MAX_FILE_NAME], igridfileB[MAX_FILE_NAME];
 int  thre_min_gridA, thre_max_gridA;
 char chain_select_grid,chain_select_gridA;
 float Vvoxel; 
 int Nshift[3]; 
 int  NP,NL,NPL;
 float Rec,Pre,Fme,Tani;

 struct OPTION_VALUE *ov;

 int start_voxpnt[3], end_voxpnt[3];


 /*** Set Default Value ***/
 sprintf(PAR.START_DATE,"%s",Get_Date_String());
 sprintf(PAR.HOSTNAME,"%s",string_getenv("HOSTNAME"));
 PAR.START_TIME_SEC = Get_Time_in_Second_by_Double();
 PAR.COMP_TIME_SEC          = 0.0;
 PAR.COMP_TIME_SEC_PROGRESS = 0.0;

 PAR.N_ATOM    = 0;
 PAR.N_RESIDUE = 0;
 PAR.N_ATOM    = 0;
 PAR.N_CHAIN   = 0;

 thre_min_gridA = 1; thre_max_gridA = 254;
 chain_select_grid = chain_select_gridA = '-';
 PAR.SubType[0] = '\0';


 /* MODE = 'P'; */
 sprintf(PAR.ChainIDStr, "-");
 sprintf(PAR.ChainIDStrA,"-");
 sprintf(PAR.ChainIDStrB,"-");
 
 Min_Pocket_GridNum = 0; 

 oMoVpdbfile[0] = oMoVmapfile[0] = '\0';
 OrigPosString[0] = NgridString[0] = '\0';
 MSprb.Nradius = 0;

 ComStrHead.next = NULL; ComStrHead.prev = NULL; ComStrHead.line[0] = '\0';
 
 igridfile[0] = igridfileA[0] = igridfileB[0] = '\0';
 PAR.radfile[0] = '\0';

 threCluster_char_min  = 0; 
 threCluster_char_max  = 254; 
 /* PAR.RankKeepCluster = -1; */
 sprintf(PAR.select_model_num_str,"-1");


 assign_global_variables_by_option_table_default_values();

 setup_command_string_from_arguments(argc,argv,PAR.COMMAND);
 assign_global_variables_by_argc_argv(argc, argv);

 MODE[0] = '\0';

 if ((argc>1) && (argv[1][0]!='-')){ 
   sprintf(MODE,"%s",argv[1]);
 }

 if ((argc==1)&&(MODE[0]=='\0')){
   printf("Usage:ghecom [MODE] <options>\n");
   printf(" LastModDate:%s\n", LAST_MOD_DATE);
   printf("Typing 'ghecom [MODE]', such as 'ghecom P', provides detailed usages of the given MODE.\n");
   printf("Typing 'ghecom -h' provides all the options.\n");
   print_modes_information();
   exit(1);
 }


 if (MODE[0]!='\0'){
   if ((argc==2) || ((argc>1)  && ((strncmp(argv[1],"-h",2)==0) || (strncmp(argv[1],"-H",2)==0)) )) {
     output_usage_and_options_for_given_mode(MODE);
     exit(1);
   } 
 }
 
 if ((MODE[0]=='\0') && (PAR.show_help == 1)){ 
   output_option_table_in_text("-");
   exit(1);
 }

 
 if (PAR.otxt_options[0] != '\0'){
   output_option_table_in_text(PAR.otxt_options);
 }

 if (PAR.ohtml_options[0] != '\0'){
   output_option_table_in_html(PAR.ohtml_options);
 }

 if (PAR.omd_options[0] != '\0'){
   output_option_table_in_markdown(PAR.omd_options);
 }

 if (PAR.otxt_values[0] != '\0'){
   output_assigned_values_in_text(PAR.otxt_values);
 }

 if (PAR.otxt_commands[0] != '\0'){
   output_command_examples_in_text(PAR.otxt_commands);
   sprintf(buffstr,"%s.3wz8_DECO.cxc",PAR.otxt_commands);
   write_ChimeraX_for_3wz8_DECO(buffstr);
   sprintf(buffstr,"%s.3wz8_P.cxc",PAR.otxt_commands);
   write_ChimeraX_for_3wz8_P(buffstr);
   sprintf(buffstr,"%s.3wz8_M.cxc",PAR.otxt_commands);
   write_ChimeraX_for_3wz8_M(buffstr);
   sprintf(buffstr,"%s.1aon_CV_P_CP.cxc",PAR.otxt_commands);
   write_ChimeraX_for_1aon_CV_P_CP(buffstr);
   
   sprintf(buffstr,"%s.3wz8_X.rasmol",PAR.otxt_commands);
   write_RasMol_for_3wz8_XDECO(buffstr,'X');
   sprintf(buffstr,"%s.3wz8_D.rasmol",PAR.otxt_commands);
   write_RasMol_for_3wz8_XDECO(buffstr,'D');
   sprintf(buffstr,"%s.3wz8_E.rasmol",PAR.otxt_commands);
   write_RasMol_for_3wz8_XDECO(buffstr,'E');
   sprintf(buffstr,"%s.3wz8_C.rasmol",PAR.otxt_commands);
   write_RasMol_for_3wz8_XDECO(buffstr,'C');
   sprintf(buffstr,"%s.3wz8_O.rasmol",PAR.otxt_commands);
   write_RasMol_for_3wz8_XDECO(buffstr,'O');
 }

 if (argc<4){
   exit(1);
 }
 /****** READ ARGUMENTS ***********/
 PAR.OptValHead.next = NULL;
 Read_Options_From_Arguments(argc,argv,PAR.COMMAND,&(PAR.OptValHead));


 ov = &(PAR.OptValHead);
 while (ov->next != NULL){
   ov = ov->next;
        if (strcmp(ov->opt,"opos")==0){ sprintf(OrigPosString,"%s",ov->val);}
   else if (strcmp(ov->opt,"ngri")==0){ sprintf(NgridString,"%s",ov->val);}
   else if (strcmp(ov->opt,"opdb")==0){ sprintf(PAR.opropdbfile,"%s",ov->val);}
   else if (strcmp(ov->opt,"wsh")==0){ Wshell = atof(ov->val);}
   else if (strcmp(ov->opt,"icenpdb")==0){ sprintf(icen_pdbfile,"%s",ov->val);}
   else if (strcmp(ov->opt,"osphewrl")==0){ sprintf(osphe_wrlfile,"%s",ov->val);}
   else if (strcmp(ov->opt,"csRGBT")==0){ sprintf(ConSphe_RGBTstr,"%s",ov->val);}
   else if (strcmp(ov->opt,"PCconsphe")==0){ PCnum_ConSphe = atoi(ov->val);}
   else if (strcmp(ov->opt,"csRmin")==0){ Rmin_ConSphe = atof(ov->val);}
   else if (strcmp(ov->opt,"igA")==0) { sprintf(igridfileA,"%s",ov->val);}
   else if (strcmp(ov->opt,"igB")==0) { sprintf(igridfileB,"%s",ov->val);}
   else if (strcmp(ov->opt,"igridpdbA")==0) { sprintf(igridfileA,"%s",ov->val);}
   else if (strcmp(ov->opt,"igridpdbB")==0) { sprintf(igridfileB,"%s",ov->val);}
   else if (strcmp(ov->opt,"igridpdb")==0) { sprintf(igridfile,"%s",ov->val);}
   else if (strcmp(ov->opt,"isphepdb")==0) { sprintf(isphe_pdbfile,"%s",ov->val);}
   else if (strcmp(ov->opt,"omovpdb")==0) { sprintf(oMoVpdbfile,"%s",ov->val);}
   else if (strcmp(ov->opt,"omovmap")==0) { sprintf(oMoVmapfile,"%s",ov->val);}
   else if (strcmp(ov->opt,"tgAx")==0) { thre_max_gridA = atoi(ov->val);}
   else if (strcmp(ov->opt,"tgAi")==0) { thre_min_gridA = atoi(ov->val);}
   else if (strcmp(ov->opt,"cgA")==0) { chain_select_gridA = ov->val[0];}
   else if (strcmp(ov->opt,"chaingrid")==0) { chain_select_grid = ov->val[0];}
   else if (strcmp(ov->opt,"omap")==0) {sprintf(omapfile,"%s",ov->val);}
   else if (strcmp(ov->opt,"thc")==0) { threCluster_char_max = atoi(ov->val); }
   else if (strcmp(ov->opt,"thci")==0) { threCluster_char_min = atoi(ov->val); }
   else if (strcmp(ov->opt,"Nconsphe")==0) { Nconspheres = atoi(ov->val); }
   else if (strcmp(ov->opt,"Xescsphe")==0) { ExcludeEscapeConSphe = ov->val[0]; }
   else { printf("#WARNING:Can't understand option '%s'\n",ov->opt); }
 }

 printf("#MODE '%s'\n",MODE);
 printf("/*** [0] General procedures commonly used for all the MODE ***/\n");
 /*** [0] General procedures commonly used for all the MODE ***/

 MapX.grid_width = MapY.grid_width  = MapZ.grid_width  = PAR.grid_width;
 MapP.grid_width = MapS.grid_width  = PAR.grid_width;
 MapX.malloced = MapY.malloced = MapZ.malloced = MapP.malloced = MapS.malloced  =  0; 
 
 printf("#COMMAND %s\n",PAR.COMMAND);
 if ( (PAR.opocpdbfile[0]=='\0') && (exist_mode_and_option_in_option_table(MODE, "-opockpdb" )==0)){
    sprintf(PAR.opocpdbfile,"%s.pock.pdb",PAR.ipdbfile);
 }

 ProAtomHead.next = NULL;
 ProAtomHeadA.next = NULL;
 ProAtomHeadB.next = NULL;

 /** [1-1] Setup margin_width **/
 
   margin_width = 2.0*PAR.RprobeS; 
   if ( exist_mode_and_option_in_option_table(MODE, "-rs" )==1){
       margin_width = 2.0*PAR.RprobeS; 
   }
   if ( exist_mode_and_option_in_option_table(MODE, "-rl" )==1){
       margin_width = 2.0*PAR.RprobeL; 
   }
   if ( exist_mode_and_option_in_option_table(MODE, "-rlx" )==1){
       margin_width = 2.0*PAR.RprobeLmax;
   }
   margin_width += MapX.grid_width*2;
   printf("#margin_width %f (angstrom)\n", margin_width);
 /*** [1-2] Read PDB file  ***/

 if ((PAR.ipdbfile[0]!='\0')||(PAR.iciffile[0]!='\0')){
   if (PAR.ipdbfile[0] != '\0'){
     Read_PDB_File(PAR.ipdbfile,&ProAtomHead,pdbidPro,'H', PAR.ChainIDStr, PAR.ReadAtmHetType,'F','F',PAR.MODELtype);
     sprintf(comment,"INPUT_RECEPTOR_PDB_FILE:%s",PAR.ipdbfile); Add_String_to_STRING_NODE(&ComStrHead,comment); 
   }
   else if (PAR.iciffile[0] != '\0'){
     Read_mmCIF_File(PAR.iciffile,&ProAtomHead,'A',PAR.ReadAtmHetType, PAR.ChainIDStr, PAR.asym_id_Str, PAR.assembly_id,"-", PAR.MaxAtomForAll);
     sprintf(comment,"INPUT_RECEPTOR_mmCIF_FILE:%s",PAR.iciffile); Add_String_to_STRING_NODE(&ComStrHead,comment); 
   }

   if (pdbidPro[0]!='\0') {sprintf(PAR.pdbidPro,"%s",pdbidPro);} else {sprintf(PAR.pdbidPro,"0XXX");}

   NatomPdb = Number_Of_ATOMs(&ProAtomHead); 
   Assign_Radius_to_ATOMs(&ProAtomHead,PAR.vdwRadiusType,PAR.Runified);
   Assign_Weight_to_ATOMs(&ProAtomHead);
   MinMaxXYZ_Of_Atoms(&ProAtomHead,MinP,MaxP); 
   printf("#MinP %f %f %f MaxP %f %f %f\n", MinP[0], MinP[1], MinP[2], MaxP[0], MaxP[1], MaxP[2]);
   Make_Residue_List(&ProAtomHead,&ProResHead);
   setup_RESIDUE_Pos_as_center_of_gravity(&ProResHead);
   PAR.N_ATOM    = Number_Of_ATOMs(&ProAtomHead);
   PAR.N_RESIDUE = Number_Of_RESIDUEs(&ProResHead);
   PAR.N_MODEL   = Number_Of_MODELs(&ProAtomHead);
   PAR.N_CHAIN   = Number_Of_CHAINs(&ProAtomHead);
   printf("N_ATOM    %d\n",PAR.N_ATOM);
   printf("N_RESIDUE %d\n",PAR.N_RESIDUE);
   printf("N_MODEL   %d\n",PAR.N_MODEL);
   printf("N_CHAIN   %d\n",PAR.N_CHAIN);

   sprintf(comment,"NATOM_OF_RECEPTOR:%d",NatomPdb);
   Add_String_to_STRING_NODE(&ComStrHead,comment); 
  
   if (PAR.opdbfile_inp[0]!='\0'){ 
     Write_PDB_File(PAR.opdbfile_inp,'w',&ProAtomHead,"",&ComStrHead);
   }

    /*** [1-2-1] Generate Spherical Probes  ***/
    if (PAR.GenSphePrb=='T'){
      Malloc_FLOAT2DMAP(&DisMapPro,Number_Of_ATOMs(&ProAtomHead)); 
      Cal_Distance_FLOAT2DMAP(&ProAtomHead,&DisMapPro);
      Make_Probe_Spheres_Three_Contact_NEIGHBOR_list(&ProbeAtomHead,&ProAtomHead,PAR.RprobeS,&DisMapPro);
      if (PAR.Dclus_SpheProbe>0.0) {
        Make_Single_Linkage_Cluster_Of_Atoms(&ProbeAtomHead,&ProbeClusHead,PAR.Dclus_SpheProbe);
        Extract_Rep_Atoms_in_Cluster_Center(&ProbeAtomHead,&ProbeClusHead);
       }

      /* Write_PDB_File("prbN.pdb",'w',&ProbeAtomHead,"",&ComStrHead); */
    }

    /*** [1-2-2] Malloc Huge 3D grids for the PDB molecule  ***/
 
   if ((OrigPosString[0] !='\0') && (NgridString[0] != '\0')){
     Split_to_Words(OrigPosString,':',&Nword,Wsta,Wend,10);
     Get_Part_Of_Line(buffstr,OrigPosString,Wsta[0],Wend[0]); MapX.OrigPos[0] = atof(buffstr);
     Get_Part_Of_Line(buffstr,OrigPosString,Wsta[1],Wend[1]); MapX.OrigPos[1] = atof(buffstr);
     Get_Part_Of_Line(buffstr,OrigPosString,Wsta[2],Wend[2]); MapX.OrigPos[2] = atof(buffstr);
  
     Split_to_Words(NgridString,':',&Nword,Wsta,Wend,10);
     Get_Part_Of_Line(buffstr,NgridString,Wsta[0],Wend[0]); MapX.N[0] = atoi(buffstr);
     Get_Part_Of_Line(buffstr,NgridString,Wsta[1],Wend[1]); MapX.N[1] = atoi(buffstr);
     Get_Part_Of_Line(buffstr,NgridString,Wsta[2],Wend[2]); MapX.N[2] = atoi(buffstr);
    }
 
   else{
    Decide_Num_Grid_3D(MapX.N,MapX.OrigPos,MapX.grid_width, margin_width, MinP,MaxP, '-');
   }


   Malloc_CHAR3DMAP(&MapX, MapX.N[0], MapX.N[1], MapX.N[2]);
 
   Ngrid_VdW = Set_Bit_3DMAP_Inside_Atoms(&MapX,&ProAtomHead,1,1.0);
   Ngrid_VdW = Count_Specific_3DMAP(&MapX,1);
   printf("#Ngrid_VdW %d\n",Ngrid_VdW);
   PAR.VOL_VDW = Ngrid_VdW * MapX.grid_width * MapX.grid_width * MapX.grid_width;
   printf("VOL_VDW %f\n",PAR.VOL_VDW);
   sprintf(comment,"grid_width %6.3f A VdW volume: %d grids, %.2f AAA",
          MapX.grid_width,Ngrid_VdW,Ngrid_VdW*MapX.grid_width*MapX.grid_width*MapX.grid_width);
   Add_String_to_STRING_NODE(&ComStrHead,comment); 
 }

 /*** [1-3] Read 3D density map  ***/
 else if (PAR.imapfile[0]!='\0'){
   Read_MapCCP4_File_VOXEL(&Voxel,PAR.imapfile,'-',-1.0);
   Malloc_CHAR3DMAP(&MapX, Voxel.N[0], Voxel.N[1], Voxel.N[2]);
   Initialize_CHAR3DMAP(&MapX);
   assign_CHAR3DMAP_from_VOXEL(&MapX,&Voxel,PAR.CutoffDensity,1);
   Foreground_MinMax_CHAR3DMAPL(&MapX,1,MinN,MaxN);
   printf("#margin_width %f margin_voxel %.1f\n",margin_width, margin_width/MapX.grid_width);
   resize_CHAR3DMAP_from_MinMax_and_MarginWidth(&MapX,MinN,MaxN,margin_width,MapY.N,MapY.OrigPos);

   if ((MapX.N[0] != MapY.N[0])|| (MapX.N[1] != MapY.N[1])|| (MapX.N[2] != MapY.N[2])){
      MapY.grid_width = MapX.grid_width;
      Malloc_CHAR3DMAP(&MapY, MapY.N[0], MapY.N[1], MapY.N[2]);
      Initialize_CHAR3DMAP(&MapY);
      copy_CHAR3DMAP_Same_GRID_and_Diff_OrigPos(&MapY,&MapX);
      Free_CHAR3DMAP(&MapX);
      Malloc_CHAR3DMAP(&MapX, MapY.N[0], MapY.N[1], MapY.N[2]);
      Copy_CHAR3DMAP(&MapX, &MapY);
      Free_CHAR3DMAP(&MapY);
   }
 }

 if (PAR.oVdWpdbfile[0]!='\0'){ 
   Output_CHAR3DMAP_PDB_format(PAR.oVdWpdbfile,'w',&MapX,1,"Protein VdW Volume",&ComStrHead); 
 }

 if (PAR.oVdWmapfile[0]!='\0'){ 
   Write_MapCCP4_File_CHAR3DMAP(PAR.oVdWmapfile,&MapX,'D');
 }

 /*** [ProbeP] Set up probeP, as MapP  ***/
 if ( exist_mode_and_option_in_option_table(MODE, "-rl" )==1){
    printf("/*** [1-4] Set up probeP  ***/\n");
    Ngrid_probeP = Make_Sphere_Probe_Map(&MapP,PAR.RprobeL,MapP.grid_width);
    if (PAR.oprbLpdbfile[0] != '\0'){
      Output_CHAR3DMAP_PDB_format(PAR.oprbLpdbfile,'w',&MapP,1,"Large probe sphere",&ComStrHead);
    }
 }

 /*** [ProbeS] Set up probeS, as MapS  ***/
 if ( exist_mode_and_option_in_option_table(MODE, "-rs" )==1){
    printf("/*** [1-5] Set up probeS  ***/\n");
    Ngrid_probeS = Make_Sphere_Probe_Map(&MapS,PAR.RprobeS,MapS.grid_width);
    if (PAR.oprbSpdbfile[0] != '\0'){
      Output_CHAR3DMAP_PDB_format(PAR.oprbSpdbfile,'w',&MapS,1,"Small probe sphere",&ComStrHead);
    }
    Min_Pocket_GridNum =  (int)(PAR.Min_Pocket_ProbeS * Ngrid_probeS); 
    printf("#PAR.Min_Pocket_ProbeS %f Ngrid_probeS %4d probeL %5d\n",PAR.Min_Pocket_ProbeS,Ngrid_probeS,Ngrid_probeP);
    printf("PAR.Min_Pocket_ProbeS %f Min_Pocket_GridNum %d\n",PAR.Min_Pocket_ProbeS,Min_Pocket_GridNum);
 }


 /*** [ProbeS for protrusion] Set up probeS, as MapS with RprobeSprotrusion  ***/
 if ( exist_mode_and_option_in_option_table(MODE, "-rsprt" )==1){

    Ngrid_probeS = Make_Sphere_Probe_Map(&MapS, PAR.RprobeSprotrusion, MapS.grid_width);
    if (PAR.oprbSpdbfile[0] != '\0'){
      Output_CHAR3DMAP_PDB_format(PAR.oprbSpdbfile,'w',&MapS,1,"Small probe sphere",&ComStrHead);
    }
    Min_Pocket_GridNum =  (int)(PAR.Min_Pocket_ProbeS * Ngrid_probeS); 
    printf("#PAR.Min_Pocket_ProbeS_RprobeSprotrusion %f Ngrid_probeS %4d probeL %5d\n",PAR.Min_Pocket_ProbeS,Ngrid_probeS,Ngrid_probeP);
  }



 /*** [MSprb] Set up multiscale probe MSprb  ***/ 
 if (( exist_mode_and_option_in_option_table(MODE, "-rli" )==1) && (exist_mode_and_option_in_option_table(MODE, "-rlx" )==1) &&
     ( exist_mode_and_option_in_option_table(MODE, "-br" )==1) ){

   printf("#*** [1-6:Probe MSprb] Set up multiscale probe MSprb  ***\n");
   printf("#PAR.RprobeLmin %f PAR.RprobeLmax %f PAR.Bin_of_RprobeL %f\n",PAR.RprobeLmin,PAR.RprobeLmax,PAR.Bin_of_RprobeL);
   /** [MSprb-1] Set Radius Array : MSprb.Rarray[] **/
   if (PAR.Bin_of_RprobeL>0.0){
     Set_Rarray_By_Min_Max_Bin(MSprb.Rarray,&(MSprb.Nradius), PAR.RprobeLmin, PAR.RprobeLmax, PAR.Bin_of_RprobeL);
   } 
   else if (MSprb.Nradius==1){ MSprb.Rarray[0] = PAR.RprobeLmax;}
   else if (MSprb.Nradius > 0){
    Set_Rarray_By_Nradius_Min_Max(MSprb.Rarray,MSprb.Nradius,PAR.RprobeLmin,PAR.RprobeLmax,PAR.Bin_of_RprobeL);
   }
   else{ 
     printf("#ERROR:MSprb.Nradius or PAR.Bin_of_RprobeL were not properly assigned.\n");
     exit(1);
   }

   sprintf(comment,"MIN_RLARGE:%f",PAR.RprobeLmin);
   Add_String_to_STRING_NODE(&ComStrHead,comment); 
   sprintf(comment,"MAX_RLARGE:%f",PAR.RprobeLmax);
   Add_String_to_STRING_NODE(&ComStrHead,comment); 
   sprintf(comment,"BIN_RLARGE:%f",PAR.Bin_of_RprobeL);
   Add_String_to_STRING_NODE(&ComStrHead,comment); 
   sprintf(comment,"Wshell:%f",Wshell);
   Add_String_to_STRING_NODE(&ComStrHead,comment); 
   
   /** [MSprb-2] Make MultiScale Shell Sphere Probe, as MSprb **/
   MSprb.grid_width = MapX.grid_width;
   Make_MultiScale_Sphere_Shell_Probe_Map(&MSprb);
   if (PAR.omprobfile[0] != '\0'){
     Write_PDB_File_MultiSc_Shell_Spheres(PAR.omprobfile,&MSprb,"MultiScale Shell Sphere Probe",&ComStrHead);
   }

   /** [MSprb-3] Malloc MapY for multiscale probe calculations */
   for (k=0;k<3;++k){ 
     MapY.N[k] = MapX.N[k]; 
     MapY.OrigPos[k] = MapX.OrigPos[k]; 
   }
   MapY.grid_width = MapX.grid_width; 
   Malloc_CHAR3DMAP(&MapY, MapY.N[0], MapY.N[1], MapY.N[2]);
 
   Wshell = PAR.RprobeS * 2;
 }

 /*************************/ 
 /** MODE 'D' : Dilation **/
 /*************************/ 

  if (strcmp(MODE,"D")==0){ 
    /* Ngrid_probe = Make_Sphere_Probe_Map(&MapP,PAR.RprobeS,MapP.grid_width); */
    printf("#Ngrid_probeP %d\n", Ngrid_probeP);
    Dilation(&MapX, &MapP,1,2,'O');
    Output_CHAR3DMAP_PDB_format("dilation.pdb",'w',&MapP,1,"S",&ComStrHead); 
    if (PAR.ogrid_pdbfile[0] != '\0'){
      Output_CHAR3DMAP_PDB_format(PAR.ogrid_pdbfile,'w',&MapX,2,"1:VdW 2:Dilation",&ComStrHead);  
    }
    if (PAR.ogrid_mapfile[0] != '\0'){
       Write_MapCCP4_File_CHAR3DMAP(PAR.ogrid_mapfile,&MapX,'B',2);
    }
  }

 /************************/ 
 /** MODE 'E' : Erosion **/
 /************************/ 
 
 if (strcmp(MODE,"E")==0){
    /* Ngrid_probe = Make_Sphere_Probe_Map(&MapP,PAR.RprobeS,MapP.grid_width); */
    Erosion(&MapX,&MapP,1,2,'O');
    if (PAR.ogrid_pdbfile[0] != '\0'){
      Output_CHAR3DMAP_PDB_format(PAR.ogrid_pdbfile,'w',&MapX, 2," 1:VdW 2:Erosion",&ComStrHead); 
    }
    if (PAR.ogrid_mapfile[0] != '\0'){
       Write_MapCCP4_File_CHAR3DMAP(PAR.ogrid_mapfile,&MapX,'B',2);
    }

    if (PAR.oVdWpdbfile[0]!='\0'){ 
      Output_CHAR3DMAP_PDB_format(PAR.oVdWpdbfile,'w',&MapX, 1," 1:VdW 2:Erosion",&ComStrHead); 
    }
 }
 
 /*********************************************/
 /** MODE 'C' : Closing or moleculer Surface **/
 /*********************************************/

 if (strcmp(MODE,"C")==0){
    /* Ngrid_probe = Make_Sphere_Probe_Map(&MapP,PAR.RprobeS,MapP.grid_width);
       Output_CHAR3DMAP_PDB_format("probe.gdb",'w',&MapP,1,"Probe Sphere",&ComStrHead); */
    
    Dilation(&MapX,&MapP,1,2,'O');
    
    Ngrid = Erosion(&MapX,&MapP,2,4);

    if (PAR.ogrid_pdbfile[0] != '\0'){
      Output_CHAR3DMAP_PDB_format(PAR.ogrid_pdbfile,'w',&MapX, 4,"Closing(molecular volume) 1:VdW 2:Dilation 4:Erosion(Closing)",&ComStrHead); 
    }
    if (PAR.ogrid_mapfile[0] != '\0'){
       Write_MapCCP4_File_CHAR3DMAP(PAR.ogrid_mapfile,&MapX,'B',4);
    }
   /*
    sprintf(comment,"Molecular Volume %d grids, %.2f AAA",
       Ngrid,Ngrid*MapX.grid_width*MapX.grid_width*MapX.grid_width);
    Add_String_to_STRING_NODE(&ComStrHead,comment);

    Reset_Specific_3DMAP(&MapX,4);
    Extract_Specific_3DMAP(&MapX,8);
    Extract_Surface_3DMAP(&MapX,8,16);
    Extract_Specific_3DMAP(&MapX,16);
    if (oMoVpdbfile[0]!= '\0'){
      Output_CHAR3DMAP_PDB_format(oMoVpdbfile,'w',&MapX,1,"Molecular Surface with probe",&ComStrHead); 
    }
    if (oMoVmapfile[0]!= '\0'){
      Write_MapCCP4_File_CHAR3DMAP(oMoVmapfile,&MapX,'D');
    }
    */
  }


 /*************************/
 /** MODE 'O' : Opening  **/
 /*************************/

 if (strcmp(MODE,"O")==0){
    /*
    Ngrid_probe = Make_Sphere_Probe_Map(&MapP,PAR.RprobeS,MapP.grid_width);
    Output_CHAR3DMAP_PDB_format("probe.gdb",'w',&MapP,1,"Probe Sphere",&ComStrHead);
    */
  
    Ngrid = Erosion(&MapX,&MapP,1,2);
    sprintf(comment,"Eroded Volume %d grids, %.2f AAA",
       Ngrid,Ngrid*MapX.grid_width*MapX.grid_width*MapX.grid_width);
    Add_String_to_STRING_NODE(&ComStrHead,comment);
    Dilation(&MapX,&MapP,2,4,'O');
    Ngrid = Count_Specific_3DMAP(&MapX,4);
    sprintf(comment,"Opening Volume %d grids, %.2f AAA",
       Ngrid,Ngrid*MapX.grid_width*MapX.grid_width*MapX.grid_width);
    Add_String_to_STRING_NODE(&ComStrHead,comment);
    if (PAR.ogrid_pdbfile[0] != '\0'){
      Output_CHAR3DMAP_PDB_format(PAR.ogrid_pdbfile,'w',&MapX,4,"4:Opening",&ComStrHead); 
    }
    if (PAR.ogrid_mapfile[0] != '\0'){
       Write_MapCCP4_File_CHAR3DMAP(PAR.ogrid_mapfile,&MapX,'B',4);
    }

    if (PAR.oVdWpdbfile[0]!='\0'){ 
      Output_CHAR3DMAP_PDB_format(PAR.oVdWpdbfile,'w',&MapX, 1," 1:VdW 2:Erosion 4:Opening",&ComStrHead); 
    }
  }



  /***************************************************************************/
  /** MODE 'LCV' : Ligand Contacting Volume  (( X + P ) and not X ) opn S) **/
  /***************************************************************************/

  if (strcmp(MODE,"LCV")==0){
    Ngrid_probeS = Make_Sphere_Probe_Map(&MapS,PAR.RprobeS, MapS.grid_width);
    Ngrid_probeP = Make_Sphere_Probe_Map(&MapP,PAR.RprobeL, MapP.grid_width);
    /* Output_CHAR3DMAP_PDB_format("probe.gdb",'w',&MapP,1,"Probe Sphere",&ComStrHead); */
    Dilation(&MapX,  &MapP, 1, 2, 'O');
    Extract_A_and_notB_3DMAP(&MapX, 2, 1, 4);
    Erosion(  &MapX, &MapS, 4, 8, 'O');
    Dilation( &MapX, &MapS, 8, 16, 'O');
    Ngrid = Extract_Specific_3DMAP(&MapX, 16);
    printf("#Ngrid %d\n",Ngrid);
    if (PAR.opocpdbfile[0] != '\0'){
      Output_CHAR3DMAP_PDB_format(PAR.opocpdbfile,'w',&MapX,1,"Ligand Contacting Volume  (( X + P ) and not X ) opn S)",&ComStrHead);
    }
    if (PAR.opocmapfile[0] != '\0'){
       Write_MapCCP4_File_CHAR3DMAP(PAR.opocmapfile,&MapX,'D');
    }
    if (PAR.GenSphePrb=='T'){
      /*
      Malloc_FLOAT2DMAP(&DisMapPro,Number_Of_ATOMs(&ProAtomHead));
      Cal_Distance_FLOAT2DMAP(&ProAtomHead,&DisMapPro);
      Make_Probe_Spheres_Three_Contact_NEIGHBOR_list(&ProbeAtomHead,&ProAtomHead,PAR.RprobeL,&DisMapPro);
      */
      if (PAR.osphe_pdbfile[0]!='\0'){
        Write_PDB_File(PAR.osphe_pdbfile,'w',&ProbeAtomHead, "PROBES: for LCV",&ComStrHead);
      }
    }
  }

  /********************************************************************************************/
  /** MODE 'LCV2' : Ligand Contacting Volume: Another definition  ( X + P ) and not(X cls S) **/
  /********************************************************************************************/

  if (strcmp(MODE,"LCV2")==0){
    Ngrid_probeS = Make_Sphere_Probe_Map(&MapS,PAR.RprobeS, MapS.grid_width);
    Ngrid_probeP = Make_Sphere_Probe_Map(&MapP,PAR.RprobeL, MapP.grid_width);
    /* Output_CHAR3DMAP_PDB_format("probe.gdb",'w',&MapP,1,"Probe Sphere",&ComStrHead); */
    Dilation( &MapX, &MapS, 1, 2, 'O');
    Erosion(  &MapX, &MapS, 2, 4, 'O');
    Dilation(&MapX,  &MapP, 1, 8, 'O');
    Extract_A_and_notB_3DMAP(&MapX, 8, 4, 16);
    Ngrid = Extract_Specific_3DMAP(&MapX, 16);
    printf("#Ngrid %d\n",Ngrid);

    if (PAR.opocpdbfile[0] != '\0'){
      Output_CHAR3DMAP_PDB_format(PAR.opocpdbfile,'w',&MapX,1,"Ligand Contacting Volume: Another definition  ( X + P ) and not(X cls S)",&ComStrHead);
    }
    if (PAR.opocmapfile[0] != '\0'){
       Write_MapCCP4_File_CHAR3DMAP(PAR.opocmapfile,&MapX,'D');
    }
    if (PAR.GenSphePrb=='T'){
      /*
      Malloc_FLOAT2DMAP(&DisMapPro,Number_Of_ATOMs(&ProAtomHead));
      Cal_Distance_FLOAT2DMAP(&ProAtomHead,&DisMapPro);
      Make_Probe_Spheres_Three_Contact_NEIGHBOR_list(&ProbeAtomHead,&ProAtomHead,PAR.RprobeS,&DisMapPro);
      Make_Probe_Spheres_Three_Contact_NEIGHBOR_list(&ProbeAtomHead,&ProAtomHead,PAR.RprobeL,&DisMapPro);
      */
      if (PAR.osphe_pdbfile[0]!='\0'){
        Write_PDB_File(PAR.osphe_pdbfile,'w',&ProbeAtomHead, "PROBES: for LCV",&ComStrHead);
      }
    }
  }


  /***************************************************************************************/
  /** MODE 'LCV3' : Ligand Contacting Volume:Simple definition  ( X + P ) and not X ) **/
  /***************************************************************************************/

  if (strcmp(MODE,"LCV3")==0){
    Ngrid_probeP = Make_Sphere_Probe_Map(&MapP,PAR.RprobeL, MapP.grid_width);
    Dilation(&MapX,  &MapP, 1, 2, 'O');
    Extract_A_and_notB_3DMAP(&MapX, 2, 1, 4);
    Ngrid = Extract_Specific_3DMAP(&MapX, 4);
    printf("#Ngrid %d\n",Ngrid);
    if (PAR.opocpdbfile[0] != '\0'){
      Output_CHAR3DMAP_PDB_format(PAR.opocpdbfile,'w',&MapX,1,"Ligand Contacting Volume:Simple definition  ( X + P ) and not X )",&ComStrHead);
    }
    if (PAR.opocmapfile[0] != '\0'){
       Write_MapCCP4_File_CHAR3DMAP(PAR.opocmapfile,&MapX,'D');
    }
    if (PAR.GenSphePrb=='T'){
      /*
      Malloc_FLOAT2DMAP(&DisMapPro,Number_Of_ATOMs(&ProAtomHead));
      Cal_Distance_FLOAT2DMAP(&ProAtomHead,&DisMapPro);
      Make_Probe_Spheres_Three_Contact_NEIGHBOR_list(&ProbeAtomHead,&ProAtomHead,PAR.RprobeS,&DisMapPro);
      */
      if (PAR.osphe_pdbfile[0]!='\0'){
        Write_PDB_File(PAR.osphe_pdbfile,'w',&ProbeAtomHead, "PROBES: for LCV",&ComStrHead);
      }
    }
  }







 /*********************************************************************/
 /** MODE 'P': Pocket detection  (contact pocket)                    **/
 /**  (definition of Kawbata and Go (2006))                          **/
 /*    PocketKG = ((X closing P) and noX and (X + 2S))) opening S    **/
 /** MODE 'p': Pocket detection  (non-contact pocket)                **/
 /**  (definition of Masuya and Doi (1995))                          **/
 /*    PocketMD = ((X closing P) and noX)) opening S                 **/
 /*********************************************************************/

  if ((strcmp(MODE,"P")==0)||(strcmp(MODE,"p")==0)){

    if (strcmp(MODE,"p")==0){  /** Masuya-Doi pocket **/
      Dilation(&MapX,&MapP,1,2,'O');
      Erosion(&MapX,&MapP,2,4);
      Extract_A_and_notB_3DMAP(&MapX,4,1,8);
      Ngrid_pocket = Count_Specific_3DMAP(&MapX,8);
      printf("#Ngrid_pocket_before_openingS %d\n",Ngrid_pocket);
      Erosion(&MapX,&MapS,8,16);
      Dilation(&MapX,&MapS,16,64,'O');

      Reset_Specific_3DMAP(&MapX,2);
      Reset_Specific_3DMAP(&MapX,4); 
      Reset_Specific_3DMAP(&MapX,8); 
      Reset_Specific_3DMAP(&MapX,16); 
      Reset_Specific_3DMAP(&MapX,32); 
      Ngrid_pocket = Count_Specific_3DMAP(&MapX,64);
      printf("#Ngrid_pocket %d\n",Ngrid_pocket);
      sprintf(comment,"Pocket detected with Rsmall: %.2f A Rlarge: %.2f A. Volume: %d grids, %.2f AAA",
       PAR.RprobeS, PAR.RprobeL, Ngrid_pocket, Ngrid_pocket*MapX.grid_width*MapX.grid_width*MapX.grid_width);  
      Add_String_to_STRING_NODE(&ComStrHead,comment);  
   }

    if (strcmp(MODE,"P")==0){  /** Kawabata-Go pocket */
      Ngrid_probeS = Make_Sphere_Probe_Map(&MapS,PAR.RprobeS,MapS.grid_width);
      Ngrid_probeP = Make_Sphere_Probe_Map(&MapP,PAR.RprobeL,MapP.grid_width);
      Output_CHAR3DMAP_PDB_format("probeL.gdb",'w',&MapP,1,"Large probe sphere",&ComStrHead);
   
      printf("#Ngrid_probeS %4d probeL %5d\n",Ngrid_probeS,Ngrid_probeP);
 
      Dilation(&MapX,&MapP,1,2,'O');
      Erosion(&MapX,&MapP,2,4);
   
      Extract_A_and_notB_3DMAP(&MapX,4,1,8);
      /* Extract_Specific_3DMAP(&MapX,8); */

      Erosion(&MapX,&MapS,8,16);
      Dilation(&MapX,&MapS,16,32,'O');
  
      sprintf(comment,"Pocket detected with Rsmall: %.2f A Rlarge: %.2f A. Volume: %d grids, %.2f AAA",
         PAR.RprobeS, PAR.RprobeL, Ngrid_pocket, Ngrid_pocket*MapX.grid_width*MapX.grid_width*MapX.grid_width);  
      Add_String_to_STRING_NODE(&ComStrHead,comment);  

      if (PAR.oVdWpdbfile[0]!='\0'){ 
        Output_CHAR3DMAP_PDB_format(PAR.oVdWpdbfile,'w',&MapX, 1," 1:VdW 2:Dilation_by_P 4:Closing_by_P 8:noVdW_and_XclsP 16:Erosion_by_S 32:Opening_by_S",&ComStrHead); 
      }
   }

    printf("#PAR.opocmapfile '%s'\n",PAR.opocmapfile);
    printf("#PAR.ClusPocketType '%c'\n",PAR.ClusPocketType); 
    /** [ClusPocketType='T':clustering pocket] **/
    cluster_success = 0;
    if (PAR.ClusPocketType != 'F'){
      printf("#PAR.ClusPocketType %c\n",PAR.ClusPocketType); 
      ClusterMapHead.next = NULL; 
      ClusterMapHead.prev = NULL; 
      if (PAR.RecursiveQueue=='R'){
        Make_Clusters_for_Binary_CHAR3DMAP_Recursive(&MapX,32,64,2,&ClusterMapHead);
      }
      else{
        Make_Clusters_for_Binary_CHAR3DMAP_Queue(&MapX,32,64,2,&ClusterMapHead);
      }
      Merge_Sort_Double_Linked_List_CHAR3DMAP(&ClusterMapHead,'D');

      delete_small_Nforeground_CHAR3DMAP_from_the_list(&ClusterMapHead,Min_Pocket_GridNum);
      printf("#PAR.RankKeepCluster %d\n",PAR.RankKeepCluster);
      assign_CHAR3DMAP_from_the_list_of_cluster_CHAR3DMAPs(&MapX, &ClusterMapHead, 32, PAR.RankKeepCluster);

      if (PAR.opropdbfile[0]!='\0'){ 
        assign_cluster_num_of_CHAR3DMAPs_to_tFactor_of_Atoms(&ProAtomHead, &ClusterMapHead, 32, PAR.RankKeepCluster);
        Write_PDB_File(PAR.opropdbfile,'w',&ProAtomHead,"",&ComStrHead);
      }
      
      if (PAR.opocpdbfile[0] != '\0'){
        Output_Clusters_of_CHAR3DMAP_in_PDB_format(PAR.opocpdbfile,'w',&MapX,&ClusterMapHead,32, PAR.RankKeepCluster);
      }
      if (PAR.opocmapfile[0] != '\0'){
        Output_Clusters_of_CHAR3DMAP_in_CCP4_format(PAR.opocmapfile,&ClusterMapHead,64, PAR.RankKeepCluster);
      }
    }

    /** [ClusPocketType='F':not clustering pocket] **/
    if (PAR.ClusPocketType == 'F'){
      printf("#PAR.ClusPocketType %c\n",PAR.ClusPocketType); 

      Assign_Map_Value_to_tFactor_of_Atoms(&ProAtomHead,&MapX,'B',32,'I',-1.0); 
      sprintf(comment,"The tFactor of ATOM indicates a value of its neighboring grid.");
      Add_String_to_STRING_NODE(&ComStrHead,comment);  

      if (PAR.opropdbfile[0]!='\0'){
        Write_PDB_File(PAR.opropdbfile,'w',&ProAtomHead,PAR.COMMAND,&ComStrHead);
      }
 
       Extract_Specific_3DMAP(&MapX,32);
       if (PAR.opocpdbfile[0] != '\0'){
         Output_CHAR3DMAP_PDB_format(PAR.opocpdbfile,'w',&MapX,1,"Pocket Volume",&ComStrHead);  
       }
       if (PAR.opocmapfile[0] != '\0'){
         Write_MapCCP4_File_CHAR3DMAP(PAR.opocmapfile,&MapX,'D');
       }
    }

      /*** output the spherical probes **/ 
     if (PAR.GenSphePrb=='T'){
        /* Output_CHAR3DMAP_PDB_format("X.pdb",'w',&MapX,1,"",&ComStrHead);  */
        Label_Probe_Atoms_By_CHAR3DMAP(&ProbeAtomHead,&MapX, 32,'T','A',1.0,0.0); 
        Remove_Probe_Atoms_Smaller_Specified_tFactor(&ProbeAtomHead,0.5);  
        /* Remove_Probe_Atoms_Smaller_Specified_tFactor(&ProbeAtomHead,64.0);  */
        /*
        Label_Probe_Atoms_By_CHAR3DMAP(&ProbeAtomHead,&MapX,0,'C','M',1.0,0.0); 
        Sort_Probe_By_Pocket_Cluster_Number(&ProbeAtomHead); 
        */
        if (PAR.osphe_pdbfile[0]!='\0'){
         Write_PDB_File(PAR.osphe_pdbfile,'w',&ProbeAtomHead, "PROBES: Pocket for spherical probe atoms",&ComStrHead);
        }
        if (PAR.osphe_dockfile[0]!='\0'){
         Write_Spherical_Probes_in_UCSF_DOCK_format(PAR.osphe_dockfile,&ProbeAtomHead);
        }
        /*
        if (oallpdbfile[0]!='\0'){
         Write_PDB_File_with_Multiscale_MolVol_and_Pocket(oallpdbfile,'a',&ProbeAtomHead,'P',&MSprb,'R',
                                    "PROBES:Multiscale MolVol/Pocket for spherical probe atoms",&ComStrHead,'-',PAR.ClusPocketType);
        }
         */
      }
 }




 /********************************************************************/
 /** MODE 'CP': Cave Pocket detection                                */
 /* Pocket.KGlike  = (Outer[(X^c erosion P)^c] dilation P)^c and  X^c) opening S */
 /*                               OR                                 */ 
 /* Pocket.Manak  = (Outer[(X dilation P)^c] dilation P and  X)^c opening S */
 /*******************************************************/

  if ((strncmp(MODE,"CP",2)==0) ||(strncmp(MODE,"CPKG",2)==0)){

    Ngrid_pocket = 0;

    Ngrid_probeS = Make_Sphere_Probe_Map(&MapS,PAR.RprobeS,MapS.grid_width);

    Min_Pocket_GridNum =  (int)(PAR.Min_Pocket_ProbeS * Ngrid_probeS); 
    printf("PAR.Min_Pocket_ProbeS %f Min_Pocket_GridNum %d\n",PAR.Min_Pocket_ProbeS,Min_Pocket_GridNum);
    if (PAR.oprbSpdbfile[0] != '\0'){ 
      Output_CHAR3DMAP_PDB_format(PAR.oprbSpdbfile,'w',&MapS,1,"Small probe sphere",&ComStrHead);
    }
 
    Ngrid_probeP = Make_Sphere_Probe_Map(&MapP,PAR.RprobeL,MapP.grid_width);
    
    if (PAR.oprbLpdbfile[0] != '\0'){ 
     Output_CHAR3DMAP_PDB_format(PAR.oprbLpdbfile,'w',&MapP,1,"Large probe sphere",&ComStrHead);
    }

    printf("#Ngrid_probeS %4d probeL %5d\n",Ngrid_probeS,Ngrid_probeP);


 /* Pocket.KGlike  = (Out[ (X closing P)^c - P)^c and  X^c) opn S */
   if (strcmp(MODE,"CPKG")==0){
     Dilation(&MapX,&MapP,1,2,'O');
     Erosion(&MapX,&MapP,2,4);

     printf("#Ngrid_ClosingP %d\n",Count_Specific_3DMAP(&MapX,4));

     Inverse_Specific_3DMAP(&MapX,4);
     Reset_Specific_3DMAP(&MapX,2);

     Bounded_Erosion(&MapX,&MapP,4,2,'O');
     printf("#Ngrid_ClosingP_comp_erosionP %d\n",Count_Specific_3DMAP(&MapX,2));
     Output_CHAR3DMAP_with_tar_bitmask_PDB_format("XclsP_c_erP.pdb",&MapX,2);
     if (PAR.RecursiveQueue == 'R'){
       Extract_Outerspace_Region_Recursive(&MapX,2,8);
     }
     else{
       Extract_Outerspace_Region_Queue(&MapX,2,8);
     }
     printf("#Ngrid_ClosingP_comp_erosionP_outer %d\n",Count_Specific_3DMAP(&MapX,8));
     Output_CHAR3DMAP_with_tar_bitmask_PDB_format("XclsP_c_erP_out.pdb",&MapX,8);

     Extract_A_and_notB_3DMAP(&MapX,2,8,128);

     Output_CHAR3DMAP_with_tar_bitmask_PDB_format("diff.pdb",&MapX,128);

     Dilation(&MapX,&MapP,8,16,'O');
     Extract_notA_and_notB_3DMAP(&MapX,16,1,32);
     Ngrid_pocket = Count_Specific_3DMAP(&MapX,32);
     printf("#Ngrid_pocket_before_openingS %d\n",Ngrid_pocket);
     Erosion(&MapX,&MapS,32,64);
     Dilation(&MapX,&MapS,64,128,'O');
  }


 /* Pocket.Manak  = (Out[(X dilation P)^c] dilation P and  X)^c opening S */
   else {
    Dilation(&MapX,&MapP,1,2,'O');
    Inverse_Specific_3DMAP(&MapX,2);
    if (PAR.RecursiveQueue == 'R'){
     Extract_Outerspace_Region_Recursive(&MapX,2,8);
    }
    else{
      Extract_Outerspace_Region_Queue(&MapX,2,8); 
    }

    Dilation(&MapX,&MapP,8,16,'O');
    Extract_A_or_B_3DMAP(&MapX,1,16,32);
    Inverse_Specific_3DMAP(&MapX,32);

    Ngrid_pocket = Count_Specific_3DMAP(&MapX,32);
    printf("#Ngrid_pocket_before_openingS %d\n",Ngrid_pocket);

    Erosion(&MapX,&MapS,32,64);
    Dilation(&MapX,&MapS,64,128,'O');
   }

   
    if (oMoVpdbfile[0]!= '\0'){
     Output_CHAR3DMAP_PDB_format(oMoVpdbfile,'w',&MapX,8,"Molecular Volume",&ComStrHead); 
    }

    Reset_Specific_3DMAP(&MapX,2);
    Reset_Specific_3DMAP(&MapX,4); 
    Reset_Specific_3DMAP(&MapX,8); 
    Reset_Specific_3DMAP(&MapX,16); 
    Reset_Specific_3DMAP(&MapX,32); 
    Reset_Specific_3DMAP(&MapX,64); 
    Ngrid_pocket = Count_Specific_3DMAP(&MapX,128);
    printf("#Ngrid_pocket %d\n",Ngrid_pocket);
    sprintf(comment,"Pocket detected with Rsmall: %.2f A Rlarge: %.2f A. Volume: %d grids, %.2f AAA",
     PAR.RprobeS, PAR.RprobeL, Ngrid_pocket, Ngrid_pocket*MapX.grid_width*MapX.grid_width*MapX.grid_width);  
    Add_String_to_STRING_NODE(&ComStrHead,comment);  


    /** clustering pocket **/
    cluster_success = 0;
    if (PAR.ClusPocketType != 'F'){
      ClusterMapHead.next = NULL; 
      ClusterMapHead.prev = NULL; 
      if (PAR.RecursiveQueue=='R'){
        Make_Clusters_for_Binary_CHAR3DMAP_Recursive(&MapX,128,64,32,&ClusterMapHead);
      }
      else{
        Make_Clusters_for_Binary_CHAR3DMAP_Queue(&MapX,128,64,32,&ClusterMapHead);
      }
      Merge_Sort_Double_Linked_List_CHAR3DMAP(&ClusterMapHead,'D');
      printf("#PAR.opocpdbfile '%s'\n",PAR.opocpdbfile);
      
      if (PAR.opropdbfile[0]!='\0'){ 
        assign_cluster_num_of_CHAR3DMAPs_to_tFactor_of_Atoms(&ProAtomHead, &ClusterMapHead, 64, PAR.RankKeepCluster);
        Write_PDB_File(PAR.opropdbfile,'w',&ProAtomHead,"",&ComStrHead);
      }
      
      if (PAR.opocpdbfile[0] != '\0'){
        Output_Clusters_of_CHAR3DMAP_in_PDB_format(PAR.opocpdbfile,'w',&MapX,&ClusterMapHead,128);
      } 
      if (PAR.opocmapfile[0] != '\0'){
        Output_Clusters_of_CHAR3DMAP_in_CCP4_format(PAR.opocmapfile,&ClusterMapHead,128);
      }
      cluster_success = 1;
    }

    /** not clustering pocket **/
    if ((PAR.ClusPocketType == 'F')||(cluster_success==0)){
 
     Assign_Map_Value_to_tFactor_of_Atoms(&ProAtomHead,&MapX,'B',128,'I',-1.0); 
     sprintf(comment,"The tFactor of ATOM indicates a value of its neighboring grid.");
     Add_String_to_STRING_NODE(&ComStrHead,comment);  

     if (PAR.opropdbfile[0]!='\0'){
        Write_PDB_File(PAR.opropdbfile,'w',&ProAtomHead,PAR.COMMAND,&ComStrHead);
     }
 
     Extract_Specific_3DMAP(&MapX,128);
     if (PAR.opocpdbfile[0] != '\0'){
       Output_CHAR3DMAP_PDB_format(PAR.opocpdbfile,'w',&MapX,1,"Pocket Volume",&ComStrHead);  
     }
     if (PAR.opocmapfile[0] != '\0'){
       Write_MapCCP4_File_CHAR3DMAP(PAR.opocmapfile,&MapX,'D');
     }
    }

      /*** output the spherical probes **/ 
     if (PAR.GenSphePrb=='T'){
       Label_Probe_Atoms_By_CHAR3DMAP(&ProbeAtomHead,&MapX,0,'T','A',1.0,0.0); 
       Remove_Probe_Atoms_Smaller_Specified_tFactor(&ProbeAtomHead,0.5); 
       Label_Probe_Atoms_By_CHAR3DMAP(&ProbeAtomHead,&MapX,0,'C','M',1.0,0.0); 
       Sort_Probe_By_Pocket_Cluster_Number(&ProbeAtomHead); 
       if (PAR.osphe_pdbfile[0]!='\0'){
        Write_PDB_File(PAR.osphe_pdbfile,'w',&ProbeAtomHead, "PROBES: Pocket for spherical probe atoms",&ComStrHead);
       }
       if (PAR.osphe_dockfile[0]!='\0')
        Write_Spherical_Probes_in_UCSF_DOCK_format(PAR.osphe_dockfile,&ProbeAtomHead);
     /*
       if (oallpdbfile[0]!='\0')
        Write_PDB_File_with_Multiscale_MolVol_and_Pocket(oallpdbfile,'a',&ProbeAtomHead,'P',&MSprb,'R',
                                   "PROBES:Multiscale MolVol/Pocket for spherical probe atoms",&ComStrHead,'-',PAR.ClusPocketType);
       */
      }
 }



 /*****************************************************/
 /** MODE 'CorP': Cavity-or-Pocket                   **/ 
 /**  (((X closing P) and X^c) or X.cavity ) opening S **/    
 /**= (((X closing P) and X^c) or (fi[X^c-P]+P))   opening S **/    
 /**= (((X closing P) and X^c) or (fi[(X+P)^c]+P)) opening S **/    
 /*****************************************************/

 if (strcmp(MODE,"CorP")==0){
    Ngrid_probeS = Make_Sphere_Probe_Map(&MapS,PAR.RprobeS,MapS.grid_width);
    Ngrid_probeP = Make_Sphere_Probe_Map(&MapP,PAR.RprobeL,MapS.grid_width);
    /* Output_CHAR3DMAP_PDB_format("probe.gdb",'w',&MapP,1,"Probe Sphere",&ComStrHead); */
   
    /* 2: X+P */
    Dilation(&MapX,&MapP,1,2,'O');
    /* 2: (X+P)^c */
    Inverse_Specific_3DMAP(&MapX,2);
    /* 4: fo[(X+P)^c] */
    Extract_Outerspace_Region_Queue(&MapX,2,4);
    /* 8: fi[(X+P)^c] */
    Extract_A_and_notB_3DMAP(&MapX,2,4,8);
    /* 16: fi[(X+P)^c]+P */
    Dilation(&MapX,&MapP,8,16);
    Output_CHAR3DMAP_PDB_format("cavity.pdb",'w',&MapX,16,"",&ComStrHead); 

    /* 2: X+P */
    Inverse_Specific_3DMAP(&MapX,2);
    /* 32: (X+P)-P  = X clsng P */
    Erosion(&MapX,&MapP,2,32,'O');

    /* 64: (((X clsing P) and X^c) ) **/    
    Extract_A_and_notB_3DMAP(&MapX,32,1,64);
    /* Output_CHAR3DMAP_PDB_format("XclsngP_notX.pdb",'w',&MapX,64,"",&ComStrHead);  */
 
    /* 128: (((X clsing P) and X^c) or (fi[(X+P)^c]+P)) **/    
    Extract_A_or_B_3DMAP(&MapX,16,64,128);
    Output_CHAR3DMAP_PDB_format("CorP.pdb",'w',&MapX,128,"",&ComStrHead); 
    /* 64: (((X closing P) and X^c) or (fi[(X+P)^c]+P)) opening S **/    
    Reset_Specific_3DMAP(&MapX,2);
    Reset_Specific_3DMAP(&MapX,4);
    Erosion(&MapX,&MapS,128,2,'O');
    Dilation(&MapX,&MapS,2,4,'O');

    Ngrid_pocket = Extract_Specific_3DMAP(&MapX,4);

    sprintf(comment,"Cavity detected with Radius: %.2f A. Volume: %d grids, %.2f AAA",
     PAR.RprobeS,Ngrid_pocket,Ngrid_pocket*MapX.grid_width*MapX.grid_width*MapX.grid_width);  

    Add_String_to_STRING_NODE(&ComStrHead,comment);

    if (PAR.opocpdbfile[0] != '\0'){
      Output_CHAR3DMAP_PDB_format(PAR.opocpdbfile,'w',&MapX,4,"cavity volume",&ComStrHead); 
    }

    if (PAR.opocmapfile[0] != '\0'){
      Write_MapCCP4_File_CHAR3DMAP(PAR.opocmapfile,&MapX,'D');
    }


  }








 /**********************************************************/
 /** MODE 'e': Eroded-Pocket detection                    **/
 /*  StandardPocket = ((X closing P) and noX)) opening S  **/
 /*                 = (((X closing P) and noX)) - S) + S) **/
 /*  ErodedPocket   = (((X closing P) and noX)) - S)      **/
 /*                 = StandardPocket - S                  **/
 /**********************************************************/

   if (strcmp(MODE,"e")==0){

    Ngrid_pocket = 0;

    Ngrid_probeS = Make_Sphere_Probe_Map(&MapS,PAR.RprobeS,MapS.grid_width);

    Min_Pocket_GridNum =  (int)(PAR.Min_Pocket_ProbeS * Ngrid_probeS); 
    printf("PAR.Min_Pocket_ProbeS %f Min_Pocket_GridNum %d\n",PAR.Min_Pocket_ProbeS,Min_Pocket_GridNum);
    
    if (PAR.oprbSpdbfile[0] != '\0'){
      Output_CHAR3DMAP_PDB_format(PAR.oprbSpdbfile,'w',&MapS,1,"Small probe sphere",&ComStrHead);
    }

    Ngrid_probeP = Make_Sphere_Probe_Map(&MapP,PAR.RprobeL,MapP.grid_width);
    
    if (PAR.oprbLpdbfile[0] != '\0') 
     Output_CHAR3DMAP_PDB_format(PAR.oprbLpdbfile,'w',&MapP,1,"Large probe sphere",&ComStrHead);
   
    printf("#Ngrid_probeS %4d probeL %5d\n",Ngrid_probeS,Ngrid_probeP);

    Dilation(&MapX,&MapP,1,2,'O');
    Erosion(&MapX,&MapP,2,4);
/*
      if (oMoVpdbfile[0]!= '\0'){
       Output_CHAR3DMAP_PDB_format(oMoVpdbfile,'w',&MapX,4,"Molecular Volume",&ComStrHead); 
      }
*/

    Extract_A_and_notB_3DMAP(&MapX,4,1,8);
  
    /*
    Erosion(&MapX,&MapS,8,16);
    Dilation(&MapX,&MapS,16,64,'O');
    */

    Erosion(&MapX,&MapS,8,64);

    if (oMoVpdbfile[0]!= '\0'){
     Output_CHAR3DMAP_PDB_format(oMoVpdbfile,'w',&MapX,4,"Molecular Volume",&ComStrHead); 
    }

     Reset_Specific_3DMAP(&MapX,2);
     Reset_Specific_3DMAP(&MapX,4); 
     Reset_Specific_3DMAP(&MapX,8); 
     Reset_Specific_3DMAP(&MapX,16); 
     Reset_Specific_3DMAP(&MapX,32); 
     Ngrid_pocket = Count_Specific_3DMAP(&MapX,64);
     sprintf(comment,"Pocket detected with Rsmall: %.2f A Rlarge: %.2f A. Volume: %d grids, %.2f AAA",
     PAR.RprobeS, PAR.RprobeL, Ngrid_pocket, Ngrid_pocket*MapX.grid_width*MapX.grid_width*MapX.grid_width);  
     Add_String_to_STRING_NODE(&ComStrHead,comment);  


    /** clustering pocket **/
    cluster_success = 0;
    if (PAR.ClusPocketType != 'F'){
      cluster_success = Label_Connected_Bit_Clusters(&MapX,64,Min_Pocket_GridNum,&Ncluster,Nbit_cluster);
      Assign_Map_Value_to_tFactor_of_Atoms(&ProAtomHead,&MapX,'C',0,'I',-1.0);
      sprintf(comment,"The tFactor of ATOM indicates Cluster numbers of its neighboring grid.");
      Add_String_to_STRING_NODE(&ComStrHead,comment);  
 
      if (PAR.opropdbfile[0]!='\0'){ Write_PDB_File(PAR.opropdbfile,'w',&ProAtomHead,"",&ComStrHead);}
      
      if (PAR.opocpdbfile[0] != '\0'){
        Output_CHAR3DMAP_PDB_format_Grouped_By_Char_Value(PAR.opocpdbfile,'w',&MapX,Ncluster,Nbit_cluster,
                 "Clustered Pockets",&ComStrHead);
      }

     /*
      if (oallpdbfile[0] != '\0'){
        Output_CHAR3DMAP_PDB_format_Grouped_By_Char_Value(oallpdbfile,'w',&MapX,Ncluster,Nbit_cluster,
                 "Clustered Pockets",&ComStrHead);
      }
      */
    }

    /** not clustering pocket **/
    if ((PAR.ClusPocketType == 'F')||(cluster_success==0)){
 
     Assign_Map_Value_to_tFactor_of_Atoms(&ProAtomHead,&MapX,'B',64,'I',-1.0); 
     sprintf(comment,"The tFactor of ATOM indicates a value of its neighboring grid.");
     Add_String_to_STRING_NODE(&ComStrHead,comment);  

     if (PAR.opropdbfile[0]!='\0'){
        Write_PDB_File(PAR.opropdbfile,'w',&ProAtomHead,PAR.COMMAND,&ComStrHead);
     }
 
     Extract_Specific_3DMAP(&MapX,64);
     Output_CHAR3DMAP_PDB_format(PAR.opocpdbfile,'w',&MapX,1,"Pocket Volume",&ComStrHead);  
    }
 }




 /************************************/
 /** MODE 'm': real masuya and doi  **/
 /************************************/
  
  if (strcmp(MODE,"m")==0){

    Ngrid_probeS = Make_Sphere_Probe_Map(&MapS,PAR.RprobeS,MapS.grid_width);

    Min_Pocket_GridNum =  (int)(PAR.Min_Pocket_ProbeS * Ngrid_probeS); 
    printf("PAR.Min_Pocket_ProbeS %f Min_Pocket_GridNum %d\n",PAR.Min_Pocket_ProbeS,Min_Pocket_GridNum);

    Output_CHAR3DMAP_PDB_format("probeS.gdb",'w',&MapS,1,"Small probe sphere",&ComStrHead);
     
    Ngrid_probeP = Make_Sphere_Probe_Map(&MapP,PAR.RprobeL,MapP.grid_width);
    Output_CHAR3DMAP_PDB_format("probeL.gdb",'w',&MapP,1,"Large probe sphere",&ComStrHead);
   
    printf("#Ngrid_probeS %4d probeL %5d\n",Ngrid_probeS,Ngrid_probeP);

    Dilation(&MapX,&MapS,1,2,'O');
    Erosion(&MapX,&MapS,2,4,'O');
    
    Dilation(&MapX,&MapP,1,8,'O');
    Erosion(&MapX,&MapP,8,16,'O');

    Extract_A_and_notB_3DMAP(&MapX,16,4,32);

    Erosion(&MapX,&MapS,32,64,'O');
    Dilation(&MapX,&MapS,64,128,'O');
    if (PAR.opocpdbfile[0] != '\0'){
     Output_CHAR3DMAP_PDB_format(PAR.opocpdbfile,'w',&MapX,128,"real masuya and doi pocket",&ComStrHead); 
    }

  }



 /***********************************************************************/
 /** MODE 'CV': Cavity detection (center-conneced;) **********************/
 /** U_k{I_X(C_k[(X cls P)^c-P])} + P  =  U_k{I_X(C_k[(X^c - P)])} + P  */
 /***********************************************************************/

 if (strcmp(MODE,"CV")==0){
    if (PAR.opropdbfile[0]!='\0'){ Write_PDB_File(PAR.opropdbfile,'w',&ProAtomHead,"",&ComStrHead);}

    Ngrid_probeP = Make_Sphere_Probe_Map(&MapP,PAR.RprobeL,MapP.grid_width);
    /* Output_CHAR3DMAP_PDB_format("probe.gdb",'w',&MapP,1,"Probe Sphere",&ComStrHead); */
   
    Inverse_Specific_and_Set_3DMAP(&MapX,1,2);
    Bounded_Erosion(&MapX,&MapP,2,4,'O');

    if (PAR.RecursiveQueue == 'R'){
       Extract_Outerspace_Region_Recursive(&MapX,4,8);
    }
    else{
      Extract_Outerspace_Region_Queue(&MapX,4,8);
    }

    Extract_A_and_notB_3DMAP(&MapX,4,8,16);

    Dilation(&MapX,&MapP,16,32);

    Extract_Specific_3DMAP(&MapX,32);

    Ngrid_pocket = Extract_Specific_3DMAP(&MapX,32);

    sprintf(comment,"Cavity detected with Radius: %.2f A. Volume: %d grids, %.2f AAA",
     PAR.RprobeS,Ngrid_pocket,Ngrid_pocket*MapX.grid_width*MapX.grid_width*MapX.grid_width);  

    Add_String_to_STRING_NODE(&ComStrHead,comment);
    cluster_success = 0;

    if (PAR.ClusPocketType != 'F'){
      ClusterMapHead.next = NULL; 
      ClusterMapHead.prev = NULL; 
      if (PAR.RecursiveQueue=='R'){
        Make_Clusters_for_Binary_CHAR3DMAP_Recursive(&MapX,32,64,128,&ClusterMapHead);
      }
      else{
        Make_Clusters_for_Binary_CHAR3DMAP_Queue(&MapX,32,64,128,&ClusterMapHead);
      }
      Merge_Sort_Double_Linked_List_CHAR3DMAP(&ClusterMapHead,'D');
      if (PAR.opocpdbfile[0] != '\0'){
        Output_Clusters_of_CHAR3DMAP_in_PDB_format(PAR.opocpdbfile,'w',&MapX,&ClusterMapHead,32);
      } 
      if (PAR.opocmapfile[0] != '\0'){
        Output_Clusters_of_CHAR3DMAP_in_CCP4_format(PAR.opocmapfile,&ClusterMapHead,32);
      }
   }
   else{
     if (PAR.opocpdbfile[0] != '\0'){
       Output_CHAR3DMAP_PDB_format(PAR.opocpdbfile,'w',&MapX,32,"cavity volume",&ComStrHead); 
     }

     if (PAR.opocmapfile[0] != '\0'){
       Write_MapCCP4_File_CHAR3DMAP(PAR.opocmapfile,&MapX,'D');
     }
   }
  }


 /***************************************************************************************************/
 /** MODE 'CVcmv': Cavity (probe-conneced; complement of Molecular Volume without touching outside ) **/
 /** U_k{I_X(C_k[(X cls P)^c])} = U_k{I_X(C_k[(X^c opn P)])}                                         */
 /***************************************************************************************************/
 if (strcmp(MODE,"CVcmv")==0){
    Ngrid_probeP = Make_Sphere_Probe_Map(&MapP,PAR.RprobeL,MapP.grid_width);
    if (PAR.oprbLpdbfile[0] != '\0'){
     Output_CHAR3DMAP_PDB_format(PAR.oprbLpdbfile,'w',&MapP,1,"Large probe sphere",&ComStrHead);
    }
    /*
    Ngrid_probe = Make_Sphere_Probe_Map(&MapP,PAR.RprobeL,MapP.grid_width);
    */   
 /* Output_CHAR3DMAP_PDB_format("probe.gdb",'w',&MapP,1,"Probe Sphere",&ComStrHead); */
   
    /* X closing P --> '8' */  
    Dilation(&MapX,&MapP,1,4,'O');
    Erosion(&MapX,&MapP,4,8);
    Extract_Specific_3DMAP(&MapX,8);

    if (oMoVpdbfile[0]!='\0'){
     Output_CHAR3DMAP_PDB_format(oMoVpdbfile,'w',&MapX,1,"Molecular Volume",&ComStrHead);
    }
    if (oMoVmapfile[0]!='\0'){
      Write_MapCCP4_File_CHAR3DMAP(oMoVmapfile,&MapX,'D');
    }

    /* Cavity for target '8' -->  blank:16, cavity:32 */  
    Extract_Inner_Region(&MapX,8,16,32);
    Ngrid_pocket = Extract_Specific_3DMAP(&MapX,32);

    sprintf(comment,"Cavity detected with Radius: %.2f A. Volume: %d grids, %.2f AAA",
     PAR.RprobeL,Ngrid_pocket,Ngrid_pocket*MapX.grid_width*MapX.grid_width*MapX.grid_width);  

    Add_String_to_STRING_NODE(&ComStrHead,comment);
   
    if (PAR.ClusPocketType != 'F'){
      ClusterMapHead.next = NULL; 
      ClusterMapHead.prev = NULL; 
      if (PAR.RecursiveQueue=='R'){
        Make_Clusters_for_Binary_CHAR3DMAP_Recursive(&MapX,32,64,128,&ClusterMapHead);
      }
      else{
        Make_Clusters_for_Binary_CHAR3DMAP_Queue(&MapX,32,64,128,&ClusterMapHead);
      }
      Merge_Sort_Double_Linked_List_CHAR3DMAP(&ClusterMapHead,'D');
      if (PAR.opocpdbfile[0] != '\0'){
        Output_Clusters_of_CHAR3DMAP_in_PDB_format(PAR.opocpdbfile,'w',&MapX,&ClusterMapHead,32);
      }
    }
    else{
      if (PAR.opocpdbfile[0] != '\0'){
        Output_CHAR3DMAP_PDB_format(PAR.opocpdbfile,'w',&MapX,32,"cavity volume",&ComStrHead); 
      }
      if (PAR.opocmapfile[0] != '\0'){
        Write_MapCCP4_File_CHAR3DMAP(PAR.opocmapfile,&MapX,'D');
      }
    }

   /*** [OPTION] output the spherical probes **/ 
   if (PAR.GenSphePrb=='T'){
      Label_Probe_Atoms_By_CHAR3DMAP(&ProbeAtomHead,&MapX,32,'T','A',1.0,0.0);
      Remove_Probe_Atoms_Smaller_Specified_tFactor(&ProbeAtomHead,0.5);
    
      if (PAR.osphe_pdbfile[0]!='\0'){
       Write_PDB_File(PAR.osphe_pdbfile,'w',&ProbeAtomHead,"CAVITY PROBES",&ComStrHead);
      }
   }

  }







 /**********************************/
 /** MODE 'M': Multi Scale Pocket **/
 /**********************************/
 
 if (strcmp(MODE,"M")==0){
   /** [M:0]  Multiscale Probe MSprb and MapY are already prepared.    */

   /** [M:4] MultiScale Closing (Dilation and Erosion)   */
   Dilation_MultiScaleShell(&MapX,&MapY, &MSprb);
   Erosion_MultiScaleShell(&MapY, &MapX, &MSprb);
  /* >> Final states  <<
     MapX : multiscale closing (molecular volume) 
     MapY:  multiscale dilation */ 
   
   /** [M:5] Opening by Small Probe for the "POCKET" detection  */
    Ngrid_probeS = Make_Sphere_Probe_Map(&MapS,PAR.RprobeS,MapP.grid_width);
    sprintf(comment,"RSMALL:%6.3f",PAR.RprobeS);
    Add_String_to_STRING_NODE(&ComStrHead,comment); 
    Opening_MultiScaleShell(&MapX,&MapY,&MapS);
  
   /* >> Final states  <<
     MapX : multiscale closing (molecular volume) 
     MapY:  multiscale pocket 
   */ 
 
   if (oMoVpdbfile[0]!='\0'){
     Output_CHAR3DMAP_PDB_format_with_MULSC_info(oMoVpdbfile,'w',&MapX,1,255,
                      "Multi-scale Molecular Volume",&MSprb,&ComStrHead);
   }
 

   printf("#PAR.ClusPocketType '%c'\n",PAR.ClusPocketType);
   /** [M:6] Clustering Multiscale pocket and filtering **/
    if (PAR.ClusPocketType!='F'){ 
      for (k=0;k<3;++k){MapZ.N[k] = MapX.N[k]; MapZ.OrigPos[k] = MapX.OrigPos[k]; }
      MapZ.grid_width = MapX.grid_width; 
      Malloc_CHAR3DMAP(&MapZ, MapZ.N[0], MapZ.N[1], MapZ.N[2]);
  
      Cluster_MultiScale_Pocket_Single_Linkage(&MapY,&MapZ,&Gclus,threCluster_char_max,'X',&MSprb,'I');
      if (PAR.GenSphePrb=='T'){ 
        Label_Multiscale_Pocket_Cluster_to_ATOMs_by_Shell_or_Inside_average(&ProbeAtomHead,&MapY,&MapZ,&MSprb, Wshell, 'S');
        Sort_Probe_By_Pocket_Cluster_Number(&ProbeAtomHead); 
      }
     if (PAR.RankKeepCluster>0){
       Set_Map_to_Zero_for_Low_Ranked_Grid_Cluster(&MapY, &MapZ, &Gclus,PAR.RankKeepCluster);
     }
     if (Min_Pocket_GridNum>0){
       Set_Map_to_Zero_for_Grid_Cluster_less_than_given_size(&MapY, &MapZ, &Gclus, Min_Pocket_GridNum);
     }
   }

   /** [M:7]  Labeling Protein Atoms by Multiscale MolVol and pocket  */
   
    Label_Multiscale_MolVol_or_Pocket_to_ATOMs_by_Shell_or_Inside_average(&ProAtomHead,&MapX,&MSprb,Wshell,'M','S');
    Label_Multiscale_MolVol_or_Pocket_to_ATOMs_by_Shell_or_Inside_average(&ProAtomHead,&MapY,&MSprb,Wshell,'P','S');
    Label_Multiscale_MolVol_or_Pocket_to_RESIDUEs_by_Shell_or_Inside_average(&ProResHead,&MapX,&MSprb,Wshell,'M','S');
    Label_Multiscale_MolVol_or_Pocket_to_RESIDUEs_by_Shell_or_Inside_average(&ProResHead,&MapY,&MSprb,Wshell,'P','S');
    if (PAR.ClusPocketType!='F'){
      Label_Multiscale_Pocket_Cluster_to_ATOMs_by_Shell_or_Inside_average(&ProAtomHead,&MapY,&MapZ,&MSprb,Wshell,'S');
      Label_Multiscale_Pocket_Cluster_to_RESIDUEs_by_Shell_or_Inside_average(&ProResHead,&MapY,&MapZ,&MSprb, Wshell, 'S');
    } 

   /** [M:8]  Labeling "Ligand" atoms by Multiscale MolVol and pocket  */
 
   if ((PAR.iligpdbfile[0]!='\0') || (PAR.iligciffile[0]!='\0')){
     printf("#** [M:8] Labeling 'Ligand' atoms by Multiscale MolVol and pocket\n"); 
     if (PAR.iligpdbfile[0]!='\0'){
       Read_PDB_File(PAR.iligpdbfile,&LigAtomHead,pdbidLig, 'H', PAR.lig_ChainIDStr, PAR.lig_ReadAtmHetType,'F','F',PAR.MODELtype);
       sprintf(comment,"INPUT_LIGAND_PDB_FILE:%s",PAR.iligpdbfile); Add_String_to_STRING_NODE(&ComStrHead,comment); 
     }
     else if (PAR.iligciffile[0]!='\0'){
       Read_mmCIF_File(PAR.iligciffile,&LigAtomHead,'A', PAR.lig_ReadAtmHetType, PAR.lig_ChainIDStr,PAR.lig_asym_id_Str, PAR.lig_assembly_id, PAR.lig_comp_id_Str, PAR.MaxAtomForAll);
       sprintf(comment,"INPUT_LIGAND_mmCIF_FILE:%s",PAR.iligciffile); Add_String_to_STRING_NODE(&ComStrHead,comment); 
     }
     NatomLig  = Number_Of_ATOMs(&LigAtomHead); 
     printf("#NatomLig %d\n",NatomLig);
     printf("#PAR.lig_vdwRadiusType %c\n",PAR.lig_vdwRadiusType); 
     Assign_Radius_to_ATOMs(&LigAtomHead,PAR.lig_vdwRadiusType,PAR.ligRunified);

     sprintf(comment,"NATOM_OF_LIGAND:%d",NatomLig); Add_String_to_STRING_NODE(&ComStrHead,comment); 
     if ((PAR.lig_asym_id_Str[0] != '\0') && (PAR.lig_asym_id_Str[0] != '-')){
       sprintf(comment,"lig_asym_id_Str:%s",PAR.lig_asym_id_Str); Add_String_to_STRING_NODE(&ComStrHead,comment); 
     }
     if ((PAR.lig_comp_id_Str[0] != '\0') && (PAR.lig_comp_id_Str[0] != '-')){
       sprintf(comment,"lig_comp_id_Str:%s",PAR.lig_comp_id_Str); Add_String_to_STRING_NODE(&ComStrHead,comment); 
     }

     Cal_Number_of_Contacting_Atoms_with_Ligand(&ProAtomHead,&LigAtomHead);

    if (PAR.oligpdbfile_inp[0]!='\0'){ 
       Write_PDB_File(PAR.oligpdbfile_inp,'w',&LigAtomHead,"",&ComStrHead);
    }

    /* Set_Bit_3DMAP_Inside_Atoms(&MapX,&LigAtomHead,128,1.0); */ 
    /* MapX : multiscale closing (molecular volume);   MapY:  multiscale pocket */ 
    Label_Multiscale_MolVol_or_Pocket_to_ATOMs_by_Shell_or_Inside_average(&LigAtomHead,&MapX,&MSprb,Wshell,'M', 'I','-');
    Label_Multiscale_MolVol_or_Pocket_to_ATOMs_by_Shell_or_Inside_average(&LigAtomHead,&MapY,&MSprb,Wshell,'P', 'I','-');
    if (PAR.ClusPocketType !='F'){
       Label_Multiscale_Pocket_Cluster_to_ATOMs_by_Shell_or_Inside_average(&LigAtomHead,&MapY,&MapZ,&MSprb,Wshell, 'I');
    }
    if (PAR.oligpdbfile[0] != '\0'){ 
      Write_PDB_File_with_Multiscale_MolVol_and_Pocket(PAR.oligpdbfile,'w',&LigAtomHead,'H',&MSprb, PAR.lig_OccupType,PAR.lig_tFactorType,
                                  "LIGAND:Multiscale MolVol/Pocket for ligand atoms",&ComStrHead,'-',PAR.ClusPocketType);
    }
 }

  /*** [M:5B (optional) ] Generate Sphereical Probe in Pocket Regions***/
  if (PAR.GenSphePrb=='T'){
    Label_Probe_Atoms_By_CHAR3DMAP(&ProbeAtomHead,&MapX,0,'T','A',1.0,0.0); 
    Remove_Probe_Atoms_Smaller_Specified_tFactor(&ProbeAtomHead,0.5); 
    /*
    if (PAR.Dclus_SpheProbe>0.0) {
      Make_Single_Linkage_Cluster_Of_Atoms(&ProbeAtomHead,&ProbeClusHead,PAR.Dclus_SpheProbe);
      Extract_Rep_Atoms_in_Cluster_Center(&ProbeAtomHead,&ProbeClusHead);
    }
    */
    if (PAR.ClusPocketType!='F'){ 
      Label_Probe_Atoms_By_CHAR3DMAP(&ProbeAtomHead,&MapZ,0,'C','M',1.0,0.0); 
      Sort_Probe_By_Pocket_Cluster_Number(&ProbeAtomHead); 
    }
    Label_Multiscale_MolVol_or_Pocket_to_ATOMs_by_Shell_or_Inside_average(&ProbeAtomHead,&MapX,&MSprb,Wshell,'M', 'I','-');
    Label_Multiscale_MolVol_or_Pocket_to_ATOMs_by_Shell_or_Inside_average(&ProbeAtomHead,&MapY,&MSprb,Wshell,'P', 'I','-');
    if (PAR.ClusPocketType !='F'){
       Label_Multiscale_Pocket_Cluster_to_ATOMs_by_Shell_or_Inside_average(&ProbeAtomHead,&MapY,&MapZ,&MSprb,Wshell, 'I');
    }
    if (PAR.osphe_pdbfile[0]!='\0'){
      Write_PDB_File_with_Multiscale_MolVol_and_Pocket(PAR.osphe_pdbfile,'w',&ProbeAtomHead,'P',&MSprb, PAR.OccupType, PAR.tFactorType,
                                 "PROBES:Multiscale MolVol/Pocket for spherical probe atoms",&ComStrHead,'-',PAR.ClusPocketType);
    }

    if (PAR.osphe_dockfile[0]!='\0'){
     Write_Spherical_Probes_in_UCSF_DOCK_format(PAR.osphe_dockfile,&ProbeAtomHead);
    }
  }
   
   /** [M:9] Output result files  **/

   /***[M:9-1] output pocket in PDB **/ 
   if (PAR.opocpdbfile[0]!='\0'){
     Output_CHAR3DMAP_PDB_format_with_MULSC_info(PAR.opocpdbfile,'w',&MapY,1,254,
                      "Pockets by MultiScale Probe Sphere",&MSprb,&ComStrHead);
    }
   
   if (PAR.ClusPocketType!='F'){   
     if (PAR.opocpdbfile[0]!='\0')
       Output_CHAR3DMAP_PDB_format_By_Grid_Cluster(
         PAR.opocpdbfile,'w',&MapY,&Gclus,&MSprb,Min_Pocket_GridNum,PAR.RankKeepCluster,"Clustered_MultiScale_Pocket",&ComStrHead);
   }

   /***[M:9-2] output pocket in 3D density map **/ 
   if (PAR.opocmapfile[0]!='\0') {
      Write_MapCCP4_File_CHAR3DMAP(PAR.opocmapfile,&MapY, 'R', 0, MSprb.Nradius, MSprb.Rarray);
   }

   /***[M:9-3] output the protein **/ 
    if (PAR.opropdbfile[0]!='\0'){
       Write_PDB_File_with_Multiscale_MolVol_and_Pocket(PAR.opropdbfile,'w',&ProAtomHead,'A',&MSprb,PAR.OccupType,PAR.tFactorType,
                                  "RECEPTOR:Multiscale MolVol/Pocket for protein atoms",&ComStrHead,'-',PAR.ClusPocketType);
    }

   /** [M:11] Output Residue Based file with pocket 1/Rinaccess values **/
    
    if (PAR.orestxtfile[0]!='\0'){
     Write_Residue_File_Assigned_Multiscale_MolVol_and_Pocket(PAR.orestxtfile,&ProResHead,&MSprb,PAR.ClusPocketType,
         "Pocket invRinacc value for residues",&ComStrHead); 
    }

    if (PAR.orespdbfile[0]!='\0'){
      Write_Residue_File_Assigned_Multiscale_MolVol_and_Pocket_in_PDB(PAR.orespdbfile,&ProResHead,&MSprb,PAR.ClusPocketType,
         "Pocket invRinacc value for residues",&ComStrHead); 
    }


 } 
 
 /************************/
 /** MODE 'CH': Chaneel **/
 /************************/
 if (strcmp(MODE,"CH")==0){



  

    cal_M_PCAvar_and_PCaxis_for_CHAR3DMAP(&MapX, 1, M, PCvar, PCaxis);
    printf("M %lf %lf %lf\n",M[0],M[1],M[2]);
    printf("0 PCvar %lf  PCaxis %lf %lf %lf\n",PCvar[0],PCaxis[0][0],PCaxis[0][1],PCaxis[0][2]);
    printf("1 PCvar %lf  PCaxis %lf %lf %lf\n",PCvar[1],PCaxis[1][0],PCaxis[1][1],PCaxis[1][2]);
    printf("2 PCvar %lf  PCaxis %lf %lf %lf\n",PCvar[2],PCaxis[2][0],PCaxis[2][1],PCaxis[2][2]);
    printf("#PAR.CHStaEnd '%s'\n",PAR.CHStaEnd);
    setup_start_end_points_for_CHAR3DMAP(&MapX, 1, M, PCaxis, PAR.CHStaEnd, start_voxpnt, end_voxpnt);

    printf("N %d %d %d\n",MapX.N[0], MapX.N[1], MapX.N[2]);
    printf("start %d %d %d end %d %d %d\n",
		    start_voxpnt[0], start_voxpnt[1], start_voxpnt[2],
		    end_voxpnt[0], end_voxpnt[1], end_voxpnt[2]);
    MapX.map[start_voxpnt[0]][start_voxpnt[1]][start_voxpnt[2]] 
	    = MapX.map[start_voxpnt[0]][start_voxpnt[1]][start_voxpnt[2]]|16;
    Output_CHAR3DMAP_PDB_format("sta.pdb",'w',&MapX, 16,"start point",&ComStrHead);
    MapX.map[end_voxpnt[0]][end_voxpnt[1]][end_voxpnt[2]] 
	    = MapX.map[end_voxpnt[0]][end_voxpnt[1]][end_voxpnt[2]]|32;
    Output_CHAR3DMAP_PDB_format("end.pdb",'w',&MapX, 32,"end point",&ComStrHead);


    Dilation(&MapX,&MapP,1,2,'O');
    Erosion(&MapX,&MapP,2,4);
    Inverse_Specific_3DMAP(&MapX, 4);
    Bounded_Erosion(&MapX,&MapP,4,8);

 /*
    if (PAR.opocpdbfile[0] != '\0'){
      Output_CHAR3DMAP_PDB_format(PAR.opocpdbfile,'w',&MapX, 8,"(X cls P)^c - P",&ComStrHead);
    }
 */
    if (PAR.CHAlgoType == 'B'){
      cal_shortest_path_in_3DMAP_by_BFS(&MapX,8,64,start_voxpnt, end_voxpnt);
    }
    if (PAR.CHAlgoType == 'D'){
      cal_shortest_path_in_3DMAP_by_Dijkstra(&MapX,8,64,start_voxpnt, end_voxpnt);
    }
    if (PAR.opocpdbfile[0] != '\0'){
      Output_CHAR3DMAP_PDB_format(PAR.opocpdbfile,'w',&MapX, 64,"shortest_path",&ComStrHead);
    }
   /*
    Output_CHAR3DMAP_PDB_format("faildis.pdb",'w',&MapX, 128,"setting dis pixel",&ComStrHead);
   */
 }

 /***************************************************/
 /** MODE 'G' or 'g': Comparison between two grids **/
 /***************************************************/

  if ((strcmp(MODE,"G")==0)||(strcmp(MODE,"g")==0)){

   if (igridfileA[0]!='\0'){ 
     Read_CHAR3DMAP_PDB_format(igridfileA,&MapX,chain_select_gridA,PAR.select_model_num_str);
    Output_CHAR3DMAP_PDB_format("outA.pdb",'w',&MapX,1,"igridfileA",&ComStrHead); 
   }
  
   if (igridfileB[0]!='\0'){ 
    Read_CHAR3DMAP_PDB_format(igridfileB,&MapY,'-',PAR.select_model_num_str); 
    Output_CHAR3DMAP_PDB_format("outB.pdb",'w',&MapY,1,"igridfileB",&ComStrHead); 
   }
 

   printf("#CorrCoeff %f\n",Corr_Coeff_of_Two_CHAR3DMAPs(&MapX,&MapY));
   if ((igridfileA[0]!='\0')&&(igridfileB[0]!='\0')){
    Output_Histogram_of_Two_CHAR3DMAPs("hist.out",&MapX,&MapY);
    Output_Two_CHAR3DMAPs_in_PDB_format("diffmap.pdb",&MapX,&MapY,1,255,"diffence map");

   }

 } 


 /***************************************************/
 /** MODE 'GcmpS' : Comparison of grid and spheres **/
 /***************************************************/

 if (strcmp(MODE,"GcmpS")==0){
   if (igridfile[0]!='\0'){ 
     Read_CHAR3DMAP_PDB_format(igridfile,&MapX,chain_select_grid,PAR.select_model_num_str);
     Output_CHAR3DMAP_PDB_format("pock_grid.pdb",'w',&MapX,1,"igridfile",&ComStrHead); 
   }
   else{
     printf("#ERROR(MODE 'GcmpS'): -igridpdb is required.\n");
     exit(1);
   }
   if (isphe_pdbfile[0]!='\0'){ 
     Read_PDB_File(isphe_pdbfile,&ConSpheAtomHead,pdbidPro,'-',"-",'B','F','F','M');
     assign_radius_by_Occup(&ConSpheAtomHead);
   }
   else{
     printf("#ERROR(MODE 'GcmpS'): -isphepdb is required.\n");
     exit(1);
   }
   Malloc_CHAR3DMAP(&MapY, MapX.N[0], MapX.N[1], MapX.N[2]);
   for (i=0;i<3;++i){
     MapY.N[i]       = MapX.N[i];
     MapY.OrigPos[i] = MapX.OrigPos[i];
   }
   MapY.grid_width = MapX.grid_width;
   Set_Bit_3DMAP_Inside_Atoms(&MapY,&ConSpheAtomHead,1,1.0);
   Output_CHAR3DMAP_PDB_format("sphe_grid.pdb",'w',&MapY,1,"igridfile",&ComStrHead); 
   Compare_Two_CHAR3DMAP(&MapX,1,255,&MapY,1,255, &NP,&NL,&NPL,&Rec,&Pre,&Fme,&Tani);
   voxel_volume = MapX.grid_width *MapX.grid_width *MapX.grid_width;
   printf("NP %d\n",NP);
   printf("VP %f\n",NP*voxel_volume);
   printf("NL %d\n",NL);
   printf("VL %f\n",NL*voxel_volume);
   printf("NPL %d\n",NPL);
   printf("VPL %f\n",NPL*voxel_volume);
   printf("RECALL %f\n",Rec);
   printf("PRECISION %f\n",Pre);
   printf("FMEASURE %f\n",Fme);
   printf("TANIMOTO %f\n",Tani);
 }



 /********************************************************/
 /** MODE 'GcmpL' : Comparison of grid and ligand atoms **/
 /********************************************************/

 if (strcmp(MODE,"GcmpL")==0){
   if (igridfile[0]!='\0'){ 
     Read_CHAR3DMAP_PDB_format(igridfile,&MapX,chain_select_grid,PAR.select_model_num_str);
     /* Output_CHAR3DMAP_PDB_format("pock_grid.pdb",'w',&MapX,1,"igridfile",&ComStrHead);  */
   }
   else{
     printf("#ERROR(MODE 'GcmpS'): -igridpdb is required.\n");
     exit(1);
   }

   if (PAR.iligpdbfile[0]!='\0'){ 
     Read_PDB_File(PAR.iligpdbfile,&LigAtomHead,pdbidLig,'H',"-",'B','F','T',PAR.MODELtype);
   }
   else if (PAR.iligciffile[0]!='\0'){ 
     Read_mmCIF_File(PAR.iligciffile,&LigAtomHead,'A','H',PAR.ChainIDStr[0], PAR.assembly_id, PAR.MaxAtomForAll);
   }
   else{
     printf("#ERROR(MODE 'GcmpL'): -isphepdb is required.\n");
     exit(1);
   }

   NatomPdb = Number_Of_ATOMs(&LigAtomHead); 
   printf("#PAR.lig_vdwRadiusType %c\n",PAR.lig_vdwRadiusType); 
   Assign_Radius_to_ATOMs(&LigAtomHead,PAR.lig_vdwRadiusType,PAR.ligRunified);
   MinMaxXYZ_Of_Atoms(&LigAtomHead,MinL,MaxL);
   margin_width = 1.87;  
   for (i=0;i<3;++i){
     MinP[i] = MapX.OrigPos[i];
     MaxP[i] = MapX.OrigPos[i] + MapX.grid_width * MapX.N[i];
     MinL[i] = MinL[i] - margin_width;
     MaxL[i] = MaxL[i] + margin_width;
   }
   printf("#MinP %f %f %f MaxP %f %f %f\n",MinP[0],MinP[1],MinP[2],MaxP[0],MaxP[1],MaxP[2]);
   printf("#MinL %f %f %f MaxL %f %f %f\n",MinL[0],MinL[1],MinL[2],MaxL[0],MaxL[1],MaxL[2]);

   Min_Vec(MinA,MinL,MinP);
   Max_Vec(MaxA,MaxL,MaxP);
   printf("#MinA %f %f %f MaxA %f %f %f\n",MinA[0],MinA[1],MinA[2],MaxA[0],MaxA[1],MaxA[2]);

   MapY.grid_width = MapX.grid_width;
 
   for (i=0;i<3;++i){
     MapY.OrigPos[i] = MapX.grid_width * (int)floor((MinA[i]-MinP[i])/MapX.grid_width) + MinP[i]; 
     printf("MapY %d OrigPos %f MinA %f MinP %f\n",i,MapY.OrigPos[i],MinA[i],MinP[i]);
     MapY.N[i] = (int)ceil((MaxA[i]-MapY.OrigPos[i])/MapX.grid_width); 
   }

   printf("#MapY.OrigPos %f %f %f N %d %d %d\n", MapY.OrigPos[0], MapY.OrigPos[1], MapY.OrigPos[2], MapY.N[0], MapY.N[1], MapY.N[2]);

   Malloc_CHAR3DMAP(&MapY, MapY.N[0], MapY.N[1], MapY.N[2]);
 
/* 
   Write_PDB_File("lig.pdb",'w',&LigAtomHead,"",&ComStrHead);
*/
/* 
   Output_CHAR3DMAP_PDB_format("lig_grid.pdb",'w',&MapY,1,"igridfile",&ComStrHead); 
 */
   MapY.grid_width = MapX.grid_width;

   Set_Bit_By_Another_Map_in_CHAR3DMAP(&MapY,&MapX,1,0);
   Set_Bit_3DMAP_Inside_Atoms(&MapY,&LigAtomHead,2,1.0);

   Compare_Two_Bit_in_CHAR3DMAP(&MapY,1,2, &NP,&NL,&NPL,&Rec,&Pre,&Fme,&Tani);

/*
   Output_CHAR3DMAP_with_tar_bitmask_PDB_format("pocgrid.pdb",&MapY,1);
   Output_CHAR3DMAP_with_tar_bitmask_PDB_format("liggrid.pdb",&MapY,2);
*/

/*
 Compare_Two_CHAR3DMAP(&MapX,1,255,&MapY,1,255, &NP,&NL,&NPL,&Rec,&Pre,&Fme,&Tani);
 */
   voxel_volume = MapX.grid_width *MapX.grid_width *MapX.grid_width;
   printf("NATOM_LIG %d\n",NatomPdb);
   printf("NP %d\n",NP);
   printf("VP %f\n",NP*voxel_volume);
   printf("NL %d\n",NL);
   printf("VL %f\n",NL*voxel_volume);
   printf("NPL %d\n",NPL);
   printf("VPL %f\n",NPL*voxel_volume);
   printf("RECALL %f\n",Rec);
   printf("PRECISION %f\n",Pre);
   printf("FMEASURE %f\n",Fme);
   printf("TANIMOTO %f\n",Tani);
 }



 /********************************************************/
 /** MODE 'GcmpG' : Comparison of grid and grid **/
 /********************************************************/
 if (strcmp(MODE,"GcmpG")==0){
   if (igridfileA[0]!='\0'){ 
     Read_CHAR3DMAP_PDB_format(igridfileA,&MapX,chain_select_grid,PAR.select_model_num_str);
     Output_CHAR3DMAP_PDB_format("gridA.pdb",'w',&MapX,1,"igridfileA",&ComStrHead); 
   }
   else{
     printf("#ERROR(MODE 'GcmpG'): -igridpdbA is required.\n");
     exit(1);
   }

   if (igridfileB[0]!='\0'){ 
     Read_CHAR3DMAP_PDB_format(igridfileB,&MapY,chain_select_grid,PAR.select_model_num_str);
     Output_CHAR3DMAP_PDB_format("gridB.pdb",'w',&MapY,1,"igridfileB",&ComStrHead); 
   }
   else{
     printf("#ERROR(MODE 'GcmpG'): -igridpdbB is required.\n");
     exit(1);
   }
   if ( MapX.grid_width != MapY.grid_width){
     printf("#ERROR:grid_widthA %f is different from grid_widthB %f\n",MapX.grid_width,MapY.grid_width);
     exit(1);
   }
   if ((MapX.OrigPos[0]!= MapY.OrigPos[0])||(MapX.OrigPos[1]!= MapY.OrigPos[1])||(MapX.OrigPos[2]!= MapY.OrigPos[2])){
     printf("#ERROR:OrigPosA %f %f %f is different from OrigPosB %f %f %f \n",
                MapX.OrigPos[0], MapX.OrigPos[1], MapX.OrigPos[2], MapY.OrigPos[0], MapY.OrigPos[1], MapY.OrigPos[2]);
     exit(1);
   }

   Compare_Two_CHAR3DMAP(&MapX,1,255,&MapY,1,255, &NP,&NL,&NPL,&Rec,&Pre,&Fme,&Tani);
   voxel_volume = MapX.grid_width *MapX.grid_width *MapX.grid_width;
   printf("NP %d\n",NP);
   printf("VP %f\n",NP*voxel_volume);
   printf("NL %d\n",NL);
   printf("VL %f\n",NL*voxel_volume);
   printf("NPL %d\n",NPL);
   printf("VPL %f\n",NPL*voxel_volume);
   printf("RECALL %f\n",Rec);
   printf("PRECISION %f\n",Pre);
   printf("FMEASURE %f\n",Fme);
   printf("TANIMOTO %f\n",Tani);

 }

 /************************************************/
 /** MODE 'GtoV' : convert a grid to volume_map **/
 /************************************************/

 if (strcmp(MODE,"GtoV")==0){
   if (igridfile[0]!='\0'){ 
     Read_CHAR3DMAP_PDB_format(igridfile,&MapX,chain_select_grid,PAR.select_model_num_str);
     Output_CHAR3DMAP_PDB_format("pock_grid.pdb",'w',&MapX,1,"igridfile",&ComStrHead); 
   }
   else{
     printf("#ERROR(MODE 'GcmpS'): -igridpdb is required.\n");
     exit(1);
   }
   if (omapfile[0] != '\0'){
     Write_MapCCP4_File_CHAR3DMAP(omapfile,&MapX,'D');
   }
 }

 /*******************************************/
 /** MODE 'Gsurf' : surfacization of grid  **/
 /**   X - (X erosion P)                   **/
 /*******************************************/

 if (strcmp(MODE,"Gsurf")==0){
    printf("# MODE 'Gsurf' : surfacization of grid\n");
    printf("#    X - (X erosion P)                \n");

   if (igridfile[0]!='\0'){ 
     Read_CHAR3DMAP_PDB_format(igridfile,&MapX,chain_select_grid,PAR.select_model_num_str);
     Extract_NonZero_3DMAP(&MapX,1);
     Output_CHAR3DMAP_PDB_format("pock_grid.pdb",'w',&MapX,1,"igridfile",&ComStrHead); 
   }
   else{
     printf("#ERROR(MODE 'Gsurf'): -igridpdb and -ogridpdb are required.\n");
     exit(1);
   }
    MapP.grid_width = MapX.grid_width;
    printf("#Probe_radius %f\n",MapP.grid_width);
    Ngrid_probeP = Make_Sphere_Probe_Map(&MapP,PAR.grid_width, MapP.grid_width);  /* radius := grid_width */
    /* Output_CHAR3DMAP_PDB_format("probe.pdb",'w',&MapP,1,"Probe Sphere",&ComStrHead); */
    Erosion(&MapX,&MapP,1,2);
    Extract_A_and_notB_3DMAP(&MapX,1,2,4);
    Extract_Specific_3DMAP(&MapX,4); 

    if (PAR.ogrid_pdbfile[0] != '\0'){
      Output_CHAR3DMAP_PDB_format(PAR.ogrid_pdbfile,'w',&MapX,4,"original(1) and Erosion(4)  protein",&ComStrHead); 
    }
 }





 /******************************************************************************/
 /* MODE 'I'  Interface Between Two Chains                                     */
 /*  InterfacePocket(A,B,S)  = [(A or B) cls P - (A cls P) - (B cls P)] opn S  */
 /******************************************************************************/

 if (strcmp(MODE,"I")==0){
  if (PAR.ipdbfileA[0]=='\0') {printf("#ERROR(MODE 'I'): no option '-ipA'.\n"); exit(1);} 
  if (PAR.ipdbfileB[0]=='\0') {printf("#ERROR(MODE 'I'): no option '-ipB'.\n"); exit(1);} 

  /** (1) Read ipdbfile A **/ 
  Read_PDB_File(PAR.ipdbfileA,&ProAtomHeadA,pdbidProA,'H',PAR.ChainIDStrA, PAR.ReadAtmHetType,'F','F',PAR.MODELtype);
  NatomPdbA = Number_Of_ATOMs(&ProAtomHeadA); 
  Assign_Radius_to_ATOMs(&ProAtomHeadA,PAR.vdwRadiusType,PAR.Runified);
  MinMaxXYZ_Of_Atoms(&ProAtomHeadA,MinA,MaxA); 
  sprintf(comment,"#ipdbfileA '%s' Natom %d\n",PAR.ipdbfileA,NatomPdbA);  
  Add_String_to_STRING_NODE(&ComStrHead,comment); 
  /** (2) Read ipdbfile B **/ 
  Read_PDB_File(PAR.ipdbfileB,&ProAtomHeadB,pdbidProB,'H',PAR.ChainIDStrB, PAR.ReadAtmHetType,'F','F',PAR.MODELtype);
  NatomPdbB = Number_Of_ATOMs(&ProAtomHeadB); 
  Assign_Radius_to_ATOMs(&ProAtomHeadB,PAR.vdwRadiusType,PAR.Runified);
  MinMaxXYZ_Of_Atoms(&ProAtomHeadB,MinB,MaxB); 
  sprintf(comment,"#ipdbfileB '%s' Natom %d\n",PAR.ipdbfileB,NatomPdbB);  
  Add_String_to_STRING_NODE(&ComStrHead,comment); 

  for (k=0;k<3;++k){
    if (MinA[k]<MinB[k]) MinP[k] = MinA[k]; else MinP[k] = MinB[k];
    if (MaxA[k]>MaxB[k]) MaxP[k] = MaxA[k]; else MaxP[k] = MaxB[k];
   }   

  /** (3) Malloc Grids **/ 
 
  margin_width = 2.0*PAR.RprobeL; 
  margin_width += MapX.grid_width*2;
  Decide_Num_Grid_3D(MapX.N,MapX.OrigPos,MapX.grid_width, margin_width, MinP,MaxP,'-');
  Malloc_CHAR3DMAP(&MapX, MapX.N[0], MapX.N[1], MapX.N[2]);
  Vvoxel = MapX.grid_width * MapX.grid_width * MapX.grid_width;

  /** (4) Set grids 1 for ipdbA, 2 for ipdbB, 4 for A or B **/ 
  Ngrid_VdW_A = Set_Bit_3DMAP_Inside_Atoms(&MapX,&ProAtomHeadA,1,1.0);

  sprintf(comment,"VdW_A    Natom %d Ngrid %d Vol %.2f AAA",
             NatomPdbA,Ngrid_VdW_A,Ngrid_VdW_A*Vvoxel);
  Add_String_to_STRING_NODE(&ComStrHead,comment); 

  Ngrid_VdW_B = Set_Bit_3DMAP_Inside_Atoms(&MapX,&ProAtomHeadB,2,1.0);
  
  sprintf(comment,"VdW_B    Natom %d Ngrid %d Vol %.2f AAA",
        NatomPdbB,Ngrid_VdW_B,Ngrid_VdW_B*Vvoxel);
  Add_String_to_STRING_NODE(&ComStrHead,comment); 
  
  Ngrid = Extract_A_or_B_3DMAP(&MapX,1,2,4);
  sprintf(comment,"VdW_AorB Natom %d Ngrid %d Vol %.2f AAA",
       NatomPdbA+NatomPdbB,Ngrid,Ngrid*Vvoxel);
  Add_String_to_STRING_NODE(&ComStrHead,comment); 
 

  /** (5) Make Probe Grid for sphere with PAR.RprobeL **/
  Ngrid_probeP = Make_Sphere_Probe_Map(&MapP, PAR.RprobeL, MapP.grid_width);
  /*
  Output_CHAR3DMAP_PDB_format("probeL.gdb",'w',&MapP,1,"ProbeL Sphere",&ComStrHead);
  */
  sprintf(comment,"PAR.RprobeL %f Ngrid_probeP %d",PAR.RprobeL,Ngrid_probeP);
  Add_String_to_STRING_NODE(&ComStrHead,comment); 
  if (PAR.RprobeS>0.0){
    Ngrid_probeS = Make_Sphere_Probe_Map(&MapS,PAR.RprobeS,MapS.grid_width);
    sprintf(comment,"PAR.RprobeS %f Ngrid_probe %d",PAR.RprobeS,Ngrid_probeS);
    Add_String_to_STRING_NODE(&ComStrHead,comment); 
  } 
 /** (6) Molecular Volume for A or B **/

  printf("#### Calcualte Molecular Volume for A or B ####\n"); 
  Dilation(&MapX,&MapP,4,8,'O');
  Ngrid = Erosion(&MapX,&MapP,8,16);
  sprintf(comment,"MolVol_AorB        : Ngrid %d Vol %.2f AAA",Ngrid,Ngrid*Vvoxel);
  Add_String_to_STRING_NODE(&ComStrHead,comment); 

  /** (7) Molecular Volume for A **/
  printf("#### Calcualte Molecular Volume for A  ####\n"); 
  Reset_Specific_3DMAP(&MapX,8);
  Dilation(&MapX,&MapP,1,8,'O');
  Ngrid = Erosion(&MapX,&MapP,8,32);
  sprintf(comment,"MolVol_A           : Ngrid %d Vol %.2f AAA",Ngrid,Ngrid*Vvoxel);
  Add_String_to_STRING_NODE(&ComStrHead,comment); 
  
  /** (8) Molecular Volume for B **/
  printf("#### Calcualte Molecular Volume for B  ####\n"); 
  Reset_Specific_3DMAP(&MapX,8);
  Dilation(&MapX,&MapP,2,8,'O');
  Ngrid = Erosion(&MapX,&MapP,8,64);
  sprintf(comment,"MolVol_B           : Ngrid %d Vol %.2f AAA",Ngrid,Ngrid*Vvoxel);
  Add_String_to_STRING_NODE(&ComStrHead,comment); 
  
  Reset_Specific_3DMAP(&MapX,8);

  sprintf(comment,"BIT  1  : ipdbfileA"); Add_String_to_STRING_NODE(&ComStrHead,comment); 
  sprintf(comment,"BIT  2  : ipdbfileB"); Add_String_to_STRING_NODE(&ComStrHead,comment); 
  sprintf(comment,"BIT  4  : ipdbfileA or ipdbfileB"); Add_String_to_STRING_NODE(&ComStrHead,comment); 
  sprintf(comment,"BIT 16  : MolVol for A or B "); Add_String_to_STRING_NODE(&ComStrHead,comment); 
  sprintf(comment,"BIT 32  : MolVol for A"); Add_String_to_STRING_NODE(&ComStrHead,comment); 
  sprintf(comment,"BIT 64  : MolVol for B"); Add_String_to_STRING_NODE(&ComStrHead,comment); 
 
  /** (9) Set MolVol(A or B) - MolVol(A) - MolVol(B)  **/
  Extract_A_and_notB_and_notC_3DMAP(&MapX,16,32,64,128);
  
  /** (9) Opening (MolVol(A or B) - MolVol(A) - MolVol(B)) opn probeS  **/
  if (PAR.RprobeS > 0.0){
    printf("#### Calcualte Opening by probeS   ####\n"); 
    Reset_Specific_3DMAP(&MapX,8);
    Erosion(&MapX,&MapS,128,8);
    Reset_Specific_3DMAP(&MapX,128);
    Dilation(&MapX,&MapS,8,128,'-');
    sprintf(comment,"BIT 128 : [MolVol(AorB)-MolVol(A)-MolVol(B)] opn probeS"); Add_String_to_STRING_NODE(&ComStrHead,comment); 
  } 
  else{
    sprintf(comment,"BIT 128 : MolVol(AorB)-MolVol(A)-MolVol(B)"); Add_String_to_STRING_NODE(&ComStrHead,comment); 
  }

  Ngrid_gapAB = Count_Specific_3DMAP(&MapX,128);

  sprintf(comment,"Interface pocket Ngrid %d Vol %.2f AAA", Ngrid_gapAB,Ngrid_gapAB*Vvoxel);
  Add_String_to_STRING_NODE(&ComStrHead,comment); 

  Natom_interA =  Assign_Map_Value_to_tFactor_of_Atoms(&ProAtomHeadA,&MapX,'B',128,'I',-1.0);
  Natom_interB =  Assign_Map_Value_to_tFactor_of_Atoms(&ProAtomHeadB,&MapX,'B',128,'I',-1.0);
  sprintf(comment,"Natom_inter A %d B %d interface_pocket_per_Natom_inter A %.3f B %.3f",
    Natom_interA, Natom_interB, (float)Ngrid_gapAB*Vvoxel/(float)Natom_interA,(float)Ngrid_gapAB*Vvoxel/(float)Natom_interB);
  Add_String_to_STRING_NODE(&ComStrHead,comment); 

  Show_STRING_NODE(&ComStrHead); 

  if (PAR.opocpdbfile[0]=='\0') sprintf(PAR.opocpdbfile,"inpock.gpdb");

  if (PAR.opocpdbfile[0]!='\0')
   Output_CHAR3DMAP_PDB_format(PAR.opocpdbfile,'w',&MapX,128,"Interface pocket between two chains",&ComStrHead);  
   
  if (PAR.opropdbfile[0]!='\0'){
    sprintf(comment,"The ATOM with more than zero tFactor contacts with the interface volume.");
    Add_String_to_STRING_NODE(&ComStrHead,comment); 
    Write_PDB_File(PAR.opropdbfile,'w',&ProAtomHeadA,"",&ComStrHead);
    Write_PDB_File(PAR.opropdbfile,'a',&ProAtomHeadB,"",&ComStrHead);
  }
 } /* MODE 'I' */
 



 /************************************************/ 
 /** MODE 'LcmpG' : Ligand vs grid comparison      **/
 /***********************************************/ 
 
 if (strcmp(MODE,"LcmpG")==0){
   if (igridfileA[0]=='\0')  {printf("#ERROR:MODE 'L' requires -igA option"); exit(1);}
   if (PAR.iligpdbfile[0]=='\0') {printf("#ERROR:MODE 'L' requires -ilg option"); exit(1);}

   /** (1) Read grid file  **/
   Read_CHAR3DMAP_PDB_format(igridfileA,&MapX,chain_select_gridA,PAR.select_model_num_str); 
   Output_CHAR3DMAP_PDB_format_Min_Max("init_grid.pdb",'w',&MapX,1,255,"pocket grid",&ComStrHead); 

   for (k=0;k<3;++k){
    MinA[k] = MapX.OrigPos[k];
    MaxA[k] = MapX.OrigPos[k] + MapX.grid_width * MapX.N[k];
   }

    if ((threCluster_char_max>0) ||(threCluster_char_min>0)){
      for (k=0;k<3;++k) { MapZ.N[k] = MapX.N[k]; MapZ.OrigPos[k] = MapZ.OrigPos[k]; }
      MapZ.grid_width = MapX.grid_width; 
      Malloc_CHAR3DMAP(&MapZ, MapZ.N[0], MapZ.N[1], MapZ.N[2]);
    }

    if (threCluster_char_max>0) {
      Cluster_MultiScale_Pocket_Single_Linkage(&MapX,&MapZ,&Gclus,threCluster_char_max,'X',&MSprb,'N');
    }
    if (threCluster_char_min>0){
       Cluster_MultiScale_Pocket_Single_Linkage(&MapX,&MapZ,&Gclus,threCluster_char_min,'I',&MSprb,'N',PAR.SubType[0]);
    }

   if (PAR.RankKeepCluster>0){
     Set_Map_to_Zero_for_Low_Ranked_Grid_Cluster(&MapX,&Gclus,PAR.RankKeepCluster);
   }

   if (PAR.opocpdbfile[0]!='\0'){
      Output_CHAR3DMAP_PDB_format_Min_Max(PAR.opocpdbfile,'w',&MapX,1,255,"X.gdb",&ComStrHead); 
   }

   /** (2) Read Ligand file **/
   Read_PDB_File(PAR.iligpdbfile,&LigAtomHead,pdbidLig,'H',"-",'B','F','T',PAR.MODELtype);
   NatomPdb = Number_Of_ATOMs(&LigAtomHead); 
   printf("#NatomLig %d\n",NatomPdb);
   printf("#PAR.lig_vdwRadiusType %c\n",PAR.lig_vdwRadiusType); 
   Assign_Radius_to_ATOMs(&LigAtomHead,PAR.lig_vdwRadiusType,PAR.ligRunified);
   MinMaxXYZ_Of_Atoms(&LigAtomHead,MinP,MaxP); 
   printf("#Ligand Min  %8.3f %8.3f %8.3f Max %8.3f %8.3f %8.3f\n", MinP[0], MinP[1], MinP[2], MaxP[0], MaxP[1], MaxP[2]);
   printf("#Grid   Min  %8.3f %8.3f %8.3f Max %8.3f %8.3f %8.3f\n", MinA[0], MinA[1], MinA[2], MaxA[0], MaxA[1], MaxA[2]);

  if ((MinP[0]<MinA[0])|| (MaxP[0]>MaxA[0]) || (MinP[1]<MinA[1])|| (MaxP[1]>MaxA[1]) || 
      (MinP[2]<MinA[2])|| (MaxP[2]>MaxA[2]) ){
     printf("#ERROR:Ligand is over the grid igA\n");
     Resize_CHAR3DMAP_by_MinMax(&MapX,MinP,MaxP,MapY.OrigPos,MapY.N,Nshift);
     MapY.grid_width = MapX.grid_width; 
     Malloc_CHAR3DMAP(&MapY, MapY.N[0], MapY.N[1], MapY.N[2]);
     Copy_CHAR3DMAP_with_Nshift(&MapY,&MapX,Nshift);
    /*
     Output_CHAR3DMAP_PDB_format_Min_Max("X.gdb",'w',&MapX,1,255,"X.gdb",&ComStrHead); 
     Output_CHAR3DMAP_PDB_format_Min_Max("Y.gdb",'w',&MapY,1,255,"Y.gdb",&ComStrHead); 
    */
     Free_CHAR3DMAP(&MapX);
     Malloc_CHAR3DMAP(&MapX, MapY.N[0], MapY.N[1], MapY.N[2]);
     for (k=0;k<3;++k){ 
       MapX.N[k] = MapY.N[k]; 
       MapX.OrigPos[k] = MapY.OrigPos[k]; 
     }
     MapX.grid_width = MapY.grid_width; 
     Copy_CHAR3DMAP(&MapX,&MapY);
     Initialize_CHAR3DMAP(&MapY);

    } 
  else{
    for (k=0;k<3;++k){ 
      MapY.N[k] = MapX.N[k]; 
      MapY.OrigPos[k] = MapX.OrigPos[k]; 
     }
     MapY.grid_width = MapX.grid_width; 
     Malloc_CHAR3DMAP(&MapY, MapY.N[0], MapY.N[1], MapY.N[2]);
  }

   /** (3) Malloc MapY for ligand **/
   Ngrid_VdW = Set_Bit_3DMAP_Inside_Atoms(&MapY,&LigAtomHead,1,1.0);
   Output_CHAR3DMAP_PDB_format_Min_Max("pock_grid.pdb",'w',&MapX,1,255,"pocket grid",&ComStrHead); 
   Output_CHAR3DMAP_PDB_format_Min_Max("lig_grid.pdb",'w', &MapY,1,255,"ligand grid",&ComStrHead); 
   Compare_Two_CHAR3DMAP(&MapX,thre_min_gridA,thre_max_gridA,&MapY,1,1, &NP,&NL,&NPL,&Rec,&Pre,&Fme,&Tani);
   printf("GRID_LIG_COMP %s %s threA %d %d NP %4d NL %4d NPL %4d Rec %f Pre %f Fme %f Tani %f\n",
      igridfileA,PAR.iligpdbfile,thre_min_gridA, thre_max_gridA,NP,NL,NPL,Rec,Pre,Fme,Tani);
   if (PAR.opocpdbfile[0]!='\0'){
     Output_CHAR3DMAP_PDB_format_Min_Max(PAR.opocpdbfile,'w',&MapX,1,255,"-igA map",&ComStrHead); 
   }
   if (PAR.oligpdbfile[0]!='\0'){
     Output_CHAR3DMAP_PDB_format_Min_Max(PAR.oligpdbfile,'w',&MapY,1,255,"-ilg map",&ComStrHead); 
   }
 }


 /*****************************************/ 
 /** MODE 'CSphe' : Contacting Spheres **/
 /*****************************************/ 
 if (strcmp(MODE,"CSph")==0){
   if (PAR.ipdbfile[0]!='\0'){
     Read_PDB_File(PAR.ipdbfile,&ProAtomHead,pdbidPro,'H',PAR.ChainIDStr, PAR.ReadAtmHetType,'F','F',PAR.MODELtype);
     NatomPdb = Number_Of_ATOMs(&ProAtomHead); 
     Assign_Radius_to_ATOMs(&ProAtomHead,PAR.vdwRadiusType,PAR.Runified);
     Assign_Weight_to_ATOMs(&ProAtomHead);
     Make_Residue_List(&ProAtomHead,&ProResHead);
     Cal_Mean_and_CovM_from_ATOMs(&ProAtomHead,M,CovM);
     Setup_PCvar_and_PCaxis(CovM,PCvar,PCaxis);

     if (icen_pdbfile[0] != '\0'){
       Read_PDB_File(icen_pdbfile,&ConSpheAtomHead,pdbidPro,'-',"-",'B','F','F','M');
     }
     else if ((PCnum_ConSphe==0) ||(PCnum_ConSphe==1) ||(PCnum_ConSphe==2)){
       Make_Sphere_Centers_from_PCaxis(&ConSpheAtomHead,&ProAtomHead,Nconspheres,M,PCaxis[PCnum_ConSphe],sqrt(PCvar[PCnum_ConSphe]));
     }
     else if (PCnum_ConSphe <0){ 
       Make_One_Sphere_Center_on_Gravity_Center(&ConSpheAtomHead,&ProAtomHead,M);
     }


     Setup_Radius_of_Spheres_Tangent_to_ATOMs(&ConSpheAtomHead,&ProAtomHead);

     if (ExcludeEscapeConSphe == 'T'){
       Exclude_Spheres_Escape_to_Outside(&ConSpheAtomHead, &ProAtomHead, PCaxis,PCnum_ConSphe);
     }
     if (Rmin_ConSphe>0.0){
       Remove_ATOM_less_than_Rmin_from_ATOMs(&ConSpheAtomHead,Rmin_ConSphe);
     }

     if (PAR.osphe_pdbfile[0] != '\0'){
       Write_PDB_File(PAR.osphe_pdbfile,'w',&ConSpheAtomHead,"",&ComStrHead);
     }
     if (osphe_wrlfile[0] != '\0'){
       write_ATOMs_as_Spheres_in_VRML(osphe_wrlfile,&ConSpheAtomHead,ConSphe_RGBTstr);
     }
   }
   else{
     printf("#ERROR: pdbfile is missing\n");
     exit(1);
   }

 }
 /*****************************/ 
 /** MODE 'PRT' : Protrusion **/
 /* X.protrusion(P,S) = {[(X cls S)^c cls P] and (X cls S) } opn S */
 /*****************************/ 
 if (strcmp(MODE,"PRT")==0){


    Dilation(&MapX, &MapS, 1, 2,'O');
    Erosion( &MapX, &MapS, 2, 4,'O'); 

    /* Output_CHAR3DMAP_PDB_format("XclsS.pdb",'w',&MapX,4,"XclsS",&ComStrHead);  */
 
    Complement(&MapX,4,8,'O');
    
    /* Output_CHAR3DMAP_PDB_format("cXclsS.pdb",'w',&MapX,8,"cXclsS",&ComStrHead);  */

    Dilation(&MapX,&MapP,8,16,'O');
    Erosion(&MapX,&MapP,16,32);
    
    /* Output_CHAR3DMAP_PDB_format("cXclsS_cls_P.pdb",'w',&MapX,32,"Xc dilation P",&ComStrHead);  */

    Extract_A_and_B_3DMAP(&MapX,32,4,64);

    /* Output_CHAR3DMAP_PDB_format("cXclsS_cls_P_and_XclsS.pdb",'w',&MapX,64,"(Xc closing P) and X",&ComStrHead);  */

    Summary_of_Count_CHAR3DMAP(&MapX,"cXclsS_cls_P_and_XclsS.pdb");
    Erosion(&MapX,&MapS,64,128);

    /* Output_CHAR3DMAP_PDB_format("cXclsS_cls_P_and_XclsS_ero_S.pdb",'w',&MapX,128,"XclsS_c_clsP_and_XclsS_opnS",&ComStrHead);  */
    Reset_Specific_3DMAP_except_tar_bitmask(&MapX,128);
    
    Summary_of_Count_CHAR3DMAP(&MapX,"cXclsS_cls_P_and_XclsS->SetZeroNotHaving64");
    Dilation(&MapX,&MapS,128,2,'O');
    Reset_Specific_3DMAP(&MapX,128);

    /* Output_CHAR3DMAP_PDB_format("cXclsS_cls_P_and_XclsS_opn_S.pdb",'w',&MapX,2,"XclsS_c_clsP_and_XclsS_opnS",&ComStrHead);  */

    /** [ClusPocketType='T':clustering pocket] **/
    cluster_success = 0;
    printf("#PAR.ClusPocketType '%c'\n",PAR.ClusPocketType);
    if (PAR.ClusPocketType != 'F'){
      printf("#PAR.ClusPocketType %c\n",PAR.ClusPocketType);
      ClusterMapHead.next = NULL;
      ClusterMapHead.prev = NULL;
      if (PAR.RecursiveQueue=='R'){
        Make_Clusters_for_Binary_CHAR3DMAP_Recursive(&MapX,2,4,8,&ClusterMapHead);
      }
      else{
        Make_Clusters_for_Binary_CHAR3DMAP_Queue(&MapX,2,4,8,&ClusterMapHead);
      }
      Merge_Sort_Double_Linked_List_CHAR3DMAP(&ClusterMapHead,'D');

      delete_small_Nforeground_CHAR3DMAP_from_the_list(&ClusterMapHead,Min_Pocket_GridNum);
      printf("#PAR.RankKeepCluster %d\n",PAR.RankKeepCluster);
      assign_CHAR3DMAP_from_the_list_of_cluster_CHAR3DMAPs(&MapX, &ClusterMapHead, PAR.RankKeepCluster);

      if (PAR.opropdbfile[0]!='\0'){ Write_PDB_File(PAR.opropdbfile,'w',&ProAtomHead,"",&ComStrHead);}

      if (PAR.opocpdbfile[0] != '\0'){
        Output_Clusters_of_CHAR3DMAP_in_PDB_format(PAR.opocpdbfile,'w',&MapX,&ClusterMapHead,2);
      }
      if (PAR.opocmapfile[0] != '\0'){
        Output_Clusters_of_CHAR3DMAP_in_CCP4_format(PAR.opocmapfile,&ClusterMapHead,2);
      }
    }

    if (PAR.ClusPocketType == 'F'){

      if (PAR.opocpdbfile[0] != '\0'){
        Output_CHAR3DMAP_PDB_format(PAR.opocpdbfile,'w',&MapX,2,"Protrusion",&ComStrHead);  
      }

      if (PAR.opocmapfile[0] != '\0'){
        Write_MapCCP4_File_CHAR3DMAP(PAR.opocmapfile,&MapX,'D');
      }

    }
 }

 /*******************************************/
 /** MODE 'MPRT': Multi Scale Protrusion   **/
 /*******************************************/
 
 if (strcmp(MODE,"MPRT")==0){
   
   
   /** [MPRT:0]  Multiscale Probe MSprb and MapY are already prepared.    */


   /** [MPRT:1] Set PAR.RprobeSprotrusion **/
    Ngrid_probeS = Make_Sphere_Probe_Map(&MapS, PAR.RprobeSprotrusion, MapP.grid_width);
    sprintf(comment,"PAR.RprobeSprotrusion:%6.3f",PAR.RprobeSprotrusion);
    Add_String_to_STRING_NODE(&ComStrHead,comment); 

   /*  [MPRT:3B] X := (X closing_by S)^c */ 
    /* Output_CHAR3DMAP_PDB_format("X.pdb",'w',&MapX,1,"XclsS",&ComStrHead);   */
  
    /* Summary_of_Count_CHAR3DMAP(&MapX,"X"); */
    Dilation(&MapX,&MapS,1,2,'O');
    /* Summary_of_Count_CHAR3DMAP(&MapX,"X + S"); */
    Erosion( &MapX,&MapS,2,4,'O'); 
    /* Summary_of_Count_CHAR3DMAP(&MapX,"(X + S)-S"); */
 
    Complement(&MapX,4,8);

    copy_bitA_from_bitB_3DMAP(&MapX, 1, 8);

    /* Summary_of_Count_CHAR3DMAP(&MapX,"copy 8 from 1"); */
    Reset_Specific_3DMAP(&MapX,2);
    Reset_Specific_3DMAP(&MapX,4);
    Reset_Specific_3DMAP(&MapX,8);
    /* Summary_of_Count_CHAR3DMAP(&MapX,"Reset 2,4,8"); */


   /** [MPRT:4] MultiScale Closing (Dilation and Erosion)   */
   Dilation_MultiScaleShell(&MapX,&MapY, &MSprb);
   Erosion_MultiScaleShell(&MapY, &MapX, &MSprb);
  /* >> Final states  <<
     MapX : multiscale closing (molecular volume) 
     MapY:  multiscale dilation */ 
   
   /** [MPRT:5] Opening by Small Probe for the "POCKET" detection  */
    Opening_MultiScaleShell(&MapX,&MapY,&MapS);

  
   /* >> Final states  <<
     MapX : multiscale closing (molecular volume) 
     MapY:  multiscale pocket 
   */ 
 
   if (oMoVpdbfile[0]!='\0'){
     Output_CHAR3DMAP_PDB_format_with_MULSC_info(oMoVpdbfile,'w',&MapX,1,255,
                      "Multi-scale Molecular Volume",&MSprb,&ComStrHead);
   }

   /** [MPRT:6] Clustering Multiscale pocket and filtering **/
   if (PAR.ClusPocketType!='F'){
     for (k=0;k<3;++k){
       MapZ.N[k] = MapX.N[k]; 
       MapZ.OrigPos[k] = MapX.OrigPos[k]; 
     }
     MapZ.grid_width = MapX.grid_width; 
     Malloc_CHAR3DMAP(&MapZ, MapZ.N[0], MapZ.N[1], MapZ.N[2]);
     printf("#** [MPRT:6] Clustering Multiscale pocket and filtering **\n");
     Cluster_MultiScale_Pocket_Single_Linkage(&MapY,&MapZ,&Gclus,threCluster_char_max,'X',&MSprb,'I');
     if (PAR.RankKeepCluster>0){
       Set_Map_to_Zero_for_Low_Ranked_Grid_Cluster(&MapY,&Gclus,PAR.RankKeepCluster);
     } 
     /* Output_CHAR3DMAP_PDB_format("clusprt.pdb",'w',&MapZ,1,"clustered_protrusion",&ComStrHead);  */
    }

   /** [MPRT:7]  Labeling Protein Atoms/Residues by Multiscale MolVol and pocket  */
    Label_Multiscale_MolVol_or_Pocket_to_ATOMs_by_Shell_or_Inside_average(&ProAtomHead,&MapX,&MSprb,Wshell,'M','I');
    Label_Multiscale_MolVol_or_Pocket_to_ATOMs_by_Shell_or_Inside_average(&ProAtomHead,&MapY,&MSprb,Wshell,'P','I');

   
    Label_Multiscale_MolVol_or_Pocket_to_RESIDUEs_by_Shell_or_Inside_average(&ProResHead,&MapX,&MSprb,Wshell,'M','I');
    Label_Multiscale_MolVol_or_Pocket_to_RESIDUEs_by_Shell_or_Inside_average(&ProResHead,&MapY,&MSprb,Wshell,'P','I');

    if (PAR.ClusPocketType!='F'){
      Label_Multiscale_Pocket_Cluster_to_ATOMs_by_Shell_or_Inside_average(&ProAtomHead,&MapY,&MapZ,&MSprb,Wshell,'I');
      Label_Multiscale_Pocket_Cluster_to_RESIDUEs_by_Shell_or_Inside_average(&ProResHead,&MapY,&MapZ,&MSprb,Wshell,'I');
    } 

   /** [MPRT:8]  Labeling Ligand Atoms by Multiscale MolVol and pocket  */
 
   if ((PAR.iligpdbfile[0]!='\0') || (PAR.iligciffile[0]!='\0')){
     if (PAR.iligpdbfile[0]!='\0'){
       Read_PDB_File(PAR.iligpdbfile,&LigAtomHead,pdbidLig, 'H', PAR.lig_ChainIDStr, PAR.lig_ReadAtmHetType,'F','F',PAR.MODELtype);
       sprintf(comment,"INPUT_LIGAND_PDB_FILE:%s",PAR.iligpdbfile); Add_String_to_STRING_NODE(&ComStrHead,comment); 
     }
     else if (PAR.iligciffile[0]!='\0'){
       Read_mmCIF_File(PAR.iligciffile,&LigAtomHead,'A', PAR.lig_ReadAtmHetType, PAR.lig_ChainIDStr, PAR.lig_asym_id_Str, PAR.lig_assembly_id, PAR.lig_comp_id_Str, PAR.MaxAtomForAll);
       sprintf(comment,"INPUT_LIGAND_mmCIF_FILE:%s",PAR.iligciffile); Add_String_to_STRING_NODE(&ComStrHead,comment); 
     }
     NatomLig  = Number_Of_ATOMs(&LigAtomHead); 
     printf("#NatomLig %d\n",NatomLig);
     printf("#PAR.lig_vdwRadiusType %c\n",PAR.lig_vdwRadiusType); 
     Assign_Radius_to_ATOMs(&LigAtomHead,PAR.lig_vdwRadiusType,PAR.ligRunified);
     sprintf(comment,"NATOM_OF_LIGAND:%d",NatomLig); Add_String_to_STRING_NODE(&ComStrHead,comment); 
     if ((PAR.lig_asym_id_Str[0] != '\0') && (PAR.lig_asym_id_Str[0] != '-')){
       sprintf(comment,"lig_asym_id_Str:%s",PAR.lig_asym_id_Str); Add_String_to_STRING_NODE(&ComStrHead,comment); 
     }
     if ((PAR.lig_comp_id_Str[0] != '\0') && (PAR.lig_comp_id_Str[0] != '-')){
       sprintf(comment,"lig_comp_id_Str:%s",PAR.lig_comp_id_Str); Add_String_to_STRING_NODE(&ComStrHead,comment); 
     }

     Cal_Number_of_Contacting_Atoms_with_Ligand(&ProAtomHead,&LigAtomHead);

     if (PAR.oligpdbfile_inp[0]!='\0'){ 
       Write_PDB_File(PAR.oligpdbfile_inp,'w',&LigAtomHead,"",&ComStrHead);
     }

     Label_Multiscale_MolVol_or_Pocket_to_ATOMs_by_Shell_or_Inside_average(&LigAtomHead,&MapX,&MSprb,Wshell,'M','S');
     Label_Multiscale_MolVol_or_Pocket_to_ATOMs_by_Shell_or_Inside_average(&LigAtomHead,&MapY,&MSprb,Wshell,'P','S');

     printf("#PAR.ClusPocketType %c\n",PAR.ClusPocketType); 
     if (PAR.ClusPocketType !='F'){
       Label_Multiscale_Pocket_Cluster_to_ATOMs_by_Shell_or_Inside_average(&LigAtomHead,&MapY,&MapZ,&MSprb,Wshell,'S');
     }
     printf("#OK iligpdbfile !!\n");
  }
   
   /** [MPRT:9] Output result files  **/

   /***[MPRT:9-1] output pocket in PDB **/ 
   if (PAR.opocpdbfile[0]!='\0'){
     Output_CHAR3DMAP_PDB_format_with_MULSC_info(PAR.opocpdbfile,'w',&MapY,1,254,
                      "Pockets by MultiScale Probe Sphere",&MSprb,&ComStrHead);
   }
   if (PAR.ClusPocketType!='F'){   
     if (PAR.opocpdbfile[0]!='\0')
       Output_CHAR3DMAP_PDB_format_By_Grid_Cluster(
         PAR.opocpdbfile,'w',&MapY,&Gclus,&MSprb,0,PAR.RankKeepCluster,"Clustered_MultiScale_Pocket",&ComStrHead);
   }

   /***[MPRT:9-2] output pocket in 3D density map **/ 
   if (PAR.opocmapfile[0]!='\0') {
      Write_MapCCP4_File_CHAR3DMAP(PAR.opocmapfile,&MapY, 'R', 0, MSprb.Nradius, MSprb.Rarray);
   }

   /***[MPRT:9-3] output the protein **/ 
    if (PAR.opropdbfile[0]!='\0'){
      Write_PDB_File_with_Multiscale_MolVol_and_Pocket(PAR.opropdbfile,'w',&ProAtomHead,'A',&MSprb,PAR.OccupType,PAR.tFactorType,
                                  "RECEPTOR:Multiscale MolVol/Pocket for protein atoms",&ComStrHead,'-',PAR.ClusPocketType);
    }
   /***[MPRT:9-3] output the ligand **/ 
    
   if ((PAR.iligpdbfile[0]!='\0') || (PAR.iligciffile[0]!='\0')){
     if (PAR.oligpdbfile[0] != '\0'){ 
       Write_PDB_File_with_Multiscale_MolVol_and_Pocket(PAR.oligpdbfile,'w',&LigAtomHead,'H',&MSprb, PAR.OccupType,PAR.lig_tFactorType,
                                  "LIGAND:Multiscale MolVol/Pocket for ligand atoms",&ComStrHead,'-',PAR.ClusPocketType);}
/*
     if (oallpdbfile[0] != '\0'){ 
       Write_PDB_File_with_Multiscale_MolVol_and_Pocket(oallpdbfile,'a',&LigAtomHead,'H',&MSprb, PAR.OccupType,PAR.lig_tFactorType,
                                  "LIGAND:Multiscale MolVol/Pocket for ligand atoms",&ComStrHead,'-',PAR.ClusPocketType);}
    */
    }

   /** [MPRT:10] Output Residue Based file with pocket 1/Rinaccess values **/
    
     if (PAR.orestxtfile[0]!='\0'){
      Write_Residue_File_Assigned_Multiscale_MolVol_and_Pocket(PAR.orestxtfile,&ProResHead,&MSprb,PAR.ClusPocketType,
        "Pocket invRinacc value for residues",&ComStrHead); 
    }

    if (PAR.orespdbfile[0]!='\0'){
      Write_Residue_File_Assigned_Multiscale_MolVol_and_Pocket_in_PDB(PAR.orespdbfile,&ProResHead,&MSprb,PAR.ClusPocketType,
         "Pocket invRinacc value for residues",&ComStrHead); 
    }


 } /* MODE=='MPLT'  */


 return(1);
}/* end of main() */
