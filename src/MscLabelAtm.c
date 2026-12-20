/*

 <MscLabelAtm.c>
 
 for labeling MolVol and Pocket values into focused atoms. 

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
#include "MscShPrb.h"
                                                                                                                   

/*** FUNCTIONS (GLOBAL) ***/
void Label_Multiscale_MolVol_or_Pocket_to_ATOMs_by_Shell_or_Inside_average();
void Label_Multiscale_Pocket_Cluster_to_ATOMs_by_Shell_or_Inside_average();
void Cal_Number_of_Contacting_Atoms_with_Ligand();
void Write_PDB_File_with_Multiscale_MolVol_and_Pocket();


void Label_Multiscale_MolVol_or_Pocket_to_ATOMs_by_Shell_or_Inside_average(LigAtmHead,X,MS,Wshell,MolPockType, ShellOrInside,Otype)
  struct ATOM *LigAtmHead;     /* (input; to be modified */
  struct CHAR3DMAP *X;         /* (input) */
  struct MULSC_SHELL_PRB *MS;  /* (input) */
  float  Wshell;               /* (input) Width of the shell to be added to ligand atoms (only for calculating shell acc)*/
  char   MolPockType;          /* (input) 'M'olVol, 'P'ocket */
  char   ShellOrInside;        /* (input) 'S':average in shell, 'I':average in inside */  
  char   Otype;

   /* >> X for MolPockType = 'M'olVol << 

    Initial state  : multiscale closing 3D map (molecular volume). Voxel has minimum radius number.
                   0 -> outer space
                   1 -> sphere with 1-th radius.
                   2 -> sphere with 2-th radius.
                   : :
             Nradius -> sphere with Nradius-th radius.
                 255 -> VdW volume

    For the hamonic mean calculation, we assume that 
    the region with 0 (outer space) has Rinaccess = Rlarge_max + bin_of_Rlarge. 
  
  >> X for MolPockType for 'P'ocket  << 
    Initial state  : multiscale closing 3D map. Voxel has minimum radius number.
                   0 -> outer space or inside of the protein 
                   1 -> sphere with 1-th radius.
                   2 -> sphere with 2-th radius.
                   : :
             Nradius -> sphere with Nradius-th radius.
                 255 -> VdW volume

    For the pocket, the region with 0 can be both outside and inside of the protein.


 */

{
 struct ATOM *an;
 float D[3],DD[3],ddis,RR,RRshell;
 int   minN[3],maxN[3];
 int   i,x,y,z,k;
 int   NPinside, NPinside_withR, NPshell, NPshell_withR, NPshell_no255;
 float Rmax_plus_bin, invRsum;
 int   Ncount[256];
 
 printf("#Label_Multiscale_MolVol_to_ATOMs_by_Shell_or_Inside_average(Natom %d Wshell %f MolPockType %c ShellOrInside %c)\n",
                 Number_Of_ATOMs(LigAtmHead), Wshell, MolPockType, ShellOrInside);

 if (Wshell<=0.0){
   printf("#ERROR:Label_Multiscale_MolVol_to_ATOMs_by_Shell_or_Inside_average(Wshell %f)\n",Wshell);
   exit(1);
 }

 Rmax_plus_bin = MS->Rarray[MS->Nradius] + (MS->Rarray[MS->Nradius] - MS->Rarray[MS->Nradius-1]);
 
 an = LigAtmHead;
 while ( an->next != NULL){
   an = an->next;
   an->tFactor = 0.0;
   NPinside = NPinside_withR = NPshell = NPshell_withR = NPshell_no255 = 0; 

   for (i=0;i<3;++i){  
     minN[i] = (int)floor((an->Pos[i] - an->R - Wshell - X->OrigPos[i])/X->grid_width) - 1;
     maxN[i] = (int)ceil((an->Pos[i]  + an->R + Wshell - X->OrigPos[i])/X->grid_width) + 1; 
     if (minN[i]<0){ minN[i] = 0;}
     if (maxN[i]>=X->N[i]){ maxN[i] = X->N[i]-1;}
   }

   /*
   printf("#an %d minN %d %d %d maxN %d %d %d\n",an->num, minN[0],minN[1],minN[2],maxN[0],maxN[1],maxN[2]);
   */
   for (k=0;k<256;++k){ Ncount[k] = 0;}
 
   RR       = an->R*an->R; 
   RRshell  = (an->R + Wshell)*(an->R + Wshell);
  
   for (x=minN[0];x<=maxN[0];++x){ 
     D[0] = X->OrigPos[0] + X->grid_width * x - an->Pos[0];
     DD[0] = D[0]*D[0];
     for (y=minN[1];y<=maxN[1];++y){
       D[1] = X->OrigPos[1] + X->grid_width * y - an->Pos[1];
       DD[1] = D[1]*D[1];
       for (z=minN[2];z<=maxN[2];++z){
         D[2] = X->OrigPos[2] + X->grid_width * z - an->Pos[2];
         ddis = DD[0] + DD[1] + D[2]*D[2];
 
         if (ddis<=RR){
 	   NPinside += 1;
           if ((0<=X->map[x][y][z]) && (X->map[x][y][z]<=MS->Nradius)){  
              if (ShellOrInside == 'I'){ Ncount[X->map[x][y][z]] += 1; }
	      NPinside_withR += 1;
	   }  
         }
         else if (ddis<=RRshell){ 
           NPshell += 1;
           if ((0<=X->map[x][y][z]) && (X->map[x][y][z]<=MS->Nradius)){  
             if (ShellOrInside == 'S'){ Ncount[X->map[x][y][z]] += 1; }
             NPshell_withR += 1;  
           }
           if (X->map[x][y][z]!=255){  
             NPshell_no255 += 1;  
           }
         }

       }
     }
   } 
   if (Otype == 'O'){
   for (k=0;k<256;++k){ 
     if (Ncount[k]>0){
        printf("#Ncount[%d] %d\n",k,Ncount[k]);
     }
   }
   }
   /** Calculate averaged values **/
   invRsum = 0.0;
   /*** 'M'olVol :assign an->Rinacc and an->shellAcc  considering Ncount[0]) */
   if (MolPockType == 'M'){
     an->shellAcc = 0.0;  
     an->Rinacc   = Rmax_plus_bin;

     if (NPshell>0){
       an->shellAcc = (float)NPshell_no255/(float)NPshell;
     }

      for (k=1;k<=MS->Nradius;++k){ 
        if (Ncount[k]>0){ invRsum  += Ncount[k]*1.0/MS->Rarray[k];} 
      }
      if (Ncount[0]>0){ invRsum  += Ncount[0]*1.0/Rmax_plus_bin;} 

      if ((ShellOrInside == 'I')&&(NPinside_withR>0)){
        an->Rinacc = NPinside_withR/invRsum; 
      }
      else if ((ShellOrInside == 'S')&&(NPshell_withR>0)){
        an->Rinacc = NPshell_withR/invRsum; 
      }
      if (Otype == 'O'){
        printf("#an->num %d an->shellAcc %f an->Rinacc %f\n", an->num, an->shellAcc, an->Rinacc);
      }
   }

   /*** 'P'ocket : assign an->pocketness (ignoring Ncount[0]) */
   else if (MolPockType == 'P'){
     an->pocketness = 0.0;
     for (k=1;k<=MS->Nradius;++k){ 
       if (Ncount[k]>0){ 
         invRsum += (Ncount[k]*1.0/MS->Rarray[k]);
       } 
     }
     if ((ShellOrInside == 'I') && ((NPinside_withR-Ncount[0])>0)){
       an->pocketness = invRsum * MS->Rarray[1]/(NPinside_withR - Ncount[0]);
     }
     else if ((ShellOrInside == 'S')&&((NPshell_withR-Ncount[0])>0)){
       an->pocketness = invRsum * MS->Rarray[1]/(NPshell_withR - Ncount[0]);
     }
      if (Otype == 'O'){
        printf("#an->num %d an->pocketness %f\n", an->num, an->pocketness);
     }
   }

/*
     printf("#label_atom %d %s %s %s %f %f %f R %f Wshell %f RRshell %f %d %d %d %d %d %d NPinside %d NPinside_withR %d NPshell %d NPshell_withR %d shellAcc %lf Rinacc %lf pocket %lf invRsum %lf R1 %f Ncount[0] %d\n",
		     an->num, an->Rnum, an->Atom, an->Resi, an->Pos[0], an->Pos[1], an->Pos[2],an->R, Wshell, RRshell, 
	            minN[0],maxN[0],	   
	            minN[1],maxN[1],	   
	            minN[2],maxN[2],	   
		     NPinside, NPinside_withR, NPshell, NPshell_withR, 
           an->shellAcc, an->Rinacc, an->pocketness, invRsum, MS->Rarray[1], Ncount[0]);
     for (k=0;k<255;++k){ 
        if (Ncount[k]>0){
          printf("#MolPockType %c Ncount[%d] %d\n",MolPockType,k, Ncount[k]);
       }
    }
  */

 } /* an */
} /* end of Label_Multiscale_MolVol_or_Pocket_to_ATOMs_by_Shell_or_Inside_average() */





void Label_Multiscale_Pocket_Cluster_to_ATOMs_by_Shell_or_Inside_average(AtmHead, X, Z, MS, Wshell, ShellOrInside, Otype)
  struct ATOM *AtmHead;  /** (input and to be modified) to be assigned  an->cluster_num **/
  struct CHAR3DMAP *X;   /* Map containing multi-scale pocket **/
  struct CHAR3DMAP *Z;   /* Map containing the cluster number */
  struct MULSC_SHELL_PRB *MS;
  float  Wshell;         /* (input) Width of the shell to be added to ligand atoms (only for calculating shell acc)*/
  char   ShellOrInside;  /* (input) 'S':average in shell, 'I':average in inside */  
  char   Otype;

   /*
  >> X : multiscale pocket  << 
    Initial state  : multiscale closing 3D map. Voxel has minimum radius number.
                   0 -> outer space or inside of the protein 
                   1 -> sphere with 1-th radius.
                   2 -> sphere with 2-th radius.
                   : :
             Nradius -> sphere with Nradius-th radius.
 
    Z: stores cluster label.  
            0 : not labeled.
        1..254: cluster label.
         255  : foreground space (VdW spheres) 
 
 */

{
 struct ATOM *an;
 float D[3],DD[3],ddis,RR, RRshell;
 int   minN[3],maxN[3];
 int   i,x,y,z,k,c;
 int   NPinside, NPinside_withR, NPshell, NPshell_withR, NPshell_no255;
 float invRsum;
 int   Ncluster_radius[MAX_CLUSTER_NUM][256];  /* count for index of radius */
 float pocketness_clus[MAX_CLUSTER_NUM],max_pocketness;
 
 printf("#Label_Multiscale_Pocket_Cluster_to_ATOMs_by_Shell_or_Inside_average(Natom %d Wshell %f ShellOrInside %c)\n",
                 Number_Of_ATOMs(AtmHead), Wshell, ShellOrInside);
 if (Wshell<=0.0){
   printf("#ERROR:Label_Multiscale_Pocket_Cluster_to_ATOMs_by_Shell_or_Inside_average(Wshell %f)\n",Wshell);
   exit(1);
 }
 
 an = AtmHead;
 while (an->next != NULL){
   an = an->next;
   an->tFactor = 0.0;
  
   for (i=0;i<3;++i) {  
     minN[i] = (int)floor((an->Pos[i] - an->R - Wshell - X->OrigPos[i])/X->grid_width) - 1;
     maxN[i] = (int)ceil((an->Pos[i]  + an->R + Wshell - X->OrigPos[i])/X->grid_width) + 1; 
     if (minN[i]<0){ minN[i] = 0;}
     if (maxN[i]>=X->N[i]){ maxN[i] = X->N[i]-1;}
   }

   for (c=0;c<MAX_CLUSTER_NUM;++c){
     for (k=0;k<256;++k){ Ncluster_radius[c][k] = 0;  }
   } 
 
   RR  = an->R*an->R; 
   RRshell  = (an->R + Wshell)*(an->R + Wshell);
   NPinside = NPinside_withR = NPshell = NPshell_withR = NPshell_no255 = 0; 
  
   for (x=minN[0];x<=maxN[0];++x){ 
     D[0] = X->OrigPos[0] + X->grid_width * x - an->Pos[0];
     DD[0] = D[0]*D[0];
     for (y=minN[1];y<=maxN[1];++y){
       D[1] = X->OrigPos[1] + X->grid_width * y - an->Pos[1];
       DD[1] = D[1]*D[1];
       for (z=minN[2];z<=maxN[2];++z){
         D[2] = X->OrigPos[2] + X->grid_width * z - an->Pos[2];
         ddis = DD[0] + DD[1] + D[2]*D[2];

        /*
        if (ddis<=RR){
          if ((1<=Z->map[x][y][z])&&(Z->map[x][y][z]<=Nmax_cluster)){
   	    Ncluster_radius[Z->map[x][y][z]][X->map[x][y][z]] += 1;
          }
          NPinside += 1;
        }
        */

         if (ddis<=RR){
 	   NPinside += 1;
           if ((1<=X->map[x][y][z]) && (X->map[x][y][z]<=MS->Nradius)&&(1<=Z->map[x][y][z])&&(Z->map[x][y][z]<MAX_CLUSTER_NUM)){
           /*
           if ((1<=X->map[x][y][z]) && (X->map[x][y][z]<=MS->Nradius)){
           */ 
              if (ShellOrInside == 'I'){ 
	        Ncluster_radius[Z->map[x][y][z]][X->map[x][y][z]] += 1; 
	      }
	      NPinside_withR += 1;
	   }  
         }
         else if (ddis<=RRshell){ 
           NPshell += 1;
           if ((1<=X->map[x][y][z]) && (X->map[x][y][z]<=MS->Nradius)&&(1<=Z->map[x][y][z])&&(Z->map[x][y][z]<MAX_CLUSTER_NUM)){ 
           /*
           if ((1<=X->map[x][y][z]) && (X->map[x][y][z]<=MS->Nradius)){ 
           */
             NPshell_withR += 1;  
             if (ShellOrInside == 'S'){
	        Ncluster_radius[Z->map[x][y][z]][X->map[x][y][z]] += 1; 
	     }
           }
           if (X->map[x][y][z]!=255){  
             NPshell_no255 += 1;  
           }
         }

       }
     }
   }

   /** assign an->cluster_num **/

    max_pocketness = 0.0;
    for (c=1;c<=PAR.Nmax_cluster;++c){
      pocketness_clus[c] = 0.0;
      invRsum = 0.0;
      for (k=1;k<255;++k) {
	if (Ncluster_radius[c][k]>0){
	  invRsum += (Ncluster_radius[c][k]*1.0/MS->Rarray[k]);
	}
      }

      if ((ShellOrInside == 'I')&&(NPinside_withR>0)){
        pocketness_clus[c] = invRsum * MS->Rarray[1]/NPinside_withR;
      }

      if ((ShellOrInside == 'S')&&(NPshell_withR>0)){
        pocketness_clus[c] = invRsum * MS->Rarray[1]/NPshell_withR; 
        /* pocketness_clus[c] = invRsum * MS->Rarray[1]/(NPshell_withR - Ncluster_radius[c][0]); */
      }

      if (c<=PAR.Nmax_cluster){
	      an->pocketness_clus[c] = pocketness_clus[c]; 
      }
      if (pocketness_clus[c]>max_pocketness){
        an->cluster_num = c; 
	max_pocketness = pocketness_clus[c];
      } 
    }

/*
    printf("#label_atom_cluster %d %s %s %s %f %f %f RRshell %f %d %d %d %d %d %d cluster_num %d pocketness %f NPinside %d NPinside_withR %d NPshell %d NPshell_withR %d\n", 
		    an->num, an->Atom, an->Rnum, an->Resi, an->Pos[0], an->Pos[1], an->Pos[2], RRshell,
	            minN[0],maxN[0],	   
	            minN[1],maxN[1],	   
	            minN[2],maxN[2],	   
		    an->cluster_num, an->pocketness, NPinside, NPinside_withR, NPshell, NPshell_withR);
    for (c=1;c<=PAR.Nmax_cluster;++c){
      printf("pocketness_clus[%d] %f\n", c, an->pocketness_clus[c]);
      for (k=1;k<255;++k) {
	if (Ncluster_radius[c][k]>0){
	  printf("Ncluster_radius[%d][%d] %d\n", c,k,Ncluster_radius[c][k]);
	}
      }
    }
   */

 } /* an */

} /* end of Label_Multiscale_Cluster_to_ATOMs_by_Shell_or_Inside_average() */








void Cal_Number_of_Contacting_Atoms_with_Ligand(ProAtmHead,LigAtmHead)
   struct ATOM *ProAtmHead, *LigAtmHead;
{
 struct ATOM *an,*ln;
 float D,Dthre,dx,dy,dz;

 Dthre = 1.4;
 /* (1) initialize */
 an = ProAtmHead;
 while (an->next != NULL){
   an = an->next; 
   an->res->Natom_contact = 0;
 }
 
 ln = LigAtmHead;
 while (ln->next != NULL){
  ln = ln->next;
  ln->contact = 1;
 }  
 

 /* (2) Cal distance between an and ln  */
 an = ProAtmHead;
 while (an->next != NULL){
   an = an->next;
   an->contact = 0;
   ln = LigAtmHead;

   while (ln->next != NULL){
    ln = ln->next;
    dx = an->Pos[0] - ln->Pos[0]; 
    dy = an->Pos[1] - ln->Pos[1]; 
    dz = an->Pos[2] - ln->Pos[2];
    D  = sqrt(dx*dx + dy*dy + dz*dz);
    if ( D < (an->R + ln->R + Dthre)) {an->contact = 1;  ln->contact = 1; }
   } 
  
   if (an->contact==1) an->res->Natom_contact += 1;
 }


} /* end Cal_Number_of_Contacting_Atoms_with_Ligand() */




void Write_PDB_File_with_Multiscale_MolVol_and_Pocket(fname,mode,Ahead,Type,MS,OccuType,tFacType,title,CommentHead,UseResidueBased,Out_pocketness_clus)
  char   *fname;
  char   mode; /* 'w'rite or 'a'ppend */
  struct ATOM *Ahead;
  char   Type;  /* 'A': output with "ATOM" (receptor), 'H':output with "HETATM" (ligand), 'P:output with "HETATM"(probe)
                otherwise:output with the original AtmHet */
  struct MULSC_SHELL_PRB *MS;
  char   OccuType;    /* Value of tFactor 'R'inaccess, 'I'nvRinacc, 'P'ocketness, 'S'hell accessiblity */
  char   tFacType;    /* Value of tFactor 'R'inaccess, 'I'nvRinacc, 'P'ocketness, 'S'hell accessiblity */
  char   *title;
  struct STRING_NODE *CommentHead;
  char   UseResidueBased;     /* 'R': use Rinacc assiged for Residue */
  char   Out_pocketness_clus; /* 'T','S':output pocketness_clus, '-' or 'F': not output pocket_clus */
{
 FILE *fp;
 struct ATOM *an;
 int r,c;
 char core[128],buff[512],OccuStr[32],tFacStr[32];
 struct STRING_NODE *sn;
 float Rmax_plus_bin,invRmax_plus_bin;
 float Rinacc,shellAcc,pocketness,tFactor, Occup;
  
  printf("#Write_PDB_File_with_Multiscale_MolVol_and_Pocket(OccuType '%c' tFacType '%c' UseResidueBased '%c' Out_pocket_clus '%c') -> \"%s\"\n",
    OccuType,tFacType,UseResidueBased,Out_pocketness_clus,fname);
 
       if (OccuType == 'R'){ sprintf(OccuStr,"Riacc");}
  else if (OccuType == 'I'){ sprintf(OccuStr,"iRiac");}
  else if (OccuType == 'S'){ sprintf(OccuStr,"shAcc");}
  else if (OccuType == 'P'){ sprintf(OccuStr,"pocke");}
  else if (OccuType == 'Z'){ sprintf(OccuStr,"zero");}
  else { printf("#ERROR(Write_PDB_File_with_Multiscale_MolVol_and_Pocket) OccuType '%c'\n",OccuType); exit(1);}
  
       if (tFacType == 'R'){ sprintf(tFacStr,"Riacc");}
  else if (tFacType == 'I'){ sprintf(tFacStr,"iRiac");}
  else if (tFacType == 'S'){ sprintf(tFacStr,"shAcc");}
  else if (tFacType == 'P'){ sprintf(tFacStr,"pocke");}
  else if (tFacType == 'Z'){ sprintf(tFacStr,"zero");}
  else { printf("#ERROR(Write_PDB_File_with_Multiscale_MolVol_and_Pocket) tFacType '%c'\n",tFacType); exit(1);}

  Rmax_plus_bin = MS->Rarray[MS->Nradius] + (MS->Rarray[MS->Nradius] - MS->Rarray[MS->Nradius-1]);
  invRmax_plus_bin = 1.0/Rmax_plus_bin;
 
  if (fname[0]=='-'){ fp = stdout;}
    else{
        if (mode=='w'){ fp = fopen(fname,"w");}
   else if (mode=='a'){ fp = fopen(fname,"a");}
   else               { fp = fopen(fname,"w");}
   if (fp==NULL) { printf("#ERROR:Can't write to \"%s\"\n",fname); exit(1);}
  }
                                                                                                                   
  Find_Filename_Core(core,fname);
  Get_Part_Of_Line(buff,fname,0,29);
  if (Type=='A'){
    fprintf(fp,"HEADER    RECEPTOR %-30s %s   %s\n",buff,Get_Date_String_PDB(),PAR.pdbidPro);
  }
  else if (Type=='H'){ 
    fprintf(fp,"HEADER    LIGAND   %-30s %s   %s\n",buff,Get_Date_String_PDB(),PAR.pdbidPro);
  }
  else if (Type=='P'){
    fprintf(fp,"HEADER    PROBE    %-30s %s   %s\n",buff,Get_Date_String_PDB(),PAR.pdbidPro);
  }
  else{ 
    fprintf(fp,"HEADER             %-30s %s   %s\n",buff,Get_Date_String_PDB(),PAR.pdbidPro);
  }

  if (title[0]!='\0') fprintf(fp,"TITLE   %s\n",title);
  fprintf(fp,"REMARK  DATE    %s\n",Get_Date_String());
  if (PAR.COMMAND[0] != '\0') fprintf(fp,"REMARK  COMMAND %s\n",PAR.COMMAND);
  fprintf(fp,"REMARK OccuType '%c'\n", OccuType);
  fprintf(fp,"REMARK tFacType '%c'\n", tFacType);
  fprintf(fp,"REMARK UseResidueBased '%c'\n", UseResidueBased);

  sn = CommentHead;
  while (sn->next != NULL){ 
    sn = sn->next;
    fprintf(fp,"REMARK  COMMENT %s\n",sn->line); 
  }
  
  /*** Write MultiScale Probe information ***/
  fprintf(fp,"REMARK  MULSC_PROBE: NRADIUS %d\n",MS->Nradius);
  for (r=1;r<=MS->Nradius;++r){ 
     fprintf(fp,"REMARK  MULSC_PROBE: RADIUS %3d th %6.3f Ang %6.3f 1/Ang \n", r,MS->Rarray[r],1.0/MS->Rarray[r]); 
  }

  fprintf(fp,"REMARK  OUTSIDE_OF_MAX_RADIUS      %6.3f Ang %6.3f 1/Ang \n", Rmax_plus_bin,invRmax_plus_bin); 

  /*** Write Explanations for ATOM/HETATM lines ***/
  fprintf(fp,"REMARK  UseResidueBasedRinacc:%c\n",UseResidueBased);

  fprintf(fp,"REMARK  For protein atoms,\n");
  fprintf(fp,"REMARK  [Occup](10: 55 - 60):[%s] is assigned as Occupancy\n",OccuStr);
  fprintf(fp,"REMARK  [tFact](11: 61 - 66):[%s] is assigned as tFactor\n",tFacStr);
  fprintf(fp,"REMARK  [Ratom](12: 67 - 72):Radius of atom[A]\n"); 
  fprintf(fp,"REMARK  [Riacc](13: 73 - 78):averaged Rinaccess in the 'shell'[A]\n"); 
  fprintf(fp,"REMARK  [co]   (14: 79 - 81):Contact with other molecules (0 or 1)\n"); 
  fprintf(fp,"REMARK  [pocke](15: 82 - 87):pocketness. sum of 1/[Rpocket] /(1/[Rmin]*[vol of shell]) (%%)\n");


  if ((Out_pocketness_clus!='F') && (Out_pocketness_clus!='-')){
    for (c=1;c<=PAR.Nmax_cluster;++c){
      fprintf(fp,"REMARK  [pock%d](%d:%3d -%3d):pocketness_clus[%d] sum of 1/[Rpocket_for_pocke_tcluster%d] /(1/[Rmin]*[vol of shell]) (%%)\n",
     c,15+c,82+6*c,87+6*c,c,c);
    }
  }

  an = Ahead->next;
  if ((an!=NULL) && (an->conatm1!=NULL) && (an->conatm2!=NULL) && (an->conatm3 != NULL)){
    fprintf(fp,"REMARK  [cAt1] (%2d:%3d -%3d):Atom number of contact protein atom 1\n",
     16+PAR.Nmax_cluster, 88+6*PAR.Nmax_cluster,92+6*PAR.Nmax_cluster);
    fprintf(fp,"REMARK  [cAt2] (%2d:%3d -%3d):Atom number of contact protein atom 2\n",
     17+PAR.Nmax_cluster, 93+6*PAR.Nmax_cluster,97+6*PAR.Nmax_cluster);
    fprintf(fp,"REMARK  [cAt3] (%2d:%3d -%3d):Atom number of contact protein atom 3\n",
     18+PAR.Nmax_cluster, 98+6*PAR.Nmax_cluster,103+6*PAR.Nmax_cluster);
 }

  /*** Write One-line Explanation for ATOM/HETATM lines ***/
  /*
  fprintf(fp,"REMARK                                                 Riacc|%s|Ratom|Riacc|co|pocke|",tFacStr);
  fprintf(fp,"REMARK                                                 %s|%s|Ratom|Riacc|co|pocke|",OccuStr,tFacStr);
  */
  fprintf(fp,"REMARK                                                 %s|%s|shAcc|Ratom|co|pocke|",OccuStr,tFacStr);
  if ((Out_pocketness_clus!='F') && (Out_pocketness_clus!='-')){
    for (c=1;c<=PAR.Nmax_cluster;++c){
      fprintf(fp,"pock%d|",c);
    }
  }

  an = Ahead->next;
  if ((an!=NULL) && (an->conatm1!=NULL) && (an->conatm2!=NULL) && (an->conatm3 != NULL)){
      fprintf(fp,"cAt1|cAt2|cAt3|");
  }

  fprintf(fp,"\n");

  /*** Write ATOM/HETATM ***/
  an = Ahead;

  while (an->next != NULL){
    an = an->next;
    if (an->AHtype == 'T'){
     if ((an->prev != Ahead)&&(an->prev!=NULL)&&(an->prev->AHtype != 'T')) fprintf(fp,"TER\n");
    }
    else{
      if ((an->prev != Ahead)&&(an->prev!=NULL)&&(an->AHtype != an->prev->AHtype)&&(an->prev->AHtype !='T')){
        fprintf(fp,"TER\n");
      }

      if (UseResidueBased== 'R'){
        Rinacc = an->res->Rinacc;
        shellAcc = an->res->shellAcc; 
        pocketness = an->res->pocketness; 
      }
      else{
        Rinacc = an->Rinacc;
        shellAcc = an->shellAcc; 
        pocketness = an->pocketness; 
      }
 
           if (tFacType == 'R'){ tFactor = Rinacc;}
      else if (tFacType == 'S'){ tFactor = 100.0*shellAcc;}
      else if (tFacType == 'P'){ tFactor = 100.0*pocketness;}
      else if (tFacType == 'Z'){ tFactor = 0.0;}
      else {tFactor = 0.0;}

           if (OccuType == 'R'){ Occup = Rinacc;}
      else if (OccuType == 'S'){ Occup = 100.0*shellAcc;}
      else if (OccuType == 'P'){ Occup = 100.0*pocketness;}
      else if (OccuType == 'Z'){ Occup = 0.0;}
      else {Occup = 0.0;}

           if (Type=='A'){ fprintf(fp,"ATOM  ");}
      else if (Type=='H'){ fprintf(fp,"HETATM");}
      else if (Type=='P'){ fprintf(fp,"HETATM");}
      else{
             if (an->AHtype=='A'){  fprintf(fp,"ATOM  ");}
        else if (an->AHtype=='H'){  fprintf(fp,"HETATM");}
        else{ fprintf(fp,"ATOM? ");}
      }

/*
    fprintf(fp,"%5s %4s %3s %c%5s   %8.3f%8.3f%8.3f%5.2f %6.2f",
         an->Anum,an->Atom,an->Resi,an->Chain,an->Rnum,
         an->Pos[0],an->Pos[1],an->Pos[2],an->R,tFactor);
 */
/*
    fprintf(fp,"%5s %4s %3s %c%5s   %8.3f%8.3f%8.3f%5.1f %6.2f",
         an->Anum,an->Atom,an->Resi,an->Chain,an->Rnum,
         an->Pos[0],an->Pos[1],an->Pos[2],100.0*an->shellAcc,tFactor);
      fprintf(fp,"%5s %4s %3s %c%5s   %8.3f%8.3f%8.3f%6.2f%6.2f",
         an->Anum,an->Atom,an->Resi,an->Chain,an->Rnum,
         an->Pos[0],an->Pos[1],an->Pos[2],Rinacc,tFactor);
 */

      fprintf(fp,"%5s %4s %3s %c%5s   %8.3f%8.3f%8.3f%6.2f%6.2f",
         an->Anum,an->Atom,an->Resi,an->Chain,an->Rnum,
         an->Pos[0],an->Pos[1],an->Pos[2],Occup,tFactor);

/*
    fprintf(fp,"%6.1f%6.2f  %1d%6.2f",100.0*shellAcc,Rinacc,an->contact,100.0*pocketness);
 */
     /*
      fprintf(fp,"%6.2f%6.2f  %1d%6.2f",an->R,Rinacc,an->contact,100.0*pocketness);
     */
      fprintf(fp,"%6.1f%6.2f  %1d%6.2f",100.0*shellAcc,an->R,an->contact,100.0*pocketness);
      
      if ((Out_pocketness_clus!='F') && (Out_pocketness_clus!='-')){
        for (c=1;c<=PAR.Nmax_cluster;++c) fprintf(fp,"%6.2f",100.0*an->pocketness_clus[c]);
       }

      if ((an->conatm1 !=NULL) && (an->conatm2 !=NULL) && (an->conatm3 != NULL)){
        fprintf(fp,"%5s%5s%5s",an->conatm1->Anum,an->conatm2->Anum,an->conatm3->Anum); 
      }
      fprintf(fp,"\n");
     } 

  } /* an */
  fprintf(fp,"TER\n");
  if (fp!=stdout) fclose(fp);

} /* end of Write_PDB_File_with_Multiscale_MolVol_and_Pocket() */
