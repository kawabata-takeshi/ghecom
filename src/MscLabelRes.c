/*

 <MscLabelRes.c>

 for labeling MolVol and Pocket values into focused atoms (residues). 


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
void Label_Multiscale_MolVol_or_Pocket_to_RESIDUEs_by_Shell_or_Inside_average();
void Label_Multiscale_Pocket_Cluster_to_RESIDUEs_by_Shell_or_Inside_average();
void Write_Residue_File_Assigned_Multiscale_MolVol_and_Pocket();
void Write_Residue_File_Assigned_Multiscale_MolVol_and_Pocket_in_PDB();








void Label_Multiscale_MolVol_or_Pocket_to_RESIDUEs_by_Shell_or_Inside_average(ProResHead,X,MS,Wshell,MolPockType, ShellOrInside)
  struct RESIDUE *ProResHead;
  /* Rinaccess will be written in tFactor of each atom. */
  struct CHAR3DMAP *X; 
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
  struct MULSC_SHELL_PRB *MS;
  float  Wshell;  /* Width of the shell (be added to protein atoms (shell radius)) */
  char   MolPockType;   /* 'M'olVol, 'P'ocket */
  char   ShellOrInside; /* take average in 'S'hell or 'I'nside */

{
 struct ATOM *an;
 struct RESIDUE *rn;
 float D[3],DD[3],ddis,RR,RRshell;
 int   minN[3],maxN[3],minNres[3],maxNres[3];
 int   i,x,y,z,k;
 int   NPshell,NPshell_withR, NPshell_no255, NPinside, NPinside_withR;
 float invRsum;
 int   Ncount[256];
 float Rmax, Rmax_plus_bin;
 struct CHAR3DMAP M;   /* temporary map */
 
 printf("#Label_Multiscale_MolVol_or_Pocket_to_RESIDUEs_by_Shell_or_Inside_average(Wshell %f ShellOrInside %c MolPockType %c)\n",Wshell, ShellOrInside, MolPockType);
 Rmax = MS->Rarray[MS->Nradius];
 Rmax_plus_bin = MS->Rarray[MS->Nradius] + (MS->Rarray[MS->Nradius] - MS->Rarray[MS->Nradius-1]);
 printf("#Rmax %f Rmax_plus_bin %f\n",Rmax,Rmax_plus_bin);
 Malloc_CHAR3DMAP(&M,X->N[0],X->N[1],X->N[2]);
 Initialize_CHAR3DMAP(&M);
 
 rn = ProResHead;

 while (rn->next != NULL){
   rn = rn->next; 
   for (k=0;k<256;++k){ Ncount[k] = 0;}
   NPshell = NPshell_withR = NPshell_no255 = NPinside =  NPinside_withR = 0;
 
   for (i=0;i<3;++i){
     maxNres[i] = 0; 
     minNres[i] = X->N[i];
   } 
   
   an = &(rn->Ahead);

   while (an->rnext != NULL){
     an = an->rnext;
     an->tFactor = 0.0;
     NPshell  = NPshell_withR = 0; 
     NPinside = NPinside_withR = 0; 

 /** (1) Make MAP 'M' 
        mask 1 for inside atom_sphere;
        mask 2 for inside shell_sphere;
     -->
       M[x][y][z] == 0     : void (outer space) 
       M[x][y][z] == 1 or 3: inside_residue 
       M[x][y][z] == 2     : accessible_shell 
  **/

     for (i=0;i<3;++i){ 
       minN[i] = (int)floor((an->Pos[i] - an->R - Wshell - X->OrigPos[i])/X->grid_width) - 1;
       if (minN[i]<0){ minN[i] = 0;}
       maxN[i] = (int)ceil ((an->Pos[i] + an->R + Wshell - X->OrigPos[i])/X->grid_width) + 1;
       if (maxN[i]>=X->N[i]){ maxN[i] = X->N[i]-1;}
       if (minN[i]<minNres[i]){ minNres[i] = minN[i];  }
       if (maxN[i]>maxNres[i]){ maxNres[i] = maxN[i];  }
     }

     RR       = an->R*an->R; 
     RRshell  = (an->R+Wshell)*(an->R+Wshell);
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
	     M.map[x][y][z] = M.map[x][y][z]|1;
	   }
           else if (ddis<=RRshell){
		   M.map[x][y][z] = M.map[x][y][z]|2;
	   }
         }
       }
     }

   } /* an */

   /** (2) Count Ncount[] **/
   for (x=minNres[0];x<=maxNres[0];++x){ 
     for (y=minNres[1];y<=maxNres[1];++y){ 
       for (z=minNres[2];z<=maxNres[2];++z){ 
         if ((M.map[x][y][z]&1)==1){
	   NPinside += 1; 
           if ((0<=X->map[x][y][z]) && (X->map[x][y][z]<=MS->Nradius)){
             if (ShellOrInside == 'I'){ 
	       Ncount[X->map[x][y][z]] += 1; 
	     }
	     NPinside_withR += 1; 
	   }
	 }

         if (((M.map[x][y][z]&1)!=1)&&((M.map[x][y][z]&2)==2)){
           NPshell += 1;
           if ((0<=X->map[x][y][z]) && (X->map[x][y][z]<=MS->Nradius)){
             if (ShellOrInside == 'S'){ 
	       Ncount[X->map[x][y][z]] += 1; 
	     }
	     NPshell_withR += 1;
           }
           if (X->map[x][y][z] != 255){
	     NPshell_no255 += 1;
           }
         }

       } 
     } 
   }
 


   /** (3) Cal averaged values **/
   invRsum = 0.0;
   /*** 'M'olVol :assign rn->Rinacc and rn->shellAcc  considering Ncount[0]) */
   if (MolPockType == 'M'){
     rn->shellAcc = 0.0;
     rn->Rinacc   = Rmax_plus_bin;
    
     if (NPshell>0){
       rn->shellAcc = (float)NPshell_no255/(float)NPshell;
     }

      for (k=1;k<=MS->Nradius;++k){
        if (Ncount[k]>0){ invRsum  += Ncount[k]*1.0/MS->Rarray[k];}
      }

      if (Ncount[0]>0){ invRsum  += Ncount[0]*1.0/Rmax_plus_bin;}

      if ((ShellOrInside == 'I')&&(NPinside_withR>0)){
        rn->Rinacc = NPinside_withR/invRsum;
      }
      else if ((ShellOrInside == 'S')&&(NPshell_withR>0)){
        rn->Rinacc = NPshell_withR/invRsum;
      }
   }



   /*** 'P'ocket : assign rn->pocketness (ignoring Ncount[0]) */
   else if (MolPockType == 'P'){
     rn->pocketness = 0.0;
     for (k=1;k<=MS->Nradius;++k){
       if (Ncount[k]>0){
         invRsum += (Ncount[k]*1.0/MS->Rarray[k]);
       }
     }
     if ((ShellOrInside == 'I') && ((NPinside_withR-Ncount[0])>0)){
       rn->pocketness = invRsum * MS->Rarray[1]/(NPinside_withR - Ncount[0]);
     }
     else if ((ShellOrInside == 'S')&&((NPshell_withR-Ncount[0])>0)){
       rn->pocketness = invRsum * MS->Rarray[1]/(NPshell_withR - Ncount[0]);
     }
   }




 /** (3) Re-initialize map M  **/
  for (x=minNres[0];x<=maxNres[0];++x){ 
    for (y=minNres[1];y<=maxNres[1];++y){ 
      for (z=minNres[2];z<=maxNres[2];++z){
        M.map[x][y][z] = 0; 
      } 
    } 
  }

} /* rn */

 Free_CHAR3DMAP(&M);
} /* end of Label_Multiscale_MolVol_or_Pocket_to_RESIDUEs_by_Shell_or_Inside_average() */






void Label_Multiscale_Pocket_Cluster_to_RESIDUEs_by_Shell_or_Inside_average(ProResHead,X,Z,MS,Wshell,ShellOrInside)
  struct RESIDUE *ProResHead;
  /* Rinaccess will be written in tFactor of each atom. */
  struct CHAR3DMAP *X; /* Map containing multiscale pocket */
   /* >> X << 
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

  struct CHAR3DMAP *Z;  /* Map containing the cluster number */
  /*
    Z: stores cluster label.  
            0 : not labeled.
        1..254: cluster label.
         255  : foreground space (VdW spheres) 
  */

  struct MULSC_SHELL_PRB *MS;
  float  Wshell;  /* Width of the shell (be added to protein atoms (shell radius)) */
  char   ShellOrInside; /* take average in 'S'hell or 'I'nside */
{
 struct ATOM *an;
 struct RESIDUE *rn;
 float D[3],DD[3],ddis,RR,RRshell;
 int   minN[3],maxN[3],minNres[3],maxNres[3];
 int   i,x,y,z,k,c;
 int   NPshell,NPshell_withR, NPshell_no255, NPinside, NPinside_withR;
 float invRsum;
 int   Ncluster_radius[MAX_CLUSTER_NUM][256];  /* count for index of radius */
 float pocketness_clus[MAX_CLUSTER_NUM],max_pocketness;

 struct CHAR3DMAP M;   /* temporary map */


 printf("#Label_Multiscale_Pocket_Cluster_to_RESIDUEs_by_Shell_or_Inside_average(Wshell %f ShellOrInside %c Nmax_cluster %d)\n",
		 Wshell, ShellOrInside,PAR.Nmax_cluster);
 
 Malloc_CHAR3DMAP(&M,X->N[0],X->N[1],X->N[2]);
 /* Initialize_CHAR3DMAP(M); : The bug M->&M was fixed in 2025/09/16 */
 Initialize_CHAR3DMAP(&M);
 
 rn = ProResHead;

 while (rn->next != NULL){
   rn = rn->next; 
   for (c=0;c<=PAR.Nmax_cluster;++c){
     for (k=0;k<256;++k){ 
       Ncluster_radius[c][k] = 0;
     }
   }

   NPshell = NPshell_withR   = 0;
   NPinside = NPinside_withR = 0;
 
   for (i=0;i<3;++i) {maxNres[i] = 0; minNres[i] = X->N[i];} 
   
   an = &(rn->Ahead);

   while (an->rnext != NULL){
     an = an->rnext;
     an->tFactor = 0.0;
     NPshell = NPshell_withR = 0; 

 /** (1) Make MAP 'M' 
        mask 1 for inside atom_sphere;
        mask 2 for inside shell_sphere;
     -->
       M[x][y][z] == 0     : void (outer space) 
       M[x][y][z] == 1 or 3: inside_residue 
       M[x][y][z] == 2     : accessible_shell 
  **/


     for (i=0;i<3;++i){  
        minN[i] = (int)floor((an->Pos[i] - an->R - Wshell - X->OrigPos[i])/X->grid_width) - 1;
        if (minN[i]<0){ minN[i] = 0;}
        maxN[i] = (int)ceil ((an->Pos[i] + an->R + Wshell - X->OrigPos[i])/X->grid_width) + 1;
        if (maxN[i]>=X->N[i]){ maxN[i] = X->N[i]-1;}
        if (minN[i]<minNres[i]){ minNres[i] = minN[i];}
        if (maxN[i]>maxNres[i]){ maxNres[i] = maxN[i];}
     }

     RR       = an->R*an->R; 
     RRshell  = (an->R+Wshell)*(an->R+Wshell);

     for (x=minN[0];x<=maxN[0];++x){ 
       D[0] = X->OrigPos[0] + X->grid_width * x - an->Pos[0];
       DD[0] = D[0]*D[0];
       for (y=minN[1];y<=maxN[1];++y){
         D[1] = X->OrigPos[1] + X->grid_width * y - an->Pos[1];
         DD[1] = D[1]*D[1];
         for (z=minN[2];z<=maxN[2];++z){
            D[2] = X->OrigPos[2] + X->grid_width * z - an->Pos[2];
            ddis = DD[0] + DD[1] + D[2]*D[2];
                if (ddis<=RR){       M.map[x][y][z] = M.map[x][y][z]|1;}
            else if (ddis<=RRshell){ M.map[x][y][z] = M.map[x][y][z]|2;}
         } 
       } 
     }

   } /* an */

   /** (2) Count Ncluster_radius[] **/
   for (x=minNres[0];x<=maxNres[0];++x){ 
     for (y=minNres[1];y<=maxNres[1];++y){ 
       for (z=minNres[2];z<=maxNres[2];++z){ 


/*
         if ((M->map[x][y][z]&1)==1){
 	   ++NPinside; 
 	}
        if (((M->map[x][y][z]&1)!=1)&&((M->map[x][y][z]&2)==2)){
          ++NPshell;
          if ((Z->map[x][y][z]>0)&&(Z->map[x][y][z]<=PAR.Nmax_cluster)){
   	    Ncluster_radius[Z->map[x][y][z]][X->map[x][y][z]] += 1;  
	  }

          if (X->map[x][y][z]!=255) ++NPshell_access;
        }

*/
         if ((M.map[x][y][z]&1)==1){
	   NPinside += 1; 
           if ((1<=X->map[x][y][z]) && (X->map[x][y][z]<=MS->Nradius)&&(Z->map[x][y][z]>0)&&(Z->map[x][y][z]<=PAR.Nmax_cluster)){
             if (ShellOrInside == 'I'){ 
   	       Ncluster_radius[Z->map[x][y][z]][X->map[x][y][z]] += 1;  
	     }
	     NPinside_withR += 1; 
	   }
	 }


         if (((M.map[x][y][z]&1)!=1)&&((M.map[x][y][z]&2)==2)){
           NPshell += 1;
           if ((1<=X->map[x][y][z]) && (X->map[x][y][z]<=MS->Nradius)&&(Z->map[x][y][z]>0)&&(Z->map[x][y][z]<=PAR.Nmax_cluster)){
             if (ShellOrInside == 'S'){ 
   	       Ncluster_radius[Z->map[x][y][z]][X->map[x][y][z]] += 1;  
	     }
	     NPshell_withR += 1;
           }
           if (X->map[x][y][z] != 255){
	     NPshell_no255 += 1;
           }
         }
      }
    } 
  } 
 
 /*
    for (c=1;c<=PAR.Nmax_cluster;++c){
      rn->pocketness_clus[c] = 0.0;
      invRsum = 0.0;
      for (k=1;k<255;++k){
        if (Ncluster_radius[c][k]>0){
	  invRsum += (Ncluster_radius[c][k]*1.0/MS->Rarray[k]);
	}
      }
      if (NPshell>0){
       rn->pocketness_clus[c] = invRsum * MS->Rarray[1]/NPshell;
      }
    } 
 */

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
      }

      if (c<=PAR.Nmax_cluster){
          rn->pocketness_clus[c] = pocketness_clus[c];
      }
      if (pocketness_clus[c]>max_pocketness){
        rn->cluster_num = c;
        max_pocketness = pocketness_clus[c];
      }
    }

/*
    for (c=1;c<=PAR.Nmax_cluster;++c){
      printf("rn %s %s c %d pocketness_clus %f\n", rn->Rnum, rn->Resi, c,rn->pocketness_clus[c]); 
    }
    printf("\n");
 */

 /** (3) Re-initialize map M  **/
  for (x=minNres[0];x<=maxNres[0];++x){ 
    for (y=minNres[1];y<=maxNres[1];++y){ 
      for (z=minNres[2];z<=maxNres[2];++z){
        M.map[x][y][z] = 0; 
      } 
    } 
  } 

} /* rn */

 Free_CHAR3DMAP(&M);
} /* end of Label_Multiscale_Pocket_Cluster_to_RESIDUEs_Inside_or_Shell() */








void Write_Residue_File_Assigned_Multiscale_MolVol_and_Pocket(fname,Rhead,MS,Out_pocketness_clus,title,CommentHead)
  char *fname;
  struct RESIDUE *Rhead;
  struct MULSC_SHELL_PRB *MS;
  char   Out_pocketness_clus; /* 'T','S':output pocketness_clus, '-' or 'F': not output pocket_clus */
  char   *title;
  struct STRING_NODE *CommentHead;
{
   FILE *fp;
   struct RESIDUE *rn;
   int r,c;
   char core[MAX_FILE_NAME],buff[MAX_FILE_NAME],buff2[MAX_FILE_NAME],chain;
   struct STRING_NODE *sn;
   float Rmax_plus_bin,invRmax_plus_bin;
                                                                                                                           
  printf("#Write_Residue_File_Assigned_Multiscale_Value() -> \"%s\"\n",fname);
  Rmax_plus_bin = MS->Rarray[MS->Nradius] + (MS->Rarray[MS->Nradius] - MS->Rarray[MS->Nradius-1]);
  invRmax_plus_bin = 1.0/Rmax_plus_bin;
  
  if (fname[0]=='-'){ 
 	 fp = stdout;
  }
  else{
    fp = fopen(fname,"w");
    if (fp==NULL) { printf("#ERROR:Can't write to \"%s\"\n",fname); exit(1);}
  }
  
  Find_Filename_Core(core,fname);
  Get_Part_Of_Line(buff,fname,0,40);
  Get_Part_Of_Line(buff2,core,0,9);
  if (title[0]!='\0') fprintf(fp,"#TITLE   %s\n",title);
  fprintf(fp,"#OUTPUTFILENAME    %s\n",fname);
  fprintf(fp,"#DATE    %s\n",Get_Date_String());
  if (PAR.COMMAND[0] != '\0') fprintf(fp,"#COMMAND %s\n",PAR.COMMAND);
 sn = CommentHead;
  while (sn->next != NULL){ 
    sn = sn->next;
    fprintf(fp,"#COMMENT %s\n",sn->line); }
  /*** Write MultiScale Probe information ***/
  fprintf(fp,"#MULSC_PROBE: NRADIUS %d\n",MS->Nradius);
  for (r=1;r<=MS->Nradius;++r){ 
     fprintf(fp,"#MULSC_PROBE: RADIUS %3d th %6.3f Ang %6.3f 1/Ang \n",
       r,MS->Rarray[r],1.0/MS->Rarray[r]); 
  }
  fprintf(fp,"#OUTSIDE_OF_MAX_RADIUS      %6.3f Ang %6.3f 1/Ang \n",Rmax_plus_bin,invRmax_plus_bin);
    
  fprintf(fp,"#COLUMN  1|RNUM+iCode        |Residue Number + iCode\n");
  fprintf(fp,"#COLUMN  2|CHAIN             |Chain Identifier\n");
  fprintf(fp,"#COLUMN  3|RES               |Three-letter residue name\n");
  fprintf(fp,"#COLUMN  4|shellAcc          |shell accessibility (%%)\n");
  fprintf(fp,"#COLUMN  5|Rinacc            |averaged Rinaccess (A)\n");
  fprintf(fp,"#COLUMN  6|Natom             |Number of atoms\n");
  fprintf(fp,"#COLUMN  7|Natom_contact     |Number of contacting atoms with ligand\n");
  fprintf(fp,"#COLUMN  8|pocketness        |sum of 1/[Rpocket] /(1/[Rmin]*[vol of shell]) (%%)\n");
  if ((Out_pocketness_clus!='F') && (Out_pocketness_clus!='-')){ 
    for (c=1;c<=PAR.Nmax_cluster;++c) 
    fprintf(fp,"#COLUMN %2d|pocketness_clus %d |sum of 1/[Rpocket_for_pocketcluster %d] /(1/[Rmin]*[vol of shell]) (%%)\n",c+8,c,c);
  }
 
  /*** Write ATOM/HETATM ***/
  rn = Rhead;
  while (rn->next!=NULL){
    rn = rn->next;
    chain = rn->Chain;
    if (chain == ' '){ chain = '-';}
     /* iCode was added (2024/02/20) */

    fprintf(fp,"%s%c %c %s %6.2f %6.3f %2d %2d %6.2f",
      rn->Rnum,rn->iCode,chain,rn->Resi,100.0*rn->shellAcc,rn->Rinacc,rn->Natom,rn->Natom_contact,100.0*rn->pocketness);
   
    if ((Out_pocketness_clus!='F') && (Out_pocketness_clus!='-')){ 
      for (c=1;c<=PAR.Nmax_cluster;++c) fprintf(fp," %6.2f",100.0*rn->pocketness_clus[c]);  
    }
    fprintf(fp,"\n");
  }
  
  if (fp!=stdout) fclose(fp);
                                                                                                                          
} /* end of Write_Residue_File_Assigned_Multiscale_MolVol_and_Pocket() */



void Write_Residue_File_Assigned_Multiscale_MolVol_and_Pocket_in_PDB(fname,Rhead,MS,Out_pocketness_clus,title,CommentHead)
  char *fname;
  struct RESIDUE *Rhead;
  struct MULSC_SHELL_PRB *MS;
  char   Out_pocketness_clus; /* 'T','S':output pocketness_clus, '-' or 'F': not output pocket_clus */
  char   *title;
  struct STRING_NODE *CommentHead;
{
  FILE *fp;
  struct RESIDUE *rn;
  struct ATOM *atm;
  int r,c;
  char core[MAX_FILE_NAME],buff[MAX_FILE_NAME],buff2[MAX_FILE_NAME],chain;
  struct STRING_NODE *sn;
  float Rmax_plus_bin,invRmax_plus_bin;
                                                                                                                           
  printf("#Write_Residue_File_Assigned_Multiscale_Value_in_PDB() -> \"%s\"\n",fname);
  Rmax_plus_bin = MS->Rarray[MS->Nradius] + (MS->Rarray[MS->Nradius] - MS->Rarray[MS->Nradius-1]);
  invRmax_plus_bin = 1.0/Rmax_plus_bin;
  
  if (fname[0]=='-'){ 
 	 fp = stdout;
  }
  else{
    fp = fopen(fname,"w");
    if (fp==NULL) { printf("#ERROR:Can't write to \"%s\"\n",fname); exit(1);}
  }
  
  Find_Filename_Core(core,fname);
  Get_Part_Of_Line(buff,fname,0,40);
  Get_Part_Of_Line(buff2,core,0,9);
  if (title[0]!='\0') fprintf(fp,"#TITLE   %s\n",title);
  fprintf(fp,"#OUTPUTFILENAME    %s\n",fname);
  fprintf(fp,"#DATE    %s\n",Get_Date_String());
  if (PAR.COMMAND[0] != '\0'){ fprintf(fp,"#COMMAND %s\n",PAR.COMMAND);}
  sn = CommentHead;
  while (sn->next != NULL){ 
    sn = sn->next;
    fprintf(fp,"#COMMENT %s\n",sn->line); }
  /*** Write MultiScale Probe information ***/
  fprintf(fp,"#MULSC_PROBE: NRADIUS %d\n",MS->Nradius);
  for (r=1;r<=MS->Nradius;++r){ 
     fprintf(fp,"#MULSC_PROBE: RADIUS %3d th %6.3f Ang %6.3f 1/Ang \n",
       r,MS->Rarray[r],1.0/MS->Rarray[r]); 
  }
  fprintf(fp,"#OUTSIDE_OF_MAX_RADIUS      %6.3f Ang %6.3f 1/Ang \n",Rmax_plus_bin,invRmax_plus_bin);
    
  fprintf(fp,"#COLUMN  1|RNUM+iCode        |Residue Number + iCode\n");
  fprintf(fp,"#COLUMN  2|CHAIN             |Chain Identifier\n");
  fprintf(fp,"#COLUMN  3|RES               |Three-letter residue name\n");
  fprintf(fp,"#COLUMN  4|shellAcc          |shell accessibility (%%)\n");
  fprintf(fp,"#COLUMN  5|Rinacc            |averaged Rinaccess (A)\n");
  fprintf(fp,"#COLUMN  6|Natom             |Number of atoms\n");
  fprintf(fp,"#COLUMN  7|Natom_contact     |Number of contacting atoms with ligand\n");
  fprintf(fp,"#COLUMN  8|pocketness        |sum of 1/[Rpocket] /(1/[Rmin]*[vol of shell]) (%%)\n");

  fprintf(fp,"REMARK  x        | 31- 38|COGx |X-coordinate of the Center of Gravity of the residue [angstrom]\n");
  fprintf(fp,"REMARK  y        | 39- 46|COGy |Y-coordinate of the Center of Gravity of the residue [angstrom]\n");
  fprintf(fp,"REMARK  z        | 41- 54|COGz |Z-coordinate of the Center of Gravity of the residue [angstrom]\n");
  fprintf(fp,"REMARK  Occupancy| 55- 60|Riacc|averaged Rinaccess (angstrom)\n");
  fprintf(fp,"REMARK  tFactor  | 61- 66|pocke|pocketness. sum of 1/[Rpocket] /(1/[Rmin]*[vol of shell]) (%%)\n");
  fprintf(fp,"REMARK           | 67- 72|shAcc|shell accessibility(%%)\n");
  fprintf(fp,"REMARK           | 67- 72|Riacc|averaged Rinaccess (angstrom)\n");
  fprintf(fp,"REMARK           | 73- 78|Natom|Number of atoms\n");
  fprintf(fp,"REMARK           | 79- 84|Ncont|Number of contacting atoms with ligand\n");
  if ((Out_pocketness_clus!='F') && (Out_pocketness_clus!='-')){ 
    for (c=1;c<=PAR.Nmax_cluster;++c){
      fprintf(fp,"REMARK           |%3d-%3d|pock%d|pocketness of cluster_%d (%%)\n",85+6*(c-1),90+6*(c-1),c,c);
    }
  }
  /*
  fprintf(fp,"REMARK                            COGx    COGy    COGz|shAcc|pocke|Riacc|Natom|Ncont|pock1|pock2|pock3|pock4|pock5|\n");
  */ 
  fprintf(fp,"REMARK                            COGx    COGy    COGz|Riacc|pocke|shAcc|Natom|Ncont|");
  if ((Out_pocketness_clus!='F') && (Out_pocketness_clus!='-')){ 
    for (c=1;c<=PAR.Nmax_cluster;++c){ fprintf(fp,"pock%d|",c); }
  }
  fprintf(fp,"\n");

  /*** Write ATOM/HETATM ***/
  rn = Rhead;
  while (rn->next!=NULL){
    rn = rn->next;
    chain = rn->Chain;
    if (chain == ' '){ chain = '-';}
      /*
      natom += 1;
      fprintf(fp,"ATOM  %5d %4s %3s %c%4s%c   %8.3f%8.3f%8.3f",
         natom, " CA ", rn->Resi, rn->Chain, rn->Rnum, rn->iCode,rn->Pos[0], rn->Pos[1], rn->Pos[2]);
      fprintf(fp,"%6.2f%6.2f",rn->Rinacc,100.0*rn->pocketness);
      fprintf(fp,"%6.2f%6d%6d",100.0*rn->shellAcc,rn->Natom,rn->Natom_contact);

     if ((Out_pocketness_clus!='F') && (Out_pocketness_clus!='-')){ 
       for (c=1;c<=PAR.Nmax_cluster;++c){ 
         fprintf(fp,"%6.2f",100.0*rn->pocketness_clus[c]);  
       }
     }
     fprintf(fp,"\n");
     */
     atm = &(rn->Ahead);
     while (atm->rnext != NULL){
       atm = atm->rnext;
       fprintf(fp,"ATOM %s %4s %3s %c%4s%c   %8.3f%8.3f%8.3f",
         atm->Anum, atm->Atom, atm->Resi, atm->Chain, atm->Rnum, atm->iCode,atm->Pos[0], atm->Pos[1], atm->Pos[2]);
       fprintf(fp,"%6.2f%6.2f",rn->Rinacc,100.0*rn->pocketness);
       fprintf(fp,"%6.2f%6d%6d",100.0*rn->shellAcc,rn->Natom,rn->Natom_contact);
       if ((Out_pocketness_clus!='F') && (Out_pocketness_clus!='-')){ 
         for (c=1;c<=PAR.Nmax_cluster;++c){ 
           fprintf(fp,"%6.2f",100.0*rn->pocketness_clus[c]);  
         }
       }
       fprintf(fp,"\n");
     } 
  }
  
  if (fp!=stdout){
      fclose(fp);
  }                                                                                                                  
} /* end of Write_Residue_File_Assigned_Multiscale_MolVol_and_Pocket_in_PDB() */

