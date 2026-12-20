/*

 <ShortestPath.c>

  To calcualte the shortest path from the given start to the end voxel.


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
#include "PdbIO.h"
#include "Radius.h"
#include "Grid3D.h"
#include "VecFunc.h"
#include "Jacobi3.h"

/*** FUNCTIONS (GLOBAL) ***/
void cal_shortest_path_in_3DMAP_by_BFS();
void cal_shortest_path_in_3DMAP_by_Dijkstra();
void cal_M_PCAvar_and_PCaxis_for_CHAR3DMAP();
void setup_start_end_points_for_CHAR3DMAP();


/*** FUNCTIONS (LOCAL) ***/
static void put_QUEUE();
static int get_QUEUE();
static void init_QUEUE();
static int empty_QUEUE();
static int Nstore_QUEUE();
static void show_QUEUE();

static int index_from_xyz();
static void index_to_xyz();
static int count_CHAR3DMAP();
static void set_one_Amap_with_bitmask_Bmap_CHAR3DMAP();
static int get_voxel_in_CHAR3DMAP_with_min_FLOAT3DMAP();

static void Setup_PCvar_and_PCaxis();
static void Cross_Prod3D_double();
static double Dot_Prod3D_double();
static void t_u1_u2_for_line_g_v_on_face_n_f();

/*** VARIABLES FOR QUEUE (LOCAL) ***/
static int MAX_QUEUE;
static int *QUEUE; /* malloc later. QUEUE[MAX_QUEUE+1]; */
static int Qhead, Qtail;



static void put_QUEUE(v)
  int v;
{
   QUEUE[Qtail++] = v;
   if (Qtail > MAX_QUEUE){
     show_QUEUE();
     printf("#ERROR(put_QUEUE):MAX_QUEUE %d is over\n",Qtail); exit(1); 
     Qtail = 0;
   }
}


static int get_QUEUE()
{
  int t;
  t = QUEUE[Qhead++];
  if (Qhead > MAX_QUEUE){
     /* printf("#ERROR(get_QUEUE):MAX_QUEUE %d is over\n",Qhead); exit(1); */
     Qhead = 0;
  }
  return(t);
}


static void init_QUEUE()
{
  Qhead = 0;
  Qtail = 0;
}

static int empty_QUEUE()
{
  return(Qhead == Qtail);
}


static int Nstore_QUEUE()
{
  return(Qtail-Qhead);
}


static void show_QUEUE()
{
  int i;

  printf("#Qhead %d Qtail %d Nstore %d:",Qhead,Qtail,Nstore_QUEUE());
  for (i=Qhead;i<Qtail;++i){
    printf(" [%d]:%d",i,QUEUE[i]);
  }
  printf("\n");
}






static int index_from_xyz(x,y,z,N)
  int x,y,z;  /* (input) */
  int N[3];   /* (input) */
{
  if ((x<0)||(x>=N[0])||(y<0)||(y>=N[1])||(z<0)||(z>=N[2])){
    printf("#ERROR(index_from_xyz): xyz is out of the range %d/%d %d/%d %d/%d\n",x,N[0],y,N[1],z,N[2]);
    exit(1); 
  }
  return(N[1]*N[2]*x + N[2]*y +z);
}

static void index_to_xyz(index, N, x,y,z)
  int index;       /* (input) */
  int N[3];        /* (input) */
  int *x, *y, *z;  /* (to be modified ) */
{
  /*
  *x = index / (N[0]*N[1]);
  *y = (index - N[0]*N[1]*(*x)) / N[1];
  *z = index - N[0]*N[1]*(*x) - N[1] * (*y);
  */
  *x = index/(N[1]*N[2]);
  *y = (index/N[2])%N[1];
  *z = index % N[2];

  if ((*x<0)||(*x>=N[0])|| (*y<0)||(*y>=N[1])|| (*z<0)||(*z>=N[2])){
    printf("#ERROR(index_to_xyz): index %d is out of the range %d/%d %d/%d %d/%d\n",index,*x,N[0],*y,N[1],*z,N[2]);
    exit(1); 
  }
}



static void my_index_to_xyz(index, N, x,y,z)
  int index;       /* (input) */
  int N[3];        /* (input) */
  int *x, *y, *z;  /* (to be modified ) */
{
  printf("my_index_to_xyz():index %d N %d %d %d\n",index,N[0],N[1],N[2]);
  printf("x %d\n", index/(N[0]*N[1]));
  *x = index / (N[0]*N[1]);
  *y = (index - N[0]*N[1]*(*x)) / N[1];
  *z = index - N[0]*N[1]*(*x) - N[1] * (*y);
  if ((*x<0)||(*x>=N[0])|| (*y<0)||(*y>=N[1])|| (*z<0)||(*z>=N[2])){
    printf("#ERROR(index_to_xyz): index %d is out of the range %d/%d %d/%d %d/%d\n",index,*x,N[0],*y,N[1],*z,N[2]);
    exit(1); 
  }
}


int count_CHAR3DMAP(X, val)
  struct CHAR3DMAP *X;
  char   val;
{
  int x,y,z,n;
  n = 0;
  for (x=0;x<X->N[0];++x){
    for (y=0;y<X->N[1];++y){
      for (z=0;z<X->N[2];++z){
        if (X->map[x][y][z] == val){
           n += 1;
	}
      }
    }
  }
  return(n);
} /* end of count_CHAR3DMAP() */

void set_one_Amap_with_bitmask_Bmap_CHAR3DMAP(Amap, Bmap, tar_bitmask)
  struct CHAR3DMAP  *Amap;  /* (to be modified) */
  struct CHAR3DMAP  *Bmap;  /* (input) */
  unsigned char tar_bitmask; /* (input) target (foreground) bitmask (1 or 2 or 4 or 8 or ... or 128)*/
{
  int x,y,z;

  for (x=0;x<Amap->N[0];++x){
    for (y=0;y<Amap->N[1];++y){
      for (z=0;z<Amap->N[2];++z){
       if ((Bmap->map[x][y][z]&tar_bitmask) == tar_bitmask){
            Amap->map[x][y][z] = 1;
	}
      }
    }
  }
} /* end of set_one_Amap_with_bitmask_Bmap_CHAR3DMAP() */


int get_voxel_in_CHAR3DMAP_with_min_FLOAT3DMAP(Cmap,Vmap, vmin, xmin,ymin,zmin)
  struct CHAR3DMAP  *Cmap;  /* (input) */
  struct FLOAT3DMAP *Vmap;  /* (input) */
  float  *vmin;             /* (to be modified) */
  int    *xmin, *ymin, *zmin;  /* (to be modified) */
{
  int x,y,z;

  *vmin = -1.0; 
  *xmin = *ymin = *zmin = -1;

  for (x=0;x<Cmap->N[0];++x){
    for (y=0;y<Cmap->N[1];++y){
      for (z=0;z<Cmap->N[2];++z){
        if (Cmap->map[x][y][z] == 1){
          if ((Vmap->map[x][y][z]>=0.0) && ((*vmin<0.0)||(Vmap->map[x][y][z] < *vmin))){
            *vmin = Vmap->map[x][y][z];
            *xmin = x;
            *ymin = y;
            *zmin = z;
          }
	}
      }
    }
  }
  return(1);
  /* printf("#vmin %f xyzmin %d %d %d\n",*vmin, *xmin, *ymin, *zmin); */
} /* end of get_voxel_in_CHAR3DMAP_with_min_FLOAT3DMAP() */



void cal_shortest_path_in_3DMAP_by_BFS(Xmap,tar_bitmask,res_bitmask,sta_vox, end_vox)
  struct CHAR3DMAP *Xmap;    /* (input; to be modified ) target 3D map */
  unsigned char tar_bitmask; /* (input) target (foreground) bitmask (1 or 2 or 4 or 8 or ... or 128)*/
  unsigned char res_bitmask; /* (input) result bitmask (1 or 2 or 4 or 8 or ... or 128)*/
  int    sta_vox[3];         /* (input) start voxel int coordinate */
  int    end_vox[3];         /* (input) start voxel int coordinate */
{
 struct FLOAT3DMAP  DisMap;     /* shortest distance from the sta_vox */
 struct CHAR3DMAP   PrevoxMap;  /* Previous voxel neighbor_type(n:0,1,..,NNeighbor-1) for the defined shortest path */
 int x,y,z, index, n, xx,yy,zz, index_nei, x0,y0,z0;
 int Nforeground, Nsetdis,Nround;
 char end;
 float dlen[26], Dis_neighbor;
 const int dx26[26] = {-1, 1, 0, 0, 0, 0,  1, 1,-1,-1, 0, 0, 0, 0, 1, 1,-1,-1,  1, 1, 1, 1,-1,-1,-1,-1}; 
 const int dy26[26] = { 0, 0,-1, 1, 0, 0,  1,-1, 1,-1, 1, 1,-1,-1, 0, 0, 0, 0,  1, 1,-1,-1, 1, 1,-1,-1}; 
 const int dz26[26] = { 0, 0, 0, 0,-1, 1,  0, 0, 0, 0, 1,-1, 1,-1, 1,-1, 1,-1,  1,-1, 1,-1, 1,-1, 1,-1}; 

 for (n=0;n<26;++n){
   dlen[n] = sqrt((float)(dx26[n]*dx26[n] + dy26[n]*dy26[n] + dz26[n]*dz26[n]));
   /* printf("#n %d dxyz %d %d %d len %f\n",n,dx26[n],dy26[n],dz26[n],dlen[n]);  */
 } 

 printf("#cal_shortest_path_in_3DMAP_by_BFS(Xmap,tar_bitmask %d sta %d %d %d end %d %d %d NeighborNum %d)\n",
		 tar_bitmask, sta_vox[0], sta_vox[1], sta_vox[2], end_vox[0], end_vox[1], end_vox[2], PAR.CHNeighborNum);

 MAX_QUEUE = Xmap->N[0]*Xmap->N[1]*Xmap->N[2] + 1;
 printf("#MAX_QUEUE %d\n", MAX_QUEUE);
 MAX_QUEUE = Xmap->N[0]*Xmap->N[1]*Xmap->N[2]*PAR.CHNeighborNum + 1;
 printf("#MAX_QUEUE %d\n", MAX_QUEUE);
 QUEUE = (int *)malloc(sizeof(int)*MAX_QUEUE);

 /*
 x = 12; y = 34; z = 43;
 index = index_from_xyz(x,y,z,Xmap->N);
 printf("xyz %d %d %d -> index %d\n",x,y,z,index);
 index_to_xyz(index, Xmap->N,&x,&y,&z);
 printf("index %d --> xyz %d %d %d\n",index, x,y,z);
 x = 85; y = 0; z = 113;
 index = index_from_xyz(x,y,z,Xmap->N);
 printf("xyz %d %d %d -> index %d\n",x,y,z,index);
 index_to_xyz(index, Xmap->N,&x,&y,&z);
 printf("index %d --> xyz %d %d %d\n",index, x,y,z);

 index = 700000;
 index_to_xyz(index, Xmap->N,&x,&y,&z);
 printf("index %d --> xyz %d %d %d\n",index, x,y,z);
 */

 Malloc_FLOAT3DMAP(&DisMap, Xmap->N[0], Xmap->N[1], Xmap->N[2]);
 Malloc_CHAR3DMAP(&PrevoxMap, Xmap->N[0], Xmap->N[1], Xmap->N[2]);

 Assign_value_FLOAT3DMAP(&DisMap,-1.0);
 Assign_value_CHAR3DMAP(&PrevoxMap, (char)(PAR.CHNeighborNum));

 /** [1] Forward step **/
 printf("#/** [1] Forward step **/\n");
 init_QUEUE();
 x = sta_vox[0]; y = sta_vox[1]; z = sta_vox[2];
 index = index_from_xyz(x,y,z,Xmap->N);
 DisMap.map[x][y][z]    = 0; 
 PrevoxMap.map[x][y][z] = 0; 
 
 printf("#empty_QUEUE:%d\n",empty_QUEUE());
 put_QUEUE(index);
 show_QUEUE();
 printf("#empty_QUEUE:%d\n",empty_QUEUE());
 Nround = 0;
 while (empty_QUEUE()==0){
   index = get_QUEUE();
   index_to_xyz(index, Xmap->N,&x,&y,&z);
   if ((x>=0)&&(x<Xmap->N[0])&&(y>=0)&&(y<Xmap->N[1])&&(z>=0)&&(z<Xmap->N[2])){
     if ((Xmap->map[x][y][z]&tar_bitmask) == tar_bitmask){
       for (n=0;n<PAR.CHNeighborNum;++n){
         xx = x + dx26[n];
         yy = y + dy26[n];
         zz = z + dz26[n];
         if ((xx>=0)&&(xx<Xmap->N[0])&&(yy>=0)&&(yy<Xmap->N[1])&&(zz>=0)&&(zz<Xmap->N[2])){
           if ((Xmap->map[xx][yy][zz]&tar_bitmask) == tar_bitmask){
	     Dis_neighbor =  DisMap.map[x][y][z] + dlen[n];  
	     if ( (DisMap.map[xx][yy][zz] < 0) || (Dis_neighbor < DisMap.map[xx][yy][zz])) { 
               index_nei = index_from_xyz(xx,yy,zz,Xmap->N);
              /* DisMap.map[xx][yy][zz]   =  DisMap.map[x][y][z] + 1;   */
               DisMap.map[xx][yy][zz]   =  Dis_neighbor;
               PrevoxMap.map[xx][yy][zz] =  (char)n;
               /*
               printf("#n %d xyz %d %d %d xx_yy_zz %d %d %d DisMap %f \n",n,x,y,z,xx,yy,zz,DisMap.map[xx][yy][zz]);
               if (index_nei == 813560){
                 printf("#n %d xyz %d %d %d xx_yy_zz %d %d %d DisMap %f index_nei %d\n",n,x,y,z,xx,yy,zz,DisMap.map[xx][yy][zz],index_nei);
                 my_index_to_xyz(index_nei, Xmap->N,&x0,&y0,&z0);
                 printf("#index_to_xyz(index, Xmap->N,&x0,&y0,&z0) %d --> %d %d %d\n",index_nei, x0, y0, z0);
	       }
               */
               put_QUEUE(index_nei);
               /* show_QUEUE(); */
             }
           }
         } 
       }
     } 
   } 
   Nround += 1;
 }
 printf("#N012 %d\n",Xmap->N[0]*Xmap->N[1]*Xmap->N[2]);
 printf("#Nround %d\n",Nround);
 
 /** [1b] Checking **/
 printf("#/** [1b] Checking **/\n");
 Nforeground = 0;
 Nsetdis     = 0;
 for (x=0;x<Xmap->N[0];++x){
   for (y=0;y<Xmap->N[1];++y){
     for (z=0;z<Xmap->N[2];++z){
       if ((Xmap->map[x][y][z]&tar_bitmask) == tar_bitmask){
          Nforeground += 1; 
       }
       if (DisMap.map[x][y][z]>=0){
          Nsetdis += 1; 
       }
       if (((Xmap->map[x][y][z]&tar_bitmask) == tar_bitmask)&&(DisMap.map[x][y][z]<0)){
        /*
         printf("FAIL_SETDIS xyz %d %d %d Xmap %d DisMap %f\n",x,y,z,
			 Xmap->map[x][y][z]&tar_bitmask,DisMap.map[x][y][z]);
         */
         for (n=0;n<PAR.CHNeighborNum;++n){
           xx = x + dx26[n];
           yy = y + dy26[n];
           zz = z + dz26[n];
           if ((xx>=0)&&(xx<Xmap->N[0])&&(yy>=0)&&(yy<Xmap->N[1])&&(zz>=0)&&(zz<Xmap->N[2])){
        /*
             printf("FAIL_SETDIS_NEIGHBOR xxyyzz %d %d %d Xmap %d DisMap %f\n",xx,yy,zz,
	  		 Xmap->map[xx][yy][zz]&tar_bitmask,DisMap.map[xx][yy][zz]);
         */
           }  
         }
       }  
     }
   }
 }
 printf("#Nforeground %d Nsetdis %d\n",Nforeground,Nsetdis);

 x = end_vox[0]; y = end_vox[1]; z = end_vox[2];
 printf("#end_vox xyz %d %d %d Xmap %d DisMap %f\n",x,y,z,
           Xmap->map[x][y][z]&tar_bitmask,DisMap.map[x][y][z]);

 /** [2] Backtracking **/
 printf("#** [2] Backtracking **#\n");
 x = end_vox[0]; y = end_vox[1]; z = end_vox[2];
 printf("#end_vox xyz %d %d %d Xmap %d DisMap %f\n",x,y,z,
           Xmap->map[x][y][z]&tar_bitmask,DisMap.map[x][y][z]);
  end = 0;
  while (end == 0){

    n = PrevoxMap.map[x][y][z];
    if (((Xmap->map[x][y][z]&tar_bitmask) == tar_bitmask)&&(DisMap.map[x][y][z]>=0)&&(0<=n)&&(n<PAR.CHNeighborNum)){
      xx = x - dx26[n];
      yy = y - dy26[n];
      zz = z - dz26[n];
      if ((xx>=0)&&(xx<Xmap->N[0])&&(yy>=0)&&(yy<Xmap->N[1])&&(zz>=0)&&(zz<Xmap->N[2])){
        Xmap->map[xx][yy][zz] =  Xmap->map[xx][yy][zz]|res_bitmask;
        /* printf("n %d xxyyzz %d %d %d Xmap %d DisMap %f\n",n,xx,yy,zz,
           Xmap->map[xx][yy][zz]&tar_bitmask,DisMap.map[xx][yy][zz]); */
        x = xx;
        y = yy;
        z = zz;
      }
      else{
        end = 1;
      }	
    } 
    else { end = 1; }
     
    if ((x==sta_vox[0])&&(y==sta_vox[1])&&(z==sta_vox[2])){
      end = 1;
    }
 }
 x = end_vox[0]; y = end_vox[1]; z = end_vox[2];
 printf("COMMAND %s Dsta_end %f\n",PAR.COMMAND,DisMap.map[x][y][z]);

 /** [3] free QUEUE, DisMap, PrevoxMap **/
 Free_CHAR3DMAP(&PrevoxMap);
 Free_FLOAT3DMAP(&DisMap);
 free(QUEUE);

} /* end of cal_shortest_path_in_3DMAP_by_BFS() */





void cal_shortest_path_in_3DMAP_by_Dijkstra(Xmap,tar_bitmask,res_bitmask,sta_vox, end_vox)
  struct CHAR3DMAP *Xmap;    /* (input; to be modified ) target 3D map */
  unsigned char tar_bitmask; /* (input) target (foreground) bitmask (1 or 2 or 4 or 8 or ... or 128)*/
  unsigned char res_bitmask; /* (input) result bitmask (1 or 2 or 4 or 8 or ... or 128)*/
  int    sta_vox[3];         /* (input) start voxel int coordinate */
  int    end_vox[3];         /* (input) start voxel int coordinate */
{
 struct FLOAT3DMAP  DisMap;     /* shortest distance from the sta_vox */
 struct CHAR3DMAP   NeiMap;     /* 0 or 1 : if 1, the voxel is the candidate of next checking */
 struct CHAR3DMAP   PrevoxMap;  /* Previous voxel neighbor_type(n:0,1,..,NNeighbor-1) for the defined shortest path */
 int x,y,z, n, xx,yy,zz;
 int Nforeground, Nsetdis, Nround;
 char end;
 float dlen[26], Dis_neighbor, Dmin;
 const int dx26[26] = {-1, 1, 0, 0, 0, 0,  1, 1,-1,-1, 0, 0, 0, 0, 1, 1,-1,-1,  1, 1, 1, 1,-1,-1,-1,-1}; 
 const int dy26[26] = { 0, 0,-1, 1, 0, 0,  1,-1, 1,-1, 1, 1,-1,-1, 0, 0, 0, 0,  1, 1,-1,-1, 1, 1,-1,-1}; 
 const int dz26[26] = { 0, 0, 0, 0,-1, 1,  0, 0, 0, 0, 1,-1, 1,-1, 1,-1, 1,-1,  1,-1, 1,-1, 1,-1, 1,-1}; 

 for (n=0;n<26;++n){
   dlen[n] = sqrt((float)(dx26[n]*dx26[n] + dy26[n]*dy26[n] + dz26[n]*dz26[n]));
   /* printf("#n %d dxyz %d %d %d len %f\n",n,dx26[n],dy26[n],dz26[n],dlen[n]);  */
 } 

 printf("#cal_shortest_path_in_3DMAP_by_Dijkstra(Xmap,tar_bitmask %d sta %d %d %d end %d %d %d NeighborNum %d)\n",
		 tar_bitmask, sta_vox[0], sta_vox[1], sta_vox[2], end_vox[0], end_vox[1], end_vox[2], PAR.CHNeighborNum);

 Malloc_FLOAT3DMAP(&DisMap, Xmap->N[0], Xmap->N[1], Xmap->N[2]);
 Malloc_CHAR3DMAP(&NeiMap, Xmap->N[0], Xmap->N[1], Xmap->N[2]);
 Malloc_CHAR3DMAP(&PrevoxMap, Xmap->N[0], Xmap->N[1], Xmap->N[2]);

 Assign_value_FLOAT3DMAP(&DisMap,-1.0);
 Assign_value_CHAR3DMAP(&NeiMap, 0);
 Assign_value_CHAR3DMAP(&PrevoxMap, (char)(PAR.CHNeighborNum));

 /** [1] Forward step **/
 printf("#/** [1] Forward step **/\n");
 /* set_one_Amap_with_bitmask_Bmap_CHAR3DMAP(&NeiMap, Xmap, tar_bitmask); */
  
 x = sta_vox[0]; y = sta_vox[1]; z = sta_vox[2];
 printf("#sta %d %d %d\n",sta_vox[0],sta_vox[1],sta_vox[2]);
 DisMap.map[x][y][z]    = 0.0;
 PrevoxMap.map[x][y][z] = 0; 
 NeiMap.map[x][y][z]    = 1;

 printf("#count_CHAR3DMAP %d\n",count_CHAR3DMAP(&NeiMap, 1));
 Nround = 0;
 while (count_CHAR3DMAP(&NeiMap, 1)>0){
   get_voxel_in_CHAR3DMAP_with_min_FLOAT3DMAP(&NeiMap,&DisMap,&Dmin,&x,&y,&z);
   /*
   printf("count_CHAR3DMAP %d Dmin %f xyz %d %d %d N0N1N2 %d\n",count_CHAR3DMAP(&NeiMap, 1),Dmin,x,y,z,Xmap->N[0]*Xmap->N[1]*Xmap->N[2]);
   */
   if ((x>=0)&&(x<Xmap->N[0])&&(y>=0)&&(y<Xmap->N[1])&&(z>=0)&&(z<Xmap->N[2])){
     NeiMap.map[x][y][z] = 0;
     for (n=0;n<PAR.CHNeighborNum;++n){
       xx = x + dx26[n];
       yy = y + dy26[n];
       zz = z + dz26[n];
       /* printf("#n %d xxyyzz %d %d %d\n",n,xx,yy,zz); */
       if ((xx>=0)&&(xx<Xmap->N[0])&&(yy>=0)&&(yy<Xmap->N[1])&&(zz>=0)&&(zz<Xmap->N[2])){
          if ((Xmap->map[xx][yy][zz]&tar_bitmask) == tar_bitmask){  
          /*  if (((Xmap->map[xx][yy][zz]&tar_bitmask) == tar_bitmask)&&(DisMap.map[xx][yy][zz] < 0.0) ) {  */
           Dis_neighbor =  DisMap.map[x][y][z] + dlen[n];  
           if ( (DisMap.map[xx][yy][zz] < 0.0) || (Dis_neighbor < DisMap.map[xx][yy][zz])) {  
           /* if ( (DisMap.map[xx][yy][zz] < 0.0)) {   */
               DisMap.map[xx][yy][zz]    =  Dis_neighbor;
               PrevoxMap.map[xx][yy][zz] =  (char)n;
               NeiMap.map[xx][yy][zz]    = 1; 
           }
         }
       } 
     }
   } 
   Nround  += 1;
 }

 printf("#N012 %d\n",Xmap->N[0]*Xmap->N[1]*Xmap->N[2]);
 printf("#Nround %d\n",Nround);
 /** [1b] Checking **/
 printf("#/** [1b] Checking **/\n");
 Nforeground = 0;
 Nsetdis     = 0;
 for (x=0;x<Xmap->N[0];++x){
   for (y=0;y<Xmap->N[1];++y){
     for (z=0;z<Xmap->N[2];++z){
       if ((Xmap->map[x][y][z]&tar_bitmask) == tar_bitmask){
          Nforeground += 1; 
       }
       if (DisMap.map[x][y][z]>=0){
          Nsetdis += 1; 
       }
       if (((Xmap->map[x][y][z]&tar_bitmask) == tar_bitmask)&&(DisMap.map[x][y][z]<0)){
        /*
         printf("FAIL_SETDIS xyz %d %d %d Xmap %d DisMap %f\n",x,y,z,
			 Xmap->map[x][y][z]&tar_bitmask,DisMap.map[x][y][z]);
         */
         for (n=0;n<PAR.CHNeighborNum;++n){
           xx = x + dx26[n];
           yy = y + dy26[n];
           zz = z + dz26[n];
           if ((xx>=0)&&(xx<Xmap->N[0])&&(yy>=0)&&(yy<Xmap->N[1])&&(zz>=0)&&(zz<Xmap->N[2])){
        /*
             printf("FAIL_SETDIS_NEIGHBOR xxyyzz %d %d %d Xmap %d DisMap %f\n",xx,yy,zz,
	  		 Xmap->map[xx][yy][zz]&tar_bitmask,DisMap.map[xx][yy][zz]);
         */
           }  
         }
       }  
     }
   }
 }
 printf("#Nforeground %d Nsetdis %d\n",Nforeground,Nsetdis);

 x = end_vox[0]; y = end_vox[1]; z = end_vox[2];
 printf("#end_vox xyz %d %d %d Xmap %d DisMap %f\n",x,y,z,
           Xmap->map[x][y][z]&tar_bitmask,DisMap.map[x][y][z]);

 /** [2] Backtracking **/
 printf("#** [2] Backtracking **#\n");
 x = end_vox[0]; y = end_vox[1]; z = end_vox[2];
 printf("#end_vox xyz %d %d %d Xmap %d DisMap %f\n",x,y,z,
           Xmap->map[x][y][z]&tar_bitmask,DisMap.map[x][y][z]);
  end = 0;
  while (end == 0){

    n = PrevoxMap.map[x][y][z];
    if (((Xmap->map[x][y][z]&tar_bitmask) == tar_bitmask)&&(DisMap.map[x][y][z]>=0)&&(0<=n)&&(n<PAR.CHNeighborNum)){
      xx = x - dx26[n];
      yy = y - dy26[n];
      zz = z - dz26[n];
      if ((xx>=0)&&(xx<Xmap->N[0])&&(yy>=0)&&(yy<Xmap->N[1])&&(zz>=0)&&(zz<Xmap->N[2])){
        Xmap->map[xx][yy][zz] =  Xmap->map[xx][yy][zz]|res_bitmask;
        /* printf("n %d xxyyzz %d %d %d Xmap %d DisMap %f\n",n,xx,yy,zz,
           Xmap->map[xx][yy][zz]&tar_bitmask,DisMap.map[xx][yy][zz]); */
        x = xx;
        y = yy;
        z = zz;
      }
      else{
        end = 1;
      }	
    } 
    else { end = 1; }
     
    if ((x==sta_vox[0])&&(y==sta_vox[1])&&(z==sta_vox[2])){
      end = 1;
    }
 }
 x = end_vox[0]; y = end_vox[1]; z = end_vox[2];
 printf("COMMAND %s Dsta_end %f\n",PAR.COMMAND,DisMap.map[x][y][z]);

 /** [3] free QUEUE, DisMap, PrevoxMap **/
 Free_CHAR3DMAP(&PrevoxMap);
 Free_CHAR3DMAP(&NeiMap);
 Free_FLOAT3DMAP(&DisMap);
 free(QUEUE);

} /* end of cal_shortest_path_in_3DMAP_by_Dijkstra() */








void cal_M_PCAvar_and_PCaxis_for_CHAR3DMAP(Xmap, tar_bitmask, M, PCvar, PCaxis)
  struct CHAR3DMAP *Xmap;    /* (input; to be modified ) target 3D map */
  unsigned char tar_bitmask; /* (input) target (foreground) bitmask (1 or 2 or 4 or 8 or ... or 128)*/
  double M[3];         /* (to be assigned) center of gravity (to be calculated) */
  double PCvar[3];     /* (to be assigned) variance for each PC axis (to be calculated) */
  double PCaxis[3][3]; /* (to be assigned) PC axis [axis_num][x,y,z] (to be calculated) */
{
  double CovM[3][3],pos[3];
  int x, y, z, i,j, N;

  M[0] = M[1] = M[2] = 0.0;
  CovM[0][0] = CovM[0][1] = CovM[0][2] = 0.0;
  CovM[1][0] = CovM[1][1] = CovM[1][2] = 0.0;
  CovM[2][0] = CovM[2][1] = CovM[2][2] = 0.0;
  N = 0;
  for (x=0;x<Xmap->N[0];++x){
    pos[0] = Xmap->OrigPos[0] + Xmap->grid_width * x;
    for (y=0;y<Xmap->N[1];++y){
      pos[1] = Xmap->OrigPos[1] + Xmap->grid_width * y;
      for (z=0;z<Xmap->N[2];++z){
        pos[2] = Xmap->OrigPos[2] + Xmap->grid_width * z;
        if ((Xmap->map[x][y][z]&tar_bitmask) == tar_bitmask){
           N += 1;
           for (i=0;i<3;++i){
             M[i] += pos[i];
           }
           for (i=0;i<3;++i){
             for (j=0;j<3;++j){
                CovM[i][j] += pos[i]*pos[j];
             }
           }
        }
      }
    }
  }

  for (i=0;i<3;++i){
    M[i] = M[i]/N;
  }

  for (i=0;i<3;++i){
    for (j=0;j<3;++j){
      CovM[i][j] = CovM[i][j]/N - M[i]*M[j];
    }
  }

  Setup_PCvar_and_PCaxis(CovM,PCvar,PCaxis);

} /* end of cal_M_PCA_axes_for_CHAR3DMAP() */


void setup_start_end_points_for_CHAR3DMAP(Xmap, tar_bitmask, M, PCaxis, CHStaEnd, sta_pos, end_pos)
  struct CHAR3DMAP *Xmap;    /* (input; to be modified ) target 3D map */
  unsigned char tar_bitmask; /* (input) target (foreground) bitmask (1 or 2 or 4 or 8 or ... or 128)*/
  double M[3];         /* (input) center of gravity (to be calculated) */
  double PCaxis[3][3]; /* (input) PC axis [axis_num][x,y,z] (to be calculated) */
  char  *CHStaEnd;     /* (input) Type of CHStaEnd. "P1","P2","P3", "G1","G2","G3" */
  int   sta_pos[3];    /* (to be calculated) start voxel position */
  int   end_pos[3];    /* (to be calculated) end voxel position */
{
  double xyz[3][3];   /* normal vec */
  double f[4][3];   /* point on the face */
  double v[3];
  int    pcnum, norm_num, hit,k;
  double t0,t1,xA,yA, xB,yB, posS[3],posE[3];

       if (strcmp(CHStaEnd,"P1")==0){ pcnum = 0;}
  else if (strcmp(CHStaEnd,"P2")==0){ pcnum = 1;}
  else if (strcmp(CHStaEnd,"P3")==0){ pcnum = 2;}
  else if (strcmp(CHStaEnd,"G1")==0){ pcnum = 0;}
  else if (strcmp(CHStaEnd,"G2")==0){ pcnum = 1;}
  else if (strcmp(CHStaEnd,"G3")==0){ pcnum = 2;}

  printf("#void setup_start_end_points_for_CHAR3DMAP(Xmap, tar_bitmask:%d M, PCaxis, CHStaEnd:'%s' pcnum %d)\n",tar_bitmask, CHStaEnd, pcnum);

  xyz[0][0] = 1.0; xyz[0][1] = 0.0; xyz[0][2] = 0.0;
  xyz[1][0] = 0.0; xyz[1][1] = 1.0; xyz[1][2] = 0.0;
  xyz[2][0] = 0.0; xyz[2][1] = 0.0; xyz[2][2] = 1.0;

  f[0][0] = Xmap->OrigPos[0];
  f[0][1] = Xmap->OrigPos[1];
  f[0][2] = Xmap->OrigPos[2];

  f[1][0] = Xmap->OrigPos[0] + Xmap->grid_width * (Xmap->N[0]-1);
  f[1][1] = Xmap->OrigPos[1];
  f[1][2] = Xmap->OrigPos[2];

  f[2][0] = Xmap->OrigPos[0];
  f[2][1] = Xmap->OrigPos[1] + Xmap->grid_width * (Xmap->N[1]-1);
  f[2][2] = Xmap->OrigPos[2];

  f[3][0] = Xmap->OrigPos[0];
  f[3][1] = Xmap->OrigPos[1];
  f[3][2] = Xmap->OrigPos[2] + Xmap->grid_width * (Xmap->N[2]-1);

  
  printf("HETATM%5d %4s %3s %c%4d    %8.3f%8.3f%8.3f%6.2f%6.2f\n", 1," CA ","GCE",'A', 1, M[0], M[1], M[2],0.0,0.0);
  printf("HETATM%5d %4s %3s %c%4d    %8.3f%8.3f%8.3f%6.2f%6.2f\n", 2," CA ","ORG",'A', 2,f[0][0], f[0][1], f[0][2],0.0,0.0);
  printf("HETATM%5d %4s %3s %c%4d    %8.3f%8.3f%8.3f%6.2f%6.2f\n", 2," CA ","XXX",'A', 2,f[1][0], f[1][1], f[1][2],0.0,0.0);
  printf("HETATM%5d %4s %3s %c%4d    %8.3f%8.3f%8.3f%6.2f%6.2f\n", 2," CA ","YYY",'A', 2,f[2][0], f[2][1], f[2][2],0.0,0.0);
  printf("HETATM%5d %4s %3s %c%4d    %8.3f%8.3f%8.3f%6.2f%6.2f\n", 2," CA ","ZZZ",'A', 2,f[3][0], f[3][1], f[3][2],0.0,0.0);

  norm_num = 0;
  hit = 0;
  while ((hit==0)&&(norm_num < 3)){
    t_u1_u2_for_line_g_v_on_face_n_f(M, PCaxis[pcnum], xyz, f[0],          norm_num, Xmap->N, Xmap->grid_width,posS, &xA, &yA);
    t_u1_u2_for_line_g_v_on_face_n_f(M, PCaxis[pcnum], xyz, f[norm_num+1], norm_num, Xmap->N, Xmap->grid_width,posE, &xB, &yB);
    printf("norm_num %d xA %lf yA %lf xB %lf yB %lf\n",norm_num,xA,yA,xB,yB);
    if ((0.0<=xA)&&(xA<=1.0)&&(0.0<=yA)&&(yA<=1.0)&&(0.0<=xB)&&(xB<=1.0)&&(0.0<=yB)&&(yB<=1.0)){
      hit = 1;
    }
    else{
      norm_num += 1;
    }
  }
  
  if ((strcmp(CHStaEnd,"G1")==0)||(strcmp(CHStaEnd,"G2")==0)||(strcmp(CHStaEnd,"G3")==0)){
    for (k=0;k<3;++k){
      posS[k] = M[k]; 
    }
  }
  
  printf("HETATM%5d %4s %3s %c%4d    %8.3f%8.3f%8.3f%6.2f%6.2f\n", 1," CA ","STA",'A', 1, posS[0], posS[1], posS[2],(float)pcnum,(float)norm_num);
  printf("HETATM%5d %4s %3s %c%4d    %8.3f%8.3f%8.3f%6.2f%6.2f\n", 1," CA ","END",'A', 1, posE[0], posE[1], posE[2],(float)pcnum,(float)norm_num);

  sta_pos[0] = sta_pos[1] = sta_pos[2] = 0;
  end_pos[0] = end_pos[1] = end_pos[2] = 0;
  for (k=0;k<3;++k){
    sta_pos[k] = (int)floor((posS[k] - Xmap->OrigPos[k])/Xmap->grid_width);
    end_pos[k] = (int)floor((posE[k] - Xmap->OrigPos[k])/Xmap->grid_width);
    if (sta_pos[k]<0) {sta_pos[k] = 0;}
    if (end_pos[k]<0) {end_pos[k] = 0;}
    if (sta_pos[k]>=Xmap->N[k]) {sta_pos[k] = Xmap->N[k] - 1;}
    if (end_pos[k]>=Xmap->N[k]) {end_pos[k] = Xmap->N[k] - 1;}
  }

  printf("#sta_pos %d %d %d \n",sta_pos[0],sta_pos[1],sta_pos[2]);
  printf("#end_pos %d %d %d \n",end_pos[0],end_pos[1],end_pos[2]);
} /* end of setup_start_end_points_for_CHAR3DMAP() */



void Setup_PCvar_and_PCaxis(CovM,PCvar,PCaxis)
  double CovM[3][3];   /* covariance matrix (input) */
  double PCvar[3];     /* variance for each PC axis (to be calculated) */
  double PCaxis[3][3]; /* PC axis [axis_num][x,y,z] (to be calculated) */
{
 int i,j,index[3];
 double A[3][3],U[3][3],PC0xPC1[3];

 /* printf("#Setup_PCvar_and_PCaxis()\n"); */
 for (i=0;i<3;++i){
   for (j=0;j<3;++j){ A[i][j] = CovM[i][j];}
 }

 Jacobi_Wilkinson3(A,U);
  
 Sort_Eigen_Value3(A,index,'D'); /* sort by decreasing order of eigen values */

 for (i=0;i<3;++i){
   PCvar[i]  = A[index[i]][index[i]];
   /* printf("#PCvar[%d] %lf\n",i,PCvar[i]); */
   for (j=0;j<3;++j){
     PCaxis[i][j] = U[j][index[i]];
   }
 }

  /* Check handedness, force the right-handed system */
  Cross_Prod3D_double(PC0xPC1,PCaxis[0],PCaxis[1]);
  if (Dot_Prod3D_double(PC0xPC1,PCaxis[2])<0.0){
    for (i=0;i<3;++i){ PCaxis[2][i] = -PCaxis[2][i];}
  }

} /* end of Setup_PCvar_and_PCaxis() */



void Cross_Prod3D_double(c,a,b) /* c = a x b */
 double c[3],a[3],b[3];
{
 c[0] = a[1]*b[2] - b[1]*a[2];
 c[1] = a[2]*b[0] - b[2]*a[0];
 c[2] = a[0]*b[1] - b[0]*a[1];
} /* end of Cross_Prod3D_double() */


double Dot_Prod3D_double(a,b)
 double a[3],b[3];
{
   return(a[0]*b[0] + a[1]*b[1] + a[2]*b[2]);
} /* end of Dot_Prod3D() */


void t_u1_u2_for_line_g_v_on_face_n_f(g, v, xyz, f, norm_num, N, grid_width,pos, u1, u2)
  double g[3],      v[3]; /* (input) */
  double xyz[3][3], f[3]; /* (input) */
  int    norm_num;  /* (input) 0,1,2 */
  int    N[3];      /* (input) number of voxel */
  float  grid_width; /* (input) */
  double pos[3];     /* (to be calculated) */
  double *u1;       /* (to be calculated) */
  double *u2;       /* (to be calculated) */
{
  double dprod_nf_g, dprod_nv;
  int k,u1_num, u2_num;
  double nvec[3], u1vec[3], u2vec[3], t,eps; 
  char resi[4];
  /*
    line:  r = g + t*v 
    face:  n*(r-f) = 0.0
     ==>
     t = n*(f-g) / n*g; 
   */ 

  u1_num = (norm_num + 1)%3;
  u2_num = (norm_num + 2)%3;
  for (k=0;k<3;++k){
    nvec[k]  = xyz[norm_num][k]; 
    u1vec[k] = xyz[u1_num][k]; 
    u2vec[k] = xyz[u2_num][k]; 
  }

  t = 0.0; 
  dprod_nf_g =  dprod_nv = 0.0;
 
  for (k=0;k<3;++k){
    dprod_nf_g += nvec[k] * (f[k] - g[k]);
    dprod_nv   += nvec[k] * v[k];
  }

  if (dprod_nv != 0.0){
    t = dprod_nf_g/dprod_nv;
  }

  for (k=0;k<3;++k){
    pos[k] = g[k] + t * v[k];
  }

  *u1 = 0.0; *u2 = 0.0; 
  for (k=0;k<3;++k){
    (*u1) = (*u1) + u1vec[k]*(pos[k] - f[k])/(grid_width*N[u1_num]);
    (*u2) = (*u2) + u2vec[k]*(pos[k] - f[k])/(grid_width*N[u2_num]);
  }
  eps = 0.001;

  if (((*u1)<0.0) && (fabs(*u1)< eps)){ *u1 = 0.0;}
  if (((*u1)>1.0) && (fabs(*u1-1.0)< eps)){ *u1 = 1.0;}
  if (((*u2)<0.0) && (fabs(*u2)< eps)){ *u2 = 0.0;}
  if (((*u2)>1.0) && (fabs(*u2-1.0)< eps)){ *u2 = 1.0;}

  printf("#t %lf u1 %lf u2 %lf\n",t,*u1, *u2);
/*
  sprintf(resi,"%d%d%d",norm_num, u1_num, u2_num);
  printf("HETATM%5d %4s %3s %c%4d    %8.3f%8.3f%8.3f%6.2f%6.2f%6.2f\n", 1," CA ",resi,'A', 1, pos[0], pos[1], pos[2],*u1, *u2, t);
 */
 } /* end of t_u1_u2_for_line_g_v_on_face_n_f() */


