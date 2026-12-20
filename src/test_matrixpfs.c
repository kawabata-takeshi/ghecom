#include <stdio.h>
#include <stdlib.h>

#define MAX_NLIST 100
static int LIST[MAX_NLIST+1], NLIST;

void construct_LIST(b, M)
  int *b;
  int M;
{
  for (NLIST=1;NLIST<=M; NLIST++){
     LIST[NLIST] = b[NLIST];
  }
  NLIST -= 1;
}	

void insert_LIST(v)
  int v;
{
  LIST[++NLIST] = v;
}

int get_max_LIST() {
  int j, max, v;
  max = 1;
  for (j=2;j<=NLIST;j++){
    if (LIST[j] > LIST[max]){
      max = j;
    } 
  }
  v = LIST[max];
  LIST[max] = LIST[NLIST--];
  LIST[NLIST+1] = 0;
  return(v);
}


void show_LIST()
{
  int i;

  printf("#NLIST %d:",NLIST);
  for (i=0;i<=(NLIST+1);++i){
    printf(" [%d]:%d",i,LIST[i]);
  }
  printf("\n");
}



void matrixpfs()
{
  int k, t, min;
  int unseen, V;
  min = 0;
  for (k=1;k<V;k++){
    val[k] = -unseen;
    dad[k] = 0;
  }
  val[k] = -(unseen+1);
  for (k=1;k!~0;k=min,min=0){
    val[k] = -val[k];
    if (val[k] == unseen){
       val[k] = 0;
    }
    for (t=1;t<=V;t++){
      if (val[t]<0.0){
         if (a[k][t] && (val[t] < -priority)){
            val[t] = -priority;
            dad[t] = k;
          }
         if (val[t] < val[min]){
            min = t;
	 }
      }
    }
  }
}


int main(argc, argv)
  int argc;
  char **argv;
{
  int i;
   const int b[11] = {-1,2,4,6,8,10,12,14,16,18,20}; 
   for (i=0;i<MAX_NLIST;++i){
     LIST[i] = -1;
   } 
   NLIST = 0;
   show_LIST();

   construct_LIST(b, 10);
   show_LIST();
   insert_LIST(5);
   show_LIST();
   printf("#get_max_LIST(): %d\n",get_max_LIST());
   show_LIST();
   printf("#get_max_LIST(): %d\n",get_max_LIST());
   show_LIST();

}

