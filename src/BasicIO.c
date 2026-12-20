/*

   <BasicIO.c>

*/
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <strings.h>
#include <math.h>
#include "globalvar.h"

/** FUNCTIONS (GLOBAL) **/
void Get_Part_Of_Line();
void Split_to_Words();
void Remove_Space();
void my_copy_string();
void my_merge_string();
void my_integer_string();
void my_merge_string_and_num();
void my_merge_num_and_string();
int string_length_of_integer();



void Get_Part_Of_Line(part,line,s,e)
  char *part;
  char *line;
  int  s,e;
{
 int i,E,L;
 L = strlen(line)-1;
 if (line[L] == '\n') L -= 1;
 if (e>L) E = L; else E = e;
 for (i=s;i<=E;++i) part[i-s] = line[i];
 part[E-s+1] = '\0';

} /* end of Get_Part_of_Line() */



void Split_to_Words(str,splsym,Nword,Wsta,Wend,Nwordmax)
 char *str;          /* Input String */
 char splsym;        /* Symbol for split */
 int *Nword;         /* Number of words  */
 int Wsta[];         /* Start point of str for a wowd */
 int Wend[];         /* End point of str for a wowd */
 int Nwordmax;       /* Maxium number of Nword  */
{
 /* [Example]
  str = "abc/d/ef//ghi//"
  splsym = '/'
   -->
  Nword 4
  (Wsta,Wend) = {(0,2), (4,4), (6,7), (10,12)}
 */
 int i,L;

 L = strlen(str);
 *Nword = 0; i = 0;

 while ((i<L)&&(*Nword < Nwordmax)){
  if (str[i]!=splsym)
   { Wsta[*Nword] = i;
     while ((str[i]!=splsym)&&(i<=(L-1))) { ++i; }
     Wend[*Nword] = i-1;
     ++(*Nword); }
  ++i;
 }

} /* end of Split_to_Words() */


void Remove_Space(rsp,orig)
 char *rsp,*orig;
{
 int i,j;
 j =0;
 for (i=0;i<strlen(orig);++i)
  {
   if (orig[i]!=' ') { rsp[j] = orig[i];  ++j;}
  }
 rsp[j] = '\0';

} /* end of Remove_Space() */




void my_copy_string(new, len_new, org)  /* new[] := org[] */
  char *new;    /* (to be copied) [0..len_new-1] */
  int  len_new; /* (input) length of new[] */
  char *org;    /* (input) */
/*
  NOTE: if len_new >= strlen(org), just copy len_new-head of org[].
  example):
   len_new=3, org[] = 'abc', then new[] = 'ab'.
*/
{
  int len_org, i, len_min;
  len_org = strlen(org);
  len_min = MIN(len_new-1,len_org);
  for (i=0;i<len_min;++i){
    new[i] = org[i];
  }
  new[len_min] = '\0';

} /* end of my_copy_string() */


void my_merge_string(new,len_new, org1, org2)  /* new[] := org1[] + org2[] */
  char *new;    /* (to be copied) [0..len_new-1] */
  int  len_new; /* (input) length of new[] */
  char *org1;   /* (input) */
  char *org2;   /* (input) */
/*
  NOTE: if len_new >= strlen(org1)+strlen(org2), just copy len_new-head of org1[]+org2[].
  example):
   len_new=5, org1[] = 'abc' and org2[] = 'def', then new[] = 'abcd'.
*/
{
  int len_org1, len_org2, len_org, i, len_min;
  len_org1 = strlen(org1);
  len_org2 = strlen(org2);
  len_org = len_org1 + len_org2;
  len_min = MIN(len_new-1,len_org);
  i = 0;
  while (i<len_min){
    if (i<len_org1){
      new[i] = org1[i];
    }
    else{
      new[i] = org2[i-len_org1];
    }
    i += 1;
  }

  new[len_min] = '\0';

} /* end of my_merge_string() */



void my_integer_string(new, len_new, num)
  char *new;    /* (to be copied) [0..len_new-1] */
  int  len_new; /* (input) length of new[] */
  int  num;     /* (input) number */
/*
  example)
  if (len_new == 5):
    if (num==25)   : new[] = '25';   keta=2
    if (num==0)    : new[] = '0';    keta=1
    if (num==-25)  : new[] = '-25';  keta=3
    if (num==1234) : new[] = '1234'; keta=4
    if (num==12345): new[] = '';     keta=5

  NOTE: if keta is equal or over to (>=) len_new, then new[] = '' (new[0] = '\0') .

*/
{
  int keta;

  keta = string_length_of_integer(num);
  /* printf("keta %d\n",keta); */

  if (keta >= len_new){
    new[0] = '\0';
  }
  else{
    sprintf(new,"%d",num);
  }
}  /* end of my_integer_string() */


int string_length_of_integer(num)
  int  num;     /* (input) number */
/*
  example)
  if (num==25)   : keta=2
  if (num==0)    : keta=1
  if (num==-25)  : keta=3
  if (num==1234) : keta=4
  if (num==12345): keta=5
*/
{
  int keta;

  if (num==0){
    keta = 1;
  }
  else{
    keta = (int)floor(log((double)abs(num))/log(10.0)) + 1;
  }

  if (num<0){
    keta += 1;
  }
  return(keta);
}  /* end of string_length_of_integer() */


void my_merge_string_and_num(new, len_new, str, num)
  char *new;    /* (to be copied) [0..len_new-1] */
  int  len_new; /* (input) length of new[] */
  char *str;    /* (input) */
  int  num;     /* (input) number */
/*
  example)
   str[] = "abc" and num = 31, then new[] = "abc31"
 */
{
  int i, len_str, len_num, len_str_num, len_min;
  char *num_str;

  len_num = string_length_of_integer(num);
  num_str = (char *)malloc(sizeof(char)*(len_num+1));
  sprintf(num_str,"%d",num);
  len_str     = strlen(str);
  len_str_num = len_str + len_num;
  len_min = MIN(len_new-1,len_str_num);

  i = 0;
  while (i<len_min){
    if (i<len_str){
      new[i] = str[i];
    }
    else{
      new[i] = num_str[i-len_str];
    }
    i += 1;
  }
  new[len_min] = '\0';

  free(num_str);

}  /* end of  my_merge_string_and_num() */


void my_merge_num_and_string(new, len_new, num, str)
  char *new;    /* (to be copied) [0..len_new-1] */
  int  len_new; /* (input) length of new[] */
  int  num;     /* (input) number */
  char *str;    /* (input) */
/*
  example)
   num = 31 and str[] = "abc"  then new[] = "31abc"
 */
{
  int i, len_str, len_num, len_str_num, len_min;
  char *num_str;

  len_num = string_length_of_integer(num);
  num_str = (char *)malloc(sizeof(char)*(len_num+1));
  sprintf(num_str,"%d",num);
  len_str     = strlen(str);
  len_str_num = len_str + len_num;
  len_min = MIN(len_new-1,len_str_num);

  i = 0;
  while (i<len_min){
    if (i<len_num){
      new[i] = num_str[i];
    }
    else{
      new[i] = str[i-len_num];
    }
    i += 1;
  }
  new[len_min] = '\0';

  free(num_str);

}  /* end of  my_merge_num_and_string() */

