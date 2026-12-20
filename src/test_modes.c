#include <stdio.h>
#include <stdlib.h>
/*** VARIABLES (GLOBAL) **/
#define MAX_MODE 100
#define MAX_MODE_NAME         8 
#define MAX_MODE_DESCRIPTION  512

int  N_MODES = 6;

char MODES[MAX_MODE][MAX_MODE_NAME] = { "D","E","C","O","P","p","M",
     "V","CV","LCV","PRT","MPRT", "eP", "CPKG", "CorP","CSph", "IP","G","g",
   "GcmpS", "GcmpL", "GcmpG", "GtoV", "Gsurf", "L", "X" };

char MODE_DESCRIPTIONS[MAX_MODE][MAX_MODE_DESCRIPTION] = {
   "Dilation", "Erosion", "Closing", "Opening", "Pocket", "pocket(masuya_doi)"
   "Multiscale-pocket",
   "cavity", "Cave-pocket", 
   "Ligand-Contacting-Volume",
   "Protrusion",
   "Multi-scale protrusion",
   "Connolly-void(probe-connected cavity)",
   "erorded pocket",
   "Cave-pocket(KG-like definition)",
   "CavityOrPocket",
   "Contacting-spheres",
   "Interface_pocket_bwn_tro_chains",
   "Grid_comparison_binary",
   "Grid_comparison_multiscale",
   "Grid-vs-Sphere comparison",
   "Grid-vs-Ligand comparison",
   "Grid-vs-Grid   comparison",
   "Grid-to-Volume_map conversion",
   "Surfacizaton of Grid",
   "L'igand-grid comparison (-ilg and -igA are required)",
   "do nothing. just read pdb/mmCIF file"
};

int main(argc, argv)
  int argc;
  char **argv;
{
   int i,m, Nmode;

   Nmode = 0;
   for(m=0; MODES[m][0] != '\0'; m++){
     printf("%d '%s' '%s'\n",m, MODES[m],MODE_DESCRIPTIONS[m]);
     Nmode +=1;
   }
   printf("#Nmode %d\n", Nmode);
   exit(1);

   for (m=0;m<N_MODES;++m){
     printf("%d '%s' '%s'\n",m, MODES[m], MODE_DESCRIPTIONS[m]);
   }

}
