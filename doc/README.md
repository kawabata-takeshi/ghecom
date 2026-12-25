INSTRUCTION FOR PROGRAM GHECOM


# Instruction for the "ghecom" program

[https://pdbj.org/ghecom] (https://pdbj.org/ghecom)

[Takeshi Kawabata] takeshi.kawabata.b8@tohoku.ac.jp 

2026/12/25

Graduate School of Information Sciences, Toho

Graduate School of Information Sciences, Tohoku University

This software is released under
the GNU Lesser General Public License (LGPL) version 3, see 

[https://www.gnu.org/licenses/lgpl-3.0.en.html](https://www.gnu.org/licenses/lgpl-3.0.en.html)

# What is "ghecom" ? 

<p align="center">
<A HREF="IMAGES/X_3wz8.jpg"><IMG SRC="IMAGES/ghecom_pocket_scheme.jpg" WIDTH=400>
</p>
The program GHECOM takes the three-dimensional structure of a protein as input and extracts geometric features, such as pockets. It represents shapes using a grid and performs calculations based on operations from mathematical morphology. The name GHECOM stands for "Grid-based HECOMi finder," where "HECOMi" is a Japanese term referring to a recessed or concave area.

# Installation

The source code of the ghecom is written in C, and developed and executed on
the linux environment (actually on the Fedora Core).  For the installation,
you need the gcc compiler.  If you do not want to use it, please change the
"Makefile" in the "src" directory.

 1. download the file "ghecom-src-[date].tar.gz" file.

 1. `tar zxvf ghecom-src-[date].tar.gz`

 1. `cd src`

 1. `make`

If the sources is successfully compiled,  the execute file "ghecom"
will appear in the "../bin/" directory.

# Notation for target and probe shapes 


|Symbol|Description|
|------|-----------|
|$X$|VdW volume of protein|
|$P$|large (external) probe|
|$S$|small (internal) probe|
|$P_k$| *k*-th large (external) probe|

# Notation for  mathematical morphology
 
|Operator|Description|
|------|-----------|
|$\ominus $|erosion|
|$\oplus $|dilation|
|$\bullet $|closing|
|$\circ $|opening|
|$I_X[Y] $|return $Y$ only if $Y$ access to the outside around $X$, otherwise return nothing|
|$C_k[Y]$|$k$-th connected component of $Y$|
|$C_{out}[Y]$|The component of $Y$ connected to the outside.| 

# Summary of various spaces identified by ghecom program

|MODE(``-M``)|Type|Definition by Mathematical morphology|Description|
|---|---|---|---|
|[D](#D)|[Dilation](#D)| $X \oplus P$ | Dilated $X$ by probe $P$ |
|[E](#E)|[Erosion](#E)|  $X \ominus P  $| Eroded  $X$ by probe $P$ |
|[C](#C)|[Closing](#C)|  $X \bullet P = (X \oplus P) \ominus P$ | Closing (molecular surface) $X$ by probe $P$. Space where $P$ cannot enter around $X$. |
|[O](#O)|[Opening](#O)|  $X \circ P   = (X \ominus P) \oplus P$ | Opening $X$ by probe $P$. Space where $P$ can enter within $X$. |
|[P](#P)|[Pocket](#P)| $(X \bullet P ) \cap X^c ) \circ S$ |A small probe $S$ can enter, but a large probe $P$ cannot.|
|[M](#M)|[Multiscale Pocket](#M)| $I_P(x) = \argmin_k [x \in (X \bullet P_k ) \cap X^c ) \circ S]$ |calculate multiple pockets for $K$ large probes $P_k$, and take the pocket with the smallest $P_k$
|[V](#V)|[cavity](#V)| $[\bigcup_{k}^{K} I_X (C_k[X^c \ominus P])]\oplus P$ | A space where probe $P$ can enter, but cannot escape to the outside.|
|[CV](#CV)|[cave pocket](#CV)| $((C_{out}[(X \bullet P)^c \ominus P] \oplus P)^c \cap X^c ) \circ S$ | A space into which an internal probe $P$ can enter, but an external probe $P$ cannot enter from outside of $X$. |
|[PRT](#PRT)|[Protrusion](#PRT)| $(X \bullet S)^c \bullet P ) \cap X ) \circ S$ | In the space within the molecule $X$,a small probe $S$ can enter, but a large probe $P$ cannot.|
|[MPRT](#MPRT)|[Multiscale Protrusion](#MPRT)| $I_PRT(x) = \argmin_k [x \in (X \bullet S)^c \bullet P_k ) \cap X ) \circ S]$ |calculate multiple protrusions for $K$ large probes $P_k$, and take the protrusion with the smallest $P_k$

<p align="center">
<A HREF="IMAGES/X_3wz8.jpg"><IMG SRC="IMAGES/math_morph_operations.jpg" WIDTH=600>
</p>

# Usage: Basic Operations of Morphology

|Example|Output|Command|
|---|---|---|
|Input structure|<A HREF="IMAGES/3wz8_ribbon.jpg"><IMG SRC="IMAGES/3wz8_ribbon.jpg" WIDTH=300></A>|PDB ID:3wz8 chain A (3wz8.pdb)|
|VdW volume $X$<br>(grid_width=0.8 Å)|<A HREF="IMAGES/X_3wz8.jpg"><IMG SRC="IMAGES/X_3wz8.jpg" WIDTH=300></A>|`ghecom D -ipdb 3wz8.pdb -rl 1.6 -ovdwpdb X_3wz8.pdb`|
|Probe $P$ with radius 1.6 Å <BR>(grid_width=0.8 Å)|<A HREF="IMAGES/prb1.6.jpg"><IMG SRC="IMAGES/prb1.6.jpg" WIDTH=300></A>|`ghecom D -ipdb 3wz8.pdb -rl 1.6  -oplpdb prb1.6.pdb`|
|Dilation $X\oplus P$|<A HREF="IMAGES/D_3wz8.jpg"><IMG SRC="IMAGES/D_3wz8.jpg" WIDTH=300></A>|`ghecom D -ipdb 3wz8.pdb -rl 1.6 -ogpdb D_3wz8.pdb`|
|Erosion $X \ominus P$|<A HREF="IMAGES/E_3wz8.jpg"><IMG SRC="IMAGES/E_3wz8.jpg" WIDTH=300></A>|`ghecom E -ipdb 3wz8.pdb -rl 1.6 -ogpdb E_3wz8.pdb`|
|Closing $X \bullet P$|<A HREF="IMAGES/C_3wz8.jpg"><IMG SRC="IMAGES/C_3wz8.jpg" WIDTH=300></A>|`ghecom C -ipdb 3wz8.pdb -rl 1.6 -ogpdb C_3wz8.pdb `|
|Opening $X \circ P$|<A HREF="IMAGES/O_3wz8.jpg"><IMG SRC="IMAGES/O_3wz8.jpg" WIDTH=300></A>|`ghecom O -ipdb 3wz8.pdb -rl 1.6 -ogpdb O_3wz8.pdb`|

# Usage: Pocket

|Example|Output|Command|
|---|---|---|
|Input structure|<A HREF="IMAGES/3wz8_ribbon_IXV_P.jpg"><IMG SRC="IMAGES/3wz8_ribbon_IXV_P.jpg" WIDTH=300></A>|PDB ID:3wz8 chain A (3wz8.pdb) <BR>and the liganx IXV (IXV_3wz8.pdb)|
|VdW volume $X$<br>(grid_width=0.8 Å)|<A HREF="IMAGES/X_3wz8_P.jpg"><IMG SRC="IMAGES/X_3wz8_P.jpg" WIDTH=300></A>|`ghecom D -ipdb 3wz8.pdb -rl 1.6 -ovdwpdb X_3wz8.pdb`|
|Probe $P$ with radius 6.0 Å (grid_width=0.8 Å)|<A HREF="IMAGES/prb6.0.jpg"><IMG SRC="IMAGES/prb6.0.jpg" WIDTH=300></A>||
|Probe $S$ with radius 1.87 Å (grid_width=0.8 Å)|<A HREF="IMAGES/prb1.87.jpg"><IMG SRC="IMAGES/prb1.87.jpg" WIDTH=300></A>||
|Region $(X \bullet P) \cap X^c)$ with Rlarge=6.0 Å without using porbe $S$ |<A HREF="IMAGES/P_3wz8_rs0.jpg"><IMG SRC="IMAGES/P_3wz8_rs0.jpg" WIDTH=300></A>|`ghecom P -ipdb 3wz8.pdb -rs 0.00 -rl 6.0 -cluspock T -opocpdb P_3wz8_rs0.pdb`|
|Pocket $(X \bullet P) \cap X^c) \circ S$ with Rlarge=6.0 Å and Rsmall=1.87 Å|<A HREF="IMAGES/P_3wz8_rs1.87.jpg"><IMG SRC="IMAGES/P_3wz8_rs1.87.jpg" WIDTH=300></A>|`ghecom P -ipdb 3wz8.pdb -rs 1.87 -rl 6.0 -opocpdb P_3wz8.pdb`|
|Pocket $(X \bullet P) \cap X^c) \circ S$ with Rlarge=6.0 Å and Rsmall=1.87 Å|<A HREF="IMAGES/P_3wz8_cls.jpg"><IMG SRC="IMAGES/P_3wz8_cls.jpg" WIDTH=300></A>|`ghecom P -ipdb 3wz8.pdb -rs 1.87 -rl 6.0 -cluspock T -opocpdb P_3wz8_cls.pdb`|
|Pocket Pocket $(X \bullet P) \cap X^c) \circ S$ with Rlarge=6.0 Å and Rsmall=1.87 Å <BR> with more volume than 4 small probes|<A HREF="IMAGES/P_3wz8_cls_S4.jpg"><IMG SRC="IMAGES/P_3wz8_cls_S4.jpg" WIDTH=300></A>|`ghecom P -ipdb 3wz8.pdb -rs 1.87 -rl 6.0 -cluspock T -clussizeS 4 -opocpdb P_3wz8_cls_S4.pdb`|

# Usage: Multiscale Pocket

|Example|Output|Command|
|---|---|---|
|Input structure|<A HREF="IMAGES/3wz8_ribbon_IXV_M.jpg"><IMG SRC="IMAGES/3wz8_ribbon_IXV_M.jpg" WIDTH=300></A>|PDB ID:3wz8 chain A (3wz8.pdb) and the liganx IXV (IXV_3wz8.pdb)|
|VdW volume $X$<br>(grid_width=0.8 Å)|<A HREF="IMAGES/X_3wz8_P.jpg"><IMG SRC="IMAGES/X_3wz8_P.jpg" WIDTH=300></A>|`ghecom D -ipdb 3wz8.pdb -rl 1.6 -ovdwpdb X_3wz8.pdb`|
|Multiscale probe $\{P_k\}$ |<A HREF="IMAGES/mprobe.jpg"><IMG SRC="IMAGES/mprobe.jpg" WIDTH=300>|(grid_width=0.8 Å, Rmin=2.0 Å, Rmax=10.0 Å, Rbin=0.5 Å)|
|Probe $S$ <BR>with radius 1.87 Å (grid_width=0.8 Å)|<A HREF="IMAGES/prb1.87.jpg"><IMG SRC="IMAGES/prb1.87.jpg" WIDTH=300></A>||
|Multiscale pocket<BR> $I_P(x) = \argmin_k [x \in (X \bullet P_k ) \cap X^c ) \circ S]$ |<A HREF="IMAGES/M_3wz8_poc.jpg"><IMG SRC="IMAGES/M_3wz8_poc.jpg" WIDTH=300></A>|`ghecom M -ipdb 3wz8.pdb -opocpdb M_3wz8_poc.pdb -ores M_3wz8_res.txt -clussizeS 4`|
|Receptor molecule colored by pocketness|<A HREF="IMAGES/M_3wz8_res.jpg"><IMG SRC="IMAGES/M_3wz8_res.jpg" WIDTH=300></A>|`ghecom M -ipdb 3wz8.pdb -opocpdb M_3wz8_poc.pdb -opocmap M_3wz8_poc.map -opropdb M_3wz8_pro.pdb -ores M_3wz8_res.txt -orespdb M_3wz8_res.pdb -clussizeS 4`|
|Ligand molecule colored by Rinacc|<A HREF="IMAGES/3wz8_IXV_M.jpg" <IMG SRC="IMAGES/3wz8_IXV_M.jpg" WIDTH=300></A>|`ghecom M -ipdb 3wz8.pdb -opocpdb M_3wz8_poc.pdb -iligpdb IXV_3wz8.pdb -oligpdb M_IXV_3wz8.pdb`|
|Graph of Pocketness|<A HREF="IMAGES/M_3wz8_res.png"><IMG SRC="IMAGES/M_3wz8_res.png" WIDTH=300></A>|`ghecom M -ipdb 3wz8.pdb -opocpdb M_3wz8_poc.pdb -ores M_3wz8_res.txt -clussizeS 4`|

# Usage: Cavity, Pocket, Cave pocket 

|Example|Output|Command|
|---|---|---|
|Clipped surface model of PDB ID:1aon|<A HREF="IMAGES/1aon_surface_clip.jpg"><IMG SRC="IMAGES/1aon_surface_clip.jpg" WIDTH=300></A>||
|Pocket with Rlarge 25 Å|<A HREF="IMAGES/CV_1aon.jpg"><IMG SRC="IMAGES/CV_1aon.jpg" WIDTH=300></A>|`ghecom CV -icif 1aon.cif -gw 4 -rl 25 -cluspock F -opocpdb CV_1aon_pock.pdb -opocmap CV_1aon_pock.map`|
|Cavity with Rlarge= 25 Å and Rsmall= 10 Å|<A HREF="IMAGES/P_1aon.jpg"><IMG SRC="IMAGES/P_1aon.jpg" WIDTH=300></A>|`ghecom P  -icif 1aon.cif -gw 4 -rs 10 -rl 25 -cluspock F -opocpdb P_1aon_pock.pdb -opocmap P_1aon_pock.map P_1aon_pock.map`|
|Cave pocket with Rlarge= 25 Å and Rsmall= 10 Å|<A HREF="IMAGES/CP_1aon.jpg"><IMG SRC="IMAGES/CP_1aon.jpg" WIDTH=300></A>|`ghecom CP -icif 1aon.cif -gw 4 -rs 10 -rl 25 -cluspock F -opocpdb CP_1aon_pock.pdb -opocmap CP_1aon_pock.map`|

#References

1. Kawabata T. Detection of multi-scale pockets on protein surfaces using mathematical morphology. 
  Proteins, 2010,78, 1195-1121.
[PubMed](https://www.ncbi.nlm.nih.gov/pubmed/19938154)
<BR>
 (The primary article to be cited for using the program "ghecom".)

2. Kawabata T, Go N.  Detection of pockets on protein surfaces using small and large probe spheres 
to find putative ligand binding sites. Proteins, 2007, 68,516-529.
[PubMed](https://www.ncbi.nlm.nih.gov/pubmed/17444522)
<BR>
(This article is the reference of the "phecom" program. The basic pocket idea using small and large probes is described in this article.)

3. Kawabata T.
Detection of cave pockets in large molecules: Spaces into which internal probes can enter, but external probes from outside cannot.
Biophys Physicobiol. 2019; 16: 391-406. 
[PubMed](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC6975925/)

4. Masuya M, Doi J. Detection and geometric modeling of molecular surfaces and cavities using digital mathmatical
  morphological operations.  Journal of Molecular Graphics, Vol 13, 331-336, (1995)
[PubMed](https://www.ncbi.nlm.nih.gov/pubmed/8820301)
( The algorithm using mathematical morphology with small and large probes is firstly proposed by this article.)

5. Pettersen EF, Goddard TD, Huang CC, Couch GS, Greenblatt DM, Meng EC, Ferrin TE. J Comput Chem. 2004 Oct;25(13):1605-12.  UCSF Chimera--a visualization system for exploratory research and analysis. 
</BODY>
</HTML>
