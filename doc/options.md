# Options for ghecom
<!--
#COMMAND ghecom -omd_options options.md
#DATE    Dec 20,2026 13:58:12
#LAST_MOD_DATE  2026/12/20
-->
*2026/12/20*
- Contact:Takeshi KAWABATA
- Department of Information Sciences, Tohoku University
- Email : takeshi.kawabata.b8@tohoku.ac.jp
# Simple Usages
```
```
## Options for reading protein atomic structure
|option|type|default|description
|---|---|---|---
|-ipdb|string||input PDB file
|-icif|string||input mmCIF file
|-ch|string|-|Chain ID
|-atmhet|['A','H','B']|A|Read only ATOM 'A', only HETATM 'H', both 'B' 
|-IgnoreHydrogen|['T' or 'F']|T|ignore hydrogen atoms and skip to read hydrogen atoms
|-asym_id|string||label_asym_id for mmCIF file (only for -icif)
|-assembly|string||assembly_id for mmCIF file (only for -icif)
|-model|['S','M']|M|'S':read only single model (for NMR). 'M':read multiple models (for biological unit) 
|-model_num|string|-1|select model number  '-1':no-select '1':model=1 'le2' model<=2
|-gw|float|0.8|grid width
|-ovdwpdb|string||output PDB   file for VdW protein 3D grids
|-ovdwmap|string||output 3Dmap file for VdW protein 3D grids
|-rvdw|['C','B','O','U']|C|vdwRadius type for input PDB file. 'C'hothia1976 'B'ondi1964, 'O'ccupancy, 'U'nified
|-runi|float|2.5|Radius_unified for '-rvdw U' or '-rlig U'
|-opdbin|string||output PDB file for the input atomic model
|-hetNCACOatm|['T','F']|T|If 'T',Change HETATM residues with N,CA,C,O into ATOM.
## Options for reading 3D VOXEL map
|option|type|default|description
|---|---|---|---
## Options for reading ligand protein atomic structure
|option|type|default|description
|---|---|---|---
|-iligpdb|string||input ligand PDB file
|-iligcif|string||input ligand mmCIF file
|-ligatmhet|['A','H','B']|B|Read only ATOM 'A', only HETATM 'H', both 'B' for ligand
|-ligch|string|-|Chain ID for ligand
|-ligasym_id|string||label_asym_id for mmCIF file (only for -iligcif)
|-ligassembly|string||assembly_id for mmCIF file (only for -iligcif)
|-ligrvdw|['C','B','O','U']|C|vdwRadius type for input ligand PDB file. 'C'hothia1976 'B'ondi1964, 'O'ccupancy, 'U'nified
|-ligruni|float|2.5|Radius_unified for '-rlig U'
|-oligpdb|string||output PDB file for ligand with calculated attributes at tFactor
|-oligin|string||output PDB file for input ligand atomic model.
## Options for Dilation(+): X + P
|option|type|default|description
|---|---|---|---
|-rl|float|6.0|Radius for large probe sphere
|-oplpdb|*.pdb||output PDB file for large probe grid
|-imap|[*.map, *.mrc]||Input 3D density map
|-cutoff|float|0.0|Cutoff density value for the 3D map
|-ogpdb|*.pdb||output PDB file for grids
|-ogmap|*.pdb||output 3Dmap file for grids
## Options for Erosion(-):  X - P
|option|type|default|description
|---|---|---|---
|-rl|float|6.0|Radius for large probe sphere
|-oplpdb|*.pdb||output PDB file for large probe grid
|-imap|[*.map, *.mrc]||Input 3D density map
|-cutoff|float|0.0|Cutoff density value for the 3D map
|-ogpdb|*.pdb||output PDB file for grids
|-ogmap|*.pdb||output 3Dmap file for grids
## Options for Closing(cls):  X cls P = (X + P)-P
|option|type|default|description
|---|---|---|---
|-rl|float|6.0|Radius for large probe sphere
|-oplpdb|*.pdb||output PDB file for large probe grid
|-imap|[*.map, *.mrc]||Input 3D density map
|-cutoff|float|0.0|Cutoff density value for the 3D map
|-ogpdb|*.pdb||output PDB file for grids
|-ogmap|*.pdb||output 3Dmap file for grids
## Options for Opening(opn):  X opn P = (X - P)+P
|option|type|default|description
|---|---|---|---
|-rl|float|6.0|Radius for large probe sphere
|-oplpdb|*.pdb||output PDB file for large probe grid
|-imap|[*.map, *.mrc]||Input 3D density map
|-cutoff|float|0.0|Cutoff density value for the 3D map
|-ogpdb|*.pdb||output PDB file for grids
|-ogmap|*.pdb||output 3Dmap file for grids
## Options for Pocket:  [(X cls P) and X^c)] opn S
|option|type|default|description
|---|---|---|---
|-rs|float|1.87|Radius for small probe sphere
|-rl|float|6.0|Radius for large probe sphere
|-opspdb|*.pdb||output PDB file for small probe grid
|-oplpdb|*.pdb||output PDB file for large probe grid
|-imap|[*.map, *.mrc]||Input 3D density map
|-cutoff|float|0.0|Cutoff density value for the 3D map
|-ogpdb|*.pdb||output PDB file for grids
|-ogmap|*.pdb||output 3Dmap file for grids
|-opocpdb|*.pdb||Output PDB file for Grid Points of Pocket
|-opocmap|*.map||Output 3Dmap file for Grid Points of Pocket
|-opropdb|*.pdb||Output PDB file for receptor protein with calculated attributes at tFactor.
|-ores|text||Output Rediue-based property file with calculated Rinaceess/Pocketness
|-orespdb|text||Output PDB file with Rediue-based Rinaceess/Pocketness
|-cluspock|['T','F']|T|Clustering Pockets
|-clussizeS|float(>=0.0)|0.0|Mininum size of pocket cluster, as number of small probe S.
|-clusrank|int(1,2,3..)|-1|rank keep for large clusters. if less than 0, ignore it. 
|-genspheprb|['T','F']|F|Generate 3-contacting spherical probes
|-osphpdb|*.pdb||output PDB file for spherical probes
|-osphdock|*.pdb||output file for spherical probes in DOCK format
|-dclus_spheprobe|float|0.5| dis thre for reducing spherical probes by single linkage clustering
## Options for Multiscale-pocket : argmin_k { [(X cls Pk) and X^c] opn S}
|option|type|default|description
|---|---|---|---
|-rs|float|1.87|Radius for small probe sphere
|-rli|float|2.0|Radius for minimum large probe sphere
|-rlx|float|10.0|Radius for maximum large probe sphere
|-br|float|0.5|bin of large probe radius
|-opspdb|*.pdb||output PDB file for small probe grid
|-omppdb|*.pdb||Output multiscale probe PDB file
|-imap|[*.map, *.mrc]||Input 3D density map
|-cutoff|float|0.0|Cutoff density value for the 3D map
|-ogpdb|*.pdb||output PDB file for grids
|-ogmap|*.pdb||output 3Dmap file for grids
|-opocpdb|*.pdb||Output PDB file for Grid Points of Pocket
|-opocmap|*.map||Output 3Dmap file for Grid Points of Pocket
|-opropdb|*.pdb||Output PDB file for receptor protein with calculated attributes at tFactor.
|-ores|text||Output Rediue-based property file with calculated Rinaceess/Pocketness
|-orespdb|text||Output PDB file with Rediue-based Rinaceess/Pocketness
|-cluspock|['T','F']|T|Clustering Pockets
|-clussizeS|float(>=0.0)|0.0|Mininum size of pocket cluster, as number of small probe S.
|-clusrank|int(1,2,3..)|-1|rank keep for large clusters. if less than 0, ignore it. 
|-genspheprb|['T','F']|F|Generate 3-contacting spherical probes
|-osphpdb|*.pdb||output PDB file for spherical probes
|-osphdock|*.pdb||output file for spherical probes in DOCK format
|-dclus_spheprobe|float|0.5| dis thre for reducing spherical probes by single linkage clustering
|-iligpdb|string||input ligand PDB file
|-iligcif|string||input ligand mmCIF file
|-ligatmhet|['A','H','B']|B|Read only ATOM 'A', only HETATM 'H', both 'B' for ligand
|-ligch|string|-|Chain ID for ligand
|-ligasym_id|string||label_asym_id for mmCIF file (only for -iligcif)
|-ligassembly|string||assembly_id for mmCIF file (only for -iligcif)
|-ligrvdw|['C','B','O','U']|C|vdwRadius type for input ligand PDB file. 'C'hothia1976 'B'ondi1964, 'O'ccupancy, 'U'nified
|-ligruni|float|2.5|Radius_unified for '-rlig U'
|-oligpdb|string||output PDB file for ligand with calculated attributes at tFactor
|-oligin|string||output PDB file for input ligand atomic model.
## Options for cavity: U_k{I_X(C_k[(X^c - P)])} + P
|option|type|default|description
|---|---|---|---
|-rl|float|6.0|Radius for large probe sphere
## Options for Cave-pocket: (Outer[(X + P)^c] + P and  X)^c opn S
|option|type|default|description
|---|---|---|---
## Options for Ligand-Contacting-Volume: [(X + 2P ) and X^c] opn S)
|option|type|default|description
|---|---|---|---
## Options for Protrusion: {[(X cls S)^c cls P] and (X cls S) } opn S 
|option|type|default|description
|---|---|---|---
|-rl|float|6.0|Radius for large probe sphere
|-rsprt|float|1.4|Radius for small probe sphere for protrusion
|-oplpdb|*.pdb||output PDB file for large probe grid
|-imap|[*.map, *.mrc]||Input 3D density map
|-cutoff|float|0.0|Cutoff density value for the 3D map
|-opocpdb|*.pdb||Output PDB file for Grid Points of Pocket
|-opocmap|*.map||Output 3Dmap file for Grid Points of Pocket
|-opropdb|*.pdb||Output PDB file for receptor protein with calculated attributes at tFactor.
|-ores|text||Output Rediue-based property file with calculated Rinaceess/Pocketness
|-orespdb|text||Output PDB file with Rediue-based Rinaceess/Pocketness
|-cluspock|['T','F']|T|Clustering Pockets
|-clussizeS|float(>=0.0)|0.0|Mininum size of pocket cluster, as number of small probe S.
|-clusrank|int(1,2,3..)|-1|rank keep for large clusters. if less than 0, ignore it. 
## Options for Multi-scale protrusion: argmin_k {[(X cls S)^c cls Pk] and (X cls S) } opn S
|option|type|default|description
|---|---|---|---
|-rli|float|2.0|Radius for minimum large probe sphere
|-rlx|float|10.0|Radius for maximum large probe sphere
|-br|float|0.5|bin of large probe radius
|-rsprt|float|1.4|Radius for small probe sphere for protrusion
|-omppdb|*.pdb||Output multiscale probe PDB file
|-opocpdb|*.pdb||Output PDB file for Grid Points of Pocket
|-opocmap|*.map||Output 3Dmap file for Grid Points of Pocket
|-opropdb|*.pdb||Output PDB file for receptor protein with calculated attributes at tFactor.
|-ores|text||Output Rediue-based property file with calculated Rinaceess/Pocketness
|-orespdb|text||Output PDB file with Rediue-based Rinaceess/Pocketness
|-cluspock|['T','F']|T|Clustering Pockets
|-clussizeS|float(>=0.0)|0.0|Mininum size of pocket cluster, as number of small probe S.
|-clusrank|int(1,2,3..)|-1|rank keep for large clusters. if less than 0, ignore it. 
|-iligpdb|string||input ligand PDB file
|-iligcif|string||input ligand mmCIF file
|-ligatmhet|['A','H','B']|B|Read only ATOM 'A', only HETATM 'H', both 'B' for ligand
|-ligch|string|-|Chain ID for ligand
|-ligasym_id|string||label_asym_id for mmCIF file (only for -iligcif)
|-ligassembly|string||assembly_id for mmCIF file (only for -iligcif)
|-ligrvdw|['C','B','O','U']|C|vdwRadius type for input ligand PDB file. 'C'hothia1976 'B'ondi1964, 'O'ccupancy, 'U'nified
|-ligruni|float|2.5|Radius_unified for '-rlig U'
|-oligpdb|string||output PDB file for ligand with calculated attributes at tFactor
|-oligin|string||output PDB file for input ligand atomic model.
## Options for cavity(complement of molecular volume): U_k{I_X(C_k[(X cls P)^c])}
|option|type|default|description
|---|---|---|---
|-rl|float|6.0|Radius for large probe sphere
## Options for Cave-pocket(KG-like definition)
|option|type|default|description
|---|---|---|---
## Options for CavityOrPocket
|option|type|default|description
|---|---|---|---
## Options for Contacting-spheres
|option|type|default|description
|---|---|---|---
## Options for Channel
|option|type|default|description
|---|---|---|---
|-rl|float|6.0|Radius for large probe sphere
|-CHNeighborNum|[6,18,26]|26|neighboring voxel number for 'CH'annel detection.
|-CHAlgoType|['B','D']|B|Algorithm for 'CH'annel detection. 'B'FG, 'D'ijkstra
|-CHStaEnd|['P1','P2','P3','G1','G2','G3']|P1|Start and End point setting.'Pi':i-th PCA axiss, 'Gi':center of gravity--i-th PCA axis
## Options for Interface_pocket_bwn_tro_chains
|option|type|default|description
|---|---|---|---
## Options for Grid_comparison_binary
|option|type|default|description
|---|---|---|---
## Options for Grid_comparison_multiscale
|option|type|default|description
|---|---|---|---
## Options for Grid-vs-Sphere comparison
|option|type|default|description
|---|---|---|---
## Options for Grid-vs-Ligand comparison
|option|type|default|description
|---|---|---|---
## Options for Grid-vs-Grid   comparison
|option|type|default|description
|---|---|---|---
## Options for Grid-to-Volume_map conversion
|option|type|default|description
|---|---|---|---
## Options for Surfacizaton of Grid
|option|type|default|description
|---|---|---|---
## Options for Ligand-grid comparison (-ilg and -igA are required)
|option|type|default|description
|---|---|---|---
## Options for Computation setup
|option|type|default|description
|---|---|---|---
|-ligtfac|['R','P','S','Z']|P|tFactor value for output ligand pdb file. 'R'inacc,'P'ocketness, 'S'hell_acc, 'Z'ero value
|-ligocc|['R','P','S','Z']|R|Occup   value for output ligand pdb file. 'R'inacc,'P'ocketness, 'S'hell_acc, 'Z'ero value
|-neighbor_voxel_num|[6,18,26]|26|neighboring voxel number
|-MAX_MEMORY_MEGA|float|2000.0|maximum memory size in mega byte
|-RecQue|['R','Q']|Q|'R'ecursive or 'Q'ueue for flood-fill or labeling
|-Nmax_cluster|int|5|maximum number of clusters
|-tfac|['R','P','S','Z']|P|tFactor value for output pdb file. 'R'inacc,'P'ocketness, 'S'hell_acc, 'Z'ero value
|-occ|['R','P','S','Z']|R|Occup   value for output pdb file. 'R'inacc,'P'ocketness, 'S'hell_acc, 'Z'ero value
## Options for Help,tutorial,test
|option|type|default|description
|---|---|---|---
|-h|0,1|0|show help message
|-ohtml_options|string||output html file for options
|-otxt_options|string||output txt file for options
|-omd_options|string||output md file for options
|-otxt_values|string||output txt file for assigned values
|-otxt_commands|string||output txt file for example commands
