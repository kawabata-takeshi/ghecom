#!/usr/bin/python3
#
# <respock_svg.py>
#

import sys
import os
import math
import re
from datetime import datetime

LastModDate = "2026/10/19"

def read_option(argv,opt_dic):
  now = datetime.now()
  opt_dic['START_DATE'] = now.strftime("%Y/%m/%d %H:%M:%S")
  opt_dic['COMMAND'] = argv[0]
  for i in range(1,len(argv)):
    opt_dic['COMMAND'] += ' '
    opt_dic['COMMAND'] += argv[i]
    if (argv[i][0]=='-'):
      if ((i+1)<len(argv)):
        if (argv[i+1][0]!='-'):
          opt_dic[argv[i][1:]] = argv[i+1]


def read_residue_based_pocket_file(ifname,prop,dat,index_list):
## >> FILE FORMAT EXAMPLE <<
##COMMENT INPUT_RECEPTOR_PDB_FILE:/usr/local/apache2/htdocs/ghecomout/TMPOUT/2319_rep.pdb
##COMMENT NATOM_OF_RECEPTOR:2316
##COMMENT grid_width  0.800 A VdW volume: 53665 grids, 27476.48 AAA
##COMMENT MIN_RLARGE:2.000000
##COMMENT MAX_RLARGE:6.000000
##COMMENT BIN_RLARGE:0.500000
##COMMENT MULSC_PROBE:   0 th for Radius  0.000 angstrom (VdW Volume)
##COMMENT MULSC_PROBE:   1 th for Radius  2.000 angstrom
##COMMENT MULSC_PROBE:   2 th for Radius  2.500 angstrom
##COMMENT MULSC_PROBE:   3 th for Radius  3.000 angstrom
##COMMENT MULSC_PROBE:   4 th for Radius  3.500 angstrom
##COMMENT MULSC_PROBE:   5 th for Radius  4.000 angstrom
##COMMENT MULSC_PROBE:   6 th for Radius  4.500 angstrom
##COMMENT MULSC_PROBE:   7 th for Radius  5.000 angstrom
##COMMENT MULSC_PROBE:   8 th for Radius  5.500 angstrom
##COMMENT MULSC_PROBE:   9 th for Radius  6.000 angstrom
##COMMENT RSMALL: 1.870
##COMMENT INPUT_LIGAND_PDB_FILE:/usr/local/apache2/htdocs/ghecomout/TMPOUT/2319_lig.pdb
##COMMENT NATOM_OF_LIGAND:11
##COLUMN  1|RNUM              |Residue Number
##COLUMN  2|CHAIN             |Chain Identifier
##COLUMN  3|RES               |Three-letter residue name
##COLUMN  4|shellAcc          |shell accessibility (%)
##COLUMN  5|Rinacc            |averaged Rinaccess (A)
##COLUMN  6|Natom             |Number of atoms
##COLUMN  7|Natom_contact     |Number of contacting atoms with ligand
##COLUMN  8|pocketness        |sum of 1/[Rpocket] /(1/[Rmin]*[vol of shell]) (%)
##COLUMN  9|pocketness_clus 1 |sum of 1/[Rpocket_for_pocketcluster 1] /(1/[Rmin]*[vol of shell]) (%)
##COLUMN 10|pocketness_clus 2 |sum of 1/[Rpocket_for_pocketcluster 2] /(1/[Rmin]*[vol of shell]) (%)
##COLUMN 11|pocketness_clus 3 |sum of 1/[Rpocket_for_pocketcluster 3] /(1/[Rmin]*[vol of shell]) (%)
##COLUMN 12|pocketness_clus 4 |sum of 1/[Rpocket_for_pocketcluster 4] /(1/[Rmin]*[vol of shell]) (%)
##COLUMN 13|pocketness_clus 5 |sum of 1/[Rpocket_for_pocketcluster 5] /(1/[Rmin]*[vol of shell]) (%)
#   1  A MET  61.20  3.386  8  0   2.40   0.00   0.00   0.00   0.00   0.00
#   2  A GLU  80.25  6.769  9  0   0.59   0.00   0.00   0.00   0.00   0.00
#   3  A ASN  61.27  4.237  8  0   0.16   0.00   0.00   0.00   0.00   0.00
#   4  A PHE  54.60  2.193 11  0   2.91   0.00   0.00   0.00   0.00   0.00
#   5  A GLN  63.64  4.649  9  0   0.48   0.00   0.00   0.00   0.00   0.00
#   6  A LYS  69.36  4.919  9  0   2.48   0.00   0.00   0.00   0.00   0.00
#   7  A VAL  64.30  4.766  7  0   0.17   0.17   0.00   0.00   0.00   0.00
#   8  A GLU  67.61  5.250  9  0   2.65   2.65   0.00   0.00   0.00   0.00
#   9  A LYS  68.99  5.715  9  0   0.57   0.57   0.00   0.00   0.00   0.00
#  10  A ILE  63.04  2.979  8  5  14.42  14.42   0.00   0.00   0.00   0.00
#  11  A GLY  56.03  2.965  4  3   8.89   8.89   0.00   0.00   0.00   0.00
#:
# 296  A LEU  46.03  2.099  8  0   1.16   0.66   0.00   0.00   0.00   0.00
# 297  A ARG  71.62  5.041 11  0   4.30   1.09   0.00   0.00   0.00   0.00
# 298  A LEU  77.58  6.127  9  0   3.91   3.91   0.00   0.00   0.00   0.00


##COMMENT INPUT_RECEPTOR_PDB_FILE:/usr/local/apache2/htdocs/ghecomout/TMPOUT/2319_rep.pdb
##COMMENT NATOM_OF_RECEPTOR:2316

  One_from_Three = {'ALA':'A','CYS':'C','ASP':'D','GLU':'E','PHE':'F','GLY':'G','HIS':'H','ILE':'I','LYS':'K','LEU':'L','MET':'M','ASN':'N','PRO':'P','GLN':'Q','ARG':'R','SER':'S','THR':'T','VAL':'V','TRP':'W','TYR':'Y'} 

  if (os.access(ifname,os.F_OK)==False):
    print("#ERROR:Can't open res_based_pocketfile '%s'"%(ifname))
    return 0
  f = open(ifname)
  n = 0
  for line in f:
    if (line.startswith("#COMMENT INPUT_RECEPTOR_PDB_FILE:")):
      prop['INPUT_RECEPTOR_PDB_FILE'] = line[34:]
    if (line.startswith("#COMMENT NATOM_OF_RECEPTOR:")):
      prop['NATOM_OF_RECEPTOR'] = int(line[27:])
    if (line.startswith("#COMMENT MIN_RLARGE:")):
      prop['MIN_RLARGE'] = float(line[20:])
    if (line.startswith("#COMMENT MAX_RLARGE:")):
      prop['MAX_RLARGE'] = float(line[20:])
    if (line.startswith("#COMMENT BIN_RLARGE:")):
      prop['BIN_RLARGE'] = float(line[20:])

    if (line.startswith('#')==0) and (len(line)>10):
      line = line.rstrip('\n')
      field = line.split()
      L = len(field)
      index = field[0] + ':' + field[1]
      index_list.append(index)
      dat[index] = {}
      dat[index]['NUM']         = n  
      dat[index]['RNUM']        = field[0] 
      dat[index]['CHAIN']       = field[1]
      dat[index]['RES']         = field[2]
      if (field[2] in One_from_Three):
        dat[index]['SEQ'] = One_from_Three[field[2]]
      else:  
        dat[index]['SEQ'] = 'X'
      dat[index]['ShellAcc']    = float(field[3])
      dat[index]['Rinacc']      = float(field[4])
      dat[index]['Natom']         = int(field[5])
      dat[index]['Natom_contact'] = int(field[6])
      dat[index]['pocketness']  = float(field[7])
      if (L>8): 
        dat[index]['pocketness_clus1']  = float(field[8])
      if (L>9): 
        dat[index]['pocketness_clus2']  = float(field[9])
      if (L>10): 
        dat[index]['pocketness_clus3']  = float(field[10])
      if (L>11): 
        dat[index]['pocketness_clus4']  = float(field[11])
      if (L>12): 
        dat[index]['pocketness_clus5']  = float(field[12])
      n += 1
  pass

def svg_draw_line(of,x1,y1,x2,y2, fill='#000000',width='1'):
  of.write('  <line x1="%s" y1="%s" x2="%s" y2="%s" stroke="%s" stroke-width="%s"/>\n'%(x1,y1,x2,y2,fill,width))
  pass

def svg_draw_text(of,x,y,string,size='10',font='',fill=''):
  of.write('  <text x="%s" y="%s" fill="%s" font-size="%s">\n'%(x,y,fill,size))
  of.write('  %s\n'%(string))
  of.write('  </text>\n')
  pass

############
### MAIN ###
############

OPT = {}
OPT['ires'] = ''
OPT['osvg'] = 'out.svg'
OPT['gxa'] =  9.0
OPT['gya'] = 11.0
OPT['Y']   = 200
OPT['ruleY'] = 5.0
OPT['font'] = 'courR10.pil'
#OPT['gmgnYtop']     = int(90)
OPT['gmgnYtop']     = int(120)
OPT['gmgnYbottom']  = int(20)
OPT['gmgnXleft']    = int(50)
OPT['gmgnXright']   = int(50)
OPT['nxa']            = int(120)
OPT['PID'] = ''

if (len(sys.argv)<2):
  print("respock_svg.py <options>")
  print("  to make a graph SVG for residue-based property")
  print("  coded by T.Kawabata.  LastModDate:%s"%(LastModDate))
  print("<options>")
  print(" -ires  : input residue-based pocketness file[%s]"%(OPT['ires']))
  print(" -PID   : process id [%s]"%(OPT['PID']))
  print(" -of    : output image file name (stdout, websvg) [%s]"%(OPT['osvg']))
  print(" -nxa   :  max amino acids per one line [%d]"%(OPT['nxa']))
  print(" -font  : fontname [%s]"%(OPT['font']))
  print(" -gxa   :  x-width for one amino acids [%f]"%(OPT['gxa']))
  print(" -gya   :  y-width for one amino acids [%f]"%(OPT['gya']))
  print(" -gmgnXleft  : mgn width for X left   [%d]"%(OPT['gmgnXleft']))
  print(" -gmgnXright : mgn width for X right  [%d]"%(OPT['gmgnXright']))
  print(" -gmgnYtop   : mgn width for Y top    [%d]"%(OPT['gmgnYtop']))
  print(" -gmgnYbottom: mgn width for Y bottom [%d]"%(OPT['gmgnYbottom']))
  print(" -ruleY: width for ruler Y [%f]"%(OPT['ruleY']))
  sys.exit(1)

read_option(sys.argv,OPT)

#print "Content-type: text/html\n\n<HTML><BODY><PRE>";
#for k in (OPT.keys()):
#  print "%s %s"%(k,OPT[k])
#print "</PRE></BODY></HTML>"
#sys.exit(1);
OPT['nxa']   = int(OPT['nxa'])
OPT['ruleY'] = float(OPT['ruleY'])

#col_pock  = (128,128,128)
#col_pock1 = (255,0,0)
#col_pock2 = (0,0,255)
#col_pock3 = (0,200,0)
#col_pock4 = (255,200,0)
#col_pock5 = (0,255,255)
col_pock  = '#808080'
col_pock1 = '#FF0000'
col_pock2 = '#0000FF'
col_pock3 = '#00C8FF'
col_pock4 = '#FFC800'
col_pock5 = '#00FFFF'


### (1) read residue-based pocketness ###
iresfile  = OPT['ires']

pockdat = {}
pockprop = {}
indexlist = []
read_residue_based_pocket_file(iresfile,pockprop,pockdat,indexlist)
if (len(indexlist)==0):
  sys.exit(1)

min_pock = 0.0
max_pock = 0.0
init = 1
for index in (indexlist):
  #print "%s"%(index)
  pock = pockdat[index]['pocketness']
  if (init==0) and (pock<min_pock):
    min_pock = pock

  if (init==0) and (pock>max_pock):
    max_pock = pock

  if (init==1):
    min_pock = pock  
    max_pock = pock  
    init = 0

max_pock = OPT['ruleY']*(int(max_pock/OPT['ruleY']))

range_pock = max_pock - min_pock
Nres = len(indexlist)

### (2) prepare image ###
if (OPT['osvg']!= '') and (OPT['osvg'] != 'stdout') and (OPT['osvg'] != 'websvg'):
  print("-->'%s'"%(OPT['osvg']))
  of = open(OPT['osvg'],'w') 

if (OPT['osvg'] == 'stdout'):
  #im.save(sys.stdout,"PNG")
  of = sys.stdout

if (OPT['osvg'] == 'websvg'):
  of = sys.stdout
  #of.write("Content-type: text/html\n\n")
  of.write("Content-type: image/svg+xml\n\n")


of.write('<?xml version="1.0"?>\n')
of.write('<!DOCTYPE svg PUBLIC "-//W3C//DTD SVG 1.1//EN"\n')
of.write('   "http://www.w3.org/Graphics/SVG/1.1/DTD/svg11.dtd">\n')
of.write("\n")
of.write("<!--\n")
of.write("#COMMAND %s\n"%(OPT['COMMAND']))
of.write("#DATE    %s\n"%(OPT['START_DATE']))
of.write("-->\n")

Nrow  = int(Nres / OPT['nxa'])
if (Nres%OPT['nxa'])>0:
  Nrow += 1  

#print "Nres %d nxa %d Nrow %d Nres%%nxa %d"%(Nres,OPT['nxa'],Nrow,Nres%OPT['nxa'])

sizeX       = int(OPT['gxa'] * OPT['nxa']) + OPT['gmgnXleft'] + OPT['gmgnXright']
sizeYonerow = OPT['Y'] + OPT['gya']*5 + OPT['gmgnYbottom']
sizeY       = int(sizeYonerow*Nrow   + OPT['gmgnYtop'] + OPT['gmgnYbottom'])


#print "Nres %d min_pock %f max_pock %f sizeX %d sizeY %d"%(Nres,min_pock, max_pock, sizeX,sizeY)
#im   = Image.new("RGB",(sizeX,sizeY),(255,255,255))

of.write('<svg width="%d" height="%d"\n'%(sizeX,sizeY))
of.write('  xmlns="http://www.w3.org/2000/svg"\n')
of.write('  xmlns:xlink="http://www.w3.org/1999/xlink">\n')
of.write('  <title>Graph of pocketness generated by GHECOM program(%s)</title>\n'%(OPT['START_DATE']))



#im   = Image.new("RGB",(sizeX,sizeY),(155,120,120))
#draw = ImageDraw.Draw(im)
#myfont = ImageFont.load(OPT['font']) 
gx_left   = OPT['gmgnXleft']
gx_right  = int(OPT['gxa']*OPT['nxa']) + OPT['gmgnXleft']

## (2) draw legends ##

gy0 = 30
svg_draw_line(of,gx_left,gy0+OPT['gya'],gx_left+100,gy0+OPT['gya'],fill=col_pock,width=1)
svg_draw_text(of,gx_left+110,gy0+OPT['gya']*1.0,"pocketness",font="myfont",fill=(0,0,0))

svg_draw_line(of,gx_left,gy0+OPT['gya']*2,gx_left+100,gy0+OPT['gya']*2,fill=col_pock1,width=2)
svg_draw_text(of,gx_left+110,gy0+OPT['gya']*2.0,"pocketness_for_cluster1",font="myfont",fill=(0,0,0))

svg_draw_line(of,gx_left,gy0+OPT['gya']*3,gx_left+100,gy0+OPT['gya']*3,fill=col_pock2,width=2)
svg_draw_text(of,gx_left+110,gy0+OPT['gya']*3.0,"pocketness_for_cluster2",font="myfont",fill=(0,0,0))

svg_draw_line(of,gx_left,gy0+OPT['gya']*4,gx_left+100,gy0+OPT['gya']*4,fill=col_pock3,width=2)
svg_draw_text(of,gx_left+110,gy0+OPT['gya']*4.0,"pocketness_for_cluster3",font="myfont",fill=(0,0,0))

svg_draw_line(of,gx_left,gy0+OPT['gya']*5,gx_left+100,gy0+OPT['gya']*5,fill=col_pock4,width=2)
svg_draw_text(of,gx_left+110,gy0+OPT['gya']*5.0,"pocketness_for_cluster4",font="myfont",fill=(0,0,0))

svg_draw_line(of,gx_left,gy0+OPT['gya']*6,gx_left+100,gy0+OPT['gya']*6,fill=col_pock5,width=2)
svg_draw_text(of,gx_left+110,gy0+OPT['gya']*6.0,"pocketness_for_cluster5",font="myfont",fill=(0,0,0))

## (3) svg_draw_lines of pocketness ##
chain0 = ''
for r in range(Nrow):
  N = 0
  pock_pre  = -1.0
  pock1_pre = -1.0
  pock2_pre = -1.0
  pock3_pre = -1.0
  pock4_pre = -1.0
  pock5_pre = -1.0

  ## draw ruler horizontal lines ##
  gy_bottom = int(OPT['Y'] + OPT['gmgnYtop'] + sizeYonerow *r)
  for i in range(int((max_pock - min_pock)/OPT['ruleY'])+1):
    gy   = int(OPT['Y'] * (1.0 - (OPT['ruleY']*i - min_pock)/range_pock)) + OPT['gmgnYtop'] + sizeYonerow * r
    #print "r %d i %d gy %d OPT 'Y' %d ruleY %f Y/ruleY %f"%(r,i,gy,OPT['Y'],OPT['ruleY'],OPT['Y']/OPT['ruleY'])
    #svg_draw_line(of,gx_left,gy,gx_right,gy,fill=(180,180,180))
    #svg_draw_text(of,gx_left-OPT['gxa']*3,gy,"%.0f"%(OPT['ruleY']*i) ,font="myfont",fill=(180,180,180))
    svg_draw_line(of,gx_left,gy,gx_right,gy,fill='#B4B4B4')
    svg_draw_text(of,gx_left-OPT['gxa']*3,gy,"%.0f"%(OPT['ruleY']*i) ,font="myfont",fill='#B4B4B4')

  for i in range(OPT['nxa']):
    of.write('<!-- i %d/%d -->\n'%(i,OPT['nxa']))
    j = r * OPT['nxa'] + i

    if (j<Nres):
      index = indexlist[j]
      [rnum,chain] = index.split(':')

      pock  = float(pockdat[index]['pocketness'])
      pock1 = float(pockdat[index]['pocketness_clus1'])
      pock2 = float(pockdat[index]['pocketness_clus2'])
      pock3 = float(pockdat[index]['pocketness_clus3'])
      pock4 = float(pockdat[index]['pocketness_clus4'])
      pock5 = float(pockdat[index]['pocketness_clus5'])


      gx0 = int(OPT['gxa']*(i-1)) + OPT['gmgnXleft']
      gx  = int(OPT['gxa']*i)     + OPT['gmgnXleft']
      gy0 = int(OPT['Y'] * (1.0 - (pock_pre - min_pock)/range_pock)) + OPT['gmgnYtop'] + sizeYonerow * r
      gy  = int(OPT['Y'] * (1.0 - (pock  - min_pock)   /range_pock)) + OPT['gmgnYtop'] + sizeYonerow * r
 
      ## draw bar for pocketness ##   
      svg_draw_line(of,gx,gy,gx,gy_bottom,fill=col_pock)
 
      ## draw 'oresen'-line for pocketness ##   
      #if (pock_pre>=0.0):
      #  svg_draw_line(of,gx0,gy0,gx,gy,fill=(0,0,0))


      ## draw 'oresen'-line for pocketness_clus1 ##   
      gy0 = int(OPT['Y'] * (1.0 - (pock1_pre - min_pock)/range_pock)) + OPT['gmgnYtop'] + sizeYonerow * r
      gy  = int(OPT['Y'] * (1.0 - (pock1  - min_pock)   /range_pock)) + OPT['gmgnYtop'] + sizeYonerow * r
      if (pock1_pre>=0.0) and (chain==chain0):
        svg_draw_line(of,gx0,gy0,gx,gy,fill=col_pock1,width=2)

      ## draw 'oresen'-line for pocketness_clus2 ##   
      gy0 = int(OPT['Y'] * (1.0 - (pock2_pre - min_pock)/range_pock)) + OPT['gmgnYtop'] + sizeYonerow * r
      gy  = int(OPT['Y'] * (1.0 - (pock2  - min_pock)   /range_pock)) + OPT['gmgnYtop'] + sizeYonerow * r
      if (pock2_pre>=0.0) and (chain==chain0):
        svg_draw_line(of,gx0,gy0,gx,gy,fill=col_pock2,width=2)

      ## draw 'oresen'-line for pocketness_clus3 ##   
      gy0 = int(OPT['Y'] * (1.0 - (pock3_pre - min_pock)/range_pock)) + OPT['gmgnYtop'] + sizeYonerow * r
      gy  = int(OPT['Y'] * (1.0 - (pock3  - min_pock)   /range_pock)) + OPT['gmgnYtop'] + sizeYonerow * r
      if (pock3_pre>=0.0) and (chain==chain0):
        svg_draw_line(of,gx0,gy0,gx,gy,fill=col_pock3,width=2)

      ## draw 'oresen'-line for pocketness_clus4 ##   
      gy0 = int(OPT['Y'] * (1.0 - (pock4_pre - min_pock)/range_pock)) + OPT['gmgnYtop'] + sizeYonerow * r
      gy  = int(OPT['Y'] * (1.0 - (pock4  - min_pock)   /range_pock)) + OPT['gmgnYtop'] + sizeYonerow * r
      if (pock4_pre>=0.0) and (chain==chain0):
        svg_draw_line(of,gx0,gy0,gx,gy,fill=col_pock4,width=2)

      ## draw 'oresen'-line for pocketness_clus5 ##   
      gy0 = int(OPT['Y'] * (1.0 - (pock5_pre - min_pock)/range_pock)) + OPT['gmgnYtop'] + sizeYonerow * r
      gy  = int(OPT['Y'] * (1.0 - (pock5  - min_pock)   /range_pock)) + OPT['gmgnYtop'] + sizeYonerow * r
      if (pock5_pre>=0.0) and (chain==chain0):
        svg_draw_line(of,gx0,gy0,gx,gy,fill=col_pock5,width=2)

      ## draw one-character sequence ##   
      gxtext  = int(OPT['gxa']*i - OPT['gxa']/2.0)     + OPT['gmgnXleft']
      svg_draw_text(of,gxtext, gy_bottom,pockdat[index]['SEQ'] , font="myfont",fill=(0,0,0))
 
      ## draw residue number and chain ##   
      if (int(rnum)%10==0) or (chain != chain0):
        #rnum = ' ' * (4-len(rnum)) + rnum 
        for i in range(len(rnum)):
          sym = rnum[i]
          svg_draw_text(of,gxtext, gy_bottom + OPT['gya']*(i+1),sym, font="myfont",fill=(0,0,0))

        svg_draw_text(of,gxtext, gy_bottom + OPT['gya']*(len(rnum)+1),chain, font="myfont",fill=(0,0,0))

 
      pock_pre  = pock
      pock1_pre = pock1
      pock2_pre = pock2
      pock3_pre = pock3
      pock4_pre = pock4
      pock5_pre = pock5
      chain0    = chain

    ## draw bottom line ##
    svg_draw_line(of,gx_left,gy_bottom,gx_right,gy_bottom,fill=col_pock,width=2)


## (4) close image  ##

of.write('\n</svg>\n')

if (OPT['osvg']!= '') and (OPT['osvg'] != 'stdout') and (OPT['osvg'] != 'websvg'):
  of.close()
