#!/usr/bin/python3

import sys
import random
import argparse
import math as m
from config import Config 
from config import Ion 

atype=[]
itype=[]
u=[]
v=[]
w=[]

# options parsing 
parser = argparse.ArgumentParser()
parser.add_argument("-q", "--quiet", action="store_false", dest="verbose", default=True,help="don't print status messages to stdout")
# nions
parser.add_argument("-n", "--nions", type=int, dest="nions", help="number of ions in the box")
# atype
parser.add_argument("-t", "--atype", type=str, dest="satype", help="list of ion types name ( same order that itype)")
# itype
parser.add_argument("-i", "--itype", type=str, dest="sitype", help="list of number of ions of each type (same order than atype)")
# u 
parser.add_argument("-a", "--acell", type=str, dest="su", help="a vector of the box ")
# v 
parser.add_argument("-b", "--bcell", type=str, dest="sv", help="b vector of the box ")
# w
parser.add_argument("-c", "--ccell", type=str, dest="sw", help="c vector of the box ")
# cubic
parser.add_argument("--cubic", action="store_true", dest="cubic", default=False,help="cubic cell")
# cell
parser.add_argument("--cell", type=float, dest="cell", default=None,help="cubic cell parameters")
# random 
parser.add_argument("--random", action='store_true', dest="random", default=False,help="random structures")
# fcc
parser.add_argument("--fcc", action='store_true', dest="fcc", default=False,help="face-centered cubic structures")
# sc 
parser.add_argument("--sc", action='store_true', dest="sc", default=False,help="simple cubic structures")
# bcc
parser.add_argument("--bcc", action='store_true', dest="bcc", default=False,help="body-centered cubic structures")
args = parser.parse_args()

if not args.nions :
    parser.error('Number of ions needed --nions')

if not args.satype :
    parser.error('List of ion types name needed --atype')

if not args.sitype :
    parser.error('List of number of ions per type needed --itype')

if not args.random and not args.cubic :
    parser.error('some type of structures is needed')

if args.cubic :
    if not args.cell :
         parser.error('Cubic cell parameters needed --cell')
    if not args.fcc and not args.sc and not args.bcc:
        parser.error('some type of cubic structures is needed (fcc,sc,bcc)')
else:
    if not args.su or not args.sv or not args.sw  :
        parser.error('cell parameters needed --acell --bcell --ccell')


if args.verbose :
    print(60*"=")
    print("random_struct in box")
    print("author : fmv")
    print("email  : filipe.manuel.vasconcelos@gmail.com")
    print(60*"=")

atype=args.satype.split()
itype=[ int(item) for item in args.sitype.split() ]
if args.cubic :
    u    =[ args.cell, 0.0         , 0.0          ]
    v    =[ 0.0         , args.cell, 0.0          ]
    w    =[ 0.0         , 0.0         , args.cell ]
else  :
    u    =[ float(item) for item in args.su.split() ]
    v    =[ float(item) for item in args.sv.split() ]
    w    =[ float(item) for item in args.sw.split() ]

ions=[]
outputfile="POSFF"
if args.random:
    system="RAND"
if args.sc:
    system="SC"
if args.fcc:
    system="FCC"

conf = Config(ions=ions,u=u,v=v,w=w,system=system,nion=args.nions,ntype=len(atype),
              types=atype,natmpertype=itype,coord_format='Direct')
for ia in range(conf.nion):
        conf.ions.append ( Ion ( index_ion=ia ) )
conf.typeinfo_init()

# random structure in the box
if args.random:
    for ia in range(conf.nion):
        x = random.random()
        y = random.random()
        z = random.random()
        conf.move(ia,pos=[x,y,z])

if args.sc :
    n=m.ceil(conf.nion**(1/3))
    diff=n**3-conf.nion
    noeuds=[]
    for i in range(n):
        for j in range(n):
            for k in range(n):
                noeuds.append((i/n,j/n,k/n))
if args.fcc :
    n=m.ceil((conf.nion/4)**(1/3))
    diff=4*n**3-conf.nion
    noeuds=[]
    for i in range(n):
        for j in range(n):
            for k in range(n):
                noeuds.append((i/n,j/n,k/n))
                noeuds.append(((i+0.5)/n,j/n,k/n))
                noeuds.append((i/n,(j+0.5)/n,k/n))
                noeuds.append((i/n,j/n,(k+0.5)/n))
if args.sc or args.fcc :
    random.shuffle(noeuds)
    ia=0
    while len(noeuds)>diff:
        conf.move(ia,pos=list(noeuds.pop()))
        ia+=1

conf.write_POSFF('POSFF.'+system)
print("POSFF."+system+" generated")

