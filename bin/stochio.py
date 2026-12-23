#!/usr/bin/python3
# -----------------------------------------------------------------------------
# stochio.py : port of calc='stochio' (typedef oxydes) of mdff (stochio.f90)
# number of ions of each element for a target number of ions, from a
# composition in oxydes, and the cubic cell from the density.
# usage : stochio.py control_stochio.s
#   control keys : target_nions <n> density <g/cm^3> def pct|num
#                  lcubic true|false a_o_b <r> a_o_c <r>
#                  sio2 na2o b2o3 la2o3 sro cao al2o3 moo3 p2o5 geo2 <conc>
# -----------------------------------------------------------------------------
import sys

RHO_UNIT = 1.660538782   # g/cm^3 => amu/A^3 (as mdff)
# element : (Z, valence, mass, oxidation number) as oxyde.f90 of mdff
TABPER = {'B':(5,3,10.811,3), 'O':(8,6,15.9994,-2), 'Na':(11,7,22.9898,1),
          'Al':(13,3,26.9815,3), 'Si':(14,4,28.086,4), 'P':(15,5,30.9738,5),
          'Ca':(20,8,40.08,2), 'Ge':(32,4,72.630,4), 'Sr':(38,2,87.62,2),
          'Mo':(42,14,95.95,6), 'La':(57,9,138.90547,3)}
ELEM_ORDER = sorted(TABPER, key=lambda e: TABPER[e][0])
# oxydes in the order of oxyde.f90 : name, cation, n cation, n oxygen
OXYDES = [('B2O3','B',2,3), ('Na2O','Na',2,1), ('Al2O3','Al',2,3), ('SiO2','Si',1,2),
          ('P2O5','P',2,5), ('CaO','Ca',1,1), ('GeO2','Ge',1,2), ('La2O3','La',2,3),
          ('SrO','Sr',1,1), ('MoO3','Mo',1,3)]

def read_control(filename):
    p = {'target_nions':0, 'density':0.0, 'def':'pct', 'lcubic':True, 'a_o_b':1.0, 'a_o_c':1.0}
    for ox in OXYDES: p[ox[0].lower()] = 0.0
    with open(filename) as f:
        for line in f:
            w = line.split('#')[0].split()
            if len(w) < 2: continue
            k = w[0]
            if k == 'target_nions': p[k] = int(w[1])
            elif k in ('density','a_o_b','a_o_c') or k in p: 
                if k == 'def': p[k] = w[1]
                elif k == 'lcubic': p[k] = w[1].lower() in ('true','t','yes','y')
                else: p[k] = float(w[1])
    return p

def main():
    p = read_control(sys.argv[1])
    relcon = [p[ox[0].lower()] for ox in OXYDES]
    print('stochio from oxydes input')
    nox = sum(1 for r in relcon if r != 0.0)
    print('number of oxydes : %5d' % nox)
    print('ntypes           : %5d' % (nox+1))
    if p['def'] == 'pct': relcon = [r/100.0 for r in relcon]
    if sum(relcon) - 1.0 > 1e-6:
        sys.exit('ERROR sum of oxydes not 100 %% : %e' % sum(relcon))
    save_target = p['target_nions']
    target = save_target + 1
    ntot = 0
    while ntot != save_target and target > 0:
        target -= 1
        ntot = sum(int(target*r)*(ox[2]+ox[3]) for ox, r in zip(OXYDES, relcon) if r != 0.0)
    if target <= 0:
        sys.exit('could not found configuration for the requested number ions : %d' % save_target)
    print('target found :%5d' % target)
    nel = {e:0 for e in TABPER}
    for ox, r in zip(OXYDES, relcon):
        if r == 0.0: continue
        nel[ox[1]] += int(target*r)*ox[2]
        nel['O']   += int(target*r)*ox[3]
    charge = sum(nel[e]*TABPER[e][3] for e in TABPER)
    if charge != 0:
        sys.exit('ERROR total charge is not zero : %d' % charge)
    print('#elem     nsites')
    total = 0
    for e in ELEM_ORDER:
        if nel[e]:
            total += nel[e]
            print('%5s%10d' % (e, nel[e]))
    print('%5s%10d' % ('total', total))
    sum_sto = sum(nel[ox[1]]//ox[2] for ox in OXYDES)
    exact = True
    rat = {}
    for ox, r in zip(OXYDES, relcon):
        if r == 0.0: continue
        rat[ox[0]] = (nel[ox[1]]//ox[2]) / sum_sto
        if rat[ox[0]] != r: exact = False
    print()
    print('#stoichiometry is EXACT' if exact else '#stoichiometry is APPROXIMATED')
    print('#oxyde    current(%)      wanted(%)           nb of oxyde (mole)')
    for ox, r in zip(OXYDES, relcon):
        if r == 0.0: continue
        print('%-4s%14.3f%14.3f%20d' % (ox[0], rat[ox[0]]*100, r*100, nel[ox[1]]//ox[2]))
    print()
    if p['density'] == 0.0:
        print('No density in input file')
        return
    totmass = sum(TABPER[e][2]*nel[e] for e in TABPER)
    nbands = sum(TABPER[e][1]*nel[e] for e in TABPER)
    print('           Z     valence    mass    element       nb ele')
    for e in ELEM_ORDER:
        if nel[e]:
            print('%5d%5d%8.3f          %-2s%8d' % (TABPER[e][0], TABPER[e][1], TABPER[e][2], e, nel[e]))
    print()
    volume = totmass / p['density'] * RHO_UNIT
    acell = (volume / p['a_o_b'] / p['a_o_c'])**(1.0/3.0)
    print('NBANDS        = %12d' % (nbands//2))
    print('density       = %12.4f g/cm^3 ' % p['density'])
    print('total mass    = %12.4f [a.m]  ' % totmass)
    print('volume        = %12.4f A ' % volume)
    if p['lcubic']:
        print('cell param. a = %12.4f A ' % acell)
    else:
        print('cell param. a = %16.8f A ' % acell)
        print('cell param. b = %16.8f A ' % (acell*p['a_o_b']))
        print('cell param. c = %16.8f A ' % (acell*p['a_o_c']))

if __name__ == '__main__':
    main()
