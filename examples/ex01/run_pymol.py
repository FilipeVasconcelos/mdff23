import __main__
#__main__.pymol_argv = [ 'pymol', '-qc'] # Quiet and no GUI

import sys, time, os
import pymol

pymol.finish_launching()
pymol.cmd.load     ('mdff/POSCAR')
pymol.cmd.load_traj('mdff/XDATCAR',format='XDATCAR')
pymol.cmd.zoom(complete=1)
pymol.cmd.show("cell")
#while True:
#   pymol.cmd.turn('y',1)
#   time.sleep(0.01)
