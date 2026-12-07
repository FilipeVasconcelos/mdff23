#!/usr/bin/env python3
"""Check a CSVR (stochastic velocity rescaling) run against an NVE run.

usage : csvr_check.py OSZIFF_csvr OSZIFF_nve natm T0[K] dt[ps] taucsvr[ps]

OSZIFF holds two lines per step :
  step  time  Etot      Ekin      Utot  U_nb   U_coul
  step  T     Pressure  Pvir_nb   Pvir_coul Omega Htot
"""
import sys
import numpy as np

BOLTZ = 8.61734229648141e-05  # eV/K (constants.h)


def read_osziff(fn):
    rows = [l.split() for l in open(fn)
            if l.split() and l.split()[0].isdigit()]
    a, b = rows[0::2], rows[1::2]
    step = np.array([int(x[0]) for x in a])
    etot = np.array([float(x[2]) for x in a])
    ekin = np.array([float(x[3]) for x in a])
    temp = np.array([float(x[1]) for x in b])
    htot = np.array([float(x[6]) for x in b])
    return step, etot, ekin, temp, htot


def main():
    fcsvr, fnve = sys.argv[1], sys.argv[2]
    natm, T0, dt, tau = int(sys.argv[3]), float(sys.argv[4]), float(sys.argv[5]), float(sys.argv[6])
    ndeg = 3 * natm - 3

    step, etot, ekin, temp, htot = read_osziff(fcsvr)
    nfreq = step[1] - step[0]
    prod = step >= step[-1] // 5          # discard the first 20 % (equilibration)

    print(f"CSVR run ({fcsvr}), N = {natm}, T0 = {T0} K, taucsvr = {tau} ps")
    print(f"  <T>                = {temp[prod].mean():10.3f} K  (expected T0*(3N-3)/3N = {T0 * ndeg / (3 * natm):.3f} K)")
    print(f"  std(K)/<K>         = {ekin[prod].std() / ekin[prod].mean():10.4f}    "
          f"(canonical sqrt(2/(3N-3)) = {np.sqrt(2.0 / ndeg):.4f})")
    print(f"  std(Etot)          = {etot[prod].std():10.3e} eV (Etot is NOT conserved)")
    print(f"  std(Htot)          = {htot.std():10.3e} eV (Htot = Etot + csvr_conint)")
    drift = np.polyfit(step, htot, 1)[0] * 1000
    print(f"  Htot drift         = {drift:10.3e} eV / 1000 steps")

    # effective relaxation time : per call, the thermostat changes K by
    # (1 - exp(-dt/tau)) * (sigma - K) + noise  (Bussi et al. eq. A7)
    if nfreq == 1:
        sigma = ndeg * BOLTZ * T0 / 2.0
        dk = -np.diff(htot - etot)            # = K_new - K_old of the thermostat
        x = sigma - ekin[:-1]
        a = (x @ dk) / (x @ x)
        print(f"  tau effective      = {-dt / np.log(1.0 - a):10.4f} ps   (taucsvr = {tau} ps)")
    else:
        print("  tau effective      : needs fprint 1")

    step, etot, ekin, temp, htot = read_osziff(fnve)
    print(f"NVE reference run ({fnve})")
    print(f"  <T>                = {temp[step >= step[-1] // 5].mean():10.3f} K")
    print(f"  std(Etot)          = {etot.std():10.3e} eV")
    drift = np.polyfit(step, etot, 1)[0] * 1000
    print(f"  Etot drift         = {drift:10.3e} eV / 1000 steps")


if __name__ == "__main__":
    main()
