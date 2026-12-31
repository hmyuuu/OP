#!/usr/bin/env python3
"""
scratch/combk.py -- dip contrast at the comb-mode kernel widths (proof.md Sec. 4, conclusion 1).

Kernel FWHM values (MHz):
  0.30  "in the order of 300 kHz" comb-locked VUV linewidth (arXiv:2604.16640, Methods)
  0.34  smallest D-center width in Table 1 of arXiv:2604.16640 (339 kHz, comb-locked set)
  0.47  largest D-center width in the same table (472 kHz)
For each tensor-disorder model of proof.md Sec. 4 and each kernel shape (Lorentz, Gauss)
the nu-scale is fitted so that the observed outer FWHM is 1.062 MHz; then the dip
contrast C = 1 - D_obs(0)/max D_obs is printed (C = 0 means no dip).

Loads its helper scratch/mix.py by explicit file path.  Standard library only, no network.
    python3 -I -B scratch/combk.py          (about 3-4 min, single thread)
NOT certified: float quadrature.
"""
import importlib.util
import os
import sys

_HERE = os.path.dirname(os.path.abspath(__file__))
_spec = importlib.util.spec_from_file_location("pc4497_mix", os.path.join(_HERE, "mix.py"))
mix = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(mix)

CASES = [(1.0, 0.0), (1.0, 1.0), (1.0, 4.0), (0.0, 1.0)]
KERNELS = (("Lor", lambda k: mix.lor(k / 2)), ("Gau", lambda k: mix.gau(k / 2.3548)))
WIDTHS = (0.30, 0.34, 0.47)


def main():
    res = {}
    for gam, sig in CASES:
        tab = mix.table(mix.radial_law(gam, sig), h=0.005, X=25.0)
        for name, mk in KERNELS:
            for k in WIDTHS:
                K = mk(k)
                s = mix.solve(tab, K)
                Ks = lambda x: s * K(s * x)
                C = mix.contrast(Ks, tab)[3]
                res[(gam, sig, name, k)] = C
                print('gam=%.1f sig=%.1f %s kernel FWHM %.2f MHz: nu-scale %.3f MHz, contrast %.3f'
                      % (gam, sig, name, k, s, C))
                sys.stdout.flush()
    print("")
    print("| tensor disorder | " + " | ".join("%s %.2f MHz" % (n, k) for n, _ in KERNELS for k in WIDTHS) + " |")
    print("|---|" + "---|" * (len(KERNELS) * len(WIDTHS)))
    for gam, sig in CASES:
        print("| %s | " % mix.model_name(gam, sig)
              + " | ".join("%.3f" % res[(gam, sig, n, k)] for n, _ in KERNELS for k in WIDTHS) + " |")


if __name__ == "__main__":
    main()
