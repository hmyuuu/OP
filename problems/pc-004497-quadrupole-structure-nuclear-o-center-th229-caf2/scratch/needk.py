#!/usr/bin/env python3
"""
scratch/needk.py -- reproduces the kernel-threshold table of proof.md Sec. 4
("Scalar-kernel FWHM needed to push the contrast down to 0.10 at the observed width").

Self-contained apart from its helper scratch/mix.py (same directory), which it
loads by explicit file path.  Python standard library only, no network.
Works from any working directory and under isolated mode:
    python3 -I -B scratch/needk.py          (about 10 min, single thread, < 100 MB)

For each tensor-disorder model and each kernel shape it bisects the kernel FWHM k
(MHz) on [0.1, 0.6] (9 steps).  At each probe k it refits the nu-scale so that
the observed outer FWHM is 1.062 MHz, then computes the dip contrast.
The printed threshold is the midpoint of the final bracket (resolution 0.001 MHz).
"nu-scale" is the fitted EFG frequency scale (MHz) at the last probe.
NOT certified: float quadrature, see proof.md Sec. 6.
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


def main():
    rows = []
    for gam, sig in CASES:
        tab = mix.table(mix.radial_law(gam, sig), h=0.005, X=25.0)
        row = [mix.model_name(gam, sig)]
        for name, mk in KERNELS:
            lo, hi = 0.1, 0.6
            for _ in range(9):
                k = (lo + hi) / 2
                K = mk(k)
                s = mix.solve(tab, K)
                Ks = lambda x: s * K(s * x)
                C = mix.contrast(Ks, tab)[3]
                if C > 0.10:
                    lo = k
                else:
                    hi = k
            print('gam=%.1f sig=%.1f %s: scalar kernel FWHM for contrast 0.10 = %.3f MHz (nu-scale %.3f)'
                  % (gam, sig, name, (lo + hi) / 2, s))
            sys.stdout.flush()
            row.append("%.3f MHz" % ((lo + hi) / 2))
        rows.append(row)
    print("")
    print("| tensor disorder | Lorentz kernel | Gauss kernel |")
    print("|---|---|---|")
    for r in rows:
        print("| %s | %s | %s |" % tuple(r))


if __name__ == "__main__":
    main()
