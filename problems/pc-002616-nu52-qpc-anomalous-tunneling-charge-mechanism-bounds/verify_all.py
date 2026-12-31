#!/usr/bin/env python3
"""PC-2616 verifier. Standard library only, no network, no randomness, single thread.

Part A  exact rational checks (fractions.Fraction) of the scaling-dimension statements.
Part B  floating-point checks of the inequalities used in proof.md.
Part C  re-analysis of data points digitised from the vector figures of arXiv:0911.3023.
Part D  reproduction of the model of arXiv:1102.5666 and the frozen-amplitude test.
Part E  edge-heating alternative.
Part F  negative controls: each mutation must make its check fail.

Units: charge in e, voltage in uV, temperature in mK, noise in 1e-30 A^2/Hz.
"""
import cmath, math, sys
from fractions import Fraction as Fr

# CODATA exact SI values (NIST allascii table)
K_B, E_CH, H_PL = 1.380649e-23, 1.602176634e-19, 6.62607015e-34
G_Q = E_CH**2 / H_PL                  # e^2/h
U = E_CH * 1e-6 / (K_B * 1e-3)        # mK per ueV
PREF = 2 * E_CH * 0.5 * G_Q * 1e-6 * 1e30   # 2 e (1/2)(e^2/h) V[uV], noise unit
HEAT = 4 * K_B * 1e-3 * 2.5 * G_Q * 1e30    # 4 k_B (5/2 e^2/h) dT[mK], noise unit

# ---- data digitised from the vector paths of arXiv:0911.3023 -------------------------
# DATA: (Vsd, S) points. CURVES: the authors' own Eq.(1) lines, keyed by e*.
# 2a = Fig.2a (T~10 mK), 5a = Fig.5a (46 mK), 5b = Fig.5b (76 mK), 1c = Fig.1c (12 mK).
# REFL_1C: (Vsd, 1-t) from the transmission trace above Fig.1c.
DATA = {'2a':[(-20.33,3.661),(-19.91,3.719),(-19.48,3.661),(-19.08,3.003),(-18.65,3.031),(-18.25,2.973),
    (-17.82,3.214),(-17.4,3.183),(-16.99,3.363),(-16.57,2.434),(-16.35,2.346),(-15.95,2.495),(-15.53,2.407),
    (-15.12,2.376),(-14.7,2.109),(-14.27,2.376),(-13.87,1.929),(-13.44,2.258),(-13.04,1.302),(-12.62,1.688),
    (-12.19,2.078),(-11.76,1.959),(-11.36,1.661),(-10.96,1.329),(-10.53,1.302),(-10.11,1.39),(-9.68,1.061),
    (-9.28,0.973),(-8.85,1.57),(-8.45,1.451),(-8.02,1.302),(-7.6,0.525),(-7.2,0.346),(-6.77,1.031),
    (-6.37,1.003),(-5.94,0.705),(-5.51,1.031),(-5.11,0.973),(-4.69,0.434),(-4.28,-0.071),(-3.86,0.495),
    (-3.43,0.912),(-3.01,1.363),(-2.6,0.675),(-2.2,1.122),(-1.78,0.227),(-1.35,0.136),(-0.92,0.017),
    (-0.52,0.048),(-0.09,0.166),(0.31,-0.041),(0.73,0.017),(1.16,0.197),(1.56,-0.312),(1.99,0.912),(2.39,0.495),
    (2.82,0.285),(3.24,0.854),(3.65,0.942),(4.07,0.824),(4.47,0.942),(4.9,1.003),(5.33,1.214),(5.75,1.092),
    (6.15,0.973),(6.56,1.031),(6.98,0.881),(7.41,0.973),(7.83,0.763),(8.24,1.003),(8.66,0.793),(9.07,1.271),
    (9.49,1.153),(9.92,1.302),(10.32,1.719),(10.75,1.959),(11.15,2.048),(11.57,1.241),(12.0,1.661),(12.4,2.048),
    (12.83,2.315),(13.23,2.078),(13.66,2.197),(14.08,2.078),(14.51,2.407),(14.91,2.346),(15.31,2.227),
    (15.74,2.407),(16.17,2.078),(16.59,2.644),(16.99,3.153),(17.42,3.031),(17.82,2.854),(18.25,2.824),
    (18.67,2.705),(19.08,4.166),(19.5,4.166),(19.91,3.6),(20.33,3.898),(20.76,4.227)],'5a':[(-49.76,5.766),
    (-47.66,6.192),(-46.1,5.252),(-43.99,5.601),(-41.83,4.322),(-39.73,3.634),(-37.62,4.06),(-35.52,3.721),
    (-33.41,2.354),(-31.25,2.694),(-29.15,2.781),(-27.04,2.529),(-24.88,1.841),(-22.78,2.694),(-20.67,2.19),
    (-19.11,1.163),(-16.95,0.737),(-14.85,0.388),(-12.74,0.649),(-10.64,-0.116),(-8.53,0.737),(-6.37,0.649),
    (-4.27,0.135),(-2.16,0.049),(0.0,-0.291),(2.1,-0.204),(4.21,-0.204),(5.77,0.649),(7.93,0.31),(10.03,0.901),
    (12.14,0.475),(14.3,0.31),(16.35,1.502),(18.51,1.327),(20.61,1.415),(22.72,1.163),(24.88,2.267),
    (26.98,2.354),(29.09,2.354),(31.19,2.868),(32.81,2.354),(34.91,3.382),(37.02,3.12),(39.18,4.234),
    (41.29,4.748),(43.39,4.913),(45.49,5.514),(47.6,5.252),(49.76,5.174),(51.86,5.94)],'5b':[(-49.76,1.934),
    (-47.64,1.889),(-45.57,1.535),(-43.5,1.621),(-41.37,1.49),(-39.3,1.576),(-37.24,1.177),(-35.17,1.131),
    (-33.1,1.091),(-30.97,1.621),(-29.43,0.379),(-27.36,0.778),(-25.3,0.823),(-23.17,1.222),(-21.1,-0.02),
    (-19.03,0.601),(-16.9,1.045),(-14.84,-0.202),(-12.77,0.601),(-10.7,0.424),(-8.63,-0.242),(-6.5,0.601),
    (-4.43,0.242),(-2.36,0.424),(-0.24,0.288),(1.77,0.556),(3.9,0.464),(5.97,1.222),(8.04,0.379),(10.17,0.333),
    (12.23,0.379),(14.3,0.464),(16.37,0.909),(18.44,0.02),(24.7,-0.066),(26.83,0.556),(28.9,0.464),
    (30.97,1.843),(33.04,1.49),(35.11,0.687),(37.24,1.131),(39.3,-0.02),(41.37,0.556),(43.5,1.313),
    (45.51,1.177),(47.64,1.798),(49.7,0.955),(51.77,2.071)],'1c':[(-101.8,8.456),(-100.09,8.828),(-97.69,8.727),
    (-95.98,7.814),(-93.58,7.915),(-92.04,8.299),(-89.47,7.915),(-87.07,7.437),(-85.36,6.738),(-82.96,6.417),
    (-81.42,6.789),(-78.85,7.273),(-77.31,7.33),(-74.74,7.115),(-73.2,6.259),(-70.81,5.392),(-69.09,6.259),
    (-66.69,5.825),(-64.98,5.346),(-62.59,4.592),(-60.87,4.164),(-58.48,5.02),(-56.85,5.177),(-54.37,5.662),
    (-52.83,4.907),(-50.26,5.177),(-48.72,5.02),(-46.15,4.107),(-44.61,4.265),(-42.21,3.994),(-40.5,3.516),
    (-38.1,3.837),(-35.53,3.138),(-33.99,3.516),(-31.59,2.766),(-29.88,2.817),(-27.48,2.597),(-25.77,2.868),
    (-23.37,2.383),(-21.66,2.597),(-19.26,2.169),(-17.64,2.282),(-15.16,2.225),(-13.61,1.854),(-11.04,1.099),
    (-9.5,0.828),(-7.02,0.507),(-5.4,0.772),(-3.0,0.614),(-1.28,-0.141),(1.11,-0.085),(2.83,0.614),(5.22,1.206),
    (6.93,1.042),(9.33,1.369),(10.87,2.225),(13.44,2.118),(15.84,1.583),(17.55,1.904),(19.95,2.439),
    (21.49,2.383),(24.06,2.597),(25.6,2.552),(28.17,2.169),(29.71,2.868),(32.11,3.082),(33.82,3.037),
    (36.21,3.296),(37.93,3.465),(40.33,4.428),(42.04,3.78),(44.44,3.566),(46.06,3.837),(48.54,4.164),
    (50.09,4.321),(52.65,4.214),(54.2,4.907),(56.68,5.662),(58.3,5.606),(60.7,5.561),(62.41,5.346),
    (64.81,5.392),(67.29,5.448),(68.92,6.045),(71.32,6.146),(73.03,6.146),(75.43,6.203),(77.14,6.304),
    (79.54,6.789),(81.25,6.473),(83.65,6.524),(85.19,6.473),(87.76,7.115),(89.3,7.6),(91.86,7.437),
    (93.41,6.958),(95.81,7.217),(97.52,8.028),(99.91,7.87),(101.62,8.299)]}
CURVES = {'2a':{0.8:[(-20.43,3.376),(-20.0,3.288),(-19.57,3.2),(-19.2,3.105),(-18.77,3.017),(-18.34,2.929),
    (-17.92,2.841),(-17.49,2.746),(-17.11,2.658),(-16.69,2.597),(-16.45,2.509),(-16.07,2.421),(-15.65,2.332),
    (-15.22,2.271),(-14.79,2.183),(-14.37,2.095),(-13.99,2.034),(-13.56,1.946),(-13.14,1.885),(-12.71,1.797),
    (-12.28,1.702),(-11.91,1.647),(-11.48,1.553),(-11.05,1.498),(-10.63,1.404),(-10.2,1.349),(-9.77,1.254),
    (-9.4,1.193),(-8.97,1.105),(-8.54,1.044),(-8.12,0.956),(-7.31,0.841),(-6.89,0.746),(-6.46,0.692),
    (-6.03,0.63),(-5.61,0.542),(-5.23,0.482),(-4.81,0.42),(-4.38,0.359),(-3.95,0.298),(-3.53,0.244),
    (-3.15,0.183),(-2.72,0.149),(-2.3,0.095),(-1.87,0.061),(-1.44,0.034),(-1.02,-0.0),(1.07,-0.0),(1.44,0.034),
    (1.87,0.061),(2.3,0.095),(2.72,0.149),(3.15,0.183),(3.53,0.244),(3.95,0.298),(4.38,0.359),(4.81,0.42),
    (5.23,0.482),(5.61,0.57),(6.46,0.692),(6.89,0.746),(7.31,0.841),(7.74,0.895),(8.12,0.956),(8.54,1.044),
    (8.97,1.105),(9.4,1.193),(9.82,1.254),(10.2,1.349),(10.63,1.404),(11.05,1.498),(11.48,1.553),(11.91,1.647),
    (12.28,1.736),(12.71,1.797),(13.14,1.885),(13.56,1.973),(13.99,2.034),(14.37,2.122),(14.79,2.21),
    (15.22,2.271),(15.64,2.359),(16.07,2.447),(16.5,2.542),(16.88,2.597),(17.3,2.692),(17.73,2.78),
    (18.15,2.868),(18.58,2.956),(18.96,3.051),(19.38,3.105),(19.81,3.2),(20.24,3.288),
    (20.66,3.376)],0.25:[(-20.43,0.719),(-20.0,0.692),(-19.57,0.692),(-19.2,0.658),(-18.77,0.63),(-18.34,0.597),
    (-17.92,0.57),(-17.49,0.542),(-17.11,0.542),(-16.69,0.508),(-16.45,0.482),(-16.07,0.448),(-15.65,0.448),
    (-15.22,0.42),(-14.79,0.393),(-14.37,0.393),(-13.99,0.359),(-13.56,0.332),(-13.14,0.332),(-12.71,0.298),
    (-12.28,0.271),(-11.91,0.271),(-11.48,0.244),(-11.05,0.244),(-10.63,0.21),(-10.2,0.21),(-9.77,0.183),
    (-9.4,0.183),(-8.97,0.149),(-8.54,0.149),(-8.12,0.122),(-7.69,0.122),(-7.31,0.095),(-6.46,0.095),
    (-6.03,0.061),(-5.61,0.061),(-5.23,0.034),(-3.95,0.034),(-3.53,-0.0),(3.53,-0.0),(3.95,0.034),(4.81,0.034),
    (5.23,0.061),(6.04,0.061),(6.46,0.095),(7.31,0.095),(7.74,0.122),(8.12,0.122),(8.54,0.149),(8.97,0.149),
    (9.4,0.183),(9.82,0.183),(10.2,0.21),(10.63,0.21),(11.05,0.244),(11.48,0.244),(11.91,0.271),(12.28,0.298),
    (12.71,0.298),(13.14,0.332),(13.56,0.332),(13.99,0.359),(14.37,0.393),(14.79,0.393),(15.22,0.42),
    (15.64,0.448),(16.07,0.482),(16.5,0.482),(16.88,0.508),(17.3,0.542),(17.73,0.57),(18.15,0.57),(18.58,0.597),
    (18.96,0.63),(19.38,0.658),(19.81,0.692),(20.24,0.719),(20.66,0.719)]},'5a':{0.5:[(-51.68,6.241),
    (-50.6,5.988),(-48.44,5.639),(-46.88,5.214),(-44.71,4.787),(-42.67,4.438),(-40.5,4.012),(-36.3,3.334),
    (-34.13,3.004),(-32.09,2.655),(-29.93,2.403),(-27.77,2.054),(-25.72,1.802),(-23.56,1.55),(-21.52,1.279),
    (-19.83,1.027),(-17.79,0.853),(-15.62,0.698),(-13.58,0.523),(-11.42,0.349),(-9.26,0.174),(-7.21,0.097),
    (-5.05,0.097),(-2.89,0.0),(3.36,0.0),(5.05,0.097),(7.09,0.097),(9.26,0.271),(11.3,0.349),(13.46,0.523),
    (15.62,0.698),(17.67,0.853),(19.83,1.027),(21.99,1.279),(24.04,1.55),(26.2,1.802),(28.24,2.151),
    (30.41,2.403),(31.97,2.732),(34.13,3.081),(36.18,3.43),(38.34,3.76),(40.5,4.186),(42.55,4.535),
    (46.87,5.388),(48.92,5.717),(51.08,6.143),(52.64,6.492)],0.25:[(-51.68,2.054),(-50.6,1.977),(-48.44,1.802),
    (-46.88,1.628),(-44.71,1.55),(-42.67,1.376),(-40.5,1.201),(-38.46,1.124),(-36.3,0.949),(-34.13,0.853),
    (-32.09,0.775),(-29.93,0.698),(-27.77,0.601),(-25.72,0.523),(-23.56,0.426),(-21.52,0.349),(-19.83,0.271),
    (-17.79,0.174),(-15.62,0.174),(-13.58,0.097),(-11.42,0.097),(-9.26,0.0),(9.26,0.0),(11.3,0.097),
    (13.46,0.097),(15.62,0.174),(17.67,0.174),(19.83,0.271),(21.99,0.349),(24.04,0.426),(26.2,0.523),
    (28.24,0.601),(30.41,0.698),(31.97,0.775),(34.13,0.853),(36.18,1.027),(38.34,1.124),(40.5,1.279),
    (42.55,1.454),(44.71,1.55),(46.87,1.705),(48.92,1.88),(51.08,2.054),(52.64,2.151)],0.75:[(-51.68,10.756),
    (-50.6,10.33),(-48.44,9.729),(-46.88,9.148),(-44.71,8.45),(-42.67,7.868),(-40.5,7.268),(-38.46,6.667),
    (-36.3,6.143),(-34.13,5.562),(-32.09,5.039),(-29.93,4.535),(-27.77,4.012),(-25.72,3.508),(-23.56,3.081),
    (-21.52,2.578),(-19.83,2.151),(-17.79,1.802),(-15.62,1.376),(-13.58,1.027),(-11.42,0.775),(-9.26,0.523),
    (-7.21,0.271),(-5.05,0.174),(-2.89,0.0),(3.36,0.0),(5.05,0.174),(7.09,0.349),(9.26,0.523),(11.3,0.775),
    (13.46,1.124),(15.62,1.454),(17.67,1.802),(19.83,2.229),(21.99,2.655),(24.04,3.081),(26.2,3.585),
    (28.24,4.108),(30.41,4.612),(31.97,5.136),(34.13,5.717),(36.18,6.241),(40.5,7.442),(42.55,8.121),
    (44.71,8.721),(46.87,9.399),(48.92,10.0),(51.08,10.679),(52.16,10.931)]},'5b':{0.5:[(-51.54,6.889),
    (-50.47,6.626),(-48.46,6.182),(-46.34,5.738),(-44.33,5.293),(-42.2,4.848),(-40.07,4.445),(-38.06,4.05),
    (-35.94,3.647),(-33.81,3.293),(-31.8,2.939),(-30.26,2.576),(-28.13,2.273),(-26.01,1.959),(-24.0,1.646),
    (-21.87,1.374),(-19.74,1.152),(-17.73,0.889),(-15.6,0.707),(-13.59,0.535),(-11.46,0.354),(-9.34,0.222),
    (-7.33,0.131),(-5.2,0.04),(-3.19,0.0),(3.07,0.0),(5.2,0.04),(7.33,0.131),(9.34,0.262),(11.46,0.404),
    (13.47,0.535),(15.6,0.707),(17.73,0.929),(19.74,1.152),(21.87,1.424),(24.0,1.687),(26.01,2.0),(28.13,2.313),
    (30.14,2.667),(32.27,3.02),(34.4,3.384),(36.41,3.778),(38.53,4.182),(40.54,4.576),(42.67,4.98),(44.8,5.424),
    (46.81,5.869),(48.93,6.313),(51.06,6.758),(52.01,7.03)],0.25:[(-51.54,2.04),(-50.47,1.959),(-48.46,1.818),
    (-46.34,1.687),(-44.33,1.515),(-42.2,1.374),(-40.07,1.242),(-38.06,1.152),(-35.94,1.02),(-33.81,0.889),
    (-31.8,0.798),(-30.26,0.707),(-28.13,0.626),(-26.01,0.535),(-24.0,0.444),(-21.87,0.354),(-19.74,0.262),
    (-17.73,0.222),(-15.6,0.182),(-13.59,0.131),(-11.46,0.091),(-9.34,0.04),(-7.33,0.0),(5.2,0.0),(7.33,0.04),
    (9.34,0.04),(11.46,0.091),(13.47,0.131),(15.6,0.182),(17.73,0.222),(19.74,0.313),(21.87,0.354),(24.0,0.444),
    (26.01,0.535),(28.13,0.626),(30.14,0.707),(32.27,0.798),(34.4,0.929),(36.41,1.071),(38.53,1.152),
    (40.54,1.293),(42.67,1.424),(44.8,1.556),(46.81,1.687),(48.93,1.869),(51.06,2.0),(52.6,2.131)]}}
REFL_1C = [(-103.77,0.094),(-95.72,0.094),(-94.01,0.086),(-79.28,0.086),(-76.89,0.076),(-64.56,0.076),(-63.01,0.066),
    (-60.45,0.056),(-53.94,0.056),(-52.4,0.048),(-40.07,0.048),(-37.67,0.038),(-22.95,0.038),(-21.23,0.028),
    (20.38,0.028),(22.77,0.038),(37.5,0.038),(39.04,0.048),(45.72,0.048),(47.26,0.056),(53.77,0.056),
    (56.33,0.066),(60.27,0.066),(61.99,0.076),(74.31,0.076),(76.71,0.086),(87.33,0.086),(88.87,0.094),
    (91.44,0.086),(92.98,0.094),(102.06,0.094)]
# Fig.2d of arXiv:0911.3023, all six points with t > 0.85: (sample, t, e*, error bar)
FIG2D = [(1, .940, .802, .100), (1, .950, .751, .051), (2, .915, .751, .100),
         (3, .973, .800, .200), (4, .969, .853, .250), (1, .890, .601, .031)]
TEMP = {'2a': 10.0, '5a': 46.0, '5b': 76.0}
# arXiv:1102.5666 Fig.1 caption: fit parameters; Fig.2 triangles (digitised, +-0.01)
GC, GN, WC, WN = 2.8, 8.5, 500.0, 150.0
CT = [27, 41, 57, 76, 86]
CG1 = [3.1e-2, 3.3e-2, 5.6e-2, 4.9e-2, 4.2e-2]
CG2 = [1.2e-2, 7.6e-3, 1.7e-3, 4.9e-5, 4.2e-5]
CTRI = [.502, .443, .329, .288, .283]

LOG = []
def check(name, ok, detail=''):
    LOG.append(bool(ok))
    print('[%s] %s%s' % ('PASS' if ok else 'FAIL', name, ' | ' + detail if detail else ''))

def f(q, V, T):
    """f(q) = q coth(qV/2T) - 2T/V : excess noise per 2 e I, charge q (units of e)."""
    V = max(abs(V), 1e-3); tk = T / U; x = q * V / (2 * tk)
    return q * x / 3 if x < 1e-4 else q / math.tanh(x) - 2 * tk / V

def bisect(g, lo, hi):
    for _ in range(80):
        m = (lo + hi) / 2
        if g(m) > 0: hi = m
        else: lo = m
    return (lo + hi) / 2

# ---- Part A --------------------------------------------------------------------------
def dims(C, gc, gn, m, power=2):
    """Lowest scaling dimension of a charge m e/4 excitation, order with Chern number C.
    N = |C|//2 neutral bosons (renormalised by gn), one Majorana sector if C is odd."""
    N, psi = abs(C) // 2, abs(C) % 2
    d = Fr(m**power, 16) * gc
    return d + N * gn / 8 + Fr(psi, 16) if m % 2 else d

def part_A(power=2, boson_everywhere=False):
    ok_win = ok_nogo = True; need = {}
    ok_ref = all(dims(C, Fr(1), Fr(1), 1) == Fr(abs(C) + 1, 16) and dims(C, Fr(1), Fr(1), 2) == Fr(1, 4)
                 for C in range(-7, 9))
    grid = [Fr(a, 4) for a in range(1, 81)]
    for C in range(-7, 9):
        cc = 2 if boson_everywhere and abs(C) < 2 else C
        for gc in grid[::3]:
            for gn in grid[::3]:
                d = [dims(cc, gc, gn, m, power) for m in range(1, 9)]
                if min(d) < min(d[0], d[1]) or any(x <= min(d[0], d[1]) for x in d[2:]): ok_win = False
        # e/2 leading (D2 < D1) and mound-like (D2 > 1/2)
        hit = [gn for gn in grid for gc in grid if dims(cc, gc, gn, 2) > Fr(1, 2)
               and dims(cc, gc, gn, 2) < dims(cc, gc, gn, 1)]
        need[C] = min(hit) if hit else None
    ok_nogo = all(need[C] is None for C in (-1, 0, 1)) and all(need[C] > Fr(6 - abs(C) % 2, 2 * (abs(C) // 2))
                  for C in need if abs(C) > 1)
    return ok_ref, ok_win, ok_nogo, need

# ---- Part C helpers ------------------------------------------------------------------
def calib(p):
    """Amplitude A = t(1-t) that reproduces the authors' printed Eq.(1) curves at nominal T."""
    out = []
    for q, c in CURVES[p].items():
        u = [PREF * abs(v) * f(q, v, TEMP[p]) for v, _ in c]
        A = sum(a * s for a, (_, s) in zip(u, c)) / sum(a * a for a in u)
        r = math.sqrt(sum((A * a - s)**2 for a, (_, s) in zip(u, c)) / len(c))
        out.append((A, r / max(s for _, s in c)))
    return sum(a for a, _ in out) / len(out), max(r for _, r in out)

def model(p, q, A, T=None):
    T = T or TEMP[p]
    return [A * PREF * abs(v) * f(q, v, T) for v, _ in DATA[p]]

def ssr(p, m, offset=True):
    r = [s - a for (_, s), a in zip(DATA[p], m)]
    mu = sum(r) / len(r) if offset else 0.0
    return sum((x - mu)**2 for x in r)

def fit_charge(p, A, offset=True):
    best = min((ssr(p, model(p, i / 200, A), offset), i / 200) for i in range(10, 260))
    n = len(DATA[p]) - (2 if offset else 1)
    return best[1], best[0], math.sqrt(best[0] / n)

def weight(p, A, sig, Q, q0=.25, offset=True):
    """Ohmic mixture of q0 and Q: 2-sigma range of the conductance fraction of Q."""
    a, b = model(p, q0, A), model(p, Q, A)
    c = [(ssr(p, [x + w / 500 * (y - x) for x, y in zip(a, b)], offset) / sig**2, w / 500) for w in range(501)]
    m = min(c); ok = [w for x, w in c if x < m[0] + 4]
    return m[1], min(ok), max(ok), m[0]

def refl(v, tr=None):
    tr = tr or REFL_1C
    if v <= tr[0][0]: return tr[0][1]
    for (a, x), (b, y) in zip(tr, tr[1:]):
        if v <= b: return x + (y - x) * (v - a) / (b - a) if b > a else y
    return tr[-1][1]

BINS = [(8, 16), (16, 24), (24, 36), (36, 50), (50, 65), (65, 80), (80, 103)]
def fig1c(local=False, T=12.0):
    """Bin Fig.1c. Charge from S = 2e(1-R)[ I q coth(qV/2T) - 2T R ], I = int R dV, R = 1-t."""
    grid = [i / 20 for i in range(2061)]
    cum = {1: [0.0], -1: [0.0]}
    for s in (1, -1):
        for a, b in zip(grid, grid[1:]): cum[s].append(cum[s][-1] + (refl(s * a) + refl(s * b)) / 2 * (b - a))
    rows = []; tk = T / U
    for lo, hi in BINS:
        pts = [(v, s) for v, s in DATA['1c'] if lo <= abs(v) < hi]; n = len(pts)
        V = sum(abs(v) for v, _ in pts) / n; S = sum(s for _, s in pts) / n
        se = math.sqrt(sum((s - S)**2 for _, s in pts) / (n - 1) / n)
        R = sum(refl(v) for v, _ in pts) / n
        I = V * R if local else sum(cum[1 if v > 0 else -1][int(round(abs(v) * 20))] for v, _ in pts) / n
        F = lambda q: PREF * (1 - R) * (I * q / math.tanh(q * V / 2 / tk) - 2 * tk * R)
        rows.append(dict(V=V, n=n, R=R, I=I, S=S, se=se, q=bisect(lambda q: F(q) - S, .001, 4),
                         X=S - F(.25), I2=I * (S - F(.25)) / (F(.5) - F(.25))))
    return rows

# ---- Part D: renormalised Luttinger rates --------------------------------------------
def lgam(z):
    s = 0
    while z.real < 12: s -= cmath.log(z); z += 1
    w = 1 / (z * z)
    return s + (z - .5) * cmath.log(z) - z + .5 * math.log(2 * math.pi) \
        + (1/12 - w * (1/360 - w * (1/1260 - w * (1/1680 - w / 1188)))) / z

Y = [i * .02 for i in range(701)]
_cache = {}
def corr(T, w):
    if (T, w) not in _cache:
        x = T / w; n = 2 * lgam(complex(1 + x)).real
        _cache[T, w] = [math.log(x) + 2 * lgam(complex(.5 + x, y)).real - n for y in Y]
    return _cache[T, w]

def J(E, T, pw):
    """int ds cos(Es) prod_j[(T/w)|Gamma(1/2+T/w+iTs)|^2/Gamma(1+T/w)^2]^a_j (contour s-i/2T)."""
    ls = [corr(T, w) for w, _ in pw]; tot = 0.0
    for i, y in enumerate(Y):
        l = sum(a * c[i] for (_, a), c in zip(pw, ls))
        if l > -60: tot += (.5 if i == 0 else 1) * math.exp(l) * math.cos(E / T * y)
    return 2 * tot * .02 / T

def carrega(T, g1, g2, gc=GC, gn=GN, vmax=50):
    """One-parameter effective charge from the model excess noise S_B - 4 T G_B(0), 2..vmax uV."""
    P1 = [(WC, gc / 4), (WN, gn / 2), (WN, .25)]; P2 = [(WC, gc)]
    tk = T / U
    def cur(V):
        return [q * g * 2 * math.sinh(q * V / 2 / tk) * J(q * V * U, T, P) for q, g, P in ((.25, g1, P1), (.5, g2, P2))]
    G0 = sum(cur(1e-2)) / 1e-2
    Vs = [2 + (vmax - 2) * i / 15 for i in range(16)]; dat = []
    for V in Vs:
        a, b = cur(V)
        dat.append((V, a + b, 2 * (.25 * a / math.tanh(.25 * V / 2 / tk) + .5 * b / math.tanh(.5 * V / 2 / tk)) - 4 * tk * G0))
    def cost(q): return sum((2 * I * f(q, V, T) - ex)**2 for V, I, ex in dat)
    return min((cost(i / 500), i / 500) for i in range(25, 600))[1]

def G0T2(T, pw):
    """T^2 times the zero-bias conductance of one channel (common factors dropped)."""
    return T * J(0.0, T, pw)

# ---- Part E --------------------------------------------------------------------------
def heat(p, A, kap, q=.25):
    T = TEMP[p]
    return [a + HEAT * (math.sqrt(T * T + kap * v * v) - T) for a, (v, _) in zip(model(p, q, A), DATA[p])]

def kap_fit(ps, A, sig, scale=lambda p: 1.0):
    c = [(sum(ssr(p, heat(p, A[p], k / 5000 * scale(p))) / sig[p]**2 for p in ps), k / 5000) for k in range(401)]
    m = min(c); ok = [k for x, k in c if x < m[0] + 4]
    return m[1], min(ok), max(ok), m[0]

def main():
    print('PC-2616 verification'); print('\nA. Exact scaling-dimension statements (rational arithmetic)')
    ref, win, nogo, need = part_A()
    check('A1 dims() at gc=gn=1 equals (|C|+1)/16 and 1/4 for all 16 orders', ref)
    check('A2 smallest dimension always at charge e/4 or e/2 (16 orders, 27x27 (gc,gn) grid)', win)
    check('A3 e/2 leading AND mound-like: impossible for C=-1,0,1; else gn > (6-psi)/(2N)', nogo,
          'grid minimum gn: ' + ', '.join('C=%d:%s' % (C, need[C]) for C in (-7, -5, -3, -2, 2, 3, 5, 8)))
    drop = Fr(76, 46)**2
    check('A4 largest T-drop of a fixed-amplitude channel, 46->76 mK, is (76/46)^2', drop == Fr(1444, 529), '%.4f' % drop)

    print('\nB. Inequalities')
    ok = True
    for T in (10., 46., 76.):
        for V in (1., 5., 20., 50., 100.):
            fs = [f(i / 40, V, T) for i in range(1, 81)]
            ok &= all(b > a for a, b in zip(fs, fs[1:])) and all(fs[i-1] + fs[i+1] >= 2 * fs[i] - 1e-12 for i in range(1, 79))
            ok &= all(t * f(.5 / t, V, T) >= f(.5, V, T) - 1e-12 for t in (.3, .6, .9, .95))
    check('B1 f(q) increasing and convex, t f(Q/t) >= f(Q), so fitted e* <= Q/t', ok)
    v = f(.25, 1., 76.) / (.25**2 / (6 * 76. / U))
    check('B2 thermal limit f(q) -> q^2 V/(6T): fitted e*^2 is the mean of q^2', abs(v - 1) < 1e-3, 'ratio %.6f' % v)
    worst = 9.
    for a1 in (.1, .5, 1., 2.8, 7.):
        for a2 in (0., .25, 4.5):
            g = [G0T2(float(T), [(WC, a1), (WN, a2)]) for T in (10, 20, 46, 76, 120, 250)]
            worst = min(worst, min(b / a for a, b in zip(g, g[1:])))
    check('B3 T^2 G_q(T) non-decreasing for 15 exponent pairs, with cutoffs', worst >= 1, 'smallest step ratio %.4f' % worst)

    print('\nC. Published data against charge ceilings')
    A, sig, q1 = {}, {}, {}
    for p in ('2a', '5a', '5b'):
        A[p], r = calib(p); q1[p], _, sig[p] = fit_charge(p, A[p]); q0 = fit_charge(p, A[p], False)[0]
        print('   Fig.%s: T=%g mK, n=%d, t(1-t)=%.4f from printed curves (rel. rms %.3f), e*=%.3f (offset free), %.3f (no offset), scatter %.2f'
              % (p, TEMP[p], len(DATA[p]), A[p], r, q1[p], q0, sig[p]))
    check('C1 digitised points give back the published e* = 0.8, 0.5, 0.25 within 0.1',
          abs(q1['2a'] - .8) < .1 and abs(q1['5a'] - .5) < .1 and abs(q1['5b'] - .25) < .1)
    z = [(e - .5 / t) / s for _, t, e, s in FIG2D]
    check('C2 all six points with t>0.85 (T~10 mK) lie above the {e/4,e/2} ceiling 0.5/t', min(z) > 0,
          'z = ' + ' '.join('%.1f' % x for x in z) + ', Stouffer %.1f' % (sum(z) / math.sqrt(len(z))))
    chi = {q: ssr('2a', model('2a', q, A['2a'])) / sig['2a']**2 for q in (.25, .5, .75, 1.)}
    check('C3 Fig.2a: best {e/4,e/2} mixture is pure e/2 and is rejected', weight('2a', A['2a'], sig['2a'], .5)[0] == 1.0 and
          chi[.5] - min(chi.values()) > 50, 'chi2(100 pts) for q=1/4,1/2,3/4,1: ' + ' '.join('%.0f' % chi[q] for q in chi))
    t, es = .95, .751
    w1 = (t * f(es, 20, 10) - f(.5, 20, 10)) / (f(1., 20, 10) - f(.5, 20, 10))
    w34 = (t * f(es, 20, 10) - f(.5, 20, 10)) / (f(.75, 20, 10) - f(.5, 20, 10))
    lo = (t * f(es - .051, 20, 10) - f(.5, 20, 10)) / (f(1., 20, 10) - f(.5, 20, 10))
    check('C4 current fraction carried by charge > e/2 at t=0.95, 10 mK', w1 > .3 and lo > .2,
          '>= %.2f if max charge e (%.2f at e*-1 sigma), >= %.2f if max charge 3e/4' % (w1, lo, w34))
    rat = {}
    for Q in (.5, .75, 1.):
        a, b = [], []
        for p, c in (('5a', a), ('5b', b)):      # widest range of the fits with and without noise offset
            u = [weight(p, A[p], sig[p], Q, offset=o) for o in (True, False)]
            c += [u[0][0], min(x[1] for x in u), max(x[2] for x in u)]
        rat[Q] = a[1] * A['5a'] / (b[2] * A['5b'])
        print('   Q=%.2f: conductance fraction at 46 mK %.3f [%.3f,%.3f]; at 76 mK %.3f [%.3f,%.3f]; G_Q drop >= %.1f' % tuple([Q] + a + b + [rat[Q]]))
    check('C5 G_Q falls 46->76 mK by more than any fixed-amplitude channel can (2.73)', min(rat.values()) > 3 * drop,
          'min drop %.1f, so |t_Q|^2 itself falls >= %.1f x' % (min(rat.values()), min(rat.values()) / drop))
    R = fig1c(); L = fig1c(local=True)
    for a, b in zip(R, L): print('   Fig.1c V=%5.1f uV n=%2d 1-t=%.3f S=%.2f+-%.2f  e*(integrated I)=%.3f  e*(local t)=%.3f  excess over e/4=%.2f  I_{e/2}=%.2f uV G'
              % (a['V'], a['n'], a['R'], a['S'], a['se'], a['q'], b['q'], a['X'], a['I2']))
    check('C6 Fig.1c: e* with integrated current falls monotonically and stays >= e/4', all(a['q'] >= .25 for a in R) and
          all(x['q'] > y['q'] for x, y in zip(R, R[1:])), '%.2f -> %.2f; local-t analysis ends at %.2f' % (R[0]['q'], R[-1]['q'], L[-1]['q']))
    g = R[6]['I2'] / R[3]['I2']; pl = (R[6]['V'] / R[3]['V'])**(GC - 1)
    check('C7 multi-charge current saturates in V; V^(gc-1) with gc=2.8 would grow', g < 1 and pl > 3, 'observed ratio %.2f, power law %.2f' % (g, pl))

    print('\nD. e/2-agglomerate model of arXiv:1102.5666')
    full = [carrega(float(T), a, b) for T, a, b in zip(CT, CG1, CG2)]
    froz = [carrega(float(T), CG1[0], CG2[0]) for T in CT]
    fmt = lambda x: ' '.join('%.3f' % a for a in x)
    check('D1 published parameters reproduce the published effective charges within 0.04', max(abs(a - b) for a, b in zip(full, CTRI)) < .04, fmt(full) + ' vs ' + fmt(CTRI))
    check('D2 amplitudes frozen at 27 mK values: e* stays > 0.38 up to 86 mK (measured 0.26)', min(froz) > .38, fmt(froz))
    c12 = carrega(12., CG1[0], CG2[0])
    check('D3 same parameters at 12 mK stay below e/2 (measured 0.73-0.85)', c12 < .5, '%.3f; fitted |t_2|^2 changes %.0f x over 27-86 mK' % (c12, CG2[0] / CG2[-1]))

    print('\nE. Edge heating: charge e/4 plus 4kG(T_h-T), T_h^2 = T^2 + kappa V^2')
    kf = {p: kap_fit([p], A, sig) for p in A}
    for p in A: print('   Fig.%s: kappa=%.4f [%.4f,%.4f] mK^2/uV^2, chi2=%.0f for n=%d' % ((p,) + kf[p] + (len(DATA[p]),)))
    j = kap_fit(['2a', '5a'], A, sig); x5b = ssr('5b', heat('5b', A['5b'], j[0])) / sig['5b']**2
    dT = {p: math.sqrt(TEMP[p]**2 + j[0] * V * V) - TEMP[p] for p, V in (('2a', 20), ('5a', 50), ('5b', 50))}
    check('E1 one kappa describes 10 and 46 mK (150 points)', j[3] < 170, 'kappa=%.4f chi2=%.0f; heating %.2f mK at 10 mK/20 uV, %.2f mK at 46 mK/50 uV' % (j[0], j[3], dT['2a'], dT['5a']))
    s_c = j[0] / (U * U * 3 * A['2a'] / math.pi**2)
    check('E2 energy budget allows it', s_c < .1, 'needs %.1f %% of the partition heat per unit central charge' % (100 * s_c))
    base = ssr('5b', heat('5b', A['5b'], 0)) / sig['5b']**2
    check('E3 the same kappa fails at 76 mK', x5b - base > 50, 'chi2 %.0f vs %.0f without heating (n=48)' % (x5b, base))
    pred = HEAT * (math.sqrt(144 + j[0] * R[6]['V']**2) - 12)
    check('E4 the same kappa fails at high bias in Fig.1c', pred > 5 * R[6]['X'], 'predicted %.1f, available excess %.2f' % (pred, R[6]['X']))

    print('\nF. Negative controls (each mutated check must fail)')
    n = [0]
    def neg(name, still_passes):
        n[0] += 1; check('N%d %s -> check fails' % (n[0], name), not still_passes)
    neg('charge-independent dimension (m^0 instead of m^2) in A2', part_A(power=0)[1])
    neg('give C=-1,0,1 orders a neutral boson in A3', part_A(boson_everywhere=True)[2])
    neg('ceiling charge e instead of e/2 in C2', all(e > 1. / t for _, t, e, _ in FIG2D))
    neg('points lowered by 0.3e in C2', all(e - .3 > .5 / t for _, t, e, _ in FIG2D))
    neg('tanh in place of coth in B2', abs((.25 * math.tanh(.25 * U / 152) - 152 / U) / (.25**2 / (6 * 76. / U)) - 1) < 1e-3)
    neg('steeper law T^-6 allowed for a channel in C5', min(rat.values()) > 2 * float(Fr(76, 46)**6))
    DATA['5a'], DATA['5b'] = DATA['5b'], DATA['5a']
    neg('46 and 76 mK data swapped in C1', abs(fit_charge('5a', A['5a'])[0] - .5) < .1 and abs(fit_charge('5b', A['5b'])[0] - .25) < .1)
    DATA['5a'], DATA['5b'] = DATA['5b'], DATA['5a']
    neg('local t instead of integrated current in C6', all(a['q'] >= .25 for a in L))
    neg('unrenormalised gc=gn=1 in D1', max(abs(carrega(float(T), a, b, 1., 1.) - c) for T, a, b, c in zip(CT, CG1, CG2, CTRI)) < .04)
    neg('published T-dependent amplitudes kept in D2', min(full) > .38)
    neg('kappa = 0 in E1', sum(ssr(p, heat(p, A[p], 0)) / sig[p]**2 for p in ('2a', '5a')) < 170)
    neg('amplitude t(1-t) doubled in C3', ssr('2a', model('2a', .5, 2 * A['2a'])) / sig['2a']**2 - min(chi.values()) > 50)
    print('\n%d checks, %d failed, %d negative controls' % (len(LOG), LOG.count(False), n[0]))
    print('RESULT: %s' % ('ALL CHECKS PASSED' if all(LOG) else 'FAILURE'))
    return 0 if all(LOG) else 1

if __name__ == '__main__':
    sys.exit(main())
