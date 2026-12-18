import numpy as np
from design import fourier_type_design, design_residual, frame_potential
def rs(d, q, y):
    f = np.array([pow(y, j, q) for j in range(d)])
    phases = np.array([[b * f[x] / q for x in range(d)] for b in range(q)])
    return fourier_type_design(phases, np.ones(q))
for d, q, y in [(6, 7, 3), (10, 11, 2), (12, 13, 2), (4, 5, 2)]:
    B, p = rs(d, q, y)
    print(d, len(B), design_residual(B, p), frame_potential(B, p))
