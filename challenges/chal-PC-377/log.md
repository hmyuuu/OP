# PC-377 audit log

28 December 2026, Asia/Taipei. This is a redacted summary of the work performed by Codex. It records the external checks, computations and results. No full session export was accessed.

## Catalogue and scope

1. Read the challenge brief, then obtained the public issue form and catalogue through GitHub. Applied the supplied exclusions before inspecting candidate statements. Examined public pages on optical sensing, phase and thermal-loss estimation, coherent feedback, control of open systems, pulse design, controllability, state transfer and Hamiltonian routing.
2. Compared selected cards against primary PDFs. Examples include the control constraints in [arXiv:1606.06507, §VI](https://arxiv.org/pdf/1606.06507#page=6), the short-bracket discussion in [arXiv:2301.08241, pp. 18–19](https://arxiv.org/pdf/2301.08241#page=18), and the torque estimate in [arXiv:1803.01778, Fig. 3](https://arxiv.org/pdf/1803.01778#page=8). No new challenge was advanced on those points. A previous correction to PC-3840 already covers its coupling normalization. Later results separately displayed on a card were insufficient evidence of an incorrect historical record.
3. Read PC-377's general question, remaining scope, checker description and accepted results. Retrieved the public HTML and matched its Git blob to the pinned copy. Read the PDFs and publication records identified in [sources.md](sources.md). The perturbation matrix is explicit in both papers. The general card does not say whether a competing device must couple the parameter to the same mode.
4. Queried all issue states for both forms of the problem number and the challenge marker. Inspected all six matches and checked their comments for a correction. Read the accepted solution's comparison, pulse and passive-scattering notes. The unrestricted-strength example was already public. The current witness holds the signal spectrum fixed, so changing the units or rescaling the parameter cannot explain the result.

## Reproduction and checks

All local runs set `OMP_NUM_THREADS=1`, `OPENBLAS_NUM_THREADS=1` and `RAYON_NUM_THREADS=1`. The verifier uses a single Python process with integer and rational arithmetic.

- Used the accepted cascade at unit rates with the physical input and output ports fixed. At equal frequencies the nominal drift is defective. Distinct frequencies give two simple poles with the same real part. A simultaneous change of basis would also transform the ports. Keeping the first two rows of the coupling matrix fixed rules out that explanation for replacing P by Q.
- Differentiated the port response in the signal parameter and compared the causal kernels. The strict triangle inequality applies at every positive lag for unequal frequencies. With the rotated signal mode the real part of each exponential product is at least 7/8 of the positive zero-detuning product. The verifier checks the coefficient identity and the uniform positive polynomial bound in the draft.
- Independently evaluated a unit flat pulse. For nominal amplitudes x and a phase-adjusted derivative z, the equations are x′ = A x + e₁ and z′ = A z + V x, starting from zero. The accessible QFI is four times the integral of the squared modulus of z₂. The script represents these two complex equations in eight real coordinates and integrates the squared Taylor polynomial exactly.
- For the real generator B let m equal T times its maximum absolute row sum. The degree-j vector term on the full time interval is bounded in maximum norm by T m^(j−1)/j!. The first omitted term at degree 29 is at most T m^28/29!, and later terms have ratio bounded by m/30. The resulting geometric tail bound r holds for each real coordinate. If L bounds both retained quadratures, the integrated QFI error is at most 8 T r (2 L + r). The script requires this to be below 10^−16 before rounding each endpoint outwards.
- The three disjoint intervals in [verification_output.txt](verification_output.txt) put the same-mode regular device below the EP and the rotated-mode device above it. The continuum comparison uses the analytic argument in [challenge.md](challenge.md). No grid or pulse optimization is needed for that proof.

## Disposition

The proposed correction concerns which devices are admissible in the general question. It leaves the fixed benchmark and the prior calibrated examples intact. All case data come from public sources or the explicit two-mode example. No material was posted.
