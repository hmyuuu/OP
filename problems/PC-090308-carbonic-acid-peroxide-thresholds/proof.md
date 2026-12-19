# PC-90308 · A hydrogen-transfer threshold at 62 and constraints on peroxide pathways

**Partial result for the [proposed four-peak test](https://github.com/OpenRSI-Foundation/physics-commons/issues/2214).** I find a route-specific electronic threshold of **12.561059 eV** for m/z 62. I count an intramolecular O-to-O hydrogen transfer in ionized carbonic acid as rearrangement. The path reaches a different conformer with a different O–H bond. The ion's mass and unlabeled molecular graph are unchanged. This distinction matters for interpreting the result.

| m/z | Appearance energy (eV) | Allowed (eV) | Outcome |
|---:|---:|---:|---|
| 62 | 12.4 | 12.1–12.7 | Bare ion, (1,1), saddle S, residual +0.161059 eV |
| 78 | 10.8 | 10.5–11.1 | Bare O–O candidate costs 13.604 eV before the precursor adjustment. All 16 published second saddles exceed the window |
| 112 | 11.6 | 11.3–11.9 | Requires at least 4.964 eV of stabilization for CH₄O₆⁺ under the reference conditions below |
| 46 | 11.7 | 11.4–12.0 | Two bare CH₂O₂⁺ minima excluded for a family of final inventories and precursors |

No matching route is established here for 78, 112 or 46. I do not infer impossibility for those peaks. The new connected calculation uses just one water equivalent, incorporated into H₂CO₃. For the other peaks I derived the exact minimum neutral coproduct energy for a specified set of fragments, over arbitrary cluster sizes and all 89 nominal C/H/O formulas. The 46, 78 and 112 bounds apply to specified structures, energies or allowed sets of coproducts. None bounds all alternative chemical structures or all solvated products.

## A connected H-transfer route for m/z 62

The neutral is one cis,cis carbonic acid, the allowed $(a,b)=(1,1)$ choice with zero additional waters. It has two O–H bonds and no O–O or C–H bond. The product is the bare cis,trans carbonic acid radical cation $`[\mathrm{H_2CO_3}]^{+\bullet}`$, 62 Da, $k=0$. [Conformer-specific photoelectron spectroscopy](https://doi.org/10.1021/acs.jpclett.4c00343) distinguishes the cis,cis and cis,trans forms of carbonic acid. I do not use a measured carbonic acid ionization energy in the comparison.

Use atom labels C0, O1, O2, O3, H4, H5 in the fixed order below. The neutral and relaxed parent have H4 on O2 and H5 on O3. After removing one electron, the parent crosses a four-center saddle involving O2, C0, O1 and H4. It breaks O2–H4 and forms O1–H4, leaving H5 on O3. There is one molecule throughout, no spectator, evaporation, dissociation or neutral coproduct. Charge is +1 on the entire six-atom core throughout the cation path.

| State | Electronic energy (hartree) | Above N (eV) | Max absolute gradient (hartree/bohr) | Lowest signed internal mode (cm⁻¹) |
|---|---:|---:|---:|---:|
| N, optimized singlet | −264.944581400499 | 0 | 0.00005825 | 553.2 |
| P, relaxed doublet | −264.544449561479 | 10.888142 | 0.00006398 | 435.9 |
| S, H-transfer doublet saddle | −264.482970984434 | 12.561059 | 0.00010172 | −2202.8 |
| Q, doublet product | −264.544561287437 | 10.885102 | 0.00007207 | 453.5 |

### Connectivity

1. I optimized the planar neutral, then started an unrestricted doublet calculation at its exact geometry. The vertical energy there is −264.527186287684 hartree, or 11.357900 eV above N. Relaxation from that geometry using projected quasi-Newton steps gave the following sequence relative to N in eV, including the starting geometry.

   $11.357900,\ 11.030005,\ 10.894793,\ 10.888267,\ 10.888145,\ 10.888142.$

   The last point is P. Thus the electronic adiabatic value used is 10.888142 eV. The vertical value is excluded from the maximum.
2. I searched for a stationary point with H4 between O1 and O2, using a Hessian with one negative direction and updating it by gradient differences. Only S among the four stationary points has a mode below −50 cm⁻¹. Its second mode is +513.6 cm⁻¹. In the mass-normalized Cartesian unstable vector $u$ oriented toward Q, the H4 components are approximately $(0.0307425,0.970926,0)$. The O1 and O2 components are $(0.0255113,-0.0284297,0)$ and $(-0.0271570,-0.0280124,0)$. The complete vector is in the verifier.
3. I started independent downhill optimizations at $`x_S\pm(0.19\ \mathrm{Å})u/\|u_{\mathrm{H4}}\|`$, so H4 moves 0.19 Å in each direction. I projected translations and rotations from the planar search, used a positive bond-and-angle model Hessian and BFGS updates near the minima. Both starting points are downhill. Every recorded accepted step from them has a negative initial directional derivative, decreases the electronic energy, and has total Cartesian displacement below 0.19 Å. I tested the endpoints in three dimensions. The minus branch B returns to P within 0.0003272 Å in **every atom-labelled pair distance** and 0.0000007786 hartree in energy. The plus branch yields Q. The path evidence consists of mode following and endpoint optimizations. I did not integrate an intrinsic reaction coordinate or search for the least expensive competing path.

| Distance (Å) | P | S | Q |
|---|---:|---:|---:|
| O2–H4 | 0.979 | 1.280 | 2.354 |
| O1–H4 | 2.366 | 1.283 | 0.980 |
| H4–H5 | 3.809 | 3.469 | 3.316 |

The change in the sole H–H separation distinguishes the two minima even after arbitrary permutations of identical atoms. The mechanism involves an actual transfer of H between oxygen sites, beyond O–H torsion. This uses the proposal's exclusion of direct ionization **without rearrangement** literally. The unlabeled constitutional formula is still carbonic acid. A stronger requirement for a different constitutional isomer, or for new carbonic acid synthesis from initially separate molecules, would exclude this example.

### Threshold

The saddle lies 1.672917 eV above P. Taking the maximum of P, S and Q above N gives

```math
 T_{\rm el} = 27.211386246\,[-264.482970984434-(-264.944581400499)]
            = 12.561059\ {\rm eV}\quad\text{(rounded)}.
```

The signed residual against 12.4 eV is **+0.161059 eV**. This is a match for this particular route. The ion already has nominal mass 62 at P. This calculation cannot show that the observed onset requires H transfer or that this precursor is abundant. The [NIST account of ionization and appearance energies](https://webbook.nist.gov/chemistry/ion/) and [Belau et al.](https://doi.org/10.1021/jp075263v) provide useful physical context for that distinction.

## What the published peroxide profiles already exclude

I used the [Dias et al. article](https://doi.org/10.1021/jacs.6c07627), the profile convention and Fig. 4b values in [the proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/2214), [Table S1](https://doi.org/10.1021/jacs.6c07627.s002) and the [coordinate archive](https://doi.org/10.1021/jacs.6c07627.s003). These are separate results about reported numbers and coordinates. The table does not establish the PySCF grid, the Hessian tests or path continuity required here. I have not rerun this solvent series.

Let $n=0,\ldots,15$ be the number of additional waters on the 78 route, hence $(a,b)=(1,n+2)$. In column order write a row as $`(v,r_1,b_1,r_2,b_2,r_3,d)`$. The adiabatic start is $v+r_1$. Add $`b_1,r_2,b_2,r_3`$ successively. The signs give $`b_1>0, r_2<0, b_2+r_2>0`$ and $`r_3<0`$ wherever given, even at the rounding extremes. Thus the second saddle is the highest listed post-ionization state. At $n=5$ the last relaxation and total are missing, so this statement concerns the prefix through that saddle only. The vertical value enters solely to reconstruct the absolute reference.

**Tight bounds from the reported numbers.** Treat each displayed number as rounded within 0.0005 eV. The second saddle height must belong to

```math
 [v+r_1+b_1+r_2+b_2\ \pm 0.0025]
 \ \cap\ [d-r_3\ \pm 0.0010]\quad\text{eV},
```

where brackets mean center plus or minus a radius and the second interval is omitted for row 5. This is sharp under the closed rounding model. Any point in the intersection can be realized by splitting the first discrepancy equally across five entries, then splitting the second with opposite signs across the two remaining entries. These are arithmetic bounds only.

| Extra waters | ωB97X-D/cc-pVDZ, eV | ωB97M(2)/cc-pVTZ, eV |
|---:|---:|---:|
| 0 | 14.8990–14.9010 | 15.2860–15.2880 |
| 1 | 14.0150–14.0170 | 14.3740–14.3760 |
| 2 | 13.6240–13.6260 | 14.0230–14.0250 |
| 3 | 13.0280–13.0300 | 13.3860–13.3880 |
| 4 | 12.9650–12.9670 | 13.2810–13.2830 |
| 5 | 12.8905–12.8955 | 13.2455–13.2505 |
| 6 | 12.5630–12.5650 | 12.9880–12.9900 |
| 7 | 12.5390–12.5410 | 12.9020–12.9040 |
| 8 | 12.7620–12.7640 | 13.0260–13.0280 |
| 9 | 12.1830–12.1850 | 12.6490–12.6510 |
| 10 | 11.9740–11.9760 | 12.4510–12.4530 |
| 11 | 11.6900–11.6920 | 12.1520–12.1540 |
| 12 | 11.8090–11.8110 | 12.3140–12.3160 |
| 13 | 11.8850–11.8870 | 12.4430–12.4450 |
| 14 | 11.6240–11.6260 | 12.2250–12.2270 |
| 15 | 11.3500–11.3520 | 11.9560–11.9580 |

Both minima occur at 15 extra waters. Even the favorable ends miss the 78 window by **0.250 eV** and **0.856 eV**, respectively. The first column at 15 gives a parent at 6.663, first saddle at 10.513, intermediate at 10.213, second saddle at 11.351 and final inventory at 8.698 eV using the printed increments. The problem's quoted 1.16 eV excess is consistent with the second saddle lying 1.158 eV above the first in the *other* column. It is unsafe to add that excess directly to the vertical IE. The first column's final inventories at 6 and 8 extra waters fall in the 78 window despite maxima above 12.5 eV.

**Implications for the 112 and 46 branches.** Any extension retaining the same neutral reference and the same prefix inherits its maximum. In the first column rows 0–10 already exceed 11.9 eV and rows 0–9 exceed 12.0 eV. In the second column the respective sets are 0–15 and 0–14. In particular, if the two-water precursor for the subsequent chemistry comes from the $n=2$ profile including its released H₂, the first-column lower bound is **13.624 eV**. This excludes such a continuation by at least 1.724 eV for 112 and 1.624 eV for 46, regardless of later barriers. The separate Fig. 8 starting complex could have a different conformation. I have not spliced the quoted 3.97 eV barrier onto a different conformer or energy level.

### Geometric check on the proposed solvated 78 core

For each of the ten consecutive final structures $n=6$ through 15 in the [ACS data](https://doi.org/10.1021/jacs.6c07627.s003), take the second reaction's product and number atoms from zero in file order. C0 has O1, O2 and O3 within 1.46 Å and O2 has O7 within 1.31 Å. Every oxygen outside these five atoms lies more than 2.4 Å from all five. For each H take its smallest distance to those four O atoms, then sort the resulting distances. Across all ten files the first is below 1.05 Å and the second above 1.65 Å. All C–H distances exceed 1.80 Å. H5–H6 is under 0.80 Å and H8 is closer than 1.00 Å to solvent O9.

Thus **any O–H cutoff in [1.05, 1.65] Å gives just one hydrogen on this CO₄ group**. The short-bond group has nominal mass 77. In particular the table's most favorable row has the same issue. A model with an intact H₂CO₄ core and only intact spectator waters needs further evidence here. Geometry alone does not determine charge, the nature of a shared proton, or what ion would emerge upon evaporation. This observation is independent of the energetic exclusion.

## Product constraints for 46, 78 and 112

A second test does not use the published barriers at all. It applies to any pathway with the specified **final inventory**. It retains the actual precursor energy as a variable, so that a change in precursor or solvation cannot silently change the comparison.

Use $C,W,G$ for the computed neutral CO₂, H₂O and H₂ below. In this section $E_N$ always denotes the chosen precursor energy, while N used as a species label refers to the specific cis,cis acid in the 62 calculation. For a species $X$ with atom counts $(c,h,o)$, charged or neutral, set

```math
 j(X)=o-2c-h/2,\qquad
 D(X)=E(X)-cE(C)-(h/2)E(W)-j(X)\{E(W)-E(G)\}.
```

In this section convert every energy difference to eV. Let $\delta=E_N-aE(C)-bE(W)$. This is a signed offset and may include the energetic effect of replacing CO₂ plus water by carbonic acid. The total $j$ is zero and $D(C)=D(W)=D(G)=0$. Thus for a final ion $Y$ and separated neutral coproducts $X_i$

```math
 T_{\rm el}\ge D(Y)+\sum_i D(X_i)-\delta.
```

This follows by summing the atom-linear subtractions, with no assumption about the route to the products. An associated product cluster must be evaluated as one species. Treating its constituents as separated can invalidate a lower bound.

Here are the neutral electronic costs from the new calculations. The permissible set for this **restricted minimization** is precisely the indicated separated species in their tabulated states. Consider it either with or without N as a possible coproduct. G is keyed as `H2` in the verifier. Atomic H and O have no internal vibrational modes.

| Neutral | $j$ | $D$ (eV) |
|---|---:|---:|
| CO₂ (C), H₂O (W) | 0 | 0 |
| H₂ (G) | −1 | 0 |
| CO | −1 | 0.718204 |
| H | −½ | 2.283209 |
| O | 1 | 5.000034 |
| O₂ | 2 | 4.640093 |
| OH | ½ | 2.878210 |
| HO₂ | 1½ | 4.775921 |
| H₂O₂ (R) | 1 | 3.359090 |
| H₂CO₃ (N, optional) | 0 | −0.200867 |

### Sharp minimum over neutral inventories

Fix a one-carbon ion $Y$ including $k$ spectator waters. For the core formulas CH₂O₂, CH₂O₄ and CH₄O₆ use respectively $(j,h_0)=(-1,1),(1,1),(2,2)$, with $h_0$ the number of H pairs in the core. The remaining atoms have $c=a-1$ carbons, $2b'$ hydrogens where $b'=b-k-h_0$, and $2c+b'-j$ oxygens. Require $c,b'\ge0$. Write $M$ for the minimum neutral sum of $D$.

**Without N**, the exact minimum for the specified set is

```math
 M_0=\begin{cases}
 D(\mathrm O)&j=-1,\ b'=0,\\
 D(R)&j=-1,\ b'\ge1,\\
 dD(\mathrm{CO})&j>0,\quad d=\max(0,j-b'),\ c\ge d.
 \end{cases}
```

The remaining case $`j>0, c<d`$ is infeasible.

For $j=-1$, the products must supply one net positive unit. O, O₂, HO₂ and R each cost at least $D(R)$. The only other positive supplier, OH, gives half a unit and costs more than $D(R)/2$. One R, $c$ C and $b'-1$ W attain the bound if $b'\ge1$. If $b'=0$, only O, O₂, C and CO are possible. Without any atomic O there must be at least one O₂ and one CO, together more costly than one O. One O and $c$ C attain the minimum.

For $`j>0`$, the neutral products must supply $j$ negative units net. H₂ and H together can supply at most $b'$. Each additional required unit needs a CO. All costs are nonnegative, and the bound is attained by $d$ CO, $c-d$ C, $j-d$ G and $b'-j+d$ W.

**With N**, feasibility is unchanged, and

```math
 M=M_0+pD(N),\qquad p=\min(c,\max(0,b'-|j|)).
```

Indeed, fixing $r$ copies of N replaces $(c,b')$ by $(c-r,b'-r)$ in the preceding minimization. Through $p$ copies the non-acid cost stays fixed while each N saves 0.200867 eV. Beyond that, if feasible, the next copy either forces the switch from R to O or requires another CO. Both penalties exceed the saving. This proves the formula for arbitrary counts.

These are sharp inventory bounds. They ignore spin coupling and do not establish the existence of a connecting path, so they are safe as necessary conditions. Other neutral states and bound neutral aggregates require new energy data. The signed offset $\delta$ is never assumed universal.

### Extension to every nominal CHO formula at all four masses

There is no need to assume a one-carbon assignment in the inventory test. A core of even nominal mass $m$ made of ordinary C, H, O has $u$ carbons, $2v$ hydrogens and $w$ oxygens. Retain $c=a-u$, $b'=b-k-v$ and $j=w-2u-v$. For $`j>0`$ the same minimum and the same optional acid count as above follow by the same argument. For $j\le0$ set $s=-j$, $t=s\bmod 2$, $`L_2=D(\mathrm{O_2})`$ and $L_1=D(R)$. Then

```math
 M_0=\lfloor s/2\rfloor L_2+
 t\begin{cases}D(\mathrm O)& b'=0,\\ L_1& b'\ge1.\end{cases}
```

If N is allowed, add $pD(N)$ with $p=\min(c,\max(0,b'-t))$. The earlier formula for $j=-1$ is the first odd case.

**Proof.** When $b'\ge1$, set $`f(n)=\lfloor n/2\rfloor L_2+(n\bmod 2)L_1`$ for nonnegative integers. This is increasing and subadditive because $`L_1<L_2<2L_1`$. Pair the odd-H neutrals arbitrarily. Their number is even, and each pair of H, OH or HO₂ supplies an integral $j$. For a positive contribution $n$, its cost is at least $f(n)$. The pairs supplying 1 are H with HO₂ or two OH. The pair supplying 2 is OH with HO₂, and two HO₂ supply 3. The table gives the inequality in each case. Each even-H neutral with positive contribution satisfies it separately. Discarding zero and negative contributions can only increase the net units and cannot increase cost. Subadditivity and monotonicity now give the bound $f(s)$. It is attained with $\lfloor s/2\rfloor$ O₂, $t$ R, $c$ C and $b'-t$ W.

When $b'=0$, choosing $r$ CO forces $s+r$ oxygen atoms outside the carbon oxides. They are cheapest in O₂ pairs with one O for odd parity, since $`L_2<2D(\mathrm O)`$. Each extra CO increases total cost even when it removes the odd atom penalty, by $`D(\mathrm{CO})+L_2>D(\mathrm O)`$. Thus $r=0$ is optimal. Finally each optional N consumes a carbon and an H pair just as before. For even $s$ there is no penalty at zero remaining pairs. For odd $s$, the switch from R to O still costs more than the saving. This proves the extension.

For example, enumerate $u=0,\ldots,\lfloor m/12\rfloor$, $w=0,\ldots,\lfloor(m-12u)/16\rfloor$ and set $v=m/2-6u-8w$. This counts all arithmetic formulas, including chemically implausible ones.

| Nominal mass | Formulas | Formulas with $j\ge0$ | Largest $j$ after removing the usual one-carbon formula and O₇ if present | Minimum possible $M_0$ for those remaining formulas (eV) |
|---:|---:|---|---:|---:|
| 46 | 9 | none | −5 | 12.639276 |
| 62 | 15 | CH₂O₃ | −4 | 9.280186 |
| 78 | 22 | CH₂O₄ | −3 | 7.999183 |
| 112 | 43 | CH₄O₆, O₇ | −2 | 4.640093 |

The verifier also independently solves 21,632 integer inventory instances by recursively subtracting one neutral at a time, covering both neutral sets, every integer $-56\le j\le7$ and $0\le c,b'\le12$.

These last-column values are minimized over sufficient precursor counts. Even allowing carbon-free cores, 84 of the 89 formula choices require at least one O₂ energy cost $L_2$ in $M_0$. This is a cost inequality, with no requirement to actually emit O₂. It does not exclude a formula independently of the ion energy, the neutral offset, or the selected set of neutral fragments.

### Numerical consequences

Use $M$ for the chosen minimum, including the option $M=M_0$. For brevity put $`\delta_* = \delta - pD(N)`$ if neutral N is allowed, and $`\delta_*=\delta`$ otherwise. These offsets are specified to keep a lower bound conditional on its actual neutral reference.

**46.** I optimized two different bare doublets. L, $`[\mathrm{C(OH)_2}]^{+\bullet}`$, has two short O–H distances (0.989 and 0.983 Å) and no short C–H. This choice was motivated by the two hydroxyl groups on the carbon-containing fragment in the [released 46 product geometry](https://doi.org/10.1021/jacs.6c07627.s003). F, $`[\mathrm{HC(O)OH}]^{+\bullet}`$, has C–H 1.112 Å and O–H 0.983 Å. Both pass the gradient and full normal-mode tests.

| Bare 46 candidate | $D(Y)$ | Minimum $D(Y)+M_0$ for $b\ge2$ | From N, $(1,1)$, with atomic triplet O |
|---|---:|---:|---:|
| L | 10.635271 | 13.994360 | 15.836172 |
| F | 10.833624 | 14.192713 | 16.034525 |

All values are in eV. The right column uses the actual optimized neutral in this work. Its two dissociation limits exclude both channels from N even without finding their saddles. More generally **all routes** to these bare ions with the stated neutral set and $`\delta_*\le0`$ miss the 12.0 eV ceiling. For $b=1$ the inventory costs still more. If the inventory from $(1,4)$ is specifically a bare 46 ion, two separate peroxides R and one H₂, the lower bounds become $17.353450-\delta$ and $17.551803-\delta$ eV, respectively. These include the H₂ required upstream of a 78-plus-two-water branch. They do not treat the bound assembly in the archive as dissociated at zero cost.

**78 and 112.** Here the carbon-containing ions can have arbitrary structures of the stated formulas, including hydration. Set $`I=\mathrm{H_2O_2^{+\bullet}}`$. Define the following energy differences in eV, with positive sign for stabilization of the ion assembly relative to the indicated reference fragments.

```math
 B_{78}=E(C)+E(I)+kE(W)-E(Y_{78}),\qquad
 B_{112}=E(C)+E(I)+E(R)+kE(W)-E(Y_{112}).
```

They do not presume a peroxide assignment or a specific charge distribution. I obtained $D(I)=13.505143$ and $D(R)=3.359090$ eV. Substitution gives exact necessary conditions up to the displayed rounding.

```math
 \begin{aligned}
 B_{78}+\delta_* &\ge 2.405143+dD(\mathrm{CO}),\\
 B_{112}+\delta_* &\ge 4.964233+dD(\mathrm{CO}).
 \end{aligned}
```

Here $d$ is recomputed for each ion. The constants are $D(I)-11.1$ and $D(I)+D(R)-11.9$. Thus even with unrestricted water count, in the specified neutral set the 112 candidate has to recover almost 5 eV against this reference if $`\delta_*\le0`$. This is a requirement on a future calculation. It gives no upper bound on the stabilization attainable with arbitrary solvation.

**Direct test of a bare 78 candidate.** I removed the H₂ pair (zero-based atoms 5,6) from the zero-additional-water, second-reaction product in the [ACS coordinates](https://doi.org/10.1021/jacs.6c07627.s003) and locally optimized the remaining doublet A. Using the new zero-based order in its XYZ block, O2–O5 is 1.289 Å, C0–O2 is a long 1.687 Å, O3–H4 is 0.980 Å and O5–H6 is 0.992 Å. This specifies the O–O-containing structure without assigning a formal order to the long contact. Its maximum gradient is 0.000341 hartree/bohr and the lowest internal mode is 95.9 cm⁻¹. I obtain

```math
 D(A)=13.604431\ \mathrm{eV},\qquad E(C)+E(I)-E(A)=-0.099288\ \mathrm{eV}.
```

For any of the covered routes ending at this bare A, the 78 window therefore requires $`\delta_*\ge 2.504431+dD(\mathrm{CO})`$ eV. In particular A fails for $`\delta_*\le0`$, even if the entire kinetic barrier could be removed. The negative stabilization means that a positive-frequency local minimum can still lie above separated C and I. The actual dissociation inventory used to compute the least cost from $(1,2)$ is A plus G, which includes the two hydrogens lost from the original cluster. There is no assumption of a free H₂ loss from the published complex.

Likewise, if a proposed 112 structure is examined relative to A and neutral peroxide R, its stabilization $E(A)+E(R)+kE(W)-E(Y_{112})$ plus $`\delta_*`$ must reach **5.063521 eV** plus $dD(\mathrm{CO})$. These necessary conditions on product energies leave the complete 78 and 112 paths unresolved.

## Method and independent checks

All new scored data use [PySCF](https://doi.org/10.1063/5.0006074) 2.15.0 (Libxc 7.1.2), spherical cc-pVDZ, RKS for closed shells and UKS for open shells, `HYB_GGA_XC_WB97X_D`. I set `grids.atom_grid=(99,590)`, retaining PySCF's NWChem angular pruning, Treutler–Ahlrichs radial rule and original Becke partition with Treutler radii adjustment. I set `small_rho_cutoff=0`, `conv_tol=1e-10`, used one thread, and required SCF convergence. The six-atom grid had 191,176 points including padding. Preliminary guesses and approximate curvature for the saddle search used smaller grids. All reported stationary points, ion relaxation and saddle descent frames use the stated full grid setting. No zero-point, thermal or counterpoise correction enters. I used 27.211386246 eV per hartree and 0.52917721092 Å per bohr.

For the [original ωB97X-D correction](https://doi.org/10.1039/b810189b), Eqs. 1–3 and Table 1, I added to the KS total a sum over all unordered atom pairs. With $r$ in Å, the pair term in hartree is

```math
 f=\big[1+6((R_i+R_j)/r)^{12}\big]^{-1},\qquad
 u=-\frac{10^6\sqrt{C_i C_j}}{2625499.63948\, r^6}\,f.
```

The [Grimme parameters](https://doi.org/10.1002/jcc.20495) $`(C_i,R_i)`$ in J nm⁶ mol⁻¹ and Å are H (0.14, 1.001), C (1.75, 1.452), O (0.70, 1.342). There is no global rescaling. With $`v=x_i-x_j`$ and $t=6-12f$, differentiating gives

```math
 \nabla_i u=utv/r^2,\quad
 H_{ii}=\frac{u}{r^2}\left[tI+(t^2-2t-144f(1-f))vv^T/r^2\right].
```

Use the opposite gradient for $j$, the same diagonal block, and negative cross blocks. Convert derivatives to bohr units. These terms were included in the optimizations, gradients and Hessians. The analytic KS gradients include grid response. The analytic KS Hessians use PySCF's fixed-grid response convention (`grid_response=False`), are symmetrized and receive the dispersion Hessian. I projected out translations and rotations with masses H 1.008, C 12.011, O 15.999 u. All internal directions, including out-of-plane modes, enter the test. For isolated atoms the Cartesian Hessian is set to zero by translation invariance. A signed frequency below −50 cm⁻¹ counts as imaginary.

### What the verifier establishes

Run `python3 verify_all.py` offline. The bundled data contain the total energies, dispersion energies, atom order, Cartesian gradients, Hessians, modes and optimization records needed for the numerical checks. Coordinates and gradients are stored in units of $10^{-11}$ Å and $`10^{-11}\ E_h/a_0`$, respectively. The Hessians are lower triangles in row order in $`10^{-10}\ E_h/a_0^2`$. Frequencies are signed tenths of a wavenumber. Decimal arithmetic suffices for the tabulated energy tests. No comparison near a window edge depends on display precision.

For clarity, the index test works as follows. Let $M$ be the diagonal Cartesian mass matrix, $A$ the symmetric Hessian and $R$ independent translation and rotation columns of rank $r$. At signed wavenumber $w$ put $s=w|w|/5140.487138493369^2$. The number of internal modes below $w$ is the negative inertia of

```math
 \begin{pmatrix} A-sM & MR\\R^TM&0\end{pmatrix}
```

minus $r$. Indeed choose a displacement basis consisting of a basis for $\ker(R^TM)$ and a right inverse of $R^TM$. In this basis the complementary variables couple to the multipliers by the identity. A shift of the multipliers absorbs their quadratic and cross terms, leaving $r$ positive and $r$ negative directions plus the restricted quadratic form. The checker clears denominators, rescales constraint columns and corresponding rows, then computes this inertia by fraction-free symmetric elimination. It also brackets every reported mode within 0.1 cm⁻¹. These are exact sign tests **on the stored matrices**. The electronic structure calculations themselves are numerical.

To recompute the quantum data, install PySCF 2.15.0 and run `python3 verify_all.py --pyscf`. This is substantially slower. Individual selections such as `--pyscf N P ts Q` or `--pyscf paths` are available. Use `--scf` for just the stationary-point energy and gradient checks. The optional replay evaluates the stored geometries with the given electronic method. The replay checks the given saddle geometry directly. To independently check the geometry extract, use `--zip PATH` with the [original ACS coordinates ZIP](https://doi.org/10.1021/jacs.6c07627.s003). No option performs a download. The default run checks the stored evidence and the source arithmetic. It cannot by itself authenticate SCF output or substitute for a new electronic calculation.

### Reproduction run and numerical sensitivity

I replayed the energies and gradients at the printed precision for all 18 stationary entries and all 26 accepted frames (6 ion-relaxation, 10 per saddle branch, counting the starting frames). In this replay the stationary points were started from fresh SCF guesses and each path reused its preceding density after the first frame. All met the comparison tolerances of $2\times10^{-6}$ hartree and $3\times10^{-5}$ hartree/bohr per gradient component. The largest absolute energy difference from the stored values was $2.99\times10^{-7}$ hartree for OH. For the four 62 stationary points it was below $2\times10^{-11}$ hartree. These are reproducibility observations, not error estimates for the functional.

I computed the molecular Hessians for the original data and additionally tested the Hessian replay on H₂ and OH. For OH a fresh SCF guess changed a transverse Cartesian Hessian component by 0.000308 hartree/bohr², just outside the replay comparison of 0.000300. Its sole internal frequency changed from 3731.5052 to 3731.5046 cm⁻¹. The alternative OH energy raises its cost by about 0.000008 eV and leaves the minimizing inventories and bounds unchanged. For reproducibility, the optional Hessian replay includes the original two preceding OH optimization frames as density guesses. That replay passed the same Cartesian comparison. The stored inertia checks use the original Hessians throughout.

## Stationary geometries

XYZ blocks are in Å. The comment gives the verifier key, total charge, spin multiplicity and total electronic energy including dispersion. The key `ts` refers to S.

```text
6
N  q=0  mult=1  E=-264.944581400499 Eh
C   0.00696288960   0.01205603074   0.00000000000
O   0.60939789880   1.05551044588   0.00000000000
O   0.55808411953  -1.20327088802   0.00000000000
O  -1.32110137404  -0.11831595893   0.00000000000
H   1.51425640835  -1.05655058233   0.00000000000
H  -1.67213077326   0.78310808084   0.00000000000
6
P  q=1  mult=2  E=-264.544449561479 Eh
C  -0.02648379536  -0.04585372259   0.00000000000
O   0.61390588668   1.06339554617   0.00000000000
O   0.58441134905  -1.16435311641   0.00000000000
O  -1.30058420641  -0.07609117035   0.00000000000
H   1.56159480527  -1.10463906229   0.00000000000
H  -1.73737487026   0.80007865367   0.00000000000
6
ts  q=1  mult=2  E=-264.482970984434 Eh
C  -0.03824949643   0.03114485090   0.00000000000
O   0.83394521106   0.98263815541   0.00000000000
O   0.76866367822  -0.97519837966   0.00000000000
O  -1.28942659308   0.00334655323   0.00000000000
H   1.62704931541  -0.02573238194   0.00000000000
H  -1.72098211518   0.88380120205   0.00000000000
6
Q  q=1  mult=2  E=-264.544561287437 Eh
C  -0.00561683147  -0.11935539530   0.00000000001
O   0.79353272514   0.88217201151   0.00000000000
O   0.47033820596  -1.31416895242   0.00000000000
O  -1.26492175493   0.01571560032  -0.00000000001
H   1.74866041791   0.66194938169  -0.00000000008
H  -1.55494026483   0.95194319864   0.00000000003
3
C  q=0  mult=1  E=-188.537563779759 Eh
C   0.00000000000   0.00000000000   0.00000000000
O   1.16257541820   0.00000000000   0.00000000000
O  -1.16257541820   0.00000000000   0.00000000000
3
W  q=0  mult=1  E=-76.399635885537 Eh
O  -0.00712540120   0.00000000000   0.00000000000
H   0.59256270060   0.75403397965   0.00000000000
H   0.59256270060  -0.75403397965   0.00000000000
2
H2  q=0  mult=1  E=-1.171574787254 Eh
H  -0.00034898646   0.00000000000   0.00000000000
H   0.75834898646   0.00000000000   0.00000000000
4
R  q=0  mult=1  E=-151.504252707667 Eh
O   0.01106506483   0.01250335399  -0.00296822622
O   1.43893710052  -0.00797526155   0.01007647005
H  -0.15336682089   0.96666418027  -0.00987902151
H   1.60336465554  -0.41748318573   0.87191994544
4
I  q=1  mult=2  E=-151.131392120089 Eh
O   0.04375559099   0.01021097029   0.00000000000
O   1.33624228511  -0.01021037467   0.00000000000
H  -0.19209902403   0.98086203950   0.00000000000
H   1.57210114792  -0.98086263512   0.00000000000
1
O  q=0  mult=3  E=-75.044313229478 Eh
O   0.00000000000   0.00000000000   0.00000000000
2
O2  q=0  mult=3  E=-150.285601926162 Eh
O   0.00458817788   0.00000000000   0.00000000000
O   1.20341182212   0.00000000000   0.00000000000
1
H  q=0  mult=2  E=-0.501881000201 Eh
H   0.00000000000   0.00000000000   0.00000000000
2
OH  q=0  mult=2  E=-75.708076212254 Eh
O  -0.00439171914   0.00000000000   0.00000000000
H   0.97339171914   0.00000000000   0.00000000000
3
HO2  q=0  mult=2  E=-150.866397716386 Eh
O   0.00278925155   0.00130627938   0.00000000000
O   1.31506486547  -0.00253088079   0.00000000000
H  -0.25385411703   0.94422460141   0.00000000000
2
CO  q=0  mult=1  E=-113.283109189615 Eh
C  -0.00050842002   0.00000000000   0.00000000000
O   1.13150842002   0.00000000000   0.00000000000
5
L  q=1  mult=2  E=-189.318299583248 Eh
C   0.05959571990  -0.00777698670   0.00000000000
O   0.61946153941   1.09776733564   0.00000000000
O   0.58315263680  -1.14950728525   0.00000000000
H   1.60816196189   1.10396584237   0.00000000000
H  -0.05837185801  -1.89444890606   0.00000000000
5
F  q=1  mult=2  E=-189.311010246384 Eh
C  -0.00827775206   0.02181611872   0.00000000000
O   1.23845850101  -0.08479209983   0.00000000000
O  -0.65824761667   1.10986002287   0.00000000000
H  -0.10943061879   1.92525345140   0.00000000000
H  -0.57250251349  -0.93613749318   0.00000000000
7
A  q=1  mult=2  E=-339.665307145319 Eh
C   0.46943226270   0.21480880412   0.23100448590
O   0.33838986779   0.87394636282   1.16924476103
O  -0.80007522316  -0.83795090718  -0.12390706837
O   1.22426004960  -0.09490103891  -0.74622945588
H   2.05517744154   0.42362330219  -0.73248122771
O  -1.71170571096  -0.65434327338   0.76922612165
H  -2.43150418721  -1.29013070746   0.52230362938
```
