# [Challenge] PC-1434: Lie dimension does not bound the parameter count for rank saturation

### Problem

PC-1434

### Challenge type

Statement is ambiguous or differs from its source

### Description

The first settled result on [PC-1434](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1434) treats the Lie algebra dimension as a proved upper bound on the “critical number of control parameters” for periodic circuits. The entry leaves unclear whether one may reorder the controls or must use the prescribed periodic sequence. A bound on independent directions cannot settle the second question. In the example below, **18 independently tunable angles in two layers give at most four directions, even though the Lie dimension is 15. Three layers give six directions.**

Please replace that entry with the rank bound $`R_\mu\leq\dim(\mathfrak g_S)`$ from Theorem 1. The number of parameters needed to attain the rank depends on the order of the pulses. The open question about the bit length of controls can stay as written.

### Evidence and references

[Larocca et al., PDF](https://arxiv.org/pdf/2109.11676) (23 September 2021), pp. 3–5, use $M=KL$ independent angles in Eq. (2), the pure-state quantum Fisher information matrix in Eq. (6), and simultaneous rank saturation in Definition 3. Theorem 1, Eq. (9), bounds rank. The authors themselves infer sufficiency in Eq. (10), and the [journal abstract](https://doi.org/10.1038/s43588-023-00467-6) (26 June 2023) also claims the parameter bound. The card presents this inference as settled, but it fails even with linearly independent control Hamiltonians.

Use two qubits, basis states $|0\rangle,\ldots,|3\rangle$, and the single input $|0\rangle$. For $E_{ab}=|a\rangle\langle b|$ put

```math
X_{ab}=E_{ab}+E_{ba},\qquad
Y_{ab}=-i(E_{ab}-E_{ba}),\qquad
Z_{ab}=E_{aa}-E_{bb}.
```

Each layer applies $e^{-i\theta H}$ in this **chronological** order, with a fresh angle at every position.

```math
X_{23},Y_{23},X_{12},Y_{12},X_{01},Y_{01},Z_{01},Z_{12},Z_{23}.
```

These nine traceless Hermitian matrices are linearly independent. Commuting the adjacent skew generators gives the two off-diagonal generators on each longer link. Together with the three diagonals they span $\mathfrak{su}(4)$, of dimension 15, acting irreducibly.

**Upper bound for every angle choice.** The $23$ gates run before the $12$ gates, which run before the $01$ gates. Each layer can raise the highest occupied index by at most one. After two layers the state and all derivatives lie in the first three coordinates. Projecting off the complex state line leaves at most $2(3-1)=4$ real directions.

**Exact attainment.** Set every angle to zero except the $X_{01}$ angle in layer 1 and the $X_{12}$ angles in layers 2 and 3, each set to $\pi/2$. The final state is $i|1\rangle$. Differentiating the first six angles of layer 3 in order gives

```math
i|3\rangle,\quad -|3\rangle,\quad |2\rangle,\quad
i|2\rangle,\quad |0\rangle,\quad -i|0\rangle.
```

They are perpendicular to the state and orthonormal for the real inner product. Their Fisher block is $4I_6$, attaining the pure-state maximum $2(4-1)=6$. Thus the first saturating whole layer count is three, or 27 parameters. Even the strict test $`M>\dim(\mathfrak g_S)`$ fails at $`18>15`$.

**Order matters.** Keep the same nine generators but run the $X,Y$ pairs in the order $01,12,23$, followed by the same diagonals. Set only $X_{01}$ and $X_{12}$ to $\pi/2$. In just one layer the first six derivatives now span the real and imaginary directions on levels 0, 1 and 3 around the final state $-|2\rangle$. Their Fisher block is again $4I_6$. Thus the minimum whole-layer parameter counts are 9 and 27 for the same Lie algebra and input.

For the distinction between maximum rank and the first depth attaining it, see also [Yamanaka et al., Secs. II C–D](https://arxiv.org/pdf/2606.05719) (4 June 2026), Eqs. (21)–(29). They explicitly discuss parameter redundancy. The calculation above uses the fixed periodic order and does not restrict arbitrary pulse synthesis.

### AI trajectory

See [log.md](log.md) and [verify_challenge.py](verify_challenge.py) for the local audit and reproduction. No session export is attached.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | red-team
