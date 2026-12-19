# Nine cylinders around a unit ball

[Problem draft](proposal.md) · [Primary sources](sources.md) · [Search record](log.md) · [Checker](verify_all.py) · [Recorded output](verification_output.txt)

Can nine infinite circular cylinders touch a unit ball at the radius $r=\sin(\pi/8)/(1-\sin(\pi/8))$ of the regular eight-cylinder ring? The axes can all move. [Conjecture 13.1](https://arxiv.org/pdf/2610.13972v2#page=21) predicts that eight is the maximum.

**The target remains open in the sources checked.** The supporting calculation gives nine explicit axes with room to spare at radius $0.611963$. At the requested radius the same axes have 21 overlapping pairs.

| Configuration | Physical radius | Pairs checked | Touching | Overlapping |
|---|---:|---:|---:|---:|
| Eight parallel axes | Exact target $r$ | 28 | 8 | 0 |
| Nine skew axes | $0.611963$ | 36 | 0 | 0 |
| Same nine normalized axes | $0.611964$ | 36 | 0 | 21 |
| Same nine normalized axes | Exact target $r$ | 36 | 0 | 21 |

The second row improves on the parallel nine-cylinder example listed in [Glazyrin, Table 1](https://arxiv.org/pdf/2611.00251v1#page=3). No optimality or priority claim is made. In each row the physical axes are scaled to the indicated radius.

## Replay

Python 3.9 or later suffices. The default run needs no data files, network access or third-party packages.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
python3 -B -IS -W error verify_all.py
python3 -B -IS -W error verify_all.py | cmp - verification_output.txt
```

A passing self-test confirms the table, the scalar calculation described in [sources.md](sources.md) and the rejection tests. It does not exclude other arrangements. Optimized Python is refused.

## Check a proposed configuration

```sh
python3 -B -IS -W error verify_all.py --check candidate.json
```

The file must be a UTF-8 JSON array of exactly nine rows. A row is a nonzero quaternion `[w,x,y,z]`. Each component can be a signed integer or a pair of integers `[a,b]` representing $a+b\sqrt2$. The checker rejects booleans, decimals, extra rows and malformed components. The file limit is 128 KiB and each integer has at most 128 digits. The target is fixed in the checker.

Exit 0 with `ACCEPT` in this mode certifies a configuration at the target. Exit 1 indicates rejection of the supplied file. Other coordinate fields and geometric proofs remain admissible for the problem.

To exercise the rejection path, save the nine-axis example and pass it back to the checker. The second command should exit 1 with 21 violations.

```sh
python3 -B -IS -W error verify_all.py --near > near.json
python3 -B -IS -W error verify_all.py --check near.json
```

## Exact coordinates and derivation

For each row write $s=w^2+x^2+y^2+z^2$. Compute the foot $p=P/s$ and direction $v=V/s$ of the normalized line as follows.

```math
\begin{aligned}
P&=(s-2(y^2+z^2),\,2(xy+wz),\,2(xz-wy)),\\
V&=(2(xz+wy),\,2(yz-wx),\,s-2(x^2+y^2)).
\end{aligned}
```

These are scaled columns of the rotation defined by the quaternion. The checker verifies $P\cdot P=V\cdot V=s^2$ and $P\cdot V=0$ for every row. Multiplying a row by a nonzero scalar preserves $p$ and $v$. The following rows are the entire nine-axis certificate at the smaller radius.

```json
[
  [1, 0, 0, 0],
  [825618589, 191334220, -354938800, 394668987],
  [605601874, 51454576, -419878737, 674018281],
  [380625090, -588103341, -287680653, 653068789],
  [321366531, -721905253, 367780451, 490218215],
  [119551727, -516833081, 606676841, 592059255],
  [-18518002, 0, 549146924, 835520640],
  [-628755110, -476412473, 453584865, 414679318],
  [-607201151, -160081852, 734931904, 256038395]
]
```

At any radius $\rho$, the physical axis is $(1+\rho)p+\mathbb Rv$. Its distance from the origin is $1+\rho$. Disjoint interiors mean squared distances between normalized lines must be at least

```math
T(\rho)=\left(\frac{2\rho}{1+\rho}\right)^2,\qquad
T(r)=4\sin^2(\pi/8)=2-\sqrt2.
```

For nonparallel lines the square of the projection of $`p_j-p_i`$ onto the unit common normal gives the squared distance. For parallel lines the difference of the feet already lies perpendicular to the common direction. The checker clears positive denominators and compares exact signs in $\mathbb Z[\sqrt2]$. For opposite signs of $a,b$, comparing $a^2$ with $2b^2$ identifies the dominant term in $a+b\sqrt2$. The separate parallel branch is essential because the common normal from a cross product would vanish.

An independent calculation verifies each of the 36 skew pairs. In the frame of the first line its foot and direction are the first and third coordinate vectors. Write the relative quaternion $`\overline q_i q_j`$ as $(e,f,g,h)$ and its squared norm as $S$. Substituting in the two column formulas gives the signed triple product $4gh/S$ and squared cross-product norm $4(e^2+h^2)(f^2+g^2)/S^2$. Hence

```math
d_{ij}^2=\frac{4g^2h^2}{(e^2+h^2)(f^2+g^2)}.
```

All 36 results are strictly greater than $T(611963/10^6)$. The minimum of finitely many positive margins is positive. Continuity of $T$ therefore allows a small increase in radius and proves $`R_9>0.611963`$. The failure at $0.611964$ concerns just these axes.

For the eight-cylinder control, the feet are the vertices of a unit regular octagon and every direction is vertical. Steps of one, two, three and four around the octagon yield squared chord lengths $2-\sqrt2$, $2$, $2+\sqrt2$ and $4$ with counts $8,8,8,4$. The checker tests each pair against its expected chord, including equality at contact.
