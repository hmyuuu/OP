# PC-90252 · Exact minimax value in the Raynal–Lü–Englert family

For the full two-angle family in [Raynal, Lü and Englert, Eqs. (5)–(6)](https://arxiv.org/pdf/1103.1025#page=3), the least possible coherence is

```math
c=\frac{1+\sqrt{33}}{16}=0.4215351654086268\ldots.
```

This value **exceeds** the literal target $0.421535$. It yields an exact upper bound on $\mu(6,4)$. The matching lower bound proved here applies only within this family. The cited paper optimizes average squared distance. The minimax calculation below is a separate derivation.

## Construction

Use $w=e^{2\pi i/3}$, $x=e^{i\theta_x}$, $t=e^{i\theta_t}$ and

```math
F=\begin{pmatrix}1&1\\1&-1\end{pmatrix},\quad
Z=\mathrm{diag}(1,-1),\quad X=\mathrm{diag}(\bar x,x),\quad
T=F\mathrm{diag}(1,wt^2),\quad
Q=(w^{jk})_{j,k=0}^2\otimes I_2/\sqrt6.
```

Write $\mathcal D$ for a block diagonal matrix. Use the standard basis and

```math
\begin{aligned}
M_1 &=\mathcal D(XF,\ i\bar w t Z\bar X^2 F,\ XT)Q,\\
M_2 &=\mathcal D(F,T,T)Q,\\
M_3 &=\mathcal D(\bar X F,\ \bar w \bar X T,\ -it Z X^2 F)Q .
\end{aligned}
```

Each block divided by $\sqrt2$ is unitary, as is $\sqrt2 Q$. Each entry of each $M_a$ has modulus $1/\sqrt6$.

## Proof of the minimax value

Set

```math
y=\sin^2\theta_x,\quad z=\sin\theta_x\cos(\theta_t+\pi/3),
\quad h=1-2y,\quad u=z-h,\quad g(y)=3(1-y)(4y-1).
```

For each pair of distinct $M_a,M_b$, the 36 entries of $M_a^\dagger M_b$ have the following values of **nine times the squared modulus**, listed with multiplicities.

| Type | Value | Count |
|---|---|---:|
| $A$ | $12(1-y)^2+8(1-y)u$ | 6 |
| $B$ | $(3h+2u)^2$ | 6 |
| $G$ | $g(y)-4(1-y)u$ | 12 |
| $D_+$ | $(u+\sqrt{3(y-z^2)})^2$ | 6 |
| $D_-$ | $(u-\sqrt{3(y-z^2)})^2$ | 6 |

Indeed, [Eqs. (8)–(11)](https://arxiv.org/pdf/1103.1025#page=4) give entries of moduli $|\alpha|,|\beta|,|\gamma|,|\delta|,|\epsilon|$ divided by $6$ with these counts. Taking the squared moduli and dividing by four gives $A=4(1-y)(1+y+2z)$, $B=(h+2z)^2$, $G=(1-y)(1+4y-4z)$ and the unordered pair $(h-z\pm\sqrt{3(y-z^2)})^2$. Substituting $z=h+u$ gives the table.

Let $y_\ast=(17+\sqrt{33})/32$ and $S=9c^2<8/5$. Suppose the coherence is at most $c$. Then all five values are at most $S$. Their averages satisfy

```math
\frac{A+2G}{3}=2(1-y)(1+2y)\le S,\qquad
\frac{B+D_++D_-}{3}=1-2y+4y^2\le S.
```

The first quadratic exceeds $8/5$ on $[0,3/5]$ by concavity. The second is strictly increasing for $y>3/5$ and equals $S$ at $y_\ast$. Thus $3/5<y\le y_\ast<3/4$. By concavity of $g$ and the identities $g(3/5)=42/25>S$, $g(y_\ast)=S$, we have $g(y)\ge S$ with equality only at $y_\ast$. Therefore $G\le S$ forces $u\ge0$. From $A\le S$ and $1-y>1/4$ we obtain $u<(8/5-3/4)/2=17/40$. Since $h<-1/5$,

```math
S\ \ge\ \frac{D_++D_-}{2}=g(y)+2u(-3h-u)\ \ge\ g(y)\ \ge\ S.
```

Consequently $u=0$ and $y=y_\ast$. Conversely, take $\sin\theta_x=(1+\sqrt{33})/8$ and $\theta_t=\pi/3$. These choices give $y=y_\ast$ and $u=0$. Then $B=G=D_+=D_-=S$, while $A=12(1-y_\ast)^2<S$. This proves attainment and characterizes every minimizer in the two variables $(y,z)$.

## Relation to the benchmark

The above construction has 90 overlaps of magnitude $c$, 18 of magnitude $2(1-y_\ast)/\sqrt3=0.3339768279680617\ldots$, and 108 of magnitude $1/\sqrt6$. In the [pinned L3 file](https://github.com/radiatus-generis/approx-mub-coherence/blob/7890cdfa42bc554f8d438a0cc832273fa0311e89/submissions/L3_challenger.json), direct inner products for the three supplied bases agree with the first two groups within $3\times10^{-13}$. Overlaps with the identity range from about $0.408133$ to $0.408364$. There is slack to move the identity basis relative to the other three. For example, any unitary $V$ with operator norm $\Vert V-I\Vert_2<c-1/\sqrt6$ may replace $I$ while preserving coherence $c$, by Cauchy–Schwarz. Agreement of overlap magnitudes alone does not establish equivalence of the triples.

## Exact first-order certificate for unrestricted perturbations

At the attaining point take $\theta_x$ in the first quadrant and $\theta_t=\pi/3$. The following argument allows **all four bases to move independently**. It proves stationarity of the maximum, without a conclusion about higher-order descent.

Use cyclic indices $1,2,3$ on the nonstandard bases and set $O_j=M_j^\dagger M_{j+1}$. Give unnormalized weights $W_j$ to squared moduli in the table. Type $A$ gets zero, type $B$ gets $r=(9-\sqrt{33})/6$, and types $G,D_+,D_-$ each get one. Give zero weight to all pairs involving the standard basis. Dividing by $18r+72$ makes this a probability distribution on active constraints.

Set $P_j=\mathbf{1}-W_j$ entrywise, with $\mathbf{1}$ the all-ones matrix. Write

```math
p=2c,\qquad a=\sqrt{1-p^2},\qquad \tau=4a^2/3,\qquad
b=a-i\sqrt3\,p/(4a),\qquad d=(\sqrt3+i)/4.
```

For $S_3$ the permutation matrix with ones at column minus row equal to $1\bmod 3$, let

```math
R(v,s)=\begin{pmatrix}v&s\\-\bar s&\bar v\end{pmatrix},\qquad
E_j=(P_j\circ O_j)/\tau
```

where $\circ$ denotes entrywise multiplication. The three corrections are

```math
E_1=I_3\otimes R(b,d),\quad E_2=S_3\otimes R(\bar b,d),\quad
E_3=S_3^2\otimes R(-1/2,2bd).
```

To check these identities, [Eqs. (8)–(9)](https://arxiv.org/pdf/1103.1025#page=4) place the blocks carrying $A,B$ at the positions of $I_3,S_3,S_3^2$, respectively. Substitution of $x=a+ip$ and $t=e^{i\pi/3}$ gives the respective blocks $R(\tau b,2cd)$, $R(\tau\bar b,2cd)$ and $R(-c,2\tau bd)$. The type $B$ entries are off-diagonal in the first two blocks and diagonal in the third. Now use $(1-r)c=\tau/2$. Since $|b|^2=3/4$ and $|d|^2=1/4$, the $E_j$ are unitary and direct multiplication gives $E_1E_2E_3=-I_6$.

For arbitrary unitaries $U_j$ write $V_j=U_j^\dagger U_{j+1}$. Expanding the squared Frobenius norm and using $E_1E_2=-E_3^\dagger$ gives

```math
f(U)=\|U_1 E_1+U_3 E_2^\dagger-U_2\|_F^2
=18-2\sum_{j=1}^3\mathrm{Re}\,\mathrm{Tr}(E_j^\dagger V_j).
```

At $U=M$ each trace equals $6(4a^4/3+(1-r)c^2)/\tau=6(a^2+c/2)=3$. Hence $f(M)=0$, proving the exact linear identity $M_1 E_1+M_3 E_2^\dagger=M_2$ and $df(M)=0$. Finally $\sum_{m,n}|(V_j)_{mn}|^2=6$, so at $M$ the weighted sum of differentials satisfies

```math
\sum_{j,m,n}(W_j)_{mn}\,d|(V_j)_{mn}|^2
=-2\tau\sum_j\mathrm{Re}\,\mathrm{Tr}(E_j^\dagger\,dV_j)
=\tau\,df(M)=0 .
```

All 90 active weights are positive. Any direction decreasing one of the active squared overlaps to first order must increase another.

### Symmetry and a phase obstruction beyond the two-angle family

The corrected matrices $N_1=M_1E_1$, $N_2=-M_2$, $N_3=M_3E_2^\dagger$ sum to zero. Setting $H=N_1^\dagger N_2$, unitarity of $N_3=-N_1(I+H)$ implies $H+H^\dagger=-I$, hence $I+H+H^2=0$. Thus $N_j=N_1H^{j-1}$ and $H^3=I$. The corrections mix columns in pairs, so this is a symmetry of the corrected matrices.

There is also a conditional obstruction for arbitrary triples. Let the three $E_j$ be any fixed unitaries with $E_1E_2E_3=-I$ having two nonzeros per row of moduli $\sqrt3/2$ and $1/2$. Assume the entries of $V_j$ on this support have matching phases, meaning $`\overline{(E_j)_{mn}}(V_j)_{mn}`$ is nonnegative real. Then the coherence of the three bases is at least $c$.

Indeed, if all entries have modulus at most $c$, the two supported moduli $m,n$ in one row satisfy $m^2+n^2\ge 1-4c^2$. Write $s=\sqrt{1-5c^2}=2(1-y_\ast)/\sqrt3$. Minimizing $(\sqrt3\thinspace m+n)/2$ on that region in $[0,c]^2$ reduces by monotonicity to the arc $m^2+n^2=s^2+c^2$. The objective on the arc is concave in $m^2$, and the smaller endpoint value occurs at $(s,c)$, giving $(\sqrt3\thinspace s+c)/2=1/2$. If all entries have modulus strictly below $c$, the contribution of every row is strictly larger. Summing over 18 rows contradicts $f(U)\ge0$. The argument leaves triples with other phases unrestricted.

## Further seed formulas

**Karlsson.** Use the generic construction of [Proposition 4 and Section 5](https://arxiv.org/pdf/1003.4177#page=3). For a traceless Hermitian involution $L$ of size two, set $A,B=F(-I_2\pm i\sqrt3 L)/2$, with plus for $A$. For $C=A,B$ write $a=C_{12}^2$, $b=C_{11}^2$ in one-based indexing, and $m_C(s)=(as-b)/(\bar b s-\bar a)$. Choose a phase $z_1$ and take $z_3^2=m_A(z_1^2)$, $z_4^2=m_B(z_1^2)$, $z_2^2=m_B^{-1}(z_3^2)$ away from degeneracies. Use $Z_j=\mathrm{diag}(1,z_j)F$ for $j=1,2$ and $Z_j=F\mathrm{diag}(1,z_j)$ for $j=3,4$. The unitary is

```math
\frac1{\sqrt6}\begin{pmatrix}
 F&Z_1&Z_2\\
 Z_3&Z_3 A Z_1/2& Z_3 B Z_2/2\\
 Z_4&Z_4 B Z_1/2& Z_4 A Z_2/2
\end{pmatrix}.
```

**Szöllősi.** From [Section 2, Eqs. (1)–(14)](https://arxiv.org/pdf/0811.3930#page=2), choose $\alpha$ inside both deltoids, for example $|\alpha|<1$. For $s=\alpha,-\alpha$ respectively, select two distinct roots $r,q$ of $v^3-sv^2+\bar s v-1=0$ and form the circulants $A,B$ with first rows $(1,1/r,1/(rq))$ and subsequent rows right shifts. The three successive cyclic ratios sum to $s$ in this convention, so the two sums cancel. The normalized matrix is

```math
\frac1{\sqrt6}\begin{pmatrix}A&B\\ B^\dagger&-A^\dagger\end{pmatrix}.
```

