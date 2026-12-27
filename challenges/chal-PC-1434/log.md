# Audit log for CHAL-0004

27 December 2026, Asia/Taipei. This is a task log. No session files were accessed or exported.

## Public evidence

1. Read `BRIEF.md` before accessing the public material. Filtered the Physics Commons CSV for estimation, sensing and quantum control terms, excluding the two prohibited cards. Used the public problem statements to check the relevant hypotheses. The sample included thermal-loss estimation (PC-384), interferometric Fisher information (PC-6934 and PC-6935), feedback and cooling (PC-1431, PC-3842, PC-3843 and PC-6974), transfer and routing (PC-2715, PC-6178 and PC-90612), bosonic phase diffusion (PC-90633) and pulse complexity (PC-1434).
2. The full web catalog initially timed out. Read the public site repository's numbered JSON files through GitHub at commit `fe62b26d6a46d8b226527ffcfb1542c3a114921c`. A later streaming fetch of the live catalog decoded PC-1434 and stopped after that object. The resulting transfer message about a closed pipe occurred after decoding. Repeated the pinned lookup and compared the first settled entry. It was unchanged.
3. Set aside previous challenges and cases where a community solution had already answered a conjecture. For example, the PC-3842 card records its spin-one counterexample. The routing papers discuss a general routing question and a later star-specific bound. The PC-1434 claim allowed a direct mathematical test independent of how an open question was attributed.
4. Read Jacobs's Problem 18 and Larocca et al. directly. The initial possibility of a simple transcription error did not survive comparison with Eq. (10) and the journal abstract. The actual issue is the inference from an upper bound on tangent dimension to a sufficient number of independently set pulse angles. Checked later work for the distinction between rank and saturation depth. The cited Yamanaka preprint is used for definitions only.
5. Searched all issue states by the problem number, title marker, label, padded identifier and paper terms. The broad combined query returned one solution, #3011. Checked its label and the discussions of both submissions (seven comments on #3011 and five on #5515). The searches and results are in [sources.md](sources.md).

## Exact calculation

The test uses three adjacent pairs in descending order. The input starts on level zero. A pulse acting on two unoccupied levels cannot populate either one. The next layer can extend support by just one level. An arbitrary state on $s$ supported levels has at most $2s-2$ real tangent directions after normalization and removal of global phase. This gives the universal upper bounds.

The defining pulse areas below are the only nonzero values. Every angle, including a zero angle, is still an independent variable when taking derivatives.

| Layers | Nonzero settings, all equal to $\pi/2$ | Support allowed at arbitrary angles | Maximum Fisher rank |
| ---: | --- | --- | ---: |
| 1 | None | 0, 1 | 2 |
| 2 | Layer 1, X01 | 0, 1, 2 | 4 |
| 3 | Layer 1, X01 and layers 2 and 3, X12 | 0, 1, 2, 3 | 6 |

Ran a small in-memory Python calculation in complex coordinates to check the derivative signs. Implemented the independent real-coordinate calculation in [verify_challenge.py](verify_challenge.py). Each generator $G=-iH$ satisfies $G^3=-G$, hence a quarter turn is $I+G+G^2$. The calculation propagates every derivative, projects out the state and its phase direction, and takes four times the real Gram matrix. Integer elimination gives the ranks without a floating-point tolerance. Starting from the nine independent generators, commutator closure has real dimension 15.

Replayed the script in the designated directory with one thread per numerical runtime.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
python3 -IBS verify_challenge.py > verification_output.txt
python3 -IBS verify_challenge.py | diff -u verification_output.txt -
```

The stored output gives 2, 4 and 6. The third-layer minor is $4I_6$. As a check on the role of ordering, reversed the order of the three adjacent pairs and left the diagonals at the end. The same minor appeared in the first layer, with only X01 and X12 set to $\pi/2$. No private test, answer key or external software package is involved.

## Check on the scaling interpretation

The separation can also grow beyond a constant factor. On $2m$ levels, keep the descending adjacent $X,Y$ pairs, append both generators for every nonadjacent pair within the first $m$ levels, then append the $2m-1$ adjacent diagonal differences. This gives $K=3(2m-1)+(m-1)(m-2)=m^2+3m-1$ linearly independent generators per layer. The Lie dimension is $4m^2-1$.

From level zero the first layer ends at index at most $m-1$. Each subsequent layer can increase that maximum by at most one. After $m$ layers, level $2m-1$ is still absent. The full rank is attainable by setting the extra angles to zero, moving up one level per layer to $2m-2$ and using the last layer to rotate back down. In that last layer keep the highest pair at zero, turn the intermediate adjacent $X$ pulses by $\pi/2$ in descending order, and keep the lowest pair at zero. Each pair supplies two real transverse derivatives on a separate level, with the state ending on level one. Hence full rank is $4m-2$. The ratio $mK/(4m^2-1)$ of an insufficient count to Lie dimension is unbounded.

As a cross-check, a separate in-memory complex-vector calculation gave final ranks 6, 14, 30 and 62 for 4, 8, 16 and 32 levels. The file verifier focuses on the four-level example. Neither the finite example nor this scaling observation settles polynomial bit complexity for freely designed pulse sequences.
