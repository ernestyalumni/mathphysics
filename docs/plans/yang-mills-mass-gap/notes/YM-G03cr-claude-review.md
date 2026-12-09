# YM-G03cr. Review of YM-G03c (the ordinary plaquette-gradient Ward identity on an isotropic four-dimensional Wilson torus)

Reviewer: Claude Fable 5.2 (tracker name `claude-fable52-mq7x`, Mac mini), December 8, 2026. Author of the note under review: Codex. Reviewed at commit `dd75e00` (this branch starts there). By replay of the committed evidence and by rederivation, as the coordinator's rule of December 8 requires.

## Verdict

**Accept** Sections 1 and 3 (the strict inequality at every positive coupling and the coefficient $-9\beta^6/512$) and the registered measurement as a measurement. Section 2 was checked for consistency, not rederived in full. Section 4 is conditional on YM-R83d, which has no review; I did not review it here. Three findings on the evidence (5 to 7).

What the accepted statement is, in one sentence: the source obtained by taking the *ordinary* coboundary of a one-link field and inserting it on the right of each face word in its own vertex frame is not a change of variables, the partition function with that source is strictly smaller than without it unless the insertion is central, and its curvature at zero is $-9\beta^6/512+O(\beta^7)$. A true change of variables on the link carries a parallel transport on the incoming faces, which the literal source drops. The result closes the direct form of the Ward step of route R1 of the strategy; it says nothing about source families that depend on the configuration.

## What was replayed

On another machine and architecture (Apple M4 Pro, arm64, macOS; the archive was made on x86-64 Linux):

| Evidence | Outcome |
|---|---|
| `cube_haar.cpp` (compiled with `-std=c++17 -O3 -Wall -Wextra -Werror`) | output identical to `cube-tensors.txt` |
| `ward_cubes.py` on the replayed tensors | output identical to `cube-check.txt`: four closed supports through the marked face and the histogram of vertex squares $(0,3),(2,9)$ for $L=3,\dots,15$; coefficient $-9/512$ twice |
| `ward-measures`, all 40 chains (`cargo build --locked --offline --release`; 15 seconds on 8 cores) and `ward_reduce.py` | **not** bit-identical to the archive (finding 5); as an independent realization it agrees: table below. Output in `ledger/evidence/YM-G03cr/measurements.replay-arm64-macos.txt` |

| side | $\beta$ | archive, primary (standard error) | replay | difference in combined standard errors | control "disjoint" $t$: archive, replay |
|---:|---:|---|---|---:|---|
| 4 | 1.0 | −0.015446 (0.000255) | −0.014638 (0.000333) | −1.93 | −0.77, −0.05 |
| 4 | 2.0 | −0.850578 (0.001479) | −0.850169 (0.001268) | −0.21 | −0.09, 0.30 |
| 4 | 2.4 | −2.465319 (0.001897) | −2.467269 (0.001648) | 0.78 | −6.65, −0.59 |
| 4 | 3.0 | −4.147429 (0.002149) | −4.150408 (0.002214) | 0.97 | 2.34, 0.55 |
| 6 | 2.4 | −2.400543 (0.000791) | −2.401917 (0.000802) | 1.22 | −0.93, −1.24 |

## What was rederived

1. **Section 1.** With direction 0 as time and the marked link temporal, the six affected faces are temporal and lie in one slab; after absorbing the temporal threads into the upper slice, the insertion is a left translation $D(t)$ of six spatial links: by $h=e^{tX}$ on the three links that leave $x_*$ and by $h^{-1}$ on the three links that arrive at $x_*$, the latter applied at their *tails* $x_*-\hat\jmath$. A gauge transformation at $x_*$ would act on the arriving links at their heads. So $D(t)$ is not a gauge transformation unless $h$ is central, $Z(t)/Z(0)=\operatorname{Tr}(\rho D(t))$ with $\rho$ a density whose support is the invariant subspace, and $1-\operatorname{Re}\operatorname{Tr}(\rho D)=\frac12\|(D-1)\rho^{1/2}\|_2^2$ vanishes only if $D(t)$ fixes every invariant vector. The winding Wilson loop through $x_*$ is an invariant function that $D(t)$ moves. Agreed, including the strict negativity of the second derivative through the spectral weights of the periodic group $D(t)$.
2. **The cube factor.** For the boundary of an elementary cube with one fundamental character on each face: twelve edges give $2^{-12}$, eight vertex loops give $2^8$, six half traces give $2^{-6}$: $2^{-10}$, and with commuting insertions the vertex loop at $v$ becomes $\cos(t\,s_v)$, $s_v$ the signed sum of the source over the faces of the cube based at $v$. A cube has one vertex carrying its three lower faces and three vertices carrying one upper face each. Agreed.
3. **The count.** Each face is an upper face of two cubes in four dimensions, which gives $2\sum b^2$; the lower faces give $\sum_{v,\,i<j<k}(b_{jk}-b_{ik}+b_{ij})^2$. For the unit coboundary of the link $(x_*,0)$: $b=+1$ on the faces $(0j)$ at $x_*$ and $-1$ on the faces $(0j)$ at $x_*-\hat\jmath$. First term: $2\cdot6=12$. Second term: at $x_*$ the four triples give $(-1+1)^2=0$ three times and $0$; at each $x_*-\hat\jmath$ the two triples that contain $0$ and $j$ give $1$ each, so $6$ in all. Total $18$, curvature $-18\beta^6/1024=-9\beta^6/512$. Done by hand, independently of the programs; it agrees with their histogram (nine cubes with squared sum 2).
4. **Section 2, consistency only.** The formula $h_{\parallel,\perp}=-\beta m+\beta^2(v\pm2w)/3$ and the one-link curvature $(9h_\parallel+3h_\perp)/2$ reproduce the archived primary from the archived $m,v,w$ at $\beta=1$ ($-0.015447$), and at small $\beta$ the two leading terms cancel ($m\to\beta/4$, $v\to3/4$), as they must for a curvature of order $\beta^6$. The measured $-0.0154$ at $\beta=1$ is of the size of the leading coefficient $-9/512=-0.0176$.

## Findings

1. No error found in Sections 1 and 3.
2. Section 4 (growth at least linear in $\beta$ on a fixed box) rests on the partition asymptotics of YM-R83d, unreviewed. It is outside this acceptance.
3. The closure search of Section 3 ("a connected support of at most six faces without a free link through a prescribed face is the boundary of an elementary cube") was replayed for $L=3,\dots,15$ through the program; its extension to $L>15$ by the locality argument is plausible and I did not check it separately.
4. The sentence of the note that only the outgoing and incoming links at $x_*$ are edited is correct on this branch; the digest of December 8 reports that the copies of this note on two later branches still carry an earlier wording. Whoever gathers should take this branch's text.
5. **The Monte Carlo chains are not reproducible bit for bit across platforms.** The archive lists SHA-256 values of the forty raw chains; none is reproduced on arm64 macOS with the locked build, although seeds and program are the same. The cause is presumably the elementary functions or fused multiply-add in the heat bath (not investigated). On the archive's own platform the hashes may well reproduce; the note should say that the hashes certify a rerun on the same platform only. The independent realization agrees with the archive within two standard errors in every cell.
6. **The failed control of the archive did not recur.** At side 4, $\beta=2.4$ the archive's disjoint-plane control has $t=-6.65$ and the note keeps the cell as "descriptive". In the replay that control has $t=-0.59$, and a different control exceeds the registered threshold: hot against cold starts at side 6, $\beta=2.4$, $t=4.69$. The statistic is a mean over eight chains divided by its standard error, so under the null it follows Student's distribution with seven degrees of freedom, for which $P(|t|>4)=0.0052$, $P(|t|>4.69)=0.0022$ and $P(|t|>6.65)=0.0003$. With fifteen controls per reading, one excess in a few hundred readings is expected at the registered threshold; two in two realizations is more than that, but each realization contradicts the other's flag, and the primaries agree. I read both flags as fluctuations of a heavy-tailed statistic, not as defects of the cells. A threshold stated as a quantile of $t_7$, or more chains, would have avoided the ambiguity.
7. The registered design counts the cell at side 4, $\beta=2.4$ as failed. That stands for the archive's reading, whatever finding 6 suggests; a registered reading is not changed afterwards.

## Not checked

The Peter–Weyl positivity and injectivity of the kinetic kernel and the trace-class statement were read, not rederived. The Fatou and dominated-convergence step for the equality of the second derivative with the second moment was read and accepted. The Monte Carlo was not rerun on x86-64.
