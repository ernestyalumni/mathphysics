# YM-R428c G. Choosing a spin cutoff and a vacuum iteration depth

## Result

On the periodic SU(2) Wilson spatial graph of side four, the proposed
bounds at isotropic \(\beta=0.545\) allow **91 states per link and
four projected transfer applications** at propagation time \(p=64\).
For the single resulting Ritz direction the upper bound on the lost
fraction of the full trace at time 64 is \(9.2434848\,10^{-8}\).
At time two the same analysis allows a tight vacuum approximation
but gives a full trace loss bound above one percent. This distinction
matters for a purity test.

These are sufficient error estimates for an algorithm on the entire
gauge-invariant tensor product at the stated link cutoff. The
calculation evaluates the estimates. It does not store or contract
the full spatial vector. There is no assumption of a cheap tensor
network representation of that vector.

## Labels

**Reproduced** for the two arithmetic reductions. **Conjectured**
for the argument under the program's proof review convention,
conditional on the full labelwise bound and D1 analysis in
YM-R428c D at `a068e134`. **Inconclusive** for continuum scaling.

## Evidence

The design is at `c7b636c8`, the producer at `079942cc` and the
independent reader at `f3094397`. The predictions, decision rule and
both codes were committed before the registered run.

### 1. The omitted spin weight

Use A, e, Q, \(M_k\), \(x=h(t)\), \(r=h(4s)\), \(F_f\), \(Z_*\),
B and E from D. In this note e denotes the empty vector except
where a bond is explicitly named. The convergence condition is
\(5x<1\). Assign probability \(M_k/Z_*\) to the label list k.
For one geometric bond b, let J insert the two orientation coordinates
into the arc space. Mark just those columns of \(xB\) by \(1+y\).
Every closed word visits the column of its next bond once per
traversal, so (4) of D and the rectangular determinant identity give
\[
 \mathbb E(1+y)^{k_b}
 =\det(I-yR)^{-2},\qquad
 R=J^*((I-xB)^{-1}-I)J .
\]
This identity holds in a neighborhood of zero. The two row sums of
R coincide by the reflection that interchanges the endpoints of b
and reverses its orientation. This reflection preserves the selected
geometric bond even with parallel bonds at side two. Write v for
their common value. All entries are nonnegative. Thus
\(\operatorname{Tr}R^n\le 2v^n\). In the log series the coefficients
are \(2\operatorname{Tr}R^n/n\), bounded by those of
\(-4\log(1-yv)\). Exponentiation preserves this coefficientwise
comparison of series with nonnegative coefficients. Therefore
\[
 \Pr(k_b>K)\le \mathbb E {k_b\choose K+1}
 \le {K+4\choose3}v^{K+1}.
\]
Let \(P_K\) retain all gauge-invariant states with twice-spin on every
link at most K. It commutes with every flux projector. Sum the pointwise
diagonal bound (3) of D over the omitted labels, then integrate and
use the union bound. The result is
\[
 \operatorname{Tr}((1-P_K)A)\le
 Y_K=E Z_* {K+4\choose3}v^{K+1}.                              \tag{1}
\]
The contributions of different labels need not be statistically
independent. The probability above refers only to the positive
majorant.

For the return calculation write \(f=(I-xB)^{-1}J(1,1)^T\)
and let \(s_a\) be the sum of f over arcs leaving vertex a. For an
arc \(a\to b'\), its value equals its marked indicator plus
\(x(s_{b'}-f_{b'\to a})\), where the reverse is on the *same*
geometric bond. Eliminate the reverse value and sum. With C the
ordinary multigraph adjacency and a,b' now the marked endpoints,
\[
 (I-xC+5x^2 I)s=(1-x)(\delta_a+\delta_{b'}).
\]
By symmetry \(s_a=s_{b'}=(1-x)(g+h_1)\) for the diagonal and
neighbor entries of the vertex inverse. Hence
\(v=x((1-x)(g+h_1)-1)/(1+x)\).
The producer uses vertex Fourier eigenvalues and
\(6x h_1=(1+5x^2)g-1\), with a separate zero case. The other
reader solves the directed arc equation after a symmetry reduction.
No substitution of two copies of one directed bond for the opposite
pair is valid.

### 2. Vacuum and excited contributions

Let \(\Lambda=\lambda_0(A)\ge1\), \(\Lambda_K=\lambda_0(A_K)\ge1\)
for \(A_K=P_K A P_K\) on its range, and let \(\psi\) be a unit top
vector of A. Positivity gives \(A\ge\Lambda|\psi\rangle\langle\psi|\).
By compression and by (1),
\[
 0\le\Lambda-\Lambda_K\le\Lambda\|(1-P_K)\psi\|^2\le Y_K.
\]
Let M be half the D1 expression in D, so
\(\|QAQ\|_{\rm HS}^2\le M\).
Round \(\sqrt M\) up to the next multiple of \(10^{-18}\),
including equality, and denote the result by w. Use the following
iteration only if \(w<1\). Every eigenvalue of either operator
after the leading one is at most w by interlacing. For a unit top
vector of \(A_K\), write its decomposition as \(a e+z\) with
\(z\perp e\). Then \(a\ne0\) and
\[
 (\Lambda_K-QA_KQ)z=a QA_K e,\qquad
 \frac{\|z\|^2}{|a|^2}\le B_0=\frac{r^2 F_0}{(1-w)^2}.
\]
Indeed, applying (5) of D to the empty and each nonempty list,
choosing any one occupied bond, bounds the squared coupling by
\(r^2 M_k\). Only neutral flux contributes. Here \(F_0\) excludes
the empty label.

Take a normalized trial direction proportional to \(A_K^j e\).
Its Rayleigh quotient \(\rho_j\) for both A and \(A_K\) satisfies
\[
 \rho_j\ \ge\ \frac{\Lambda_K}{1+B_0 w^{2j}} .
\]
This follows by expanding e in an eigenbasis of \(A_K\) and
keeping just the leading contribution in the numerator. In the
denominator, the ratio of the other squared amplitudes to the
leading squared amplitude is at most \(B_0(w/\Lambda_K)^{2j}\).
Consequently for integer \(p\ge2\) and \(Y_K<1\),
\[
 1-(\rho_j/\Lambda)^p\le
 V=\min\{1,p(Y_K+B_0 w^{2j})\}.
\]
The normalized excited sum at p is at most
\(S_2^{p/2}\le w^p\), using D (1) and monotonicity of sequence
norms. The lost fraction \(1-\rho_j^p/\operatorname{Tr}A^p\)
is at most \(\min(1,V+w^p)\). Independently the full cost
\(2\log\operatorname{Tr}A^p-\log\operatorname{Tr}A^{2p}\)
is at most \(2w^p\). This last test does not need a trial state.
A failure of the vacuum or cost comparison is inconclusive.

### 3. Arithmetic decisions

Choose the smallest K in 1 through 8, then the smallest j from 0
through 64, giving \(V\le10^{-6}\). Dimensions before imposing
Gauss constraints are \(\sum_{i=0}^K(i+1)^2\). The last column
bounds the lost full trace fraction at this choice, rounded upward.
The trace fraction can exceed the vacuum target.

| L | Beta | p | K | Link dimension | j | Upper on lost fraction |
|---:|---:|---:|---:|---:|---:|---:|
| 4 | .545 | 2 | 4 | 55 | 3 | .010978608976499 |
| 4 | .545 | 4 | 4 | 55 | 3 | .000121079977903 |
| 4 | .545 | 8 | 4 | 55 | 4 | .000000157492734 |
| 4 | .545 | 32 | 4 | 55 | 4 | .000000571867039 |
| 4 | .545 | 64 | 5 | 91 | 4 | .000000092434848 |
| 4 | .545 | 256 | 5 | 91 | 4 | .000000369739389 |
| 4 | .600 | 64 | 5 | 91 | 6 | .000000390264951 |
| 4 | .650 | 64 | 6 | 140 | 11 | .000000857416453 |
| 4 | .675 | 64 | 7 | 204 | 23 | .000000688840316 |
| 2 | .352 | 64 | 5 | 91 | 4 | .000000929495230 |

At side four and .545 the upper bounds on \(Y_3,Y_4,Y_5\) are
\(2.584\,10^{-6},1.653\,10^{-8},9.911\,10^{-11}\).
At time 64 the tail contribution alone rules out K=4 for this
particular test. Increasing the iteration count alone cannot
repair that comparison. At beta .600 the \(1/45\) cost test
fails at period two and passes at period eight. On side four,
w exceeds one at .700 and .750. On side two this first occurs
at .600 on the registered grid. The search caps can also bind
with \(w<1\), for instance at side two, .545 and period 64.

Predictions G1, G2, G3 and G5 passed. **G4 failed** because the
side-two trial at .352 actually met the target with K=5 and j=4.
No threshold changed. For beta zero the first available K=1
and j=0 already give zero loss. At side four, .545 and period 64
the qualifying K values run from 5 through 8 inclusive.
The files retain every choice, including unsuccessful cases,
and the other two targets \(10^{-4},10^{-8}\).

There were 36 base records, 288 tails and 6,912 choices of cutoff,
period and target. The two readers agreed on all 7,236 records,
including the directed roundings and threshold decisions. Faults
dropping one marked orientation, changing a binomial coefficient
or using a different period were rejected. The independent reader
used the same rational M and \(F_0\) inputs. These quantities were
checked against D on its overlapping grid at the saved precision.
The new reader independently reconstructs the marked return and
determinant and performs the remaining decisions. Its source was
written by Claude without the producer outputs. A separate Codex Sol
paper review checked the argument conditional on the D hypotheses.

Run from `ledger/evidence/YM-R428c/adapt-wilson` with assertions enabled,
an existing output directory OUT, the D producer file DFILE and
the absolute path HASHFILE to this directory's checksums.

```sh
python3 -B adaptive.py create "$OUT" "$DFILE"
python3 -I -B independent.py "$OUT/input.txt" > "$OUT/independent.txt"
python3 -B adaptive.py verify "$OUT" > "$OUT/verify.log"
(cd "$OUT" && sha256sum -c "$HASHFILE")
```

In `selected.txt` the columns are side, thousandths of beta, p,
target exponent, K, j, upper full loss in units of \(10^{-15}\),
and the two strict cost flags for denominators 45 and 80. A value
of \(-1\) in either choice column withholds the decision. The
stored loss of one in this case is only a placeholder bound.

## Not done / not checked

No complete proof audit of D or G is included. A local spin
dimension of 91 does not cap the total rank on a cut. There is no
estimate here for further tensor compression of the iterates or
for their floating-point implementation. The increasing periods
in this calculation hold the spatial side fixed. Most rows have
the wrong geometry for YM-R56. Even the \(2\times4^3\) examples
establish no sequence at fixed physical length. No continuum
mass gap follows.
