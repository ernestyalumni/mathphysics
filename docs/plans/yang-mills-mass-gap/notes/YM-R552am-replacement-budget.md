# YM-R552am. Budget check and detection by fixed local tests

## Result

The two parts of the R552ak induction use disjoint sets of transfer
steps. Their common endpoint admits both estimates with slack.
At fixed replacement level, both the matching coefficients and
the matched native labels have bounds independent of cutoff and
period. A joint limiting Gram argument then detects any native
spectral projection of positive word mass by an individual fixed
test from a finite list. The argument needs no W5 assumption.

## Labels

**Conjectured** for the paper deductions. This is an author check,
not independent confirmation. **Source-claims** for the November
contracts and R552ak–al. No measurement or Lean build.

## Evidence

### 1. Which estimates are charged

Use R552ak notation and the issued inputs of R552al. Recall
\(r\le m\le l<k<N\), with \(l\) fixed. The letter \(c_i\) denotes
the column bound, \(E_k=4(1+c_k)\), \(L_i=a_i/a_{i+1}\) and
\(G(k,i)=(a_i/a_k)^{1/8}\) for \(i\le k\).
Take a single coordinate of norm one at \(k\) with no remainder.
From `Antilles` and `G09`, for the discrepancy with coordinate
\(x_i\) and remainder cost \(u_i\),
\[
 G(k,i)(u_i+\|x_i\|_1)\le E_k,\qquad
 \|x_k\|_1\le1/(16(1+c_k)).
\]
The comparison uses this same discrepancy twice as data, for
a bound on its coordinate and for a bound on its whole cost.
It does not introduce a second discrepancy. The following
independent scalar checks expose the slack.

Define \(w_i\) starting at the fixed \(l\) by R552ak (6)
and continue all the way to \(N\) by \(w_{i+1}=\phi_i w_i\).
By `Paddle.march`, restarting the scalar recursion at \(k\)
with exactly \(w_k\) gives the same tail. For \(l\le i\le k\)
put \(A_i=w_i a_i^{-d}E_k/G(k,i)\). Then
\[
 A_l=\zeta_l/4,\qquad
 A_{i+1}=\phi_i L_i^{d+1/8}A_i
                  \le(\zeta_{i+1}/\zeta_i) A_i .
\]
The inequality is `Mauve.jump` or `Scrim.jump` with the
additional factor \(L_i^{-7/8}\le1\) dropped. This gives
\[
 \begin{aligned}
 w_i a_i^{-d}(u_i+\|x_i\|_1)&\le \zeta_i/4,\\
 w_k\,\mathrm{moneys}(-v_j,k)
     &=w_k c_k a_k^{-d}\|e_j-x_k\|_1\\
     &\le \frac{33c_k}{512(1+c_k)}\zeta_k<\zeta_k/8 .             \tag{1}
 \end{aligned}
\]
The second line uses \(G(k,k)=1\). In particular a claim that
either of these two expressions exhausts the allowance would
fail even by direct arithmetic.

Here is the check at the polynomial level. Index a step by its
**output** \(i\), so it maps \(i+1\) to \(i\).

| Location | Object and bound |
|---|---|
| \(k\le i<N\) | Apply the native proof through `Placed` line 31, using (1) at \(k\). No discrepancy insertion has been made. |
| At \(k\) | Multiply once by the exponential of the masked singleton. Only the exponential singleton entry changes. The forced profile and both higher arrays remain identical. |
| \(l\le i<k\) | Apply `Duty.pre` once per step to the modified polynomial, using the discrepancy's singleton estimates. |
| At \(l\) | Apply `Caprese.toasted` and the integrated price estimate once. |

For the second row the exact hypothesis is `Accent.Served` in
`Accent` lines 38–46. It requires bounds on the two higher arrays
and the representation identity. There is no bound in that
predicate on the new singleton plus the absolute value of the
old singleton. Preservation here depends on the exact addition
of the two entries proved in R552ak Section 4. An arbitrary
perturbation of the **forced profile** would generally change
the field polynomial and require a fresh check.

For the third row write \(I=w_{i+1}, J=w_i\). In `Temper`
lines 43–63, `Duty.pre` takes the incoming `Served` budget 1,
the support exponent comparison, occupancy and `Repegs`,
a dominated output forced array, the output singleton equality
and one `Tale` per source with \(2I s\le1,\ I t\le1\).
Using `Bakery` lines 53–65 with
\(d'_i=\mathrm{orbitCost}(\psi_i+2c_{i+1})\) gives
\[
 2I s\le 2d'_i A_{i+1}\le1/4,\qquad
 I t=w_{i+1}a_i^{-d}u_i\le A_i\le1/4 .
\]
These inequalities use `Fiesta.room,coin` and \(I\le J\).
The internal change from \(I\) to \(\delta_i I\), followed by
the comparison with \(J\), is part of `Duty.pre`. `Paddle.desal`
pays the corresponding `Repegs` with the specified positions.
No alteration of weights occurs at the join. The two incoming
higher arrays have the original full exponent at \(k<N\).
`Frost.higher` outputs the full exponent again. In particular,
there is no sum of two unit budgets at \(k\), and no second
application of the terminal normalization or of the gain.
All telescope terms in the word estimate are bounded by separate
root tests and added with the triangle inequality.

### 2. What may move with the regulator

The labels \(v_j=D a_j^*\) and the coefficients \(\lambda_j\)
of R552ak may depend on both \(N,p\). They are chosen before the
field is sampled. They need not converge. In fact let
\(C_{r,k}=\prod_{i=r}^{k-1}c_{i+1}\). For each fixed \(k\),
`Source/Insertion.Based.front,back,reads` give
\[
  \|I_kD^{-1}v\|_1\le C_{r,k}\|v\|_1,\qquad
  \|D y\|_1\le C_{r,k}(a_r/a_k)^d\|I_k y\|_1 .
\]
The first uses `back`, the second uses `front` and
\(\prod_{i=r}^{k-1}L_i^d=(a_r/a_k)^d\). Thus
\[
   \|v_j\|_1\le (33/32) C_{r,k}(a_r/a_k)^d,\qquad
   \sum_j|\lambda_j|\le(32/31)C_{r,k}\|v\|_1 .                  \tag{2}
\]
None of these bounds uses a norm bound on \(D^{-1}\) alone.
No use is made of a return theorem on **moving** native labels.
The column decomposition is recombined to the original fixed
label at the same \(N,p\), before either limit.

For a fixed grid word \(f\), undo the cell orientations first.
For each resulting label \(v_x\), choose all coordinate templates
(3) of R552ak at level \(k\), without matching coefficients.
Normalize each by \(2/(\zeta_{d_x,k}a_k^{d_x})\), an upper bound
for its modulus. Apply the cell copies and the conditional
pullbacks and take products over the word. This gives a finite
list \(b_{k,J}\) of fine probes of modulus at most one. The
multi-index \(J\) just lists one coordinate per site. A copy with
conjugation conjugates the scalar coefficient as well.
The templates on the output grid are fixed local functions,
including their threshold masks, for all large periods. Indeed
`Conv.vac` fixes the threshold, and the fixed stencils with one
extra flag layer use the same embedded integer paths. The law
and the fine pullback kernels may still depend on \(N,p\).

Write a superscript \(c\) for subtraction of the actual ordinary
mean. For fixed \(k\) and all fitting regulators we have
\[
 \left\| f^c-\sum_J \alpha_{k,J}(N,p)b_{k,J}^c\right\|_{\rm ref}
       \le\epsilon_f(k),\qquad
 \sum_J|\alpha_{k,J}(N,p)|\le
 B_f(k):=\prod_x
 \frac{64 C_{r_x,k}\|v_x\|_1}{31\,\zeta_{d_x,k}a_k^{d_x}} .       \tag{3}
\]
This is (2), expansion of the finite product, R552ak (13)
and centering as in R552al. The error tends to zero as \(k\)
increases. If a factor is zero the word is zero. For finite
linear combinations use a concatenated list and the corresponding
sums weighted by absolute coefficients. A fixed list here means
fixed as \(N,p\) vary, with \(k,f\) held fixed.

### 3. Joint Gram limits without new continuum field assumptions

Fix the issued refinement. Choose countably many native grid
words, for instance all with coordinate labels in every finite
grade, with the empty word. By multilinearity and R552al Section 2
their span is dense in the unselected OS chamber. Include all
the lists from Section 2 at admissible \(k\) and all integer
forward translates of the native and auxiliary words. The shift
unit is one in schedule coordinates. It embeds in every lattice.
At finite cutoff translate the entire fine function. Include
constants and ordinary means in recording the Gram entries.
Auxiliary words are bounded independently of the cutoff at fixed
\(k\). Native paired readings have their given returns.

Take a simultaneous subsequence for the countable auxiliary data
and coefficients as follows. At each sufficiently large fixed
period, each fitting native diagonal is eventually bounded in
\(N\) by its fixed-period return. Each fitting auxiliary diagonal
is bounded by the squared ordinary supremum. Reflection
Cauchy–Schwarz bounds mixed entries. Select one inner subsequence
at that period for all fitting entries and the coefficients in
(3). At each period omit entries that do not fit, filling them
by arbitrary finite dummy values. For each fixed entry these
omissions end at sufficiently large periods. Native diagonals
have the common outer limits, so the same bounds and (3) give
an outer diagonal subsequence along the issued refinement.
This selection preserves every specified native return. It does
not identify a unique auxiliary continuum law. In particular,
these are **iterated** limits, with no assertion about arbitrary
coupled sequences of cutoffs and periods.

All fixed Gram minors are positive semidefinite by fine reflection
positivity and eventual fit. Quotient by null vectors and complete.
Denote the resulting space by \(\mathcal K\), the shift on the
formal lists by \(T\) and the empty vector by \(\Omega\).
The native subspace is isometrically the unselected chamber.
For finite sums \(y,z\), translation invariance gives
\(\langle Ty,z\rangle=\langle y,Tz\rangle\) before the quotient.
In particular a null vector shifts to a null vector by pairing
with \(Ty\). For every finite sum \(y\), the norms of \(T^j y\)
are bounded over all \(j\ge0\). This is immediate separately
from the native positive-time contraction and the ordinary bounds
on each shifted auxiliary word, then by the triangle inequality.
With \(a_j=\|T^j y\|^2\), symmetry and Cauchy–Schwarz imply
\(a_{j+1}^2\le a_j a_{j+2}\). An increase \(a_1>a_0>0\)
would force geometric growth. Thus \(T\) extends to a self-adjoint
contraction. Use
\[
                 X=T^2,\qquad 0\le X\le 1 .
\]
On the native subspace this is \(e^{-2H}\) by the native plant
translation identity. That subspace is reducing by self-adjointness.
Squaring avoids needing any half-step reflection proof for the
auxiliary functions. This reasoning does not place a finite-period
thermal measure on \([0,1]\).

### 4. A fixed test detects native spectral mass

Let \(v\) be the centered native word vector in (3), and let
\(u_{k,J}\) be the corresponding centered auxiliary vectors.
The coefficient limits on our subsequences satisfy the same
absolute sum bound. Expanding the finite Gram norm and passing
to both limits in (3) gives
\[
           \left\|v-\sum_J\alpha_{k,J} u_{k,J}\right\|
                        \le \epsilon_f(k).                      \tag{4}
\]
There is no assertion that the \(u_{k,J}\) individually belong
to the native subspace. Let \(P_{\rm nat}\) project onto it.
For any Borel interval \(I\subset[0,1]\) put \(P={\bf1}_I(X)\),
\(s=\|Pv\|\). Whenever \(s>\epsilon_f(k)\), (4) implies
\[
   \max_J \|P P_{\rm nat}u_{k,J}\|
                   \ge \frac{s-\epsilon_f(k)}{B_f(k)} .           \tag{5}
\]
Indeed apply the two commuting projections and the triangle
inequality. More specifically, pairing (4) with \(Pv\) gives
\(\max_J|\langle Pv,u_{k,J}\rangle|
\ge s(s-\epsilon_f(k))/B_f(k)\). Since \(\|Pu\|\ge\|P P_{\rm nat}u\|\),
one fixed bounded test has full diagonal mass in \(I\) of at least
the square of (5). The choice of index may depend on the
subsequence and interval. For example if \(I\subset[z,1]\)
with \(z>0\), this **same** test has
\[
    \langle u_{k,J},X^n u_{k,J}\rangle
       \ge z^n (s-\epsilon_f(k))^2/B_f(k)^2\quad(n\ge0).         \tag{6}
\]
Thus the estimate concerns an entire returned sequence, even
when a particular matching coefficient has no limit on the
original regulator sequence.

This is one-way detection. Extra spectral weight in an auxiliary
diagonal may live in the orthogonal complement of the native
space. For example take \(X=\mathrm{diag}(1,1/4,3/4)\), native
space the first two axes with vacuum the first, and auxiliary
vectors \((e_2+e_3)/2,(e_2-e_3)/2\). Their sum is the centered
native \(e_2\) exactly. Each auxiliary diagonal gives positive
mass at \(3/4\) while the native mass there is zero. This algebraic
control checks the direction of the implication only. Neither
a single finite-torus diagonal nor a fitted exponent is a native
spectral falsifier. Return errors and actual native overlap must
be accounted for.

### 5. Source checks

Here `S` is `OpenAI-YM-20261104`. The excerpts below were
displayed in the terminal. `FAK` and `FAL` are the repository
paths to R552ak and R552al on this branch. These also record
the source checks on the producer, mask geometry, signed returns
and plant translation.

```sh
V=c1bb5a5566b2bad9d593980d470439f815895317
so(){ git -C "$S" show "$V:lean/$1.lean" |cat -n|sed -n "$2"|cut -c1-245; }
git show 8a3ff0473:$FAK|sed -n '148,181p;277,298p'
git show 8a3ff0473:$FAK|sed -n '354,357p;373,386p'
git show 8a3ff0473:$FAL|sed -n '90,107p'
so YM/Source/Insertion '90,114p'
so YM/MergeProof/Temper '43,63p'
so YM/MergeProof/Paddle '12,18p;47,63p'
so YM/MergeProof/Accent '38,46p'
so YM/MergeProof/Caprese '27,42p'
so YM/FullVolume/Fields/Tarry '53,70p'
so YM/FullVolume/Dusk/Placed '21,33p'
so YM/MergeProof/Traps '37,42p'
so YM/Bid/Loan '121,123p'
so YM/Extra/SOURCE_HISTORIES/Replay '26,41p'
so YM/Work/G09 '183,188p;210,213p'
so YM/MergeProof/Antilles '43,55p'
so YM/RG/History '204,210p'
so YM/Labels/Reference '123,129p'
so YM/MergeProof/Brioche '18,24p'
so YM/MergeProof/Crisp '20,23p'
so YM/MergeProof/Bakery '53,65p'
so YM/OS/Dynamics '57,61p'
```

## Not done / not checked

**GAP:** The exact representation identities of R552ak still
require independent audit. No bound on the physical mixing of
the fixed tests has been proved. No W5, auxiliary uniqueness,
return rate, transfer identification for the extra vectors,
or continuum mass gap is asserted.

## Resume here

Review the indices of `Duty.pre` at the join and the use of
`Based.front` in (2). For applications of (5), first separate
the native and auxiliary spectral components. Look for a
two-sided test using a measured cross reading or a residual
bound instead of an auxiliary diagonal alone.
