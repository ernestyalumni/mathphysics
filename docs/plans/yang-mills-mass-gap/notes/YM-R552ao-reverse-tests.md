# YM-R552ao. A reversible three-delay test on the output dictionary

## Result

Normalize each local output test by its copied root plus a small
coefficient penalty. On every fixed finite layout, a native gap
then bounds the positive three-delay defect by an explicit squared
replacement error. Conversely, vanishing positive defects on all
layouts imply that gap. The tested forms use the actual output law
without the unknown matching coefficients. A centered variant tests
vacuum uniqueness too. The limits and finite certification costs
are essential.

## Labels

**Conjectured** for these paper implications, conditional on
R552ak–am. **Source-claims** for the issued returns, reflection
and physical attachment. No numerical estimate, independent
audit or unconditional sign.

## Evidence

### 1. Tests and quantifiers

Use the issued setup of R552al, including its substitution for
the producer data. Fix the common outer refinement \(p_h\). Use
a physical time step of 2 in schedule units, so that the unit
shift construction of R552am gives \(X=e^{-2H}\) on the native
unselected OS chamber. Write \(\mathcal L=\limsup_h\limsup_N\).
Fix \(0<q<1\). The target in the first test is
\[
             {\bf1}_{(q,1)}(X)=0.                                \tag{1}
\]
This allows any fixed space. The second target replaces (1) by
absence of \((q,1]\) on the complement of the unit empty word.

A layout is a finite list of future words specifying distinct
sites within each word, all on the nested grid of R552al, with
one fixed degree at each occurrence. Keep the sites, degrees
and number of terms fixed. Different words may share sites.
Choose a common cell level \(m\) and fixed stop \(l\) as in
R552ak, with every future cell strictly in the future. Use all
large \(k>l\) and \(N>k\) in the order below. The cells use the
aligned origin, and every occupied cell uses the prescribed copy
of a zero-cell template, with conjugation where required.

For one occurrence of degree \(d\), take an arbitrary complex
combination \(H_z=\sum_j z_j h_j\) of the **coordinate list in
R552ak (3)** with its displayed \(a_k^{-d}\) retained
and without the subsequent unit-disk normalization of R552am.
Let \(b_z(F)=\mathbb E[H_z(Y_k)\mid F]\).
For \(K=n_m^4\) define
\[
 \begin{split}
 R(z)&=\left|\mathbb E\prod_{c}\mathrm{copy}_{c,k}H_z(Y_k)
                                                   \right|^{1/K},\\
 \mathcal N(z)&=R(z)+a_k^\sigma\|z\|_1,\qquad 0<\sigma<1/8 .
                                                                    \tag{2}
 \end{split}
\]
This is evaluated anew at the actual \(N,p,k\). It includes the
entire periodic array. By R552aj Section 3 the copies use disjoint
seed cones given \(F\). Thus \(R(z)\) equals the **fine** root
\(R_m(b_z)\). No reflection positivity assumption on an effective
action is needed. This identity makes \(R\) a seminorm, hence
\(\mathcal N\) a norm. The penalty keeps a nearly null direction
from receiving an arbitrarily large coefficient.

Use independent choices with \(\mathcal N(z)\le1\) for each
occurrence. Form the product of the copied tests in each word
and a complex sum of those products with sum of absolute outer
coefficients at most one. Denote the resulting output function
by \(A\). Define its three readings
\[
     C_j=\mathbb E[(\Theta A)(Y_k)\,(\tau_{2j}A)(Y_k)],
                           \qquad j=0,1,2,                        \tag{3}
\]
where \(\Theta\) includes conjugation. The sums include all mixed
terms. Because the translated future and reflected past cones
are disjoint, these are exactly the fine reflected readings of
\(B=\mathbb E[A(Y_k)\mid F]\) and its translates. Within each
product \(B\) uses the separate pullbacks, again by disjointness.
Across summands no disjointness is needed. The grid translations
commute with the history by the aligned symmetries.

Set
\[
   D_3=-q C_0+(1+q)C_1-C_2,\qquad
   D_2=(C_1-|\mathbb E A|^2)-q(C_0-|\mathbb E A|^2).
\]
Use real parts if written with unsymmetrized entries. Write
\[
    L_j(k)=\mathcal L\sup_A (D_j)_+,\qquad j=2,3,                 \tag{4}
\]
with the supremum for the fixed layout. The choices may depend
on \(N,p\), never on the sample field itself. Take the supremum
of the **combined** defect before either limit, using a common
choice at all delays. These are output-law tests once the
schedule, templates and layouts are specified.

### 2. From any normalized output word back to the native space

For each degree let \(c_k\) be the column bound and set
\[
 \begin{split}
  R_d^*(k)&=\exp\!\left[(a_m/a_l)^4\mathrm{Vac.treasury}(l)+5\right]
      \frac{16(1+c_k)}{\zeta_{d,l}a_l^d}\,(a_k/a_l)^{1/8},\\
  \rho_d(k)&=a_k^{-\sigma}R_d^*(k),\qquad
  \Delta(k)=\max_w\left\{\prod_{x\in w}(1+\rho_{d_x}(k))-1\right\}.
                                                                    \tag{5}
 \end{split}
\]
The maximum is over words in the list. \(R_d^*(k)\) is the
individual column bound **before** the inverse linear combination
in R552ak (1). In fact (10)–(11) there give precisely this root
bound for \(b_j-O(v_j)\), with \(O\) the native fine point.
It follows by the root triangle inequality that
\[
     R_m\left(b_z-O\left(\sum_jz_jv_j\right)\right)
        \le\|z\|_1 R_d^*(k)\le\rho_d(k).
\]
The matched native point has root at most \(1+\rho_d(k)\).
Telescope each product. Bound the reflected norm of each
difference by applying the mixed chessboard inequality to the
term and its reflection, as in R552ak (13). In a fixed ordering
this costs at most
\(\sum_i \rho_i\prod_{j<i}(1+\rho_j)=\prod_i(1+\rho_i)-1\),
where the untouched test factors cost at most one. Taking the
outer linear combination gives a native fine combination \(F_A\)
with
\[
           \|B-F_A\|_{\rm ref}\le\Delta(k).                       \tag{6}
\]
The same bound holds after centering both functions. By the
logarithmic cost bound of R552ak, on this fixed list
\(\Delta(k)=O(\exp[-(1/8-\sigma-o(1))\log(1/a_k)])\).

For fixed \(k\), the native combination in (6) lies in a fixed
finite coordinate span with uniformly bounded coefficients. This
uses R552am (2), \(\|z\|_1\le a_k^{-\sigma}\) and the finite
orientation changes. The ordinary size of \(B\) is also uniformly
bounded at that \(k\) by R552ak (3) and its ensuing bound.
Neither statement is uniform in \(k\).

### 3. A squared error threshold

Under (1) every fixed list satisfies
\[
                 L_3(k)\le (1-q)^2\,\Delta(k)^2/4.               \tag{7}
\]
Under the second target every list satisfies
\[
                 L_2(k)\le (1-q)\,\Delta(k)^2 .                  \tag{8}
\]

To prove this, at fixed \(k\) choose near-maximizing tests,
subsequences attaining the inner upper limits at fitting periods
and then a subsequence attaining the outer upper limit. In taking
each limit retain those scalar limits and further extract as
in R552am Section 3. Take all needed shifted probe readings and
the bounded coefficients of \(F_A\) as well. Since the native
basis is fixed, (6) gives a vector \(u\) in the joint Gram space
within \(\Delta(k)\) of the closed native subspace. For \(D_2\)
use the centered vector, orthogonal to the empty word there.
In this construction the native spectral subspace and readings
are unchanged. There is no exchange of a fixed-test limit with
a supremum. Equivalently, apply this argument to any sequence
of discrepancies separated from the claimed upper bounds.

By R552am the joint two-unit shift \(\widetilde X\) is a positive
contraction and the native subspace reduces it. For \(D_3\) the
limiting defect is the quadratic form of
\[
             p_3(x)=(1-x)(x-q).
\]
On the native part this is nonpositive under (1). The remaining
part has norm at most \(\Delta(k)\), and
\(\max_{[0,1]}p_3=(1-q)^2/4\). The mixed term is zero by reduction,
giving (7). For \(D_2\) the native projection of the centered
vector remains centered. Use \(p_2(x)=x-q\) with maximum \(1-q\)
to obtain (8). This explains the square on the approximation
error. Taking absolute values of all mixed terms separately
would lose this improvement. No finite-period spectral cutoff
has been made.

In particular if a returned positive defect is at least \(b\),
the squared norm of the projection of the **native part** of the
joint vector onto the tested interval is at least
\[
              \left(b/\max_{[0,1]}p_j-\Delta(k)^2\right)_+ .     \tag{9}
\]
Here the interval is \((q,1)\) for \(j=3\) and \((q,1]\) in
the centered space for \(j=2\). The bound need not refer to a
preassigned single native word.

### 4. The converse uses all finite layouts

Suppose for each fixed list \(\liminf_{k\to\infty} L_3(k)=0\).
Then (1) holds. Likewise the corresponding condition for \(L_2\)
implies the second target. Thus either condition is necessary
and sufficient, subject to the source and replacement assumptions.
A common subsequence over all lists is unnecessary.

Indeed take a fixed complex sum of native grid words \(f\) with
its sites and degrees specified in one such list. Use the matched
coefficients \(\lambda\) of R552ak at each occurrence, in the
appropriate zero-cell frame. They obey
\(\|\lambda\|_1\le (32/31)W_k\|v\|_1\).
Their copied root is bounded by the fixed native root plus
the vanishing point error. Since \(\log W_k=o(\log(1/a_k))\),
the penalty \(a_k^\sigma\|\lambda\|_1\) tends to zero. Therefore
the norms (2) are bounded by fixed constants \(M_x\ge1\)
independent of all sufficiently large \(k,N,p\) in the fitting
order. Divide by \(M_x\) at each occurrence, multiply the
corresponding outer coefficient by the product of its \(M_x\)'s,
then divide all outer coefficients by one common constant
\(M_f\ge1\) bounding the new absolute sum. These are positive
real scalings, so the conjugating copies preserve them.
The resulting admissible test has pullback \(B\) with
\[
            \| M_f B-f\|_{\rm ref}\le e_f(k)\longrightarrow0
\]
by R552ak (13). The centered version also holds.

Pass to joint Gram limits for these particular tests at fixed
\(k\). Write \(v_f\) for the native vector, centered in the
second case. By contraction and the norm estimate, for either
polynomial,
\[
  \langle v_f,p_j(X)v_f\rangle
       \le M_f^2 L_j(k)+
         \|p_j\|_{\infty,[0,1]} e_f(k)(2\|v_f\|+e_f(k)).
\]
Taking a subsequence in \(k\) with first term tending to zero
proves nonpositivity for each finite combination. The grid span
is dense by R552al. Hence \(p_3(X)\le0\) on the native chamber,
or \(p_2(X)\le0\) on the centered chamber, respectively. These
are the claimed spectral exclusions. The second entails
a unique unselected vacuum by R552al. The first has no such
consequence. Its all-character implication uses the additional
full-support argument of R106.

Two necessary features of this construction are worth isolating.
Dropping the coefficient control in (2) loses the bound in (6).
Using only unit-disk coordinate tests would instead introduce the
possibly divergent \(B_f(k)\) of R552am in the converse. The
combination in (2) controls both issues. The price is an
extensive copied reading, whose relative precision may be hard
to certify.

### 5. Finite evidence and limitations

For a particular fitting \(k\) and admissible tests, a genuine
lower bound on a returned \(D_3\) above (7) would rule out (1).
If the three readings are enclosed by centers \(\widehat C_i\)
with total radii \(r_i\) to **one common returned triple**,
a sufficient discriminator is
\[
  \operatorname{Re}[-q\widehat C_0+(1+q)\widehat C_1-\widehat C_2]
  -q r_0-(1+q) r_1-r_2
           > (1-q)^2\overline\Delta(k)^2/4 .                    \tag{10}
\]
Use a certified upper bound \(\overline\Delta\). The same check
for \(D_2\) uses the centered entries with radii \(r_0,r_1\),
loss \(q r_0+r_1\), and right side \((1-q)\overline\Delta^2\).
For example an enclosure of the mean with center \(\hat a\) and
radius \(u\) adds \((1-q)(2|\hat a|u+u^2)\) to the combined
uncentered error. Do not charge it again in centered radii.

Normalization must also hold along the certified return. One
can divide each proposed fixed template by an upper bound for
(2) or enclose the returned readings of the adaptively normalized
tests themselves. At a finite regulator a certified copied-product
disk of center \(z_0\) and radius \(r\) gives the upper root
\((|z_0|+r)^{1/K}\) before the penalty. This alone supplies
no bound at another regulator. A triple from one torus requires
separate errors for the finite reading, the cutoff return at
fixed period and the outer return, including any changes of
normalization. The existence of a convergent Gram subsequence
does not supply those errors. No finite positive value alone
is a falsification. A negative value for one combination does
not certify an entire list.

### 6. Source checks

The following commands displayed the local proof inputs. The
variables starting with `F` are repository-relative paths to the
corresponding R552 notes. Use R552aj for the seed geometry,
R552ak for the column and word bounds, R552al for issued grids
and R552am for the augmented Gram construction. The signed
polynomial and charge in (10) are the R551 kernel and the
R552ab error convention. This argument adds the transfer error
between the auxiliary and native subspaces.

```sh
git show 1229b1c1c:$FAJ |sed -n '140,172p'
git show 1229b1c1c:$FAK |sed -n '54,66p;92,100p'
git show 1229b1c1c:$FAK |sed -n '310,325p;363,389p'
git show 1229b1c1c:$FAL |sed -n '145,163p'
git show 1229b1c1c:$FAM |sed -n '100,125p;206,234p'
git show 1229b1c1c:$FAM |sed -n '166,212p'
git show 1229b1c1c:$FAB |sed -n '20,39p'
git show master:$N/YM-R551-coarse-three-delay-test.md|sed -n '39,74p'
git show master:$N/YM-R106-undecorated-phase-spectrum.md|sed -n '23,29p'
```

## Not done / not checked

**GAP:** No proof of the signs or estimates of the normalized
readings at physical coupling, and no certified finite-to-return
radii. R552ak and the Gram extension remain subject to review.
The constants in (5) can be impractical. No unconditional gap.

## Resume here

Audit use of the whole copied root in (2), norm control of
moving maximizers in Section 3 and the two orders of limits.
Try replacing the extensive normalization by a local bound
that still controls errors inside products and stays bounded
on approximants of all fixed native words.
