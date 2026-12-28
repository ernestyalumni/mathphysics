# YM-SEED71qr. One common collar and a protected interval in the two reveal orders

## Result

Use the true one-bit cut \(\mathcal C\), the earlier reading \(H_0\) with all tangent levels at multiples of d, and the first invariant transcript Z of SEED71qm. Keep its parameters, in particular
\[
    r=\lfloor\beta^{1/4}/16\rfloor,\qquad
    2\le d\le\beta^\zeta,\quad 0<\zeta<1/33,\qquad
    s\ge\beta,\quad 2\le k\le s/2.
\]
Choose an integer \(L\le k/2\) with \(L/r\to\infty\), and impose \(k\ge 2\lceil15(1+6\beta)\log s\rceil\) for the length and gain rates. Protect the interval \([0,L]\). Let \(\mathcal C_L\) be the sufficient raw cut with only the transverse links strictly inside this interval missing. It includes all original raw readings outside the interval, even if absent from \(H_0\).

Use the deterministic split \(H_0=(H_1,R)\) with \(H_1\) containing the base \(\mathcal C\) and the earlier restoration coordinates at \(x<L+20r\), R all the rest. Positions refer to j levels and the SEED71f §4 list after the pivot removal. With
\[
            m=|R|,\qquad
            b=d\,\beta^{-1/18}\log^{8/9}(2\beta)
\]
there is a second message experiment A of expected transmitted length \(O(m\sqrt b)\) bits, with independent public seeds. Write \(\Pi(G)=E[E(S\mid G)^2]\). Then
\[
 \boxed{\begin{split}
         \Pi(\mathcal C_L,Z,A)&\le U(3L/10)^2,\\
         \Pi(H_0,Z,A)-\Pi(H_1,Z,A)&\le\sqrt b .
 \end{split}}                                                       \tag{1}
\]
The first bound also holds **without A**. It already pays all raw observations outside the protected interval when those are supplied first. In the second line the protected initial readings are already present. This opposite-order comparison uses a common collar, including the possibility of first windows inside it. It imposes no separation on R.

The removed fraction among the prescribed multiples of d, counted by tangent entries, is
\[
                      1-L/k+O((r+d)/k).
\]
It tends to one if \(L=o(k)\). All optional initial restorations above the threshold are removed too. Use for example \(L=\lceil15(1+6\beta)\log s\rceil\) and \(k=\lfloor s/2\rfloor\). Then the first term is \(O(s^{-5})\) on the fixed physical family with logarithmically running coupling. The remaining protected sign gain is explicit in §4.

## Labels

**Conjectured** pending independent review. **Source-claims** for the preceding Wilson estimates. The PI proposed one collar around a union and checked the outside-first sign bound, also for two preexisting separated families. This version integrates every intersecting first output inside the joint kernel at an entropy cost. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED71f-restoration SEED71ql-full-list SEED71qm-blind-windows SEED71qo-signed-blocks SEED71qq-joint-blocks
do
    git show 67e70a42b:"$N/YM-$f.md" | grep -n '^#'
done
~~~

### 1. One raw interior and one transcript likelihood

Begin with all anchors at periodic maximum distance strictly less than \(4r\) from raw inputs to R, including any pivots in its relative products. Add **every** closed radius-\(3r\) first window meeting this set, in its entirety. The first windows are at mutual distance at least \(4r\), so adding them cannot create a new intersection with a different first window. Call the resulting interior I, and W the raw positive links on the outside layer at distance one from I. The layer can include links of a first window not added to I. Such a window is wholly outside I, which suffices for the factorization.

All anchors of I and W have \(L<x<s\) for large indices, since their maximum displacement from the raw input set is at most \(10r+1\). They remain far from the raw target cell in a transverse coordinate, including across the periodic time lift. Thus neither P nor the sign nor the nonlocal chart functions have inputs in I. Every restoration input of R lies in I. At the boundary between removed and retained levels, all the raw factors of a relative normal product have the same level. If such a retained product has an input in I, every other input lies in I or on W because their tails differ by at most one. Keep each such product as a product. Do not add its individual hidden factors to the interior history.

Let D denote the local \(H_1\) readings just described that touch I, including the raw pins there. Split the first discrete outputs at fixed public tape \(\omega\) into \(Z_{\rm in}\) for added windows and \(Z_{\rm out}\) for the rest. The sent variables are the individual site flags, bits and indices, decoded from the flag list. Conditional on W the action factors between I and its exterior. At fixed W all constraints from D are local and the other \(H_1\) constraints are exterior. Every map in \(Z_{\rm in}\) uses only I at fixed tape, by the local kernel and canonicalization of SEED71qm. Thus
\[
\begin{split}
 {\cal L}(R\mid H_1,W,S,\omega,Z_{\rm out})&=P_0={\cal L}(R\mid D,W),\\
 {\cal L}(R\mid H_1,W,S,Z)&=P_*={\cal L}(R\mid D,W,\omega,Z_{\rm in}).
\end{split}                                                       \tag{2}
\]
Use regular conditional laws. On a transcript value of positive conditional mass the latter law weights the original interior integral by the simultaneous likelihood indicator for the actual discrete messages, with its own normalizer. The first flags and earlier thresholds are **not** resampled from marginal probabilities.

### 2. A trial using only D and earlier proposals

First work before conditioning on the inside transcript. Put
\[
 a_0=d\,2^j,\qquad
 j=\max\{i\ge0:d\,2^i\le(\sqrt\beta\log(2\beta))^{1/9}\}.
\]
This is well defined and \(a_0\asymp\beta^{1/18}\log^{1/9}(2\beta)\). First use Haar for the R tangents at multiples of \(a_0\). At spacings \(a=a_0,a_0/2,\ldots,2d\) add those at the new multiples of \(a/2\). Finish with all other R coordinates, using spacing d for the remaining tangents. Fix each internal order deterministically. At every step the required earlier multiples below the threshold belong to \(H_1\). Only nearby levels are needed for an eligible trial.

Use both end margins \(6r\) and the in-facet margins of SEED71qo. For an eligible tangent build its tapered Gaussian transition as in that note, using D and the preceding **proposed** values in the current chain. The whole support fits strictly inside I by construction. At low facets the local normals within both margins are sole erased pivots, with no earlier observation depending on them. The real and proposed histories have the same fixed incidence pattern. All trials use the raw group coordinates of the link or the relative product, with the Gaussian pulled back when applicable. For all other steps use Haar. This constructs a reference Q available to a decoder with \(H_1\), independent of W and the numerical values of the inside transcript. Its definition does not require that a proposed history satisfy any inside bit tests.

In the chain rule for the average \(D_{\rm KL}(P_0\Vert Q)\), evaluate each trial at the **true** predecessors. The conditional score calculation of SEED71qo (10), before dropping the relative entropy of the mixture, applies with W pinned. Every motion fixes W. One may first condition additionally on the full \(H_1\), without adding any inside outputs, and then disintegrate by (2). The argument of SEED71qo uses only that \(a\le r/16\) eventually and the ratio \(a^2/r\) is small by a fixed power for the logarithmic absorption in (7)–(8). Both hold uniformly up to \(a_0\). The regular and pole estimates there are unchanged. This gives \(C a^9/\sqrt\beta\) per eligible step in true mean. For the other steps the private nonpivot link peak of SEED71ql (4) gives \(C\log(2\beta)\), including at relative normals and corners.

To count, \(m\ge c s^2 k/d\) by \(L\le k/2\) and \(k/r\to\infty\). There are at most \(Cs^2 k/a_0\) first steps, \(Cs^2 k/a\) steps at each halving, and at most m additional steps. End and facet margins and nontangents together add at most \(C(s^2r+skr+sk)\) exceptional steps. Hence
\[
 \frac{E D_{\rm KL}(P_0\Vert Q)}{m}
 \le C\left[
  (d/a_0+dr/k+dr/s)\log(2\beta)
       +d a_0^8/\sqrt\beta +d^9/\sqrt\beta\right].                \tag{3}
\]
For the rate in (1) take \(k\ge 2\lceil15(1+6\beta)\log s\rceil\). More generally the same argument replaces b throughout by \(b+d(r/k+r/s)\log(2\beta)\) if necessary.

The entropy chain rule at fixed D,W now gives
\[
 E D_{\rm KL}(P_*\Vert Q)
 =E D_{\rm KL}(P_0\Vert Q)+I(R;Z_{\rm in}\mid D,W,\omega)
 \le E D_{\rm KL}(P_0\Vert Q)+H(Z_{\rm in}\mid\omega).             \tag{4}
\]
The same identity holds at base \((H_1,W,\omega)\), since conditional on D and W the exterior pins do not change the joint law of R and the added-window inputs. Before reading the inside outputs, \(\omega\) is independent of the field. In particular (4) does not differentiate through any output indicator. There are at most \(C s^2 k/r^3\) first sites by the \(10r\) packing on each three-dimensional facet. Their per-site entropy conditional on the public tape is bounded by a constant by SEED71qo (4). The added cost divided by m is \(O(d/r^3)\). Equations (3)–(4) prove \(E D_{\rm KL}(P_*\Vert Q)\le Cmb\).

### 3. One joint simulation and two orders

Use the exact SEED71ql §4 dyadic code for \(P_*\) relative to Q, with the bin and index sent and independent public seeds. The postconditioning on a positive-mass transcript preserves absolute continuity with respect to Q. Use measurable conditional densities and arbitrary defaults on null inputs. Only the local arguments \((D,W,\omega,Z_{\rm in})\) and fresh seeds are needed. In particular no missing or private j product is encoded. The common reference uses just D. It can be sampled without the encoder's remaining local inputs.

At fixed \(H_1,W,S,Z\), each independently generated decoded round has exactly the law of the actual R. Conditioning further on previous rounds preserves this law for R. This follows from (2) because the rounds use those latent inputs and fresh randomness, never the actual value of R apart from the already supplied transcript. With \(A_j\) the first j rounds and the corresponding public randomness, projection as in SEED71qq (6) gives
\[
       \Pi(H_1,Z,A_j)\le\Pi(H_0,Z,A_j)\le\Pi(H_1,Z,A_{j+1}).
\]
Average over a public integer uniform from 0 to \(\lceil b^{-1/2}\rceil-1\) and include that integer in A. This proves the second line of (1). The code costs \(O(mb+\log(2+mb))\) expected bits per round. Since \(mb\gtrsim s^2 k\beta^{-1/18}\), the announced expected length follows.

To prove the first line, restore **all** raw transverse entries at \(x\ge L\) to the cut, including their pivots. Reestablish the private-edge test on the interval \([0,L]\). First remove all its \(54s^2\) longitudinal rail segments. The site center gauge equal to minus one from \(x=1\) through \(4s\) and plus one elsewhere preserves the remaining raw readings and B, and flips S. Its return seam misses the observed j arc. It also fixes every raw input of the joint code in I and W **pointwise**, since these have both endpoints strictly on the same side. Independent internal rotations of the deleted segments miss those inputs as well. Thus the code needs no canonical frame across this interval. Z itself is invariant by SEED71qm, and all these facts hold with fixed public randomness. Only the first windows can use any private rail edges. On a given segment they meet at most
\[
             (6r+1)\left(1+\left\lfloor
                                    (L+6r-1)/(10r)\right\rfloor\right)
\]
steps by longitudinal spacing. At least \(3L/10\) remain for large indices. Formula (2) of SEED71qm proves the first line of (1). In particular **without any added code**, projection already gives
\[
       \Pi(\mathcal C_L,Z)-\Pi(\mathcal C,Z)\le U(3L/10)^2 .       \tag{5}
\]
This is a signed estimate on the joint gain of the real outside links.

### 4. The remaining protected levels

Split the initial restorations of \(H_1\) between \(H_{\rm buf}\) at \(L\le x<L+20r\) and \(H_{\rm prot}\) at \(0<x<L\). Set \(G=(\mathcal C,H_{\rm buf},Z,A)\) and
\[
                \Delta_{\rm prot}=
              E\big(E[S\mid G,H_{\rm prot}]-E[S\mid G]\big)^2.
\]
By the SEED71qm comparison for Z, (1), and the inclusion of the buffer in \(\mathcal C_L\),
\[
    E m_f^2\le U(3L/10)^2+\Delta_{\rm prot}
                          +\sqrt b+{\cal R}_{\rm after}.           \tag{6}
\]
Here the last term is the original gain after the first tested raw list with \(H_0\). Alternatively take the entire raw protected transverse list \(R_L\) with every outside reading already present. By terminal sufficiency and projection,
\[
 E m_f^2\le U(3L/10)^2+
   E\big(E[S\mid\mathcal C_L,Z,R_L]-E[S\mid\mathcal C_L,Z]\big)^2 . \tag{7}
\]
One may add A to both conditional histories in (7) by applying the same argument afresh. There is no monotonicity claim for the individual gain.

## Not done / not checked

**GAP:** The common-collar bound changes which levels must be estimated. It does not prove the necessary suppression on the protected interval. Even at \(L/k=o(1)\) the remaining transverse count can be of order \(s^2\beta\log s\). In particular the proof cannot be reapplied to encode an omitted longitudinal bridge joining the two sides by using only adjoint frames. Its relative center sign changes under the disconnecting flip. At fixed physical side on a logarithmically running family, \(s=\lceil L_{\rm phys}/a_{\rm lat}\rceil\), the stated interval choices fit before the remaining ordered limits. No continuum gap follows.

## Resume here

Estimate the actual protected increment in (7), keeping the distinction between a small posterior before restoration and a small **gain** on restoration.
