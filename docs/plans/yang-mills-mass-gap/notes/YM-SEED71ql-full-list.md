# YM-SEED71ql. Joint comparison on the entire restoration list

## Result

Work on the ordinary Wilson torus and one-bit mask of SEED71f. Write \(\mathcal C=(B,D_{\partial,k})\) for its sufficient cut reading, S for its sign and V for the entire vector of
\[
                   N=(108s^2+27s-1)(k-1)
\]
restoration coordinates from §4 there. Let \(\beta\) be sufficiently large, \(s\ge\beta,\ 2\le k\le s/2\), and \(r=\lfloor\beta^{1/4}/16\rfloor\). There is one raw separator \(W_*\) and a sequential reference \(Q_{\mathcal C}\) for V, with
\[
\begin{split}
      &S\ \perp\ V\mid\mathcal C,W_*,\\
 {\sf K}&=E D_{\rm KL}(P_{V\mid\mathcal C,W_*}\Vert Q_{\mathcal C})\\
        &=I(V;W_*\mid\mathcal C)+E D_{\rm KL}(P_{V\mid\mathcal C}\Vert Q_{\mathcal C})\\
        &\le CN\left[(r/k+r/s)\log(2\beta)+
                          \beta^{-1/30}\log^{14/15}(2\beta)\right].
                                                                  \tag{1}
\end{split}
\]
Every expectation uses the true cut and collar law. This includes the first supplied levels, both ends, and the nonsmooth parts of the shell. The reference uses earlier V entries, never the unknown separator.

Using independent public randomness one can therefore generate the **joint** reading from the cut and a message from the separator, exactly in law, with expected message length at most
\[
             {\sf K}/\log 2+C\log(2+{\sf K})\quad\text{bits}.       \tag{2}
\]
On the stated physical scaling the expected length is \(o(N)\). One can use a deterministic \(o(N)\) cap with an \(o(1)\) additive error in a sign upper test. The retained message and public randomness can still carry the sign. This is an information comparison, with no efficiency claim for evaluating continuous kernels.

## Labels

**Conjectured** pending independent review. **Source-claims** for the mask geometry, signed cut bound and Wilson score comparison below. The PI suggested the dyadic rejection code and checked the balance of level costs. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED71c-sign SEED71d-blanket SEED71f-restoration SEED71qh-early-levels SEED71qh2-retained-normals
do
    git show 3e9c85e1d:"$N/YM-$f.md" | grep -n '^#'
done
~~~

### 1. A common raw separator

Use the original raw field. Let \(\mathcal R\) be the anchors of **all** removed shell links \(D_\partial\setminus D_{\partial,k}\), including the pivots. Use the periodic maximum metric on anchors. Take every positive link at distance exactly \(4r\) from \(\mathcal R\) as \(W_*\), and those at distance strictly less than \(4r\) as the interior. Each plaquette's anchors have pairwise distance at most one. Conditional on \(W_*\), the Wilson density factors into an interior and an exterior density against product Haar. Individual local collars can overlap arbitrarily.

Here are the checks needed after conditioning further. Every removed coordinate uses j level \(1,\ldots,k-1\) and a transverse coordinate on a first outside plane \(-s-1\) or \(2s\), including the mixed corners of SEED71d §2. Hence the raw target cell Q with coordinates \(0,\ldots,s-1\) lies outside, also on the period-\(4s\) time circle. The pins P and \(D_{\partial,k}\) are raw readings and split across the three sets of links. First condition on all of them. The boundary chart and projective connector in B then use only exterior Q data and the fixed pins. The same holds for S. The vector V depends on the interior alone. Each relative normal is the raw nonpivot edge times the inverse of its pivot. Thus the factorization survives conditioning on \(\mathcal C\), proving the first line of (1). This argument is for S. An additional decoder reading other interior links would need its own split.

Write \(m_c=E[S\mid\mathcal C]\) and \(m_f=E[S\mid B,D]\) with D the full shell. SEED71d (1) and SEED71f §4 give
\[
          E[S\mid\mathcal C,V]=m_f,\qquad
          \tfrac12 E m_f^2\le I(S;D\mid B)\le(\log2)E m_f^2 .      \tag{3}
\]
The independent pivot frames are discarded only in the terminal reading. The comparison in (1) can use raw pins on the separator.

### 2. Price at a prefix

At step i set \(h=(\mathcal C,V_{<i})\) and \(P_i=P_{V_i\mid h,W_*}\). There is a private positive link for every coordinate. This is the raw link for a tangent or corner and the nonpivot link for a relative normal. Neither \(h\) nor \(W_*\) reads that link. Given all other links its density is a linear tilt of Haar with field of length at most \(6\beta\). The maximum is at most \(C\beta^{3/2}\) by integrating over a ball of chord radius \(\beta^{-1/2}\) about the maximum. Right translation by a fixed inverse pivot preserves this bound. Mixing yields, almost surely,
\[
                    D_{\rm KL}(P_i\Vert{\rm Haar})\le C\log(2\beta).
                                                                  \tag{4}
\]

For a tangent take an integer \(2\le d\le r/16\) such that all tangents on all multiples of d among the erased levels have been supplied. Use a row still unsupplied, with
\[
     6r\le x_j\le k-6r,\qquad
     -s+6r\le x_a,x_b\le 2s-1-6r
\]
for the two coordinates within the transverse facet. In particular the additional end margin of SEED71qh2 is imposed. The low incoming normals in the moving patch are unobserved sole pivots. The chart, all detours and the combined variation of SEED71qh §§1–4 are local to distance less than \(3r\) from this row. Each moved raw link misses \(W_*\) because the current anchor belongs to \(\mathcal R\). The moves fix h, including every previous quotient product, and the active plane frames use only supplied tangents and rails.

Take \(Q_i(h)\) to be the pullback of \(N(\sqrt v\,b_h,v I_3)\) through the pinned stereographic chart X there, with \(b_h\) the shift called B in SEED71qh (10). This shift uses no \(W_*\). In (11) there one may condition on \(h,W_*\) instead of \(h,S\). Indeed every bounded test of these extra raw pins is constant along the variations, so the same Haar integration by parts applies. The resulting relative score, multiplied by \(\sqrt v\), is the conditional expectation of the same residual R given \(X,h,W_*\). Its ordinary second moment is bounded by (12) there. The pole is null and the original ordinary estimate includes its neighborhood. Gaussian logarithmic Sobolev and conditional Jensen give
\[
               E D_{\rm KL}(P_i\Vert Q_i(h))
                   \le\tfrac12 E|R|^2\le C d^{15}/\sqrt\beta .    \tag{5}
\]
This uses deterministic geometry and order. No uniform estimate over supplied values is invoked.

### 3. All rows and the level schedule

Let \(D_0\) be the largest dyadic integer at most \((\sqrt\beta\log(2\beta))^{1/15}\). For large \(\beta\), \(2\le D_0\le r/16\). Supply all tangents at the multiples of \(D_0\) first. At spacings \(d=D_0,D_0/2,\ldots,2\) in order, supply the new tangents at multiples of \(d/2\). Use any fixed order within a stage. Finish with all the relative normals and mixed corners. The reference uses (5) at eligible steps and Haar everywhere else.

* The first readings cost at most \(108s^2\lfloor(k-1)/D_0\rfloor\) Haar rows.
* Of all tangents, at most \(Crs^2\) are lost to the two end margins and at most \(Crs(k-1)\) to the in-facet margins. These estimates also cover an empty eligible region.
* The \(9s-1\) relative normals and \(18s\) corners per level use (4).
* The new eligible steps at spacing d number at most \(108s^2\lfloor2(k-1)/d\rfloor\). The earlier portion of the deterministic order can be treated as the supplied multiples followed by the remaining observed links in SEED71qh. Their actual values stay in h.

Composition of the \(Q_i\) gives a positive reference up to Haar-null sets. The conditional KL chain rule sums (4)–(5) at the actual histories. After division by N the cost is at most
\[
       C\left[(D_0^{-1}+r/k+r/s)\log(2\beta)
                         +\sum_{d} d^{14}/\sqrt\beta\right].
\]
The dyadic sum is at most \(C D_0^{14}/\sqrt\beta\). This proves the bound in (1). Its exact decomposition follows by inserting the marginal conditional density given \(\mathcal C\).

### 4. Public randomness and an exact message

Use natural units for KL and base two for bit lengths. Fix \((\mathcal C,W_*)\), put \(P'=P_{V\mid\mathcal C,W_*}\), \(Q'=Q_{\mathcal C}\) and \(L=dP'/dQ'\). Partition by \(j=\max(0,\lceil\log_2 L\rceil)\), with \(L=0\) in bin zero. Write \(a_j\) for the \(P'\)-mass of the bin. Conditional kernels and densities can be taken measurably on these finite products of standard Borel spaces.

Use a fresh public uniform to choose j with masses \(a_j\). Use further independent public seeds for a list of \(Q'\) proposals and independent uniform marks. Accept the first proposal in bin j whose mark is at most \(L/2^j\). The decoder given \(\mathcal C\), the public seeds and the acceptance index can reproduce the proposal without knowing \(W_*\). Conditional on j with \(a_j>0\), the acceptance index J is geometric with parameter \(2^{-j}a_j\), and the accepted value has law \(P'\) restricted to the bin and normalized. Mixing gives the exact law \(P'\). The seeds are independent of the original field. By §1 the simulated \((\mathcal C,S,\widetilde V)\) therefore has exactly the true \((\mathcal C,S,V)\) law.

For an explicit length bound send \(j+1\), then \(q+1\) with \(q=\lfloor(J-1)/2^j\rfloor\), each in the prefix code for positive integers using its binary length minus one in unary followed by its lower binary digits. Send the remaining j bits of \(J-1\). Since \(E[q\mid j,\mathcal C,W_*]\le1/a_j\), the mean cost is at most
\[
        E j+C\big[1+\log_2(1+E j)+E H_2((a_j))\big],
\]
where \(H_2\) is discrete entropy in bits. Comparison to masses proportional to \((j+1)^{-2}\) gives \(E H_2((a_j))\le C+2\log_2(1+E j)\). Finally
\[
              E j\le 1+({\sf K}+1/e)/\log 2
\]
because the negative part of \(L\log L\) integrates against \(Q'\) to at most \(1/e\). This proves (2).

### 5. Capping the public experiment and the signed price

For integers \(b\ge m,\ m\log2>1\), declare overflow if \(j>m\) or \(J>2^b\). This uses at most \(2^b\) proposal tests. Send one flag and on success the bin and index minus one, for at most
\[
                    1+\lceil\log_2(m+1)\rceil+b
\]
bits. The overflow probability satisfies
\[
       P({\rm overflow})\le
           {\sf K}/(m\log2-1)+2^{m+1-b}/e .                     \tag{6}
\]
For the first term use \(L\log L-L+1\ge L(m\log2-1)\) on \(L>2^m\). For the rest sum \(a_j\exp(-2^{b-j}a_j)\le 2^{j-b}/e\) over \(0\le j\le m\).

Let Z denote the capped message **together with** the seeds. For a message experiment define
\[
    {\cal G}(Z)=E\big[(E[S\mid\mathcal C,Z]-m_c)^2\big].
\]
For the uncapped experiment the decoder makes \(\widetilde V\) measurable. Projection can thus only increase the posterior square compared with (3). On coarsening to Z the loss is zero on success and bounded in expectation by the overflow probability on failure, since the flag is known and S has conditional variance at most one. Consequently
\[
             E m_f^2 \le E m_c^2+{\cal G}(Z)
                        +{\sf K}/(m\log2-1)+2^{m+1-b}/e .         \tag{7}
\]
In particular there is no factor N on the overflow cost. The common randomness must remain observable in the retained signed gain.

At \(k=\lceil5(1+6\beta)\log s\rceil\le s/2\) the initial square is \(O(s^{-4})\) by SEED71f (1). With \(s\ge\beta\), set \(a_\beta=\beta^{-1/30}\log^{14/15}(2\beta)\). Then \({\sf K}\le CN a_\beta\). Taking \(m=\lceil N\sqrt{a_\beta}\rceil\) and \(b=m+\lceil\log_2(1/a_\beta)\rceil\) gives a deterministic \(o(N)\) length and error \(O(\sqrt{a_\beta})\) in (7). These gates hold when \(s=\lceil L_{\rm phys}/a_{\rm lat}\rceil\) for fixed positive physical length and \(\beta\) asymptotic to a fixed positive multiple of \(\log(1/a_{\rm lat})\). All estimates precede any further outer returns.

## Not done / not checked

**GAP:** A short transcript relative to N can reveal a full binary sign. Neither (1) nor (2) proves that the remaining \({\cal G}(Z)\) in (7) is small. The message can itself leak information beyond the simulated reading. There is no bound here on the cost of constructing exact likelihoods, and no mass-gap conclusion.

## Resume here

Test signed cancellation on the actual joint output, or on a particular smaller experiment with a proved upper comparison. The fact that the first supplied levels cost a vanishing fraction of N does not exclude a sign contribution from them.
