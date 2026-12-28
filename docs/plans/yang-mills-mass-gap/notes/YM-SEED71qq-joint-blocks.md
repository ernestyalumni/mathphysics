# YM-SEED71qq. Reattaching a positive fraction of the initial tangents after local messages

## Result

Use the true one-bit Wilson experiment and the first separated transcript Z of SEED71qm. Keep the same parameters, including
\[
    2\le d\le\beta^\zeta,\quad 0<\zeta<1/33,\quad
    r=\lfloor\beta^{1/4}/16\rfloor,\qquad r'=\lfloor r/16\rfloor,
    \qquad \epsilon=d^9/\sqrt\beta .
\]
Take \(s\ge\beta,\ 2\le k\le s/2,\ k/r\to\infty\). For all sufficiently large indices one can remove a deterministic sublist R from the initially supplied tangents at multiples of d, writing \(H_0=(H_1,R)\), with
\[
                  m=|R|\ge c s^2 k/d .                           \tag{1}
\]
This is a positive fraction by number of these supplied tangents, even at maximal packing of the original separated sites.

Write \(H=(H_1,Z)\) and \(\Pi(G)=E[E(S\mid G)^2]\). There is a second local message experiment \(A_T\) with independent public randomness and expected transmitted length at most \(C m\sqrt\epsilon\) bits such that
\[
  \boxed{\begin{split}
   0&\le\Pi(H,R,A_T)-\Pi(H,A_T)\le\sqrt\epsilon,\\
            \Pi(\mathcal C,Z,A_T)&\le U(k/10)^2 .
  \end{split}}                                                    \tag{2}
\]
S is the actual sign and U the SEED71qm bound. For \(d=\lfloor\beta^{1/40}\rfloor\), \(\sqrt\epsilon\le\beta^{-11/80}\). The first line bounds the **sum** of the signed gains of all m actual readings after disclosing the additional experiment. The second line concerns the blind cut before reattaching \(H_1\). Section 4 keeps that intervening price explicit.

## Labels

**Conjectured** pending independent review. **Source-claims** for the local estimates and exact code below. The PI independently suggested the joint code and checked the balance. An author-side reader checked support and conditioning. This version uses integer time with no flag threshold for the second family. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED71qh-early-levels SEED71qh2-retained-normals SEED71ql-full-list SEED71qm-blind-windows SEED71qo-signed-blocks SEED71qp-second-windows
do
    git show df9925b6e:"$N/YM-$f.md" | grep -n '^#'
done
~~~

### 1. Packing joint blocks

Use the high time facet and the rectangle \(k/4\le x_j\le3k/4\) with both in-facet transverse coordinates between \(s/4\) and \(3s/4\). Choose integer second centers at mutual maximum distance at least \(32r'\) and at distance **greater** than \(3r+4r'\) from every first center. As in SEED71qp §4, only first centers on this facet can interfere. Those within the exclusion distance of the rectangle have disjoint open cubes of radius \(5r\) in the facet fitting within an enlargement of the rectangle by \(9r\) on each side. Thus with V the rectangle volume at most
\[
          (1+o(1))V(6r+8r'+1)^3/(10r)^3 < V/2
\]
positions are excluded. Greedy selection consumes at most \(C(r')^3\) sites per choice, leaving at least \(c s^2 k/(r')^3\) second centers.

In the core at i take both tangent orientations at all odd multiples of d among the tails within maximum distance \(\lfloor r'/8\rfloor\) on this facet. These \(R^{(i)}\) have size \(m_i\asymp(r')^3/d\) since \(d=o(r')\). Their union R satisfies (1). All multiples of \(2d\) remain in \(H_1\). The center margins exceed \(7r'\) eventually, so all removed rows satisfy both \(6r'\) margins. The closed four-dimensional windows of anchor radius \(4r'\) are disjoint and miss the entirety of every radius-\(3r\) first window. In particular the flag inputs, local envelopes and all other raw inputs of Z are outside these second windows. Z retains its original definition.

### 2. A common reference in each window

Write \(W_i\) for the raw radius-\(4r'\) separator, \(L_i\) for the raw \(H_1\) readings in the strict interior and W for all these separators. Only tangent and rail readings are present locally. The chart, P and corner products miss the interiors. No Wilson factor crosses a pinned separator. Thus
\[
                  {\cal L}(R\mid H,W,S)=\bigotimes_i P_i,\qquad
                  P_i={\cal L}(R^{(i)}\mid L_i,W_i).              \tag{3}
\]
Indeed after fixing the raw pins the remaining observations, including Z and S, only involve the exteriors of the open interiors. The local kernels can be defined by integrating the positive action factors meeting each interior. The separator distribution remains the true joint law.

At each removed link use its own canonical group coordinates from SEED71qm §2 with the preceding multiple of \(2d\) as the root level. The two oriented squares and all framing paths are in \(L_i\). These changes are invertible at \(H_1\) up to null degeneracy events. Represent \(P_i\) in these canonical coordinates.

Use a fixed order within each core. Define \(Q_i\) by composing the tapered Gaussian trials of SEED71qo §3 pulled back through the stereographic charts, with cutoff \(r'\) and spacing \(2d\). At each step use only \(L_i\) and the earlier **proposed** core entries inverted through their own known frames. The local active set is fixed by the pattern and prefix. Holes outside the core remain free unless actually supplied. All shifts, detours and moving supports are within \(3r'\) of the current tail, hence strictly inside the block separator. Neither W nor the target sign is an input to \(Q_i\).

These are invariant laws in the canonical coordinates. The assertion for \(P_i\) follows by Haar substitution on the interior. At fixed proposed canonical entries and gauged pins, their inverse images transform as raw links. All supplied or detour transports in each shift conjugate at the current root, and the oriented axes at that root rotate by its adjoint action. Thus the shift in canonical coordinates is unchanged. The cochains are deterministic. This proves invariance of every trial transition also at proposed values. Use the positive interior densities and explicit Gaussian transition formulas in those coordinates, with invariant defaults at singular frames and null chart poles. This supplies invariant versions of the densities outside null sets, with both laws equivalent to product Haar.

The block relative entropy satisfies
\[
                   K_i:=E D(P_i\Vert Q_i)\le C m_i\epsilon .      \tag{4}
\]
For each transition in the KL chain rule, freeze \(L_i,W_i\) and the earlier **true** core entries before integration by parts. The proof of SEED71qp (3) before passing to Hellinger distance yields the averaged KL bound \(C(2d)^9/\sqrt\beta\) for that transition. Indeed the generator fixes all these readings and the conditional score is the projection of the same tapered residual. The regular and pole estimates are taken in the original law. SEED71qo (8) includes leakage onto every other unsupplied tangent, with no separation requirement between holes. Summing proves (4). It leaves the supplied \(2d\) levels in \(H_1\).

### 3. Integer time with exact block samples

For each block use the SEED71ql §4 code for one fresh \(P_i\) sample relative to \(Q_i\). Partition by \(b=\max(0,\lceil\log_2(dP_i/dQ_i)\rceil)\), draw the bin according to its \(P_i\) masses, then take the first independent \(Q_i\) proposal in that bin accepted with probability \((dP_i/dQ_i)/2^b\). Send the bin and the index in the prefix code there. The proposals can be generated by common measurable samplers driven by fresh public seeds from the canonical laws. Thus at fixed tape the entire message is invariant under site rotations of its window. Only the transmitted integers and independent seeds are disclosed, including when \(H_1\) is withheld. The decoder at \(H_1\) can recover the selected proposal using its own \(Q_i\) and invert the charts.

One round uses one such code per block, independently conditional on \(H,W,S\). The per-block expected length is at most \(K_i/\log2+C\log(2+K_i)\) by SEED71ql (2). From (4), \(\log(2+x)\le C(1+x)\), and \(m_i\epsilon\gtrsim\beta^{1/4}d^8\), the total expected length per round is at most
\[
                               C m\epsilon .                      \tag{5}
\]
This is an expectation under the true latent inputs. The messages do not use the actual R values.

Let \(A_j\) include the first j rounds with their public seeds. Conditional on \(H,W,S\), the actual R has law (3) even after the earlier messages. The next round gives a new decoded sample with that same law, independently of the past at those latent values. Therefore
\[
               \Pi(H,A_j)\le\Pi(H,R,A_j)\le\Pi(H,A_{j+1}).         \tag{6}
\]
For the second inequality, substitute the decoded sample for R in the joint law with \(S,H,A_j\), then enlarge the reading to the next full message. Use the fresh seeds in this comparison before disclosing them. Unused tape may then be adjoined by independence.

Choose \(J=\lceil\epsilon^{-1/2}\rceil\) and an independent public integer T uniform from 0 to \(J-1\). Include T in \(A_T\). Summing (6) gives
\[
         \Pi(H,R,A_T)-\Pi(H,A_T)
           \le J^{-1}\big(\Pi(H,A_J)-\Pi(H,A_0)\big)\le 1/J .       \tag{7}
\]
The expected length follows from (5). The error has no linear dependence on the number of blocks or readings.

### 4. What remains after the second experiment

Before supplying \(H_1\), the joint transcript \(Z,A_T\) is a function of the gauge orbits within both families of windows and independent seeds. Along each rail the first centers whose windows touch it have longitudinal spacing at least \(10r\), the second ones at least \(32r'\). The unavailable fraction of steps is at most
\[
          (6r+1)/(10r)+(8r'+1)/(32r')+O(r'/k)<9/10
\]
eventually. The number of rounds does not increase that support. Apply SEED71qm (2) to get the second line of (2).

Optionally cap the transmission by sending an overflow flag if its length would exceed \(\lceil m\epsilon^{1/4}\rceil\) bits. Otherwise send the exact messages and a success flag. The overflow probability is at most \(C\epsilon^{1/4}\) by Markov. Keep T and the public tape. The squared posterior loss on this coarsening with or without R is at most the overflow probability by conditional variance on the disclosed overflow event. Thus
\[
    \Pi(H,R,A_T^{\rm cap})-\Pi(H,A_T^{\rm cap})
                            \le\sqrt\epsilon+C\epsilon^{1/4}.       \tag{8}
\]
The blind bound persists by projection. This caps the communication and does not bound the work of constructing the kernels or generating proposals.

For the uncapped version put
\[
       \Delta_1=E\big(E[S\mid H_1,Z,A_T]-E[S\mid\mathcal C,Z,A_T]\big)^2 .
\]
Use SEED71qm (5), then \(\Pi(H_0,Z)=\Pi(H,R)\le\Pi(H,R,A_T)\) and (7). This gives
\[
                E m_f^2\le U(k/10)^2+\Delta_1+\sqrt\epsilon+
                                      {\cal R}_{\rm after}.       \tag{9}
\]
Here \(m_f=E[S\mid B,D]\) and the final term is still the true gain after the original tested raw list at \(H_0\). No subsequent update uses the extra messages as replacement pins.

## Not done / not checked

**GAP:** No small estimate for \(\Delta_1\) or the remaining true gain is established. In particular \(H_1\) includes all the \(2d\) levels and all unused readings of \(H_0\). The first bound in (2) concerns the gain after additional messages. Their introduction can increase the retained price. At fixed physical side with \(s=\lceil L_{\rm phys}/a_{\rm lat}\rceil\) and logarithmically running coupling the choice \(k=\lceil50(1+6\beta)\log s\rceil\) fits eventually, with \(U(k/10)^2=O(s^{-6})\). All comparisons precede any further ordered returns. There is no continuum conclusion.

## Resume here

Seek to reduce the remaining initial readings without using up the private steps on all rails. Any iteration must keep the full raw supports of earlier code maps fixed.
