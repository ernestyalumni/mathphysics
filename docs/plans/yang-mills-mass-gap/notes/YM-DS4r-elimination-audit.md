# YM-DS4r — Independent paper audit and an even-torus bound through 161/500

## Result

**REVIEW accept, conditional** for the analytic elimination and response argument of DS4 and DS4b at `365c97ce9`. A separate hand bound gives a weighted column maximum below \(0.9981\) for the ordinary unweighted specification through conventional Wilson coupling \(\beta=0.322\), on even fitting four-tori, with arbitrary additional frozen links. This uses the same universal pattern, without a search, a radial grid, or a numerical run.

For the weighted W4F proposal at \(0.37\), the pattern is independent and a hand upper bound on its reported worst column is strictly below one. **Inconclusive** on the full weighted fraction pending independent recomputation of all rows. I found an equality in the underlying source that is only an upper bound. This does not invalidate the coefficient proof.

## Labels

**Reproduced** by paper derivation for the elimination, interpolation and hereditary comparison. **Source-claims** for the sharp-quarter and sphere Poincaré inputs, and for the exact reported numerical fractions. **Conjectured** pending independent review for the new \(161/500\) endpoint and hand controls. This is an independent same-family paper check. No extension to a running coupling is implied.

## Evidence

Sources checked from the plan directory and the TeX source of Hexagon, arXiv:2610.00341v7, with X denoting its `hexagontex/main.tex`.

```sh
cat notes/YM-DS4-independent-elimination.md notes/YM-DS4b-tangential-mediated-response.md
sed -n '1,46p' notes/YM-DS4c-downstream-comparison-split.md
head -50 notes/YM-DS2e-*.md
head -35 notes/YM-DS2f-tangential-response.md
sed -n '2650,2736p;2790,2869p;50342,50403p;50467,50494p' "$X"
sed -n '1,150p;194,211p;231,308p' ledger/evidence/YM-DS4/search.py
head -145 ledger/evidence/YM-DS4/refined_search.py
sed -n '39,41p' ledger/evidence/YM-DS4/output-refined.txt
```

### 1. Conditional response and arbitrary pins

Use the unit quaternion metric inherited from Euclidean four-space. The sharp-quarter result in the source at 50473 uses this chordal metric. Only the variance estimate at 50353 needs a spherical gradient. The coupling here is the coefficient of each unit quaternion dot product, absorbing the source's factor four.

In a fitting torus with all lengths at least four, distinct adjacent link variables share exactly one elementary square. Once survivors and pins are given, no factor contains two members of the elimination set \(J\). The integral therefore factors exactly. For the response site \(h\), a shared square contributes \(g(c+\beta O x)\). With the other coordinates fixed, \(O\) is orthogonal and radiality permits replacing \(c\) by \(O^{-1}c\). A perturbation in the same square changes only the frame, by operator norm at most the quaternion chord \(\delta\). Indeed multiplication by the difference of the two quaternions has operator norm exactly their distance, and inversion on this sphere is linear conjugation. A perturbation in another square of the eliminated link changes one summand by at most \(\beta\delta\). It cannot change both in the same eliminated factor.

Write \(g(c)=\phi(|c|^2)\), \(q=4\phi''\), and use DS2e's zero-product expansion. The coefficients of the log through degree three are \(1/8,-1/384,1/9216\). With all zeros negative this yields \(|q|\le1/48\) and \(0\le q'\le1/384\). Taylor expansion about \(|c|^2\) in that scalar variable leaves the constant \(\beta^2\phi'(|c|^2)\) and a term between \(-121\beta^4/384\) and zero. At most six such oscillations add, also under the interpolations. Relative to the resulting linear von Mises–Fisher field, the density ratio is bounded by \(E_*=\exp(6\cdot121\beta^4/384)\). The sharper site-wise factor may replace six by the original \(r_h\). The tilt estimate and chordal quarter give \(s_*=1/4+(E_*-1)E_*/\sqrt{12}\). A spherical-gradient error \(L\) costs \(E_*L/3\) by the two Poincaré variances. These constants do not require independence of remainders.

For changes in the same square, the equal-radius gradient comparison in DS2f follows by dropping scalar Hessian terms after projecting perpendicular to the unit test point \(u\). In particular
\(\|c'c'^t-cc^t\|\le |c|\cdot |c'-c|\) for equal radii, and the change of the squared argument at shift \(t\beta u\) is at most \(2t\beta |c'-c|\). Integrating the projected bound gives \(L_t\) of DS4. For a distinct square one instead differentiates the full term along the straight path in \(c\). The map in the coefficient of \(q\) has row form \([P_u x,(x\cdot u)I]\) with norm \(\le |x|\). The \(q'\) term costs at most \(|x|^3/384\) since \(2|x\cdot u||P_u x|\le|x|^2\). Integration at \(|x|\le\rho+t\beta\) gives exactly \(L_{\rm diff}\) in DS4b. The radius-dependent Hessian estimate must be combined with this error at the **same** point of interpolation. DS4b does this. The 64-bin enclosure is outward because its first term decreases and the polynomial increases. The integer square-root floor, upper increment, and \(e^x\le1+x+x^2\) for \(0\le x\le1\) in the source are valid.

For a fixed active subset, restore frozen target rows **after** replacing direct terms. Every row contribution is then nonnegative. Different eliminated sites cannot both replace the same direct term, while several mediated terms can and must be added. Maximization over subsets is now precisely the positive-part sum. This maximizes the upper certificate. The actual influences can be smaller. Holding all constants at the endpoint is valid by monotonicity of each unrearranged subset bound.

The weighted minimal coupling argument uses a one-coordinate replacement conditional on both exterior configurations. Each replaced pair still has the correct two marginals. Summing and using range two costs \(\exp(2\ell)\) for each response, so \(\alpha\exp(2\ell)<1\) suffices. Frozen sources in \(J\) inject directly through at most 18 partners and none share a square with an active eliminated site. Conditional recovery costs \(\beta/4\) for each surviving changed partner, at most six eliminated neighbors of each source and distance one. This reproduces DS4c (1). Its small injection constant presumes changes in the originally free set, as DS4c explicitly states. If one also varies a prescribed fixed edge, a coarser finite weighted injection \(w_{\max}[18T+6(2C+15D)]\) suffices by direct counting, where \(T,C,D\) are uniform bounds on the three response coefficients.

### 2. One source precision issue

Hexagon's lemma `lem:vmfconst` at lines 2792–2814 states an equality for the third derivative norm. Its proof yields
\[
 \|D^3g\|=\max_{|t|\le1}|Pt+\Gamma t^3|
 \ \le\ \max(|P+\Gamma|,2|P|/3).
\]
The second comparison can be strict. For the von Mises–Fisher coordinate \(x_1\) at field radius \(r\), the variable \(Y=r(1-x_1)\) has density proportional to \(e^{-y}\sqrt{y(2-y/r)}\) on \((0,2r)\). Its first three moments stay bounded as \(r\to\infty\) by dominated convergence. Thus \(A=1-O(1/r)\), \(A'={\rm Var}(x_1)=O(r^{-2})\), \(A''=\mathbb E[(x_1-A)^3]=O(r^{-3})\). Consequently \(P=3(rA'-A)/r^2\sim-3/r^2\) and \(P+\Gamma=A''\). Dividing by \(|P|\), the actual norm tends to \(\max_{|t|\le1}|t-t^3|=2/(3\sqrt3)\), but the displayed source maximum tends to \(2/3\).

Only the upper bound is needed. Since \(P\) and \(\Gamma\) have opposite signs, DS2e gives \(|P+\Gamma|\le\max(r/16,r^3/192)\). This validates the DS4 extension through \(r^2\le12\). The hand certificates below bypass the third derivative norm.

### 3. Independent universal certificate

On the parity four-cube encode the bits by masks \(8,4,2,1\) for directions \(0,1,2,3\). In those four directions the perfect pattern of `refined_search.py:7–11` specifies edges with bit-zero endpoints respectively
\[
 (3,4),\quad(1,10),\quad(0,13),\quad(6,8).
\]
Each pair here lists **two starting vertices**, with the corresponding bit flipped for each other endpoint. Both endpoints of each such undirected parity edge mark outgoing links of its direction. The eight edges are disjoint and cover all 16 vertices. The two parallel edges in each direction differ in every remaining bit. Thus no face contains two selected edges. The eight edges have 24 face incidences and the cube has 24 faces, so every elementary square on any even fitting torus contains exactly one selected link.

Take unit weights. Each survivor has twelve direct and six eliminated neighbors. Each eliminated neighbor replaces two direct terms and adds fifteen other terms. Consequently
\[
 \alpha\le\max(12T,\ 12C+90D).
\]
This remains true when the actual coefficients are bounded above separately by \(T,C,D\), by working with the all-active or all-inactive costs for each source square before subtraction.

Here is a rational hand estimate without any grid. Write \(b=161/500\), \(0\le\rho\le5b=1.61\). Then
\[
 6\omega_{\rm rad}<.02034,\quad E_*<1.0208,\quad s_*<.2562,\quad
 A<.366,\quad L_t<.0384.
\]
Use \(A\le 5b/(1+\sqrt{9+25b^2})\), \(1/\sqrt{12}<.289\) and the exponential inequality above. Thus
\[
 T=bs_*<.0825,\qquad C=TA+(5/3)b^3 E_*L_t<.0324.
\]
Rationalization with \(z=\sqrt{9+\rho^2}<3.41\) gives
\[
 \frac1{1+z}=\frac14-\frac{\rho^2}{4(1+z)(3+z)}
 \le\frac14-\frac{\rho^2}{114}.
\]
The polynomial in DS4b is bounded by \(.00338+.02111\rho+.00546\rho^2\), using \(\rho^3\le1.61\rho^2\). Multiplying the positive first term by \(b^2\cdot .2562\) and the polynomial by \(b^3 E_*/3<.01137\) gives
\[
 D\le\sup_{\rho}\left(.00668+.000241\rho-.00017\rho^2\right)
 \le .00668+\frac{.000241^2}{.00068}<.00677.
\]
All terminating decimals denote rationals. Thus \(12T<.99\) and \(12C+90D<.9981\). This proves a separate sufficient comparison estimate at fixed coupling and all smaller couplings. The reported split sizes at .32 cannot simply be reused with this looser coefficient.

### 4. Hand check on the reported W4F worst column

The .37 entries in `output-refined.txt:39–41` give the four sets of parity sites in \(J\) by direction as \(\{1,6,9,14\},\{4,15\},\{5,7,8\},\{2,3,12,13\}\). No two parallel sites differ by a single transverse mask. Project each pair of different direction sets onto the remaining two bits, retaining their original place values. For direction pairs 01, 02, 03, 12, 13, 23 one obtains disjoint pairs
\[
 \begin{aligned}
 (\{1,2\},\{0,3\}),\quad (\{1,4\},\{0,5\}),\quad (\{0,6\},\{2,4\}),\\
 (\{0,9\},\{1,8\}),\quad (\{0,10\},\{2,8\}),\quad (\{4,8\},\{0,12\}).
 \end{aligned}
\]
Hence these sites cannot occur in one face.

At \(b=.37\) the same hand inequalities give \(E_*<1.0368,\ s_*<.2611,\ T<.0967,\ C<.0436\) using \(A<.410,\ L_t<.0446\). With denominator 119 replacing 114 and polynomial upper \(.00389+.0212\rho+.00627\rho^2\), the distinct-square term is bounded above by
\[
 .00901+.000372\rho-.000189\rho^2<.00925
\]
by completing the square. Here \(z<3.526\) and \(b^3 E_*/3<.01751\).

For source \(k=0010:0\) of weight 75320, round each target weight upward to a multiple of one thousand (retaining exact multiples). In thousands let \(S\) be the total of the other surviving targets on the source face and \(U\) the total of surviving targets on the five other faces incident to its eliminated link. Count actual edges before folding to parity. With transverse direction and sign indicating the adjacent face, direct incidence counting gives

| Face | Eliminated site and direction | \(S\) | \(U\) | Upper cost in thousands |
|---|---|---:|---:|---:|
| 1+ | 6,0 | 174 | 983 | 16.83 |
| 1− | 6,0 | 89 | 1068 | 13.77 |
| 2+ | none | 81 | 0 | 7.84 |
| 2− | 8,2 | 0 | 857 | 7.93 |
| 3+ | 2,3 | 78 | 797 | 10.78 |
| 3− | 3,3 | 169 | 1078 | 17.35 |

For example the two occurrences of site 6 are distinct links with the same parity. Its total neighboring rounded survivor weight is \(2(76)+89+86+88+96+94+87+79+87+91+87+100+97=1233\), so each \(U\) is \(1233-76-S\). The last column bounds \(\max(.0967S,.0436S+.00925U)\), or just the direct term when no link is eliminated. Summing gives \(74.50<75.320\). The hand argument checks this particular column independently of the optimization. It does not prove it was maximal.

## Not done / not checked

No hardware run, independent reproduction of every weighted fraction, G116 endpoint, full W4F endpoint, split-size replay or re-audit of DS2b–d. The source's sharp-quarter and Poincaré theorems are assumed as stated. An independent model family still needs to check the strengthened bound and registered weighted rows before reliance.

## Resume here

Recompute all 36 W4F columns independently under a registered exact arithmetic comparison. Preserve the original failures at the larger tested values. Use the corrected third derivative inequality for any downstream argument.
