# YM-SEED13. Actual annular attenuation of fresh Wilson faces

## Result

Keep the specific pair, spatial weights, coordinate paths and rounded finite channels A and C of SEED12 §§5–6. In the two orders in SEED12 (7) let \(r_e(q)\) be the directional prediction test of (8) there on a fresh chord e. It averages the normalized likelihood variance under the **actual history** and an independent auxiliary face of coupling \(\beta(1-q)/(2q)\). Write n for the total number of chords in the two orders. For all sufficiently large integers H with
\[
        s\ge(10H^{10})^4,\qquad \beta\ge(10H^{10})^{80},            \tag{1}
\]
one has in the ordinary periodic Wilson law
\[
 \boxed{\displaystyle
       \frac1n\sum_e r_e(1/8)^8\le C H^{-3},
       \qquad \frac1n\sum_e r_e(1/8)\le C H^{-3/8}.}                \tag{2}
\]
The endpoints in these tests are the actual X and Y, at separation at least \(s/2\). The shorter annulus of width H is used only in the proof. In particular H can be the integer part of
\(\min\{(s^{1/4}/10)^{1/10},(\beta^{1/80}/10)^{1/10}\}\)
once large enough. Section 3 gives the bound for any fixed \(0<q<1\), with a coupling-independent constant. With \(q=1/2\) one may replace the eighth power by the eighteenth and the mean rate by \(H^{-1/6}\).

The main local input is a reverse comparison of this specific auxiliary test with the information carried by **one** actual face. A one-link upper density bound alone would not pay the denominator in this direction. The proof uses simultaneous Wilson softening of the six incident faces. Section 5 gives a microscopic obstruction to asking for uniform fast attenuation in the first annuli.

These bounds show decay in mean per chord on the growing family. SEED12 needs a small **sum**. In particular (2) does not pay the physical budget in that note.

## Labels

**Conjectured** pending independent paper review. **Source-claims** for earlier inputs. Parallel same-family analyses contributed the six-face geometry and the calibration using the microscopic law. Paper only.

## Evidence and dependencies

Use SEED12 at 485aa8324, SEED11 at 9ba1cd175 and the transfer comparison of SEED4 §3. SEED11 depends in particular on R161b (1) pointwise. In (1) H need not be related to the rate of growth of a returned outer volume. The coupling is the actual one at the given regulator.

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git show 485aa8324:"$N/YM-SEED12-infrared.md" | sed -n '129,150p'
git show 485aa8324:"$N/YM-SEED11-propagated.md" | sed -n '1,34p'
git show 485aa8324:"$N/YM-SEED4-first-mask.md" | sed -n '89,98p'
~~~

### 1. The actual directions

Use probability Haar on positive links with density proportional to \(\exp[-\beta\sum_f c(U_f)]\), \(c(w)=1-\operatorname{ReTr}(w)/2\), on the \(4s,8s,8s,8s\) torus. Put \(i=\lfloor s/4\rfloor,\ j=\lceil 3s/4\rceil,\ X=\partial_i,\ Y=\partial_j\), where \(\partial_k\) reads all positive links anchored on the one-anchor boundary of \([-k,s-1+k]^4\). The fixed A and C read the radial squared, marginally normalized sine-weighted 12-face flux in the spatial tree frame on the positive time facets of X and Y, clipped at \(10^6\) and rounded toward zero on mesh \(10^{-6}\), exactly as in SEED12 §5.

Use \((L,O,P)=(X,Y,C)\) and \((Y,X,A)\). Reveal L in the fresh-square order of SEED6 §6. At a new vertex its Haar gauge must fix **both** O and the pin support, as well as the earlier links. This holds by disjointness here. For the intermediate channel T of SEED12 (6) take \(L=X\) when T can be near Y, maintaining vertex separation from its support. Each new-vertex term is zero. For a chord e, \(\mathcal H_e=(P,L_{<e})\). Let w denote the fresh square product. The three previously exposed links give a Haar-preserving bijection at e.

Let p be the density of w given \(\mathcal H_e\), and \(p_o\) its density given this history and \(O=o\). All such densities are bounded by \(\Lambda=16\mathrm e^{1/2}(6\beta)^{3/2}\) for \(\beta\ge1\). Define, with \(J(t)=\int e^{-t c(w)}dw\),
\[
 \begin{split}
 I_e&=I(w;O\mid\mathcal H_e),\qquad
   \delta_e(w)=\frac{\operatorname{Var}_{O\mid\mathcal H_e}p_O(w)}
                         {\Lambda p(w)},\\
 b&=\gamma\beta,\qquad \gamma=\frac{1-q}{2q},\qquad
 \phi_b(w)=e^{-b c(w)}/J(b),\qquad
 r_e(q)= E_{\mathcal H_e}\int \phi_b(w)\delta_e(w)\,dw.             \tag{3}
 \end{split}
\]
All logs are natural. The denominator p includes the pin and the prefix together. The test w in the last integral is independent of that history. If the history is fixed and a separating skin is revealed before O in the transfer, the final prediction is obtained by conditional expectation of the nearer prediction. This holds with pins that are functions of O by conditioning the exterior law accordingly.

### 2. A six-face exponential moment

For each \(0<\lambda<1\) and the six incident faces at e,
\[
 E \exp\!\left(\lambda\beta\sum_{f\ni e}c(U_f)\right)
 \le \left[\frac{J((1-\lambda)\beta)}{J(\beta)}\right]^6
 \le (64\sqrt{\mathrm e})^6(1-\lambda)^{-9}.                       \tag{4}
\]
Use the direction of e as transfer time. All six faces are electric in the same step, on distinct spatial links of that step. The central convolution with normalized one-link weight at t has multiplier \(I_{l+1}(t)/I_1(t)\) at twice-spin l. It is nonnegative and increases in t, by the successive-ratio integral argument of SEED4 §3. The six replacements by the normalized weights at \((1-\lambda)\beta\) decrease the product operator in the common diagonal basis. The spatial gauge projection commutes with all these convolutions, since each is central. Sandwich by the unchanged magnetic half weights. Closing against the remaining positive power of the original transfer preserves trace order. Restoring normalizations yields the first bound. For the second, \(J(t)\le4t^{-3/2}\) also holds at \(0<t<1\) by \(J(t)\le1\), and \(J(\beta)\ge\mathrm e^{-1/2}\beta^{-3/2}/16\) for \(\beta\ge1\) by the ball of angular radius \(\beta^{-1/2}\). The expectation in (4) is unconditional.

Fix all links other than e, and use the fresh w as its coordinate. In real unit quaternions the six prices sum to
\[
      6-B\cdot w=D+R(1-\sigma\cdot w),\qquad
 B=\mathbf1+\sum_{j=1}^5 B_j,\quad |B_j|=1,\quad
 R=|B|,\quad D=6-R,\quad \sigma=B/R .                              \tag{5}
\]
At \(R=0\) use any unit \(\sigma\). Each face trace is a unit linear form after the Haar isometry changing to w, and the fresh face itself contributes the identity direction. Write \(p_B\) for the resulting normalized one-link density \(e^{-\beta R(1-\sigma\cdot w)}/J(\beta R)\). Since \(|B-\mathbf1|\le5\),
\[
 2R(1-\sigma\cdot\mathbf1)
       \le25-(R-1)^2=(R+4)D .                                    \tag{6}
\]
The minimum price D in (5) therefore controls the misalignment of the density peak with the test center. Its exponential moment in the actual marginal follows from (4).

### 3. Comparing the auxiliary face to the true face

Let \(a>0,\ \ell=(1+a)\gamma\). Assume
\[
          \ell>6a,\qquad \lambda_a=\frac{5\ell a}{\ell-6a}<1 .
                                                                    \tag{7}
\]
There is a finite \(K_{a,\gamma}\) independent of \(\beta\ge1\), the box, and the position of the chord, such that
\[
  E_{\mathcal H_e}\int\phi_b(w)^{1+a}p(w)^{-a}\,dw\le K_{a,\gamma}.
                                                                    \tag{8}
\]
The claim averages over the prefix.

Indeed p is the mixture of \(p_B\) given the history. By convexity of the inverse power, replace p in the integral by \(p_B\) and average over the true complementary links. This restores their original marginal exactly. No event on \(\mathcal H_e\) is removed. With \(K=|\ell\mathbf1-aB|\), elementary integration of the tilted one-link density gives
\[
 \int\phi_b^{1+a}p_B^{-a}
  =\frac{J(\beta R)^a J(\beta K)}{J(b)^{1+a}}\,
               \exp\{\beta(K-\ell+aR)\}.                           \tag{9}
\]
We have \(K\ge\ell-6a>0\). Rationalizing \(K-(\ell-aR)\) and using (6) yields
\[
 K-\ell+aR=\frac{2\ell a R(1-\sigma\cdot\mathbf1)}{K+\ell-aR}
             \le \frac{\ell a(R+4)}{2(\ell-6a)}D\le\lambda_a D .
\]
The prefactor in (9) is \(O_{a,\gamma}(1)\) when \(R\ge1\). Use the bounds on J in §2, with \(J(b)\ge \mathrm e^{-1/2}/16\) for \(b<1\) by the unit ball. At \(R<1\) the prefactor is \(O_{a,\gamma}(\beta^{3a/2})\), but \(D>5\) and the exponent bound improves to \(\lambda_a D/2\). Absorb this polynomial into the remaining exponential with a constant. Thus the right side of (9) is at most \(C_{a,\gamma}\exp(\lambda_a\beta D)\), and (4) gives (8). The six-face bound supplies the power \((1-\lambda_a)^{-9}\) in this constant.

Now \(0\le\delta_e\le1\) by the one-link cap. Since the second derivative of \(x\log x\) on \((0,\Lambda]\) is at least \(1/\Lambda\),
\[
 E_{\mathcal H_e}\int p(w)\delta_e(w)\,dw
 =\frac1\Lambda E_{\mathcal H_e}\int\operatorname{Var}_{O\mid\mathcal H_e}p_O(w)\,dw
 \le 2I_e .
\]
Hölder in the actual history and w law, with weight \(\phi_b/p\), gives the reverse comparison
\[
         r_e(q)\le K_{a,\gamma}^{1/(1+a)}(2I_e)^\theta,\qquad
                  \theta=\frac{a}{1+a}.                           \tag{10}
\]
This complements the forward estimate SEED12 (8). It controls the actual normalized prediction test with its denominator intact. For \(q=1/8\) choose \(a=1/7,\ \gamma=7/2,\ \ell=4,\ \lambda_a=10/11\). For \(q=1/2\) choose \(a=1/17,\ \gamma=1/2,\ \ell=9/17,\ \lambda_a=15/17\). More generally (7) holds for any \(0<\theta<1/6\) such that
\[
                 6\theta(1-\theta)/(1-6\theta)<\gamma .
\]
The power allowed by this comparison is limited even at a single star. In (6) equality holds when the five \(B_j\) agree. If their common value tends to \(\mathbf1\) through small nonzero rotations, \(R\to6\) and \((K-\ell+aR)/D\) tends to \(\lambda_a\). Thus there is no slack in this deterministic reduction to D. This does not claim optimality for the actual distant prediction problem.

### 4. Physical separation and an explicit mean bound

The chain rule and the choice of pins give the exact identity
\[
 \sum_{e\ {\rm both\ orders}}I_e
  =2I(X;Y)-I(X;C)-I(Y;A)\le2I(X;Y).
\]
The ordinary field separates in the order \(X,H_h=\partial_{i+h},Y\) for \(2\le h\le H\). In particular \(I(X;Y)\le I(X;H_H)\). By SEED11 (3)–(5), with \(\mathcal S=8(s+2i)^3\),
\[
 \frac1n\sum_e (r_e(q))^{1/\theta}
 \le 2K_{a,\gamma}^{1/a}\frac{\mathcal S}{n}
              \left[\frac{\pi^2}{120 H^3}+O(H^{-5})\right].         \tag{11}
\]
This is (10) summed **after** taking the indicated power. Each skin has \(16(s+2k)^3+O((s+2k)^2)\) chords at index k by the surface count in SEED10 §2. Both counts are comparable to \(\mathcal S\). Jensen proves (2). For example the fraction of chords with \(r_e(1/8)>t\) is at most \(C H^{-3}t^{-8}\). This is an unconditional finite Wilson bound in the sense that it assumes no annular mixing estimate beyond the cited microscopic Wilson results. It does not bound the largest chord or the worst pin.

### 5. Propagation and an obstruction with the same physical label held fixed

For this section keep \(L=X,\ P=C(Y)\) as in §1. Do not refit C when replacing the prediction input O by \(H_h\). Write \(p_h(w)\) for the posterior density of the fresh face given \(\mathcal H_e,H_h\), and \(I_e(h),r_e(h;q)\) for (3) with this input. We may include \(H_{j-i}=Y\) as well. The density p in every denominator is identical along this sequence.

For \(2\le h<l\le j-i\), Markov separation gives \(E[p_h(w)\mid\mathcal H_e,H_l]=p_l(w)\). In fact the same conditional law of w given \(\mathcal H_e,H_h\) applies after additionally revealing \(H_l\). This follows by factoring at \(H_h\) with prefix on the inner side and C on the outer side. Hence, with \(\Delta\) denoting the value at h minus that at l,
\[
 \begin{split}
 \Delta r_e(q)
   &= E\int\phi_b(w)\frac{(p_h(w)-p_l(w))^2}{\Lambda p(w)}\,dw,\\
 \Delta I_e&=E D_{\rm KL}(p_h\Vert p_l),\\
 \Delta r_e(q)&\le K_{a,\gamma}^{1/(1+a)}(2\Delta I_e)^\theta .     \tag{12}
 \end{split}
\]
In the last step use conditional square loss averaged over both readings at fixed history and w in place of the numerator of (3). Its ratio is at most one, and the actual-law quadratic cost is again bounded by twice the KL by curvature. This argument has not changed the denominator to \(p_l\).

There is a converse for \(q=1/2\), for which \(b=\beta/2\). At fixed history, \(H_l\) and w let \(v=\operatorname{Var}(p_h(w)\mid\mathcal H_e,H_l)\). Jensen under the law size-biased by \(p_h(w)/p_l(w)\) gives
\[
 E[p_h(w)\log(p_h(w)/p_l(w))\mid\mathcal H_e,H_l]
       \le p_l(w)\log(1+v/p_l(w)^2)\le\sqrt v .
\]
The last inequality follows by comparing derivatives of \(\log(1+x)\) and \(\sqrt x\) on \(x>0\). Integrate the square root using Cauchy–Schwarz with the factors \(\phi_b/(\Lambda p)\) and its inverse. Then
\[
       (\Delta I_e)^2\le \Delta r_e(1/2)\,
               \Lambda J(\beta/2)\,E e^{\beta c(U_f)/2}
                          \le C_0\Delta r_e(1/2),                 \tag{13}
\]
where \(C_0=512\cdot64\sqrt{\mathrm e}\,12^{3/2}\) works by SEED4 (6). The inverse factor integrates with the **original** marginalized p, so its exponential moment is unconditional. The bound also works for \(I_e(h)\) and \(r_e(h;1/2)\) alone by making the second input trivial.

The chain rule now gives an exact cancellation.
\[
  \sum_{e\ {\rm in}\ X} I_e(h)=I(X;H_h)-I(X;C),\qquad
  \sum_{e\ {\rm in}\ X}\Delta I_e=I(X;H_h)-I(X;H_l).               \tag{14}
\]
The equality uses \(X,H_h,C\) in this Markov order. The far-label loss cancels **exactly** in the difference. Write \(\overline{\Delta r(q)}\) for the mean over X chords. For all sufficiently large h and \(h+1\le H\), using (12)–(14) with SEED11 (5) gives
\[
 \begin{array}{ll}
 c h^{-8}\ \le\ \overline{\Delta r(1/2)}
                     \ \le\ C h^{-2/9}, & l=h+1,\\[2mm]
 c h^{-6}\ \le\ \overline{\Delta r(1/2)}
                     \ \le\ C h^{-1/6}, & l=2h\le H .
 \end{array}                                                       \tag{15}
\]
Indeed the mean information differences are comparable to \(h^{-4}\) and \(h^{-3}\), respectively. Apply Jensen to the square in (13) and to the power \(1/18\) in (12). These powers bracket an actual variance decrement. The sharp rates are unknown. For the physical end \(l=j-i\), (12) gives monotonicity all the way out. The lower bounds in (15) are only in the microscopic window.

One can test the forward SEED12 budget more directly at a microscopic input. Since \(H(C)\) is at most the log of a fixed alphabet size, (14) and SEED11 imply \(\sum_e I_e(h)\ge c\mathcal S/h^3\) throughout \(2\le h\le H\) for sufficiently large H. Use SEED12 (8) with \(q_h=\log h/(1+\log h)\). Jensen yields
\[
       \overline{r(h;q_h)}\ \ge\
                      c h^{-3}(1+\log h)^{-3/2}.                   \tag{16}
\]
Indeed the averaged information is bounded above by \(512^{1-q_h}/q_h\) times \(\big[64\sqrt{\mathrm e}\,(12\log h)^{3/2}\overline{r(h;q_h)}\big]^{q_h}\), and \(h^{-3/q_h}=\mathrm e^{-3}h^{-3}\). Thus inserting only the early transfer and treating the rest as a norm-one channel leaves a large price in this sufficient test. This conclusion holds with the physical observation C already present.

## Not done / not checked

**GAP:** The fixed-label mean prediction test tends to zero in (2) as \(s,\beta\to\infty\). Substituting that bound directly into the sufficient test SEED12 (8) gives only an upper bound of order \(n H^{-3/64}\) for \(q=1/8\), far larger than the required constant. The exact chain bound (11) comes from an information estimate of order \(n/H^3\) that is also too large. Neither rules out further attenuation over the remaining physical annulus. Equations (15)–(16) show why one must keep the remaining annulus in this comparison. They give no lower bound on the final physical cost.

Use the actual issued \(\beta\) and \(s=\lceil L_{\rm phys}/a_{\rm mesh}\rceil\) at a fixed physical size, with the integer fit where invoked. All changes of width keep the same cutoff, outer index and actual joint pin law. Full success still requires the small coarse table, the other seven masks and all coupling and return hypotheses of SEED2 on common indices. No gap follows.

## Resume here

A next test is to isolate which fresh directions still contribute after a large portion of the nearby links has been exposed. The conditional law of a late link may have a different decay rate from the whole-surface average. In doing so, retain the exact prefix and the finite physical label. Replacing all prefixes by a favorable local one would lose the chain estimate.
