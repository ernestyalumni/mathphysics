# YM-R112r. Independent review of the transverse-growth lemma and the tube area law

**Verdict — accept with corrections** (tracker verdict `changes`). The independent derivation gives Lemma 1 with exactly the stated factor, at every seed size. The tube theorem applies to the rectangular cost in Theorem 2. Corollary 3(a–c) holds with its stated fit condition. The assertion in the result summary that Theorem 2 applies to *every* pair of transverse widths fails. Its Wilson-loop conclusion also requires a different box from its flux conclusion. Both corrections affect what can be cited.

## Result and required changes

1. **Fatal to the all-width assertion as printed.** At `YM-R112:13–17,70`, set $\ell_3=2t$ and let $\ell_4/t$ grow through powers of two. The only allowed $n=2^k t$ is $t$. Theorem 2 then requires $(\ell_4/t-1)\kappa(t)\le1/19$. The Wilson cost is strictly positive at $\beta>0$, so this test eventually fails for *any* positive seed. An explicit Gaussian example below also fails the underlying rectangular-cost test. Carry the fit condition in 3(b,c) into the title, summary and consequences, or supply the additional fixed-side argument given below and invoke YM-R107b directly. The counterexample concerns this application of Theorem 2.
2. **Substantive — box and observable.** At `YM-R112:12,56`, the flux and vortex are measured on $(L/2,L;\ell_3,\ell_4)$. The Wilson loop estimated by YM-R107b is measured on $(L,L;\ell_3,\ell_4)$, with $1\le R\le L/2$, $1\le T\le L$, $L=2^{m+1}n$. The energy lives on the spatial slice $(L;\ell_3,\ell_4)$. State each geometry and coefficient as below. Describe the cube result as a lower bound along dyadic $L/t$. The words “grows like” suggest a matching upper bound.
3. **Substantive — status of the entropy argument.** At `YM-R112:18,74,78–82` the gas picture is explicitly introduced as a heuristic, but “unavoidable” and “is therefore false in any confining theory” turn its prediction into a universal conclusion. State the prediction conditionally, retain the proposed vortex bound as an open question, and remove the universal assertion absent a proof or an appropriate counterexample to the uniform claim.
4. **Minor — domain, arithmetic and evidence.** At `YM-R112:39` restrict the real trace powers to their domain of finiteness. At line 12 use $3.57\,4^m=1.785\,x_1x_2/n^2\ge1.78\,x_1x_2/n^2$. At line 91 report the two families' actual scale ranges and the normalization of the residual. At lines 24–30 use the program's truth labels for the Wilson applications. The restricted statements and reproducibility details follow below.

The citations `YM-R112`, `YM-R107b` and `YM-R107` denote, respectively, `notes/YM-R112-seed-area-law-all-sides.md`, `notes/YM-R107b-seed-implies-tube-area-law.md` and `notes/YM-R107-twisted-tube-seed.md`, all at `mathphysics@884a0b6`. Source paths in this review are relative to the plan directory.

## Labels

| Statement | Program label and scope |
|---|---|
| Named abstract Lean declarations below and `YMR107.area_law_seed` | **kernel-checked** in the existing record. This review inspected their statements and hypotheses. |
| Wilson transfer representation and charged-transfer trace identity | **source-claims** for the physical identification. The shape dependence was audited below. |
| Lemma 1, (M), Theorem 2 with the indicated geometries, and Corollary 3 with the fit condition | **conjectured** under the program's rule for paper proofs. Independently derived or checked here, conditional on the identified Wilson inputs where applicable. |
| Fixed-side recurrence and inverse-logarithmic improvement in this review | **conjectured**. Additional paper arguments submitted for independent scrutiny. |
| Archived Rust output and interval constants | **reproduced**, byte for byte. The Gaussian comparisons and rational scale checks are finite computational evidence, with independent determinant checks as specified below. |
| Transverse entropy and the proposed bound on vortex free energy per unit transverse area | **conjectured**. The gas picture supplies motivation. |
| The seed at a physical scale and an infinite-volume area coefficient | **inconclusive** here. |

## Evidence

### Independent derivation of Lemma 1

I recorded the following recurrence before opening the proof or the task for YM-R112. Fix $u=\ell_4$, write $s=2^{a+1}n$, $x=(n,2n,s,u)$, and put $A(s)=p_1(x)$. Expanding the definitions and commuting the two doublings gives
$$
 A(2s)=2A(s)-2p_3(x)+p_3(2n,2n,s,u)
       \le 2A(s)+p_3(2n,2n,s,u).
$$
The omitted term is nonpositive by (T). Keep the first, second, and fourth sides of the last box fixed. The cost being estimated is $p_3$, so its time is the *third* side. Exactly $a+1$ uses of (M) give
$$
 p_3(2n,2n,2^{a+1}n,u)\le p_3(2n,2n,n,u)
  =2F(2n,2n,n,u)-F(2n,2n,2n,u)=A(2n).
$$
In the equality, $(1\,3)$ sends the distinguished short side to position 1 and fixes the doubled box. In general $p_{\pi i}(\pi x)=p_i(x)$ because $D_{\pi i}\pi x=\pi D_i x$.

Thus $Q(a+1,b)\le 2Q(a,b)+Q(0,b)$. Starting at $C_0=1$, the recurrence $C_{a+1}=2C_a+1$ gives $C_a=2^{a+1}-1$ and $Q(a,b)\le C_a Q(0,b)$. With the third side fixed at $2n$, exchange sides 1 and 4 in the same calculation to get $Q(0,b)\le C_b Q(0,0)$. This proves the product bound. The sign, time coordinate, number of steps and constant agree with `YM-R112:43–50`. Equality at $(0,0)$ is automatic. No smallness, division by the seed, or inequality between costs in *different* time directions enters the proof.

### Fact (M) and the trace domain

Let $T\ne0$ be a positive semidefinite trace-class operator, $Z(t)=\sum_j\lambda_j^t$, and $t\ge1$. With $w_j=\lambda_j^t/Z(t)$ and $S_q=\sum_j w_j^q$, one has $p(t)=-\log S_2$ and $p(2t)=-\log(S_4/S_2^2)$. Jensen's inequality for $v^3$, with probability weights $w_j$ at the values $v=w_j$, gives $S_4\ge S_2^3$. This proves $p(2t)\le p(t)$, including a kernel and infinite rank. Also $0<S_2\le1$ proves (T).

For the proof at `YM-R112:39`, Hölder gives $Z(2t)\le Z(t)^{2/3} Z(4t)^{1/3}$. More generally $\log Z$ is convex on the interval of positive real exponents where the trace is finite. All real $r\ge1$ qualify since $\lambda_j^r\le\|T\|^{r-1}\lambda_j$. Zeros contribute zero for $r>0$. The trace-class spectrum $\lambda_j=j^{-2}$, $j\ge1$, has $Z(1/2)=\infty$, so real-valued convexity on all of $(0,\infty)$ does not follow. For the zero operator the costs are undefined. The Wilson partition function is positive.

### What the formal citations establish

All declarations below are in namespace `YMFormal`. Here $e:\mathrm{Fin}\,4\to\mathbb N$ is an exponent vector, $D_j e=e+\mathbf1_j$, and $\mathrm{cost}(G,i,e)=2G(e)-G(D_i e)$. For side lengths $x$, $\mathrm{sideDouble}_i$ instead replaces $x_i$ by $2x_i$ and $\mathrm{sideCost}(F,i,x)=2F(x)-F(D_i x)$. These definitions are in `formal/YMFormal/Rectangle.lean:32–38,343–353`.

| Declaration and location in `formal/YMFormal` | Inputs | Conclusion and use |
|---|---|---|
| `doubling_cost_nonneg`, `Doubling.lean:35–50` | $\lambda:\mathbb N\to\mathbb R$ has `Spectrum` and $t\in\mathbb N$, $t\ge1$. `Purity.lean:30–40` requires $\lambda_0>0$, all $\lambda_j\ge0$, all $\lambda_j\le\lambda_0$, and summability. | $0\le2\log(\sum_j\lambda_j^t)-\log(\sum_j\lambda_j^{2t})$. Applies to the spectrum of each nonzero positive trace-class transfer, listing the top eigenvalue first and padding finite rank with zeros. Wilson's transfer representation is a paper input. |
| `cost_swap`, `Rectangle.lean:43–49` | Arbitrary $G:(\mathrm{Fin}\,4\to\mathbb N)\to\mathbb R$, $i,j:\mathrm{Fin}\,4$, and $e$. No positivity, symmetry or distinctness assumption. | $\mathrm{cost}(G,i,D_je)=2\,\mathrm{cost}(G,i,e)-2\,\mathrm{cost}(G,j,e)+\mathrm{cost}(G,j,D_i e)$. This gives (X) on a dyadic grid, e.g. $G(e)=F(n2^{e_1},\ldots,n2^{e_4})$. |
| `box_short_recurrence`, `ShortSide.lean:239–244` | $F:(\mathrm{Fin}\,4\to\mathbb N)\to\mathbb R$, $n\ge1$. For every $i$ and every $x$ with all sides positive, $p_i(x)\ge0$ and $p_i(x)\le1/9\Rightarrow p_i(D_i x)\le(29/50)p_i(x)^2$. A real $\varepsilon\le1/80$ bounds `shortCost` at $n$ for **all** four $i$. | For each $i$, $\mathrm{shortCost}(F,2n,i)\le40\varepsilon^2$. `shortBox`, `shortCost` and the all-$2n$ doubled box are in `ShortSide.lean:206–219`. The required sharp quadratic input is the spectral declaration `doubling_cost_sharp` at lines 49–51. (M) alone supplies a weaker estimate. |

The four starting costs are evaluated on four *permuted boxes*, each with its distinguished side $n$ and the other three $2n$. Doubling the distinguished side gives the identical cube each time. Thus (P) supplies the four seed hypotheses. The costs $p_i$ evaluated on a single fixed nonsquare box need not coincide. Put $\varepsilon_k=\theta^{2^k}/40$. Then $\varepsilon_0=\kappa_0$, $0\le\varepsilon_k\le1/80$, and $40\varepsilon_k^2=\varepsilon_{k+1}$. Applying the displayed formal statement at $n=2^kt$ proves Corollary 3(a) by induction. The abstract recurrence does not itself identify the Wilson spectrum.

### The tube theorem and the meaning of its coefficients

The hypothesis at `YM-R107b:9–18,62–75` is on the **total** $Z$ at $(n,2n;\ell_3,\ell_4)$ and its first doubling. Both transverse lengths are arbitrary positive integers and stay fixed. Only the first two periods enter the sector symmetry and the square-plane restriction.

- In `YM-R107:33–64` the spatial slice has exactly the two specified transverse periods. In the untwisted theory the action is isotropic. The sign stack for $Z^v$ meets the $(1,2)$ plaquettes once at each transverse site. Exchanging 1 and 2 preserves it. Slicing gives nonnegative sector transfers in directions 1 and 2. In `YM-R107b:43–54` the straight winding line crosses the sign hyperplane once and is nonzero and odd. Strict positivity of the kinetic convolution on gauge-invariant functions gives $A_1>0$. The even sector is also nonzero. No transverse direction is exchanged with a twisted direction in this step.
- At `YM-R107b:70–79`, $b_e\le a_e^2$ for each sector and positivity of $A_0,A_1,Z^v$ give $0<\rho<1$, $0<\kappa'$, $\rho\le y(1+y^2)/2$ and $\kappa^{(0)}\le\kappa'$, with $y=e^{\kappa'}-1$. In particular strict positivity of the total cost already follows from $a_0a_1>0$. Apply `YMR107.area_law_seed` with its parameter $\kappa'/2$ and floor $v=\log(2/y)-\log(1+y^2)$. Its hypotheses concern only the two plane coordinates of the two sector functions. Its conclusion subtracts $(34/25)(\kappa'/2)$. See `ledger/evidence/YM-R107/TwoDirectionAt.lean:42–49,303–306`. The vortex bound follows from $1-Z^v/Z=2\rho/(1+\rho)$. The energy step uses the same slice at time $L/2$.
- The loop step `YM-R107b:89–106` uses the charged-transfer Hölder inequality from `YM-R107:165–174`. The two charge sites are separated in direction 2. On the **square** plane, the second slicing exchanges parity sectors and uses $L-R\ge L/2$. The factor $4(1+e^{1/19})e^{1/19}<9$ is independent of both transverse lengths. The square and rectangular planes enter this comparison at different places.

For $y=e^z-1$,
$$
 c'(z)=-e^z/y-2ye^z/(1+y^2)-17/25<0.
$$
The replayed interval gives $3.5724492794491597<c(1/19)<3.5724492794491598$. For $B_m=(2^mn,2^{m+1}n)$ the finite-volume coefficient in $-\log\rho(B_m)/|B_m|$ is at least $c(\kappa')/(2n^2)\ge1.7862246/n^2$. “Flux string tension at least $1.78/n^2$” is fair when explicitly defined as this area coefficient or a lower bound on its dyadic liminf at fixed widths. An equality of tensions, an existing limit, and a four-dimensional infinite-volume tension would require more.

The vortex bound has prefactor 2 with the same exponent. For the energy at every finite $L$, the quoted conclusion gives $(c(\kappa')-\kappa')/(2n^2)\ge1.7599088/n^2$ as the coefficient of $L$. In its proof the sharper numerator is $c(\kappa')-4^{-m}\kappa'$, hence the energy slope also has dyadic liminf at least $c(\kappa')/(2n^2)$. For the square-plane Wilson loop the coefficient is $c(\kappa')/(2n^2)$ with prefactor $9^{T/L}$. These distinctions resolve the ambiguity at `YM-R112:12,56`. I found no use of $\ell_3=\ell_4=2n$ in the general tube proof.

### Corollary 3(b,c), the edge cases and the dyadic cubes

Write $s=2^k$, $n=ts$, $A=\Lambda^2/(2t^2)$, $u=\log(1/\theta)$ and $r=\log A/u$. In the Wilson setting $0<\theta\le1/2$ by the two nonzero sectors. In an abstract zero-seed case the recurrence is identically zero. The logarithmic formula presupposes $\theta>0$.

For (b), $2n\le\min(\ell_3,\ell_4)$ makes both transverse lengths of the required form, since they are dyadic multiples of $t$. If $\theta^s\le s^2/A$, then
$$
 (\ell_3/n-1)(\ell_4/n-1)\kappa(n)
 \le (\ell_3/n-1)(\ell_4/n-1)\theta^s/40
 <\Lambda^2\theta^s/(40s^2t^2)\le1/20<1/19.
$$
For (c), if $A\le1/\theta$, including equality, take $k=0$, $n=t$. The width condition follows from $\ell_i\ge2t$, and the guaranteed coefficient is $1.78/t^2$. If $A>1/\theta$, take the least power of two $s\ge r$. Then $r\le s<2r$ and $\theta^s\le1/A\le s^2/A$. The *actual* fit requires $2ts\le\min\ell_i$. The proviso $2t\max(1,r)\le\min\ell_i/2$ is sufficient and sometimes unnecessarily strong. With this fit and a plane side $x_1=2^m n$, $m\ge0$, the displayed constant for $A\ge1/\theta$ follows from the estimate
$$
 \frac{1.78}{n^2}\ \ge\ \frac{1.78}{4}\frac{u^2}{t^2\log^2 A}
 =0.445\frac{u^2}{t^2\log^2 A}.
$$
Thus $0.44$ is a conservative rounding. On the small-$A$ side the maximum with 1 is essential in a uniform scale formula. The stronger $k=0$ coefficient also holds at the common endpoint.

For $(L,2L,2L,2L)$ set $L=2^j t$, $\Lambda=2L$. Choose $k$ by the preceding ceiling, taking $k=0$ in the small-$A$ case. If $k>j$ use $k=j$ instead. At $n=L$ the product is just $\kappa(L)$ and (b) itself holds since $\theta^{L/t}\le1/2$. Now $m=j-k$, $a=b=j-k$, so $B_m=(L,2L)$ and both widths equal $2^{a+1}n$. For fixed $t,\theta$ and large dyadic $L/t$, $n=O(t\log(L/t)/u)$ fits. The paper's bound is $\Omega((L/t)^2/\log^2(L/t))$ for fixed $\theta$. The cube recurrence alone followed by the seed-box flux estimate takes $n=L$, $m=0$ and certifies a floor of order $L/t$ through $\log(1/\kappa(L))\ge (L/t)u+\log40$. Neither calculation supplies an upper bound on the flux free energy.

### Two repairs using the same estimates

**1. Retain the seed dependence of the tube coefficient.** Even on the original domain, the inverse-square logarithm comes from replacing $c(\kappa')$ by a constant as soon as the tube hypothesis holds. Choose $s$ to be the least power of two at least $\max(1,2r)$. First suppose $ts$ fits as in (b) and $x_1=2^m ts$ for an integer $m\ge0$. The total rectangular cost $z$ satisfies
$$
 0<z\le \frac{A}{20s^2}e^{-us}\le \frac1{20}e^{-us/2}.
$$
On $0<z\le1/19$ one has $c(z)\ge\log(1/z)$. Indeed $y=e^z-1\le ze^z\le1/18$ and
$c(z)-\log(1/z)\ge\log2-(42/25)z-y^2>0$.
Consequently the finite-volume flux coefficient obeys
$$
 \frac{c(z)}{2t^2s^2}\ge\frac{u}{4t^2s}
 \ge \frac{u^2}{16t^2\log A}\qquad (2r\ge1).
$$
The last inequality uses $s<4r$. For $2r<1$ take $s=1$ and use the first bound. This answers question 3 of the note affirmatively. It suffices to choose the starting scale from the widths and retain the full flux floor there. For fixed seed and large dyadic cubes this gives $\Omega((L/t)^2/\log(L/t))$. This additional bound requires that the plane accommodate the chosen scale. It does not establish optimality or the additive transverse-entropy bound.

**2. Hold a transverse side fixed when it reaches its final length.** This supplies the missing argument if the all-width physical conclusion is wanted. Fix dyadic target widths $\ell_3,\ell_4\ge2t$. At scale $n=2^kt$, set $d_j(n)=\min(2n,\ell_j)$ for $j=3,4$. The claim needed is
$$
 p_1(n,2n,d_3(n),d_4(n))\le\varepsilon_k .
 \tag{1}
$$
At $k=0$ this is the cube seed. In a step $n\to2n$, use directions 1 and 2 together with just those transverse directions for which $\ell_j\ge4n$. Call these directions active. The other lengths are unchanged during this step, since all widths are dyadic. Initially every active direction other than the distinguished short one has length $2n$. Permutation among active directions in (1) permits any of them to be the short one.

Here are the scalar details for that step. Let $E=\varepsilon_k$. Let $B_h E$ bound every active short-side cost with $h$ of the *other* active sides enlarged from $2n$ to $4n$. Take $B_0=1$. To enlarge one more side $j$, use (X) and (T). The remainder is $p_j(D_i x)$ where the formerly short side $i$ now has length $2n$ and $j$ has length $2n$. Halve $j$ to obtain a box with distinguished short side $j=n$ and the same $h$ enlarged sides. The sharp own-time estimate there gives
$$
 p_i(D_j x)\le2B_h E+(29/50)(B_h E)^2,\qquad B_h E\le1/9.
$$
There are at most three enlargements. Valid successive $B_h$ are $1,\,2.01,\,4.05,\,8.22$, because $E\le1/80$ and $2B_h+(29/50)B_h^2/80\le B_{h+1}$. Every $B_h/80<1/9$. After all active sides other than $i$ reach $4n$, double $i$ using the same sharp estimate. The result is at most $(29/50)(8.22)^2E^2<40E^2=\varepsilon_{k+1}$. Taking $i=1$ proves (1) at the next scale. This is a paper derivation with two, three or four active directions. The quoted four-direction Lean declaration alone does not freeze a side.

For each target width exceeding $2n$, extend from $2n$ with the one-coordinate proof of Lemma 1. The other transverse length can be any fixed positive integer in that proof. A width at or below $2n$ already equals its target. Therefore for all these target widths and all $k$,
$$
 z=p_1(n,2n,\ell_3,\ell_4)
 \le \frac{\theta^s}{40}\prod_{j=3,4}\max(1,\ell_j/n-1)
 \le \frac{A}{20}e^{-us}.
 \tag{2}
$$
The last inequality uses $n\ge t$, $\ell_j\le\Lambda$ and $\Lambda\ge2t$. With $s\ge\max(1,r)$ this gives $z\le1/20$. With $s\ge\max(1,2r)$ it gives $z\le e^{-us/2}/20$ and the preceding single-log bound. Invoke **YM-R107b on $z$**. This repair avoids the transverse fit requirement while retaining $x_1=2^m n$. It explains how the area conclusion could survive the counterexample to the printed invocation of Theorem 2. In the example below the smaller transverse side is already fixed when $n$ goes from 1 to 2.

### Entropy and infinite transverse volume

The center-sector relation $\delta=\log((1+\rho)/(1-\rho))$ is exact. For a Poisson gas with mean $\bar N$, the odd/even probability ratio is $\tanh\bar N$. Assuming $\bar N\simeq C\ell_3\ell_4e^{-\sigma x_1x_2}$ then gives the proposed additive correction when $\bar N$ is small, and predicts $\rho\to1$ as the transverse area grows at fixed plane. Identifying the gauge theory with this gas is the heuristic step. The model suggests asking for $\delta\le C\ell_3\ell_4 e^{-c x_1x_2/t^2}$ under the seed. The exact identity $\delta(D_jx)=2\delta(x)+p_j^v(x)-p_j(x)$ explains the precision needed by the suggested doubling approach. A factor $1+\eta$ at each step requires a bounded product of these factors to retain a size-independent prefactor. Such control is open.

At fixed $x_1=2^mn$ there are only finitely many dyadic candidate $n$. The sufficient cost bound of Lemma 1 eventually exceeds the threshold for each of them as both widths diverge. The improved scale above likewise eventually exceeds $x_1$. The finite-width inequalities therefore give no positive area coefficient in this fixed-plane limit. This is a limitation of the estimates. It gives no limiting value for $\rho$, and poses no difficulty for the fixed-width dyadic limsup for Wilson loops in `YM-R107b:108`. Passing a local loop estimate to full infinite volume with quantitative errors would require an additional comparison. A spectral gap by itself supplies no such finite-volume comparison here. An error of the same order as a desired upper bound can also be absorbed into its prefactor.

### Replay and independent lattice test

Both `cmp` comparisons in `ledger/evidence/YM-R112r/README.md` returned success. The Rust replay printed `ALL CHECKS PASSED`. Across three gas and three surface parameter choices it visits $0\le a,b\le4$ for $n=1,2,4$ in the gas and **only $n=1,2$** in the surface family, 375 cases in total. It prints the diagonal and two edges of each grid. Its largest (T,X,M) residual divided by $\max(1,|F(x)|)$ is $6.939\times10^{-16}$. The maximum $Q/\mathrm{bound}$ is 1 in its tested comparison set, which excludes $Q(0,0)\le10^{-12}$ and assigns a printed ratio of zero when the bound is nonpositive. In particular, all $n=2$ surface seed costs print as zero from cancellation. The comparison does not resolve their relative accuracy.

The gas expression gives $Q=2^{a+b}\kappa(n)$ exactly because the terms linear in the first side cancel. It witnesses extensive growth and a factor of less than four between this example and the universal prefactor (limit four as both exponents grow). This sharpness statement concerns the abstract class. In the surface family, in any time direction the terms independent of time are integer multiplicities of eigenvalue one, and the other terms are powers of positive eigenvalues. Neither family determines the optimal Wilson coefficient.

**Independent model.** Take one real field per site on a four-dimensional torus with action
$$
 S(\phi)=\tfrac12\sum_x\left(\mu\phi_x^2+
                 \sum_{j=1}^4(\phi_{x+e_j}-\phi_x)^2\right),\qquad \mu>0 .
$$
This couples nearest neighbors in every direction. For any time slicing the one-step operator on real slice fields is $T=MCM$, where $C$ is Gaussian convolution between successive slices and $M$ is the exponential of minus half the slice potential. The Gaussian Fourier multiplier is positive, $M\in L^2$ because of the mass, and $C^{1/2}M$ is Hilbert–Schmidt by its square-integrable convolution kernel and $M\in L^2$. Thus $T=(C^{1/2}M)^*(C^{1/2}M)$ is positive and trace class. Multiplication around a periodic cycle gives $Z=\operatorname{Tr}T^{x_i}$. The action and normalized site measure are permutation invariant, including directions of length one or two.

With site measure $d\phi/\sqrt{2\pi}$ write $H_x=\mu I-\Delta_x$ and $d(x)=\det H_x$. Then $Z(x)=d(x)^{-1/2}$ and $e^{2Q}=d(D_1x)/d(x)^2$. For sides $1,2,4,8$ the cycle eigenvalues $2-2\cos(2\pi k/x_i)$ lie in $\mathbb Z[\sqrt2]$. Pairing conjugates makes the determinant an integer product. The test compares $e^{2Q}$ to $(e^{2Q(0,0)})^{(2^{a+1}-1)(2^{b+1}-1)}$ as exact rationals. Logs are taken only for display. Fraction-free elimination of the position-space matrix cross-checks eight Fourier determinants and computes the additional elongated box. Two further determinant comparisons use the cycle polynomial in the long direction.

The table gives $Q$ and its bound for every computed Lemma 1 case. A row with $a<b$ also gives the exchanged entry wherever computed. Both orders were tested in the grid. The additional $(0,3)$ entry was tested in the displayed order. A dash marks a case outside the test.

| $n$ | $(a,b)$ | $Q$, $\mu=1$ | Bound, $\mu=1$ | $Q$, $\mu=2048$ | Bound, $\mu=2048$ |
|---:|:---:|---:|---:|---:|---:|
| 1 | (0,0) | 2.372118 | 2.372118 | 0.007782126 | 0.007782126 |
| 1 | (0,1) | 4.433541 | 7.116354 | 0.01556424 | 0.02334638 |
| 1 | (0,2) | 8.823779 | 16.60483 | 0.03112849 | 0.05447488 |
| 1 | (1,1) | 8.405987 | 21.34906 | 0.03112847 | 0.07003913 |
| 1 | (1,2) | 16.76122 | 49.81448 | 0.06225695 | 0.1634246 |
| 1 | (2,2) | 33.43489 | 116.2338 | 0.1245139 | 0.3813242 |
| 1 | (0,3) | — | — | 0.06225698 | 0.1167319 |
| 2 | (0,0) | 2.295028 | 2.295028 | 0.00003028069 | 0.00003028069 |
| 2 | (0,1) | 4.542032 | 6.885083 | 0.00006056139 | 0.00009084208 |
| 2 | (1,1) | 9.001886 | 20.65525 | 0.0001211228 | 0.0002725262 |
| 4 | (0,0) | 0.5537750 | 0.5537750 | $5.730785\,10^{-11}$ | $5.730785\,10^{-11}$ |

All 29 exact comparisons pass. In particular at $\mu=2048$, $t=1$, $\ell_3=2$, $\ell_4=16$, one has $\kappa(1)<1/80$ but $z=Q(0,3)>1/19$. The code checks $e^{2\kappa(1)}<41/40<e^{2/80}$ and $e^{2z}>19/17>e^{2/19}$. At $n=2$ the rectangular cost for these *same widths* is $0.00006056147108$. The fixed-side repair bounds it by $7/160<1/19$ even though $2n>\ell_3$. No center-sector interpretation for the Gaussian model is used.

The rational check `ledger/evidence/YM-R112r/scale_bounds.py` separately verifies all four coefficients in (1) and the scale inequalities for 3,250 width, cap, and seed combinations, including the small-cap endpoint. Reproduction commands and output digests are in `ledger/evidence/YM-R112r/README.md`.

The weakest inference in the reviewed note is the passage from existence of a fitting scale on a restricted width range to existence for every dyadic pair. Among the inherited physics inputs, the charged-transfer trace identity for the Wilson loop was checked here only for its geometric requirements.

## Not done / not checked

No Lean build or formalization of Lemma 1, the fixed-side recurrence, or the improved coefficient. The Wilson transfer and charged-transfer representation were inspected for shape dependence. Their construction from Haar integration was not independently formalized or numerically simulated. No estimate of the Wilson seed, infinite-volume comparison, additive entropy bound, optimal loss, or matching upper bound on flux free energy was obtained. The other numerical evidence for YM-R107b, its external literature, and the separate November seed constants were outside this replay.
