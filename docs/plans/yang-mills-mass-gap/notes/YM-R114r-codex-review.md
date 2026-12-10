# YM-R114r. Independent review of the area-law extensions

## Result

**Reject YM-R114 as stated.** Its first theorem and its signed corollary are false for the positive weighted sums in its Result. For ordinary sector traces, the class requested by the packet and used for the Wilson application, both conclusions hold. At fixed total seed cost the optimal oriented numerator is $\operatorname{arcosh}(1/(e^\kappa-1))$, strictly larger than the proposed $\alpha(\kappa)$.

The transverse monotonicity and square inequalities fail inside the trace class. One of the draft's witnesses is outside that class. Its proposed off-grid comparison also fails, by an unbounded factor.

The two November calculations and the model-independent upper-bound obstruction stand. The proof about dropping the sign requires a fixed-cost construction.

Under the $1/80$ Wilson seed, the combined plane estimate retains $c=\log(100)/128$ throughout the union of rectangles specified in §6, with arbitrary integer plane sides.

## Labels

The paper arguments below, including the corrected conditional Wilson statement, carry the program label **conjectured** pending kernel or named human acceptance. **Kernel-checked** refers to the existing abstract declarations named below. The Wilson transfer identifications and the input from YM-R118 are **source-claims** in this review. The five archived outputs and the exact finite comparisons below are **reproduced**. All six binaries gave identical outputs on a second build with integer overflow checks. Inputs, method and receipts are in `ledger/evidence/YM-R114r/`. A finite comparison provides evidence only for its specified boxes.

## Evidence and findings

Paths below are relative to the Yang–Mills plan directory. The reviewed text is `notes/YM-R114-area-law-extensions.md` at `0e06aaa`. The independent derivation was recorded before opening its proof, in `ledger/evidence/YM-R114r/independent-derivation.md`. The packet is `tasks/YM-R114.md`.

| Severity | Finding | Repair |
|---|---|---|
| Fatal for the stated class | Lines 7–36 admit a fractional spectral weight. Lines 91–111 use the entropy identity and the top-eigenvalue lower bound for counting multiplicities. A counterexample satisfies both seed comparisons and the global sign. | Require ordinary nonnegative trace-class spectra in both sectors on each slice, with finite positive traces. Use §1. |
| Substantive | The surface model with $D=13/10$ at lines 270–278 has a nonintegral multiplicity. The factor $\ell/L$ proposed at lines 280–284 can fail even for ordinary traces on all four axes. | Use $R=2,D=3$ for the decrease. Remove the proposed universal comparison in view of §3. |
| Substantive | Lines 234–250 keep the seed ratio fixed to the stated precision while varying the doubled partition function. This varies $\kappa$, so it does not refute an arbitrary $C(n,\kappa)$. | Keep the total seed cost exactly fixed and use integer multiplicity, as in §2. |
| Minor | The transverse Result calls the exponential sum $F$ where the calculation uses $Z=e^F$. The sample in §6 uses real $e^{200}$, and the raw extra term at the doubled anchor is $e^{-2M-120}$. The exponent $-2M-136$ applies after division by the vacuum weight. | Specify the logarithm, the multiplicity and the normalization. |
| Minor | The gas costs printed equal at six decimals in §5 differ by $2\log(1+e^{-16})-\log(1+e^{-32})$. The loss of tiny corrections to $V$ in §10 is floating-point cancellation. The assertion in line 421 that constant $U$ implies zero vacuum cost is false. | Distinguish rounded values, retain the logarithmic comparison at large $V$, and delete the zero-cost assertion. |
| Minor | In §10(b), $n<2tr$ is justified for $A>1/\theta$. For the other branch the selected scale is $n=t$. | Attach the strict inequality to the former case. |

### 1. The oriented bound and its sharp constant (paper proof)

Fix the transverse sides. For $e=0,1$, suppose $A_e(x,y)>0$ is symmetric under $x\leftrightarrow y$. At fixed other side it is $\sum_i\lambda_i^s$ in the varying side $s$, with a single summable nonnegative spectrum for all positive integer $s$, eigenvalues listed with their multiplicities. Put $F_e=\log A_e$, $H_e=F_e/(xy)$, $U=F_0-F_1$, $Z=A_0+A_1$. Let $B=(n,2n)$, $d=2n^2$, $D_1(x,y)=(2x,y)$, $p_i(F)=2F-F\circ D_i$. Write $h=p_1(F_0;B)$ and $\kappa=p_1(\log Z;B)$. Assume $0<\kappa\le1/19$, $h\le\kappa$ and $U(B)\ge v_0(\kappa)$ where $\eta=e^\kappa-1$ and $v_0(\kappa)=\log(2/\eta)-\log(1+\eta^2)$. The proposed numerator is $\alpha(\kappa)=v_0(\kappa)-5\kappa-(29/25)\kappa^2$. The vacuum satisfies the conditional $29/50$ contraction of `TwoDir`. For ordinary traces this is `YMFormal.doubling_cost_sharp`, `formal/YMFormal/ShortSide.lean:49`. Only the positive sign of $U(B)$ is needed once the exact total cost is used.

Hölder gives log-convexity in each side. A second property of counting multiplicities is essential. For $s'\ge s$, normalize $\sum_i\lambda_i^s$ to one by scaling the eigenvalues. Each normalized eigenvalue is at most one, so its $s'$-power is at most its $s$-power. Restoring the scale gives $A(s')^{1/s'}\le A(s)^{1/s}$. Thus $H_e$ is nonincreasing in each coordinate, and $p_i(F_e)\ge0$. The argument includes summable infinite spectra and zero eigenvalues.

Apply `YMR107.area_law_at` to $F_0$ and the identically zero log partition function, with $k=0$, $q=12h/5$ and $v=F_0(B)$. Both satisfy `TwoDir`, $0\le h\le1/19$, and $q\le12/95$. On the dilated rectangles $B_j=2^jB$ this gives
$$H_0(B_j)\ge [F_0(B)-(17/25)h]/d.$$
For any finite $(x,y)$ choose $j$ so that $B_j$ dominates it in both coordinates. Then $H_0(x,y)\ge H_0(B_j)$. If $(x,y)\ge B$ coordinatewise, also $H_1(x,y)\le H_1(B)$. Subtraction yields the seed-dependent estimate
$$\frac{U(x,y)}{xy}\ \ge\ \frac{U(B)-(17/25)h}{d}.\tag{A}$$
Exchange gives the same assertion when $(y,x)\ge B$. This argument uses monotonicity of each normalized sector separately. The ratio itself need not have that monotonicity. The cited declaration, including its hypotheses, is at `ledger/evidence/YM-R107/TwoDirectionAt.lean:269`. Its use with the actual seed floor in place of $v_0$ is important for §6.

For the optimal bound in terms of $\kappa$ alone, put $p=e^{-\kappa}$, $\eta=e^\kappa-1$, $r=A_1(B)/A_0(B)<1$. The sector-one square trace satisfies $A_1(D_1 B)\le A_1(B)^2$. The total seed identity gives
$$1\ge e^{-h}\ge D(r):=p(1+r)^2-r^2.$$
Consequently $2r\le\eta(1+r^2)$ and $r\le r_*:=\eta/(1+\sqrt{1-\eta^2})$. Here $0<\eta<1$, and $r_*$ is the smaller root. Since $D(r)>0$ on $[0,r_*]$,
$$U(B)-\tfrac{17}{25}h\ge-\log r+\tfrac{17}{25}\log D(r).$$
The function on the right decreases there for $r>0$, since $D-rD'=p+(1-p)r^2>0$ and $17/25<1$. At $r_*$ one has $D(r_*)=1$. Hence
$$U(x,y)\ge\frac{-\log r_*}{2n^2}\,xy.\tag{B}$$
The pair $A_0=1$, $A_1(x,y)=r_*^{xy/d}$ has exactly the prescribed $\kappa$, $h=0$ and equality on every box. The seed floor follows from $2r_*=\eta(1+r_*^2)$ and $r_*\le\eta$. This proves sharpness over ordinary traces for every allowed $\kappa$. The sharp numerator decreases to approximately $3.610424$ at $1/19$. Already (A) gives $v_0-(17/25)\kappa>\alpha$ on both cones.

**Comparison with the draft.** For genuine traces its two successive one-side comparisons are valid. The nonnegative vacuum costs, the exchange identity and the same-side contraction give $B'=2\kappa+(29/50)\kappa^2$ and $r_0=\kappa+(29/100)\kappa^2$. The loss in the second comparison is bounded by $r_0+3B'/2=4\kappa+(29/25)\kappa^2$, in addition to $\kappa$ from the first. At lines 141–156 the proof drops the negative term $-B'$ in the bound at the dyadic endpoint before adding the interpolation error. This is already a loss within that argument. Thus the arithmetic of $\alpha$ is right. Differentiating $v_0$ gives $-(1+\eta)(1/\eta+2\eta/(1+\eta^2))<0$. The scalar certificate gives $\alpha(1/19)>333/100$. The proof applies to the intended traces after stating the counting property and, for Wilson, allowing summable spectra.

For the weighted sums actually stated, the weakest step is the equality at line 93. For $w_i=c_i\lambda_i^s/A(s)$ on the nonzero eigenvalues,
$$sf'(s)-f(s)=\sum_i w_i\log w_i-\sum_i w_i\log c_i.$$
The omitted term can change the sign. Also $f(s)-s\log\lambda_{\max}$ can be negative, and a doubling cost can be negative. Log-convexity alone survives.

**Exact counterexample to the Result.** Take $n=2$, $A_0=1+2^{-xy}$, $A_1=2^{-12}$. Both are positive symmetric weighted sums. The vacuum is an ordinary two-eigenvalue trace and obeys the contraction everywhere. Directly,
$$e^\kappa=5638923/5593856,\quad e^h=257^2/65537,\quad r=1/4112.$$
Cross multiplication gives $0<\eta<1/19$, $h\le\kappa$, $2r<\eta(1+\eta^2)$. Thus both comparisons hold and $0<\rho<1$ globally. Yet $U(5,11)<13\log2<13$, whereas even the signed uniform lower bound there is $(333/200)(55/4)-333/50>16$. More generally $U$ is bounded. Without the global sign, even a finite lower bound at this box can fail uniformly in the weighted class. To see this, add $M^{xy-24}$ to $A_1$. At both seed boxes this tends to zero, preserving the strict seed inequalities for large $M$, while $A_1(5,11)\to\infty$.

### 2. The signed quadrant and the fixed-cost quantifier

For ordinary traces, (B) also proves the draft's weaker pure bound on the two cones. The complement inside $x,y\ge n$ has $xy<4n^2$. There $U\ge0$ suffices to subtract $2\alpha$ from the proposed area term. The same split gives the constants $333/200$ and $333/50$. A non-strict sign on the complement suffices.

The §6 family proves failure for a model-independent additive constant at fixed $n$. Its seed cost drifts, however small the drift. The following repair fixes both $n$ and $\kappa$. Set $d=2n^2$, $K=33/32$, $b=1/1024$. For each positive integer $N$ take
$$A_0=1,\qquad A_1(x,y)=a^{xy/d}+N(b/N)^{xy/d}.$$
Choose $0<a<1/32$ so that $(1+a+b)^2/(1+a^2+b^2/N)=K$. Existence follows from continuity because the quotient at zero is at most $(1+b)^2<K$ and at $1/32$ it is at least $(1+1/32)^2/(1+1/32^2+b^2)>K$. These are ordinary traces, $h=0$, $r=a+b<1$, and $\kappa=\log K<1/19$. The trace inequality gives $2r\le\eta(1+r^2)$, hence the draft's floor. At $(n,n)$ the second term in $A_1$ is $\sqrt{Nb}$. Therefore $U(n,n)\to-\infty$ at exactly the same $(n,\kappa)$. This proves the claimed quantifier, even with an arbitrary finite area coefficient fixed at that $(n,\kappa)$.

### 3. Transverse sides

Use the notation $F=\log Z$, $p_i=2F-F\circ D_i$. The hypotheses in question concern $Z$ on every positive integer box, with a single spectrum as the chosen side varies. Genuine traces give nonnegative costs, same-side monotonicity (M) by log-convexity, and the same-side estimates (S) and (W). All three models below are permutation invariant.

**Increase and failure of the square bound.** In the gas $Z=\prod_j(1+u^{x_j})^{V/x_j}$, $V=\prod x_j$, fix direction $i$. Its own factor is a binomial trace with integer multiplicities, and the other factors together are one eigenvalue to the power $x_i$. Thus its product is an ordinary trace. Cancellation gives $p_1=x_2x_3x_4\log[(1+u^{x_1})^2/(1+u^{2x_1})]>0$. Doubling a transverse side doubles $p_1$. For $0<p_1<2$ this exceeds $p_1^2$ (such costs occur as $u\downarrow0$). The gas attains the factor $\ell/L$ exactly. This addresses the particular multiplicative inequality in the Result.

**Decrease and the defect in the witness.** For $Z=R^V+2\sum_{i<j}D^{x_ix_j}$, fix the other sides at $(1,1,1)$. The resulting sequence is $R^s+6D^s+6D$. At $D=13/10$, the coefficient of the eigenvalue one is $39/5$. An ordinary trace requires an integer multiplicity. Successively taking the largest exponential growth rate and its coefficient recovers the nonzero eigenvalues and multiplicities uniquely (or use a Vandermonde matrix for finite spectra). Thus the numerical decrease is a genuine observation about a weighted sum only. With $R=2,D=3$, the terms independent of the varying side have integer coefficients on eigenvalue one, and all other summands have integer multiplicities. On the very same boxes the exact check gives $e^{p_1(2,4,2,4)}>e^{p_1(2,4,3,4)}>1$. For a second witness take $Z=1+u^V$. The function $\log[(1+q)^2/(1+q^2)]$ increases for $0<q<1$ and $q=u^V$ decreases as the transverse length grows. This settles both directions of monotonicity in the ordinary trace class.

**The comparison proposed in §7 is false in that class.** For an integer $K\ge2$ set $Z(x)=\sum_{i=1}^4 K^{V/x_i}$. Along axis $j$, the $i=j$ term is an integer multiplicity on eigenvalue one. Each $i\ne j$ contributes one eigenvalue $K^{V/(x_ix_j)}$. These are ordinary finite positive diagonal traces, so all the trace estimates above apply. Put $P(l)=p_1(2,4,l,4)$, with $t=1$, $L=2$, $\ell=3$. Direct evaluation gives
$$
e^{P(2)}=\frac{(2K^{32}+2K^{16})^2}{K^{64}+3K^{32}}<5,\qquad
e^{P(3)}=\frac{(K^{48}+K^{32}+2K^{24})^2}{K^{64}+3K^{48}}\ge K^{32}/4 .
$$
Already $K=2$ gives $2P(3)>3P(2)$. As $K$ increases, no finite multiplier depending only on these side lengths bounds $P(3)$ by $P(2)$. The same exact inequality holds at $(n,2n,l,d)=(4,8,l,8)$ for $K=2$, where $0<e^{P(2)}-1<2^{-126}$ (here $P$ denotes the cost on this second pair). A small cost at the dyadic comparison box alone does not suffice.

These comparisons do not assume a small **cube seed** at $t$. They refute the structural interpolation proposed at lines 280–284. Whether a different estimate exploiting that seed controls *all* intermediate transverse widths remains open here. One valid estimate retains a second cost. If $X$ has transverse side $j$ of length $L$, and $X_\ell$ replaces it by $L\le\ell\le2L$, trace-norm monotonicity applied to $F(X_\ell)$ at $L$ and to $F(D_1X_\ell)$ at $2L$ gives
$$p_1(X_\ell)\le (\ell/L)\,[p_1(X)+p_j(D_1X)/2].$$
Controlling this additional cost would require a separate argument.

### 4. The two thresholds

The definitions are `formal/YMFormal/Purity.lean:30` (sum counting eigenvalues), `Doubling.lean:36` (log cost), `Rectangle.lean:346` (coordinate cost), and `ShortSide.lean:207` (short box). The latter three file names are in the same formal directory. In `ledger/evidence/YM-R112/SeedAllWidths.lean:69`, `Hyp` consists of symmetry, nonnegative first cost, (M) and (S). The enlargement lemmas at lines 147–179 use exchange at two equal sides. The frozen step at line 193 and `seed_all_widths` at line 343 use the $1/80$ hypothesis and the factor 40. The one-side growth lemmas at lines 107 and 124 need no smallness. See also `CostGrowth.lean`, `YMR112.cost_growth`.

Write $f(E)=2E+29E^2/50$. At $E=1/m$, successive exact numerators and denominators follow by $(a,b)\mapsto(100ab+29a^2,50b^2)$ with cancellation. This gives

| $m$ | $f^2(1/m)$ | $f^3(1/m)$ | Terminal interval |
|---|---:|---:|---|
| $80$ | $258797480389/5120000000000$ | $134446617898983150348148309/1310720000000000000000000000$ | $0.1025<f^3<0.1026<1/9$ |
| $45$ | $46450968389/512578125000$ | $2443548109590789502904309/13136816711425781250000000$ | $1/9<0.1860<f^3<0.1861<3/16$ |

At $1/80$, $(29/50)(8.22)^2<40$ and $8.22/80<1/9$. At $1/45$, the second image remains below $1/9$, so the third enlargement is allowed. The resulting *upper estimate* exceeds $1/9$. The final same-side doubling cannot use (S) on this information. No actual cost has been shown to exceed $1/9$, and this computation excludes no other proof using (S).

For $E\le1/45$, the successive majorants are $b_iE$, with $b_0=1$, $b_1=2013/1000$, $b_2=408/100$, $b_3=838/100$. Cross multiplication at $E=1/45$ gives $f(b_iE)/E=4529/2250,\ 1019556989/250000000,\ 654262/78125$, respectively, each below the next $b_{i+1}$. The quotients increase with $E$ and the zero case is immediate. One has $b_2/45<1/9$, $b_3/45<3/16$, and $(5/8)b_3^2=175561/4000<44$. The last contraction (W) follows for any ordinary transfer spectrum from `formal/YMFormal/CollisionSeed.lean:103`, `doubling_cost_three_sixteenths`, via the collision inequality. The constant log function $F=1/8$ has every cost equal to $1/8$, satisfies (S) vacuously and violates (W). This last example concerns scalar assumptions only.

The all-axis seed in `wide_box_short_recurrence` at `CollisionSeed.lean:151` gives the next *fully scaled short box*. Permutation symmetry supplies those axes here. The frozen-width statement still needs its own induction. With $n=2^kt$, $d_j=\min(2n,\ell_j)$ and dyadic $\ell_j\ge2t$, enlarge axis 2 and each transverse axis that has yet to reach its final width. Each such axis starts at $2n$. Exchange and (S) cost at most one application of $f$ apiece. A frozen axis leaves the previous bound intact. Thus the terminal cost is at most $b_3E$ in every case. By (W) the next short cost is at most $44E^2$. Starting from $E=\kappa_0\le1/45$, iteration gives $E_k=(44\kappa_0)^{2^k}/44\le1/45$. The two one-side growth lemmas give exactly the stated product of $\max(1,\ell_j/n-1)$ at the final widths. This is a paper extension of the existing formal results.

For the corollary, let $M$ be that product times $E_k$, $\theta=44\kappa_0$, $A=\Lambda^2/(2t^2)$. If $\Lambda\ge2n$, then $M<2A\theta^{2^k}/(44\cdot4^k)$, so $M<1/22$ when $\theta^{2^k}\le4^k/A$. For $\Lambda<2n$, $M=E_k\le1/45$. For $0<z\le M$ write $c(z)=v_0(z)-(17/25)z$. The tube coefficient is $c(z)/(2n^2)>1.78/n^2$ using $c(1/19)>3.56$. For $A>1/\theta$, $u=\log(1/\theta)$, and $r=\log A/u$, rounding $2^k$ up from $r$ gives $n<2tr$ and coefficient $>0.44u^2/(t^2\log^2 A)$. Rounding $s=2^k$ up from $\max(1,2r)$ gives $M\le e^{-us/2}/22$. The bound $c(z)\ge\log(1/z)$ then gives coefficient $>u/(4t^2s)$, hence $>u^2/(16t^2\log A)$ for $2r\ge1$. These are the tube geometries of YM-R107b. The December threshold $1/19$ is the input to that tube argument, independently of the two recurrence thresholds.

### 5. Upper bounds and their quantifiers

The witness of YM-R114 §11 is legitimate. Fix $n$, $d=2n^2$, and take $A_0=1$, $A_1(x,y)=z^{xy/d}$ with $z=e^{-\delta}$, $\delta\ge4$. These are symmetric rank-one traces and $Z$ is their direct sum. All vacuum costs vanish. At $B$, $r=z$ and $\eta=2z/(1+z^2)$. Thus $z\le\eta$ and $2z=\eta(1+z^2)\le\eta(1+\eta^2)$, verifying (1). The equality $h=0$ gives (2). Moreover $0<\kappa<2e^{-4}<1/19$. Already $U(B)=\delta$ exceeds any prescribed $2c'+C'$. This proves exactly the model-uniform assertion, including constants depending on $n$.

On this witness $\kappa$ varies with $\delta$. There is a stronger obstruction in the same class. Fix $K=33/32$, let $b\downarrow0$ with $b\le1/1024$, and put
$$A_0=1+a^{xy/d},\qquad A_1=b^{xy/d}.$$
Choose $0<a<1/32$ to make $(1+a+b)^2/(1+a^2+b^2)=K$. The endpoint inequalities are the ones in §2 with $N=1$ and $b\le1/1024$ (at $a=1/32$ the bound is uniform in $b$). All multiplicities are one, $r=b/(1+a)<1$, and the total cost is exactly $\log K$. The trace identity gives $e^{-h}\ge p(1+r)^2-r^2\ge p$, with $p=1/K$. The last inequality uses $2p>(1-p)r$. It also gives the seed floor as in §1. Now $U(B)=\log((1+a)/b)\to\infty$. Thus even constants depending on the exact pair $(n,\kappa)$ cannot work uniformly on this class.

There is a distinct reading of question 4 in the original packet. With constants allowed to depend on the *entire model*, an area upper bound always exists for genuine traces. Let $\lambda>0$ be the top eigenvalue for $A_1(2,y)$ in the $y$ slicing, and $M=A_1(1,1)$. Then $A_1(2,y)\ge\lambda^y$ and $A_1(1,y)\le M^y$. In the $x$ slicing the top eigenvalue is at least $A_1(2,y)/A_1(1,y)$, since $\sum\mu_i^2\le(\max\mu_i)\sum\mu_i$. Hence $A_1(x,y)\ge(\lambda/M)^{xy}$. Also $A_0(x,y)\le A_0(1,1)^{xy}$ by the two norm comparisons. Consequently $U(x,y)\le xy\log[A_0(1,1)M/\lambda]$. Section 11 disproves uniformity across models. It exhibits no single model with super-area growth.

### 6. General plane sides under the wide-torus seed (paper proof)

Take periodic $SU(2)$ Wilson theory at a fixed $\beta>0$ with the transfer identifications, plane symmetry and positive sectors of YM-R107b. Assume $p_1(\log Z;t,2t,2t,2t)\le1/80$ at one integer $t\ge1$. The vortex pierces plane $(1,2)$, and $\rho=(Z-Z^v)/(Z+Z^v)$. For $k\ge0$ put
$$n_k=2^{k+3}t,\qquad W_k=n_k^2/t=2^{2k+6}t,\qquad I_k=\{2^jt:1\le j\le2k+6\}.$$
If $a,b\in I_k$, and the positive **integer** plane sides satisfy
$$\min(x_1,x_2)\ge n_k,\qquad \max(x_1,x_2)\ge2n_k,$$
then, on $(x_1,x_2,a,b)$,
$$-\log\rho\ \ge\ \frac{\log100}{128}\,\frac{x_1x_2}{t^2}\ >\ \frac{x_1x_2}{28t^2}.\tag{C}$$
The domain is the union over $k$. Equivalently, take any dyadic $a,b\ge2t$, select the *least* $k\ge0$ with $\max(a,b)\le W_k$, and use the indicated two plane inequalities at that $k$. Thus arbitrarily wide dyadic transverse sides are covered as the plane grows.

**Proof.** Fix the transverse sides. Theorem 2 of YM-R118 gives $U(B)\ge4^k\log100+\log3$ at $B=(n_k,2n_k)$. Its cost estimate (C1) gives the separate input $p_1(\log Z;B)\le1/200$. Step 1 of YM-R107b then gives $0\le h\le1/200$. Apply (A) with this *actual* seed value of $U$, retaining the excess $\log3$ to absorb $(17/25)h$. Since $2n_k^2=128\cdot4^kt^2$, (C) follows. In particular, inserting the cost alone into the function $\alpha$ would discard the area information from YM-R118. The sources are `notes/YM-R107b-seed-implies-tube-area-law.md`, §4, and the second version of `notes/YM-R118-wide-tori-area-law.md`, lines 89–104. The latter was read from its Git blob (receipt below).

**One additional transverse doubling.** Proposition 5 of the same version gives (C) on the slightly larger domain of dyadic $a,b\ge2t$ with $P=\max(1,a/W_k)\max(1,b/W_k)\le2$, under the same plane conditions. Indeed $\rho\le\delta/2\le1.02P\,100^{-4^k}/3$. Write $T=2^{k+3}\ge8$. The cost majorant of YM-R112 at these widths is at most $(2T-1)(T-1)2^{-T}/40\le(15/7)/200<1/19$, using the majorant in (C1) and $(2T-1)/(T-1)\le15/7$. Since $\log(3/2.04)\ge1-2.04/3>17/(25\cdot19)$, (A) again gives (C). Proposition 5 at unrestricted widths contains the transverse factor $P$; it supplies no width-independent coefficient at fixed $k$ by itself. Under the all-axis November seed at $t$, `short_seed_after_five` gives the same conclusions on the specified grid with $32t$ in place of $t$ throughout.

### 7. Replay and exact model tests

All five original programs were built individually and run sequentially. Every stdout matched its archive byte for byte and ended with `ALL CHECKS PASSED`. Commands, digests and output sizes are in `ledger/evidence/YM-R114r/README.md`.

| Program in `ledger/evidence/YM-R114/` | What the replay establishes | Limit |
|---|---|---|
| `area_extend.rs` | Rational Taylor upper bounds certify $\alpha(1/19)>3.33$. Floating-point samples check two sectors on windows, an unsigned core failure, and the stated margins. | Its finite comparisons use tolerances. They cannot establish the weighted entropy identity, global contraction, or the fixed-$\kappa$ quantifier. The printed $e^{200}$ is not an integer multiplicity. |
| `transverse.rs` | Reproduces the gas identity on seven widths, the square violation and the numerical decrease for the reported real $D$. | It samples permutations and nonnegative costs. It performs no reconstruction of the spectrum or check of integer multiplicities. |
| `november_gate.rs` | Exact rational iteration and integer square comparisons at the two endpoints. | A failed upper estimate proves failure of this proof step only. |
| `november_lemma.rs` | Exact terminal majorants and scalar certificates. Sampled gas boxes and a two-mode logarithmic upper estimate pass. | Neither mixed-width induction nor the trace collision inequality is proved by the program. The small signal at $V=64,128$ is lost when added to the large log partition. The number $e^{-128}$ itself is representable. |
| `upper_gap.rs` | Checks the integer exponential lower sum and cubic coefficients, and reproduces sampled seed values. | The sign over an interval and the quantifiers over models and constants come from the paper argument. |

**Independent exact checks.** Write $A=xy$. The first model is two-dimensional $\mathbb Z_2$ on a torus with $\tanh\beta=5/8$. In the plaquette expansion, link summation forces the selected plaquettes to have equal occupation across every link. The empty and full configurations survive, with relative weight $(5/8)^A$; a single twist changes the sign of the full term. Removing common area factors gives the rank-one sector pair. Three further models have different spectra from those sampled in YM-R114.

| Model | Sector weights, up to a common area factor | Trace structure |
|---|---|---|
| Three interacting winding lines on a transverse triangle | Sum $2^{-A(m+j)}$ over the eight binary occupations, split by parity of the number $m$ of occupied sites, with $j$ counting occupied neighboring pairs. | Each configuration contributes one eigenvalue to either slice. |
| Unequal sector spectra | $10^A+4^A+2^A$ and $5^A+2\cdot3^A$ | Three ordinary eigenvalues per sector counting repetitions. |
| Slice-dependent multiplicities | $2^{3A}+2^{A+x+y}$ and $2^{2A}+2^{2x+2y}$ | At fixed $y$ the second terms have multiplicities $2^y$ and $2^{2y}$, respectively. Exchange gives the other slicing. |

All four formulas are symmetric and the direct sums give $Z$. Thus the spectra certify (S) for every side. At each $n=2,3$ the independent program checks the two seed comparisons and $0<e^\kappa-1<1/19$ by integer cross multiplication. Each model has ten oriented test pairs per scale, including $(n,2n+1)$, $(n+1,2n)$, $(n+1,2n+1)$, $(n,7n+1)$ and $(5n+1,2n)$. It checks both sector values after exchange. For the three non-rank-one models it verifies the stronger strict test $\rho(x,y)^d<(\eta/2)^A<r_*^A$. For $\mathbb Z_2$ it verifies the smaller-root equation and $\rho(x,y)^d=r_*^A$. The 80 oriented comparisons and 80 exchanges give 20 sharp equalities and 60 strict inequalities. The same executable certifies the replacement surface example, the two failures of off-grid interpolation, and the fractional-weight seed. All comparisons use integers.

## Not done / not checked

No Lean build or independent kernel replay, four-dimensional Wilson simulation, proof of the physical seed, or claim about a mass gap. The Wilson transfer representations and the proof of YM-R118 were used as predecessors. This packet does not independently review them. The false transverse comparison leaves open a transverse estimate using additional cube-seed information. No infinite-volume conclusion about the flux ratio is drawn.
