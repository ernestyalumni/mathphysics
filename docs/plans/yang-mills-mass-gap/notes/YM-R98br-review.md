# YM-R98br. Independent review of YM-R98b (necessary time-column response)

Reviewed object: YM-R98b at commit `21e8657`, note `notes/YM-R98b-necessary-column-response.md` (cited below as "R98b" with line numbers at that commit), evidence `ledger/evidence/YM-R98b/`. Reviewer: Claude Opus 5.5. The author is Codex, so this is a cross-family review. Cited packets were read at the same commit: `notes/YM-R98-time-columns-hamiltonian.md` ("R98") and `notes/YM-R96-temporal-gauge-cylinder.md` ("R96").

## Result

**Verdict: accept with changes.** I found no mathematical error. Every step of the main chain holds as written, and each decisive number is reproduced by an independent exact-interval computation that uses different methods. The changes are about provenance, the order of sections, two quantifiers, and one strengthening (findings 1 to 7).

1. **Legality.** The exhibited exterior is a legal input for the comparison it defeats. It differs from its partner in exactly one spatial-link–time coordinate and puts the field $\pm\beta_s\mathbf 1$ at time zero and zero field at every other time. I verified this in exact Hurwitz-quaternion arithmetic on periodic slices of side $L=3,4,5,6$, using a different canceling triple and the full slice action. As it must, the construction fails at $L=2$ (ten distinct neighbors). The same holds in the bulk limit of long strips with fixed pins. *Verified* (numerical, exact); the deduction is *conjectured*.
2. **Numbers.** Writing $\beta^*$ for the point where the isotropic row equals one, the review checker gives $\beta^*\in[0.1798081093298,\,0.1798081093305]$, which lies inside the author's bracket $[0.179808108,0.179808110]$. It also gives $J(3,3)\in[40.484290544434,\,40.484290544435]$ (above 40.48), the $W_1$ crossing in $[0.2886128598014,\,0.2886128598027]$, and $J(bh,B/h)\to 64bB/(3\pi)$ at four values of $b$ as $h\to0$. *Verified.*
3. **Strongest surviving statement** (*conjectured*, as a paper proof). Consider the temporal-gauge auxiliary strip model of R96 with couplings $\beta_s,\beta_t>0$ on a periodic spatial cube of side $L\ge3$. Let $C$ be the matrix of worst-case single-coordinate total-variation influences, measured at each time coordinate, for heat-bath updates of whole spatial-link columns. Then for each $\varepsilon>0$ and every sufficiently long strip, each bulk row of $C$ is at least $J(\beta_s,\beta_t)-\varepsilon$, with
   $J=\frac{48}{\pi}\sum_{d\ \mathrm{even}}(-1)^{d/2-1}\frac{d^2}{d^2-1}\alpha_d(\beta_s)\frac{1+\alpha_d(\beta_t)}{1-\alpha_d(\beta_t)}$, where $\alpha_d=I_d/I_1$.
   Along the isotropic line $J(\beta,\beta)$ is continuous and strictly increasing, and it equals one only at $\beta^*$. Strengthening (finding 3): for $J>1$ and long strips, the spectral radius of $C$ exceeds one. Hence *no* positive space–time weight and no positive supersolution yields a contraction. This holds for $\beta>\beta^*$ isotropically, and for $bB>3\pi/64$ once $h$ is small enough.
4. **Class of methods.** The obstruction applies exactly to comparisons that combine all of the following: (a) variables of the temporal-gauge auxiliary model; (b) one site per spatial-link column (single columns or single links, updated as units); (c) mismatch bookkept per time coordinate in total variation; (d) entries that are suprema over exteriors (deterministic Dobrushin-type telescoping); (e) a criterion that implies spectral radius below one. It does *not* apply to comparisons over blocks of several columns, to averaged or annealed influences that use the law of the exterior, to gauge-invariant or projected variables, to cluster or polymer expansions, to metrics other than the two treated, or to statements about the mass gap. The rate that the obstruction propagates is that of the gauge-variant single-link excitation, $3/(2B)$, not the physical rate of at least $6/B$.
5. **What it does not give.** Like every packet in this group, it is a fixed-coupling, fixed-mesh statement about a method. It neither proves nor refutes a mass gap at any coupling, and it does not reach the tuned trajectory. In the continuous-time scaling it leaves open the interval $1/384\le bB<3\pi/64$ (a factor $56.55$) for methods of this class.

## Labels

- Legality of the exterior on periodic slices $L=3..6$ and the failure at $L=2$: **verified** (exact Hurwitz arithmetic, `ledger/evidence/YM-R98br/check.txt` section (J)).
- Character formula for $c_n$ at $n=0$ (exact coefficient identity through $s^{82}$) and $n=1$ (closed convolution formula, four parameter points): **verified**.
- Isotropic crossing bracket, $J(3,3)>40.48$, $W_1$ crossing, the samples of strict monotonicity, convergence to $64bB/(3\pi)$: **verified** (the two author programs were replayed identically, and the review checker reproduces the values by different methods).
- Deduction "row $\ge J-\varepsilon$ for every coordinatewise worst-case comparison", the strict monotonicity proof, the limit $64bB/(3\pi)$ as a theorem, and the $W_1$ entry bound: **conjectured** (paper proofs, rederived in this review without error).
- Spectral-radius strengthening (finding 3): **conjectured** (paper argument in this review; window sizes in check (I) are *verified* numbers for the bulk entries).
- Any statement about the physical mass gap or the tuned trajectory: none is made, and none follows.

## Evidence

### Replay of the committed evidence

From `ledger/evidence/YM-R98b`, one thread, `nice -n 19`, under the shared CPU lock:

~~~sh
python3 column_susceptibility.py > <private>/row_replay.txt          # 0.8 s
diff <private>/row_replay.txt row.txt                                 # no output
OPENBLAS_NUM_THREADS=1 python3 column_direct.py > <private>/direct_replay.txt
diff <private>/direct_replay.txt direct.txt                           # no output
~~~

Both outputs are byte-identical to the committed files; copies are in `ledger/evidence/YM-R98br/replay-row.txt` and `replay-direct.txt`. I also read the certificate line by line. The Bessel tails bound $t_{24}+t_{25}+\dots$ by $t_{23}\rho/(1-\rho)$. The arctangent partial sums end on a negative term, and the next term gives the upper end. The character sum stops at $d=12$ on a negative term, and the next upper term is added. Each interval end uses the monotone direction of each factor. All of this is correct.

### Independent check (Rust, exact rationals)

`ledger/evidence/YM-R98br/` (crate `ym-r98br-check`, dependencies `num-bigint 0.4.6`, `num-rational 0.4.2`, `num-traits 0.2.19`, standard library otherwise):

~~~sh
CARGO_TARGET_DIR=<private>/target cargo build --offline -j 1 --release   # 4 s
<private>/target/release/r98br_check > check.txt                         # 30 s, one thread
~~~

Methods that differ from the author's:

- **Bessel ratios.** These use the backward continued fraction $r_j=x/(2j+x\,r_{j+1})$ for $r_j=I_j/I_{j-1}$, which follows from $I_{j-1}-I_{j+1}=(2j/x)I_j$. It starts at depth $D=\max(j_{\max},3x)+40$ from the termwise series bound $0<r_{D+1}\le x/(2(D+1))$. The map is decreasing, so interval ends propagate crosswise. Every step is intersected with $r_j\le x/(2j)$ and rounded outward to $2^{-320}$.
- **Character tail.** The tail beyond $d_{\max}$ is bounded absolutely, using $\alpha_d(s)\le\alpha_{d_{\max}}(s)q^{d-d_{\max}}$ with $q=s/(2(d_{\max}+1))$, $d^2/(d^2-1)\le4/3$ and $\alpha_d(t)\le\alpha_2(t)$. No alternating-series argument is used.
- **The constant $\pi$** comes from $4\arctan\frac12+4\arctan\frac13$.
- **$c_0$ by an exact identity.** Using the Haar density $\frac2\pi\sqrt{1-x^2}$ of $x=\tau(U)$ and the Beta integral $\int_0^1x^{2m+1}\sqrt{1-x^2}\,dx=m!\,2^m/(2m+3)!!$,
  $$c_0=\frac{4}{\pi Z(s)}\sum_{m\ge0}\frac{s^{2m+1}}{(2m+1)!!\,(2m+3)!!}=\frac{\mathbf L_1(s)}{I_1(s)} .$$
  Equating coefficients of $s^{2m+2}$ in $\pi c_0 I_1(s)$ with the character series gives
  $$\frac{2}{(2m+1)!!(2m+3)!!}=4\sum_{d=2,4,\ldots}^{2m+2}\frac{(-1)^{d/2-1}d^2}{(d^2-1)\,2^{2m+2}(m+1-d/2)!\,(m+1+d/2)!}.$$
  The check verifies this exactly for $m=0,\ldots,40$.
- **$c_1$ by the closed convolution density.** Since $k_s(v)k_t(v^{-1}u)\propto e^{v\cdot(s\mathbf 1+tu)}$, one has $(k_s*k_t)(u)=Z(|s\mathbf 1+tu|)/(Z(s)Z(t))$ with $|s\mathbf 1+tu|^2=s^2+t^2+2st\,\tau(u)$. The power series of $Z$ and the same Beta integrals then give $c_1$ as a double series with no character expansion. For the tail, $|P_j|\le2(s+t)^{2j}$.
- **The lattice check.** It uses its own orientation code on $(\mathbb Z/L)^3$ and Hurwitz units, with nonidentity background links everywhere. The canceling triple is $1+\tfrac12(-1+i+j+k)+\tfrac12(-1-i-j-k)=0$. The staple field is compared, for all 24 units at the target link, with the full slice action $\sum_p\tau(U_p)$ computed in the standard orientation.

Decisive output: verbatim lines of `check.txt`, a selection; the full file is committed.

~~~text
== (A) c_0 identity L_1/I_1 = character series: exact for the coefficients of s^2 .. s^82 (41 coefficients)
s=9/50 t=9/50: c_0 characters [0.076250306440360, 0.076250306440361] Beta [0.076250306440360, 0.076250306440361] | c_1 characters [0.003428488602883, 0.003428488602884] closed [0.003428488602883, 0.003428488602884]
s=3/1 t=3/1: c_0 characters [0.859168952232956, 0.859168952232957] Beta [0.859168952232956, 0.859168952232957] | c_1 characters [0.538377270962117, 0.538377270962118] closed [0.538377270962117, 0.538377270962118]
beta=9/50: J [1.001159179318, 1.001159179319]
beta=3/1: J [40.484290544434, 40.484290544435]
== (D) isotropic crossing J = 1 in [0.1798081093298, 0.1798081093305]
    contained in the author's bracket [0.179808108, 0.179808110]: yes
== (E) W1 linear-readout isotropic crossing in [0.2886128598014, 0.2886128598027]
== (F) J(beta,beta) strictly increasing on beta = 0.05, 0.10, ..., 3.00: true
b=3/20 limit [1.018591, 1.018592]: h=1/10 J [0.971423, 0.971424] h=1/100 J [1.013530, 1.013531] h=1/1000 J [1.018082, 1.018083] h=1/10000 J [1.018540, 1.018541]
    necessary bB < 3 pi/64 = [0.147262155, 0.147262156]; sufficient (YM-R98) bB < 1/384 = 0.002604166..; ratio 56.5487
beta_t=100/1 ell=606 beta_s=1/38784: max_n c_n/(tanh(beta_s) delta^floor(n/ell)) = 0.4244; J [0.017421, 0.017422] <= 12 tanh(beta_s) sum delta^.. = 0.403973 <= 48 beta_s ell/(1-2 delta) = 0.877049
beta=181/1000: K = Some(13); c_0 [0.076672308, 0.076672309] c_1 [0.003466584, 0.003466585]
beta=19/100: K = Some(2); c_0 [0.080469111, 0.080469112] c_1 [0.003818838, 0.003818839]
L=2: plaquettes containing e = 4, distinct neighbor links = 10  -> construction not available (negative control)
L=3: plaquettes containing e = 4, distinct neighbor links = 12  -> 24 signed edits: field exactly +-1 at time 0, 0 elsewhere; one differing link-time coordinate in a 9-time strip; slice action identity for 24 units; 576 readout equalities
~~~

The lines for $L=4,5,6$ are identical to the line for $L=3$ apart from the value of $L$.

All nine $J$ values at the author's sample points agree with `row.txt` to every printed digit. At $\beta=3$ the author's lower end, 40.484290529, is looser by $1.5\cdot10^{-8}$ because of the alternating remainder at $d\le12$; this is harmless.

### Rederivation of the main chain

| step | statement (R98b line) | status |
|---|---|---|
| S1 | Column conditional: a free SU(2) chain with kernel $\propto e^{\beta_t u\cdot v}$ and site factor $e^{u\cdot h_j}$, $h_j=\beta_s\sum_i\overline{V_i}$ (l. 17; R96 §1, R98 §1) | holds as written, since $\tau(UV)=\mathrm{Re}(UV)=U\cdot\overline V$ |
| S2 | Staples $(\pm1,1,\omega,\bar\omega)$ at time 0 and $(+1,+1,-1,-1)$ elsewhere, set independently, with one coordinate changed (l. 19) | holds; it needs $L\ge3$ (the note's $L\ge4$ is safe); see (J) |
| S3 | Long strips with fixed equal pins converge to the stationary chain tilted at 0; essential suprema are attained by continuity (l. 21) | holds: $\Vert k^{*n}-1\Vert_\infty\le\sum_{d\ge2}d^2\alpha_d^n\to0$ |
| S4 | $p_+-p_-=2K^n f$ with $f=\sinh(\beta_s\tau)/Z$; the sign of $K^nf$ is that of $\tau$; TV $=\langle\operatorname{sgn}\tau,K^nf\rangle=\mathbb E\operatorname{sgn}\tau(VW_1\cdots W_n)$ (l. 25–26) | holds; $R(u)=-\bar u$ is orthogonal, $x\cdot y-x\cdot Ry=2x_0y_0\ge0$ on the hemisphere |
| S5 | $c_n=\frac4\pi\sum(-1)^{d/2-1}\frac{d^2}{d^2-1}\alpha_d(\beta_s)\alpha_d(\beta_t)^{\lvert n\rvert}$ (l. 28–34) | holds. The tilt coefficient is $(I_{d-1}-I_{d+1})/Z=d\alpha_d$; $\int\operatorname{sgn}(\cos\theta)\chi_d\,dU=\frac1\pi\int_0^\pi\operatorname{sgn}(\cos\theta)[\cos(d-1)\theta-\cos(d+1)\theta]d\theta=\frac{4d(-1)^{d/2-1}}{\pi(d^2-1)}$; $\chi_d*\chi_{d'}=\delta_{dd'}\chi_d/d$. Checked by (A), (B) |
| S6 | $J=12\sum_n c_n$ in closed form (l. 36–41) | holds; the exchange of sums is justified by absolute convergence |
| S7 | Every coupling has mismatch at least the TV of the marginals, so each entry is at least $c_n-\eta(M)$ and the row at least $J-\varepsilon$, independently of the block length (l. 36, 43) | holds, with the quantifier of finding 4 |
| S8 | Monotonicity in each coupling and strict increase of the $n=0$ term (l. 45) | holds; one implicit step (finding 6) |
| S9 | Rational crossing certificate (l. 65) | holds; replayed and independently reproduced |
| S10 | Cone bounds $\frac{4}{3\pi}\alpha_2^{\lvert n\rvert}\beta_s/Z\le c_n\le\frac{4}{3\pi}\alpha_2^{\lvert n\rvert}\sinh\beta_s/Z$; limit $64bB/(3\pi)$ (l. 49–54) | holds: $\sinh$ is convex on $[0,1]$, $K\tau=\alpha_2\tau$, $\int\lvert\tau\rvert=4/(3\pi)$, $I_2/I_1(x)=1-\frac{3}{2x}+O(x^{-2})$, so $12\cdot\frac{4}{3\pi}\cdot bh\cdot\frac{4B}{3h}=\frac{64bB}{3\pi}$ |
| S11 | $W_1$ entry at least $\beta_sr^{\lvert n\rvert}/4$, row $3\beta_s(1+r)/(1-r)\to4bB$ (l. 74) | holds at first order: $\frac{d}{dt}\mathbb E[u_1(n)]=\mp\beta_s\operatorname{Cov}_0(u_1(0),u_1(n))=\mp\beta_s r^{\lvert n\rvert}/4$; $r=I_2/I_1=\mathbb E_\beta\tau$ because $I_0/I_1=2/\beta+r$ |
| S12 | Zero-coupling energies $3/(2B)$ (one link, $d=2$) and at least $6/B$ (physical) (l. 76) | holds for $L\ge4$. A gauge-invariant spin network has no vertex of degree one, so it contains a cycle, whose length is 4 or a winding length $L$ |

### Attacks attempted

- **Small sizes.** At $L=2$ the twelve neighbors collapse to ten and the construction is unavailable; at $L=3$ it works. Short strips: the row is only $\ge J-\varepsilon$ for $M\ge M(\varepsilon)$, but R98 needs $M\to\infty$.
- **Ends of the window.** $J(\beta,\beta)\to0$ as $\beta\to0$; at the crossing only "no uniform margin" follows. In continuous time, $J(h)$ approaches $64bB/(3\pi)$ *from below* at all four tested $b$. At $b=3/20$, just above $3\pi/64$, one finds $J=0.9714<1$ at $h=1/10$ but $J>1$ for $h\le1/100$ (finding 5).
- **Quantifiers.** The entries are separate suprema, which is exactly what deterministic telescoping requires: its intermediate exteriors are arbitrary hybrids. This is legitimate.
- **Constants quoted from other packets.** The temporal-gauge transfer (R96 l. 15–21) and $\alpha_d=I_d/I_1$ (R98 l. 19) match. $bB<1/384$ (R98 l. 7, 55) matches. $a=\tanh\beta_s$, $\delta<0.072430$ and $R<0.877049$ (R98 l. 33–41) were recomputed: $\delta=0.072429$, $48\beta_s\ell/(1-2\delta)=0.877049$. The normalization of $H_0$ (R98 l. 57–61) gives $3/(2B)$ for $d=2$.
- **Falsification test of R98 by R98b.** If both packets are correct, R98's coupling entry $\tanh(\beta_s)\delta^{\lfloor n/\ell\rfloor}$ must dominate the exact $c_n$. Section (H) checks this at R98's boundary $\beta_s\ell=1/64$ for $\beta_t\in\{0.1,1,10,100\}$ and $0\le n\le4\ell$. The largest ratio is $0.4244\approx4/(3\pi)$. It sits at $n=0$, because total variation contracts under the kernel, so $c_n$ is nonincreasing in $n$. No violation was found. The unweighted R98 row bound, 0.377 to 0.404, exceeds $J$ (0.011 to 0.017) by a factor of about 25 to 35.

### Findings

1. **Unsupported provenance** (R98b l. 11 and l. 76). The labels say "independently rederived in the cross-family review" and "Independent review verified the total-variation formulas …". No review note, commit or tracker entry is cited, and no review of YM-R98b exists in the repository at the pin (searched by file name and commit message). By the PI rule of December 8, a review counts only if it replays the evidence or rederives the result. *Change:* cite this review (YM-R98br) or delete both sentences. The paper deductions remain *conjectured*.
2. **Section order** (R98b l. 67–76). The $W_1$ subsection and the zero-coupling paragraph come after "Not done / not checked", outside the order of protocol §5. The $W_1$ result appears neither in Result nor in Labels, and its bracket $[0.288612859,0.288612860]$ (`row.txt` l. 12) is not stated in the note. *Change:* move both into Evidence, and add one Result sentence and one label.
3. **Strengthening available** (R98b l. 43, "Any positive time weight at least one"). On the bulk times of a long strip, $C$ dominates entrywise $A_{12}\otimes T$, where $A_{12}$ is the adjacency of the twelve-regular column graph (Perron root 12) and $T_{ts}=c_{\lvert t-s\rvert}-\eta$. The uniform-vector Rayleigh quotient of a window of length $K$ gives $\rho(C)\ge12\sum_{\lvert n\rvert<K}(1-\lvert n\rvert/K)c_n-12K\eta\to J$. By Collatz–Wielandt, if $\rho(C)\ge1$ then no positive vector $w$ satisfies $Cw\le(1-\varepsilon)w$. For irreducible $C$, no positive supersolution $B\ge CB+b$ with $b\gneq0$ exists. Row and column ($\ell^\infty$ and $\ell^1$) criteria are covered alike, because the dominating matrix is symmetric. Section (I) gives explicit window lengths in the bulk limit: $K=13$ at $\beta=0.181$, $K=2$ at $0.19$, $K=1$ at $\beta\ge1$. *Suggested addition;* it is not an error.
4. **Quantifier of "bounded below by $J$"** (R98b l. 36, 43). On a strip of length $M$ each entry is at least $c_n-\eta(M)$, with $\eta\to0$ uniformly in the pins. The precise statement is "row $\ge J-\varepsilon$ for all sufficiently long strips". *Change:* wording only.
5. **Continuous-time direction** (R98b l. 54). The failure for $bB>3\pi/64$ holds for all sufficiently small $h$, not for every $h$. Section (G) shows convergence from below. *Change:* add "for all sufficiently small $h$".
6. **Implicit step in the monotonicity proof** (R98b l. 45). The proof needs $g(w)=\mathbb E\operatorname{sgn}\tau(wY)$, with $Y$ the central product of the other factors, to be a function of $\tau(w)$ alone. It is, because $Y$ has a class density, so $g$ is a class function. Only then is the derivative a covariance of two nondecreasing functions of one real variable. *Change:* add one sentence.
7. **Scope in the Result** (R98b l. 5). "Large worst-case response in the isotropic SU(2) Wilson theory" should say "in the temporal-gauge auxiliary variables of YM-R96, with a frozen exterior", and the Result should list the class of item 4 above. R98b l. 43 and l. 74 already concede the class partially. Also state numerically the gap "substantial intermediate interval" (l. 7): $1/384\le bB<3\pi/64=0.14726$, a factor $56.55$.

## Not done / not checked

- No Lean formalization; all deductions remain paper proofs.
- I did not verify the claim at R98b l. 76 that "the separate YM-R103 paper argument studies the positive magnetic coupling perturbation". YM-R103 is outside this packet.
- I did not prove the asymptotic $I_2/I_1(x)=1-3/(2x)+O(x^{-2})$ here; it is quoted from standard Bessel asymptotics (from memory, unverified as a citation). It is, however, confirmed numerically by section (G) to six digits at $h=10^{-4}$.
- The $W_1$ crossing was reproduced, but the $W_1$ obstruction was checked only at first order, as the note states it. I did not check other metrics or averaged criteria.
- Whether a method of this class can reach any isotropic coupling above $1/448$ (R98's isotropic range) is open.

## Questions for the PI

1. Should the spectral-radius strengthening (finding 3) be added to YM-R98b by its author, or recorded only here?
2. The obstruction propagates the gauge-variant rate $3/(2B)$ against the physical $6/B$. Is a comparison in projected (gauge-invariant) column variables planned? It is the natural method outside the class covered here.
