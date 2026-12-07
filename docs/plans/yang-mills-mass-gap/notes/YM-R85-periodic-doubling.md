# YM-R85. Orthogonal period doubling and the two-dimensional SU(2) seed threshold

## Result

On a fully periodic Wilson lattice, the change of temporal purity cost when a spatial period is doubled is also a change of spatial purity cost when the temporal period is doubled, with the same subtraction of two copies. Both expressions use the same four partition functions at one coupling. The mixed change can have either sign in one isotropic four-dimensional finite gauge model. This precludes a sign rule derived solely from locality, positive Wilson weights and transfer positivity in both directions.

The periodic two-dimensional SU(2) heat-kernel control reaches the full seed cost $1/45$ at a unique area parameter strictly between $2.99274749$ and $2.99274750$, in the convention $t=N/\beta$ for Wilson area $N$. Positive-series bounds include every representation. In four-dimensional SU(2), a quantitative comparison of the two transverse costs along the actual tuning is still needed.

## Labels

- **Conjectured** in the program's proof-status vocabulary. The mixed identity, the character-tail bounds, the continuum limit in two dimensions, and the geometric interpretation below have paper derivations. No Lean declaration is claimed.
- **Reproduced.** The exact rational sign witnesses in section 2 were obtained by two independent algorithms. The heat-kernel bracket and the finite Wilson rows in section 3 were enclosed by Arb. The independent input check is reported with the calculation files.

## Evidence

### 1. What spatial doubling requires on a periodic box

Use normalized Haar on every link and the same plaquette weight on every torus. Fix spectator lengths and coupling. Define $F(a,b)=\log Z(a,b)$, where $a$ is the time period and $b$ the first space period. With a positive temporal transfer, $Z(a,b)=\operatorname{Tr} T_b^a$ in the gauge-invariant Hilbert space, with a consistent normalization. Choose $H_t(a,b)=2F(a,b)-F(2a,b)$ and $H_s(a,b)=2F(a,b)-F(a,2b)$. Positivity of the eigenvalues implies $H_t,H_s\ge0$. Direct expansion gives

$$
D(a,b)=H_t(a,2b)-2H_t(a,b)=H_s(2a,b)-2H_s(a,b)
      =2F(2a,b)+2F(a,2b)-F(2a,2b)-4F(a,b).
$$

Adding any common multiple of the four-volume to $F$ leaves this identity and $D$ invariant. Both exchanges change periods of an already periodic system. No open boundaries, independent face laws or choice of a center-flux sector enters the formula. Exchanging the two directions is allowed for an isotropic action. The algebra of the four partition functions also holds for anisotropic weights if their direction labels are kept fixed. If bare coupling changes between boxes, the proof at fixed coupling first has to be supplemented with the free-energy increments along that tuning.

For example, at fixed coupling a desired periodic gluing inequality $H_t(a,2b)\le 2(1+\eta)H_t(a,b)$ is equivalent to $H_s(2a,b)-2H_s(a,b)\le 2\eta H_t(a,b)$. It is an exact transverse target, including the seam and all flux sectors. Positivity gives the weaker sufficient input $H_s(2a,b)\le2\eta H_t(a,b)$ when the right side is small. Neither transverse estimate follows from an isolated bound $H_t(a,b)\le1/45$.

### 2. Exact opposite signs at the same bare coupling

Take the periodic four-dimensional ℤ₂ Wilson theory with extents $(a,b,1,1)$, normalized counting measure on each link and one plaquette for each site and each unordered pair of axes. Give an aligned plaquette weight $s=e^{2\beta}$ and a negative plaquette weight one. The difference from the symmetric Wilson convention is a bulk factor. Write $N=ab$. The plaquettes in the $(1,2)$ plane give the two-dimensional torus gauge action. For each collapsed axis $k=3,4$ its link is a site spin. In an $ik$ plaquette the two $i$-links cancel, leaving the product of neighboring $k$-spins. The $(3,4)$ plaquette is identically positive. Thus there are two independent periodic nearest-neighbor Ising models in the two distinguished directions; single-site loops and parallel edges retain their multiplicities.

Let $S(a,b;s)=\sum_{\sigma}s^{\#\text{agreeing positive-direction bonds}}$. In the two-dimensional gauge part the plaquette signs are uniform subject to their product being $+1$, including the one-cell torus. This follows from solving along a dual spanning tree, leaving one relation and equal fiber sizes. Its Haar-normalized partition is $((s+1)^N+(s-1)^N)/2^N$. Consequently

$$
Z(a,b,1,1)=(s/8)^N\big[(s+1)^N+(s-1)^N\big]S(a,b;s)^2.
$$

In the preregistered cases $a,b\in\{1,2\}$ the sign is negative at every one of the five tested couplings. An exploratory extension to longer temporal periods changed the sign. At $s=2$, independently enumerated exact ratios are

| Base lengths $(a,b)$ | $\exp D(a,b)$ | Sign of $D$ |
| --- | --- | --- |
| $(1,1)$ | $244140625/653948032$ | negative |
| $(4,1)$ | $9253205091591405073531492594280157043047348149761/8286701933061754589171113504473151688035743448072$ | positive |

The first check uses integer row transfers for the two Ising factors. The second enumerates even subgraphs of the periodic spin graph in a fundamental cycle basis and performs a direct all-link sum of the six Wilson plaquette orientations for every box in the witness with at most four sites. The largest witness term, on the $8\times2\times1\times1$ torus, was checked by the two factorized algorithms. Wilson reflection positivity at $s>1$ follows from the strictly positive even and odd character coefficients of its one-plaquette weight. The counterexample applies to a proposed theorem about arbitrary compact Wilson groups and boxes. A separate argument could still establish a sign or tolerance for four-dimensional SU(2) at specified aspects or along its running coupling.

### 3. A finite-to-continuum calibration with every representation included

On a separate two-dimensional periodic SU(2) Wilson lattice with normalized Haar and weight $e^{\beta\operatorname{Re}\operatorname{Tr}U/2}$, successive link integrations give the torus partition, up to a common factor per plaquette,

$$
Z_N(\beta)=\sum_{d=1}^{\infty}r_d(\beta)^N,\qquad r_d=I_d(\beta)/I_1(\beta).
$$

The sine character formula with eigenangle $\theta$ gives coefficient $2dI_d(\beta)/\beta$ of the dimension-(d) character. Each convolution divides by $d$, and the torus has zero Euler characteristic, leaving multiplicity one. In forming $2\log Z_N-\log Z_{2N}$ hold $\beta$ fixed. At $N/\beta=t>0$ the limit is $H(t)=2\log Z(t)-\log Z(2t)$, where $Z(t)=\sum_{d\ge1}e^{-t(d^2-1)/2}$.

Here are bounds for exchanging the limit and the representation sum. The Fourier integral for $I_d$ localizes near zero. With $y=\sqrt{\beta}\theta$, the Gaussian averages of the quadratic cosine term and quartic action term give $I_d(\beta)=e^{\beta}(2\pi\beta)^{-1/2}[1+(1-4d^2)/(8\beta)+O_d(\beta^{-2})]$ for fixed $d$. For instance, restrict first to $|y|\le\beta^{1/12}$; outside it the bound $1-\cos\theta\ge2\theta^2/\pi^2$ makes the error smaller than any inverse power, and inside it the integrated Taylor remainders are bounded by Gaussian polynomial moments. Therefore $r_d^N\to e^{-t(d^2-1)/2}$.

For a uniform majorant, $e^{-\beta}I_j(\beta)$ is the probability that two independent Poisson variables of mean $\beta/2$ differ by $j$. The Poisson probability sequence and its reflection are log-concave and have interval support. Each of their Toeplitz kernels has nonnegative minors of size two, by the ordering of consecutive ratios. Multiplication of the kernels preserves this property by the two-row Cauchy–Binet identity, first truncating the summation index and then taking the positive limit. Hence $I_j$ is log-concave in $j$, and $r_d^N\le q^{d-1}$ for $q=r_2^N$. Since $q\to e^{-3t/2}<1$, a single geometric majorant works eventually. After retaining $1\le d\le D_0$, a finite-(N) omitted-tail bound is $q^{D_0}/(1-q)$ whenever $q<1$. The same bound for the limit uses $q=e^{-3t/2}$.

With $E_d=(d^2-1)/2$, $H'(t)=2(\langle E\rangle_{2t}-\langle E\rangle_t)<0$, since $d\langle E\rangle_t/dt=-\operatorname{Var}_t E<0$. At infinity $Z\to1$; at zero comparison of the Gaussian sum with its integral gives $Z(t)\sim\sqrt{\pi/(2t)}$ and $H(t)\to\infty$. There is exactly one threshold. The certified residual $H(t)-1/45$ at 2.99274749 exceeds $3.24095\,10^{-10}$; at 2.99274750 it is below $-5.79267\,10^{-12}$. At fixed $t=3$, for example, the finite Wilson cost at $N=8$ is approximately 0.01216344, at $N=2048$ it is 0.02191261, and the limiting cost is 0.02198424. The complete enclosure grid uses 28 representations and 192-bit ball operations.

### Reproduction

Run these commands from `ledger/evidence/YM-R85/`, with a writable temporary build directory:

```sh
cargo run --locked --offline --target-dir "$BUILD/target" > "$BUILD/signs.txt"
c++ -O2 -std=c++17 -Wall -Wextra -pedantic calibrate.cpp -o "$BUILD/calibrate" -lflint-arb -lflint
"$BUILD/calibrate" > "$BUILD/calibration.txt"
python3 independent.py > "$BUILD/independent.txt"
```

The matching outputs are `signs.txt`, `calibration.txt` and `independent.txt`. The exact sign calculation uses Rust. The certified analytic-function evaluator uses the installed Arb C interface via C++.

## Not done / not checked

No four-dimensional SU(2) seed, control of its mixed difference, uniform tuning bound, or continuum mass estimate has been obtained. The two-dimensional threshold uses its own area convention. The finite-group counterexamples have unit spectator lengths. They do not settle a fixed-aspect four-dimensional large-volume sign. The quoted precision is uncertainty in the two-dimensional evaluation, with no interpretation as uncertainty in four-dimensional physics.

## Resume here

Test the transverse doubling tolerance on fully nondegenerate boxes, retaining a positive normalized transfer and all sectors. An independent cross-family review should verify both the volume normalization and the scope of the finite-group witness.
