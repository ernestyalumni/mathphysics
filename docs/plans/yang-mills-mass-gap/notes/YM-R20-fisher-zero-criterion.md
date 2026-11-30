# A Fisher-zero criterion for reaching the isotropic short-side seed

**Conjectured conditional implication, with a paper derivation.** Here a Fisher zero means a zero of a finite-box partition function in the complex coupling. The condition below concerns each individual box, without assuming any agreement between volumes. It would imply that the isotropic all-state short-side cost tends to zero at logarithmic running. We have no proof of its zero exclusion for four-dimensional SU(2). The two-dimensional control below shows it is a strictly stronger type of requirement than a small real cost.

Fix even n, spatial side 2n, and time side n or 2n. Set the active time–first spatial coupling to a real β comparable to log n. Use the same complex variable z for all five other orientations. Write Z₁(z), Z₂(z) for the two partition functions. A concrete **sufficient hypothesis** is that there is a single a∈(0,1/4] independent of n such that, for each real x∈[0,β], each Zᵢ is zero-free on

    |z−x| < 8a(1+x).

This is a finite-volume complex estimate on the original Wilson integrals at common bare parameters. The conclusion, conditional also on the local moment comparison proved on paper in [R18](YM-R18-anisotropic-window.md), is κ(β,β)→0 for this sequence. For the physical seed one must choose it with bounded n a_lat(β) in an independently specified scale convention. The continuum vacuum limit remains a separate obligation.

## A uniform bound on a disk where zeros are excluded

Let Sᵢ be the sum of omitted face half traces in box i. Their numbers are M₁=5V/2 and M₂=5V, V=16n⁴. For x real the tilted Wilson law is positive, and

    Zᵢ(x+w)/Zᵢ(x) = Eₓ exp(w Sᵢ),       |Sᵢ|≤Mᵢ.

If Zᵢ is zero-free on |w|<R, use the analytic log Lᵢ with Lᵢ(0)=0. Its real part is ≤MᵢR. The map Lᵢ/(2MᵢR−Lᵢ) has modulus ≤1 on that disk and vanishes at zero. Schwarz's lemma gives |Lᵢ(w)|≤2 Mᵢ R |w|/(R−|w|); in particular it is ≤2MᵢR on |w|≤R/2. This step uses zero exclusion. An upper bound on the modulus of the partition function alone is insufficient.

Define f(z) locally by analytic continuation of 2log[Z₁(z)/Z₁(0)]−log[Z₂(z)/Z₂(0)] from the real interval. Local logs normalized on the real axis agree on overlapping disks centered there, since the overlaps are connected and contain a real interval. For x real, integrating the expectations of the bounded Sᵢ gives |f(x)|≤(2M₁+M₂)x. With r(x)=a(1+x), the last disk bound at R=8r(x) therefore gives

    sup_{|z−x|≤4r(x)} |f(z)| ≤ M*,       M* = C V (1+β),

with a fixed numerical C. No lower bound on the real partition function as a function of volume is needed here.

## Small initial data and its propagation

The order-k Taylor coefficient of f at zero is bounded for 1≤k≤K=⌊n/32⌋ by 2^(k+1) (5V)ᵏ δ_K, where δ_K≤exp(−c n²/log n) is the two-geometry cumulant estimate in R18. The constant coefficient is zero. On |z|≤a these k≤K terms total at most δ_K exp[O(n log n)]. For the tail use Cauchy on radius 4a, where the preceding section gives M*. The tail is at most M* 4^(−K−1)/(1−1/4). Hence for large n the initial disk has supremum ε₀≤M* exp(−c₀ n).

From a center x take the next center y=min(β,x+r(x)/2). Its entire radius-r(y) disk lies in the radius-2r(x) disk of x, since r(y)≤(1+a/2)r(x). Apply the three-circles inequality at radii r(x), 2r(x), 4r(x). If the innermost supremum is ε then the middle one is at most √(ε M*). This follows by bounding the subharmonic function log|f| on the annulus by the radial harmonic interpolant of its two boundary bounds. Zeros of f itself cause no difficulty. After J steps,

    |f(β)| ≤ M* (ε₀/M*)^(2^(−J)).
    J ≤ ceil[log(1+β)/log(1+a/2)].

Each full step multiplies 1+x by 1+a/2. Consequently 2^(−J)≥(1/2)(1+β)^(−p), p=log 2/log(1+a/2). The resulting bound C V(1+β) exp[−c n/(1+β)ᵖ] tends to zero when β is comparable to log n. The [decoupled-sheet estimate](YM-R16-sheet-seed.md) gives κ(β,0)→0. On the physical real axis κ(β,β)=κ(β,0)+f(β), which proves the conditional conclusion. The constants can be very weak at accessible volumes.

In fact the sufficient overlap test is J steps with n 2^(−J)/log n→∞ and an outer bound growing polynomially in n. The widening radius above is one explicit way to meet it. Isolated zero-free checks on a few volumes, finitely many nonvanishing real partition values, and a cluster expansion at z=0 conditional on active links establish none of these uniform disks. A feasible falsification would identify a zero of either finite-box function strictly inside a proposed disk. A zero-free *ratio* might allow cancellations that the individual-box hypothesis discards.

## Exact test that the condition can be stronger than the seed

In the two-dimensional Z₂ Wilson torus the irrelevant common normalization cancels, so Z_A(z) is proportional to cosh(z)ᴬ+sinh(z)ᴬ, A=2n². Its rightmost zero with imaginary part π/4 is

    z_A=x_A+iπ/4,       x_A=(1/2)log cot(π/(2A)).

Indeed tanh(z_A)=exp(iπ/A) and hence tanh(z_A)ᴬ=−1. At s_A=x_A−log 2 one has exp(−2s_A)=4 tan(π/(2A)). Using log tanh(s_A)=−2 exp(−2s_A)+O(exp(−6s_A)) gives tanh(s_A)ᴬ→exp(−4π). The exact real cost is 2log(1+w)−log(1+w²) for w=tanh(s_A)ᴬ. Its limit is about 0.000006975, far below 1/80. Yet the distance from s_A to this finite-volume zero is the fixed magnitude of log 2+iπ/4. Every disk of radius proportional to 1+s_A eventually contains that zero. This example tests the logic of the certificate in a different gauge model, not the zeros of isotropic SU(2).

**Reproduced.** All six registered zero checks satisfied the ratio equation to the stated numerical precision; every offset cost was below 1/80. The analytic formulas establish the limits. The disk-count controls also illustrate the loss: with a=1/8 and n=2¹⁶, forty-two steps would leave a very weak finite bound. [Control design](../ledger/evidence/YM-R20/design.md) · [Calculation](../ledger/evidence/YM-R20/check_corridor.py) · [Results](../ledger/evidence/YM-R20/corridor-controls.txt).

**A finite falsifier and its scale.** At any real x, Zᵢ(x+it)/Zᵢ(x) is the characteristic function of Sᵢ. Multiplying by exp(−it EₓSᵢ) and using cos u≥1−u²/2 proves nonvanishing if t² Varₓ(Sᵢ)<2. This is a one-line test if the variance is certified at every real x in the projected disk. A variance extensive in V would give a half-width of order V⁻¹ᐟ², much too small for the overlap argument. Conversely an assumed disk of radius R gives |∂ₓᵏ log Zᵢ(x)|/k! ≤ 2 MᵢR (2/R)ᵏ by the local log bound and Cauchy. A rigorously computed connected cumulant violating that bound rejects the proposed disk. A noisy high-order cumulant is only a diagnostic, and satisfying finitely many of these inequalities never certifies the whole disk.
