# An all-representation Wilson seed in two dimensions and a transverse-multiplicity test

**Conjectured application to comparison strategies; a finite-volume paper proof in the models specified below, pending independent review. Reproduced numerical enclosures.** In two-dimensional SU(2) Wilson theory one can prove a short-side cost below 1/80 along an entire continuum scaling sequence. A four-dimensional anisotropic model made of uncoupled two-dimensional sheets has a calculable multiplicity penalty. The first change when all omitted orientations are restored is evaluated at fixed volume in [R17](YM-R17-transverse-response.md). Control at isotropic coupling remains open.

## A uniform estimate for a single sheet

Take a periodic rectangle with spatial extent 2n and temporal extent n. Write A=2n² for its plaquette count and double only time when forming the cost κ. In the torus character expansion the common leading weight factors out. With β>0, d=2j+1 running over all positive integers, and a_d=I_d(β)/I₁(β), set H(A)=Σ_{d≥1} a_dᴬ. Then

    exp(−κ) = H(2A)/H(A)²,      a₁=1.

This is the torus formula with no extra d² degeneracy. Each spatial-circle representation contributes once. The shifted-action normalization and the leading representation factor cancel because the number of plaquettes doubles. [Repository character formula](../../../../Rust/lattice-gauge/src/character.rs).

For k≥1 write rₖ=Iₖ₊₁(β)/Iₖ(β). Under the probability density proportional to exp(βx)(1−x²)^(k−1/2) on [−1,1], rₖ is the mean of x. For example, expand the exponential and integrate even powers using the beta integral: the normalizer is a β-independent constant times β⁻ᵏ Iₖ(β). Logarithmic differentiation of the positive Bessel series gives this mean identity. The variance is strictly positive. Integrating the derivative of exp(βx)(1−x²)^(k+1/2) gives β E(1−x²)=(2k+1)rₖ. Hence rₖ²+(2k+1)rₖ/β<1, or

    0 < rₖ < exp[−asinh((k+1/2)/β)] ≤ exp[−asinh(3/(2β))].

Put q=exp[−A asinh(3/(2β))]. The product of the first d−1 ratios gives a_dᴬ≤q^(d−1). It follows that H(A)≤1/(1−q), and H(2A)≥1 gives κ≤−2log(1−q)≤2q/(1−q).

For β≥3/2 and n²≥3β, use asinh(x)≥x/√2 at 0≤x≤1 to get A asinh(3/(2β))≥9/√2>6. Since exp(3)>16 by the Taylor polynomial through degree four, q<1/256. Thus κ<2/255<1/80 for all these cutoffs. For instance choose n to be the next even integer at or above √(3β). In the two-dimensional Wilson convention β=4/(g²a²), n a is then bounded above and below in units of 1/g as β→∞. This is a seed estimate for the complete finite-circle trace at bounded physical size in that two-dimensional scaling.

## A lower bound and the stack of sheets

For k=1 set t=1−x. The law of t is obtained from Gamma(shape 3/2, rate β) by multiplying the density by h(t)=√max(2−t,0) and normalizing. This weight is decreasing. With T and T′ independent and identically distributed, (T−T′)(h(T)−h(T′))≤0, so E[Th(T)]≤E[T]E[h(T)]. Consequently r₁≥1−3/(2β).

Now keep only the plaquettes in one spatial direction and the time direction on a four-dimensional periodic box with transverse geometry (2n)³. The other two spatial coordinates label (2n)² disjoint active sheets. Unused links have unit integral with normalized Haar measure, and each active link belongs to just one sheet. Therefore each partition function is the corresponding two-dimensional partition function raised to (2n)² and

    κ_stack = (2n)² κ_sheet.

The product identity follows on the original gauge-field integral and thus accounts for its finite-box constraints. For β≥3, log(1−3/(2β))≥−3/β. If n²/β≤B then a₂ᴬ≥exp(−6B). The largest normalized probability is p₁=1/H(A), so purity Σp_d²≤p₁. It follows that κ_sheet≥log(1+exp(−6B)). Along the fixed two-dimensional physical-area scaling the uncoupled stack consequently fails the seed as n grows, even when every sheet passes.

The scaling qualification changes the answer. If 3n²/(√2β)−2log n→+∞ with β≥3/2, the geometric upper estimate gives κ_stack→0. This includes β of order log n as in four-dimensional logarithmic running. The decoupled model has different dynamics from isotropic four-dimensional Yang–Mills; deciding the normalized ratio after the transverse plaquettes are restored requires a separate estimate.

## Where the multiplicity starts to matter

Suppose x=n²/β→∞ and n²/β²→0. Sandwich r₁ between 1−3/(2β) and exp[−asinh(3/(2β))]. Taylor expansion with these remainder conditions yields a₂ᴬ=exp(−3x)(1+o(1)); q has the same asymptotic. The geometric bound on d≥3 gives a total tail O(q²), and H(2A)=1+O(q²). Expanding the logarithms now gives

    κ_stack = 8 n² exp(−3n²/β)(1+o(1)).

In particular on a sequence with 3n²/β−2log n→c, κ_stack→8 exp(−c). The limiting threshold 1/80 occurs at c=log 640; equality of limits alone does not settle any finite-cutoff inequality. A proof that estimates many almost independent pieces one at a time must control their total cost. A pointwise bound on an absolute partition function after dropping plaquettes does not provide the sign of the change in log Z(2n)−2log Z(n).

**Reproduced.** Using outward-rounded positive Bessel series, explicit labels through d=12, and the geometric upper bound for the rest, at n=4,8,16,32,64 and β=n²/3 the single-sheet κ runs from 0.0001071 to 0.0002460. The corresponding stack costs are 0.006853, 0.051059, 0.239697, 0.997602 and 4.030089. The stack crosses the threshold between the first two sampled sizes. [Calculation](../ledger/evidence/YM-R16/check_sheet.py) · [Enclosures](../ledger/evidence/YM-R16/sheet-controls.tsv) · [Frozen grid](../ledger/evidence/YM-R16/sheet-design.md).
