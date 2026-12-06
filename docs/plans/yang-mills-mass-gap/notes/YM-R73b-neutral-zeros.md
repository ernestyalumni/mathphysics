# YM-R73b. The neutral sector has its own complex pole on the periodic two-square-by-two-square torus

## Result

The exact periodic Z₂ example of R73 already loses its Taylor disk after projection to zero electric flux. On a spatial 2×2 torus with u=1/2, v=2/3 and width-two slabs, let S and D denote the traces for two and four slabs in that sector. Their degrees are 24 and 48 and their greatest common divisor is constant. In the disk |z|<1 they have two and four zeros respectively. The logarithm of S²/D therefore has radius below one, although at the physical point 0<log(S(1)²/D(1))<13×10⁻⁶.

Two disjoint disks of radius 10⁻⁶ distinguish the mechanisms. The neutral double trace has a simple zero near 0.721107+0.567139i where the full double trace is nonzero. The full double trace has a simple zero near 0.716467+0.567534i where each of the four separate sector traces is nonzero. The first is a cancellation inside the neutral sector and the second is a cancellation between sectors. Both survive the respective short/double ratios.

## Labels

**Reproduced.** All polynomial matrix entries are compared exactly between the two representations below. The degree, polynomial gcd, disk counts, simple-zero isolation, nonvanishing and physical inequalities are checked using integer arithmetic. The receipt is ledger/evidence/YM-R73b/neutral.txt relative to the plan directory.

**Conjectured** under the program’s review standard. The derivation identifying the sector blocks with the Wilson transfer and its independent Fourier representation has not been reviewed or kernel-checked.

## Evidence

### Gauge quotient and the four center sectors

The two spatial periods both equal two. Count each of the eight positively oriented periodic links separately. Their 256 configurations have 32 gauge orbits. The two independent center transformations flip all links crossing the respective dual cuts. They commute with the complex marked slab transfer at every z: each plaquette contains an even number of cut links and each end is flipped on the same links. They act freely on the 32 orbits since the two spatial Wilson loops distinguish their four translations. Each character η of this center group has an eight-dimensional subspace. Here the neutral sector means η=(0,0). It contains magnetic plaquette excitations as well as the leading state.

Write R for eight representatives modulo both gauge and center transformations. In the electric-flux sector with character χ_η the reduced kernel from x to y in R is Σ_g χ_η(g) T(x,gy), where T is the gauge-orbit slab matrix and g ranges over the four center shifts. There is no further division by four: the transfer sum over the four translated endpoints is already part of its action on a function satisfying f(gy)=χ_η(g)f(y). The four blocks together give the original periodic trace. The calculation reuses the gauge-orbit slab kernel and disk-count routine in mathphysics@020cc19:Rust/exact-transfer/examples/ym_r73_slab_zeros.rs (functions z2_slab and count_in_disk). Its unreduced link measure is probability Haar, and both copies carry identical marked slab data as in YM-R71.

### Independent Fourier representation

The scalar mark z multiplies each individual electric or magnetic activity. In one width-two slab let x and y be the spatial link endpoints and put s_e=x_e y_e. Each edge has one midpoint U_e. At fixed endpoints the midpoint increments b_e=x_e U_e are independent and have means u(1+s_e)/(1+u²s_e). This follows by multiplying the two one-step weights (1+ub_e)(1+ub_es_e). In particular the mean vanishes for disagreeing endpoints.

For a face p set F_p equal to its flux at x. Its marked magnetic factor is

    1 + zvF_p + z(vF_p+v²) ∏_{e∈∂p} b_e.

Expand the product over faces by choosing the last term on a face set S. Only edges of the mod-two boundary ∂S carry a midpoint increment. For an outgoing electric cycle b, the character of y splits into that of x and the endpoint differences s. On each edge average the factor (1+zu²s_e) against uniform s_e, its b-character and, when present, the conditional midpoint mean. The resulting product is

    H_b(S) = [u(1+zu²)/(1+u²)]^{|∂S|} (zu²)^{|b∖∂S|}.

Expanding the remaining F_p factors selects a face set A. In the matrix element from cycle a to cycle b, integration over x requires ∂A=a⊕b. A solution exists exactly within the same homology sector. On the two-dimensional torus it then has two fillings, A and its complement. For each S the local factors multiplying H_b(S), with rows recording A and columns recording S, form the matrix

    M = [[1,zv²],[zv,zv]].

Sum the product of these factors first over the two fillings, then over S. For the present u,v, 20⁸9⁴ clears the denominators of every slab entry. The Fourier formula also gives an efficient evaluation for other sizes at width two: transform the array H_b by the tensor product of one M per face and add complementary entries. No larger-area zero certificate is used here.

To compare the kernels, the code applies the 8×8 Walsh character transform to each gauge-orbit sector block. Its inverse is the transpose divided by eight. It compares every transformed entry with the independent face sum at the thirteen distinct integers z=0,…,12. The degree of a slab entry is at most 8+4=12, so these comparisons verify equality of all four sector matrix polynomials over the rationals.

### Exact certificates

The short polynomial S is the trace of the squared slab matrix and D is the trace of its fourth power. In the neutral sector S(0)=D(0)=1 after restoring the per-slab normalization. Reducing the primitive integer coefficients modulo 2⁶¹−1 gives gcd degree zero with the required leading-degree check. Gauss’s lemma then excludes shared factors over the rationals. At z=1 direct rational comparison gives 1<S(1)²/D(1)<1+13×10⁻⁶.

The following counts use Schur–Cohn with exact integer coefficients and rational disk substitutions. All four recursions for each polynomial finish without a boundary-zero degeneracy.

| Center | Radius | Neutral S | Neutral D |
|---|---:|---:|---:|
| 0 | 1 | 2 | 4 |
| 3/4 | 1/2 | 0 | 0 |
| 3/4 | 3/5 | 0 | 2 |
| 3/4 | 5/8 | 2 | 2 |

For the fine isolation disks, write c=(x+iy)/10⁶ and radius r=10⁻⁶. The code constructs the Gaussian-integer coefficients q_j of 10^{6d}P(c+rX), where d is the polynomial degree. For j=0 or 1 it checks

    max(|Re q_j|,|Im q_j|) > Σ_{k≠j} (|Re q_k|+|Im q_k|).

On |X|=1 the chosen monomial therefore strictly dominates the rest; Rouché’s theorem gives exactly j zeros with multiplicity inside. At (x,y)=(721107,567139) the neutral D has one zero and the neutral S and full double trace each have none. At (716467,567534) the full double trace has one zero, while the full short trace and each of the four separate double traces have none. The reflected disks follow from real coefficients.

From Rust/exact-transfer with BUILD pointing to an existing scratch build directory, replay

    cargo build --release --offline --example ym_r73_slab_zeros --target-dir "$BUILD"
    "$BUILD/release/examples/ym_r73_slab_zeros" neutral > "$BUILD/neutral.txt"
    cmp "$BUILD/neutral.txt" ../../docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R73b/neutral.txt

The same source at d858425 was built offline on two independent machines, with rustc 1.97.1 and 1.91.1 respectively. Both outputs matched the committed receipt byte for byte. Its SHA-256 is `0e9541158db9a6fbd806c83578df5577e131936be7290aa0317a702efea66ecd`.

## Not done / not checked

This is a fixed Z₂ spatial torus with the particular R71/R73 marking. A nonreal zero inside the Taylor disk about the electric reference is compatible with a zero-free neighborhood of the physical interval [0,1]. The calculation provides no shrinking-distance lower bound, growing-volume result, continuous SU(2) seed, or continuum mass gap. The four-sector and face-expansion arguments remain available for independent review.
