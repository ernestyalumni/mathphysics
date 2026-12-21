# N41F1b prospective exact degree-four Fourier-to-invariant chart conversion

F1 verified the complete degree-two (cap-one quadratic moment) symbolic chart conversion in both independent sources, 99×99 logical coefficients and 9801 direct values (final 08b33e64d). The same general radial, solid-harmonic and exact E0 complex-null normalization proof N41F (265baa791) applies to the degree-four basis needed for cap-two quadratic moments. This pure representation task expands that conversion to all 1359 degree-four invariant Fourier basis functions. No physical moment or center H data, no GPU, and no physical ancestor sampling/interpolation.

## Primary source and fixed basis

Use the unchanged invariant_fourier_conversion.py source ebc65e494, now maximum ancestor degree **J=4**. Use the declared E0 averaged symmetric-power forward value basis, local color dual, and exact common singlet dual F_\ell for the full lexicographic keys \((j_1,j_2,j_3,R_1,R_2,R_3)\), \(0\le j_i\le4\), \(R_i=0,2,\ldots,2j_i\) satisfying the triangle rule. There are 1359 such keys. The sparse chart monomials and parity constraints are exactly those of F1, with separate degree now at most four, and orientation power zero or one. All degree, harmonicity, nonzero-normalization and orientation constraints in the primary source must pass.

Output CSV has exactly the earlier F1 header

    j1,j2,j3,R1,R2,R3,a1,a2,a3,p,q,r,omega,re_num,re_den,im_num,im_den

and canonical lex Fourier/monomial order, exact reduced complex rationals, only nonzero components retained. Each Fourier column must be nonempty. Its complete sparse count is unknown in advance. No degree-six or physical coefficient calculation in this registration.

CPU only, one niced desktop CPU, 180 s wall, 512 MiB virtual-memory cap, fresh ym-mon and claim/release. No new run until both the unchanged primary and the independent full Cartesian verification sources are frozen and PI dispatches. Command from the evidence folder:

    python3 -B invariant_fourier_conversion.py 4 NEW_OUTPUT_CSV

Preserve the exact source and table hashes, support count, elapsed/RSS and any failures. No retries or degree extensions without prospective registration.

## Independent exact Cartesian polynomial identity check

An independent source verifies **each** of the 1359 conversion columns as an exact polynomial identity on the three unit quaternion spheres. Do not form a 1359-point physical ancestor interpolation matrix. Use direct rational polynomial expansion of the original symmetric-power matrix entries in real quaternion coordinates \((a,b,c,d)\) for each of the three groups, independently derive/implement the E0 color value dual and E1 common three-color singlet dual, and expand \(F_\ell\) in the twelve coordinate variables. Cache the small local spin/color polynomial expansions, and stream one complete invariant column at a time.

Independently expand the declared sparse invariant monomials into those same coordinates. Use
\[
 p=\vec v_1\cdot\vec v_2,\quad q=\vec v_1\cdot\vec v_3,\quad
 r=\vec v_2\cdot\vec v_3,\quad \omega=\det(\vec v_1,\vec v_2,\vec v_3),
 \qquad \vec v_i=(b_i,c_i,d_i) .
\]
For each group reduce every power \(d_i^{2k+\epsilon}\) with the **same fixed monic relation**
\[
 d_i^2=1-a_i^2-b_i^2-c_i^2,\qquad \epsilon\in\{0,1\},
\]
leaving d exponent zero or one. Apply this coordinate normal form to both direct E0 invariant value and expanded chart polynomial. The substitutions on the three disjoint coordinate groups commute. Equality of the coefficient tables in this normal form is an exact algebraic identity on the product of real unit quaternion spheres; no point-grid inference or floating evaluation is used. Require exact agreement, including real and imaginary components, of the entire normal form for every one of the 1359 Fourier keys. The independent source need not derive a second dense inverse chart matrix; the complete direct polynomial identity check suffices. It must freeze before reading the primary table, and should use independent polynomial and binomial/dual normalization implementations, not the primary invariant-ring harmonic recurrence.

Check complete keys/labels and degree restrictions and preserve an explicit higher-degree radial mutation control: omitting or perturbing the highest a1^4 monomial in the invariant Fourier column with j=(4,0,0), R=(0,0,0) must alter the normal form. Also verify at least one odd-orientation invariant of degree greater than two against the direct Cartesian expansion, and retain the prior normalizations and signed orientation convention. Exact identities in all columns, not a small point sample, are the decision rule.

The independent reader registers its resource bound prospectively. A possible partition is four disjoint complete basis-key index batches [0,340),[340,680),[680,1020),[1020,1359), each one niced CPU with 300 s wall and 512 MiB cap and independent output/release. Cache local polynomial expansions and use streamed column checks rather than retaining all expanded Cartesian columns together. If the independently frozen verification uses a single complete bounded invocation or a different pre-data partition with equivalent full coverage, record that explicit schedule. No incomplete verification is accepted.

This gives direct exact degree-four basis conversion evidence needed after the uniform cap-two Fourier coefficients are acquired. It evaluates neither those coefficients nor a physical moment and proves no physical sign.
