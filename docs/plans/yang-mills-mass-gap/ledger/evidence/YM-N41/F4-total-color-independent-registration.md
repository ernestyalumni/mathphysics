# N41F4 cap-one independent total-color map and reduced-pair reconstruction

This pre-data independent exact checker follows the mathematical F4 pins ecda6a58b and d03a3626c and both independently checked F1 E0 normalizations. It imports only the independent closed-binomial F1 basis source at dd6d0f497 and does not read the primary total-color implementation. No new H generation, physical moment acquisition, GPU, or sampled chart values.

## Stage A. Full exact map and synthetic metric controls

At rim cap one generate all 125 raw three-ancestor entry keys, original order \(n_1,p_1,q_1,n_2,p_2,q_2,n_3,p_3,q_3\). Total keys use twice-spin labels \(n_1,n_2,n_3,r_1,r_2,r_3,\ell,R,A\) with even colors and \(A=0,\ldots,R\). Generate direct closed-binomial embedding columns and normalized weighted duals, first for the local color change C/t and B·t, then the intermediate and final total-color couplings. Exact forward expresses each raw function as a linear combination of total-color functions. Inverse expresses each total-color function in the raw function basis.

Write forward.csv and inverse.csv, sorted strictly by combined raw and total keys, shared header

    n1,p1,q1,n2,p2,q2,n3,p3,q3,tn1,tn2,tn3,r1,r2,r3,ell,R,A,num,den

Omit only exact zeros and use canonical exact real rational components. Both reader outputs must agree bytewise, including the key convention. Require that both complete exact matrix compositions are identity, each entry preserves the total magnetic grading, zero-weight multiplicities are (15,21,8,1), full dimension 125, and all 125 coupled function values transform under a noncentral simultaneous conjugation by the actual spin-R matrix. Use the fixed rational quaternion triple Q,P,V and rotation P in the independent source. This tests the supplied total basis function convention without measuring H.

Derive the actual spin-R bilinear function column I and its coefficient dual J from `column(R,R,0,0)` and the averaged metric. The center pair matrix element of the projector must be 1/(R+1) for R=0,2,4,6. For nonzero R, the pair at positions (0,0) has no invariant component. The spin-one metric mutation using a Euclidean dual rather than the coefficient metric changes the opposite-pair ratio. For a synthetic positive center coefficient of one in a fixed nontrivial total color, independently expand the full invariant pair via the opposite-weight coefficient-dual factors and compare its complete invariant Fourier coefficients to the weighted center-product projection with factor R+1. Require a nonzero matching polynomial, and detect deletion of the factor. An antisymmetric tensor of different magnetic weights must have nonzero raw coefficient entries but zero invariant product polynomial, with nonzero total pair weight before contraction. These are synthetic exact controls for the pre-multiplication statement and formula (5).

One niced desktop CPU under fresh sample/claim/release, bounded 180 s wall and 512 MiB virtual memory, after both map sources freeze and PI dispatch:

    python3 -B f4_independent_total_color.py maps NEW_DIR

No primary output is read. The sparse map count is not guessed. Preserve failures.

## Stage B. Independent dual reconstruction of the sealed reduced pair outputs

Only after the primary physical cap-one reduced coefficient tables seal, read its exact reduced-mean.csv with header

    n1,n2,n3,r1,r2,r3,ell,R,A,re_num,re_den,im_num,im_den

and reduced-pairs.csv with header

    moment,l_n1,l_n2,l_n3,l_r1,l_r2,l_r3,l_ell,l_R,l_A,r_n1,r_n2,r_n3,r_r1,r_r2,r_r3,r_ell,r_R,r_A,re_num,re_den,im_num,im_den

Means have all 15 R=0 lexicographic multiplicity keys. Pair entries have all 731 ordered same-R central pair keys for each of Z,U,V,U0,V0, including zeros, in moment order then R then left/right lexicographic order. Require canonical rational parts and complete ordered coverage.

Using no primary pair fusion or total-color code, reconstruct every final Fourier coefficient twice. The first reconstruction uses the full coefficient singlet ratio \(J_B/J_{R/2}=(-1)^{B-R/2}\binom{R}{R/2}/\binom{R}{B}\), then the independent inverse map to ordinary ancestor entries. The second reconstruction uses only the central product multiplied by R+1 and the inverse map. In both cases fuse matrix-entry pairs by the independent direct-binomial embedding and weighted dual, then perform the exact three-local-color singlet extraction. Apply the same independent inverse and local-color singlet extraction to the mean. This is an exact algebraic comparison on the supplied reduced pairs, not a second generation of them from physical H.

Require the two independent Fourier reconstructions to be identical, every Fourier key admissible, mean cutoff and nonzero highest pair-spin control. Emit all 594 entries in F2 schema

    j1,j2,j3,R1,R2,R3,moment,re_num,re_den,im_num,im_den

including zero components. Compare this sealed file to the corresponding primary full-metric.csv, central-project.csv and old-pair.csv files and the earlier sealed F2 known-target regression. Require all bytes and canonical fields agree. The primary complete raw-pair matrix reconstruction and direct prior six-moment comparison remain separate checks of the physical reduced coefficient generation.

One independent nice-19 desktop CPU, 300 s wall and 512 MiB virtual-memory cap, fresh resource sample and claim/release after the primary reduced output seals and PI dispatch:

    python3 -B f4_independent_total_color.py reconstruct REDUCED_DIR NEW_FOURIER_CSV

Retain any failed checks and partial files. No retry without prospective amendment. A pass would confirm the exact total-color metric and both reduced-pair Fourier reconstruction formulas at the cap-one physical coefficient table. It would not establish cap-two open basis generation, complete cap-two uniform signs, higher-spin tail control or a continuum gap.
