# YM-R68b. First transverse Wilson coefficient of the rectangular defect

## Result

Turn on all five inactive Wilson plaquette orientations of the decoupled four-dimensional Z₂ stack from `YM-R68b-one-block-cover.md`. Give them a common high-temperature variable \(t=\tanh g\), leaving the (0,1) coupling fixed. For the pair \(B=(6,12,12,12)\), \(D=(12,12,12,12)\), the cost \(\kappa(t)=2\log Z_B(t)-\log Z_D(t)\) has zero coefficients at degrees one through three. The fourth coefficient is **positive**. At the previously used active weight \(a=2^{-1/9}\) it is approximately **45.9072309530**. Thus a sufficiently small positive transverse coupling increases the cost on this pair.

## Labels

- **Conjectured** under the program's truth standard. The multivariate coefficient and its sign have the finite-volume paper derivation below.
- **Reproduced.** An exhaustive face-incidence calculation on both four-dimensional boxes identifies every support through degree four that survives the inactive-link integrals. A second finite sum over all links of a \(3\times3\) plane checks the plaquette and winding moments. Evidence is in `ledger/evidence/YM-R68b/transverse-control.txt`.

## Evidence

The earlier SU(2) calculation in `YM-R17-transverse-response.md` derives the positive common-coupling quartic sign, counts connected shapes, and bounds the coefficient at logarithmically running coupling. The present Z₂ control resolves the five orientation variables separately and checks the first small-period exceptions by exact incidence enumeration.

Give every link its own probability-Haar sign. Use a factor \(1+aU_p\) on every (0,1) plaquette, \(0<a<1\), and \(1+t_{ij}U_p\) on each remaining orientation. Every coupling is translation-invariant. Exponential Wilson factors give the same \(\kappa\) because the per-face \(\cosh g_{ij}\) contributions cancel under doubling. Write \(A=L_0L_1\), \(V=\prod_iL_i\), and
\[
 m_A=\frac{a+a^{A-1}}{1+a^A}.
\]
The uncoupled plane has mass \(1+a^A\). Its one-plaquette expectation is \(m_A\): insert the plaquette boundary in the surface expansion and fill it by that face or its complement. The active planes at different transverse positions are independent.

Assume each active side has length at least five, both transverse sides at least two, and their product exceeds four. On any such box X the log partition function through total degree four is
\[
 \log Z_X(\mathbf t)=\log Z_X(0)
    + V\,m_A^2\left(t_{02}^2t_{12}^2+t_{03}^2t_{13}^2\right)
    + O(\|\mathbf t\|^5).
 \tag{1}
\]
The finite partition is a positive polynomial at the origin, so its logarithm is analytic nearby.

**Excluding other surfaces.** Expand the product of the inactive plaquette factors. A chosen set survives the uniform inactive-link integrals precisely when every transverse link occurs an even number of times. Represent the torus as a product of the active and transverse two-tori. A mixed plaquette is an active edge times a transverse edge. A pure (2,3) plaquette is a transverse face at a fixed active vertex.

Project the even-boundary condition to the transverse torus by summing over all active vertices modulo two. Each mixed plaquette contributes two copies of the same transverse edge. The projected pure faces therefore make a closed mod-two surface. Every nonempty closed surface on this connected two-torus uses all its faces, because the membership of the two neighbors of each link must agree. Through degree four the projected surface must be zero. Each used pure face then appears at an even number of distinct active vertices. With exactly two such faces they have the same transverse coordinates. At either active vertex all four boundary edges must be paired, requiring at least four *additional* mixed faces. With four pure faces and no mixed faces, the surface at each active vertex separately must be closed; again its area exceeds four. This excludes every term with a (2,3) factor through degree four.

For the remaining mixed faces, group them by their transverse oriented edge. At each transverse edge, the selected active edges must form a mod-two cycle. The nearest-neighbor active torus has girth four, and any simple four-cycle is an elementary square. Indeed a closed four-step walk lifts to a closed walk in the plane since the periods exceed four, and a square is the only four-edge cycle there. Thus the only possible support through order four is one square times one transverse edge. Its four mixed faces form a tube with an active elementary plaquette boundary on each end. Its expectation is \(m_A^2\). There are V such tubes for each of the two transverse directions. Each face set occurs once in the product expansion. Since all lower-order terms vanish, the same fourth coefficient appears in the logarithm. This proves (1) on paper.

**Directional cost.** Double axis 0. The two volumes are \(V\) and \(2V\), and the active plane areas are \(A\) and \(2A\). The quartic part of \(\kappa\) is
\[
 2V\left(m_A^2-m_{2A}^2\right)
       \left(t_{02}^2t_{12}^2+t_{03}^2t_{13}^2\right).
\]
For \(0<a<1\),
\[
 m_A-m_{2A}=
 \frac{(1-a^2)a^{A-1}(1-a^A)}{(1+a^A)(1+a^{2A})}>0 .
\]
For common \(t\), \(A=72\), \(V=10368\) and \(a=2^{-1/9}\), the coefficient equals
\[
 41472\left[
 \left(a+\frac{a^{-1}-a}{257}\right)^2
 -
 \left(a+\frac{a^{-1}-a}{65537}\right)^2
 \right].
\]
The fourth derivative at zero is 24 times this number. The coefficient also applies to the expansion in ordinary common Wilson coupling \(g\), since \(\tanh g=g+O(g^3)\).

**Independent enumeration.** The checker starts from an inactive face at the origin in each of the five orientations. It computes the parity of the incident links, chooses one unpaid transverse link, and extends by each possible incident face until the boundary is paid or the degree exceeds four. This covers every minimal parity-even support since an unpaid link must be paired. A nonminimal even support separates into two nonempty even supports; the enumerated minimum degree is at least three on all four test boxes, so such a union lies outside the check. Translation and division by the support size convert rooted counts to actual face-set counts. No tube shapes are prescribed in this search. The remaining active-edge Wilson characters are evaluated by solving \(\partial S=C\) on each plane. If there is a solution the two possible fillings are a set and its complement.

The checker finds 10,368 tubes of each type on B and 20,736 on D. On a torus of shape \((3,5,5,5)\) it finds 125 three-face belts of each of two orientations. Their active rims wind and their native mean vanishes. On \((5,5,2,2)\) it finds 25 additional (2,3) planes of four faces with unit mean. These controls distinguish transverse-link parity from the full Wilson expectation and exhibit the need for the volume hypotheses. On a separate \(3\times3\) active plane at \(a=1/2\), all 262,144 raw native link assignments give mean \(258/513\) for one plaquette and zero for an elementary winding cycle.

Run from the plan directory with the Rust standard library alone.

```sh
build_dir=$(mktemp -d)
rustc --edition=2021 -C opt-level=2 ledger/evidence/YM-R68b/transverse.rs -o "$build_dir/transverse"
"$build_dir/transverse"
```

## Not done / not checked

This finite Taylor coefficient has no remainder estimate at the isotropic point \(t=a\), no running-coupling limit, and no SU(2) extension here. Independent source review and Lean verification are outstanding.

## Resume here

The sign and magnitude above are fixed-volume predictions for an independent enumeration. A higher-order or finite-coupling result would require control of the remainder.
