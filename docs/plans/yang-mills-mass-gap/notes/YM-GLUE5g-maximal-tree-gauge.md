# YM-GLUE5g. Maximal-tree gauge and the raw good-pin obstruction on a torus

Codex PI team, December 23, 2026. Paper derivation. Inputs are GLUE5d at 9285fd166, especially (12) and (14), and the supplementary sharper staple bounds of GLUE5f at 12f6c24c3. The subject is the full periodic SU(2) Wilson law and its raw single-variable static criterion.

## 1. Exact local specification after maximal-tree gauge

Let the four-dimensional rectangular periodic grid have all side lengths at least four and N vertices. Write E for its 4N positively oriented links, with the opposite orientation represented by inversion. Let F be any spanning tree rooted at vertex o, and write C=E\F. The isotropic Wilson exponent is beta times the sum of the real normalized traces of elementary plaquettes. Haar measure on each SU(2) factor is normalized to one.

For each link configuration U define

    g_o=1,
    g_x=ordered product of the U-links on the F-path o to x,
    V_(xy)=g_x U_(xy) g_y^(-1).

The order and inverses follow the traversal of the path. All V_e on F are one. The tree frames (g_x)_(x!=o) and the variables (V_e)_(e in C) give a measurable bijective change of coordinates, with inverse U_(xy)=g_x^(-1) V_(xy) g_y. Their joint reference under product Haar on U is again product Haar. Introduce each frame along the rooted tree. Its variable is a Haar translate of the independent new tree link or its inverse. Conditional on all tree frames, each cotree variable is a Haar left and right translate of its own independent link. The Wilson exponent is gauge invariant and depends only on V. Integrating every g_x leaves the exact chart law

    d mu_F(V) = Z^(-1) exp(beta sum_p ReTr(V_p)/2)
                                  product_(e in C) dHaar(V_e),    (1)

where the tree links in each plaquette word are replaced by identities. Residual root-frame conjugation is a simultaneous symmetry of the entire cotree list.

Each potential in (1) still uses only the cotree links of its original elementary plaquette. Consequently the graph with a vertex for each cotree link and a clique for each remaining plaquette support is an admissible interaction graph for GLUE5d. Its degree is at most eighteen. A graph step connects links sharing an elementary plaquette.

If f(U) is gauge invariant under all site gauges and depends only on S subset E, then f(U)=f(V), with V_e=1 on F. Its gauged expression depends only on S intersect C, even though the coordinate map from U to V uses long paths. This includes gauge-invariant functions of a bounded patch of a spatial slice, products of such functions, and spatial winding Wilson loops. Joint expectations agree exactly in (1). If the raw GLUE5d hypotheses held in this chart with uniform constants, its covariance result would apply to these same tests, using their original geometric separation and the bounded plaquette step lengths.

Conditioning on selected original links and conditioning on cotree coordinates are generally different operations. The earlier fixed-link forest ceiling and its locality qualification are recorded in YM-W34r, and YM-R211 discusses lattice tree gauge fixing with the reference M. Creutz, Phys. Rev. D 15 (1977), 1128, DOI 10.1103/PhysRevD.15.1128. Here (1) is a change of every coordinate of the periodic Gibbs integral. No novelty is asserted for tree gauge fixing itself.

## 2. Spatial center symmetry survives every tree choice

Fix any lattice direction j, including a spatial direction. Let c_e=-1 in the center of SU(2) on the positively oriented j-links crossing one full transverse cut of the torus, and c_e=1 elsewhere. Reversing a link leaves its center sign unchanged. Every elementary plaquette contains zero or two crossing links, so its sign product is one. The raw Wilson law is exactly invariant under U_e -> c_e U_e.

Set

    t_x = product_(e in the F-path o to x) c_e,
    eta_(xy) = t_x c_(xy) t_y.

The new tree frames are t_x g_x, and the cotree variables transform by V_e -> eta_e V_e. On every tree link eta_e=1. On every elementary plaquette the product of eta_e is one, and on every straight periodic j-line it is minus one, because the site signs cancel and the line crosses the chosen cut once. In particular there is a center-odd cotree link (eta_e=-1) on each of these disjoint winding lines. In direction j of period L_j there are at least N/L_j distinct such links, parallel to j.

For any such e, the remaining three sides of a plaquette through e cannot all lie in F, as that would violate the flat plaquette sign product. Its six incident plaquettes have pairwise distinct other link partners on the nondegenerate periodic grid. Each contains at least one other cotree edge. Consequently e has degree at least six in the original cotree plaquette graph. The fundamental loop consisting of e and its tree path has center sign product minus one. It winds nontrivially in direction j modulo two and has length at least L_j.

A related count uses only elementary incidences. The periodic four-dimensional grid has 3N+1 cotree links and at most 2(N-1) plaquettes having exactly one cotree link, since each needs three tree links and each tree link belongs to six plaquettes. At most 2(N-1) cotree links can be anchored by an entirely tree-valued three-edge plaquette detour. At least N+3 have no such anchor.

## 3. Row diameter and bad-pin tradeoff

For the cotree link e, the raw single-site row in (1) conditional on the other cotree variables has the SU(2) sphere-tilt form

    p_h(v) = exp(<h,v>)/Z(|h|),
    h=beta S_e,                                                   (2)

relative to Haar on the unit three-sphere in R^4. Here S_e is the sum of the six appropriate unit staple quaternions. Its convention makes the exponent beta <S_e,v>, and |S_e|<=6. Each staple is a product of the other three sides with the prescribed inverses.

At a center-odd e, when all other pins are transformed by eta, the six staple contributions change sign. Equivalently the invariance of (1) under eta gives the row p_{-h} at the transformed pins. The marginal law of the pin tuple is invariant. Let G_e be any measurable good-pin set with raw row TV diameter at most delta, and write z_e for the probability of pins outside G_e. This set is allowed to be nonsymmetric. If both the original and transformed pins are good, their opposite-field rows have TV distance at most delta. Hence

    P_muF(TV(p_h,p_{-h})>delta) <= 2 z_e.                         (3)

The staple norm in (2) is invariant under the gauge change of coordinates. All six staple transports have the same endpoints, so the sum is rotated by common unit quaternions on its two ends, preserving Euclidean norm. Its probability law under (1) is precisely the norm law under the original Wilson torus. This permits estimates of that law with raw links, even when a raw partner is a tree link in the chart.


## 4. Independent conservative tail at beta=11949/5000

Fix one of the eighteen partner links of e, called f, which occurs in only one of the six e-staples. Conditional on all original U-links except U_f, the latter has a strictly positive row (2) with its own |h_f|<=6 beta<15. The affected e-staple is an isometric Haar transform v of U_f, possibly using inversion. The other staples are fixed, so S_e=A+v for a fixed quaternion A.

For an axial Haar coordinate t on SU(2), its density is (2/pi)*sqrt(1-t^2) on [-1,1]. Write Z(r)=E_Haar exp(rt). The supremum e^r/Z(r) of the row density is nondecreasing in r, since its logarithmic derivative is 1-E_(p_r)t>=0. At r=15, integration on 1-1/r<=t<=1 gives

    Z(r) >= exp(r-1) * [4/(3 pi)] r^(-3/2),

using sqrt(2u-u^2)>=sqrt(u) for u=1-t in [0,1/r]. It follows that the density of v is everywhere below

    3 pi exp(1) 15^(3/2)/4 < 425.                               (4)

The strict estimate uses pi<22/7, exp(1)<3 and sqrt(15)<4. It holds uniformly in the conditioned links.

When |A+v|<1/10, either the event is empty (in particular if A=0), or v lies in the cap around -A/|A| of angular radius arcsin(1/10)<11/100. The angle is acute because otherwise |A+v|>=1, and the orthogonal component of v to that axis has norm at most |A+v|. Haar mass of a cap of radius gamma on the unit three-sphere is (2/pi) integral_0^gamma sin(theta)^2 dtheta, at most 2 gamma^3/(3 pi). Thus (4), pi>3 and the cap estimate imply

    P(|S_e|<1/10 | all raw links other than f)
      < 425 * 2 (11/100)^3 / 9 < 1/7,
    P_muF(|S_e|>=1/10) > 6/7.                                   (5)

This bound uses only a single external raw link and is uniform in volume and tree choice.

To bound opposite-row TV from below, let A(r)=E_(p_r)t, where t is measured along the field direction. Since A'(r)=Var_(p_r)(t)>=0, for r>=a_0=beta/10,

    TV(p_r,p_{-r}) >= A(r) >= A(a_0)
                   >= a_0/[4 Z(a_0)] > 1/25.                   (6)

The first inequality tests the bounded function t, whose two means are opposite. The third follows from the symmetry of Haar and t sinh(a_0 t)>=a_0 t^2, with E_Haar t^2=1/4. For the last inequality, 23/100<a_0<1/4 and Z(a_0)<=exp(a_0)<=1/(1-a_0)<4/3. In particular A(a_0)>69/1600>1/25.

Equations (3), (5), and (6) establish the tradeoff for every spanning tree,

    delta <= 1/25  implies  z_e > 3/7
    at every center-odd cotree link e.                           (7)

Here z_e is the actual one-link bad-pin probability in that chart.

## 5. Sharper threshold and running beta from GLUE5f

The independent estimate above suffices for the static criterion. GLUE5f, Sections 2-3, gives the stronger stationary norm estimate P(|S_e|<=7/20)<0.48576 at the same beta, and proves that v(5/6)>1/3 for v(r)=TV(p_r,p_{-r}). Its cap bound is applicable to the norm law in (2) by exact gauge invariance. Since beta(7/20)>5/6, (3) gives

    delta <= 1/3  implies  z_e > (1-0.48576)/2 = 0.25712.         (8)

Crucially the good class here may be arbitrary, owing to the measure-preserving center translation in the chart and the union bound (3). The hypothesis of gauge invariance of the native good class in GLUE5f is unnecessary for this chart conclusion.

For beta>=11949/5000, the radius r=5/(6 beta) lies below 7/20. The same single-partner calculation as (4)-(5) gives a row density bound (3 pi exp(1)/4)(6 beta)^(3/2), and Haar cap mass at most 2 r^3/(3 pi sqrt(1-r^2)). Hence

    P_muF(|S_e| <= 5/(6 beta)) <= C beta^(-3/2),                 (9)

with a volume- and tree-independent constant C. This is also the cap estimate in GLUE5f, Section 5. Monotonicity of opposite-tilt TV and (3) then give z_e >= (1-C beta^(-3/2))/2 whenever delta<=1/3. Thus the same chart obstruction persists under the running coupling.

## 6. Consequence for the static GLUE5d criterion

The general-clique condition (14) of GLUE5d with (12) uses

    epsilon = 2 delta-delta^2,
    b_linear = 2^(D-1) [4z+epsilon+2epsilon/(1+epsilon)],
    exp(1) D_7 b_linear < 1.                                    (10)

D is an upper bound for the interaction-graph degree, and D_7>=1 is its distance-seven degree bound. The all-distinct-site bad-pin hypothesis entails z_e<=z at each site. The center-odd link in Section 2 forces D>=6 for the cotree plaquette graph, so (10) requires

    delta <= epsilon < 1/[exp(1) D_7 2^(D-1)] < 1/25,
    z < 1/[4 exp(1) D_7 2^(D-1)] < 3/7.

This contradicts (7). Even the weaker degree bound D>=2 in (10) forces delta<1/3 and z<0.25712, contradicting (8) independently of the degree-six count. Thus the sufficient criterion (10) cannot hold on the full periodic maximal-tree chart at this coupling. The older thresholded GLUE5d budget also demands delta,z below the obstruction levels. The sharper bound (9) excludes (10) for sufficiently large beta.

The exact local reduction in Section 1 remains valid independently of this negative result. The conclusion is confined to the unweighted raw single-variable static theorem on the whole cotree graph.

A choice of temporal center cut, temporal root frame or maximal tree leaves the construction available with a spatial center transformation. Quotienting the spatial center itself would change the admissible tests. For instance, the fundamental character of a straight spatial winding Wilson loop is gauge invariant and changes sign under that center transformation. Such a quotient is insufficient for identifying the entire physical gauge-invariant test algebra. A further global conjugation gauge or independent conjugacy-class projection requires a new conditional specification. The chart (1) has a single common residual conjugation and relative frame observables. Conditioning on winding-sector coordinates changes the probability law and would require a comparison to recover original expectations.

Free boxes lack the winding-sign argument. Even on tori a spatially inhomogeneous criterion could treat exceptional variables separately and attempt to control their influence on distant local tests. Those estimates and gauge-adjusted block comparisons remain open. The argument gives a finite-law obstruction to (10) and supplies no physical-scale seed or continuum mass-gap estimate.

Independent review requested for the center signs, physical local supports, stationary cap, and row-TV bounds. No numerical runs or hardware claims were used.
