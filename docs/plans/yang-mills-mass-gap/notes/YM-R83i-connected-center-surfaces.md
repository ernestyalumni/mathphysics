# The leading connected response of two Wilson center sheets on a growing four-torus

## Result

Take the isotropic SU(2) Wilson measure on a rectangular four-torus with integer extents Lᵢ≥3. Let r_A be the ratio of the twisted to untwisted partition for a coordinate sheet, and C_AB=r_{A+B}−r_A r_B. For sheets (12),(13) sharing direction 1, the first nonzero term at fixed geometry as β→0 is

    4 L₂L₃L₄ [2 binom(L₂+L₃,L₂)/(L₂+L₃)−1] (β/4)^[L₁(L₂+L₃)].

It is strictly positive. For disjoint sheets (12),(34), all coefficients through degree L₁L₂+L₃L₄+3 vanish. This separates the orientation classes at their first possible joint surface area, using all six Wilson plaquettes in the physical measure.

## Labels

**Conjectured** for the paper derivation and its implications for the finite-volume coefficients, pending independent review. **Reproduced** for the independent finite transverse-chain counts, the binary tetrahedral band sums and the finite mod-two boundary tests.

## Evidence

### The Fourier and character expansion

Use the closed center cochain convention of YM-R83f. The sheet (ij) has negative plaquettes of its own orientation at xᵢ=Lᵢ−1,xⱼ=Lⱼ−1, with arbitrary transverse coordinates. Use exp(βΣ στ_p) since the constant Wilson shift cancels in all ratios, τ=tr/2. On each finite box the unshifted integrals are entire and the untwisted one equals one at zero. The local signs over two chosen sheets admit the exact four-point inversion. If p₁₁ denotes the doubly odd Fourier coefficient divided by the untwisted integral and p_A,p_B the respective singly odd marginals, then

    C_AB=4(p₁₁−p_A p_B).

This is algebraic and does not require positivity of arbitrary joint magnetic coefficients. Expand each plaquette exponential into ordinary Taylor powers of τ. For any nonzero Haar integral the plaquettes with odd multiplicity form a closed mod-two two-chain P: flipping an individual link's center sign would otherwise negate the integral. A Fourier source selects the assigned parities of the pairings of P with the sheet cochains.

Put Aᵢⱼ=LᵢLⱼ. Projection of a closed P to the coordinate (ij) two-torus is either the zero two-chain or its entire fundamental cycle, since it is closed on that torus. An odd sheet pairing requires the full cycle, hence at least one odd (ij) face in each projected face fiber. Two odd orientations require total Taylor degree at least the sum of their areas. Equality forces exactly one face of each corresponding orientation per projected face, every selected face appearing just once. For one orientation alone the minimal supports are its full flat coordinate tori. A single flat torus of A plaquettes has Haar weight 4^(−A), as is also seen from the band identity below. Thus p_A has leading coefficient equal to its number of flat tori times 4^(−A).

### The common-direction graph

For (12),(13) at equality, the boundaries on links of direction 2 come only from (12) faces, so their incidence is constant in direction 1. Direction 3 gives the identical restriction on (13). The entire support is the product of the direction-1 circle with a transverse mod-two one-cycle G, using only edges in directions 2 and 3. It uses exactly L₂ edges of type 2 and L₃ of type 3, with both winding parities odd. Each connected component is at a fixed x₄. Decompose the graph into edge-disjoint simple cycles. Any cycle with odd winding in direction j uses at least Lⱼ edges of that direction and at equality all its steps there have the same orientation. Thus either one simple cycle uses both windings and all edges, or the edges consist of one straight ring in each direction. Two straight rings at different x₄ are separated. At the same x₄ they have one common vertex.

For the interaction weight, gauge fix each separate direction-1 loop except for its winding holonomy W_v, independently Haar for each graph vertex v. For one transverse edge vw, its strip of L₁ fundamental plaquettes has conditional Haar integral

    4^(−L₁) χ₂(W_v) χ₂(W_w).

For one plaquette the conjugation identity follows by integrating the transverse link with Schur orthogonality, using τ=χ₂/2. Each added longitudinal slice is one additional central convolution by χ₂/2: χ₂*χ₂=χ₂/2, so the strip factor is divided by four. Distinct strips have disjoint transverse links after conditioning. Their total Haar weight is

    4^[−L₁|E(G)|] ∏_v ∫χ₂(W_v)^deg(v) dW_v.

The Haar moments at degrees 0,2,4 are 1,1,2; the fourth follows from χ₂²=1+χ₃. A simple cycle and separated rings therefore have relative weight one. Two straight rings meeting at a vertex have relative weight two. In p_A p_B every choice of straight rings has relative weight one. The surviving connected multiplicity is the number of simple winding cycles plus the number of intersecting ring pairs.

Write l=L₂, k=L₃, d=l+k, f=L₄. There are flk intersecting straight pairs. Orient a simple winding cycle in the positive 2 direction; direction 3 then has two possible signs. There are lk starting sites in each slice and binom(d,l) step words per sign. A word revisits a vertex early only when one complete straight ring is traversed as a block, leaving the other ring as the second cyclic block. Exactly d rooted words consist of two such cyclic blocks. Each remaining simple cycle is counted d times from a choice of root. Consequently the simple count is 2flk[binom(d,l)−d]/d. Multiplying the surviving multiplicity by the Fourier factor four and the fundamental surface weight gives the stated coefficient. The next-order remainder is O(β^[L₁(L₂+L₃)+2]) at fixed box, by the parity argument below.

### The disjoint orientations through two extra powers

For (12),(34), the two minimal plaquette sets have boundaries in disjoint link directions. Closure on each orientation alone forces one flat torus of that orientation. Their links are disjoint even when the planes meet at a site. Thus the whole leading doubly odd coefficient equals the product of the two leading marginals.

Let D=A₁₂+A₃₄. At Taylor degree ≤D+3, a further nonzero projected homology class cannot appear: each other projected area is at least 9. For any fixed orientation all projected fiber counts of odd faces have parity prescribed by its projected chain. Thus the total count of odd faces in all six orientations has parity D. The Taylor degree differs from it by an even integer. The same statement for singly odd marginals through two extra powers and for the vacuum through degree three excludes odd increments in the normalized difference.

There is no new odd support of cardinality D+2. If it uses only the two old orientations, closure of each again forces whole planes, and two extra faces cannot make another plane. If a new orientation occurs, it contains exactly two faces in the same projected fiber, since its projected two-chain is zero. By coordinate symmetry take the type to be (13). Edge-2 closure makes the (12) incidence invariant in direction 1. Consequently its boundary at direction-1 links is invariant in direction 1, as is the balancing boundary of the two (13) faces at those links. The latter vanishes on at least one fixed x₁ slice since L₁≥3, and therefore vanishes on all of them. But an isolated (13) chain with zero direction-1 edge boundary has incidence constant along direction 3; two faces cannot fill a length-L₃ row. The same argument, or closure in its private edge direction, excludes any additional two-face odd support for a single flat sheet at its own area plus two.

It remains to account for two additional powers on one plaquette q. For a given flat support S let F_S be the product of its fundamental traces. Its relative numerator correction for q is γ_S(q) E(F_S τ_q²), where γ=1/6 on S (Taylor degree rises from one to three) and 1/2 off S. Dividing by the vacuum integral subtracts (1/2)E(F_S)E(τ_q²), where Eτ_q²=1/4 on these genuine elementary plaquettes. For disjoint supports S and T, a plaquette of either old orientation uses no links from the opposite support, so its normalized correction factors into the single-support correction times the other leading mean. A mixed q uses at most one edge of each flat torus, because the torus has fixed transverse coordinates. Integrate a private link in q: its conditional second Haar moment is exactly 1/4, regardless of the entire union of flat links. Its normalized correction is zero both for the union and for each single support. Term by term, the degree D+2 correction to p₁₁ is exactly the correction to p_A p_B. This establishes C_(12,34)=O(β^(D+4)) without asserting a sign at this later order.

### Independent computations

From `docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R83i` run

    python3 sheet_coefficient.py

The output is in `sheet-counts.txt`. A direct boundary enumeration chooses the unique transverse edge above every projected coordinate and imposes even vertex degree by an independent bit-vector test. At (L₂,L₃,L₄)=(3,3,1) the result is 42 simple cycles and 9 intersecting pairs; at (3,3,2) it is 84 simple, 18 intersecting and 18 separated pairs. The last extents here test the transverse count alone. Additional 3×4 and 4×4 transverse enumerations agree.

The program also sums the strip directly on the order-24 binary tetrahedral subgroup using exact quaternion products. This subgroup's fundamental representation obeys the same second and fourth character moments. Eighteen nontrivial holonomy/length choices, including signed and zero-character endpoints, independently recover the full strip factor for lengths 1,2,3. Finally independent mod-two elimination on the 3⁴ and 4⁴ tori finds that none of respectively 1,296 and 7,680 two-mixed-face candidate boundaries lies in the entire span of (12),(34) boundaries.

## Not done / not checked

The first nonzero disjoint coefficient and its sign on genuine growing geometry remain open. The Taylor statements take β→0 at fixed L. The estimates above alone supply neither a volume-uniform Taylor remainder nor information about the large-β continuum trajectory or a mass gap. Independent review is pending.
