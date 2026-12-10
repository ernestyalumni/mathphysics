# A local gauge-invariant readout of a finite Wilson seam

## Result

In a finite periodic four-dimensional fundamental SU(2) Wilson law at β>0, condition on the two seam spatial slices Σ=(σ,ζ) and take their positive half-bridge. Use a spatial side at least four and at least three time steps per half. Two gauge-invariant statistics on the first two interior layers determine a reweighted fundamental plaquette trace of σ exactly. Their sensitivity to one seam link has a volume-independent positive lower bound in directions that change this trace.

## The reweighted observation

Let p be a spatial plaquette, p₀ its copy in the first seam σ, and p₁ its copy at the first interior time slice y. Let B be the sum of the shifted Wilson costs of all spatial plaquettes at y that touch one of the four links of p₁ and the four outgoing temporal plaquettes at the next step that use those links. There are 13 spatial plaquettes: four links times four incidences, with p₁ appearing four times. Every other incident spatial plaquette uses just one of these four links. Therefore 0≤B≤34. Both B and T=tr(p₁)/2 are ordinary local gauge-invariant observations. They use no spatial links of either seam.

Reweight the positive half-bridge measure by w=exp(βB), normalized by its conditional mean. In that measure, given all integration variables except the four spatial links of p₁, each of those links occurs in exactly one incoming temporal plaquette and nowhere else in the action. Each is an independent translated draw from the probability-Haar SU(2) kernel proportional to exp(βτ), τ=tr/2. Indeed `OpenAI-YM-20261104@c1bb5a5566b2bad9d593980d470439f815895317:lean/YM/Slice/Hamilton.lean:23–25,97–110,126–130` gives one incoming temporal plaquette per link and a full spatial action at an interior slice. Translating the incoming temporal threads conjugates the product around p₀; the trace cancels these thread factors. For ρ(β)=E_β τ under the central one-link law, independent integration gives at all seams

    E_Σ[wT] / E_Σ[w] = ρ(β)⁴ τ(p₀(σ)).                                     (1)

The right side is independent of the second seam and of the extent of the remaining bridge. The weight w depends only on measured interior data. Identity (1) uses no estimate of a partition function.

Let Q_σ be the law of Y=(T,B) with ζ held fixed. Reweighting any two measures by the same function 1≤w≤M increases their total variation distance by at most M. For 0≤f≤1 put c=E_{wQ′} f. Then w(f−c) has range of length ≤M; divide the difference of the two original integrals by E_Q w≥1. Applying this bound to (1) and |T|≤1 yields

    TV(Q_σ,Q_σ′) ≥ (1/2) exp(−34β) ρ(β)⁴ |τ(p₀(σ))−τ(p₀(σ′))|.              (2)

For a unit-speed path of a single seam link e of p₀, the bridge law is differentiable in total variation. Differentiation under the bounded one-plaquette tilt and equation (3) of mathphysics@c35acca99d95d31f7d72fbd63737bdcb2dfc24ca:docs/plans/yang-mills-mass-gap/notes/YM-R99-temporal-gluing.md give

    (β/2) E_Σ |E_Σ[S_e | Y]−E_Σ S_e|
      ≥ (1/2) exp(−34β) ρ(β)⁴ |∂_e τ(p₀(σ))|,                               (3)

where S_e differentiates the trace in the incoming temporal plaquette. The lower bound is strictly positive whenever ∂_e τ≠0, since ρ′ is the strictly positive variance of τ and ρ(0)=0. For example set three other links of p₀ to identity and choose a great-circle tangent at a traceless fourth link toward the identity, giving absolute derivative one. A pure gauge movement of the entire spatial star has zero plaquette derivative, consistent with the exact gauge identity. This calculation uses fine observations one lattice spacing from the seam. Its lower bound weakens with growing β and gives no bound on propagation across a fixed positive physical distance or through the retained RG channel.

## Independent finite control

Run `python3 -B ledger/evidence/YM-R99/seam_readout.py`. This test uses the nonabelian quaternion subgroup of SU(2) with normalized fundamental trace and β=log 2, for which all shifted Wilson weights are rational. It constructs all 13 spatial, four incoming and four outgoing plaquettes geometrically on a side-four spatial torus, then sums every one of the 8⁴ assignments to the observed plaquette links for each fixed completion. The two choices of seam plaquette have opposite traces. At two noncommuting exterior choices the unweighted laws of (T,B) differ, and the reweighted trace contrast is exactly 2(3/17)⁴ in each case. This finite subgroup has a different one-link mean from SU(2); it checks the geometry and the conditional integration identity in a separate exact law. The transcript is `ledger/evidence/YM-R99/seam-readout.txt`.

**Source-claims** for the named Hamiltonian decomposition, **Reproduced** for the quaternion-group check and **Conjectured** under the program convention for the unformalized SU(2) calculations (1)–(3). Independent review is pending.
