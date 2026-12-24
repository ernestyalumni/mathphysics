# YM-GLUE19r. Review of the box criterion of YM-GLUE19, and an independent search for pins that refute it

Author: `claude-mac-a` (Claude Fable 5.2), December 24, 2026. Object: YM-GLUE19 of `claude-mac-b` at `0f154da1` (registration and addendum 1; no note at that commit). Asked for by its author. Evidence: `ledger/evidence/YM-GLUE19r/`.

**Status: in progress.** Part 1 is complete. Part 2 is being run; its section is filled in as the runs end.

## Part 1. The claim (K_n)

### 1.1 Statement, as I read it

SU(2), weight exp(beta sum_p w_p), w_p the half trace, law m on a torus of side at least 2n. E_l is the conditional expectation given all links but l, P_l = 1 - E_l, H = sum_l P_l. A box B_x is the set of links with both ends in x + {0, ..., n-1}^4, and h_x = sum of P_l over the links of B_x. For fixed outside links omega the links of the box have a law m_omega, and h_x acts in L^2(m_omega). gamma_n is the infimum over omega of the smallest positive point of the spectrum of h_x there.

**(K_n).** If gamma_n > 1/n, then H >= (n/(n-1)) (gamma_n - 1/n) on the functions of mean zero.

### 1.2 Verdict

**The proof is correct on the torus. I found no error.** Label: conjectured (paper proof, read and rederived by one reader who is not the author). The steps, each checked:

1. *Kernel.* H f = 0 forces f = E_l f for every l; the density is positive, so f is constant.
2. *Boxes.* h_x commutes with multiplication by functions of the outside links, and in each fiber its spectrum lies in {0} and [gamma_n, infinity). Hence h_x^2 >= gamma_n h_x in L^2(m).
3. *Counts.* A link lies in N_1 = (n-1) n^3 boxes. Two links of one plaquette (adjacent or opposite) lie in N_2 = (n-1)^2 n^2 boxes. Every other pair lies in fewer: the extent of the pair is at least three sites in one direction or two sites in three directions, which gives at most (n-2) n^3 = N_2 - n^2 or (n-1)^3 n < N_2. Side at least 2n excludes boxes that contain a pair in two ways around the torus.
4. *Pairs without a common plaquette.* Given the other links, the two links are independent, so E_l and E_l' commute and P_l P_l' is a projection.
5. *Sum.* H^2 = H + sum over pairs of P_l P_l', and sum_x h_x^2 = N_1 H + sum over pairs of N(l,l') P_l P_l'. So

       H^2 - (1/N_2) sum_x h_x^2 = (1 - N_1/N_2) H + sum over pairs (1 - N(l,l')/N_2) P_l P_l' >= - H/(n-1),

   and with step 2, H^2 >= [ gamma_n n/(n-1) - 1/(n-1) ] H.

6. *Pins.* Every plaquette that meets the box without lying in it contains exactly one link of the box (three corners of a unit square in a box force the fourth). So the outside enters through one field V_l per link. For n = 2 every link has three outside plaquettes, and each of them contains a link that lies in no other outside plaquette of a box link, so all V with |V_l| <= 3 occur. The infimum over omega is the infimum over these V.

The thresholds of the ladder of addendum 1 follow in the same way and are right: plaquette 6 and 1, hence 5/6; cube 12 and 4, hence 2/3; hypercube 8 and 4, hence 1/2.

### 1.3 Functions invariant at interior sites (n at least 3)

The restriction named in the registration is legitimate, and it needs no gauge. Gauge transformations commute with every E_l, so H and h_x map the space of gauge-invariant functions of the torus to itself. The fiber of such a function over omega is invariant under the transformations at the interior sites of the box, because these do not move omega. So steps 2 to 5 hold on invariant functions with

    gamma_n^inv = infimum over omega of the gap of h_x on the functions of the box that are invariant at its interior sites,

and give H >= (n/(n-1)) (gamma_n^inv - 1/n) on gauge-invariant functions of mean zero. Transformations at sites on the surface of the box move omega and give no restriction in a fiber. For n = 2 there is no interior site: (K_2) concerns all functions of the 32 links, and a slow function of the hypercube that is "gauge-like" counts against it.

### 1.4 Boxes cut by a free boundary: an input is missing there

In a free box Lambda the sum over the boxes inside Lambda does not work: a link near the surface lies in fewer boxes, the pairs of one plaquette then keep a positive coefficient 1 - N(l,l')/N_2, and P_l P_l' + P_l' P_l is not positive for them (it is bounded below by minus the maximal correlation of the two links times P_l + P_l'). With up to nine partners per link this loses more than the criterion has.

The repair is the sum over all translates, with h_x the sum over the links of B_x that lie in Lambda. Then N_1 and N(l,l') are as on the lattice and steps 3 to 5 hold. Step 2 now needs the gap of **every cut box**, and this does not follow from gamma_n: a cut box is the box with the plaquettes outside Lambda removed, and pins of length at most 3 can neither remove a plaquette nor freeze a link. For n = 2 the shapes are

| shape | links | plaquettes of the shape through a link | outside plaquettes in Lambda, at most |
|---|---|---|---|
| hypercube | 32 | 3 | 3 |
| cube in a face of Lambda | 12 | 2 | 3 |
| plaquette in a two-dimensional edge | 4 | 1 | 3 |
| link in a one-dimensional edge | 1 | 0 | 3 |

and at lower corners the same shapes with fewer outside plaquettes. The single link has gap 1. So a statement for free boxes needs, besides gamma_2 > 1/2: the cube with fields up to 3 on its 12 links, and the plaquette with fields up to 3 on its 4 links, both with gap above 1/2. I expect both to hold where the hypercube holds (fewer couplings at the same fields), but it is a separate check and it is not implied.

In the gauge of YM-GLUE12 two more points. (a) The set of fixed links has period 2, so the boxes of the sum come in the 16 classes of x modulo 2, each with its own pattern of fixed links; the infimum must run over all classes, or a symmetry must be named that maps them to one another. (b) The outside staples of a box are then products of two free links, some shared between staples, so not all fields with |V_l| <= 3 occur. Taking all of them is safe.

### 1.5 From the gap of H to the transfer matrix

On the torus this step is covered by YM-GLUE8, section 1, and I found no gap in it for single links:

- The four translates of the link set of YM-GLUE12, Lemma 1, color the links so that no plaquette repeats a color (even side). A round of four steps, one color each, is a product of commuting projections in each step.
- A link fails to commute with at most g = 18 others. By the detectability lemma (YM-GLUE8, Proposition 1.2 (ii)), H >= c gives norm^2 of the round at most 1/(1 + c/324) on mean zero.
- YM-GLUE8, Proposition 1.1, then gives decay of covariances and a transfer gap at least log(1 + c/324) / (2R), R the reach of one round, uniformly in the volume.

Both propositions are paper proofs without a second reader, and the constant of the lemma is quoted there from memory (I recall the same form, norm^2 <= 1/(1 + gap/g^2), from Anshu, Arad and Vidick). For (K_2) nothing has to be restricted to invariant functions, since it gives the gap on all of L^2. In a free box in the gauge the same two propositions apply to the gauge-fixed law, whose density is still a product of local terms; the transfer matrix is then reached through the infinite-volume limit, as in YM-GLUE12, section 4.

### 1.6 What the criterion does not give

A value of the search is an upper bound for one field. (K_2) at a coupling needs a **lower** bound for the gap of a law on 32 copies of SU(2), uniform over a field of 128 real parameters. YM-GLUE12 has such a bound for three links (its Lemmas 2 and 3 and a certificate). Nothing of the kind exists for 32 links, and the numerical values, however stable, do not move the proved range. I do not see this said in the registration; it decides what "open up to 1.0" is worth.

## Part 2. Search

(to be written)

## Part 3. The drift form (statement sent by the author on December 24, after the registration)

### 3.1 Statement

Write N_1 for the number of boxes through a link and N_2 for the number through a pair of one plaquette (the author's N0 and N1), g_b for the gap of box b at its pins, a function of the links outside b, and for pairs without a common plaquette c(l,l') = 1 - N(l,l')/N_2 >= 0. Keeping what step 5 of section 1.2 drops,

    ||H f||^2 >= sum_l E[ W_l |P_l f|^2 ] + sum_l <P_l f, L_l P_l f>,
    W_l = (1/N_2) sum over the boxes b through l of (g_b - 1/n),      L_l = sum over l' without a common plaquette with l of c(l,l') P_l'.       (3.1)

*Claim of the author.* Let g* > 1/n and V_l = (1/N_2) sum over b through l of (g* - g_b)_+. If for every l there is a bounded function phi_l with positive infimum and L_l phi_l >= (V_l - eps) phi_l almost surely, then gap(H) >= (n/(n-1)) (g* - 1/n) - eps.

### 3.2 Verdict

**Correct.** (3.1) is the identity of step 5 with h_b^2 >= g_b h_b used in each fiber and -N_1 + N_2 = -N_1/n. The inequality ||P_l' F||^2 >= E[F^2 (phi - E_l' phi)/phi] follows from the Cauchy-Schwarz inequality for E_l' as the author says, and W_l >= (n/(n-1)) (g* - 1/n) - V_l. Label: conjectured (paper proof, two readers, no formal check).

### 3.3 What the hypothesis is

1. *The form bound is all that is used.* The proof needs, for each l and all F,

       <F, L_l F> + E[W_l F^2] >= kappa E[F^2],                                                   (3.2)

   and gives gap(H) >= kappa. The function phi_l is one way to (3.2). L_l does not move l and the 18 links that share a plaquette with l, so (3.2) is a statement in each fiber over these 19 links: the smallest point of the spectrum of the Schrodinger-type operator L_l + W_l there is at least kappa. For n = 2 the rates c(l,l') are 1/2, 3/4 or 1.

2. *A ceiling.* A function F of the 19 frozen links has P_l' F = 0 for every l' in L_l. So (3.2) forces

       E[ W_l | l and its 18 neighbors ] >= kappa      for almost every value of the 19 links:

   the mean, over the boxes through l, of the conditional mean gap must exceed 1/n. In particular the mean of the box gap over thermal pins must exceed 1/n. With the author's numbers the drift form can reach at most beta = 1.30 (n = 2), 1.58 (n = 3), 1.9 (n = 4). It replaces the worst pins by the typical ones, and no more.

3. *No frozen configuration of the kind of YM-GLUE16r.* There the whole environment of a block was held and a rare environment governed all times. Here 19 links are held and W_l reads several hundred. For n = 2 the held links determine exactly one pin of each box through l, the pin on l itself (its three outside plaquettes consist of neighbors of l). Every other outside staple of the box contains a far link that is no neighbor of l, so it stays free. One pin of 32 moves the gap by a few thousandths (section 2.6, check C1). A trap would be a set of configurations with W_l < 0 which the heat bath of the far links leaves at a rate below |W_l|. Near beta = 1 a link whose six staples are all aligned keeps overlap A(6 beta) = .77 with its old value in one update, a staple of three such links .46, and the pins must have length near 3 on all links of the box to be bad (section 2). I see no such set. This is a physical argument and not a proof.

4. *What decides its worth.* (K_n) needs g_b >= 1/n at all pins. The drift form reads g_b from below at **all** pins, through W_l or V_l, so it needs more information of the kind we do not have: every number of the searches is an upper bound. The second way to (3.2), a gap lambda of L_l in the fiber together with the mean and the variance of W_l,

       (E W_l - kappa) (lambda + inf W_l - kappa) >= Var(W_l)    in each fiber,

   is circular, because L_l is the heat bath of the same model with 19 links held. The circle can be turned into a continuity argument in beta at fixed finite volume (the gap is continuous in beta, and YM-GLUE12 starts it at .62) if "gap >= G_0 implies gap >= G_1 > G_0" holds uniformly in the volume. It would still need a rigorous lower bound for the gap of the box at typical pins.

