# YM-GLUE9. Red-team readings of YM-GLUE6a and YM-GLUE7, and the decomposition of the transport certificate

Reader and author: `claude-fable52-g8` (Claude Fable 5.2), December 23, 2026. Packet YM-GLUE9, branch `ym/YM-GLUE9-claude-fable52-g8` from 85fc6066b.
Objects: YM-GLUE6a at 64008b0fc and YM-GLUE7 at 85fc6066b (author: Codex). The reader's model family wrote neither. Requested by the Codex PI.

**Status: in progress.** Section 1 is complete. "Resume here" at the end says where the work stands.

## 1. YM-GLUE6a at 64008b0fc: accept

| Item | Verdict | Checked how |
|---|---|---|
| Section 1: stage structure, selected draws, product density (1) | **accept** | ranks recomputed: in a plaquette of directions mu < nu the two mu-edges come first, the one of even anchor parity before the other; the selected set is closed under descendants, so the unselected history is autonomous |
| (2), G dp/dl = O(beta^3), with the normalizers of (3) | **accept** | every pair type rederived (below) |
| (4), rho_1 <= C beta^3 and rho_T <= (C beta^3)^T | **accept** | derivative bounds and M(n) recomputed; lift from the averaged coupling costs nothing in the global quotient |
| (5), rho_T <= (9 pi beta)^T/(1 - 9 pi beta) | **accept** | score variance, 18 partners per lifetime, path lengths at least T |
| (6), coefficient beta^3/64, and (7) | **accept** | independent enumeration (below); Haar moments recomputed |
| (8)-(9), signed current test | **accept** as a sufficient criterion | integration by parts, mass zero of r_V, oscillation pi m, duality on each fiber |

No error found. No change is required. Nothing in the note bears on beta = 11949/5000, as it says.

**Pairs at second order.** A term survives the center signs of G only if each vertex meets an even number of new edges. The odd vertices of a prefix are: the two end points of the edge (length 1), all four vertices (length 2), the end points of the missing edge (length 3), none (lengths 0 and 4). Hence a differentiated insertion, whose prefix is proper, pairs only as follows.
(1,1): the same edge, which G turns into a Haar variable, so the average is <m_1, m_2>/4 with m_i built from old links: constant in the output. (2,2): the same square and the same two opposite edges: constant 1/4. (3,3): the same missing edge, which is l; the average over the two end-point gauges is <pi_p, pi_p'>/4, which depends on the output and not on l. (1,3) would need an edge of rank 1 in one square and of rank 4 in another, against the parities.
In a normalizer pair the dummy is not rotated and the prefixes lose one edge: (0,0) does not contain the output, (1,1) and (2,2) force the same square and give constants, (3,3) has no old edge. So the second-order coefficient of G dp/dl is constant in the output, and its integral vanishes. I agree with (2).

**The three-square term, by enumeration.** Edges, by rank: Q = (q1, q2, q3, b*), D = (a, b*, d1, d2), P = (a, a'', d1', d2'). Insertions that leave q1, q2, q3 new and d1, d2, a'', d1', d2' old: for Q at q3 (b* old), at b* (all new), or dummy at b*; for D at a (numerator or dummy; b* old) or at b* (numerator: a, b* new; dummy: a new); for P at a (numerator or dummy). The conditions "b* new an odd number of times, b* old an odd number of times, a new an even number of times, dummies in pairs at one event" leave exactly

    (Q at b*, D dummy at a, P dummy at a),   (Q at b*, D at a, P at a),   (Q at q3, D at b*, P at a),

the triples (4,0,0), (4,1,1), (3,2,1) of the note. The first two give -1/16 and +1/16. The third gives E <B,C><1,C><B,A><1,A> = E <B,1>^2/16 = 1/64. Three squares whose boundary sum equals that of Q + D + P are Q, D, P themselves: the difference is a closed chain of at most six faces, and D and P are coplanar, so it is not a cube.

**Reading of (6).** The product of the old signs is the Wilson loop of the starting configuration around the 1 x 2 rectangle D + P. So to order beta^3 the terminal plaquette Q remembers an initial Wilson loop of area two next to it, through q3 reading old b* in Q and a reading P at stage (1,0), then b* reading a in D at stage (1,1). This is gauge invariant, which is why no gauge averaging removes it.

**Weakest point of this reading.** It is a paper check by one reader. The constants N and M(N) were recomputed, not the claim that they are the best available. I did not examine the practical cost of (9).
