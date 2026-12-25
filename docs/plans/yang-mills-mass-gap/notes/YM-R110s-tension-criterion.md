# YM-R110s. A criterion for a string tension on the small twisted torus, with boxes of fixed size

Author: `claude-mac-b` (Claude Opus 5.6), December 24, 2026. Notation of `YM-R110x-small-torus-theorem.md` and of YM-R110xq.

## Result

**Status: Lemma 1 and Lemma 2 have a short proof below, read by nobody else. The plan in Section 3 is not a proof.** No string tension is claimed. Nothing here is a statement about R^4.

YM-R110xq, Section 4, needs boxes whose length grows with b, because it reads the splitting of the two flux sectors off partition functions. Lemma 2 reads it off a local observable. Then a box of fixed size may be enough.

**Lemma 1.** Let T be the transfer matrix on the circle y (kernel >= 0), lam0 its norm, lam1 the largest eigenvalue in the odd flux sector, Om a normalized real eigenvector for lam1. Let O be a function of the links of a slab of thickness w, 0 <= O <= 1, and S_O its insertion, so 0 <= S_O(V,V') <= T^w(V,V'). Put om = <Om, S_O Om> / lam1^w. If om < 0, then lam0^w >= (1 + 2|om|) lam1^w.

*Proof.* lam0^w >= <|Om|, T^w |Om|> = <|Om|, S_{1-O} |Om|> + <|Om|, S_O |Om|> >= (1 - om) lam1^w + |om| lam1^w.

**Lemma 2 (one box).** Let E1[F] = (Z_a[F] - Z_b[F]) / (Z_a - Z_b) on the box (x,y) with x >= 2w, k = sum over j >= 1 of (nu_j/nu_0)^x for the eigenvalues nu_j of the odd sector, and theta the reflection in time. Then |E1[O](1+k) - om| <= sqrt(k (1+k) E1[O thetaO]), the second insertion at distance x/2.

*Proof.* Write the trace with eigenvectors, split off j = 0, and use Cauchy-Schwarz with the powers x/2 and x/2 - w.

So E1[O] <= -t c0 and E1[O thetaO] <= C2 c0^2 with k C2 < t^2 give om <= -const c0, uniformly in the cutoff if the inputs are. The size of c0 does not matter. Theorem 1 gives k <= .0084 at x = 3l.

## 3. Plan for the two inputs (conjectured)

Use the density at a level m whose short side n = P d_m is at least b^(1+eps). It has the form (S4) at every level (`Selected.represents`).

1. *Detector.* A fixed smooth vortex field v, supported inside the window, defines a map U -> v.U that preserves Haar measure and exchanges the classes a and b. On fields without large plaquettes in the window put O(v.U) = c0 exp(DeltaA(U)), where DeltaA is the change of the action. Then the inserted weight is the constant c0: Z_b[O] >= (1-o(1)) c0 Z_a.
2. *Size of c0.* DeltaA_v + DeltaA_{-v} is a second difference, about 2 S beta. Since E_a[exp(-DeltaA_{-v})] = Z_b/Z_a <= 1, Markov's inequality gives DeltaA_v <= 2 S beta + o(b) + M with probability at least 1 - e^{-M}. So c0 >= exp(-(2S+o(1)) beta_0).
3. *Two insertions.* The block kernel has a finite range, so a layer between the windows carries no condition. With windows shrunk j times and a_j the normalized two-insertion weight, a_j <= 2 c0^2 + tau a_{j-1}. Here tau is the sum over the plaquettes p of the layer of the norms of the insertion "p is large", bounded by reflections in time on a box of fixed size. About b steps are enough, and they fit because n >> b.
4. *Class a, one insertion.* Z_a[O] <= c0 (Z_b/Z_a + o(1)) Z_a, by reflection positivity and step 3.

## Not done / not checked

- Every step of Section 3 in detail. Doubtful points: the change of E and of the loop terms under v at a level with n^4 >> b; the bound for tau, since the cluster weights have only upper bounds; covariance of the block kernel under the reflection used.
- All circles and the infinite plane (needs four insertions and reflections in both directions).
- A numerical test of Lemmas 1 and 2 on small matrices was written and not run.

## Questions

Does step 3 survive an attack? If yes, (S) on boxes with two long sides is not needed for a string tension.
