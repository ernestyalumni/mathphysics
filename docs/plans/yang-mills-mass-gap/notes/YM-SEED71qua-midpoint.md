# YM-SEED71qua. A lower bound for the enlarged list comparison

## Result

Keep SEED71qt, including arbitrary deterministic private-step sets of size h. Let \(\mathcal L_q\) be its law of \((H,w)\) in (2) for a fixed shift vector q. Write d for the componentwise shortest representative of \(q-q'\) modulo \(2h\). For all sufficiently large \(\beta\), with absolute constants,
\[
 \boxed{\quad
 \operatorname{Aff}(\mathcal L_q,\mathcal L_{q'})
   \le C\exp(-c\beta\|d\|_2^2/h),\qquad
 \operatorname{Aff}(P,Q)=\int\sqrt{dP\,dQ}.
 \quad}                                                           \tag{1}
\]
Consequently if the two shift distributions have supports of sizes \(K_0,K_1\) and opposite common parities, their two enlarged mixtures satisfy
\[
 \operatorname{TV}(\mathcal L_0,\mathcal L_1)
              \ge 1-C\sqrt{K_0K_1}\exp(-c\beta M/h).               \tag{2}
\]
In particular in the long regime \(h\asymp s\), the scale \(\beta s\) of the log list size is necessary up to constants for the specific enlarged comparison of SEED71qt. The true visible signed posterior has a different conditioning, as discussed in §3.

## Labels

**Conjectured** pending independent review. **Source-claims** for the preceding shell and simultaneous energy estimates. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in SEED41e-odds SEED71d-blanket SEED71qs-axial-ramps SEED71qt-short-list SEED71qu-visible-witnesses
do
    git show c77ad5745:"$N/YM-$f.md" | grep -n '^#'
done
~~~

### 1. Centering two ordinary shifts

As in SEED71qt §1, H contains D, **all** transformed off-rail links and independent seeds. The transformed field has the original Wilson law. At fixed q the observation is precisely that field with its selected rail-link phases shifted by \(-\pi q_i/h\) and all other coordinates retained. Indeed (D,w) recovers the shifted rail links, and conversely the latter give (D,w). Shifting phases by any real constants leaves the transported axes unchanged and preserves reference Haar by SEED71qs §1. Only the integral lattice shifts were used to define the discrete observations.

Compute the affinity by translating both densities to their common midpoint in these phase variables. This change of integration variables is made in the **whole** Haar integral, including the previously recorded continuous residue. For a field U write \(U^\pm\) for the fields obtained by adding \(\pm\theta_i\), \(\theta_i=\pi d_i/(2h)\), at all h selected steps on line i. With \(V=\beta\sum_f\operatorname{Re}U_f\), normalized using \(\mathcal Z=\int e^V dU\), the affinity is
\[
                \mathcal Z^{-1}\int
                \exp((V(U^+)+V(U^-))/2)\,dU .                     \tag{3}
\]
In particular we require no midpoint estimate on a fixed finite phase lattice.

Put \(W=h\sum_i\theta_i^2\) and \(w_f=\sum_{e\in f}\theta_{i(e)}^2\), summing only over selected edges on f. Then \(\sum_f w_f=6W\), \(w_f\le\pi^2/2\). For every selected edge there is a distinct face containing that edge and no other selected edge. Take the j face extending to the inward parallel neighbor in the free cube of SEED71d §2. This also works at the transverse boundaries of a facet. Its parallel neighbor lies strictly off the rail set by the definition of the transverse anchor box.

For a fixed small \(\eta>0\), call an endpoint good when
\[
                \sum_f w_f(1-\operatorname{Re}U_f^\pm)\le\eta W.
\]
Under the corresponding endpoint density in (3), failure has probability at most \(e^{-c_\eta\beta W}\) for sufficiently large \(\beta\). Indeed apply the independent subset argument of SEED71qu §2 with inclusion probabilities \(2w_f/\pi^2\) and SEED41e (3). The exponential moment at parameter \(\beta/\pi^2\) is at most \(e^{CW}\). Thus either failed endpoint costs at most \(e^{-c_\eta\beta W/2}\) in (3) by Cauchy, using the unit integral of the opposite density.

### 2. The midpoint gain on two good endpoints

Write \(P_\pm=U_f^\pm,\ P_0=U_f,\ A_f=(P_++P_-)/2\) on one face. The path from negative to positive endpoint has each moved link at its own constant angular speed \(|\theta_i|\) on parameter \([-1,1]\). The norm of the face second derivative is at most twice \(w_f\), since at most two links move. Hence
\[
         |A_f-P_0|\le w_f,\qquad
         |P_0-P_+|\le\sqrt{2w_f}.
\]
In the Euclidean quaternion inner product \((P_0-A_f)\cdot P_0\ge0\) by unit length. On every singly moved face this is \(1-\cos\theta_i\), at least \(2\theta_i^2/\pi^2\). Therefore
\[
  \sum_f\operatorname{Re}(P_0-A_f)
              \ge 2W/\pi^2-\sum_f w_f |1-P_0|.                    \tag{4}
\]

On the designated singly moved faces \(|P_+-P_-|=2|\sin\theta_i|\ge4|\theta_i|/\pi\). Multiply the squared inequality by \(\theta_i^2\) and compare through 1. Summing and using both endpoint tests gives
\[
        h\sum_i\theta_i^4\le C\eta W,\qquad
        \sum_f w_f^2\le 12h\sum_i\theta_i^4\le C'\eta W.
\]
Thus by Cauchy
\[
 \sum_f w_f |1-P_0|
 \le \sqrt{6W}\left[
     \Big(\sum_f w_f|1-P_+|^2\Big)^{1/2}
              +\Big(2\sum_f w_f^2\Big)^{1/2}\right]
 \le C''\sqrt\eta W.
\]
Choose \(\eta\) absolutely small before choosing the lower threshold for \(\beta\). Equation (4) then gives \(V(U)-(V(U^+)+V(U^-))/2\ge\beta W/\pi^2\). Bound the good part of (3) against the unshifted law. Adding the two exceptions proves (1).

For opposite parities, \(\sum_i d_i^2\ge M\). Expand the two mixtures inside the square root and use subadditivity of the square root. The sum of the square roots of the mixing weights is at most the square root of support size on each side. Finally \(1-\operatorname{TV}\le\operatorname{Aff}\). This proves (2), including nonuniform weights.

### 3. What is actually observed

In the enlarged experiment, the binary parity test controls S exactly since \(S'\) is known. At \(G=(C_L,Z,Y)\) that statement is unavailable. There is an actual parity test for the private sets with the witnesses of SEED71qu. For common parity p and true q, every opposite-parity competitor has \(|d_i|\ge1\) on all \(M_0\ge M/3\) first rails. Hence maximizing the visible score over both lists and retaining its parity has error probability at most
\[
                    2\max(K_0,K_1)\exp(-c'\beta M/h)              \tag{5}
\]
by SEED71qu (5), \(k\asymp h\) there and a union bound. In particular the signed gain of **giving p at G** is at most four times (5). As in SEED71qu §4, substitute the estimated parity into the conditional prediction at \(G,p\), with defaults in \([-1,1]\) on null components.

Neither (2) nor (5) gives a lower bound on the visible sign prediction. The latter controls only the additional price of p when the lists are sufficiently short. It leaves all ambiguity within parity classes.

## Not done / not checked

**GAP:** The enlarged comparison cannot by itself give vanishing signed cost with \(\log(K_0K_1)=o(\beta M/h)\). Its failure leaves the true between-group gain of SEED71qu (6) open. No continuum claim.

## Resume here

Keep the two hidden sign masses at the actual visible posterior separately. The overlap of two enlarged off-rail laws can be very small even if projection removes their distinction.
