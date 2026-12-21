# N41F7c prospective exact cap-two center-pair and Fourier CRT budget

## Scope and immutable inputs

This CPU-only preflight prepares a proved integer range and actual admissible primes for the eventual reduced center-pair and sparse invariant Fourier contraction. It reads only the already structurally and independently verified F6 center H/PH coefficient arrays, the existing exact physical cap-two central Gram and mean arrays, and the future independently verified cap-two pure representation product map. It does not evaluate any pair, any physical moment polynomial, any physical ancestor, or any GPU. Do not run until the complete F7b map and its independent verification are sealed, and a separate independent integer/rational preflight reader is frozen.

Fixed input manifest hashes before the map stage are:

- F6 complete zero/center coefficient bundle: c4edd5f2268f5440b949300bf4e30dc10720c27903fc6770344327acec157e29 (final 4ed0dd8c5).
- E2c physical cap-two Gram/mean bundle: eeb877b1b84c086f0a327867d2577d8e0d27bbd5920328189e97d879ed8e93f4.

These two have the same exact grid20 coefficient list, complete output basis and the directed physical coefficient table. The map input is the separately sealed F7b complete cap-two pure map, manifest SHA-256 b5f0e65caa98a7442deb257a3ad1ac41a900fca2e6430ab2179159e41136e0a8, sparse map SHA-256 848b7c729a86d126f9aa0f5010ded7e4928a12c87d856f0d72f36b77a00d7d89, independent complete receipt 3207df94efb9. These exact input seals and independent preflight adapter 1fe8de6d are frozen before dispatch. A missing map seal, changed center/Gram manifest or changed file hash is unresolved. The script checks all actual relevant center H/PH block files and stats by hash, dimensions, global center-key coverage, support counts, exact rational rows; the Gram/mean shape and file hashes; and the complete sparse product map keys/support/order and seal. It uses the already independently verified complete label and map contents as prerequisites. No physical pair-result value is available to or used by the script.

Source center_crt_budget_cap2.py calculates the following exact budget by streaming sparse arrays. It records the maximum exact component row norm of H and PH over all630 center rows, rather than a dense tensor norm.

## 1. Reduced coefficient and Fourier denominator clearing

For any rational complex array X, denote by \(D(X)\) the lcm of denominators of every real and imaginary component. H and PH are the actual transformed total-center coefficient rows of F6, not the raw zero-weight rows. Wy,G,W0,my,mg are the exact central pairing and mean maps of E2c, with the two means transposed to their resident row convention.

As in E2b, a proved scalar clearing of each reduced mean or pair coefficient is respectively

\[
\begin{array}{c|l}
 M & D(H)D(m_y)^3D(m_g)\\
 Z & [D(H)D(m_y)^3]^2D(G)\\
 U & [D(H)D(m_g)]^2D(W_y)^3\\
 V & D(H)^2D(W_y)^3D(G)\\
 U_0 &[D(PH)D(m_g)]^2D(W_0)\\
 V_0 &D(PH)^2D(W_0)D(G).
\end{array}
\]
Every finite monomial term in the respective bilinear pair expression has denominator dividing that product. Restricting to actual fixed-label rectangular Gram blocks does not add any rational factors. The full center transformation and total-color coefficient dual factors are already included in the *exact input* H/PH entries; no additional spin recoupling is performed in the modular pair kernel. Therefore the lcm of these six clearings is a valid common reduced-coefficient denominator \(D_{\rm red}\). The lcm of only the five quadratic clearings is \(D_{\rm pair}\). Let \(D(S)\) be the actual lcm of rational weights of the complete F7b reduced-pair-to-invariant sparse map. The common final Fourier clearing is
\[
 D_{\rm F}=\operatorname{lcm}(D_M,D_{\rm pair}D(S)).
\]
The mean identity between total R=0 and the invariant Fourier basis was checked at cap one and is the exact linear identity proved in F7. The dimension factor of formula (5) is already in S. It must not be charged or applied twice. This is a direct array-denominator proof independent of actual contracted values. If a production modular implementation performs further rational recoupling, include its additional denominators in a separate prospective preflight.

## 2. Absolute reduced pair bound and Haar Fourier bound

For one center row X write \(L(X)=\sum(|\Re X_k|+|\Im X_k|)\), let h,ph be their respective maxima over all630 rows, and \(w,g,w_0\) the maximum component column sums of the three global bilinear Gram matrices. For two mean vectors let \(m,f\) denote the maximum component sums of their entries. These quantities are exact rational max/sum computations on the sealed arrays. A rectangular Gram block restriction only decreases a column-sum upper. Applying the bilinear axis contraction and the component-sum dot inequality gives separate uniform absolute reduced-component bounds
\[
 h m^3 f,\quad (h m^3)^2g,\quad (h f)^2w^3,\quad
      h^2w^3g,\quad (ph f)^2 w_0,\quad ph^2w_0g
\]
in moment order M,Z,U,V,U0,V0, even when the coefficient table is a signed algebraic surrogate. Thus \(B_{\rm red}=\lceil D_{\rm red}\max(\text{these six bounds})\rceil\) is a rigorous common integer range on the reduced coefficients. It can permit independently reconstructing individual or all reduced pair values if the physical acquisition decision uses this range.

For the final Fourier coefficients one need not multiply a huge crude sum of product-map weights. The complete 1359 invariant basis functions \(F_\ell\) are mutually orthogonal in the Hermitian product Haar inner product on the three ancestor quaternions, as proved in N41F. Use the reviewed uniform absolute bound below 245 for the six raw physical-grid20 finite moment functions at this coupling and K<=5, from 6bd6d5b32 and the higher-grid result 560db0081. It applies to the entire real unit-quaternion ancestor domain, with the fixed rational signed coefficient surrogate. Then for every coefficient \(z_\ell\),
\[
 |z_\ell|\le245/\|F_\ell\|_{L^2(\mathrm{Haar}^3)}.
\]
The norm is exact independent of any physical coefficient result.

For an original degree j and conjugation color R, denote \(g_b=1/\binom jb\) (E0 averaged spin basis metric). Haar Schur orthogonality gives the Hermitian squared norm of one forward matrix entry \(D^j_{ab}\) as \(g_b/(g_a(j+1))\), with distinct entries orthogonal. For the local color vector compute for its highest position zero:
\[
 h_{j,R}=\sum_{(j,a,b),w\in{\rm color\_inverse}(j,R,0)}
                |w|^2\frac{g_b}{g_a(j+1)} >0.
\]
Under the separate local conjugation action the full Hermitian value Gram is \(h_{j,R}\binom RA\delta_{AB}\); this follows by Schur invariance in the exact averaged basis. For each allowed trivalent invariant target \(\ell=(\mathbf j,\mathbf R)\) the exact E1 dual singlet expansion consequently gives
\[
 \|F_\ell\|^2 = \frac{\prod_i h_{j_i,R_i}}{\|I_{\mathbf R}\|^2},
 \qquad
 \|I_{\mathbf R}\|^2=\sum_A I_A^2\prod_i\binom{R_i}{A_i}^{-1}.
\]
This is the Hermitian norm of the actual nonorthonormal invariant basis value function, not the Euclidean norm of its coefficients. Different color labels and original Fourier spins remain orthogonal. Calculate all 1359 exact positive rational squared norms, record their minimum and corresponding key. Define \(B_{\rm F}\) by the exact integer inequality \(B_{\rm F}^2\min_\ell\|F_\ell\|^2\ge(245D_{\rm F})^2\), taking the least nonnegative integer B that satisfies it. This uses exact integer square-root arithmetic with upward correction. It bounds both final real and imaginary coefficient components after D_F clearing and requires no inference about chart monomial coefficient size. The sparse chart-basis transformation can be applied after reconstructing Fourier coefficients and thus does not enter this modular range.

## 3. Exact prime inventories and independent source verification

Compute a common exclusion lcm from all actual input H/PH, Gram/mean, sparse map denominators and both clearings. At each inventory start at 2147483647, take descending distinct odd primes proved by exact trial division, greater than 2^30 and coprime to the exclusion lcm, until the exact prime product exceeds twice the chosen bound. Emit three complete inventories:

- Fourier-only: target \(B_{\rm F}\) using \(D_{\rm F}\) for final Fourier outputs. This is sufficient if all raw pair residues are checked modulo the selected primes and any direct rational reduced controls are compared modulo those primes.
- Reduced-only: target \(B_{\rm red}\) using \(D_{\rm red}\), if a separately registered stage reconstructs the reduced coefficients themselves.
- Combined: target \(\max(B_{\rm F},B_{\rm red})\), allowing both classes to be uniquely reconstructed using their respective separate clearings.

The PI must select the prospective physical acquisition inventory before any modular pair output, according to the required outputs. A smaller set may suffice for Fourier reconstruction but says nothing about unique raw reduced pair CRT if its separate range is not reached. No pair- or coefficient-dependent prime extension after data.

The output receipt records all input manifest hashes, exact support counts, per-array denominator and component bounds, individual reduced scalar clearings, both common clearings, map lcm, min Haar norm and key, both exact scaled bounds, prime exclusion lcm, all three ordered inventories and their strictly positive margins. It is a deterministic checked host arithmetic record, no numerical moment evaluation. Independently derive these exact denominator/norm/bound calculations and verify the whole receipt, including E0 norm formula and every prime/exclusion, before any physical modular acquisition. If the independent reader uses its own equivalent exact formulation, compare every rational bound and selected prime/order or record an independently greater proved safe bound with a prospectively frozen choice. Do not silently weaken the arithmetic certificate.

One niced desktop CPU, 300 s wall, 512 MiB virtual memory, fresh ym-mon and recorded claim/release after both sources and input receipts freeze. No GPU. From this evidence directory:

    python3 -B center_crt_budget_cap2.py SEALED_F6_DIRECTORY SEALED_E2C_GRAM_BUNDLE SEALED_F7B_MAP_DIRECTORY MAP_MANIFEST_SHA NEW_PREFLIGHT_JSON

Preserve logs, exact receipt and any failure; no retries using altered bounds after observing pair data. This stage requires no physical pair output and authorizes none. The later complete center-pair compute/independent verification, invariant map application and continuum-relevant uniform signed row proof remain separate.
