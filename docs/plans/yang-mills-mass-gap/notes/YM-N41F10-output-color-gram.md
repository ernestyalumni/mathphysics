# YM-N41F10 — optional diagonal output-color path Gram for total-center pairs

## Scope

The verified F6 complete cap-two ancestor center H/PH export provides 630 rows, and the F8 pair design uses the exact output magnetic-charge sectors. The optional further reduction here couples the *output* colors as well as the ancestor colors. For a fixed output local color tuple and coupling path, the central bilinear Gram becomes a product of small degree-multiplicity Grams times one exact metric factor, with no pairing to other paths. This can be useful if the existing F8 charge-sector pilot is too costly. It also gives exact zero/nontrivial-color selection controls for several raw moments. This is a paper derivation; the current pair pilot and its already frozen design are unchanged. No higher-spin output transform or new numerical acquisition is made here.

Use twice-spin labels throughout, including total color R even. The dependencies are E2c-color-stream a82e3c2c9, F4 b3eb65809/d03a3626c and its full cap-one coefficient regression 225b9d7e5, F6 all-block center output 4ed0dd8c5. The local magnetic laws remain independent central laws in their correct product pairing. The finite rational coefficient surrogate may be signed; the representation identities below are bilinear algebraic identities and need only its invariance.

## 1. Output total color is determined by ancestor total color

Let the complete open H polynomial, expressed in the F4 total-coupled ancestor value basis, be
\[
 H(x,g,Y)=\sum_{R,A,\mu} X_{R,A,\mu}(x) h_{R,A,\mu}(g,Y),
\]
where each total-color value column X transforms in the corresponding \(V_{R/2}\). The simultaneous conjugation invariance of H for every x,g,Y means that the coefficient vector h transforms contragrediently to X in the common group action on (g,Y). This stronger coefficient equivariance follows from the linear independence of the original ancestor matrix coefficients and the invertible total-color value transformation, as in F4.

Expand the output functions in any complete coupled color value basis with total label S and magnetic position B, obtained by separate E0 colors on each of the three Y variables and g, followed by a chosen binary coupling tree. The raw ancestor-and-output coefficient tensor is an invariant under the common action before evaluating any arguments. Its pairing between R and S is zero unless R=S and the magnetic dual weights sum to zero (positions A+B=R for equal twice-color R). For the retained ancestor center A=R/2, only the output total color R with position B=R/2 can occur. This is stronger than zero total output magnetic charge alone; the latter is the exact support condition already used in F8.

The following exact consequences apply before any norm or approximation:

- M averages all output variables and leaves only total ancestor R=0.
- Z averages all three Y variables in their independent central laws, leaving g in its local color R and center position. The nontrivial output-Y colors have zero averages.
- U averages g, so only the three-Y coupled total color R and center position remain.
- U0 averages g and projects the Y variables onto their common color zero. It vanishes identically on every total ancestor R>0. Hence every reduced U0 pair outside R=0 is exactly zero, independent of the coupling values and without a tolerance.
- V0 uses the invariant compact projection of all Y variables and leaves g in its local color R and center position, while retaining all original Y degree/color multiplicities.

All mean and projection operators just used intertwine the common conjugation group action. A scalar invariant cannot be obtained from a nontrivial irreducible coefficient vector. These statements remain true for the signed central coefficient surrogate, since its integration and Haar projection are still equivariant.

A read-only check of the already sealed exact F4 physical cap-one reduced pair coefficients (SHA 175e214999a1320422979601390ce1821beba0e8f03229b3f2afb6f40ba13fd8) confirms this U0 selection exactly. The logical and nonzero counts by twice-color R=0,2,4,6 were respectively (225,225), (441,0), (64,0), (1,0). All 506 nontrivial-color U0 entries are zero; the entire source data were already independently reduced in F4r. This is a representation check on existing evidence, not a new measurement. For a first cap-two check, U0 can still be fully emitted, requiring these predicted structural zeros rather than dropping them silently.

## 2. Local value Gram and coupled-path diagonal identity

For a fixed output variable with central law and original degree n, use E1's local color value column \(f^n_{r,A}\). E2c-color-stream proved the exact central bilinear color Gram
\[
 E f^n_{r,A} f^m_{s,B}
   =\delta_{rs}\Gamma_r[n,m] J_r[A,B],\qquad
 J_r[A,B]=(-1)^A\binom rA\,1_{A+B=r}.                         \tag{1}
\]
This is the **value** covariance in the E0 averaged basis, not the coefficient-side metric of F4. The local basis metric is \(G_r=\operatorname{diag}(1/\binom rA)\). Let w be the SU(2) element sending \(e_0\mapsto e_1,e_1\mapsto-e_0\), and \(W_r=D^r(w)\). Its action on the averaged basis is \(v_A\mapsto(-1)^A v_{r-A}\), so
\[
 J_r=G_r^{-1}W_r^{\mathsf T}.                                \tag{2}
\]
This expression keeps both the value-side inverse metric and the required signs.

Fix the four local output colors \(\mathbf r=(r_1,r_2,r_3,r_g)\), and couple them successively through fixed intermediate twice-spin labels \(\ell_1,\ell_2\) to total R, a path \(\alpha\). All permitted paths are retained. Let \(C_\alpha:V_{R/2}\to\bigotimes_i V_{r_i/2}\) be the composed E0 embedding and \(B_\alpha\) its metric dual. Write \(G_\times=\bigotimes_iG_{r_i}\). Orthogonality of the E0 pair couplings gives
\[
 C_\alpha^{\mathsf T}G_\times C_\beta
       =\delta_{\alpha\beta}\, s_\alpha G_R ,
 \qquad
 B_\alpha=(s_\alpha G_R)^{-1}C_\alpha^{\mathsf T}G_\times ,
\]
where distinct total labels also have zero overlap; \(s_\alpha>0\) is the product of the three successive E0 norm scales. This follows by applying the pair identity \(C^T(G_r\otimes G_s)C=s_{r,s;R}G_R\) successively; different intermediate paths are orthogonal at the first differing irreducible channel and remain so after subsequent coupling. Therefore
\[
 B_\alpha G_\times^{-1}B_\beta^{\mathsf T}
   =\delta_{\alpha\beta}\,s_\alpha^{-1}G_R^{-1}.
\]
The composed dual intertwiners satisfy \(B_\beta W_\times=W_S B_\beta\), \(W_\times=\bigotimes_iW_{r_i}\). Using (2) yields the exact **bilinear** identity
\[
 B_\alpha\left(\bigotimes_i J_{r_i}\right)B_\beta^{\mathsf T}
   =\delta_{\alpha\beta}\,s_\alpha^{-1}J_R .                   \tag{3}
\]
In particular no Euclidean orthonormalization can be inserted into these rational E0 coordinates, and the inverse factor \(s_\alpha^{-1}\), not \(s_\alpha\), is required. Each B here defines a coupled *value function* from the local value functions; the forward coefficient transformation uses the transpose of the corresponding composed C embedding.

For each fixed \(\mathbf r,\alpha\), original degree labels \(\mathbf n=(n_1,n_2,n_3,n_g)\) may vary over the supported multiplicities. Denote the coupled value function by \(F_{\mathbf n,\mathbf r,\alpha,R,A}(g,Y)\). Local centrality first forces the four local color labels to match between the two copies; independent local laws produce \(\prod_i \Gamma_{r_i}[n_i,m_i]\). Equation (3) on the remaining magnetic indices then says
\[
 E F_{\mathbf n,\mathbf r,\alpha,R,A}
   F_{\mathbf m,\mathbf s,\beta,S,B}
 =\delta_{\mathbf r\mathbf s}\delta_{\alpha\beta}
   \left(\prod_i\Gamma_{r_i}[n_i,m_i]\right)
          s_\alpha^{-1}J_R[A,B],                             \tag{4}
\]
with total color equality included in path matching. The local laws for g and the three Y chords can differ; only the corresponding multiplicity Gram factors change. No computation over pairs of different paths is necessary.

## 3. Reduced center pair contraction

Transform each V center row H indexed by \((R,R/2,\mu)\) to the above coupled output value basis using the exact coefficient-forward map. By section 1 only its output total R and center position survive, with all local colors, paths and degree multiplicities retained. Let \(u_{\mu,\mathbf r,\alpha}\) be its coefficient vector over the supported original degrees \(\mathbf n\) in a fixed color/path block. Formula (4) gives the exact center pair coefficient
\[
 C^{V}_{R,\mu\nu}
   =\sum_{\mathbf r,\alpha:\,{\rm total}\ R}
     \frac{(-1)^{R/2}\binom{R}{R/2}}{s_\alpha}\,
          u_{\mu,\mathbf r,\alpha}^{\mathsf T}
           \left(\bigotimes_i\Gamma_{r_i}\right)
          u_{\nu,\mathbf r,\alpha}.                          \tag{5}
\]
This is a bilinear tensor-product Gram on degree multiplicities alone. Its prefactor has the physical **output value** covariance sign, not the ancestor coefficient-side ratio used to reconstruct other ancestor magnetic weights. The latter is a distinct F4 operation. The F4 formula (5) center-product dimension factor R+1 also belongs to the later invariant multiplication, and must not be inserted here.

A fixed output local-color/path block has at most
\[
 (K-r_1/2+1)(K-r_2/2+1)(K-r_3/2+1)(4K-r_g/2+1)
          \le (K+1)^3(4K+1)
\]
degree multiplicity entries, at most 243 for cap two. For a group of 204 ancestor center rows, one maximum dense complex residue block would need 204*243*8=396,576 bytes; four such buffers only 1,586,304 bytes before local maps and pair result. The number of distinct color/path blocks and the basis transformation cost can still be substantial; no runtime estimate follows. The advantage is that applying the Gram across the output no longer mixes different local color tuples or coupling paths, and each remaining axis map is a small degree-multiplicity matrix. The original F8 charge-sector arrangement is a valid independent alternative.

The Z and U mean reductions admit the same idea on the remaining g or three Y colors, respectively, with their actual mean rows paid before pairing. In V0 the compact Y invariant Gram is already the earlier E2c-color-stream factorized three-color map; the remaining shared g local color must be R, so its center value pairing gives the corresponding multiplicity factor. U0 is confined to ancestor color zero as proved above. These paths retain every degree and local color multiplicity in their actual subspaces.

## 4. Prospective verification before use

This is an optional future optimization, not a change to the registered F8 direct charge-sector proof or its measurements. Independently check (3) with E0 exact binomial embeddings/dual maps for a small complete tuple of local colors, including at least one repeated total color with distinct intermediate paths. Compare every selected coupled bilinear coefficient to the directly expanded local color magnetic Gram, and explicitly detect substituting \(G\) for \(G^{-1}\), omitting the norm-scale factor, or conflating distinct paths. Verify the output-center selection of h via the full source equivariance or direct complete coefficient rows. The previously verified cap-one U0 zeros above are a required regression. Then a separately frozen cap-one full reduced pair comparison against F4r's exact values would test all six output-color contractions. Only if that passes should a higher-cap transform capacity pilot and exact parallel output-pair test be registered. The exact physical sign and continuum scale proof remain later independent tasks.
