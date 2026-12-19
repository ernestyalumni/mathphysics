# YM-DS4d — Reduced cube size thresholds using the actual correlation cutoff

Analytic refinement of the downstream constants in DS4c (b96ee6128, 07e7bc90b). No change to the DS4/DS4b endpoint coefficient or proof. This reduction applies also to the earlier DS2 comparison constants. Supplementary exact arithmetic is separately registered.

The previous sufficient cube threshold in DS4c used two very loose infinite sums: it discarded the cap at one in the cross-cube correlation and summed a bound proportional to s r_s starting from the smallest layer. Retaining the cap and restarting the layer recursion after its initial trivial regime sharply reduces the sufficient sizes.

## 1. Cross-cube row bound with the correlation cap

Write K=K_ell for the uniform full conditional response from DS4c, and choose any rational q with exp(-ell)<=q<1 (the arithmetic below uses q=1/(1+ell)). The residual covariance bound is one for s<=N+1, and at most min(1,K exp[-ell(s-N-3/2)]) for larger separation s. Choose an integer r0>=1 with K q^(r0-1)<=1. For s=N+1+r0+t with integer t>=1 the latter is at most q^t, because s-N-3/2=r0+t-1/2>=r0+t-1. The near origin count is at most (2N+2r0+3)^4. With M=N+1+r0, the far count of at most 80 s³ origins per shell gives

```
R <= (2N+2r0+3)^4
      + 80 [M³ S0 + 3M² S1 + 3M S2 + S3],
S0=q/(1-q),   S1=q/(1-q)^2,
S2=q(1+q)/(1-q)^3,   S3=q(1+4q+q²)/(1-q)^4.                 (1)
```

Here S_j=sum_(t>=1)t^j q^t. In particular the largest tail summand divided by N^4 is asymptotically O(1/((1-q)N)), not the cubic sum multiplied by K/N of the previous crude bound. Keeping the polynomial dependence on M is important. All normalized upper terms in (1) decrease with N for fixed ell,K,r0.

## 2. Layer recursion restarted at a controlled radius

The end-layer correlation obeys r_s<=min(1,K exp[-ell(s-7/2)]). Choose an integer s_*>=4 with K q^(s_*-4)<=epsilon_l, 0<epsilon_l<=1. Use the conservative replacement

```
r_s'=1 for s<=s_*,  r_(s_*+t)'=epsilon_l q^t for t>=1.
```

It bounds the actual r_s since s-7/2>=s-4. Let Gamma'_1=1 and Gamma'_s=1+(1-r_s')² Gamma'_(s-1) in the four-projection layer recursion. This choice gives Gamma'_(s_*)=1 and Gamma'_(s_*+t-1)<=t for all t>=1, by induction (each step adds at most one). The sequence using the tighter actual r_s is at least Gamma'. For s=s_*+t the deficit updates as

```
s-Gamma'_s <= (s-1-Gamma'_(s-1))
                    +2 epsilon_l q^t Gamma'_(s-1)
             <= (s-1-Gamma'_(s-1)) +2 epsilon_l t q^t .
```

Summing, and using the trivial deficit s-1<=s_*-1 at earlier s, gives

```
Gamma_s >= s-S,
S = s_*-1+2 epsilon_l q/(1-q)^2 .                           (2)
```

With epsilon_l=ell and q=1/(1+ell), the second term is 2(1+ell)/ell. The scale s_* grows like log(K/ell)/ell, rather than the previous crude K/ell² factor. The retained layer loss for four directions at collar thickness j is consequently

```
delta(j) <= 8j/(N-2j+1-S)
```

as before, now with the improved S.

## 3. Sufficient split threshold and registration

The weighted-to-unweighted comparison K_ell from DS4c, fiber constant and collar bound are unchanged. Choose integer j with K q^(j-1)<=.01; then epsilon_c(j)<=.01. Require

```
N>=198 K_0,    R/N^4<=18 using (1),
N>=S+2j-1+8j/(.19)^2 .
```

They imply C_F<=1.1, rho_bar<=.01+.19=.20, and eta²<=.20²*1.1*18=.792<.9². Thus the exact split condition rho_bar²+eta<1 follows. The row ratio in (1) is decreasing in N, so these three requirements can be satisfied by taking a finite threshold and enlarging it as needed for the fitting geometry/source cube choices. Nothing is assumed about a running coupling.

The exact size calculation (registration 562ebf3cf, code 864a28c89, output ledger/evidence/YM-DS4/output-sharp-sizes.txt) gives the following sufficient even cube sides at the same conservative endpoint constants of DS4c:

| Endpoint | ell | Near radius r0 | Layer restart s_* | Deficit S | j | Certified sufficient N |
|---|---:|---:|---:|---:|---:|---:|
| universal .32 | .005 | 1153 | 2219 | 2620 | 2077 | 467052 |
| W4F .37 | .012 | 488 | 862 | 1029.667 | 875 | 196686 |

All checks and registered predictions passed. At these sizes the exact bounds give C_F<=1.005 and 1.010 respectively, R/N^4<16.195 and delta<.0361 at both. With epsilon_c<=.01 and eta<.9, the split criterion is satisfied conservatively. These are sufficient theoretical sizes conditional on the proposed DS4 coefficient proofs, not measured optimal thresholds or practical lattice simulation volumes. The near-radius and layer-constant reductions explain the difference from the very loose earlier billion-scale to quadrillion-scale bounds. The new primary DS4 coefficient proofs and arithmetic still require independent-family audit.
