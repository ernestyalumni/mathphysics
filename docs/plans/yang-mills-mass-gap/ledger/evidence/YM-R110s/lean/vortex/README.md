# A vortex on a given field: Lemma 1 of YM-R110sd in Lean

`vortex` (`VortexField.lean`) is the statement of Section 2 of `notes/YM-R110sd-window-detector.md` in the form that Section 3 needs. Lean 4.32.0 accepts the five files; it prints the axioms `propext`, `Classical.choice` and `Quot.sound` and no other. No `sorry`, no option for the kernel.

**Statement.** $U$ is an SU(2) field on a box, $S$ a set of sites that depends on the first two coordinates only and does not meet their last value. The plaquettes in $S$ are within $\tau$ of the signs of the twist of class a. The two small sides are at most $\Lambda$ and at least $\pi/\rho$, the core has the sides $A,B\ge1/\rho$, $\Lambda\rho\le R$, and $\Lambda^2\tau$ and $\rho$ are small. Then there are a field $U'$ and a field $M$ of imaginary quaternions with

1. $U'=U$ on every link that is not in $S$;
2. $U'=\pm U$ on every link of $S$ outside the core, with the sign $-1$ exactly on the links of the line above the core;
3. $|\varepsilon_pU'_p-1|\le C(\rho^2+\tau)$ and $|\operatorname{Im}(\varepsilon_pU'_p)-M_p|\le C(\rho^3+\tau)$ for the plaquettes in $S$, and $|M|\le C(\rho^2+\tau)$;
4. $M=0$ outside the core;
5. $|U'_kM(x+k)U_k'^{-1}-M(x)|\le C(\rho^3+\tau)$.

$C=10^9K_F^3R$ with $K_F=6\,(6\cdot80^2)^2$ depends on nothing but $R$.

**Differences from the paper proof.** The value of the action is not computed; the lemma only needs an absolute constant in its place, because the number of copies is chosen after it. The profiles are smooth at their ends ($\cos k\pi t$ in the place of linear functions), so there are no kinks and (5) holds everywhere. The map $\Omega$ is the normalized combination of $1,H_3,H_4,H_3H_4$ and not an exponential.

| File | Lines | Imports besides Mathlib | Content |
|---|---|---|---|
| `VortexAlg.lean` | 447 | none | products of unit quaternions to second order; the curvature of an interpolated field, formula (3) of the note (`curv`) |
| `VortexProfile.lean` | 350 | none | the profile functions and their first and second differences |
| `VortexLines.lean` | 437 | `Box`, `Gauss`, `Quat`, `Flat`, `NFQuat`, `NFGauge` (YM-R110x, YM-R110xb), `VortexAlg` | the lines $H_3,H_4$ of a field with small plaquettes; transport, anticommutation |
| `VortexMap.lean` | 461 | the files above | the map $\Omega$ from the lines, the pure gauge links and their slow change |
| `VortexField.lean` | 815 | the files above | the new field, `vortex` |

Before the proof the definitions were tested with numbers on random fields; five predictions held.
