# YM-N32 — Exact CPU conditional-projection control

The two independently written exact CPU reductions of the registered open Z2 cell passed at dimensions two, three and four. The four-dimensional graph has 131,072 physical states, with 24 plaquettes and 32 edges. Both the exterior cycle basis reader and the Opus regauged-toggle coset reader agree on every integer energy histogram, exterior class size, multiplicity of the entire Haar block-generator spectrum, and every rational conditional Rayleigh ratio at r=1,1/2,1/4,1/10. The Opus validation-only correction was frozen before data as described in independent-freeze.md.

The Haar four-dimensional spectrum has multiplicity one at zero, 32 at gap 3, and no states at energies 1 or 2. The full Haar gap is 3 in the registered one-update-per-vertex units. At positive coupling the sum of face characters gives the following variational upper bounds on the full invariant block-generator gap. All quantities use the exact full positive finite law, with no spin truncation.

| r | 3D face-sum ratio | 4D face-sum ratio | 4D individual-face ratio range |
| --- | --- | --- | --- |
| 1 | 3 | 3 | 3 |
| 1/2 | 2.64397636784 | 2.29576473575 | [2.58952917661,2.92747897312] |
| 1/4 | 1.68839455399 | 0.749943638512 | [1.79209724173,2.36455147382] |
| 1/10 | 1.12536224250 | 0.736779812371 | [1.30291061243,1.84463436920] |

The exact rational values, not the rounded display values, are in the JSON reports. The total face mode is substantially slower than any single face at these non-Haar 4D couplings. This illustrates the role of the trial space in a conditional-variance calculation. The full non-Haar gap has not been enclosed. N32c registers an independent limiting rank test for possible rare-state traps.

The primary 4D raw histogram is 280166400 bytes, SHA-256 0c48f0d280f8fe722fbaa21d4c3eea59e681f81680a50c94b0097dc08247e678. GPU bytewise replay is a separate pending check after the occupied devices release. The CPU result covers a single open unit cube (Z2) only. The tensor approximation for actual SU(2) and a common physical-scale variance constant remain open.
