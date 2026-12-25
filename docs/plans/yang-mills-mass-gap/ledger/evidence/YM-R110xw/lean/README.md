# YM-R110xw: one detector on the circle (Sections 4 and 5 of the note YM-R110xv)

Author: `claude-mac-a` (Claude Opus 5.6), December 25, 2026. This is the step "Formalization of Sections 4 and 5, with Lemma 3 as a
hypothesis" of the list *Not done* in YM-R110xv, in the form of the remark of its Section 4: one detector on the circle, no
chessboard estimate.

## Result

Lean 4.32.0 with Mathlib, compiled in the container of YM-R110x; every statement below is on the three standard axioms
(`propext`, `Classical.choice`, `Quot.sound`). No file of the November source is imported.

**`YMR110x.Det.detector`.** Let `β ≥ 0`, `l = 2h`, `y > h`, and take `K + 1` independent copies of the SU(2) lattice field. Let `O` be a
measurable function, `0 ≤ O ≤ 1`, of the links of all copies in the cell `[0, h] × [0, h]` (directions 0 and 1) times the small
torus, without the links on the sides of the cell. Let `f = stack β a b = exp (-2 β Σ a0(U_p))`, where `p` runs over the plaquettes of
copy 0 in the plane (0, 1) at one point `(a, b)` of the cell, `1 ≤ a, b ≤ h - 2`. Let `c` be any real number. Then

    (1 + 2c) · λ₁^h · λ₀^(K h)  ≤  λ₀^((K+1) h) + 2 ( I4 · λ₀'^((K+1) l) )^(1/4).

- `λ₀`, `λ₁`: the largest eigenvalues of the transfer matrix on the circle `y` for the sectors 1 and -1 of the center symmetry, that is
  the largest members of the families that read `Abox l 1 β` and `Abox l (-1) β` on the circle `y`. `λ₀'`: the same as `λ₀` on the
  circle `2y - l`.
- `I4 = I4 β (O - c f)`: the integral over the fields on the box `(l, l, l, l)` in class a of the product of the four reflected copies of
  `O - c f` with the Wilson weights of the `K + 1` copies. It is not divided by the partition function. In the notation of the
  note, `I4 = Z_a(ℓ, ℓ)^(K+1) N_0(O - c f)^4`.

**`detector_flux`.** With `ΔE(y) = log (λ₀/λ₁)` and `q = ( I4 · λ₀'^((K+1) l) / λ₀^(2 (K+1) l) )^(1/4)`, and `c ≥ 0`,

    log ( (1 + 2c) / (1 + 2q) )  ≤  h · ΔE(y).

**`detector_tension`.** If the cost of the box `(3l, 6l)` of `Abox l 1 β` is at most `.0084` (the criterion of the small-torus
theorem) and `y = 2^i · 3l`, then for every `j`

    2^j ( log ((1 + 2c) / (1 + 2q)) / h  -  (2/3) flDelta i / y )  ≤  ΔE(2^j y),        flDelta i = (11/24) (.02016)^(2^i).

So a detector with `q < c` whose left side is positive on **one** circle gives a string tension on that lattice.

## What is a hypothesis

The theorems hold for every `O` and `c`. They say something only if `q` is smaller than `c`. **That there is such a detector is not
proved here.** It is Lemma 3 of the note (cancellation on the cube), a paper proof that rests on (S′) and (M). The other
hypotheses say that the eigenvalues exist: `Reads …` or `Strip …`. They follow from `strip` in `Transfer.lean` (YM-R110x) as soon as
`Abox l ε β` is not 0 on one box; for `ε = 1` this is always so. `detector_tension` also assumes the cost of the box `(3l, 6l)`.

**What it does not say.** Nothing about `ℝ⁴`, and nothing about the mass gap: a string tension does not bound a gap from below. The
small torus stays small. No statement here is uniform in the cutoff by itself.

## The files

| File | Lines | Imports | Content |
|---|---|---|---|
| `DetKer.lean` | 309 | `WinGap` | no lattice: `BK` (bounded measurable kernels), `sqK` (S Sᵀ), `hs` (square of the Hilbert-Schmidt norm); **`quad_le_loop`** (x^(2k) ≤ Tr (S Sᵀ)^k), `loop_le_hs`, `pair_le`, `root_limit` |
| `DetWin.lean` | 410 | `DetKer` | no lattice: `winK`, the kernel of several steps with a function of the links between them; `winK_lin`, `winK_dom`, `winK_rev` (backwards = transposed), `winK_twist` (a symmetry in one step), `one_pair`; `hom_mp` (a surjective homomorphism of compact groups preserves the Haar measure) |
| `DetUnit.lean` | 280 | `DetWin`, `Slices` | no lattice: `path`, a closed chain cut into units of a window, its reflection and the rest; `path_mp`, `closed_units`, `units_loop` |
| `DetCopy.lean` | 220 | `DetUnit`, `WinState` | `K` copies of the lattice field: `stepK`, `iter_prod`, `int_prod`; `FI β L Φ` (integral with the Wilson weights, class a); `box_units`, `box_loop`, `box_pair` |
| `DetCell.lean` | 445 | `DetCopy` | maps of fields: `rdT` (read a block of times), `rfT` (reflect the time), `swF` (exchange the directions 0 and 1), `shT` (translate); `FI_swap`, `FI_shift`; `kerE`; `col_loop`, `col_one`, `col_pair`, `one_hs` |
| `DetChain.lean` | 214 | `DetCell` | `InCell` (functions of the cell), `atB` (the detector at a place of the circle), `I4`, `I4_eq`; **`chain_bound`**: steps 4 to 6 below |
| `DetFlip.lean` | 240 | `DetChain` | `stack`, the change of the sign of a stack of plaquettes as a function; `z0`; **`stack_twist`**: it inserts the center symmetry of copy 0 |
| `DetTop.lean` | 192 | `DetKer`, `Transfer` | `sector` (a real top eigenfunction with the sign of the sector, and the bound for all functions with this sign), `sector_abs`, `box_le` |
| `DetMain.lean` | 338 | `DetFlip`, `DetTop` | `quad_bound`, `I4_nonneg`, **`detector`** |
| `DetTension.lean` | 91 | `DetMain`, `Tension` | `relErr`, **`detector_flux`**, **`detector_tension`** |

Compile order, after the files of YM-R110x and those of YM-R110xk and YM-R110xm:
`DetKer DetWin DetUnit DetCopy DetCell DetChain DetFlip DetTop DetMain`. `DetTension` also needs `Spectra.lean` (YM-R110xj) and
`Tension.lean` (YM-R110xv), which are not in this tree yet.

## The proof

Let `T` be the transfer matrix of the `K + 1` copies on the circle `y`, `S_F` the kernel of `h` steps with a function `F` of the cell, and
`φ` the product of the top eigenfunction of the sector -1 in copy 0 and of those of the sector 1 in the other copies.

1. `<φ, T^h φ> = λ₁^h λ₀^(K h)`, and `<φ, S_f φ> = -<φ, T^h φ>`: the function `f` changes the sign of a stack of plaquettes, and this is
   the center symmetry of copy 0, moved to the end of the window (`stack_twist`).
2. `|1 - 2O| ≤ 1` and the kernels are not negative, so `<φ, S_{1-2O} φ> ≤ <|φ|, T^h |φ|> ≤ λ₀^((K+1) h)` (`sector_abs`).
3. With `e = O - c f` this gives `(1 + 2c) λ₁^h λ₀^(K h) ≤ λ₀^((K+1) h) + 2x`, `x = <φ, S_e φ>`.
4. `x^(2k) ≤ Tr (S_e S_eᵀ)^k` for even `k` (`quad_le_loop`). This trace is a box with the sides `k l` and `y`, with `2k` copies of `e` in a
   column (`col_loop`).
5. Exchange the directions 0 and 1. The column becomes one kernel `D` of `h` steps, followed by `y - h` steps without a function, so by
   the Cauchy-Schwarz inequality the square of the trace is at most `Tr D Dᵀ · Tr T'^(2(y-h))` (`col_pair`).
6. `Tr D Dᵀ` is a box with the sides `l` and `k l`. Exchange the directions again: it is a closed chain of `k` equal kernels, so at most
   `I4^k` (`col_loop`, `loop_le_hs`).
7. `Tr T'^(2(y-h))` is the partition function of the box with the sides `2y - l` and `k l`, at most `(const · λ₀'^(k l))^(K+1)` (`box_le`).
8. Let `k → ∞` (`root_limit`): `x^8 ≤ (I4 · λ₀'^((K+1) l))²`.

No chessboard estimate, no trace class operators and no tensor products of Hilbert spaces are used, only kernels and the
Cauchy-Schwarz inequality.

## Remarks on Sections 4 and 5 of the note

No error was found. Four details:

- `c₀ ≥ 0` is not needed for the inequality, and `y > h` is enough (the note has `y ≥ ℓ`).
- The square of the trace is bounded with two Hilbert-Schmidt norms. This gives the same exponent as `‖D‖ Tr T_2^(y - ℓ/2)` in the
  remark of Section 4, without the operator norm.
- The error has the factor `λ₀(2y - ℓ)^(Kℓ) / λ₀(y)^(2Kℓ)` where the note has `e^(-p K ℓ²)`. By the identity of its Section 6
  the quotient of the two is at most a number that tends to 1 for `y/ℓ → ∞` at fixed `K`, under the criterion. This
  comparison is an argument on paper, not in Lean.
- A stack inside the cell needs `h ≥ 3`.

Nobody but the author has read these files.
