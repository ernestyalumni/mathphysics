import RareStep
/-!
# YM-GLUE8L: the exploration, by induction on the unrevealed cells

`explore`: for two copies `x`, `x'` that agree off `Λ` and off `I`, the means of `g` given the values off `Λ` differ by at most the potential `pot`
plus the conditional means of the tally of regions with many bad cells.

* `Const`: the conditions on the constants.
* `seen`: the bad cells of `I` that are decided by the values off `Λ`;  `tried`: the cells off `Λ` at distance exactly 2 from a cell of `I`.
* `pot`: `c t^|I| v^|tried| 2^-|seen x| 2^-|seen x'|`.  A trial and a test do not increase its mean; at the end it is at least 1, unless many cells of
  `I` are bad.
-/
set_option autoImplicit false
set_option linter.unusedSectionVars false
noncomputable section
open MeasureTheory Finset Function
open scoped ENNReal

namespace Rare

variable {V : Type} [Fintype V] [DecidableEq V] {D : Cells V} {X : V → Type} [∀ v, MeasurableSpace (X v)]

/-- The conditions on the constants: `t` is the price of a cell of `I`, `v` the reward for a trial, `l` the threshold for a test. -/
structure Const (a b : ℕ) (δ t l v r : ℝ) (n₀ : ℕ) : Prop where
  t1 : 1 ≤ t
  l0 : 0 ≤ l
  l1 : l ≤ 1
  v0 : 0 < v
  v1 : v ≤ 1
  r1 : 1 ≤ r
  test : t ^ b * (1 - l / 2) ≤ 1
  trial : v * (1 + (t - 1) * (δ + 2 * l)) ≤ 1
  grow : r ^ 2 ≤ t * v ^ a
  many : 4 ≤ r ^ n₀

open Classical in
/-- The bad cells of `I` that are decided by the values off `Λ`. -/
def seen (D : Cells V) (good : V → Finset V → Set (∀ v, X v)) (Λ I : Finset V) (x : ∀ v, X v) : Finset V :=
  I.filter fun Q => Disjoint (D.ball Q 2) Λ ∧ x ∈ bad D good Q

open Classical in
theorem mem_seen {good : V → Finset V → Set (∀ v, X v)} {Λ I : Finset V} {x : ∀ v, X v} {Q : V} :
    Q ∈ seen D good Λ I x ↔ Q ∈ I ∧ Disjoint (D.ball Q 2) Λ ∧ x ∈ bad D good Q := by
  unfold seen
  exact mem_filter

/-- The cells off `Λ` at distance exactly 2 from a cell of `I`. -/
def tried (D : Cells V) (Λ I : Finset V) : Finset V := Λᶜ.filter fun v => ∃ w ∈ I, D.d w v = 2

/-- The potential. -/
def pot (D : Cells V) (good : V → Finset V → Set (∀ v, X v)) (c t v : ℝ) (Λ I : Finset V) (x x' : ∀ v, X v) : ℝ :=
  c * t ^ I.card * v ^ (tried D Λ I).card * (1 / 2) ^ (seen D good Λ I x).card * (1 / 2) ^ (seen D good Λ I x').card

theorem pot_num {c t v : ℝ} (hc : 0 ≤ c) (ht : 1 ≤ t) (hv0 : 0 < v) (hv1 : v ≤ 1) {n n' j m m' i k k' g q q' s : ℕ} (h1 : n' ≤ n + j)
    (h2 : m + i ≤ m') (h3 : k + g ≤ k') (h4 : q + s ≤ q') :
    c * t ^ n' * v ^ m' * (1 / 2) ^ k' * (1 / 2) ^ q' ≤
      c * t ^ n * v ^ m * (1 / 2) ^ k * (1 / 2) ^ q * (t ^ j * v ^ i) * (1 / 2) ^ g * (1 / 2) ^ s := by
  have t0 : 0 < t := by linarith
  have a1 : t ^ n' ≤ t ^ n * t ^ j := by rw [← pow_add]; exact pow_le_pow_right₀ ht h1
  have a2 : v ^ m' ≤ v ^ m * v ^ i := by rw [← pow_add]; exact pow_le_pow_of_le_one hv0.le hv1 h2
  have a3 : (1 / 2 : ℝ) ^ k' ≤ (1 / 2) ^ k * (1 / 2) ^ g := by
    rw [← pow_add]; exact pow_le_pow_of_le_one (by norm_num) (by norm_num) h3
  have a4 : (1 / 2 : ℝ) ^ q' ≤ (1 / 2) ^ q * (1 / 2) ^ s := by
    rw [← pow_add]; exact pow_le_pow_of_le_one (by norm_num) (by norm_num) h4
  calc c * t ^ n' * v ^ m' * (1 / 2) ^ k' * (1 / 2) ^ q'
      ≤ c * (t ^ n * t ^ j) * (v ^ m * v ^ i) * ((1 / 2) ^ k * (1 / 2) ^ g) * ((1 / 2) ^ q * (1 / 2) ^ s) := by gcongr
    _ = _ := by ring

theorem pot_end {a b : ℕ} {δ t l v r c : ℝ} {n₀ M n m k k' : ℕ} (K : Const a b δ t l v r n₀) (hc : 0 ≤ c) (hcM : 1 ≤ c * r ^ M)
    (hM : M ≤ n) (hm : m ≤ n * a) (hk : n₀ * k < n) (hk' : n₀ * k' < n) : 1 ≤ c * t ^ n * v ^ m * (1 / 2) ^ k * (1 / 2) ^ k' := by
  have r0 : 0 < r := by linarith [K.r1]
  have t0 : 0 < t := by linarith [K.t1]
  have v0 := K.v0
  have hn0 : n₀ ≠ 0 := fun h => by
    have := K.many
    rw [h, pow_zero] at this
    norm_num at this
  have h1 : (2 : ℝ) ^ (k + k') ≤ r ^ n := by
    rw [← pow_le_pow_iff_left₀ (by positivity) (by positivity) hn0, ← pow_mul, ← pow_mul]
    have e : (k + k') * n₀ ≤ 2 * n := by
      have : (k + k') * n₀ = n₀ * k + n₀ * k' := by ring
      omega
    calc (2 : ℝ) ^ ((k + k') * n₀) ≤ 2 ^ (2 * n) := pow_le_pow_right₀ (by norm_num) e
      _ = 4 ^ n := by rw [pow_mul]; norm_num
      _ ≤ (r ^ n₀) ^ n := pow_le_pow_left₀ (by norm_num) K.many n
      _ = r ^ (n * n₀) := by rw [← pow_mul, mul_comm]
  have h2 : r ^ n * r ^ n ≤ t ^ n * v ^ m :=
    calc r ^ n * r ^ n = (r ^ 2) ^ n := by rw [← pow_add, ← pow_mul]; congr 1; ring
      _ ≤ (t * v ^ a) ^ n := pow_le_pow_left₀ (by positivity) K.grow n
      _ = t ^ n * v ^ (n * a) := by rw [mul_pow, ← pow_mul, mul_comm a n]
      _ ≤ t ^ n * v ^ m := mul_le_mul_of_nonneg_left (pow_le_pow_of_le_one v0.le K.v1 hm) (by positivity)
  have h3 : 1 ≤ (1 / 2 : ℝ) ^ k * (1 / 2) ^ k' * r ^ n := by
    rw [← pow_add, one_div, inv_pow, ← div_eq_inv_mul, le_div_iff₀ (by positivity), one_mul]
    exact h1
  have h4 : 1 ≤ c * r ^ n := hcM.trans (mul_le_mul_of_nonneg_left (pow_le_pow_right₀ K.r1 hM) hc)
  calc (1 : ℝ) ≤ (c * r ^ n) * ((1 / 2 : ℝ) ^ k * (1 / 2) ^ k' * r ^ n) := one_le_mul_of_one_le_of_one_le h4 h3
    _ = c * (r ^ n * r ^ n) * ((1 / 2) ^ k * (1 / 2) ^ k') := by ring
    _ ≤ c * (t ^ n * v ^ m) * ((1 / 2) ^ k * (1 / 2) ^ k') := by gcongr
    _ = _ := by ring

theorem tried_card {a : ℕ} (ha : ∀ v, (D.shell v 2).card ≤ a) (Λ I : Finset V) : (tried D Λ I).card ≤ I.card * a := by
  have h : tried D Λ I ⊆ I.biUnion fun w => D.shell w 2 := fun v hv => by
    obtain ⟨-, w, hw, h2⟩ := mem_filter.1 hv
    exact mem_biUnion.2 ⟨w, hw, mem_shell.2 h2⟩
  exact (card_le_card h).trans (card_biUnion_le_card_mul _ _ _ fun w _ => ha w)

theorem tried_mono {Λ Λ' I I' : Finset V} (hΛ : Λ' ⊆ Λ) (hI : I ⊆ I') : tried D Λ I ⊆ tried D Λ' I' := fun v hv => by
  obtain ⟨h1, w, hw, h2⟩ := mem_filter.1 hv
  exact mem_filter.2 ⟨mem_compl.2 fun h => (mem_compl.1 h1) (hΛ h), w, hI hw, h2⟩

theorem tried_succ {Λ I I' : Finset V} {Q u : V} (hQ : Q ∈ Λ) (hu : u ∈ I) (h2 : D.d u Q = 2) (hI : I ⊆ I') :
    (tried D Λ I).card + 1 ≤ (tried D (Λ.erase Q) I').card := by
  have hn : Q ∉ tried D Λ I := fun h => (mem_compl.1 (mem_filter.1 h).1) hQ
  rw [← card_insert_of_notMem hn]
  exact card_le_card (insert_subset (mem_filter.2 ⟨mem_compl.2 (notMem_erase Q Λ), u, hI hu, h2⟩) (tried_mono (erase_subset _ _) hI))

section Seen
variable {F : Field D X} {good : V → Finset V → Set (∀ v, X v)} {δ z : ℝ≥0∞}

theorem Criterion.seen_mono (hC : Criterion F good δ z) {Λ Λ' I I' : Finset V} (hΛ : Λ' ⊆ Λ) (hI : I ⊆ I') {x y : ∀ v, X v}
    (hy : ∀ v, v ∉ Λ → y v = x v) : seen D good Λ I x ⊆ seen D good Λ' I' y := fun Q hQ => by
  obtain ⟨h1, h2, h3⟩ := mem_seen.1 hQ
  exact mem_seen.2 ⟨hI h1, h2.mono_right hΛ, hC.bad_of (fun v hv => (hy v (Finset.disjoint_left.1 h2 hv)).symm) h3⟩

/-- After a test of `Q` the cell `Q` counts, if it is bad. -/
theorem Criterion.seen_half (hC : Criterion F good δ z) {Λ I : Finset V} {Q : V} (hQ : Q ∈ Λ) (hd : Disjoint I Λ) {x y : ∀ v, X v}
    (hy : ∀ v, v ∉ Λ → y v = x v) : ∃ g : ℕ, (seen D good Λ I x).card + g ≤ (seen D good (Λ \ D.ball Q 2) (I ∪ D.ball Q 2) y).card ∧
      ENNReal.ofReal ((1 / 2) ^ g) = half (bad D good Q) y := by
  have hm : seen D good Λ I x ⊆ seen D good (Λ \ D.ball Q 2) (I ∪ D.ball Q 2) y := hC.seen_mono sdiff_subset subset_union_left hy
  by_cases h : y ∈ bad D good Q
  · refine ⟨1, ?_, ?_⟩
    · have hn : Q ∉ seen D good Λ I x := fun hh => Finset.disjoint_left.1 hd (mem_seen.1 hh).1 hQ
      rw [← card_insert_of_notMem hn]
      refine card_le_card (insert_subset ?_ hm)
      exact mem_seen.2 ⟨mem_union_right _ (self_mem_ball Q 2), Finset.disjoint_sdiff, h⟩
    · rw [half, if_pos h, pow_one, one_div, ENNReal.ofReal_inv_of_pos (by norm_num)]
      norm_num
  · refine ⟨0, card_le_card hm, ?_⟩
    rw [half, if_neg h, pow_zero, ENNReal.ofReal_one]

end Seen

theorem sum_union_le {ι : Type} [DecidableEq ι] {f : ι → ℝ} (h : ∀ i, 0 ≤ f i) (s t : Finset ι) :
    ∑ i ∈ s ∪ t, f i ≤ ∑ i ∈ s, f i + ∑ i ∈ t, f i := by
  have h1 := Finset.sum_union_inter (s₁ := s) (s₂ := t) (f := f)
  have h2 : 0 ≤ ∑ i ∈ s ∩ t, f i := Finset.sum_nonneg fun i _ => h i
  linarith

/-- **The exploration.** -/
theorem explore {F : Field D X} {good : V → Finset V → Set (∀ v, X v)} {δ t l v r c y w p : ℝ} {z : ℝ≥0∞} {a b n₀ M : ℕ}
    (K : Const a b δ t l v r n₀) (hδ : 0 ≤ δ) (hC : Criterion F good (ENNReal.ofReal δ) z) (ha : ∀ v, (D.shell v 2).card ≤ a)
    (hb : ∀ v, (D.ball v 2).card ≤ b) (hy : 0 ≤ y) (hw : 1 ≤ w) (hp0 : 0 ≤ p) (hp1 : p ≤ 1) (hwp : 1 + 2 * p ≤ w) (hyw : y * w ^ b ≤ p)
    {g : (∀ v, X v) → ℝ≥0∞} (hg : Measurable g) (hg1 : ∀ x, g x ≤ 1) {A A' : Finset V}
    (hgA : ∀ x y, (∀ v ∈ A', x v = y v) → g x = g y) (far : ∀ q ∈ A, ∀ u ∈ A', 2 * M ≤ D.d q u) (hc : 0 ≤ c) (hcM : 1 ≤ c * r ^ M) :
    ∀ Λ I : Finset V, Disjoint I Λ → (∀ v, v ∉ Λ → ∃ u ∈ I, D.d u v ≤ 2) → (∀ u ∈ I, ∃ q ∈ A, D.d q u + 2 * A.card ≤ 2 * I.card) →
      ∃ R : Finset (Finset V), (∑ J ∈ R, y ^ J.card) * w ^ Λᶜ.card ≤ p ^ I.card ∧
        ∀ x x' : ∀ v, X v, (∀ v, v ∉ Λ → v ∉ I → x v = x' v) →
          F.cond Λ g x ≤ F.cond Λ g x' + ENNReal.ofReal (pot D good c t v Λ I x x')
            + F.cond Λ (tally D good R M n₀) x + F.cond Λ (tally D good R M n₀) x' := by
  have t0 : 0 < t := by linarith [K.t1]
  intro Λ
  induction Λ using Finset.strongInduction with
  | H Λ ih =>
    intro I hd h2 hA
    by_cases hQ : ∃ Q ∈ Λ, (∃ u ∈ I, D.d u Q ≤ 2) ∧ ∀ u ∈ I, 2 ≤ D.d u Q
    · obtain ⟨Q, hQΛ, ⟨u, huI, hu2⟩, hQ2⟩ := hQ
      have huQ : D.d u Q = 2 := le_antisymm hu2 (hQ2 u huI)
      have hQI : Q ∉ I := fun h => by
        have := hQ2 Q h
        rw [D.self] at this
        omega
      have hQB : Q ∈ D.ball Q 2 := self_mem_ball Q 2
      have cI : (insert Q I).card = I.card + 1 := card_insert_of_notMem hQI
      have sIB : insert Q I ⊆ I ∪ D.ball Q 2 := insert_subset (mem_union_right _ hQB) subset_union_left
      have cIB : I.card + 1 ≤ (I ∪ D.ball Q 2).card := by rw [← cI]; exact card_le_card sIB
      have hB : Λ \ D.ball Q 2 ⊂ Λ := (Finset.ssubset_iff_of_subset sdiff_subset).2 ⟨Q, hQΛ, fun h => (mem_sdiff.1 h).2 hQB⟩
      have cov0 : ∀ v, v ∉ Λ.erase Q → ∃ u ∈ I, D.d u v ≤ 2 := fun v hv => by
        by_cases h : v = Q
        · rw [h]; exact ⟨u, huI, hu2⟩
        · exact h2 v fun hΛ => hv (mem_erase.2 ⟨h, hΛ⟩)
      -- the three continuations
      obtain ⟨R0, c0, H0⟩ := ih (Λ.erase Q) (erase_ssubset hQΛ) I (hd.mono_right (erase_subset _ _)) cov0 hA
      obtain ⟨R1, c1, H1⟩ := ih (Λ.erase Q) (erase_ssubset hQΛ) (insert Q I)
        (disjoint_insert_left.2 ⟨notMem_erase Q Λ, hd.mono_right (erase_subset _ _)⟩)
        (fun v hv => by obtain ⟨u', h1, h3⟩ := cov0 v hv; exact ⟨u', mem_insert_of_mem h1, h3⟩)
        (fun u' hu' => by
          rw [cI]
          rcases mem_insert.1 hu' with e | hu1
          · obtain ⟨q, hq, h⟩ := hA u huI
            refine ⟨q, hq, ?_⟩
            have := D.tri q u Q
            rw [e]
            omega
          · obtain ⟨q, hq, h⟩ := hA u' hu1
            exact ⟨q, hq, by omega⟩)
      obtain ⟨R2, c2, H2⟩ := ih (Λ \ D.ball Q 2) hB (I ∪ D.ball Q 2)
        (disjoint_union_left.2 ⟨hd.mono_right sdiff_subset, Finset.disjoint_sdiff⟩)
        (fun v hv => by
          by_cases h : v ∈ D.ball Q 2
          · exact ⟨v, mem_union_right _ h, by rw [D.self]; omega⟩
          · obtain ⟨u', h1, h3⟩ := h2 v fun hΛ => hv (mem_sdiff.2 ⟨hΛ, h⟩)
            exact ⟨u', mem_union_left _ h1, h3⟩)
        (fun u' hu' => by
          by_cases h1 : u' ∈ I
          · obtain ⟨q, hq, h⟩ := hA u' h1
            exact ⟨q, hq, by omega⟩
          · have h3 : u' ∈ D.ball Q 2 := (mem_union.1 hu').resolve_left h1
            obtain ⟨q, hq, h⟩ := hA u huI
            refine ⟨q, hq, ?_⟩
            by_cases e : u' = Q
            · have := D.tri q u Q
              rw [e]
              omega
            · have h4 : (insert u' (insert Q I)).card = I.card + 1 + 1 := by
                rw [card_insert_of_notMem (fun hh => (mem_insert.1 hh).elim e h1), cI]
              have h5 := card_le_card (insert_subset hu' sIB)
              have := D.tri q u Q
              have := D.tri q Q u'
              have := mem_ball.1 h3
              omega)
      refine ⟨R0 ∪ R1 ∪ R2, ?_, fun x x' hx => ?_⟩
      · -- the weight of the family
        have ny : ∀ J : Finset V, 0 ≤ y ^ J.card := fun J => pow_nonneg hy _
        have e1 : (Λ.erase Q)ᶜ.card = Λᶜ.card + 1 := by
          rw [Finset.compl_erase, card_insert_of_notMem fun h => (mem_compl.1 h) hQΛ]
        refine weight_step (S0 := ∑ J ∈ R0, y ^ J.card) (S1 := ∑ J ∈ R1, y ^ J.card) (S2 := ∑ J ∈ R2, y ^ J.card) hw hp0 hp1 hwp
          ((sum_union_le ny _ _).trans (add_le_add (sum_union_le ny _ _) le_rfl)) (Finset.sum_nonneg fun J _ => ny J) e1 ?_ cI cIB c0 c1 c2
        rw [← e1, Finset.compl_erase]
        refine card_le_card (insert_subset (mem_compl.2 fun h => (mem_sdiff.1 h).2 hQB) fun v hv => ?_)
        exact mem_compl.2 fun h => (mem_compl.1 hv) (mem_sdiff.1 h).1
      · -- the comparison
        obtain ⟨T, hT⟩ : ∃ T, T = tally D good (R0 ∪ R1 ∪ R2) M n₀ := ⟨_, rfl⟩
        have mT : Measurable T := by rw [hT]; exact hC.tally_meas _ _ _
        have T0 : ∀ Λ' y, F.cond Λ' (tally D good R0 M n₀) y ≤ F.cond Λ' T y := fun Λ' y => F.cond_mono fun w _ => by
          rw [hT]; exact tally_mono (subset_union_left.trans subset_union_left) _ _ _
        have T1 : ∀ Λ' y, F.cond Λ' (tally D good R1 M n₀) y ≤ F.cond Λ' T y := fun Λ' y => F.cond_mono fun w _ => by
          rw [hT]; exact tally_mono (subset_union_right.trans subset_union_left) _ _ _
        have T2 : ∀ Λ' y, F.cond Λ' (tally D good R2 M n₀) y ≤ F.cond Λ' T y := fun Λ' y => F.cond_mono fun w _ => by
          rw [hT]; exact tally_mono subset_union_right _ _ _
        rw [← hT]
        obtain ⟨P, hP⟩ : ∃ P, P = pot D good c t v Λ I x x' := ⟨_, rfl⟩
        have P0 : 0 ≤ P := by
          rw [hP]
          have := K.v0
          unfold pot
          positivity
        by_cases ht : ENNReal.ofReal l ≤ F.cond Λ ((bad D good Q).indicator 1) x ∨ ENNReal.ofReal l ≤ F.cond Λ ((bad D good Q).indicator 1) x'
        · -- test
          have main := F.test_step (x := x) (x' := x') (H := F.cond (Λ \ D.ball Q 2) g) (φ := F.cond (Λ \ D.ball Q 2) T) (F.cond_meas hg)
            (hC.bad_meas Q) K.l0 K.l1 (w := ENNReal.ofReal (P * t ^ b)) (fun y y' hy1 hy2 => ?_) ht
          · rw [F.cond_tower sdiff_subset hg, F.cond_tower sdiff_subset hg, F.cond_tower sdiff_subset mT, F.cond_tower sdiff_subset mT] at main
            refine main.trans ?_
            rw [← hP]
            gcongr
            rw [← ENNReal.ofReal_mul (by positivity)]
            refine ENNReal.ofReal_le_ofReal ?_
            calc P * t ^ b * (1 - l / 2) = P * (t ^ b * (1 - l / 2)) := by ring
              _ ≤ P * 1 := mul_le_mul_of_nonneg_left K.test P0
              _ = P := mul_one P
          · have h3 := H2 y y' fun v hv1 hv2 => by
              have hvB : v ∉ D.ball Q 2 := fun h => hv2 (mem_union_right _ h)
              have hvΛ : v ∉ Λ := fun h => hv1 (mem_sdiff.2 ⟨h, hvB⟩)
              rw [hy1 v hvΛ, hy2 v hvΛ]
              exact hx v hvΛ fun h => hv2 (mem_union_left _ h)
            refine h3.trans ?_
            obtain ⟨g1, k1, e1⟩ := hC.seen_half hQΛ hd hy1
            obtain ⟨g2, k2, e2⟩ := hC.seen_half hQΛ hd hy2
            have h4 : pot D good c t v (Λ \ D.ball Q 2) (I ∪ D.ball Q 2) y y' ≤ P * t ^ b * (1 / 2) ^ g1 * (1 / 2) ^ g2 := by
              have h5 := pot_num hc K.t1 K.v0 K.v1 (j := b) (i := 0)
                ((card_union_le I (D.ball Q 2)).trans (Nat.add_le_add_left (hb Q) _))
                (card_le_card (tried_mono (D := D) (sdiff_subset : Λ \ D.ball Q 2 ⊆ Λ) (subset_union_left : I ⊆ I ∪ D.ball Q 2))) k1 k2
              rw [pow_zero, mul_one] at h5
              rw [hP]
              exact h5
            have h6 : ENNReal.ofReal (pot D good c t v (Λ \ D.ball Q 2) (I ∪ D.ball Q 2) y y') ≤
                ENNReal.ofReal (P * t ^ b) * half (bad D good Q) y * half (bad D good Q) y' := by
              rw [← e1, ← e2, ← ENNReal.ofReal_mul (by positivity), ← ENNReal.ofReal_mul (by positivity)]
              exact ENNReal.ofReal_le_ofReal h4
            exact add_le_add (add_le_add (add_le_add le_rfl h6) (T2 _ _)) (T2 _ _)
        · -- trial
          rw [not_or, not_le, not_le] at ht
          have t1 : 0 ≤ t - 1 := by linarith [K.t1]
          have v0 := K.v0
          have hPv : 0 ≤ P * v := by positivity
          have agree : ∀ y y' : ∀ v, X v, (∀ v, v ∉ Λ → y v = x v) → (∀ v, v ∉ Λ → y' v = x' v) → ∀ v, v ≠ Q → v ∉ Λ.erase Q → v ∉ I →
              y v = y' v := fun y y' hy1 hy2 v hvQ hv hvI => by
            have hvΛ : v ∉ Λ := fun h => hv (mem_erase.2 ⟨hvQ, h⟩)
            rw [hy1 v hvΛ, hy2 v hvΛ]
            exact hx v hvΛ hvI
          have main := F.trial_step hQΛ (x := x) (x' := x') (H := F.cond (Λ.erase Q) g) (φ := F.cond (Λ.erase Q) T) (F.cond_meas hg)
            (F.cond_meas mT) (F.cond_isFree g) (F.cond_isFree T) (w := ENNReal.ofReal (P * v)) (e := ENNReal.ofReal (P * v * (t - 1)))
            ENNReal.ofReal_ne_top (fun y y' hy1 hy2 hyQ => ?_) (fun y y' hy1 hy2 => ?_) (hC.trial_tv hQΛ hQ2 hx)
          · rw [F.cond_tower (erase_subset _ _) hg, F.cond_tower (erase_subset _ _) hg, F.cond_tower (erase_subset _ _) mT,
              F.cond_tower (erase_subset _ _) mT] at main
            refine main.trans ?_
            rw [← hP]
            gcongr
            have h3 : ENNReal.ofReal δ + F.cond Λ ((bad D good Q).indicator 1) x + F.cond Λ ((bad D good Q).indicator 1) x' ≤
                ENNReal.ofReal (δ + 2 * l) := by
              rw [show δ + 2 * l = δ + l + l by ring, ENNReal.ofReal_add (by linarith [K.l0]) K.l0, ENNReal.ofReal_add hδ K.l0]
              exact add_le_add (add_le_add le_rfl ht.1.le) ht.2.le
            calc ENNReal.ofReal (P * v) + ENNReal.ofReal (P * v * (t - 1)) *
                  (ENNReal.ofReal δ + F.cond Λ ((bad D good Q).indicator 1) x + F.cond Λ ((bad D good Q).indicator 1) x')
                ≤ ENNReal.ofReal (P * v) + ENNReal.ofReal (P * v * (t - 1)) * ENNReal.ofReal (δ + 2 * l) :=
                  add_le_add le_rfl (mul_le_mul' le_rfl h3)
              _ = ENNReal.ofReal (P * (v * (1 + (t - 1) * (δ + 2 * l)))) := by
                  rw [← ENNReal.ofReal_mul (by positivity), ← ENNReal.ofReal_add hPv (by have := K.l0; positivity)]
                  congr 1
                  ring
              _ ≤ ENNReal.ofReal P := ENNReal.ofReal_le_ofReal ((mul_le_mul_of_nonneg_left K.trial P0).trans_eq (mul_one P))
          · -- the copies agree at `Q`
            have h3 := H0 y y' fun v hv1 hv2 => by
              by_cases h : v = Q
              · rw [h]; exact hyQ
              · exact agree y y' hy1 hy2 v h hv1 hv2
            refine h3.trans (add_le_add (add_le_add (add_le_add le_rfl (ENNReal.ofReal_le_ofReal ?_)) (T0 _ _)) (T0 _ _))
            have h5 := pot_num hc K.t1 K.v0 K.v1 (j := 0) (i := 1) (g := 0) (s := 0) (le_refl I.card)
              (tried_succ hQΛ huI huQ (subset_refl I)) (card_le_card (hC.seen_mono (erase_subset Q Λ) (subset_refl I) hy1))
              (card_le_card (hC.seen_mono (erase_subset Q Λ) (subset_refl I) hy2))
            simp only [pow_zero, one_mul, mul_one, pow_one] at h5
            rw [hP]
            exact h5
          · -- they do not
            have h3 := H1 y y' fun v hv1 hv2 =>
              agree y y' hy1 hy2 v (fun h => hv2 (by rw [h]; exact mem_insert_self _ _)) hv1 fun h => hv2 (mem_insert_of_mem h)
            refine h3.trans (add_le_add (add_le_add (add_le_add le_rfl ?_) (T1 _ _)) (T1 _ _))
            rw [← ENNReal.ofReal_add hPv (by positivity)]
            refine ENNReal.ofReal_le_ofReal ?_
            have h5 := pot_num hc K.t1 K.v0 K.v1 (j := 1) (i := 1) (g := 0) (s := 0) cI.le
              (tried_succ hQΛ huI huQ (subset_insert Q I)) (card_le_card (hC.seen_mono (erase_subset Q Λ) (subset_insert Q I) hy1))
              (card_le_card (hC.seen_mono (erase_subset Q Λ) (subset_insert Q I) hy2))
            simp only [pow_zero, mul_one, pow_one] at h5
            rw [show P * v + P * v * (t - 1) = P * (t * v) by ring, hP]
            exact h5
    · -- the end
      have gap : ∀ v ∈ Λ, (∃ u ∈ I, D.d u v ≤ 2) → ∃ u ∈ I, D.d u v ≤ 1 := fun v hv h => by
        by_contra hn
        refine hQ ⟨v, hv, h, fun u hu => ?_⟩
        by_contra h3
        exact hn ⟨u, hu, by omega⟩
      refine ⟨{I}, ?_, fun x x' hx => ?_⟩
      · rw [sum_singleton]
        refine weight_end hy hw hyw ?_
        have h : Λᶜ ⊆ I.biUnion fun u => D.ball u 2 := fun v hv => by
          obtain ⟨u, hu, h3⟩ := h2 v (mem_compl.1 hv)
          exact mem_biUnion.2 ⟨u, hu, mem_ball.2 h3⟩
        exact (card_le_card h).trans (card_biUnion_le_card_mul _ _ _ fun u _ => hb u)
      · by_cases hfar : ∀ u' ∈ A', ∀ u ∈ I, 2 ≤ D.d u u'
        · rw [F.cond_far hg gap (fun y y' h => hgA y y' fun v hv => h v (hfar v hv)) hx]
          exact le_add_right (le_add_right le_self_add)
        · push Not at hfar
          obtain ⟨u', hu', u, hu, h3⟩ := hfar
          have hM : M ≤ I.card := by
            obtain ⟨q, hq, h4⟩ := hA u hu
            have := far q hq u' hu'
            have := D.tri q u u'
            omega
          -- many bad cells in one copy
          have many : ∀ x₀ : ∀ v, X v, I.card ≤ n₀ * (seen D good Λ I x₀).card → 1 ≤ F.cond Λ (tally D good {I} M n₀) x₀ := fun x₀ h4 => by
            refine (F.cond_const 1 x₀).symm.le.trans (F.cond_mono fun y hy1 => ?_)
            refine one_le_tally (mem_singleton_self I) hM (fun Q hQ' => (mem_seen.1 hQ').1) h4 fun Q hQ' => ?_
            obtain ⟨-, h5, h6⟩ := mem_seen.1 hQ'
            exact hC.bad_of (fun v hv => (hy1 v (Finset.disjoint_left.1 h5 hv)).symm) h6
          have one : 1 ≤ ENNReal.ofReal (pot D good c t v Λ I x x') + F.cond Λ (tally D good {I} M n₀) x + F.cond Λ (tally D good {I} M n₀) x' := by
            by_cases k1 : I.card ≤ n₀ * (seen D good Λ I x).card
            · exact (many x k1).trans (le_self_add.trans' le_add_self)
            · by_cases k2 : I.card ≤ n₀ * (seen D good Λ I x').card
              · exact (many x' k2).trans le_add_self
              · have h4 := pot_end K hc hcM hM (tried_card ha Λ I) (not_le.1 k1) (not_le.1 k2)
                refine le_trans ?_ (le_self_add.trans le_self_add)
                rw [← ENNReal.ofReal_one]
                exact ENNReal.ofReal_le_ofReal h4
          calc F.cond Λ g x ≤ 1 := F.cond_le 1 hg1 x
            _ ≤ _ := one
            _ ≤ F.cond Λ g x' + (ENNReal.ofReal (pot D good c t v Λ I x x') + F.cond Λ (tally D good {I} M n₀) x
                  + F.cond Λ (tally D good {I} M n₀) x') := le_add_self
            _ = _ := by ring

end Rare
