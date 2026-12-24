import YM.PhysicalNext.RG_NEXT_COMPLETE_REPEATABLE_NONLINEAR_STEP.Pane.Divisors
import ShortNumeric
/-!
# YM-R110x: the calendar with a short period

`Wait.engine` (`Pane/Divisors.lean`) takes the period 4 (M + i + 1) with M = minimal length + the largest
bill of the first plateau, in sites.  A step at logarithmic scale s has P e^s sites per side, so it is enough
that P exceeds bill/e^s.  With this M the first period is at most a constant times a power of the logarithm
of the bar.  The constant is fixed before the bar.  The periods are all multiples of 4 from the first one on.
The proof is that of `Wait.engine`; only M and the first case of `vol` differ.
-/
set_option autoImplicit false
noncomputable section
namespace YM.RG.Supply
open Wilson Lattice Set Filter Function Asymptotics Finset Real
open scoped Matrix.Norms.Frobenius Topology BigOperators ContDiff

variable {G : Gauge} {p : Sheet G} {w : Rolls p} {T : Protection w} {W : Delays T} {Y : Bar W}

/-- The constant of the short period.  It is fixed before the bar. -/
def shortConst (W : Delays T) : ℝ :=
  YMR110x.billConst G.slopeConstant (Real.log (w.L p.first).val) (W.shells p.first) (W.growth p.first)
    (100*((p.first+3)*(w.L p.first).val+1))

lemma bill_eq (Y : Bar W) (s : ℝ) : Y.bill p.first s =
    YMR110x.bill Y.value G.slopeConstant (Real.log (w.L p.first).val) (W.shells p.first) (W.growth p.first)
      (100*((p.first+3)*(w.L p.first).val+1)) s := rfl

variable (B : Wait Y) (hh : G.Simple)
include hh B

theorem Wait.engine_short (hY : Real.exp 1 ≤ Y.value) : ∃ a : Levels G, Paid B a ∧ AsDivisors a.S ∧
    (∀ k, (a.S.period k).val = (a.S.period 0).val + 4*k) ∧
    ((a.S.period 0).val : ℝ) ≤
      4*(B.minLength + shortConst W * Real.log Y.value ^ (2*W.growth p.first+2) + 2) := by
  have h (j : ℕ) : p.first < p.first+(j+1) := by omega
  choose b Hb using fun j => Y.enters hh (h j)
  choose c Hc using fun i => B.lead (p.first+i)
  obtain ⟨E,HA,HB⟩ := Program.exhaust (fun i => b (i-1)) c
  let s := E.extent w
  have big (i : ℕ) (ha : E.J (i+1) > 0) :
      let j:=p.first+E.J (i+1)
      W.betaEntry j ≤ Y.value+G.slopeConstant*s i ∧ W.scaleEntry j Y.value ≤ s i ∧
      0 < s i ∧ Real.log (w.L j).val ≤ (j:ℝ)⁻¹*s i ∧ (Y.bill j (s i):ℝ) ≤ Real.exp (s i) := by
    intro j; have hk := HA i ha
    unfold j; cases he : E.J (i+1) with
    | zero => omega
    | succ j => exact Hb _ _ (by simpa only [he,Nat.add_sub_cancel] using hk) _ (E.scaled_lower w i)
  obtain ⟨n,hn⟩ := eventually_atTop.1 (E.forever.eventually (eventually_ge_atTop 1))
  let q (i : ℕ) : ℕ := ⌈(Y.bill p.first (s i):ℝ) / Real.exp (s i)⌉₊
  let M := B.minLength + (range (n+1)).sup q
  let A := E.book M Y
  have e (i) : A.schedule.scale i = s i := E.extent_scale ..
  have h0 (j) : 3 ≤ (A.schedule.block j).val := A.schedule.block_large j
  have hs0 (j) : 0 ≤ s j :=
    le_trans (mul_nonneg (by positivity) (Real.log_nonneg (by norm_num))) (E.scaled_lower w j)
  have hge (j) : Y.value ≤ A.hatBeta j := by
    unfold Calendar.hatBeta
    rw [e]
    exact le_add_of_nonneg_right (mul_nonneg (Gauge.slopeConstant_pos hh).le (hs0 j))
  have hden (i) : Real.exp (s i) = (A.schedule.denominator i).val := by
    rw [← e]; unfold Schedule.scale Schedule.a
    rw [inv_inv, Real.exp_log (by positivity)]
  have vol (i k) :
      let F := W.shells (A.J (i+1)) * (1+A.coverSize i+A.coverSize (i+1))^(W.growth (A.J (i+1)))
      F ≤ (A.schedule.side i k).val ∧ 100*(A.coverSize i+1) ≤ (A.schedule.side i k).val ∧
      100*((A.op i k).patch.radius+1) ≤ (A.schedule.side (i+1) k).val := by
    intro F
    have e1 : Nat.ceil (Real.log (Y.value+G.slopeConstant*s i)^2) = A.coverSize i := by
      unfold Calendar.coverSize Calendar.hatBeta; rw [e]; rfl
    have e2 : Nat.ceil (Real.log (Y.value+G.slopeConstant*(s i+Real.log (w.L (A.J (i+1))).val))^2) = A.coverSize (i+1) := by unfold Calendar.coverSize Calendar.hatBeta; rw [e]; rfl
    have bill : Y.bill (A.J (i+1)) (s i) = F+100*(A.coverSize i+1)+100*((A.op i k).patch.radius+1) := by rw [Bar.bill,e1,e2]; rfl
    have hi : Y.bill (A.J (i+1)) (s i) ≤ (A.schedule.side i k).val := by
      by_cases he : E.J (i+1)=0
      · have hx : i < n+1 := by
          by_contra! hi
          have hv : 1 ≤ E.J (i+1) := hn _ (by omega); omega
        have hz : A.J (i+1)=p.first := by change _+E.J (i+1)=_; rw [he,Nat.add_zero]
        rw [hz]
        have hq : q i ≤ M := le_trans (le_sup (f:=q) (mem_range.mpr hx)) (Nat.le_add_left ..)
        have hq' : (Y.bill p.first (s i):ℝ) ≤ (q i:ℝ) * (A.schedule.denominator i).val := by
          rw [← hden, ← div_le_iff₀ (Real.exp_pos _)]
          exact Nat.le_ceil _
        change _ ≤ 4*(M+k+1)*(A.schedule.denominator i).val
        have hq'' : Y.bill p.first (s i) ≤ q i * (A.schedule.denominator i).val := by exact_mod_cast hq'
        exact hq''.trans (Nat.mul_le_mul_right _ (by omega))
      have he := (big i (Nat.pos_of_ne_zero he)).2.2.2.2
      rw [hden] at he
      apply le_trans (b := (A.schedule.denominator i).val) (by exact_mod_cast he)
      exact Nat.le_mul_of_pos_left _ (A.schedule.period k).property
    have hl : (A.schedule.side i k).val ≤ (A.schedule.side (i+1) k).val := Nat.mul_le_mul_left _ (A.schedule.den_strict.monotone (Nat.le_succ i))
    omega
  have hJ : Monotone A.J := fun i j hij => Nat.add_le_add_left (E.mono hij) p.first
  have hJ' : Tendsto A.J atTop atTop := tendsto_atTop_mono (fun i => Nat.le_add_left ..) E.forever
  have hj (i) : p.first ≤ A.J i := Nat.le_add_right ..
  have hb : A.Fits :=
    { delayed := fun m => Y.good.trans_le (hge m)
      smallField := fun m => Y.threshold _ (hge m)
      sizeT := fun m i => (vol m i).2.1
      fitsPatch := fun m i => (vol m i).2.2
      sameFactor := fun _ => rfl
      monotoneL := w.grow
      mono := hJ
      stepSlow := fun i => by change p.first+_ ≤ p.first+_+_; rw [Nat.add_assoc]; exact Nat.add_le_add_left (E.up i) _
      deep := hJ'
      deepOrder := p.orders.comp hJ
      deepPower := p.powers.comp hJ
      deepExp := p.prices.comp hJ
      driftSmall := fun m => (w.large (A.J (m+1))).slow (hj _)
      logCost := fun m => (w.large (A.J (m+1))).fits (hj _)
      thetaRange := fun m => ⟨T.pos _,T.small _ (hj _)⟩
      thetaMono := T.dec
      mesh := by
        refine squeeze_zero' ?_ ?_
          (tendsto_inv_atTop_zero.comp (tendsto_natCast_atTop_atTop.comp (hJ'.comp (tendsto_add_atTop_nat 1))))
        · filter_upwards [A.schedule.divergent.eventually (eventually_ge_atTop (0:ℝ))] with i hi
          exact div_nonneg (Real.log_nonneg (by exact_mod_cast (show 1 ≤ (A.schedule.block i).val from le_trans (by norm_num) (h0 i)))) hi
        filter_upwards [eventually_ge_atTop n] with i hi
        have h := big i (Nat.succ_le_iff.mp (hn _ (by omega : n ≤ i+1)))
        change Real.log ((A.schedule.block i).val:ℝ)/ A.schedule.scale i ≤ ((A.J (i+1):ℝ))⁻¹
        rw [e,div_le_iff₀ h.2.2.1]; exact h.2.2.2.1 }
  refine ⟨⟨A,hb,A.blocks_go p.has⟩, ⟨rfl,rfl,rfl,by change p.first+E.J 0=_; rw [E.starts,Nat.add_zero],
    by change p.first+E.J 1=_; rw [E.one,Nat.add_zero],rfl,rfl,?_,?_,?_,fun m i => (vol m i).1,?_⟩,?_,?_,?_⟩
  · intro m; change W.betaEntry (A.J (m+1)) ≤ A.hatBeta m
    by_cases he : E.J (m+1)=0
    · have hx : A.J (m+1)=p.first := by change p.first+E.J (m+1)=_; rw [he,Nat.add_zero]
      change W.betaEntry (A.J _ ) ≤ _; rw [hx]; exact Y.ready.trans (hge m)
    unfold Calendar.hatBeta; rw [e]; exact (big _ (Nat.pos_of_ne_zero he)).1
  · intro m hm; change W.scaleEntry _ _ ≤ A.schedule.scale m; rw [e]; apply (big m ?_).2.1; change p.first < p.first + E.J (m+1) at hm; omega
  · intro i; change B.minLength ≤ 4*(M+i+1); have : B.minLength ≤ M := Nat.le_add_right ..; omega
  · intro j hj
    obtain ⟨i,rfl⟩ := Nat.exists_eq_add_of_le hj
    obtain ⟨k,hk,H⟩ := HB i
    have hg : E.J k=i := H _ (by omega) (by omega)
    have he := E.scaled_upper w k; rw [hg] at he
    have ht := Hc i k hk (s k) (E.scaled_lower w k) he
    refine ⟨k,?_,?_,?_⟩
    · rw [show Levels.S _=A.schedule from rfl,e]; exact ht.1
    · rw [show Levels.S _=A.schedule from rfl,e]; exact ht.2.trans (Nat.div_le_self ..)
    rw [show Levels.S _=A.schedule from rfl,e]
    intro a ha hh; change p.first+E.J a=_; exact congr_arg _ (H _ (by have := ht.2; omega) (hh.trans (Nat.add_le_add_left ht.2 _)))
  · intro c z
    let p := c.val * (M+z+1)-(M+1)
    have hc : 1 ≤ c.val:= c.property
    have hf : M+z+1≤ c.val*(M+z+1) := Nat.le_mul_of_pos_left _ hc
    refine ⟨p,by unfold p; omega,?_⟩
    change c.val ∣ 4*(M+p+1)
    rw [show M+p+1=c.val*(M+z+1) by unfold p; omega]; exact dvd_mul_of_dvd_right (dvd_mul_right ..) _
  · intro k; change 4*(M+k+1) = 4*(M+0+1)+4*k; omega
  -- the bound for the first period
  have hsl := (Gauge.slopeConstant_pos hh).le
  have hr : 0 ≤ Real.log ((w.L p.first).val:ℝ) :=
    Real.log_nonneg (by exact_mod_cast (show 1 ≤ (w.L p.first).val from (w.L p.first).property))
  have hL : 1 ≤ Real.log Y.value := by
    have := Real.log_le_log (Real.exp_pos 1) hY; rwa [Real.log_exp] at this
  have hC : 0 ≤ shortConst W * Real.log Y.value ^ (2*W.growth p.first+2) :=
    mul_nonneg (YMR110x.billConst_nonneg _ _ _ hsl hr) (by positivity)
  have hqi (i : ℕ) : q i ≤ ⌈shortConst W * Real.log Y.value ^ (2*W.growth p.first+2)⌉₊ := by
    apply Nat.ceil_mono
    rw [div_le_iff₀ (Real.exp_pos _), bill_eq]
    exact YMR110x.bill_le _ _ _ hY hsl hr (hs0 i)
  have hsup : (range (n+1)).sup q ≤ ⌈shortConst W * Real.log Y.value ^ (2*W.growth p.first+2)⌉₊ :=
    Finset.sup_le fun i _ => hqi i
  change ((4*(M+0+1) : ℕ) : ℝ) ≤ _
  have hM : (M : ℝ) ≤ B.minLength + (shortConst W * Real.log Y.value ^ (2*W.growth p.first+2) + 1) := by
    have h2 := (Nat.ceil_lt_add_one hC).le
    have h1 : (((range (n+1)).sup q : ℕ) : ℝ) ≤ ⌈shortConst W * Real.log Y.value ^ (2*W.growth p.first+2)⌉₊ := by
      exact_mod_cast hsup
    change ((B.minLength + (range (n+1)).sup q : ℕ) : ℝ) ≤ _
    push_cast
    linarith
  push_cast
  linarith

end YM.RG.Supply
#print axioms YM.RG.Supply.Wait.engine_short
