import Signed

set_option autoImplicit false
set_option maxHeartbeats 2600000

noncomputable section
namespace YMR157
open YM YMR134 Real Set
open scoped Topology

/-- An oriented excursion from the lower threshold to strictly above the upper
one must have an interior point in the open band with too large a derivative. -/
theorem crossing {f D : ℝ → ℝ} (hd : ∀ z, HasDerivAt f (D z) z)
    {s t lo hi : ℝ} (ord : s ≤ t) (gap : lo < hi) (start : f s ≤ lo)
    (fast : ∀ z ∈ Ioo s t, f z ∈ Ioo lo hi → (t-s)*D z ≤ hi-lo) : f t ≤ hi := by
  by_contra! finish
  have hc : Continuous f := continuous_iff_continuousAt.mpr fun z => (hd z).continuousAt
  obtain ⟨v,hv,ev⟩ := intermediate_value_Icc ord hc.continuousOn
    (show hi ∈ Icc (f s) (f t) from ⟨start.trans gap.le,finish.le⟩)
  let U := Icc s t ∩ {z | f z = hi}
  have ku : IsCompact U := isCompact_Icc.inter_right (isClosed_eq hc continuous_const)
  obtain ⟨y,hy,miny⟩ := ku.exists_isMinOn (show U.Nonempty from ⟨v,hv,ev⟩) continuous_id.continuousOn
  have ey : f y = hi := hy.2
  have yt : y < t := lt_of_le_of_ne hy.1.2 (by intro h; rw [h] at ey; linarith)
  obtain ⟨u,hu,eu⟩ := intermediate_value_Icc hy.1.1 hc.continuousOn
    (show lo ∈ Icc (f s) (f y) from ⟨start, by rw [ey]; exact gap.le⟩)
  let L := Icc s y ∩ {z | f z = lo}
  have kl : IsCompact L := isCompact_Icc.inter_right (isClosed_eq hc continuous_const)
  obtain ⟨x,hx,maxx⟩ := kl.exists_isMaxOn (show L.Nonempty from ⟨u,hu,eu⟩) continuous_id.continuousOn
  have ex : f x = lo := hx.2
  have xy : x < y := lt_of_le_of_ne hx.1.2 (by intro h; rw [h] at ex; linarith)
  obtain ⟨z,hz,slope⟩ := exists_hasDerivAt_eq_slope f D xy hc.continuousOn (fun w _ => hd w)
  have sz := hx.1.1.trans_lt hz.1
  have zt := hz.2.trans yt
  have low : lo < f z := by
    by_contra! bad
    obtain ⟨r,hr,er⟩ := intermediate_value_Icc hz.2.le hc.continuousOn
      (show lo ∈ Icc (f z) (f y) from ⟨bad, by rw [ey]; exact gap.le⟩)
    have rx : r ≤ x := maxx (show r ∈ L from ⟨⟨sz.le.trans hr.1,hr.2⟩,er⟩)
    exact (not_lt.mpr rx) (hz.1.trans_le hr.1)
  have high : f z < hi := by
    by_contra! bad
    obtain ⟨r,hr,er⟩ := intermediate_value_Icc sz.le hc.continuousOn
      (show hi ∈ Icc (f s) (f z) from ⟨start.trans gap.le,bad⟩)
    have yr : y ≤ r := miny (show r ∈ U from ⟨⟨hr.1,hr.2.trans zt.le⟩,er⟩)
    exact (not_lt.mpr yr) (hr.2.trans_lt hz.2)
  have bound := fast z ⟨sz,zt⟩ ⟨low,high⟩
  rw [ey,ex] at slope
  have pos : 0 < D z := slope.symm ▸ div_pos (sub_pos.mpr gap) (sub_pos.mpr xy)
  have eq := (eq_div_iff (sub_pos.mpr xy).ne').mp slope
  have lt := mul_lt_mul_of_pos_right (show y-x < t-s by linarith [hx.1.1]) pos
  linarith

theorem action_band (G : Gauge) (b : ℕ) {s t lo hi : ℝ}
    (ord : s ≤ t) (gap : lo < hi) (start : kappa G s b ≤ lo)
    (localBound : ∀ z ∈ Ioo s t, kappa G z b ∈ Ioo lo hi →
      (t-s) * response G b z ≤ hi-lo) : kappa G t b ≤ hi :=
  crossing (cost_deriv G b) ord gap start localBound

#print axioms crossing
#print axioms action_band
end YMR157
end
