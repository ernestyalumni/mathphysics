"""YM-R110x: two changes of the November source, and one shorter proof, to be checked by compiling it again.

usage: python3 -I patch_source.py <directory lean of the source at the pin> <empty output directory>

Change A.  `Gauge.Simple` gets a weaker meaning ("group-simple"): the Lie algebra is not abelian and has no
proper nonzero ideal THAT THE WHOLE GROUP PRESERVES.  Eleven files change.  Statements that change:
  Gauge/Lie.lean        the definition
  Gauge/Casimir.lean    Simple.ideals and invariant_scalar get one more hypothesis (invariance under the
                        group); three lemmas are added
  STRESS_FLUX/Color     bilinear_real gets the same hypothesis
Everything else changes inside proofs.

Change B.  The structure `Wait` (Price/Intent.lean) gets one more field, short : minLength = 0.  If the chain
compiles with it, no lemma of the chain ever asks for a minimal period.  One lemma does, Over.clear; it and
the two theorems that use it (Package.receive, IterationRecipe.issue) have no user and are cut out.

Change C.  One proof, no statement.  In Lumos.lean the last step of the lemma `blaze` compares two forms of the same
statement by unfolding, and Lean needs more than 7 GB of memory for it.  Five lines do the same step with 0.4 GB.
The original proof is not wrong; it is too large for the machine on which we compile.

Each changed place must occur exactly once in the pinned text.  Writes only the changed files and prints
their hashes.
"""
from hashlib import sha256
from pathlib import Path
import sys

src, out = Path(sys.argv[1]), Path(sys.argv[2])

ADDED = '''/-- The group acts on the Lie algebra by automorphisms. -/
theorem groupSimple_adjoint_ad (u : G.El) (x y : G.Color) :
    G.adjoint u (G.ad x y) = G.ad (G.adjoint u x) (G.adjoint u y) := by
  apply G.colorMat_injective
  have hu : star (G.mat u) * G.mat u = 1 := G.mat_star_mul u
  have key (A B : G.Mat) : G.mat u * (A * B) * star (G.mat u) =
      (G.mat u * A * star (G.mat u)) * (G.mat u * B * star (G.mat u)) := by
    calc G.mat u * (A * B) * star (G.mat u)
        = G.mat u * A * 1 * B * star (G.mat u) := by simp only [mul_one, mul_assoc]
      _ = G.mat u * A * (star (G.mat u) * G.mat u) * B * star (G.mat u) := by rw [hu]
      _ = _ := by simp only [mul_assoc]
  simp only [mat_adjoint, colorMat_ad, conjugate, mul_sub, sub_mul, key]

'''

BRACKETS = '''/-- A subspace that contains all brackets is everything. No invariance has to be checked. -/
theorem Simple.ideals_of_brackets (h : G.Simple) (I : Submodule ℝ G.Color)
    (H : ∀ x y, G.ad x y ∈ I) : I = ⊥ ∨ I = ⊤ := by
  right
  have hw (x y) : G.ad x y ∈ Submodule.span ℝ {w : G.Color | ∃ x y : G.Color, G.ad x y = w} :=
    Submodule.subset_span ⟨x, y, rfl⟩
  have top : Submodule.span ℝ {w : G.Color | ∃ x y : G.Color, G.ad x y = w} = ⊤ := by
    refine (h.ideals _ (fun x y _ => hw x y) (fun u y hy => ?_)).resolve_left ?_
    · refine Submodule.span_induction (p := fun z _ => G.adjoint u z ∈
        Submodule.span ℝ {w : G.Color | ∃ x y : G.Color, G.ad x y = w}) ?_ ?_ ?_ ?_ hy
      · rintro _ ⟨a, b, rfl⟩; rw [groupSimple_adjoint_ad]; exact hw _ _
      · rw [map_zero]; exact Submodule.zero_mem _
      · intro a b _ _ ha hb; rw [map_add]; exact Submodule.add_mem _ ha hb
      · intro t a _ ha; rw [map_smul]; exact Submodule.smul_mem _ t ha
    · obtain ⟨x, y, hne⟩ := h.nonabelian
      intro he
      exact hne ((Submodule.mem_bot ℝ).mp (he ▸ hw x y))
  rw [eq_top_iff, ← top, Submodule.span_le]
  rintro _ ⟨x, y, rfl⟩
  exact H x y

'''

KILLING = '''/-- The Killing form is invariant under the whole group. -/
theorem minusKilling_group (u : G.El) (x y : G.Color) :
    G.minusKilling (G.adjoint u x) (G.adjoint u y) = G.minusKilling x y := by
  let A : Module.End ℝ G.Color := G.adjoint u
  let A' : Module.End ℝ G.Color := G.adjoint u⁻¹
  have hinv : A' * A = 1 := by
    apply LinearMap.ext; intro z
    change G.adjoint u⁻¹ (G.adjoint u z) = z
    rw [← G.adjoint_mul, inv_mul_cancel, G.adjoint_one]
  have hcov (x : G.Color) : (G.ad (G.adjoint u x) : Module.End ℝ G.Color) = A * G.ad x * A' := by
    apply LinearMap.ext; intro z
    change G.ad (G.adjoint u x) z = G.adjoint u (G.ad x (G.adjoint u⁻¹ z))
    rw [groupSimple_adjoint_ad, ← G.adjoint_mul, mul_inv_cancel, G.adjoint_one]
  change - trace ℝ G.Color (G.ad (G.adjoint u x) * G.ad (G.adjoint u y)) =
    - trace ℝ G.Color (G.ad x * G.ad y)
  have e : (A * G.ad x * A') * (A * G.ad y * A') = A * (G.ad x * G.ad y * A') := by
    calc (A * G.ad x * A') * (A * G.ad y * A')
        = A * G.ad x * (A' * A) * G.ad y * A' := by simp only [mul_assoc]
      _ = A * (G.ad x * G.ad y * A') := by rw [hinv]; simp only [mul_one, mul_assoc]
  rw [hcov, hcov, e, LinearMap.trace_mul_comm, mul_assoc, hinv, mul_one]

'''

EDITS = {
    "YM/Gauge/Lie.lean": [
        ("/-- Real simplicity with the nonabelian clause. -/",
         "/-- YM-R110x: nonabelian, and no proper nonzero ideal that the whole group preserves. -/"),
        ("""  ∀ I : Submodule ℝ G.Mat, I ≤ G.lie → (∀ X ∈ G.lie, ∀ Y ∈ I, X*Y-Y*X ∈ I) →
    I = ⊥ ∨ I = G.lie""",
         """  ∀ I : Submodule ℝ G.Mat, I ≤ G.lie → (∀ X ∈ G.lie, ∀ Y ∈ I, X*Y-Y*X ∈ I) →
    (∀ u : G.El, ∀ Y ∈ I, G.conjugate u Y ∈ I) → I = ⊥ ∨ I = G.lie"""),
    ],
    "YM/Gauge/Casimir.lean": [
        ("theorem Simple.nonabelian (h : G.Simple)", ADDED + "theorem Simple.nonabelian (h : G.Simple)"),
        ("""    (H : ∀ x y, y ∈ I → G.ad x y ∈ I) : I = ⊥ ∨ I = ⊤ := by""",
         """    (H : ∀ x y, y ∈ I → G.ad x y ∈ I) (K : ∀ u y, y ∈ I → G.adjoint u y ∈ I) :
    I = ⊥ ∨ I = ⊤ := by"""),
        ("  rcases h.2 _ hle hb with hbot | htop",
         """  have hg : ∀ u : G.El, ∀ y ∈ I.map G.colorMat, G.conjugate u y ∈ I.map G.colorMat := by
    rintro u y ⟨c, hc, rfl⟩
    exact ⟨G.adjoint u c, K u c hc, G.mat_adjoint u c⟩
  rcases h.2 _ hle hb hg with hbot | htop"""),
        ("theorem Simple.nontrivial_color (h : G.Simple)", BRACKETS + "theorem Simple.nontrivial_color (h : G.Simple)"),
        ("/-- Every real symmetric Lie-invariant form has this shape. -/",
         KILLING + "/-- Every real symmetric form that the group leaves invariant has this shape. -/"),
        ("""    (hs : ∀ x y, B x y = B y x)
    (hi : ∀ x y z, B (G.ad x y) z = - B y (G.ad x z)) :""",
         """    (hs : ∀ x y, B x y = B y x)
    (hg : ∀ u x y, B (G.adjoint u x) (G.adjoint u y) = B x y)
    (hi : ∀ x y z, B (G.ad x y) z = - B y (G.ad x z)) :"""),
        ("""  have he : Module.End.eigenspace A c = ⊤ := by
    apply Or.resolve_left (h.ideals _ ?_)
    · exact Module.End.hasEigenvalue_of_hasEigenvector (ha.hasEigenvector_eigenvectorBasis rfl i)
    intro x y hy
    rw [Module.End.mem_eigenspace_iff] at hy ⊢
    rw [hall, hy, map_smul]""",
         """  have inner_inv (u : G.El) (x y : G.Color) : ⟪G.adjoint u x, G.adjoint u y⟫_ℝ = ⟪x, y⟫_ℝ := by
    rw [real_inner_eq_norm_add_mul_self_sub_norm_mul_self_sub_norm_mul_self_div_two,
      real_inner_eq_norm_add_mul_self_sub_norm_mul_self_sub_norm_mul_self_div_two,
      ← map_add, G.norm_adjoint, G.norm_adjoint, G.norm_adjoint]
  have hgrp (u : G.El) (y : G.Color) : A (G.adjoint u y) = G.adjoint u (A y) := by
    apply ext_inner_right ℝ
    intro z
    have hz : G.adjoint u (G.adjoint u⁻¹ z) = z := by
      rw [← G.adjoint_mul, mul_inv_cancel, G.adjoint_one]
    rw [← hz, hA, hg, inner_inv, hA]
  have he : Module.End.eigenspace A c = ⊤ := by
    apply Or.resolve_left (h.ideals _ ?_ ?_)
    · exact Module.End.hasEigenvalue_of_hasEigenvector (ha.hasEigenvector_eigenvectorBasis rfl i)
    · intro x y hy
      rw [Module.End.mem_eigenspace_iff] at hy ⊢
      rw [hall, hy, map_smul]
    · intro u y hy
      rw [Module.End.mem_eigenspace_iff] at hy ⊢
      rw [hgrp, hy, map_smul]"""),
        ("invariant_scalar h G.minusKilling minusKilling_symm minusKilling_invariant",
         "invariant_scalar h G.minusKilling minusKilling_symm minusKilling_group minusKilling_invariant"),
    ],
    "YM/Push/FINITE_DETECTION/NoLinear.lean": [
        ("(h.ideals I (fun x z hz => ((hI z).mp hz x).symm ▸ I.zero_mem)).resolve_right (by",
         """(h.ideals I (fun x z hz => ((hI z).mp hz x).symm ▸ I.zero_mem)
      (fun u z hz => (hI _).mpr fun x => by
        have e := YM.Gauge.groupSimple_adjoint_ad u (G.adjoint u⁻¹ x) z
        rw [(hI z).mp hz, map_zero, ← G.adjoint_mul, mul_inv_cancel, G.adjoint_one] at e
        exact e.symm)).resolve_right (by"""),
    ],
    "YM/Push/LOOP_COEFFICIENT/Color.lean": [
        ("rcases h.ideals L.ker (fun x y _ => hi x y) with hbot|htop",
         "rcases h.ideals_of_brackets L.ker (fun x y => hi x y) with hbot|htop"),
        ("apply Gauge.invariant_scalar h _ _ hk", "apply Gauge.invariant_scalar h _ _ hi hk"),
    ],
    "YM/Push/STRESS_FLUX/Color.lean": [
        ("obtain h|h := H.ideals (LinearMap.ker l) (fun x y _ => hl x y)",
         "obtain h|h := H.ideals_of_brackets (LinearMap.ker l) (fun x y => hl x y)"),
        ("(hi : ∀ x y z, B (G.ad x y) z = - B y (G.ad x z)) : ∃ c : ℝ, ∀ x y, B x y = c * ⟪x,y⟫_ℝ := by",
         """(hi : ∀ x y z, B (G.ad x y) z = - B y (G.ad x z))
    (hg : ∀ g x y, B (G.adjoint g x) (G.adjoint g y) = B x y) : ∃ c : ℝ, ∀ x y, B x y = c * ⟪x,y⟫_ℝ := by"""),
        ("apply invariant_scalar H B (fun x y => sub_eq_zero.mp ?_) hi",
         "apply invariant_scalar H B (fun x y => sub_eq_zero.mp ?_) hg hi"),
        ("obtain ⟨c,hc⟩ := bilinear_real H A hi",
         "obtain ⟨c,hc⟩ := bilinear_real H A hi (fun g u v => congrArg l (h g u v))"),
    ],
    "YM/AnalyticBridge/VERIFIED_RESET_STEP/Projection.lean": [
        ("bilinear_real hG M (bilinear_infinitesimal M h)", "bilinear_real hG M (bilinear_infinitesimal M h) h"),
    ],
    "YM/Next/STATIONARY/Joint/OnShell.lean": [
        ("(h.ideals P (fun i j hj => by rw [ht _ _ hj]; exact P.zero_mem)).resolve_right hf",
         """(h.ideals P (fun i j hj => by rw [ht _ _ hj]; exact P.zero_mem)
    (fun u j hj => by obtain ⟨b,rfl⟩ := Submodule.mem_span_singleton.mp hj; rw [map_smul,he]; exact hj)).resolve_right hf"""),
        ("(h.ideals P (fun i j _ => (show G.ad i j∈P from hp i j))).resolve_left hh",
         "(h.ideals_of_brackets P (fun i j => (show G.ad i j∈P from hp i j))).resolve_left hh"),
    ],
    "YM/Next/STATIONARY/Films/LeadingRay.lean": [
        ("apply Gauge.invariant_scalar hG _ (iris_dual s hp)",
         "apply Gauge.invariant_scalar hG _ (iris_dual s hp) (iris_tones s hs)"),
    ],
    "YM/Next/MAXWELL/Simple.lean": [
        ("apply (h.ideals V fun a b _ => ht a b).resolve_left; intro hv",
         "apply (h.ideals_of_brackets V fun a b => ht a b).resolve_left; intro hv"),
        ("apply Gauge.invariant_scalar h B _ he", "apply Gauge.invariant_scalar h B _ (fun u x y => H u x y) he"),
    ],
    "YM/UVNext/FREE_STRESS_CERTIFICATE/Color.lean": [
        ("apply Or.resolve_left (h.ideals _ (fun x y _ => hw x y))",
         "apply Or.resolve_left (h.ideals_of_brackets _ (fun x y => hw x y))"),
        ("apply Gauge.invariant_scalar h B (fun x y => ?_) hl",
         "apply Gauge.invariant_scalar h B (fun x y => ?_) hi hl"),
    ],
    "YangMills/WilsonProof/NativeSupport/YM/Extra/WEAK_SCALING_ACTLAW/Color.lean": [
        ("exact (h.ideals V (fun x y _ => he x y)).resolve_left",
         "exact (h.ideals_of_brackets V (fun x y => he x y)).resolve_left"),
        ("apply invariant_scalar h _ _ ht", "apply invariant_scalar h _ _ hB ht"),
    ],
}

# ---- change B ----
EDITS_B = {
    "YM/Price/Intent.lean": [
        ("  minLength : ℕ\n",
         "  minLength : ℕ\n  /-- YM-R110x: nothing in the chain asks for a minimal period. -/\n  short : minLength = 0\n"),
    ],
    "YM/Push/CORRECTED_COLUMNS/Stretch.lean": [
        ("  minLength := U.minLength\n", "  minLength := U.minLength\n  short := U.short\n"),
    ],
    "YM/Next/RANK/Voucher.lean": [
        ("    minLength := P.minLength\n", "    minLength := P.minLength\n    short := P.short\n"),
    ],
    "YM/Push/PRICE_COMPILER/Post.lean": [
        ("  minLength := max a.minLength b.minLength\n",
         "  minLength := max a.minLength b.minLength\n  short := by rw [a.short, b.short]; rfl\n"),
        ("(w : ℕ → ℕ) (x : ℕ) : Wait Y where", "(w : ℕ → ℕ) (x : ℕ) (hx : x = 0 := by rfl) : Wait Y where"),
        ("  minLength := x\n", "  minLength := x\n  short := hx\n"),
    ],
}
# (file, first text of the part that is cut, text at which the file continues)
CUTS_B = [
    ("YM/Progress/JOINT_CALENDAR/Period.lean", "theorem Over.clear {s : Survey G}",
     "/-- Basic family, y = fine hatBeta during the step"),
    ("YM/Progress/JOINT_CALENDAR/Delivery.lean", "/-- Now with simultaneous phase-mesh exponential suppression payments",
     "end YM.Progress.Joint"),
    ("YM/Further/ITERATION_RECIPE_PRODUCER/Menu.lean", "theorem issue (hG : G.Simple) (hs : Package",
     "end YM.Further.IterationRecipe"),
]
# ---- change C ----
EDITS_C = {
    "YM/Planned/PRIMARY_INTEGRAL_295/Lumos.lean": [
        ("   exact ⟨stock (ι:=P.Index) (u:=P.vapor z) h hx (compactMap (ι:=P.Index) "
         "(A:=(harp P.clan).paint (flatten (S:=S) z)) hp.character),hx⟩\n",
         "   have hs := stock (ι:=P.Index) h hx (compactMap (ι:=P.Index) "
         "(A:=(harp P.clan).paint (flatten (S:=S) z)) hp.character)\n"
         "   refine ⟨?_,hx⟩\n   convert hs using 2\n   unfold Torch.vapor\n   congr!\n"),
    ],
}
for more in (EDITS_B, EDITS_C):
    for name, edits in more.items():
        EDITS.setdefault(name, []).extend(edits)
for name, *_ in CUTS_B:
    EDITS.setdefault(name, [])

for name, edits in EDITS.items():
    raw = (src / name).read_text(encoding="utf8")
    text = raw
    for old, new in edits:
        if text.count(old) != 1:
            sys.exit(f"{name}: expected exactly one occurrence, found {text.count(old)}:\n{old}")
        text = text.replace(old, new)
    for file, start, end in CUTS_B:
        if file == name:
            if text.count(start) != 1 or text.count(end) != 1 or text.index(start) > text.index(end):
                sys.exit(f"{name}: cannot find the part to cut")
            text = text[:text.index(start)] + text[text.index(end):]
    (out / name).parent.mkdir(parents=True, exist_ok=True)
    (out / name).write_text(text, encoding="utf8")
    print(sha256(raw.encode()).hexdigest()[:16], "->", sha256(text.encode()).hexdigest()[:16], len(edits), "edits", name)
