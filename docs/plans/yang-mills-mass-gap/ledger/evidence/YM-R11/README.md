# Evidence for YM-R11

## `kernel-14576/`: negative control for a Lean kernel

- `Bug.lean` is the reproducer published in the Lean 4 issue tracker, issue 14576, "Kernel accepts wrong-structure projections, allowing an axiom-free proof of False" (<https://github.com/leanprover/lean4/issues/14576>, opened 2026-07-28). It is copied from the issue text. The page was fetched as Markdown, where backticks and square brackets arrive escaped; the escapes were removed and nothing else was changed. SHA-256 of the file: `f46b478f0838cd4b5a78a0e0beaa5947ef17851e24e5aa015e7e384bcdf7186a`.
- `run.sh IMAGE [IMAGE ...]` runs `lean --trust=0 Bug.lean` in each Docker image with no network and a read-only mount, and prints one verdict per image: `AFFECTED` when the kernel accepts `theorem boom : False` and `#print axioms boom` reports no axioms, `REJECTED` when the kernel refuses the declaration. Its exit status is 1 if any image is affected.
- `output-2026-11-29.txt` is the output of

      ledger/evidence/YM-R11/kernel-14576/run.sh ym-lean:4.32.0 claw-work/lean-agent:lean4.35.0-mathlib

  Lean 4.32.0 is affected. Lean 4.35.0 rejects the file with `(kernel) invalid projection`.

The control tests a kernel. It says nothing about any proof checked by that kernel.

## `autoimplicit/`

- `default-is-on.lean` compiles in Lean 4.35.0 with default options: the unbound `x` in `theorem foo : x = x` becomes an implicit argument. With `-DautoImplicit=false` the same file is rejected.
- `check-strict-autoimplicit-off-2026-11-29.txt` holds the verdict lines of `formal/check.sh --strict` after the options `-DautoImplicit=false -DrelaxedAutoImplicit=false` were added to it: all twelve modules of that day compile and the 123 theorems report only the three standard axioms. So no statement relied on an automatically bound variable.
- `check-strict-final-2026-11-29.txt` holds the verdict lines of the same check after `YMFormal.Mesh` was added: thirteen modules, 125 theorems, the three standard axioms only.
