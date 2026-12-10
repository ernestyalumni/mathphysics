# YM-A05b — What the formal library states

The specification is item 4 of the session queue, which uses the number YM-A05. The file `tasks/YM-A05.md` already exists and is a different task, an outline spot-check. It was not edited. This file is the packet for the formal audit. It is not a second copy of the outline spot-check.

## Why

The chain from the seed to the gap is kernel-checked as abstract statements. No single prose note unfolds each declaration, says what it assumes and concludes, and marks which hypotheses are discharged for the Wilson theory. Earlier audits found formal statements weaker than the prose around them.

## What will be done

1. Inventory every Lean file named in the queue: main declarations, with file and line, the statement in prose after one unfolding of the definitions, and where an axiom report is archived.
2. One prose statement of what is kernel-checked about "seed implies gap," every remaining premise, and whether it is discharged for the Wilson theory.
3. Strength and vacuity, by reading: hypotheses that could be unsatisfiable or trivial, structures quantified over arbitrary functions, statements about zero, and differences between a note and a declaration.
4. The bridge between `Hyp` in `ledger/evidence/YM-R112/SeedAllWidths.lean` and `box_short_recurrence`, as a paper statement. No Lean build.
5. Where a declaration does not say what a note claims, quote both.

## Acceptance

Every statement in the tables is traceable to a file and a line. The list of open premises of the chain is complete, and each is marked discharged, with the place, or open.

## Out of scope

A Lean build. Editing existing Lean files, notes, or `tasks/YM-A05.md`. A proof of the seed or of the mass gap. Web access.

## State

2026-12-10. Branch `ym/YM-A05-grok-formal-audit`, created from `master` at `f57e9093`. The note `notes/YM-A05-formal-statement-audit.md` records `conditional_gap_short`, the $\mathbb Z_2$ discharge, `native_costs`, a paper bridge to `Hyp`, the modules through `SlabComparison`, the two-direction area law, the conditional continuum band in `YM-O10`, and the statements of `AxisEnergy.lean`, `GraphHeat.lean`, `BoxRules.lean`, `AxisCut.lean`, `GraphTrace.lean`, `WilsonRecursion.lean`, `WilsonDyadic.lean`, `AxisOriginal.lean`, and `Layer.lean`. `dyadic_cost` still assumes the seed at scale $n$ is at most $1/45$. The layer is a $\pm 1$ system with an arbitrary spatial energy. A name search did not find definitions of `Gauge`, `Wilson.partition`, `heat`, `evenPart`, `weight_second`, or `strip_cube`. One `stripPartition` is defined in `ledger/evidence/YM-R37/Rectangular.lean`, and the import in `AxisOriginal.lean` was not identified with that file. The task is not finished. The Wilson seed is not discharged.
