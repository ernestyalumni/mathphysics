# YM-R11 — Do the techniques of the Riemann-hypothesis Lean proof help the mass-gap program?

Tier T4 (assessment) with T3 readers · Workstreams A and C · Depends on: nothing · Blocks: nothing · Review: T3 of a different model family · Budget: one session

Requested by Ernest on 2026-11-28: check whether the techniques of the November 2026 Alpöge–Claude proof of the Riemann hypothesis, and of the projects that verified, condensed and reconstructed it, are of use to this program. Be strict: time and machines are limited, and the target is the mass gap.

## Sources

Paths are relative to `repos/` (the parent of this repository). None of them is edited.

| Repo | Role |
|---|---|
| `leanprover-community/riemann-hypothesis` | Community edition of the condensed Lean proof. |
| `jimjamzola/RH-Alpoge-Reconstruction` | Adriazola's prose reconstructions, audit reports and passage-to-Lean ledger. |
| Further repositories named in the request (verification receipts, dependency extraction, proof atlases) | Checked for existence and for tools that port to another Lean project. Pins are recorded in the note. |

## Do

1. State the proof's techniques in abstract form, separated into: the analytic criterion, the accounting, the arithmetic engine, and the engineering of the formal development and its audits.
2. For each technique, write the closest statement in reflection-positive lattice gauge theory as mathematics, and give one verdict: no counterpart, already in the program, known dead end, or open and worth a named test.
3. Apply the program's filters to every candidate: an argument that works for U(1) in four dimensions at weak coupling is wrong; an argument must say how it crosses from weak coupling to the infrared.
4. Run a test only where its outcome can change a decision. Record tests that were considered and not run, with the reason.
5. For the engineering practices, name what we adopt, what we skip, and the cost.

## Deliverable

`PLAN/notes/YM-R11-rh-techniques-transfer.md` with the sections of protocol §5, and any code or Lean that a test needed, in its owning directory.

## Acceptance

Every verdict cites the source location it rests on. Every adopted practice names the file of ours that changes. The note ends with a ranked list of at most five actions and an explicit list of what not to do.

## Do not

Claim any step toward the infrared input. Edit the source repositories. Use the GPU or other machines unless a test that can change a decision needs them.
