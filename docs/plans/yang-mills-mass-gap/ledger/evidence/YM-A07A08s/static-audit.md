# YM-A07A08s | Static comparison receipt

**Reproduced.** The A07 and A08 author logs match the two independent replay transcripts byte for byte. All 10 and 20 source hashes respectively agree with the snapshot. Twenty-five and 24 print sites respectively belong to the two packets. The 28 and 64 reports also count dependencies. Only `YMA07.bracket_tendsto` omits `Classical.choice` from the usual three foundations. The two appearances are the same declaration in separate builds.

The A07r source is the archived `YM-A07r` evidence directory. The A08r directory is present in the base snapshot. The additional cross-checks cover all five A06r modules, 19 overlapping modules from A10r's manifest, four more A10/A10r source files and eight R134L/S modules listed in the R134S transcript. A10r did not need the A08 countermodel. The last two groups of standard-input checks produce four and eight success lines respectively. Each 40-digit object below identifies a Git directory tree, allowing these sibling evidence sets to be checked separately.

These are static comparisons. The builds themselves are recorded in `notes/YM-A07r-claude-lean-replay.md`, `notes/YM-A08r-claude-lean-replay.md`, `notes/YM-A06r-claude-lean-replay.md` and `notes/YM-A10r-attachment-review.md`. No compiler, container, proof assistant or measurement was run for this audit. Hash equality alone does not certify the origin of a log or the interpretation of a theorem.

## Commands

Run in Bash from the plan's `ledger/evidence` at `mathphysics@9509291e` with the additional Git objects available. The `cmp` and `diff` comparisons printed no differences. The path order for `rg` may vary.

```bash
set -eu -o pipefail
a07r=e2d32b12695a00ae10f4f2f496f8697dc2dd115b
a06=376f79b81e6937ba84df63720079c041b1392153
a06r=212167e5532d93470fe2a94e50f05f9052c6de69
a10=ea0de987cad4428cb02d5911b72da255c845bedd
a10r=a432dad574c75c470b9778690e4c28bb664e714b
r134l=5dab6efbb70a40a0430e85533a79ac0e6f8b4b3d
r134s=79b64c6c899285229d11ad0de28def2bff7e5a2c

git show "$a07r:replay.txt" | cmp - YM-A07/lean-audit.txt
cmp YM-A08r/replay.txt YM-A08/lean-audit.txt
sha256sum YM-A0{7,8}/lean-audit.txt
diff -u <(git show "$a07r:replay.txt" | rg '^[0-9a-f]{64}  ' | sort) \
  <(sha256sum YM-R56/BoxRules.lean YM-A07/*.lean | sed -E 's#  [^/]+/#  #' | sort)
diff -u <(rg '^[0-9a-f]{64}  ' YM-A08r/replay.txt | sort) \
  <(sha256sum YM-R56/BoxRules.lean \
    YM-A07/{Geometry,MatrixMargin,MixedBox,NativeMargin,Pressure,Regulator,Transfer}.lean \
    YM-R107/TwoDirectionAt.lean YM-R112/SeedAllWidths.lean YM-R118/WideTori.lean \
    YM-A08/*.lean | sed -E 's#  [^/]+/#  #' | sort)
rg -c '^COMPILED ' YM-A0{7,8}/lean-audit.txt
rg -c 'depends on axioms:' YM-A0{7,8}/lean-audit.txt
rg 'depends on axioms:' YM-A0{7,8}/lean-audit.txt | cut -d: -f3 | sort | uniq -c
rg 'depends on axioms: \[propext, Quot.sound\]' YM-A0{7,8}/lean-audit.txt
rg '^#print axioms' YM-A07/*.lean | wc -l
rg '^#print axioms' YM-A08/*.lean | wc -l

git show "$a06r:replay.txt" | cmp - <(git show "$a06:PropFive.check.txt")
git show "$a06r:replay.txt" | sha256sum
diff -u <(git show "$a06r:replay.txt" | rg '^[0-9a-f]{64}  ' | sort) \
  <({ sha256sum YM-R107/TwoDirectionAt.lean YM-R112/SeedAllWidths.lean \
       YM-R118/WideTori.lean | sed -E 's#  [^/]+/#  #'
     for f in PropFive.lean FromSeed.lean; do
       git show "$a06:$f" | sha256sum | sed "s/  -$/  $f/"
     done; } | sort)

git show "$a10r:modules.sha256" | sha256sum
git show "$a10r:extra.txt" | sha256sum
git show "$a10r:modules.sha256" | rg '  (YM-A0[78]|YM-R(56|107|112|118))/' \
  | sha256sum -c --strict | wc -l
git show "$a10r:modules.sha256" \
  | rg '  YM-A10r?/(WilsonAttachment|StrictWilson|FiniteCheck|FieldVortex)\.lean$' \
  | while read -r sum path; do
      tree=$a10
      if [[ $path == YM-A10r/* ]]; then tree=$a10r; fi
      git show "$tree:${path#*/}" | sha256sum -c --strict <(printf '%s  -\n' "$sum")
    done

git show "$r134s:lean-audit.txt" | sha256sum
git show "$r134s:lean-audit.txt" \
  | rg '^[0-9a-f]{64}  (Matrix|Native|Realization|RowLimit|WilsonRows|RawWilson|HaarData|ReturnHeat)\.lean$' \
  | while read -r sum path; do
      tree=$r134s
      case "$path" in Matrix.lean|Native.lean|Realization.lean) tree=$r134l;; esac
      git show "$tree:$path" | sha256sum -c --strict <(printf '%s  -\n' "$sum")
    done
```

## Recorded output

```text
f087f818acb8c04b0125e592d1062b5e2e36d3ac1ee2dbf1af04ce3416f25c9e  YM-A07/lean-audit.txt
b28744233c7b6b05710d00a044c825ae3d56fa56d4f18e13c8a4e3b962d652ad  YM-A08/lean-audit.txt
YM-A08/lean-audit.txt:20
YM-A07/lean-audit.txt:10
YM-A08/lean-audit.txt:64
YM-A07/lean-audit.txt:28
     90  [propext, Classical.choice, Quot.sound]
      2  [propext, Quot.sound]
YM-A08/lean-audit.txt:'YMA07.bracket_tendsto' depends on axioms: [propext, Quot.sound]
YM-A07/lean-audit.txt:'YMA07.bracket_tendsto' depends on axioms: [propext, Quot.sound]
25
24
b598ad7ad3577e88b6532606210d57bdd2b510e656dff5093cec98f9d491f8e7  -
0178f41779d892ecd69f0647dbd0f89e38aa9c18caac4a8454e7a0498133667e  -
73adbf8e31faefb147238753c379387a82ebece25d1211ab6d0c9ba8d5be81b5  -
19
-: OK
-: OK
-: OK
-: OK
ea9df805017c28b07dedca29669874c9d70b99f398b9f72827ee14770df1eeba  -
-: OK
-: OK
-: OK
-: OK
-: OK
-: OK
-: OK
-: OK
```

## Independent statement readings

The following SHA-256 digests identify the complete Opus 5.5 responses retained by the project. The readings are reports on source text. Their conclusions were compared with the cited definitions in `notes/YM-A07A08s-statements.md`.

| Scope | Response digest |
|---|---|
| A07 | `e6f47d320a85bf470f18b557d04641f9be98ddc248dd315039a7b86347f5cfa4` |
| A08 | `0b05ed6583eab3efd3948c1a1e2b47f35077782a817876ce5c1fb0bc026ccaef` |
| Shared dependencies, growing-mesh control and A10/A10r | `71d4f0f52bf783ba998be9a280e12ce48fa2dd20ec1faa97116f57f316dc44e9` |

The first two requests included each packet's task, note and nine source files. The A08 request also contained three A07 modules. The supplement provided 21 files or excerpts, including R112 lines 1–82 and R118 lines 1–160. The downstream C1–C4 and growth compositions required additional source reading. The first three response digests identify the original readings. They do not imply that those reviews covered the later compositions.

## Reviews of the paper composition

The two subsequent Opus 5.5 requests included the first revision of `notes/YM-A07A08s-seed-scales.md`, SHA-256 `749fa859e39f78b84398063c5b62e538001d8e909de929a7fdc2453a347d4e59`, and selected dependencies. Both reviewers accepted the paper argument conditional on the source checks below.

| Scope | Response digest |
|---|---|
| Sections 1–2, numerical scales and fixed stack | `3c797ce23064591bb8079c6208abeeae86554f1a9823b715cdc7d57f711a099d` |
| Section 3, original sample and regulator order | `e5bdce15116e1e70c2ceb096aee261387cfb3621bcd1b8f5969025b0dc932c1e` |

The revised note makes the coupling and group conditions explicit before the vortex step. It identifies the two integral normalizations, cites `native_costs` for the sign and terminal estimate, and retains only the exact 160 certificate for the six-percent input. The reviewer saw a partial `PropFive` excerpt. The full declaration and its conclusion are at `YM-A06/PropFive.lean:395–417`.

For the original-source review, the five requested checks are addressed as follows.

| Item | Resolution in the revised paper argument |
|---|---|
| R1 | Section 3 uses the literal sample and finite dimension in `R46/NativeError`. It unfolds both diagonal and tail. |
| R2 | The original `Family.S` and its schedule force a multiple of four. An arbitrary odd period would fail the reflected half-length identities. |
| R3 | Positive targets and the common positive-time transfer for every mixed rectangle use R54–R56, independently of the nominated R37 strip. |
| R4 | The October axis abbreviation, the log of the real integral, the axis permutation and the uniform graph identity are specified. |
| R5 | Strict denominator growth combined with the cofinal inner mesh gives every fixed lower bound on the fused filter. The corrected bracket index $e$ satisfies $e>c$. |

The manual comparison of the October source used `git show "$pin:$file" | nl -ba` at `OpenAI-YM-20261028@3456e5e75cf8d4cd558955a5c7638fba2d68f464`. The pinned project specifies Lean 4.32.0. Its complete build was outside this audit. The revised identifications are paper statements. The two reviewers did not replay or approve a new composed declaration.
