# Frozen YM-R168 release protocol

Follow the design in tasks/YM-R168.md with corollaries.md and doubled.md. The clean run starts with the 32-source YM-R165 replay and ends with five new modules. Use the same read-only pinned source stage, clean temporary build, offline Lean 4.35.0 mathlib image and one thread. Expect a transcript of 37 sources and 123 dependency reports, including all 85 baseline reports. These are the five ordered additions with SHA-256 and report counts.

| Module | SHA-256 | Reports |
| --- | --- | ---: |
| OneAxis | dbed1c180bea79916828d32ba8bc76d29169c9fba45cb53821e779dacb9a2abd | 5 |
| Pressure | 497a690309d498cb038c4d5b221c73b3f17d7073b75b8c181d7ef9787fd814b4 | 5 |
| LimitBoxes | 2211d6502cf409410c7c617a9e21d501217910a733639c030d345c9469d36762 | 8 |
| NativePressure | c889e0d8a014841ddd70bebc0b691b6edf25e0fa957c54cb2b98c9e9fb94b50b | 6 |
| Uniform | 69ab3e9f46e49c859183ab6213889cb3352c18895457d6fd5dd779c024f9f2f3 | 14 |

Use check.sh on the combined evidence and stage, then verify.py with those two arguments followed by the transcript. Expect a pass including the archived baseline hash after restoring its footer. Expect rejection for each separate modification of the new log, changing the first source digest, substituting an extra axiom in the wilson_cube report, removing the last line or appending a second final line. The other-family session must start its own clean run and compare the full transcript. These are checks of the transcript parser. They do not replace the Lean run or constitute tests of the physical input.

The incremental builds accepted the five modules after the diagnostics in the supplements. The clean run uses no development build artifacts.
