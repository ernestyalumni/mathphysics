# Addendum to the brief for the second reducer (follow-up run)

You wrote `reduce_second.rs` and `NOTES.md` from `BRIEF-second-reducer.md`. Both are here, unchanged. Extend the program as follows. You will not see any data or results.

1. **Title line.** Data files begin with one line `# YM-NA1 window v1`, which the brief did not mention. Accept a first line that starts with `# YM-NA1` and contains no name/value pairs, and ignore it. Reject such a line anywhere else.
2. **Option `--without-center`.** When it is the first argument, the center family (k = 0) takes no part in any selection: neither in the linear selection nor in the ramps. Only *broad* and *momentum* remain, at all four levels (8 linear families, 24 ramps). Everything else is unchanged: the statistics, the errors, alpha and the class rule. Checks (a), (b) and (c) still cover all observables. It must combine with `--group`, as in `reduce_second --without-center --group NAME FILE1 FILE2`, and with a single file.
3. Without the option the program must behave exactly as before. Test that its output on your synthetic files is byte-identical to the output of the unchanged program.
4. Add synthetic tests in which the center family would be selected without the option and is excluded with it, with known exact answers.
5. Update `NOTES.md`: the two changes, your readings, and the tests with their numbers.

Same rules as before: read and write only in this directory, no web, no installs, Rust standard library only, compiled with `rustc -O --edition 2021` without warnings. Delete large synthetic files when you are done.
