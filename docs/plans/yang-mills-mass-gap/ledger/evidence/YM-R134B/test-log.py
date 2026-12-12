"""Check the static evidence script against bounded transcript alterations."""
from pathlib import Path
from subprocess import run
from sys import argv, executable

evidence, staged, log, trial_dir = map(Path, argv[1:])
trial_dir.mkdir(exist_ok=False)
body = log.read_text()
gate = evidence / "YM-R134B" / "verify-log.py"
cmd = [executable, gate, evidence, staged]
good = run([*cmd, log], capture_output=True, text=True)
if good.returncode or 'PASS 70 source hashes, 230 axiom reports, 87 in R134B' not in good.stdout:
    raise ValueError(f'Invalid baseline: {good.stderr} {good.stdout}')
print(good.stdout.strip())
lines = body.splitlines(keepends=True)
term = [s for s in lines if "'YMR134B.Cold.no_plaquette_signal' depends on axioms:" in s]
if len(term) != 1:
    raise ValueError('Expected exactly one final cluster theorem')
victim = term[0]
variants = {
    "input-hash": body.replace(lines[1], "f"*64 + lines[1][64:], 1),
    "missing-theorem": body.replace(victim, "", 1),
    "other-theorem": body.replace("YMR134B.Cold.no_plaquette_signal", "YMR134B.different"),
    "other-namespace": body.replace("YMR134B.Cold.no_plaquette_signal", "Other.no_plaquette_signal"),
    "extra-declaration": body.replace(victim, victim + victim, 1),
    "new-axiom": body.replace(victim, victim.replace("propext", "newAssumption"), 1),
    "trailing": body + "unexpected trailing card\n",
    "version": body.replace("version 4.35.0", "version 4.34.0", 1),
}
for title, changed in variants.items():
    if changed == body:
        raise ValueError(f'Control {title} made no change')
    sample = trial_dir / (title + ".txt")
    sample.write_text(changed)
    r = run([*cmd, sample], capture_output=True, text=True)
    if not r.returncode or "ValueError:" not in r.stderr:
        raise ValueError(f'Failed control {title}: {r.stdout} {r.stderr}')
    print("REJECT", title, r.stderr.splitlines()[-1])
