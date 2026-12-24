#!/usr/bin/env python3
"""Sort the hits of the text search by the closures.  Reads lists made by git grep (data only)."""
import sys, json, collections, re
base = sys.argv[1]
cl = json.load(open(base + "/closures.json"))
A, B, H = set(cl["A"]), set(cl["B"]), set(cl["H"])
chain = A | B

def mod_of(line):
    parts = line.rstrip("\n").split(":", 3)
    f = parts[1]
    return f[len("lean/"):-len(".lean")].replace("/", "."), int(parts[2]), parts[3]

def load(name):
    out = []
    for line in open(base + "/" + name, errors="replace"):
        try:
            out.append(mod_of(line))
        except Exception:
            pass
    return out

print("=== declarations `axiom` / `opaque` (whole source)")
for m, n, t in load("hits-decl.txt"):
    print("  in chain:" if m in chain else "  outside: ", m, n, "|", t.strip()[:40])

print("=== words, counted over the whole source and inside the chain (A or B)")
words = ["sorry", "native_decide", "bv_decide", "implemented_by", "extern", "unsafe", "partial", "ofReduceBool",
         "trustCompiler", "reduceBool", "lcProof", "skipKernelTC", "addDecl", "unsafeCast", "ofReduceNat", "csimp"]
cnt_all, cnt_chain, ex = collections.Counter(), collections.Counter(), collections.defaultdict(list)
for m, n, t in load("hits-words.txt"):
    for w in words:
        if re.search(r"(?<![A-Za-z0-9_'.])" + re.escape(w) + r"(?![A-Za-z0-9_'])", t):
            cnt_all[w] += 1
            if m in chain:
                cnt_chain[w] += 1
                if len(ex[w]) < 3:
                    ex[w].append((m, n, t.strip()[:40]))
for w in words:
    print(f"  {w:15s} whole source: {cnt_all[w]:4d}   in chain: {cnt_chain[w]:4d}")
for w in words:
    for m, n, t in ex[w]:
        print("   ", w, "|", m, n, "|", t)

print("=== set_option: names and values, inside the chain")
opt = collections.Counter()
for m, n, t in load("hits-setopt.txt"):
    if m in chain:
        mm = re.match(r"\s*set_option\s+(\S+)\s+(\S+)", t)
        if mm:
            opt[(mm.group(1), mm.group(2))] += 1
names = collections.defaultdict(list)
for (k, v), c in opt.items():
    names[k].append((v, c))
for k in sorted(names):
    vals = sorted(names[k], key=lambda x: -x[1])
    print(f"  {k:40s}", "; ".join(f"{v} x{c}" for v, c in vals[:6]), ("..." if len(vals) > 6 else ""))

print("=== meta code (macro, elab, syntax, #eval, run_cmd, initialize, open Lean): inside the chain")
k = 0
for name in ["hits-meta.txt", "hits-meta2.txt"]:
    for m, n, t in load(name):
        tag = "in chain:" if m in chain else "outside: "
        print("  ", tag, m, n, "|", t.strip()[:40])
        k += 1
print("  lines:", k)

print("=== second pass: declarations and tactics")
pats = {"partial/unsafe declaration": r"(^|[^A-Za-z0-9_'.])(partial|unsafe)\s+(def|instance|theorem|abbrev|inductive|structure)",
        "the word admit": r"(^|[^A-Za-z0-9_'.])admit([^A-Za-z0-9_']|$)", "sorryAx": r"sorryAx",
        "the word stop": r"(^|[^A-Za-z0-9_'.])stop([^A-Za-z0-9_']|$)", "#exit": r"#exit", "debug.": r"debug\.",
        "@[extern": r"@\[extern", "decreasing_by": r"decreasing_by"}
tac = re.compile(r"(^\s*stop\s*$)|(^\s*stop\s*(--|/-))|([;·]\s*stop\s*($|;|--))|(\bby\s+stop\b)|(<;>\s*stop\b)|(^\s*admit\s*$)|([;·]\s*admit\s*($|;|--))|(\bby\s+admit\b)|(<;>\s*admit\b)|(^\s*·\s*(stop|admit)\s*$)")
c_all, c_chain = collections.Counter(), collections.Counter()
t_all = t_chain = 0
for m, n, t in load("hits-more.txt"):
    for k, p in pats.items():
        if re.search(p, t):
            c_all[k] += 1
            if m in chain:
                c_chain[k] += 1
    if tac.search(t):
        t_all += 1
        if m in chain:
            t_chain += 1
for k in pats:
    print(f"  {k:28s} whole source: {c_all[k]:5d}   in chain: {c_chain[k]:5d}")
print(f"  lines where stop or admit stands as a tactic: whole source {t_all}, in chain {t_chain}")
