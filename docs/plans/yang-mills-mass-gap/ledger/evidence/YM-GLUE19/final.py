# YM-GLUE19: long runs at the worst pins found by runs B, E, F (and at V = 0 and the aligned pins), lags up to 6. Every value is an upper bound on the gap for these pins; it falls with the lag.
import numpy as np, glob, re, os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); from geo import Box; import ladder as la, gap as gp; from bench import dress
la.BIN = os.path.join(HERE, "boxgap"); THR = {"2211": 5/6, "2221": 2/3, "2222": 1/2, "3333": 1/3}; want = sys.argv[1:] or ["2211", "2221", "2222", "3333", "D4n2"]
def line(tag, b, thr, X, t0):
    g = gp.gap(X, lags=(1, 2, 3, 4, 6), fit=2); best = min(x+3*e for x, e in g.values()); print(f"{tag} beta {b} threshold {thr:.4f}: "+"  ".join(f"{t}: {x:.4f}({1e4*e:.0f})" for t, (x, e) in g.items())+("  refuted" if best < thr else "  not refuted")+f"  [{time.time()-t0:.0f} s]", flush=True)
for w in want:
    for f in sorted(glob.glob(f"{HERE}/pins/pins-{w}-*beta*.txt"), key=lambda s: (re.search(r"g(\d)-", s).group(1) if "-g" in s else "", float(re.search(r"beta([\d.]+)\.txt", s).group(1)))):
        b = float(re.search(r"beta([\d.]+)\.txt", f).group(1)); V = np.loadtxt(f); t0 = time.time()
        if w == "D4n2": line("hypercube, all links free (run B)", b, .5, gp.sample(4, 2, b, V, 200000, 300, 5), t0); continue
        g = re.search(r"-g(\d)-", f).group(1) == "1"; B = Box(tuple(int(c) for c in w), g); X = la.sample(B, b, V, 30000 if w == "3333" else 200000, 17, 300); line(f"box {w} {'in the gauge' if g else 'all links free'}", b, THR[w], dress(X, B) if w == "3333" else X, t0)
