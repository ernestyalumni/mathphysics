#!/usr/bin/env python3
"""YM-R110y. Import graph of the November source and the reachability facts used in YM-R110w and YM-R110y.

Usage:  python3 import_graph.py <git directory that holds the pinned commit> [<revision, default FETCH_HEAD>]

The directory is any clone or bare fetch of the public repository OpenAI-YM-20261104 that contains the commit
c1bb5a5566b2bad9d593980d470439f815895317, for example

    git init src && cd src && git fetch --depth 1 https://github.com/yang-mills-group/OpenAI-YM-20261104 c1bb5a5566b2bad9d593980d470439f815895317

Nothing is checked out and nothing is compiled: the files are read from the object store.
"Reachable from X" means: in the transitive closure of the `import` lines starting at X (Mathlib imports dropped;
only the first 6000 bytes of each file are read, where the imports are). An import is necessary for a use, not sufficient.
"""
import collections, re, subprocess, sys

repo = sys.argv[1]; rev = sys.argv[2] if len(sys.argv) > 2 else 'FETCH_HEAD'
git = ['git', '-C', repo]
files = [f for f in subprocess.run(git + ['ls-tree', '-r', '--name-only', rev], capture_output=True, text=True).stdout.split('\n')
         if f.startswith('lean/') and f.endswith('.lean')]
proc = subprocess.Popen(git + ['cat-file', '--batch'], stdin=subprocess.PIPE, stdout=subprocess.PIPE)
def read(path):
    proc.stdin.write((rev + ':' + path + '\n').encode()); proc.stdin.flush()
    size = int(proc.stdout.readline().split()[2]); data = proc.stdout.read(size); proc.stdout.read(1)
    return data.decode('utf-8', 'replace')
mod = lambda f: f[len('lean/'):-len('.lean')].replace('/', '.')
imp, conn = {}, []
for f in files:
    text = read(f)
    imp[mod(f)] = [m for m in re.findall(r'^import\s+([\w\.]+)', text[:6000], flags=re.M) if not m.startswith('Mathlib')]
    if re.search(r'\[(Preconnected|Connected|PathConnected)Space', text): conn.append(mod(f))
proc.stdin.close()
rev_imp = collections.defaultdict(set)
for m, deps in imp.items():
    for d in deps: rev_imp[d].add(m)
def closure(root):
    seen, stack = {root}, [root]
    while stack:
        for y in imp.get(stack.pop(), ()):
            if y not in seen: seen.add(y); stack.append(y)
    return seen
def path(root, target):
    prev, queue = {root: None}, collections.deque([root])
    while queue:
        x = queue.popleft()
        if x == target: break
        for y in imp.get(x, ()):
            if y not in prev: prev[y] = x; queue.append(y)
    out, x = [], target
    while x is not None: out.append(x); x = prev.get(x)
    return out[::-1]
EX, MA = 'Comparators.Existence.Solution', 'Comparators.Matching.Solution'
E, M = closure(EX), closure(MA)
print('lean files:', len(imp))
print('modules that nothing imports:', sorted(m for m in imp if not rev_imp.get(m)))
print('reachable from the existence proof (%s): %d' % (EX, len(E)))
print('reachable from the matching proof  (%s): %d' % (MA, len(M)))
print()
print('files with a connected-space instance hypothesis: %d' % len(conn))
for m in sorted(conn): print('   %-70s existence: %-5s matching: %s' % (m, m in E, m in M))
print()
groups = {
 'uses of Simple.ideals': ['YM.Gauge.Casimir', 'YM.MS.Color.Only', 'YM.Next.MAXWELL.Simple', 'YM.Next.STATIONARY.Joint.OnShell', 'YM.Push.FINITE_DETECTION.NoLinear', 'YM.Push.LOOP_COEFFICIENT.Color', 'YM.Push.STRESS_FLUX.Color', 'YM.UVNext.FREE_STRESS_CERTIFICATE.Color', 'YangMills.WilsonProof.NativeSupport.YM.Extra.WEAK_SCALING_ACTLAW.Color'],
 'uses of invariant_scalar': ['YM.Gauge.Casimir', 'YM.MS.Color.Triple', 'YM.Next.MAXWELL.Simple', 'YM.Next.STATIONARY.Films.LeadingRay', 'YM.Push.LOOP_COEFFICIENT.Color', 'YM.Push.STRESS_FLUX.Color', 'YM.RG08.Rudder.Loop.Console', 'YM.RegulatorIR.Pupil.Earned', 'YM.UVNext.FREE_STRESS_CERTIFICATE.Color', 'YangMills.WilsonProof.NativeSupport.YM.Extra.WEAK_SCALING_ACTLAW.Color'],
 'constructions of minLength': ['YM.Next.RANK.Voucher', 'YM.OPE.Coverage.Curtain', 'YM.OPE.Coverage.Tour', 'YM.Progress.JOINT_CALENDAR.Period', 'YM.Push.CORRECTED_COLUMNS.Stretch', 'YM.Push.PRICE_COMPILER.Post', 'YM.RG12.Common.Advance', 'YM.SharpGram.Dense.Cover'],
 'block kernel (YM-R110y, section 1)': ['YM.RG.Patch', 'YM.RG.Block', 'YM.Branch.Uniform', 'YM.Branch.Synchronize', 'YM.Branch.Center', 'YM.Gauge.MatrixGroup', 'YM.Gauge.Lie', 'YM.Gauge.Chart'],
 'period chain (YM-R110y, section 3)': ['YM.Progress.JOINT_CALENDAR.Delivery', 'YM.Further.ITERATION_RECIPE_PRODUCER.Menu', 'YM.Further.ITERATION_RECIPE_PRODUCER.Paper', 'YM.Further.ITERATION_RECIPE_PRODUCER.Author'],
 'files cited in YM-R110w': ['YM.RG.History', 'YM.Vac.Shelter', 'YM.SectorNext.VACUUM_NORMALIZATION.Stripped', 'YM.AnalyticBridge.VERIFIED_RESET_STEP.Evaluation', 'YM.AnalyticBridge.VERIFIED_RESET_STEP.Trays', 'YM.PhysicalNext.RG_NEXT_COMPLETE_REPEATABLE_NONLINEAR_STEP.Song.Embassy', 'YM.Next.FLUCTUATIONS.Sector', 'YM.AnalyticNext.CONNECTED_ACTIVITY_JETS_E6.Fact', 'YM.PhysicalNext.RG_NEXT_COMPLETE_REPEATABLE_NONLINEAR_STEP.Fare.Verm', 'YM.PhysicalNext.RG_NEXT_COMPLETE_REPEATABLE_NONLINEAR_STEP.Trio.Card', 'YM.FullVolume.Scalar', 'YM.FullVolume.Glide.Vac', 'YM.Further.GAUSSIAN_SCALAR_LEDGER.Columns', 'YM.Further.GAUSSIAN_SCALAR_LEDGER.Local', 'YM.Further.GAUSSIAN_SCALAR_LEDGER.LogWindow', 'YM.Further.PHYSICAL_PERIOD_LIMIT_F933.Macrame', 'YM.AllOrder.High.Canon', 'YM.AllOrder.Horizon.Files', 'YM.AllOrder.Horizon.Pair', 'YM.AllOrder.Horizon.Ticket', 'YM.IterationFour.Vacuum.Step', 'YM.Integration.LocalComparisonVacuum', 'YM.Integration.RootedVacuumWinding', 'YM.Integration.FVA1Physical.MixedResets.VacuumCover', 'YM.Integration.WilsonGaussianDeterminantVolume'],
}
for title, mods in groups.items():
    print(title)
    for m in mods: print('   %-86s existence: %-5s matching: %s' % (m, m in E, m in M))
    print()
t = 'YM.Further.ITERATION_RECIPE_PRODUCER.Menu'
print('a shortest import path from the existence proof to %s:' % t)
for m in path(EX, t): print('   ', m)
