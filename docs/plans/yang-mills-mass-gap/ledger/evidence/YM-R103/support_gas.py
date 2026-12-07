"""Rational four-link-cycle controls for a discrete two-plaquette gauge transfer."""
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import product

def links(mask):
    return [e for e in range(mask.bit_length()) if mask >> e & 1]

def compare(faces, marks, layers=4, w=F(1, 3), z=F(1, 100)):
    width = max(faces).bit_length()
    vertex_count = width * layers
    neighbors = [1 << i for i in range(vertex_count)]
    for k in range(layers):
        for edge in range(width):
            site = k * width + edge
            for face in faces:
                if face >> edge & 1:
                    neighbors[site] |= face << (k * width)
            if k: neighbors[site] |= 1 << (site - width)
            if k + 1 < layers: neighbors[site] |= 1 << (site + width)

    @lru_cache(None)
    def closure(sites):
        frontier = sites & -sites
        seen = 0
        while frontier:
            seen |= frontier
            near = 0
            for j in links(frontier): near |= neighbors[j]
            frontier = near & sites & ~seen
        return seen

    def boundary(sites):
        result = sites
        for j in links(sites): result |= neighbors[j]
        return result

    def choices(k):
        for selected in range(1 << len(faces)):
            toggle, hull = 0, 0
            for f in links(selected):
                toggle ^= faces[f]
                hull |= faces[f]
            base = z ** selected.bit_count()
            yield toggle, hull, base
            if k in marks:
                mark_face, parameter = marks[k]
                if parameter:
                    yield toggle ^ mark_face, hull | mark_face, base * parameter

    options = [list(choices(k)) for k in range(layers)]
    transfer = {0: F(1)}
    for actions in options:
        new = defaultdict(F)
        for state, coeff in transfer.items():
            for change, _, factor in actions:
                end = state ^ change
                new[end] += coeff * factor * w ** end.bit_count()
        transfer = new
    direct = transfer[0]

    # Independently enumerate physical character paths and keep the scalar activities
    # of isolated supports. Recombine by hard-core exclusion on the cell graph.
    activities = defaultdict(F)
    vacuum_paths = 0
    for path in product(*options):
        state, sites, amp = 0, 0, F(1)
        for k, (delta, touched, coeff) in enumerate(path):
            end = state ^ delta
            active = state | end | touched
            if active:
                assert active.bit_count() >= 4
            sites |= active << (k * width)
            amp *= coeff * w ** end.bit_count()
            state = end
        if state: continue
        vacuum_paths += 1
        if sites and closure(sites) == sites:
            activities[sites] += amp

    activities = [(s, boundary(s), x) for s,x in activities.items() if x]
    def compatible(start, forbidden):
        total = F(1)
        for i in range(start, len(activities)):
            support, hood, value = activities[i]
            if not forbidden & support:
                total += value * compatible(i + 1, forbidden | hood)
        return total
    reconstructed = compatible(0, 0)
    assert reconstructed == direct
    return direct, len(activities), vacuum_paths

for name, faces in [('shared edge', (15, 120)), ('separated', (15, 240))]:
    lam, eta = F(1, 200), F(1, 250)
    values = {}
    for i,j in product(range(2), repeat=2):
        v,n,p = compare(faces, {0:(faces[0],i*lam), 3:(faces[1],j*eta)})
        values[i,j] = v
        if i*j: print(f'{name}: {n} connected supports, {p} vacuum paths')
    a = values[0,0]
    derivative = (a*values[1,1] - values[1,0]*values[0,1])/(a*a*lam*eta)
    print(f'  mixed logarithmic source derivative = {derivative}')
    assert (derivative == 0) == (name == 'separated')
w=F(1,3)
single,_,_ = compare((15,), {0:(15,F(1)),3:(15,F(1))}, w=w,z=F(0))
assert single == 1+w**12
print('free same-square three-step covariance =', single-1)
