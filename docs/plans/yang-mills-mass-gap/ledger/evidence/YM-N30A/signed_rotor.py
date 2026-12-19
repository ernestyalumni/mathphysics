#!/usr/bin/env python3
"""Signed magnetic sparse matrix on the one- and two-open-cube SU(2) rotors."""
from argparse import ArgumentParser
from collections import defaultdict
from functools import lru_cache
from itertools import combinations, product
from math import fsum, prod, sqrt
from pathlib import Path
import json
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "YM-N29r"))
from cg_oracle import cg, dot, inv


TOL = 1e-10
LOCAL_TOL = 1e-11
local_errors = []
local_norms = []
local_calls = 0


def add_vertex(vertex, axis):
    return tuple(x + (a == axis) for a, x in enumerate(vertex))


class Face:
    def __init__(self, graph, cycle):
        self.cycle = tuple(cycle)
        self.edges = tuple(graph.edge_id[frozenset((a, b))]
                           for a, b in zip(self.cycle, self.cycle[1:] + self.cycle[:1]))
        self.reversed = sum(graph.edges[e][0] != a for a, e in zip(self.cycle, self.edges))
        self.sign = (-1) ** (self.reversed + len(self.cycle))
        self.marked_vertices = tuple(
            (v, graph.incident[v].index(self.edges[i - 1]),
             graph.incident[v].index(self.edges[i]))
            for i, v in enumerate(self.cycle)
        )
        self.mask = sum(1 << e for e in self.edges)

    def reverse(self, graph):
        return Face(graph, self.cycle[:1] + self.cycle[:0:-1])


class Graph:
    def __init__(self, nx):
        self.nx = nx
        self.coords = tuple(product(range(nx + 1), range(2), range(2)))
        self.vertex_id = {v: i for i, v in enumerate(self.coords)}
        self.edges = []
        for v in self.coords:
            for direction in range(3):
                w = add_vertex(v, direction)
                if w in self.vertex_id:
                    self.edges.append((self.vertex_id[v], self.vertex_id[w]))
        self.edges = tuple(self.edges)
        self.edge_id = {frozenset(edge): i for i, edge in enumerate(self.edges)}
        self.incident = tuple(tuple(i for i, edge in enumerate(self.edges) if v in edge)
                              for v in range(len(self.coords)))
        assert all(len(inc) <= 4 for inc in self.incident)
        faces = []
        for v in self.coords:
            for a, b in combinations(range(3), 2):
                va, vb = add_vertex(v, a), add_vertex(v, b)
                vab = add_vertex(va, b)
                if vab in self.vertex_id:
                    faces.append(Face(self, tuple(self.vertex_id[w]
                                                 for w in (v, va, vab, vb))))
        self.faces = tuple(faces)
        self.adjacency = [[int(i != j and bool(set(f.edges) & set(g.edges)))
                           for j, g in enumerate(self.faces)]
                          for i, f in enumerate(self.faces)]
        assert all(len(set(f.edges) & set(g.edges)) <= 1
                   for f, g in combinations(self.faces, 2))

    def vertex_labels(self, labels, vertex):
        result = tuple(labels[e] for e in self.incident[vertex])
        return result + (0,) * (4 - len(result))

    def cycle_masks(self):
        """Build a spanning tree, then the fundamental cycle mask of each chord."""
        n = len(self.coords)
        representatives = list(range(n))

        def root(v):
            while representatives[v] != v:
                v = representatives[v]
            return v

        tree = [[] for _ in range(n)]
        chords = []
        for e, (a, b) in enumerate(self.edges):
            ra, rb = root(a), root(b)
            if ra == rb:
                chords.append(e)
            else:
                representatives[rb] = ra
                tree[a].append((b, e))
                tree[b].append((a, e))

        def path_mask(a, b):
            stack = [(a, -1, 0)]
            while stack:
                v, previous, mask = stack.pop()
                if v == b:
                    return mask
                for w, edge in tree[v]:
                    if w != previous:
                        stack.append((w, v, mask ^ (1 << edge)))
            raise AssertionError("spanning tree disconnected")

        cycles = [path_mask(*self.edges[e]) ^ (1 << e) for e in chords]
        masks = [0]
        for cycle in cycles:
            masks.extend(mask ^ cycle for mask in masks[:])
        assert len(set(masks)) == len(masks)
        for mask in masks:
            assert all(sum((mask >> e) & 1 for e in inc) % 2 == 0
                       for inc in self.incident)
        return tuple(sorted(masks))

    def j1_states(self, masks):
        states = []
        for mask in masks:
            labels = tuple((mask >> e) & 1 for e in range(len(self.edges)))
            dims = [len(inv(self.vertex_labels(labels, v)))
                    for v in range(len(self.coords))]
            assert min(dims) >= 1
            states.extend((labels, tuple(tensor)) for tensor in product(*(range(d) for d in dims)))
        return tuple(states)

    def face_state(self, face):
        labels = tuple(int(e in face.edges) for e in range(len(self.edges)))
        dims = [len(inv(self.vertex_labels(labels, v))) for v in range(len(self.coords))]
        assert dims == [1] * len(self.coords)
        return labels, (0,) * len(self.coords)

    def vacuum(self):
        return (0,) * len(self.edges), (0,) * len(self.coords)

    def face_phase(self, face):
        labels, _ = self.face_state(face)
        phase = face.sign
        for v, incoming, outgoing in face.marked_vertices:
            magnetic = [0] * 4
            magnetic[outgoing] = 1
            vector = inv(self.vertex_labels(labels, v))[0]
            value = sqrt(2) * vector[tuple(magnetic)]
            assert abs(abs(value) - 1) < LOCAL_TOL
            phase *= 1 if value > 0 else -1
        return phase


@lru_cache(maxsize=None)
def local_matrix(labels, outputs, incoming, outgoing):
    """Rows indexed by input intertwiners; columns by output intertwiners."""
    global local_calls
    local_calls += 1
    original = inv(labels)
    target = inv(outputs)
    rows = []
    for vector in original:
        result = defaultdict(float)
        for k, coefficient in vector.items():
            for a, b, phase in ((0, 1, 1), (1, 0, -1)):
                twice_i = outputs[incoming] - labels[incoming] + 2*k[incoming] - 1 + 2*a
                twice_o = outputs[outgoing] - labels[outgoing] + 2*k[outgoing] - 1 + 2*b
                assert twice_i % 2 == twice_o % 2 == 0
                ri, ro = twice_i // 2, twice_o // 2
                amplitude = (coefficient * phase *
                             cg(labels[incoming], k[incoming], 1, a, outputs[incoming], ri) *
                             cg(labels[outgoing], k[outgoing], 1, b, outputs[outgoing], ro))
                if amplitude != 0.0:
                    new = list(k)
                    new[incoming] = ri
                    new[outgoing] = ro
                    result[tuple(new)] += amplitude
        norm = fsum(v*v for v in result.values())
        values = tuple(dot(result, w) for w in target)
        projected = fsum(v*v for v in values)
        local_errors.append(abs(norm - projected))
        local_norms.append(norm)
        rows.append(values)
    return tuple(rows)


def face_action(graph, state, face, cap):
    """All signed contributions, including originally absent admissible output labels."""
    labels, tensors = state
    choices = []
    for e in face.edges:
        n = labels[e]
        choices.append(tuple(k for k in (n - 1, n + 1) if 0 <= k <= cap))
    for marked_outputs in product(*choices):
        output_labels = list(labels)
        for e, nprime in zip(face.edges, marked_outputs):
            output_labels[e] = nprime
        output_labels = tuple(output_labels)
        transitions = []
        for v, incoming, outgoing in face.marked_vertices:
            source = graph.vertex_labels(labels, v)
            target = graph.vertex_labels(output_labels, v)
            matrix = local_matrix(source, target, incoming, outgoing)
            values = matrix[tensors[v]]
            transitions.append((v, tuple((k, value) for k, value in enumerate(values)
                                         if value != 0.0)))
        edge_factor = 0.5 * face.sign * prod(sqrt((labels[e]+1)/(output_labels[e]+1))
                                             for e in face.edges)
        for combo in product(*(values for _, values in transitions)):
            output_tensors = list(tensors)
            scalar = edge_factor
            for (v, _), (k, amplitude) in zip(transitions, combo):
                output_tensors[v] = k
                scalar *= amplitude
            if scalar != 0.0:
                yield (output_labels, tuple(output_tensors)), scalar


def magnetic_action(graph, state, faces, cap):
    result = defaultdict(float)
    for face in faces:
        for target, value in face_action(graph, state, face, cap):
            result[target] += value
    return dict(result)


def max_dictionary_difference(a, b):
    return max((abs(a.get(k, 0.0) - b.get(k, 0.0)) for k in a.keys() | b.keys()),
               default=0.0)


def cg_duality_residual():
    """Check (C)(epsilon_n tensor epsilon_1) = epsilon_nprime (C)."""
    worst = 0.0
    for n in range(2):
        for target in (n - 1, n + 1):
            if target < 0:
                continue
            for k, a, l in product(range(n+1), range(2), range(target+1)):
                left = (-1)**(n-k+1-a) * cg(n, n-k, 1, 1-a, target, l)
                right = (-1)**l * cg(n, k, 1, a, target, target-l)
                worst = max(worst, abs(left-right))
    return worst


def energy(state):
    twice_energy = sum(n*(n+2) for n in state[0])
    assert twice_energy % 2 == 0
    return twice_energy // 2


def matrix_zero(n):
    return [[0.0 for _ in range(n)] for _ in range(n)]


def matrix_residual(a, b):
    return max(abs(x-y) for row_a, row_b in zip(a, b) for x, y in zip(row_a, row_b))


def channel_grams(images, cap=None):
    """images are independent full action columns of the phase-aligned band."""
    n = len(images)
    by_state = defaultdict(dict)
    for j, image in enumerate(images):
        for state, amplitude in image.items():
            if cap is not None and max(state[0]) > cap:
                continue
            if amplitude != 0.0:
                by_state[state][j] = amplitude
    terms = defaultdict(lambda: [[[] for _ in range(n)] for _ in range(n)])
    for state, row in by_state.items():
        block = terms[energy(state)]
        for i, vi in row.items():
            for j, vj in row.items():
                block[i][j].append(vi*vj)
    return {k: [[fsum(cell) for cell in row] for row in block]
            for k, block in terms.items()}


def expected_grams(adjacency, projected):
    n = len(adjacency)
    degree = [sum(row) for row in adjacency]
    goals = {k: matrix_zero(n) for k in (0, 9, 12, 13, 16)}
    for i in range(n):
        for j in range(n):
            goals[0][i][j] = 1/4
            if i == j:
                goals[9][i][i] = degree[i] / 16
                goals[12][i][i] = (n-1-degree[i]) / 4
                if not projected:
                    goals[13][i][i] = 3*degree[i] / 16
                    goals[16][i][i] = 1/4
            else:
                goals[9][i][j] = adjacency[i][j]/16
                goals[12][i][j] = (1-adjacency[i][j])/4
                if not projected:
                    goals[13][i][j] = 3*adjacency[i][j]/16
    return goals


def gap_coefficient(grams, vacuum_second, n):
    result = matrix_zero(n)
    for e in sorted(grams):
        if e == 6:
            if max(abs(v) for row in grams[e] for v in row) > TOL:
                raise AssertionError("first-order band component is nonzero")
            continue
        for i in range(n):
            for j in range(n):
                result[i][j] += grams[e][i][j]/(6-e)
    for i in range(n):
        result[i][i] -= vacuum_second
    return result


def expected_gap(adjacency, projected):
    n = len(adjacency)
    degree = [sum(row) for row in adjacency]
    scale = 1/48 if projected else -1/168
    diagonal = 1/12 if projected else 7/120
    return [[(diagonal + scale*degree[i]) if i == j else scale*adjacency[i][j]
             for j in range(n)] for i in range(n)]


def signless_perron_bracket(adjacency):
    """Positive-vector Collatz bounds for the connected signless Laplacian."""
    n = len(adjacency)
    degree = [sum(row) for row in adjacency]
    x = [1.0] * n
    for _ in range(200):
        y = [degree[i]*x[i] + fsum(adjacency[i][j]*x[j] for j in range(n))
             for i in range(n)]
        ratios = [v/w for v, w in zip(y, x)]
        lo, hi = min(ratios), max(ratios)
        x = [v/max(y) for v in y]
        if hi-lo < 1e-13:
            break
    return lo, hi


def state_record(state):
    return {"labels": state[0], "intertwiners": state[1], "K": energy(state)}


def run_graph(nx, output_dir):
    graph = Graph(nx)
    faces = graph.faces
    reverse = tuple(f.reverse(graph) for f in faces)
    masks = graph.cycle_masks()
    states = graph.j1_states(masks)
    index = {state: i for i, state in enumerate(states)}
    assert len(index) == len(states)
    vacuum = graph.vacuum()
    band = tuple(graph.face_state(face) for face in faces)
    band_phase = tuple(graph.face_phase(face) for face in faces)
    vacuum_id = index[vacuum]
    band_ids = tuple(index[s] for s in band)
    n = len(faces)

    matrix = {}
    reversed_matrix_error = 0.0
    for j, state in enumerate(states):
        action = magnetic_action(graph, state, faces, cap=1)
        reverse_action = magnetic_action(graph, state, reverse, cap=1)
        reversed_matrix_error = max(reversed_matrix_error,
                                    max_dictionary_difference(action, reverse_action))
        for target, value in action.items():
            matrix[index[target], j] = value
    hermiticity = max((abs(value-matrix.get((j, i), 0.0))
                       for (i, j), value in matrix.items()), default=0.0)
    vac_predicted = {i: band_phase[k]/2 for k,i in enumerate(band_ids)}
    vac_actual = {i: value for (i,j), value in matrix.items() if j == vacuum_id}
    vacuum_column_error = max_dictionary_difference(vac_actual, vac_predicted)
    vacuum_norm = fsum(v*v for v in vac_actual.values())
    first_band_block_max = max(abs(matrix.get((i,j), 0.0))
                               for i in band_ids for j in band_ids)

    # All intermediate n <= 2 follow from n <= 1 and a single fundamental mark.
    vac_full = magnetic_action(graph, vacuum, faces, cap=2)
    vac_expected = {state: phase/2 for state,phase in zip(band, band_phase)}
    vac_full_error = max_dictionary_difference(vac_full, vac_expected)
    vacuum_second = -fsum(v*v/energy(s) for s,v in vac_full.items()
                          if energy(s) > 0)
    full_images = []
    reverse_full_error = 0.0
    projection_error = 0.0
    for k,state in enumerate(band):
        action = magnetic_action(graph, state, faces, cap=2)
        reverse_action = magnetic_action(graph, state, reverse, cap=2)
        reverse_full_error = max(reverse_full_error,
                                 max_dictionary_difference(action, reverse_action))
        phase = band_phase[k]
        full_images.append({s: v*phase for s,v in action.items()})
        projected = {index[s]: v for s,v in action.items() if max(s[0]) <= 1}
        existing = {i: value for (i,j),value in matrix.items() if j == band_ids[k]}
        projection_error = max(projection_error, max_dictionary_difference(projected,existing))

    grams_full = channel_grams(full_images)
    grams_j1 = channel_grams(full_images, cap=1)
    goal_full = expected_grams(graph.adjacency, projected=False)
    goal_j1 = expected_grams(graph.adjacency, projected=True)
    full_errors = {k: matrix_residual(grams_full.get(k, matrix_zero(n)),
                                      goal_full.get(k, matrix_zero(n)))
                   for k in grams_full.keys() | goal_full.keys()}
    j1_errors = {k: matrix_residual(grams_j1.get(k, matrix_zero(n)),
                                    goal_j1.get(k, matrix_zero(n)))
                 for k in grams_j1.keys() | goal_j1.keys()}
    full_gap = gap_coefficient(grams_full, vacuum_second, n)
    j1_gap = gap_coefficient(grams_j1, vacuum_second, n)
    full_gap_error = matrix_residual(full_gap, expected_gap(graph.adjacency, False))
    j1_gap_error = matrix_residual(j1_gap, expected_gap(graph.adjacency, True))
    perron_lo, perron_hi = signless_perron_bracket(graph.adjacency)
    gap_bracket = [7/120-perron_hi/168, 7/120-perron_lo/168]
    reachable = set(vac_full) | set().union(*(image.keys() for image in full_images))
    nonzero_reachable = {state for state in reachable
                         if abs(vac_full.get(state,0.0)) > 1e-14 or
                         any(abs(image.get(state,0.0)) > 1e-14 for image in full_images)}
    outside = {state for state in nonzero_reachable if max(state[0]) > 1}
    outside_energies = sorted(set(energy(s) for s in outside))
    first_band_count = sum(energy(state) == 6 for state in states)
    vacuum_count = sum(energy(state) == 0 for state in states)

    errors = dict(hermiticity=hermiticity, reverse_j1=reversed_matrix_error,
                  reverse_full=reverse_full_error, vacuum_column=vacuum_column_error,
                  vacuum_full=vac_full_error, vacuum_norm=abs(vacuum_norm-n/4),
                  vacuum_second=abs(vacuum_second+n/24),
                  first_band_block=first_band_block_max,
                  full_to_j1=projection_error, max_full_gram=max(full_errors.values()),
                  max_j1_gram=max(j1_errors.values()), full_gap=full_gap_error,
                  j1_gap=j1_gap_error)
    expected_rank = {1:32, 2:868}[nx]
    expected_masks = {1:32, 2:512}[nx]
    shape_pass = (len(graph.coords) == (8 if nx == 1 else 12) and
                  len(graph.edges) == (12 if nx == 1 else 20) and
                  n == (6 if nx == 1 else 11) and len(masks) == expected_masks and
                  len(states) == expected_rank and vacuum_count == 1 and first_band_count == n)
    outside_pass = outside_energies == [13,16]
    gap_sign_pass = (gap_bracket[0] > 0 and abs(gap_bracket[0]-3/280) < TOL
                     if nx == 1 else gap_bracket[1] < 0 and perron_lo > 11.1 and perron_hi < 11.2)
    all_pass = (shape_pass and outside_pass and gap_sign_pass and
                max(errors.values()) <= TOL)

    dump = dict(nx=nx, vertices=graph.coords, edges=graph.edges,
                faces=[f.cycle for f in faces], states=[state_record(s) for s in states],
                matrix=[[i,j,v] for (i,j),v in sorted(matrix.items())],
                band_indices=band_ids, band_phases=band_phase, vacuum_index=vacuum_id,
                full_images=[[dict(state=state_record(s),amplitude=v)
                              for s,v in sorted(im.items())] for im in [vac_full,*full_images]])
    with (output_dir/f"graph{nx}.json").open("w") as file:
        json.dump(dump,file,separators=(",",":"),sort_keys=True)
        file.write("\n")
    return dict(nx=nx, vertices=len(graph.coords), edges=len(graph.edges), faces=n,
                parity_supports=len(masks), physical_rank=len(states),
                vacuum_rank=vacuum_count, first_band_rank=first_band_count,
                raw_sparse_entries=len(matrix),
                resolved_sparse_entries=sum(abs(v)>1e-14 for v in matrix.values()),
                vacuum_norm_squared=vacuum_norm, vacuum_second=vacuum_second,
                face_phases=band_phase, reachable_count=len(nonzero_reachable),
                reachable_outside_j1=len(outside), outside_energies=outside_energies,
                adjacency=graph.adjacency, full_gram=grams_full, j1_gram=grams_j1,
                full_gram_errors=full_errors, j1_gram_errors=j1_errors,
                full_gap=full_gap,j1_gap=j1_gap,
                signless_perron_bracket=[perron_lo,perron_hi],
                full_gap_min_bracket=gap_bracket,
                rectangular_gap_lower_analytic_bound=1/12,
                errors=errors, shape_pass=shape_pass,outside_pass=outside_pass,
                gap_sign_pass=gap_sign_pass,passed=all_pass)


def main():
    parser = ArgumentParser()
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    duality = cg_duality_residual()
    results = [run_graph(nx,args.output_dir) for nx in (1,2)]
    error = max(local_errors,default=0.0)
    result = dict(schema="N30A-signed-v1", results=results,
                  cg_duality_residual=duality, local_projection_residual=error,
                  unique_local_transitions=local_calls,
                  checked_local_image_count=len(local_errors),
                  maximum_local_image_norm=max(local_norms,default=0.0),
                  tolerance=TOL,local_tolerance=LOCAL_TOL,
                  passed=all(r["passed"] for r in results)
                         and duality <= LOCAL_TOL and error <= LOCAL_TOL)
    print(json.dumps(result,sort_keys=True,indent=2))
    return 0 if result["passed"] else 1


if __name__ == "__main__":
    sys.exit(main())
