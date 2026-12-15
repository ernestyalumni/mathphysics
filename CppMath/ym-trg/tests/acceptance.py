"""Independent two-spin oracle; no tensor or CUDA implementation imports."""
import itertools
import json
import math
import subprocess
import sys
import unittest

BINARY = sys.argv.pop(1)
STATES = list(itertools.product((-1, 1), repeat=2))


def oracle(kx, kt):
    # Half of each row's two periodic bonds belongs on each side of T.
    t = [[math.exp(kx * (a*b + c*d) + kt * (a*c + b*d))
          for c, d in STATES] for a, b in STATES]
    sectors = []
    for sign in (1, -1):
        a, b = [t[0][j] + sign*t[0][3-j] for j in (0, 1)]
        d = t[1][1] + sign*t[1][2]
        lo, hi = (a+d)/2-math.hypot((a-d)/2, b), (a+d)/2+math.hypot((a-d)/2, b)
        sectors.append([hi, lo])
    # Enumerate 4^3 spin configurations with periodic time, independently of spectra.
    z3 = sum(math.exp(sum(2*kx*a*b for a, b in rows) + kt*sum(
        rows[i][j]*rows[(i+1) % 3][j] for i in range(3) for j in range(2)))
             for rows in itertools.product(STATES, repeat=3))
    return sectors, z3


def run(kx, kt, rank):
    return json.loads(subprocess.check_output([BINARY, str(kx), str(kt), str(rank)], text=True))


class Acceptance(unittest.TestCase):
    def close(self, a, b):
        self.assertTrue(math.isclose(a, b, rel_tol=2e-12, abs_tol=2e-12), (a, b))

    def test_exact_absolute_spectra_and_trace(self):
        for kx, kt in ((0.31, 0.47), (0.8, 0.12), (0, 0.43), (0.2, 0), (0, 0)):
            with self.subTest(kx=kx, kt=kt):
                out = run(kx, kt, 4)
                spectra, z3 = oracle(kx, kt)
                for key in ('full', 'retained'):
                    for observed, expected in zip(out[key], spectra):
                        self.assertEqual(len(observed), 2)
                        for a, b in zip(observed, expected):
                            self.close(a, b)
                self.close(out['z3'], z3)
                self.close(out['retained_z3'], z3)
                self.close(out['discarded_gram_fraction'], 0)
                self.close(out['relative_frobenius_residual'], 0)
                self.close(out['relative_spectral_error'], 0)
                if kt == 0:
                    self.assertIsNone(out['gap'])
                else:
                    self.assertEqual(out['top_parities'], ['even', 'odd'])
                    ordered = sorted(sum(spectra, []), reverse=True)
                    self.close(out['gap'], -math.log(ordered[1]/ordered[0]))
        self.close(run(0, 0.43, 4)['gap'], -math.log(math.tanh(0.43)))

    def test_reduced_ranks_report_loss_and_bound_ordered_error(self):
        spectra, _ = oracle(0.31, 0.47)
        exact = sorted(sum(spectra, []), reverse=True)
        prev_weight = 1
        for rank in range(1, 4):
            with self.subTest(rank=rank):
                out = run(0.31, 0.47, rank)
                retained = sorted(sum(out['retained'], []), reverse=True)
                self.assertEqual(len(retained), rank)
                error = max(abs(a-b) for a, b in zip(exact, retained + [0]*(4-rank))) / exact[0]
                self.close(out['relative_spectral_error'], error)
                self.assertLessEqual(error, out['relative_frobenius_residual'] + 2e-12)
                weight = out['discarded_gram_fraction']
                self.assertGreater(weight, 0)
                self.assertLess(weight, prev_weight)
                prev_weight = weight
                if rank == 1:
                    self.assertIsNone(out['gap'])
                if rank == 2:
                    self.assertGreater(error, 1e-4)
                    self.assertEqual(out['top_parities'], ['even', 'odd'])

    def test_invalid_cli(self):
        for args in ([], ['nan', '0', '2'], ['0', 'inf', '2'], ['0', '0', '2junk'],
                     ['0', '0', '5'], ['-1', '0', '2'], ['0', '3', '2']):
            result = subprocess.run([BINARY, *args], capture_output=True, text=True)
            self.assertNotEqual(result.returncode, 0)
            self.assertEqual(result.stdout, '')
            self.assertIn('usage:', result.stderr)


if __name__ == '__main__':
    unittest.main()
