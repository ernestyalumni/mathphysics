"""R528 direct and closed damped-reading drivers."""

from fractions import Fraction as Q
import json
import sys

from closed_readings import (
    closed_folded, coefficients_and_ideal as closed_coefficients,
)
from direct_readings import (
    direct_folded, coefficients_and_ideal as direct_coefficients,
)
from fixtures import (
    ANCHOR, DAMPING, DEGREES, FOLDED, HIGH_ATOM, MODES, R, S,
    SHELL_MEASURES, SHELL_PERIOD, SHELL_SHIFT, SHELL_TIME, SHELL_WINDOWS,
    anchor_lower, anchor_weight, damping_from_node, encode, nodes,
    unit_error_components, x_of,
)


def folded_rows(kernel):
    for period, shift, window, step in MODES:
        for damping in DAMPING:
            tail, back = unit_error_components(period, shift, window, step, damping)
            for name, measure in FOLDED:
                mass = sum(weight for _, weight in measure)
                reading, infinite, missing, backward = kernel(
                    measure, period, shift, window, step, damping
                )
                yield {
                    "key": [period, shift, window, str(step), str(damping), name],
                    "fields": {
                        field: encode(value) for field, value in {
                            "finite": reading,
                            "infinite": infinite,
                            "tail": missing,
                            "backward": backward,
                            "tail_lower": mass*tail[0],
                            "tail_upper": mass*tail[1],
                            "backward_lower": mass*back[0],
                            "backward_upper": mass*back[1],
                        }.items()
                    },
                }


def shell_rows(kernel, coefficients_reader):
    for n in DEGREES:
        times = nodes(n)
        for name, atoms in SHELL_MEASURES:
            coefficients, ideal, scale = coefficients_reader(n, times, atoms)
            measure = tuple((x_of(z), mass) for z, mass in atoms)
            raw_shell = sum(mass for z, mass in atoms if R <= z <= S)
            mass = sum(weight for _, weight in measure)
            high_ceiling = HIGH_ATOM[1]*anchor_weight(x_of(HIGH_ATOM[0]))*scale/anchor_lower()
            for window in SHELL_WINDOWS:
                unbounded = Q(0)
                uncorrected = Q(0)
                error_budget = Q(0)
                exact_error = Q(0)
                for c, t in zip(coefficients, times):
                    damping = damping_from_node(t)
                    reading, infinite, missing, backward = kernel(
                        measure, SHELL_PERIOD, SHELL_SHIFT, window, SHELL_TIME, damping
                    )
                    transformed = sum(m*anchor_weight(x_of(z))/(1+t*z) for z, m in atoms)
                    if transformed != infinite:
                        raise ArithmeticError("finite-lattice anchor mapping fails")
                    tail, back = unit_error_components(
                        SHELL_PERIOD, SHELL_SHIFT, window, SHELL_TIME, damping
                    )
                    if not (0 <= missing <= mass*tail[0] and 0 <= backward <= mass*back[0]):
                        raise ArithmeticError("component of shell readout exceeds R525 bound")
                    unbounded += c*infinite
                    uncorrected += c*reading
                    exact_error += c*(missing+backward)
                    error_budget += max(Q(0), c)*mass*(tail[1]+back[1])
                lower = anchor_lower()
                by_transform = unbounded/lower
                signed = uncorrected/lower
                error_actual = exact_error/lower
                correction = error_budget/lower
                if by_transform != ideal or ideal-signed != error_actual:
                    raise ArithmeticError("signed transform or signed error does not match direct integral")
                yield {
                    "key": [n, name, window],
                    "fields": {
                        field: encode(value) for field, value in {
                            "anchor_lower": lower,
                            "raw_shell": raw_shell,
                            "ideal": ideal,
                            "signed_window": signed,
                            "signed_error": error_actual,
                            "added_upper": correction,
                            "window_upper": signed+correction,
                            "high_ceiling": high_ceiling,
                            "coefficient_norm": sum(map(abs, coefficients)),
                        }.items()
                    },
                }


if __name__ == "__main__":
    readers = {
        "direct": (direct_folded, direct_coefficients),
        "closed": (closed_folded, closed_coefficients),
    }
    if len(sys.argv) != 3 or sys.argv[1] not in readers or sys.argv[2] not in ("folded", "shell"):
        raise SystemExit("usage: run_controls.py direct|closed folded|shell")
    kernel, reader = readers[sys.argv[1]]
    rows = folded_rows(kernel) if sys.argv[2] == "folded" else shell_rows(kernel, reader)
    for row in rows:
        print(json.dumps(row, sort_keys=True), flush=True)
