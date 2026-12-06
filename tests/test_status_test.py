import pytest
import ROL
from ROL.numpy_vector import NumpyVector


GRADIENT_TOLERANCE = 1e-8


class Quadratic(ROL.Objective):
    def value(self, x, tol):
        return 0.5 * x[0] ** 2

    def gradient(self, g, x, tol):
        g[0] = x[0]


class StopAfterDecrease(ROL.StatusTest):
    def __init__(self, params):
        super().__init__(params)
        self.checked_values = []

    def check(self, state):
        self.checked_values.append(state.value)
        return state.value > 1.0


def solve_quadratic(iteration_limit, print_output, use_custom_test):
    params = ROL.ParameterList({
        "General": {"Secant": {"Type": "Limited-Memory BFGS"}},
        "Step": {
            "Type": "Line Search",
            "Line Search": {
                "Descent Method": {"Type": "Quasi-Newton Method"},
                "Line-Search Method": {"Type": "Backtracking"},
                "User Defined Initial Step Size": True,
                "Initial Step Size": 0.5,
            },
        },
        "Status Test": {
            "Gradient Tolerance": GRADIENT_TOLERANCE,
            "Iteration Limit": iteration_limit,
        },
    }, "Parameters")
    x = NumpyVector(1)
    x[0] = 2.0
    objective = Quadratic()
    problem = ROL.OptimizationProblem(objective, x)
    solver = ROL.OptimizationSolver(problem, params)
    status = StopAfterDecrease(params)
    if use_custom_test:
        solver.solve(print_output, status=status)
    else:
        solver.solve(print_output)
    return x[0], solver.getAlgorithmState().gnorm, status.checked_values


def test_optimization_solver_without_status_test():
    x, gnorm, _ = solve_quadratic(100, False, False)
    assert abs(x) <= GRADIENT_TOLERANCE
    assert gnorm <= GRADIENT_TOLERANCE


@pytest.mark.parametrize("print_output", [True, False])
def test_custom_status_test_stops_optimization(print_output):
    x, gnorm, checked_values = solve_quadratic(100, print_output, True)
    assert checked_values == pytest.approx([2.0, 0.5])
    assert x == pytest.approx(1.0)
    assert gnorm > GRADIENT_TOLERANCE


def test_native_iteration_limit_takes_precedence():
    x, _, checked_values = solve_quadratic(1, False, True)
    assert x == pytest.approx(1.0)
    assert checked_values == pytest.approx([2.0])
