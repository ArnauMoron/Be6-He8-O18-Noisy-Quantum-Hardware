"""GGF-ADAPT ansätze in the HCB encoding: matrix (classical) and circuit (Qibo) versions."""

import numpy as np
from scipy.sparse.linalg import expm_multiply

from .nucleus import Nucleus
from .circuits import Circuits_Composer, _minimize_fourier


class Ansatz:
    """Base class of the HCB ansätze.

    Attributes:
        nucleus: Nucleus object.
        ref_state: Reference state (vector for the matrix ansatz, basis index for the circuit one).
        operator_pool: Candidate operators (nucleus.ops_hop).
        fcalls, count_fcalls: Energy-evaluation counter and whether it is active.
        ansatz: Current state (starts as ref_state).
    """

    def __init__(self, nucleus: Nucleus, ref_state) -> None:
        self.nucleus = nucleus
        self.ref_state = ref_state
        self.operator_pool = nucleus.ops_hop

        self.fcalls = 0
        self.count_fcalls = False
        self.ansatz = self.ref_state


class GGF_ADAPT_Ansatz(Ansatz):
    """Greedy gradient-free ADAPT ansatz evaluated with exact matrix exponentials.

    |psi(theta)> = prod_k exp(-theta_k T_k) |ref>, T_k = op_matrix of the k-th hopping
    operator. Each candidate's optimal angle comes from an exact 5-point Fourier fit.

    Attributes:
        added_operators: Operators added to the ansatz.
        parameters: Current (optimized) parameters, set by set_optimized_state.
        minimum: True once the algorithm has converged.
        energy_calls: Number of energy evaluations.
    """

    def __init__(self, nucleus: Nucleus, ref_state: np.ndarray) -> None:
        super().__init__(nucleus, ref_state)
        self.added_operators = []
        self.minimum = False

        self.energy_calls = 0

    def build_ansatz(self, parameters: list) -> np.ndarray:
        """Returns prod_k exp(-theta_k T_k) |ref>."""
        ansatz = self.ref_state
        for i, op in enumerate(self.added_operators):
            ansatz = expm_multiply(-parameters[i] * op.op_matrix, ansatz, traceA=0.0)
        return ansatz

    def energy(self, parameters: list, save_ansatz=False) -> float:
        """Returns <psi(parameters)|H|psi(parameters)> and tracks the best energy seen.

        `save_ansatz` is accepted for interface compatibility with the circuit ansatz
        and ignored.
        """
        self.energy_calls += 1

        if len(parameters) != 0:
            if self.count_fcalls == True:
                self.fcalls += 1
            state = self.build_ansatz(parameters)
        else:
            state = self.ansatz
        E = state.conj().T.dot(self.nucleus.H.dot(state))
        self.last_energy = E
        return E

    def find_min(self, op):
        """Optimal angle for `op` appended to the current ansatz: (theta_min, E_min)."""
        self.added_operators.append(op)
        parameters = self.parameters

        # The 5 evaluations count as 4 (E(0) is the already known current energy).
        self.energy_calls -= 1
        d = 2 * np.pi / 5.0

        cd = np.cos(d)
        sd = np.sin(d)
        c2d = np.cos(2 * d)
        s2d = np.sin(2 * d)

        E0 = self.energy(parameters + [0])
        E_p1 = self.energy(parameters + [d])
        E_m1 = self.energy(parameters + [-d])
        E_p2 = self.energy(parameters + [2 * d])
        E_m2 = self.energy(parameters + [-2 * d])

        self.added_operators.pop()

        # Direct DFT on 5 equally spaced points (2/N normalization, 1/N for c0)
        norm = 2.0 / 5.0
        sum_all = E0 + E_p1 + E_m1 + E_p2 + E_m2
        diff_1 = E_p1 - E_m1
        sum_1 = E_p1 + E_m1
        diff_2 = E_p2 - E_m2
        sum_2 = E_p2 + E_m2

        c0 = sum_all / 5.0
        c1 = norm * (E0 + sum_1 * cd + sum_2 * c2d)
        s1 = norm * (diff_1 * sd + diff_2 * s2d)
        # cos(4d) = cos(d), sin(4d) = -sin(d)
        c2 = norm * (E0 + sum_1 * c2d + sum_2 * cd)
        s2 = norm * (diff_1 * s2d - diff_2 * sd)

        grid = np.linspace(-np.pi, np.pi, 20)
        return _minimize_fourier(c0, c1, s1, c2, s2, grid)

    def choose_operator(self) -> tuple:
        """Returns (best operator, its minimal energy, its optimal angle) over the pool."""
        min_energies = []
        best_parameters = []

        for op in self.operator_pool:
            par, en = self.find_min(op)
            best_parameters.append(par)
            min_energies.append(en)

        min_energy = min(min_energies)
        best_operator = self.operator_pool[min_energies.index(min_energy)]
        best_parameter = best_parameters[min_energies.index(min_energy)]

        return best_operator, min_energy, best_parameter

    def set_optimized_state(self, parameters: list, energy: float) -> None:
        """Stores the optimized parameters and energy without new evaluations."""
        self.parameters = parameters
        self.last_energy = energy


class Quantum_GGF_ADAPTAnsatz(Ansatz):
    """Greedy gradient-free ADAPT ansatz evaluated with Qibo circuits (Givens rotations).

    Args:
        nucleus: Nucleus object.
        ref_state: Index of the reference HCB basis state.
        exact: Exact statevector probabilities (True) or `nshots` shots (False).
        max_executions: Maximum number of energy evaluations; RuntimeError beyond it.
        statevector_caching, hop_measurement: See Circuits_Composer.

    Attributes:
        composer: Circuits_Composer used for every measurement.
        ansatz: qibo result of the last energy(..., save_ansatz=True) call; used to
            skip candidates whose pair (A, B) is frozen (P_00 or P_11 > 0.99999).
    """

    def __init__(
        self,
        nucleus: Nucleus,
        ref_state: int,
        exact: bool,
        nshots: int = 1000,
        max_executions: int = 1000,
        statevector_caching: bool = True,
        hop_measurement: str = "givens",
    ) -> None:
        super().__init__(nucleus, ref_state)
        self.added_operators = []
        self.minimum = False
        self.exact = exact
        self.nshots = nshots

        self.max_executions = max_executions
        self.energy_calls = 0

        self.composer = Circuits_Composer(
            nucleus=self.nucleus.name,
            shell=self.nucleus.shell,
            nuc=self.nucleus,
            ref_state=self.ref_state,
            parameters=[],
            operators_used=[],
            exact=self.exact,
            nshots=self.nshots,
            statevector_caching=statevector_caching,
            hop_measurement=hop_measurement,
        )

    def energy(self, parameters: list, save_ansatz=False) -> float:
        """Measures the energy of the ansatz with `parameters` and tracks the best one."""
        self.energy_calls += 1

        if self.energy_calls > self.max_executions:
            self.energy_calls = self.max_executions
            raise RuntimeError

        self.composer.parameters = parameters
        self.composer.operators_used = self.added_operators

        energy_meas = self.composer.Qibo_measure_Energy()
        E = energy_meas[0]

        self.last_energy = E
        self.cached_parameters = parameters

        if save_ansatz:
            self.ansatz = energy_meas[-1]

        return E

    def choose_operator(self) -> tuple:
        """Returns (best operator, its minimal energy, its optimal angle) over the pool.

        Skips the last added operator and operators acting on a frozen pair.
        Each evaluated candidate counts as 4 energy measurements.
        """
        min_energies = []
        best_parameters = []

        for op in self.operator_pool:
            skip = bool(self.added_operators) and op == self.added_operators[-1]
            if not skip:
                probs = self.ansatz.probabilities([op.A, op.B])
                skip = probs[0] > 0.99999 or probs[3] > 0.99999

            if not skip:
                self.energy_calls += 4
                par, en = self.composer.Qibo_find_min((op.A, op.B))
                best_parameters.append(par)
                min_energies.append(en)
            else:
                best_parameters.append(0)
                min_energies.append(100)

        min_energy = min(min_energies)
        self.last_energy = min_energy
        self.composer.E0 = min_energy

        best_operator = self.operator_pool[min_energies.index(min_energy)]
        best_parameter = best_parameters[min_energies.index(min_energy)]

        return best_operator, min_energy, best_parameter

    def set_optimized_state(self, parameters: list, energy: float) -> None:
        """Stores the optimized parameters and energy (also as the composer's E0)."""
        self.cached_parameters = parameters
        self.composer.parameters = parameters
        self.composer.operators_used = self.added_operators
        self.last_energy = energy
        self.composer.E0 = energy
