"""Qibo circuits and energy measurements for the HCB-encoded ADAPT-VQE ansatz."""

import numpy as np
from qibo import gates
from qibo.models.circuit import Circuit
from qibo.result import MeasurementOutcomes
from scipy.optimize import minimize

from .nucleus import Nucleus


def _sampled(circuit, nshots, reference=None):
    """Executes `circuit` (with measurement gates) with `nshots` shots and wraps its
    samples as MeasurementOutcomes. Measurement gates and backend are taken from
    `reference` if given (as in the original code), else from the execution result."""
    result = circuit.execute(nshots=nshots)
    if reference is None:
        reference = result
    return MeasurementOutcomes(
        measurements=reference.measurements,
        backend=reference.backend,
        probabilities=None,
        samples=result.samples(),
        nshots=nshots,
    )


class Circuits_Composer:
    """Builds the HCB ansatz circuits (Givens rotations on pairs of qubits) and measures
    the energy, exactly (statevector) or with a finite number of shots.

    Args:
        nucleus, shell: Nucleus name and shell, used only if `nuc` is None.
        ref_state: Index of the reference HCB basis state.
        parameters, operators_used: Current ansatz angles and HCB_HoppingOperators.
        exact: If True, use exact probabilities; otherwise sample `nshots` shots.
        nuc: Already-built Nucleus to reuse.
        statevector_caching: In the exact "complex" path, simulate the ansatz prefix
            once and reuse its statevector for each per-pair basis-rotation suffix
            (simulator-only speedup). If False, build every full circuit.
        hop_measurement: For the "complex" path, the rotation used to read the sign of
            each XX+YY hopping term: 'givens' (GIVENS(-pi/4) per pair, diagonalizes
            XX+YY into Zp-Zq) or 'hadamard' (H on both qubits, sign of <XX>). The
            magnitude is always 2*sqrt(P_01 P_10) from the unrotated Z basis.

    Attributes:
        complex: False when the reference state has one pair or one hole (a single
            global Hadamard-basis circuit fixes every hopping sign), True otherwise.
        E0: Energy of the current ansatz, set by the ansatz before Qibo_find_min.
    """

    def __init__(
        self,
        nucleus: str = "Be6",
        shell="p",
        ref_state: int = 0,
        parameters: list = [],
        operators_used: list = [],
        exact: bool = True,
        nshots: int = 1000,
        nuc: Nucleus = None,
        statevector_caching: bool = True,
        hop_measurement: str = "givens",
    ):
        if nuc is None:
            nuc = Nucleus(nucleus, shell=shell)
        if hop_measurement not in ("givens", "hadamard"):
            raise ValueError(
                f"hop_measurement must be 'givens' or 'hadamard', got {hop_measurement!r}"
            )

        self.nuc = nuc
        self.ref_state = ref_state
        self.ref_state_indexes = nuc.hcb_states[ref_state]
        self.n_qubits = len(nuc.nucleus.qubits) // 2

        self.exact = exact
        self.nshots = nshots
        self.statevector_caching = statevector_caching
        self.hop_measurement = hop_measurement

        self.operators_used = operators_used
        self.parameters = parameters
        self.operator_pool = nuc.ops_hop

        n_pairs = len(self.ref_state_indexes)
        self.complex = n_pairs != 1 and n_pairs != (self.n_qubits - 1)

        self.ops_1_body = nuc.ops_1_body
        self.ops_2_body = nuc.ops_2_body
        self.ops_hop = nuc.ops_hop

    # ------------------------------------------------------------------
    # Circuit construction
    # ------------------------------------------------------------------

    def Qibo_ref_state_composer(self):
        """X gates on the pairs occupied in the reference state."""
        circuit = Circuit(self.n_qubits)
        for index in self.ref_state_indexes:
            circuit.add(gates.X(index))
        return circuit

    def Qibo_layer_composer(self):
        """Ansatz layers: one GIVENS(A, B, -theta) per operator used."""
        circ = Circuit(self.n_qubits)
        for i in range(len(self.operators_used)):
            op = self.operators_used[i]
            circ.add(gates.GIVENS(op.A, op.B, -self.parameters[i]))
        return circ

    def Qibo_all_circuits(self, circ=None):
        """Simple path: [ansatz circuit, ansatz + H on every qubit]."""
        if circ is None:
            main_circuit = self.Qibo_ref_state_composer() + self.Qibo_layer_composer()
        else:
            main_circuit = circ

        XX_observables_circ = main_circuit.copy()
        for q in range(self.n_qubits):
            XX_observables_circ.add(gates.H(q))

        return [main_circuit, XX_observables_circ]

    def Qibo_all_circuits_complex(self, circ=None):
        """Complex path: [ansatz circuit, [(ansatz + per-pair rotation, op), ...], global X circuit].

        With exact=True and statevector_caching=True returns [ansatz, None, None]
        (per-pair suffixes are then applied to the cached statevector).
        The global X circuit is None for hop_measurement='givens'.
        """
        if circ is None:
            main_circuit = self.Qibo_ref_state_composer() + self.Qibo_layer_composer()
        else:
            main_circuit = circ

        if self.exact and self.statevector_caching:
            return [main_circuit, None, None]

        op_circuits = []
        if self.hop_measurement == "givens":
            for op in self.ops_hop:
                circuit = main_circuit.copy()
                circuit.add(gates.GIVENS(op.A, op.B, -np.pi / 4))
                op_circuits.append((circuit, op))
            return [main_circuit, op_circuits, None]

        for op in self.ops_hop:
            circuit = main_circuit.copy()
            circuit.add(gates.H(op.A))
            circuit.add(gates.H(op.B))
            op_circuits.append((circuit, op))

        circ_x = main_circuit.copy()
        for q in range(self.n_qubits):
            circ_x.add(gates.H(q))

        return [main_circuit, op_circuits, circ_x]

    def Qibo_GGF_offset_circuits(self, op_index):
        """Measurement circuits for the ansatz followed by GIVENS(A, B, -t) with
        t = +d, +2d, -d, -2d (d = 0.4*pi), used by the Fourier fit in Qibo_find_min.

        Returns:
            (circs_plus, circs_plus_plus, circs_min, circs_min_min)
        """
        A, B = op_index
        main_circ = self.Qibo_ref_state_composer() + self.Qibo_layer_composer()
        d = 0.4 * np.pi

        all_circuits = (
            self.Qibo_all_circuits_complex if self.complex else self.Qibo_all_circuits
        )
        result = []
        for theta in (d, 2 * d, -d, -2 * d):
            circ = main_circ.copy()
            circ.add(gates.GIVENS(A, B, -theta))
            result.append(all_circuits(circ))
        return tuple(result)

    # ------------------------------------------------------------------
    # Energy measurement
    # ------------------------------------------------------------------

    def Qibo_measure_Energy(self, circuits=None):
        """Returns (E_total, E_diag, E_hop, result), dispatching on self.complex."""
        if self.complex:
            return self.Qibo_measure_Energy_complex(circuits)
        return self.Qibo_measure_Energy_simple(circuits)

    def _diagonal_energy(self, result):
        E_diag = 0
        for op in self.ops_1_body:
            E_diag += op.g * result.probabilities([op.A])[1]
        for op in self.ops_2_body:
            E_diag += op.g * result.probabilities([op.A, op.B])[3]
        return E_diag

    def Qibo_measure_Energy_simple(self, circuits=None):
        """Energy for a reference state with one pair or one hole.

        Hopping terms: magnitude 2*sqrt(P_01 P_10) from the Z basis, sign of <X_A X_B>
        from the global Hadamard circuit. E_hop (third return value) is the raw
        sum g * <X_A X_B>.

        Returns:
            (E_total, E_diag, E_hop, result)
        """
        Qibo_circs = self.Qibo_all_circuits() if circuits is None else circuits

        E_hop = 0
        E_hop_rec = 0

        main_circ = Qibo_circs[0].copy()
        circ_x = Qibo_circs[1].copy()

        if not self.exact:
            main_circ.add([gates.M(i) for i in range(main_circ.nqubits)])
            circ_x.add([gates.M(i) for i in range(main_circ.nqubits)])

            result = _sampled(main_circ, self.nshots)
            result_X = _sampled(circ_x, self.nshots, reference=result)
        else:
            result = main_circ()
            result_X = circ_x()

        E_diag = self._diagonal_energy(result)

        for op in self.ops_hop:
            probs_z = result.probabilities([op.A, op.B])
            magnitude_clean = 2 * np.sqrt(probs_z[2] * probs_z[1])

            prob_x = result_X.probabilities([op.A, op.B])
            signal = prob_x[0] - prob_x[1] - prob_x[2] + prob_x[3]

            if abs(signal) == 0:
                term_energy = 0.0
            else:
                term_energy = op.g * np.sign(signal) * magnitude_clean

            E_hop_rec += term_energy
            E_hop += op.g * signal

        E_t = E_diag + E_hop_rec
        return E_t, E_diag, E_hop, result

    def Qibo_measure_Energy_complex(self, circuits=None):
        """Energy for a general reference state (several pairs and holes).

        Each hopping term is reconstructed conditioned on the other qubits' Z
        configuration: magnitude 2*sqrt(P_01 P_10) from the Z basis, sign from the
        per-pair rotated circuit (see hop_measurement).

        Returns:
            (E_total, E_diag, E_hop, result)
        """
        Qibo_circs = self.Qibo_all_circuits_complex() if circuits is None else circuits

        if self.exact and Qibo_circs[1] is None:
            return self._Qibo_energy_complex_from_prefix(Qibo_circs[0])

        E_hop = 0
        E_hop_rec = 0

        results_x = []
        main_circ = Qibo_circs[0].copy()
        circs_x = Qibo_circs[1].copy()
        circ_global_x = Qibo_circs[2].copy() if Qibo_circs[2] is not None else None

        if not self.exact:
            main_circ.add([gates.M(i) for i in range(main_circ.nqubits)])
            result = _sampled(main_circ, self.nshots)

            if circ_global_x is not None:
                circ_global_x.add([gates.M(i) for i in range(main_circ.nqubits)])
                result_global_x = _sampled(circ_global_x, self.nshots)

            for circ, op in circs_x:
                circ_x = circ.copy()
                circ_x.add([gates.M(i) for i in range(main_circ.nqubits)])
                results_x.append((_sampled(circ_x, self.nshots, reference=result), op))
        else:
            result = main_circ()
            result_global_x = circ_global_x() if circ_global_x is not None else None
            for circ_x, op in circs_x:
                results_x.append((circ_x(), op))

        E_diag = self._diagonal_energy(result)

        for res, op in results_x:
            indexes_k = [q for q in range(self.n_qubits) if q != op.A and q != op.B]
            indexes = indexes_k + [op.A, op.B]

            traced_probs = result.probabilities([op.A, op.B])
            if traced_probs[1] * traced_probs[2] != 0:
                pz_mat = result.probabilities(indexes).reshape(-1, 4)
                px_mat = res.probabilities(indexes).reshape(-1, 4)
                E_hop_rec += self._pair_energy(op, pz_mat, px_mat)

        if self.hop_measurement == "givens":
            E_hop = E_hop_rec
        else:
            for op in self.ops_hop:
                prob_x = result_global_x.probabilities([op.A, op.B])
                E_hop += op.g * (prob_x[0] - prob_x[1] - prob_x[2] + prob_x[3])

        E_t = E_diag + E_hop_rec
        return E_t, E_diag, E_hop, result

    def _pair_energy(self, op, pz_mat, px_mat):
        """Hopping energy of one pair from (n_conf, 4) Z-basis and rotated-basis probabilities."""
        magnitudes = 2 * np.sqrt(pz_mat[:, 1] * pz_mat[:, 2])
        if self.hop_measurement == "givens":
            signals = px_mat[:, 1] - px_mat[:, 2]
        else:
            signals = px_mat[:, 0] - px_mat[:, 1] - px_mat[:, 2] + px_mat[:, 3]
        return np.sum(op.g * np.sign(signals) * magnitudes)

    def _Qibo_energy_complex_from_prefix(self, main_circuit):
        """Exact complex-path energy: simulates `main_circuit` once and applies each
        pair's basis-rotation suffix to the cached statevector."""
        result = main_circuit()
        main_state = np.array(result.state())

        # Full probability tensor in qubit order; each pair transposes it to
        # [other qubits..., A, B] (equal to qibo's probabilities(indexes) over all qubits).
        probs_natural = (np.abs(main_state) ** 2).reshape((2,) * self.n_qubits)

        if self.hop_measurement != "givens":
            circ_global_x = Circuit(self.n_qubits)
            for q in range(self.n_qubits):
                circ_global_x.add(gates.H(q))
            result_global_x = circ_global_x(initial_state=main_state.copy())

        E_hop = 0
        E_hop_rec = 0

        E_diag = self._diagonal_energy(result)

        for op in self.ops_hop:
            traced_probs = result.probabilities([op.A, op.B])
            if traced_probs[1] * traced_probs[2] != 0:
                indexes_k = [q for q in range(self.n_qubits) if q != op.A and q != op.B]
                indexes = indexes_k + [op.A, op.B]

                suffix = Circuit(self.n_qubits)
                if self.hop_measurement == "givens":
                    suffix.add(gates.GIVENS(op.A, op.B, -np.pi / 4))
                else:
                    suffix.add(gates.H(op.A))
                    suffix.add(gates.H(op.B))

                res = suffix(initial_state=main_state.copy())
                rotated_state = np.array(res.state())
                probs_x_natural = (np.abs(rotated_state) ** 2).reshape((2,) * self.n_qubits)

                pz_mat = np.transpose(probs_natural, axes=indexes).ravel().reshape(-1, 4)
                px_mat = np.transpose(probs_x_natural, axes=indexes).ravel().reshape(-1, 4)
                E_hop_rec += self._pair_energy(op, pz_mat, px_mat)

        if self.hop_measurement == "givens":
            E_hop = E_hop_rec
        else:
            for op in self.ops_hop:
                prob_x = result_global_x.probabilities([op.A, op.B])
                E_hop += op.g * (prob_x[0] - prob_x[1] - prob_x[2] + prob_x[3])

        E_t = E_diag + E_hop_rec
        return E_t, E_diag, E_hop, result

    # ------------------------------------------------------------------
    # GGF: analytic minimization along one operator
    # ------------------------------------------------------------------

    def Qibo_find_min(self, op_index):
        """Finds the optimal angle of operator (A, B) appended to the current ansatz.

        E(t) = c0 + c1 cos t + s1 sin t + c2 cos 2t + s2 sin 2t is fitted exactly from
        E(0) = self.E0 and E(+-d), E(+-2d), d = 2*pi/5, then minimized (grid search +
        L-BFGS-B on [-pi, pi]).

        Returns:
            (theta_min, E_min)
        """
        d = 0.4 * np.pi
        cd = np.cos(d)
        sd = np.sin(d)
        c2d = np.cos(2 * d)
        s2d = np.sin(2 * d)

        circs_plus, circs_plus_plus, circs_min, circs_min_min = (
            self.Qibo_GGF_offset_circuits(op_index)
        )

        E0 = self.E0
        E_p2 = self.Qibo_measure_Energy(circs_plus_plus)[0]
        E_p1 = self.Qibo_measure_Energy(circs_plus)[0]
        E_m2 = self.Qibo_measure_Energy(circs_min_min)[0]
        E_m1 = self.Qibo_measure_Energy(circs_min)[0]

        sum_1 = E_p1 + E_m1
        dif_1 = E_p1 - E_m1
        sum_2 = E_p2 + E_m2
        dif_2 = E_p2 - E_m2

        norm = 0.4  # 2/N
        c0 = (E0 + sum_1 + sum_2) / 5.0
        c1 = norm * (E0 + sum_1 * cd + sum_2 * c2d)
        s1 = norm * (dif_1 * sd + dif_2 * s2d)
        # cos(4d) = cos(d), sin(4d) = -sin(d)
        c2 = norm * (E0 + sum_1 * c2d + sum_2 * cd)
        s2 = norm * (dif_1 * s2d - dif_2 * sd)

        amp_fund = np.sqrt(c1**2 + s1**2)
        amp_2nd = np.sqrt(c2**2 + s2**2)

        # Restrict the grid to [-pi/2, pi/2] when the fundamental frequency is
        # negligible (landscape pi-periodic) or on the first layer.
        epsilon = 0.2
        if amp_fund < epsilon * amp_2nd or len(self.operators_used) == 0:
            grid = np.linspace(-np.pi / 2, np.pi / 2, 20)
        else:
            grid = np.linspace(-np.pi, np.pi, 20)

        return _minimize_fourier(c0, c1, s1, c2, s2, grid)


def _minimize_fourier(c0, c1, s1, c2, s2, grid):
    """Minimizes c0 + c1 cos t + s1 sin t + c2 cos 2t + s2 sin 2t on [-pi, pi],
    starting L-BFGS-B from the best point of `grid`. Returns (t_min, E_min)."""

    def objective_function(theta_array):
        theta = theta_array[0]
        ct = np.cos(theta)
        st = np.sin(theta)
        c2t = np.cos(2 * theta)
        s2t = np.sin(2 * theta)
        E_val = c0 + c1 * ct + s1 * st + c2 * c2t + s2 * s2t
        grad_val = -c1 * st + s1 * ct - 2 * c2 * s2t + 2 * s2 * c2t
        return E_val, np.array([grad_val])

    vals = (
        c0
        + c1 * np.cos(grid)
        + s1 * np.sin(grid)
        + c2 * np.cos(2 * grid)
        + s2 * np.sin(2 * grid)
    )
    initial_guess = [grid[np.argmin(vals)]]

    res = minimize(
        objective_function,
        initial_guess,
        method="L-BFGS-B",
        jac=True,
        bounds=[(-np.pi, np.pi)],
        tol=1e-12,
    )
    return res.x[0], res.fun
