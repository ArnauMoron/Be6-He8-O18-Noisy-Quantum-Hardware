"""GGF-ADAPT-VQE loop and entry points."""

import numpy as np

from .nucleus import Nucleus
from .ansatze import GGF_ADAPT_Ansatz, Quantum_GGF_ADAPTAnsatz


class GGF_ADAPTVQE:
    """Greedy gradient-free ADAPT-VQE, as run on the quantum hardware.

    Each layer reconstructs the landscape E(theta) of every candidate operator from
    the energy of the current state and four probes at +-0.4pi, +-0.8pi, appends the
    candidate with the lowest minimum and fixes its angle at that minimum. The angles
    of the previous layers are not changed, so a layer costs 1 + 4K energy
    evaluations for K candidates.

    Stops when the relative error to the exact ground state is below
    `test_threshold`, when the predicted energy gain of the best candidate is below
    `test_threshold` (MeV), when `max_layers` is reached, or when the circuit ansatz
    exhausts its execution budget.
    """

    def __init__(self, ansatz, test_threshold: float = 1e-2, max_layers: int = 100) -> None:
        self.ansatz = ansatz
        self.nucleus = ansatz.nucleus
        self.test_threshold = test_threshold
        self.max_layers = max_layers
        self.parameters = []
        self.success = False

    @staticmethod
    def _op_label_str(op) -> str:
        return f"{op.A},{op.B}"

    def _rel_error(self, energy) -> float:
        E_gs = self.ansatz.nucleus.eig_val[0]
        return abs((energy - E_gs) / E_gs)

    def run(self) -> dict:
        """Runs GGF-ADAPT-VQE.

        Returns:
            dict with 'parameters' (angle of each layer), 'used_operators' (operator of
            each layer), 'operator_pool', 'Energy' (energy after each layer, starting
            with the reference state) and 'n_measurements' (energy evaluations).
        """
        print(" --------------------------------------------------------------------------")
        print("                            ADAPT for ", self.nucleus.name)
        print(" --------------------------------------------------------------------------\n")

        energy = self.ansatz.energy([], save_ansatz=True)
        self.ansatz.set_optimized_state([], energy)
        energy_layers = [energy]
        print("Initial Energy: ", energy)

        while len(self.parameters) < self.max_layers and self._rel_error(energy) >= self.test_threshold:
            try:
                operator, predicted_energy, theta = self.ansatz.choose_operator()
            except RuntimeError:
                print("Maximum number of executions reached")
                break
            if abs(energy - predicted_energy) < self.test_threshold:
                print(f"\nPredicted energy gain {abs(energy - predicted_energy):.2e} below the threshold: stop")
                break

            self.ansatz.added_operators.append(operator)
            self.parameters.append(theta)
            try:
                energy = self.ansatz.energy(list(self.parameters), save_ansatz=True)
            except RuntimeError:
                print("Maximum number of executions reached")
                self.ansatz.added_operators.pop()
                self.parameters.pop()
                break
            self.ansatz.set_optimized_state(list(self.parameters), energy)
            energy_layers.append(energy)
            self._print_layer(energy, self._rel_error(energy))

        self.success = self._rel_error(energy) < self.test_threshold
        self.ansatz.minimum = True

        print("\nOperators used for each layer:")
        for i, op in enumerate(self.ansatz.added_operators):
            print(f"Layer {i + 1}: Operator {self._op_label_str(op)}, Theta = {self.parameters[i]}")
        print(f"\n Final energy result: {energy_layers[-1]}\t Final relative error is {self._rel_error(energy)}")

        return {
            "parameters": self.parameters,
            "used_operators": [op for op in self.ansatz.added_operators],
            "operator_pool": self.ansatz.operator_pool,
            "Energy": energy_layers,
            "n_measurements": self.ansatz.energy_calls,
        }

    def _print_layer(self, energy, rel_error) -> None:
        op = self.ansatz.added_operators[-1]
        print(f"\n------------ LAYER {len(self.parameters)} ------------")
        print("Operator:", op.A, op.B)
        print("Energy: ", energy)
        print("Rel. Error: ", rel_error)
        print("Theta:", self.parameters)


def GGF_ADAPT_minimization(
    nucleus: str,
    ref_state: int = 0,
    threshold: float = 1e-2,
    max_layers: int = 20,
    shell: str = "p",
    data_dir=None,
):
    """Runs GGF-ADAPT-VQE with matrices (exact energies). Returns (data, Nucleus).

    `data_dir` is passed to Nucleus (default: the repository's nuclei/ folder).
    """
    nuc = Nucleus(nucleus, shell=shell, data_dir=data_dir)
    ref_state = np.eye(nuc.d_H)[ref_state]

    ansatz = GGF_ADAPT_Ansatz(nucleus=nuc, ref_state=ref_state)
    vqe = GGF_ADAPTVQE(ansatz=ansatz, test_threshold=threshold, max_layers=max_layers)
    data = vqe.run()

    print("Number of energy measurements:", ansatz.energy_calls)
    return data, nuc


def Quantum_GGF_ADAPT_minimization(
    nucleus: str,
    ref_state: int = 0,
    threshold: float = 1e-2,
    max_layers: int = 20,
    shell: str = "p",
    exact: bool = True,
    nshots: int = 1000,
    max_executions: int = 1000,
    statevector_caching: bool = True,
    data_dir=None,
    hop_measurement: str = "givens",
):
    """Runs GGF-ADAPT-VQE with Qibo circuits, exact (statevector) or with `nshots`
    shots. Returns (data, Nucleus).

    `data_dir` is passed to Nucleus (default: the repository's nuclei/ folder).
    `statevector_caching`, `hop_measurement`: see Circuits_Composer.
    """
    nuc = Nucleus(nucleus, shell=shell, data_dir=data_dir)

    ansatz = Quantum_GGF_ADAPTAnsatz(
        nucleus=nuc,
        ref_state=ref_state,
        exact=exact,
        nshots=nshots,
        max_executions=max_executions,
        statevector_caching=statevector_caching,
        hop_measurement=hop_measurement,
    )
    vqe = GGF_ADAPTVQE(ansatz=ansatz, test_threshold=threshold, max_layers=max_layers)
    data = vqe.run()

    print("Number of energy measurements:", ansatz.energy_calls)
    return data, nuc
