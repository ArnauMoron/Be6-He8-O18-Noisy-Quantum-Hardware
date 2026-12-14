"""Nuclear shell-model Hamiltonian in the hard-core boson (HCB) pair encoding.

The fermionic shell-model data (single-particle states, many-body basis and
Hamiltonian matrix) is read from ``<data_dir>/<name>_data/`` and projected onto
the seniority-zero subspace, where each pair of time-reversed orbitals
(m, -m) is represented by one hard-core boson (one qubit).
"""

from pathlib import Path

import numpy as np
from numpy import linalg as la
import scipy.sparse as sp

DEFAULT_DATA_DIR = Path(__file__).resolve().parent.parent / "nuclei"


class HCB_OneBodyOperator:
    """One-body diagonal term g_AA * N_A of the HCB Hamiltonian."""

    def __init__(self, A: int, g: float, matrix: np.ndarray) -> None:
        self.A = A
        self.g = g
        self.matrix = matrix


class HCB_TwoBodyDiagonalOperator:
    """Two-body diagonal term g_AB * N_A N_B of the HCB Hamiltonian."""

    def __init__(self, A: int, B: int, g: float, matrix: np.ndarray) -> None:
        self.A = A
        self.B = B
        self.g = g
        self.matrix = matrix


class HCB_HoppingOperator:
    """Pair-hopping term g_AB * (S_A^+ S_B^- + S_A^- S_B^+) of the HCB Hamiltonian.

    Attributes:
        matrix: Hermitian hopping matrix S_A^+ S_B^- + S_A^- S_B^+.
        op_matrix: Antihermitian generator S_A^+ S_B^- - S_A^- S_B^+ (ansatz operator).
        commutator: Dense commutator [H, op_matrix].
    """

    def __init__(
        self, A: int, B: int, g: float, matrix: np.ndarray, op_matrix, commutator
    ) -> None:
        self.A = A
        self.B = B
        self.g = g
        self.matrix = matrix
        self.op_matrix = op_matrix
        self.commutator = commutator


class _FermionicBasis:
    """Fermionic shell-model data the HCB encoding is derived from.

    Attributes:
        name, shell, data_folder: Nucleus name, (lower-case) shell and data folder.
        states: Many-body basis states as tuples of occupied single-particle indices.
        d_H: Dimension of the fermionic many-body space.
        qubits: Range of active single-particle indices.
        active_indices: Single-particle indices whose occupation varies in the basis.
        H: Fermionic Hamiltonian matrix.
    """

    _SHELL_CONFIG = {
        "p": {"p_range": range(0, 6), "n_range": range(6, 12), "size": 6},
        "sd": {"p_range": range(0, 12), "n_range": range(12, 24), "size": 12},
    }

    def __init__(self, nuc_name: str, shell: str, data_dir) -> None:
        self.name = nuc_name
        self.shell = shell.lower()
        self.data_folder = Path(data_dir) / f"{self.name}_data"

        self.states = self._load_states()
        self._state_index = {state: idx for idx, state in enumerate(self.states)}

        range_qubits, self.active_indices = self._analyze_space()
        self.qubits = range(range_qubits[0], range_qubits[1] + 1)

        self.H = self._load_hamiltonian()
        self.d_H = self.H.shape[0]

    def _load_states(self) -> list:
        """Reads the many-body basis (mb_basis_2.dat)."""
        mb_path = self.data_folder / "mb_basis_2.dat"
        with open(mb_path, "r") as file:
            self.d_H = int(file.readline().strip())
        mb_data = np.loadtxt(mb_path, dtype=str, delimiter=" ", skiprows=1)
        states = []
        for m in mb_data:
            sp_labels = []
            for i in range(1, len(m)):
                label = int(m[i].replace(",", "").replace("(", "").replace(")", ""))
                sp_labels.append(label)
            states.append(tuple(sp_labels))
        return states

    def _analyze_space(self) -> tuple:
        """Returns the (min, max) active single-particle index range and the active indices."""
        conf = self._SHELL_CONFIG.get(self.shell, self._SHELL_CONFIG["p"])

        all_indices = [idx for state in self.states for idx in state]
        if not all_indices:
            return (0, 0), []

        has_p = any(i in conf["p_range"] for i in all_indices)
        has_n = any(i in conf["n_range"] for i in all_indices)

        p_min, p_max = conf["p_range"].start, conf["p_range"].stop - 1
        n_min, n_max = conf["n_range"].start, conf["n_range"].stop - 1

        if has_p and not has_n:
            qubit_range = (p_min, p_max)
        elif has_n and not has_p:
            qubit_range = (n_min, n_max)
        else:
            qubit_range = (p_min, n_max)

        active_indices = []
        total_states = len(self.states)
        for i in range(qubit_range[0], qubit_range[1] + 1):
            occ_count = sum(1 for state in self.states if i in state)
            if 0 < occ_count < total_states:
                active_indices.append(i)

        return (active_indices[0], active_indices[-1]), active_indices

    def _load_hamiltonian(self) -> np.ndarray:
        """Reads the fermionic Hamiltonian matrix (<name>.dat, sparse triplets)."""
        H = np.zeros((self.d_H, self.d_H))
        H_data = np.loadtxt(self.data_folder / f"{self.name}.dat", delimiter=" ", dtype=float)
        for line in H_data:
            H[int(line[0]), int(line[1])] = line[2]
        return H


class Nucleus:
    """Nucleus in the HCB encoding: Hamiltonian, many-body basis and operator pool.

    Args:
        nuc_name: Name of the nucleus (e.g. 'Be6').
        shell: Valence shell ('p' or 'sd').
        data_dir: Folder containing '<nuc_name>_data/'. Defaults to the repository's
            'nuclei/' folder.

    Attributes:
        nucleus: Underlying fermionic shell-model data (_FermionicBasis).
        hcb_mapping: {A: {'i_plus', 'i_minus', 'j', 'tz'}} pair (qubit) definitions.
        hcb_states: HCB many-body basis, as tuples of occupied pair indices.
        sp_energies: {i: epsilon_i} single-particle energies of the active space.
        v_2b: {(i, j, k, l): V_ijkl} two-body matrix elements, as stored in H2b.dat.
        H, d_H, eig_val, eig_vec: HCB Hamiltonian, its dimension and spectrum.
        ops_1_body, ops_2_body, ops_hop: Hamiltonian terms; ops_hop is the ADAPT pool.
    """

    def __init__(self, nuc_name: str, shell: str = "p", data_dir=None) -> None:
        if data_dir is None:
            data_dir = DEFAULT_DATA_DIR
        self.nucleus = _FermionicBasis(nuc_name, shell, data_dir)
        self.name = nuc_name
        self.shell = shell

        self.hcb_mapping = self._build_hcb_mapping()
        self.hcb_states = self._build_hcb_states()

        self.sp_energies = self._load_sp_energies()
        self.v_2b = self._load_two_body_interaction()

        self.H = self.build_hcb_hamiltonian()
        self.d_H = self.H.shape[0]
        self.eig_val, self.eig_vec = la.eigh(self.H)
        self.ops_1_body, self.ops_2_body, self.ops_hop = self.build_hcb_operators()

    def _build_hcb_mapping(self) -> dict:
        """Pairs time-reversed single-particle states (m, -m) of the active space into HCB modes."""
        sp_data = np.loadtxt(self.nucleus.data_folder / "sp.dat", dtype=str, skiprows=1)

        states_by_nlj = {}
        for row in sp_data:
            i = int(row[0])
            if i not in self.nucleus.qubits:
                continue
            n, l, j, m, tz = int(row[1]), int(row[2]), float(row[3]), float(row[4]), row[5]
            states_by_nlj.setdefault((n, l, j, tz), {})[m] = i

        hcb_mapping = {}
        hcb_index = 0
        for (n, l, j, tz), m_dict in states_by_nlj.items():
            m_values = sorted([m for m in m_dict.keys() if m > 0], reverse=True)
            for m in m_values:
                if m in m_dict and -m in m_dict:
                    hcb_mapping[hcb_index] = {
                        "i_plus": m_dict[m],
                        "i_minus": m_dict[-m],
                        "j": j,
                        "tz": tz,
                    }
                    hcb_index += 1
        return hcb_mapping

    def _build_hcb_states(self) -> list:
        """Keeps the fermionic basis states made only of complete pairs, as HCB states."""
        hcb_states = []
        for state in self.nucleus.states:
            hcb_occupation = []
            state_list = list(state)
            valid_hcb_state = True

            for A, hcb_info in self.hcb_mapping.items():
                i_plus = hcb_info["i_plus"]
                i_minus = hcb_info["i_minus"]
                has_plus = i_plus in state_list
                has_minus = i_minus in state_list

                if has_plus and has_minus:
                    hcb_occupation.append(A)
                    state_list.remove(i_plus)
                    state_list.remove(i_minus)
                elif has_plus or has_minus:
                    valid_hcb_state = False
                    break

            if valid_hcb_state and len(state_list) == 0:
                hcb_states.append(tuple(hcb_occupation))
        return hcb_states

    def _load_sp_energies(self) -> dict:
        """Single-particle energies epsilon_i of the active space."""
        sp_data = np.loadtxt(self.nucleus.data_folder / "sp.dat", dtype=str, skiprows=1)
        energies = {}
        for row in sp_data:
            idx = int(row[0])
            if idx in self.nucleus.qubits:
                energies[idx] = float(row[-1])
        return energies

    def _load_two_body_interaction(self) -> dict:
        """Two-body matrix elements V_ijkl, keyed exactly as stored in H2b.dat."""
        H2b_data = np.loadtxt(self.nucleus.data_folder / "H2b.dat", dtype=str)
        v_2b = {}
        for h in H2b_data:
            v_2b[(int(h[1]), int(h[2]), int(h[3]), int(h[4]))] = float(h[0])
        return v_2b

    def _get_v(self, i: int, j: int, k: int, l: int) -> float:
        """V_ijkl using the antisymmetry V_ijkl = -V_jikl = -V_ijlk and V_ijkl = V_klij."""
        sign = 1.0
        if i > j:
            i, j = j, i
            sign *= -1.0
        if k > l:
            k, l = l, k
            sign *= -1.0
        if (i, j) > (k, l):
            i, j, k, l = k, l, i, j
        return sign * self.v_2b.get((i, j, k, l), 0.0)

    def build_hcb_hamiltonian(self) -> np.ndarray:
        """Projects the fermionic Hamiltonian onto the HCB (seniority-zero) subspace."""
        d_hcb = len(self.hcb_states)
        H_Q = np.zeros((d_hcb, d_hcb))

        ferm_indices = [
            self.nucleus._state_index.get(self._hcb_state_to_fermionic(state))
            for state in self.hcb_states
        ]
        for i, idx_i in enumerate(ferm_indices):
            if idx_i is None:
                continue
            for j, idx_j in enumerate(ferm_indices):
                if idx_j is None:
                    continue
                H_Q[i, j] = self.nucleus.H[idx_i, idx_j]
        return H_Q

    def build_hcb_operators(self) -> tuple:
        """Builds the one-body, two-body diagonal and hopping terms from the matrix elements.

        g_AA = 2 eps_a + V_{a a~ a a~};  g_ABAB = V_baba + V_{a~ b a~ b} + V_{a b~ a b~}
        + V_{a~ b~ a~ b~};  g_hop = V_{a a~ b b~}. Terms with |g| <= 1e-10 or a zero
        matrix are dropped.
        """
        d_hcb = len(self.hcb_states)
        n_hcb = len(self.hcb_mapping)
        ops_1_body, ops_2_body, ops_hop = [], [], []

        for A in range(n_hcb):
            a = self.hcb_mapping[A]["i_plus"]
            a_tilde = self.hcb_mapping[A]["i_minus"]
            g_AA = 2 * self.sp_energies.get(a, 0.0) + self._get_v(a, a_tilde, a, a_tilde)

            matrix = np.zeros((d_hcb, d_hcb))
            for idx, state in enumerate(self.hcb_states):
                if A in state:
                    matrix[idx, idx] = 1.0

            if abs(g_AA) > 1e-10:
                ops_1_body.append(HCB_OneBodyOperator(A, g_AA, matrix))

        for A in range(n_hcb):
            for B in range(A + 1, n_hcb):
                a = self.hcb_mapping[A]["i_plus"]
                a_tilde = self.hcb_mapping[A]["i_minus"]
                b = self.hcb_mapping[B]["i_plus"]
                b_tilde = self.hcb_mapping[B]["i_minus"]

                g_diag = (
                    self._get_v(b, a, b, a)
                    + self._get_v(a_tilde, b, a_tilde, b)
                    + self._get_v(a, b_tilde, a, b_tilde)
                    + self._get_v(a_tilde, b_tilde, a_tilde, b_tilde)
                )
                diag_matrix = np.zeros((d_hcb, d_hcb))
                for idx, state in enumerate(self.hcb_states):
                    if A in state and B in state:
                        diag_matrix[idx, idx] = 1.0

                if abs(g_diag) > 1e-10 and np.any(diag_matrix):
                    ops_2_body.append(HCB_TwoBodyDiagonalOperator(A, B, g_diag, diag_matrix))

                g_hop = self._get_v(a, a_tilde, b, b_tilde)
                hop_matrix = self._build_hopping_matrix(A, B, sign=1.0)

                if abs(g_hop) > 1e-10 and np.any(hop_matrix):
                    hop_op_matrix = self._build_hopping_matrix(A, B, sign=-1.0)
                    hop_op_sparse = sp.csr_matrix(hop_op_matrix)
                    commutator = self.H @ hop_op_sparse - hop_op_sparse @ self.H
                    ops_hop.append(
                        HCB_HoppingOperator(A, B, g_hop, hop_matrix, hop_op_matrix, commutator)
                    )

        return ops_1_body, ops_2_body, ops_hop

    def _build_hopping_matrix(self, A: int, B: int, sign: float = 1.0) -> np.ndarray:
        """Matrix of S_A^+ S_B^- + sign * S_A^- S_B^+ in the HCB basis."""
        d_hcb = len(self.hcb_states)
        matrix = np.zeros((d_hcb, d_hcb))
        for i, state_i in enumerate(self.hcb_states):
            for j, state_j in enumerate(self.hcb_states):
                # S_A^+ S_B^-: moves the pair from B to A
                if A not in state_i and B in state_i:
                    if tuple(sorted(set(state_i) - {B} | {A})) == state_j:
                        matrix[j, i] += 1.0
                # S_A^- S_B^+: moves the pair from A to B
                if A in state_i and B not in state_i:
                    if tuple(sorted(set(state_i) - {A} | {B})) == state_j:
                        matrix[j, i] += sign
        return matrix

    def _hcb_state_to_fermionic(self, hcb_state: tuple) -> tuple:
        """Fermionic occupation (sorted single-particle indices) of an HCB state."""
        fermions = []
        for A in hcb_state:
            fermions.extend([self.hcb_mapping[A]["i_plus"], self.hcb_mapping[A]["i_minus"]])
        return tuple(sorted(fermions))
