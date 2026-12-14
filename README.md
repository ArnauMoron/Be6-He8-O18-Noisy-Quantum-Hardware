# Simulation of ⁶Be, ⁸He and ¹⁸O in noisy digital quantum hardware

Code and data of the article *Simulation of ⁶Be, ⁸He and ¹⁸O in Noisy Digital Quantum Hardware*, by A. Morón, E. Costa, J. Ainaud-Fondevila, K. Gallego-Lizarribar, J. Menéndez and A. Rios (2026).

The nuclear shell-model Hamiltonian is projected onto the paired (seniority-zero) subspace, where each pair of nucleons in time-reversed states is a hard-core boson (HCB) on one qubit. The ground state is prepared with the greedy gradient-free ADAPT-VQE (GGF-ADAPT-VQE), whose operators are Givens rotations, and the energy is measured with the $Z$-basis reconstruction. The repository contains the implementation of the algorithm, the shell-model data of the three nuclei, the results of the four executions on quantum hardware (IonQ Forte and Qmio) and the notebooks that analyse them.

```
├── ggf_adapt/              the algorithm (Python package)
│   ├── nucleus.py          HCB Hamiltonian and operator pool, from the data in nuclei/
│   ├── circuits.py         Qibo circuits and energy measurement (Z-basis reconstruction)
│   ├── ansatze.py          GGF-ADAPT ansatz: matrix and circuit versions
│   └── vqe.py              GGF-ADAPT-VQE loop and entry points
├── nuclei/                 shell-model data of ⁶Be, ⁸He (p shell, Cohen–Kurath) and ¹⁸O (sd shell, USDB)
├── results/                hardware results, one line per measured circuit   ← start here for the data
├── analysis_notebooks/     analysis of each hardware run (executed, with outputs)
├── hardware_calibrations/  calibration of the quantum processors on the days of the runs (see its README)
├── requirements.txt
└── LICENSE                 MIT
```

## Installation

```
pip install -r requirements.txt
```

Python 3.13 and the versions in `requirements.txt` were used. `ggf_adapt` needs only NumPy, SciPy and Qibo; the other packages are used by the notebooks. Qibo uses its NumPy backend unless `qibojit` is installed, which only makes the simulations faster.

## Code: `ggf_adapt/`

| Module | What it does |
|---|---|
| `nucleus.py` | `Nucleus(name, shell)` reads the shell-model data of `nuclei/<name>_data/`, keeps the many-body states made only of complete pairs $(m,-m)$ and builds the HCB Hamiltonian $\hat H_Q$ (`H`, eigenvalues `eig_val`). It also gives its terms as operator objects: one-body $g_{AA}$ (`ops_1_body`), pair–pair $g^{AB}_{AB}$ (`ops_2_body`) and hopping $g_{AB}$ (`ops_hop`), whose generators $\hat T^B_A$ are the operator pool. |
| `circuits.py` | `Circuits_Composer` builds the Qibo circuits (reference state plus one Givens rotation per layer) and measures their energy, exactly (statevector) or with shots, with the $Z$-basis reconstruction: populations from the computational basis and the sign of each hopping term from a rotated basis. `Qibo_find_min` reconstructs the landscape $E(\theta)$ of a candidate operator from the current energy and four probes at $\pm0.4\pi, \pm0.8\pi$ and returns its minimum. |
| `ansatze.py` | The GGF-ADAPT ansatz: `GGF_ADAPT_Ansatz` with matrices (exact energies) and `Quantum_GGF_ADAPTAnsatz` with the circuits of `circuits.py`. Each keeps the operators and angles added so far, evaluates the energy and, in `choose_operator`, scans the candidates and returns the one with the lowest landscape minimum and its angle. |
| `vqe.py` | `GGF_ADAPTVQE` is the GGF-ADAPT-VQE loop: each layer appends the best candidate with its angle fixed at the minimum (the angles of previous layers are not re-optimized, as on hardware), until the relative error is below `threshold`, the predicted gain is below `threshold` or `max_layers` is reached. `Quantum_GGF_ADAPT_minimization` (circuits) and `GGF_ADAPT_minimization` (matrices) run it for a nucleus. |

```python
from ggf_adapt.vqe import Quantum_GGF_ADAPT_minimization

data, nuc = Quantum_GGF_ADAPT_minimization('O18', shell='sd')   # exact; exact=False, nshots=... for shots
data['used_operators'], data['parameters'], data['Energy']
```

With exact energies this gives the ideal trajectories the hardware runs are compared with:

| Nucleus | Operators (A, B) | Final energy (MeV) | $E_{\mathrm{gs}}$ (MeV) | Energy evaluations |
|---|---|---|---|---|
| ⁶Be | (0,2), (0,1) | −3.0468 | −3.0488 | 19 |
| ⁸He | (0,2), (1,2), (0,2) | −3.3724 | −3.3804 | 28 |
| ¹⁸O | (0,1), (0,3), (0,2), (1,5), (3,4) | −11.9070 | −11.9318 | 210 |

**Shell-model data (`nuclei/`).** One folder per nucleus with the Cohen–Kurath interaction (*p* shell: ⁶Be, ⁸He) and USDB (*sd* shell: ¹⁸O):

| File | Content |
|---|---|
| `sp.dat` | single-particle states: index, $n$, $l$, $j$, $m$, $t_z$ and single-particle energy $\epsilon$ (MeV) |
| `H2b.dat` | two-body matrix elements: value (MeV) and the indices $i\,j\,k\,l$ of the single-particle states |
| `mb_basis_2.dat` | many-body basis: number of states, then each state as its index and its occupied single-particle states |
| `<name>.dat` | shell-model Hamiltonian in that basis, as triplets (row, column, value in MeV) |

## Hardware results: `results/`

Four runs of GGF-ADAPT-VQE on IonQ Forte (trapped ions) and Qmio at CESGA (superconducting). Each run is one file, `results/<run>.jsonl`, analysed by `analysis_notebooks/Analysis_<hardware>_<nucleus>.ipynb`.

| Run (`<run>`) | Nucleus | Valence space | Qubits | Pairs (HCB) | Reference | Hardware | Shots / circuit | Layers | Circuits | Notebook |
|---|---|---|---|---|---|---|---|---|---|---|
| `O18_IonQ` | ¹⁸O (2 neutrons) | *sd* | 6 | 1 | \|100000⟩ | IonQ Forte | 2000 | 5 ‡ | 218 | `Analysis_IonQ_O18.ipynb` |
| `Be6_IonQ` | ⁶Be (2 protons) | *p* | 3 | 1 | \|100⟩ | IonQ Forte | 2500 | 2 | 23 | `Analysis_IonQ_Be6.ipynb` |
| `Be6_Qmio` | ⁶Be (2 protons) | *p* | 3 | 1 | \|100⟩ | Qmio (CESGA) | 2500 (reference state: 1000) | 2 | 23 | `Analysis_Qmio_Be6.ipynb` |
| `He8_Qmio` | ⁸He (4 neutrons) | *p* | 3 | 2 | \|110⟩ | Qmio (CESGA) | 2500 | 3 | 32 | `Analysis_Qmio_He8.ipynb` |

‡ Layers 1–4 were measured on 10–11/10/2026 (161 circuits). Layer 5 was measured on 22/11/2026 (57 circuits), resuming the run from layer 4 without re-measuring it, with the same algorithm and settings, on the same machine (`qpu.forte-enterprise-1`). Between the two sessions the machine was out of service (19/10–14/11), and its median 2-qubit error was 1.06 % on 22/11, against 0.83–0.92 % on 10–11/10 (see the calibration table below).

**HCB orbitals (one per qubit).** Each qubit is a pair of nucleons in time-reversed states $(m, -m)$ of one orbital:
- *sd* shell (¹⁸O): q0, q1, q2 = $0d_{5/2}$ with $m = \pm5/2, \pm3/2, \pm1/2$; q3 = $1s_{1/2}$; q4, q5 = $0d_{3/2}$ with $m = \pm3/2, \pm1/2$.
- *p* shell (⁶Be, ⁸He): q0, q1 = $0p_{3/2}$ with $m = \pm3/2, \pm1/2$; q2 = $0p_{1/2}$.

**Error mitigation.**
- IonQ: none beyond post-selection on the number of pairs. The $Z$ counts are raw.
- Qmio: the stored counts are already corrected for readout error, with a confusion matrix measured in every job from two calibration circuits (all qubits in $|0\rangle$ and in $|1\rangle$). The sign of each hopping term uses the sum of the $X$ and $Y$ bases, and post-selection on the number of pairs is applied.

### Format

Each line of `results/<run>.jsonl` is one circuit that was measured on the hardware, in execution order.

| Field | Meaning |
|---|---|
| `run`, `line` | run name and line number of the circuit in the file written by the run |
| `kind` | `main`: the state of the ADAPT trajectory after layer `layer`. `probe`: a circuit used to choose the operator of layer `layer`, i.e. the trajectory state of layer `layer − 1` plus one trial Givens rotation at a probe angle |
| `layer` | number of Givens rotations in the circuit |
| `operators` | list of Givens rotations $[A, B]$ (qubit indices, $A < B$), in the order they are applied |
| `thetas` | angle of each rotation (rad), with the sign convention below. For probes, the last angle is the probe angle, exactly $\pm0.4\pi$ or $\pm0.8\pi$ |
| `shots` | shots of the $Z$ circuit |
| `n_postselected`, `P_ok` | shots with the correct number of pairs, and their fraction $P(\hat N_{\mathrm{HCB}} = N)$ |
| `counts_Z` | counts in the computational basis (Qmio: readout-corrected) |
| `counts_Z_postselected` | the same, keeping only bit strings with $N$ ones |
| `counts_X`, `counts_Y` | counts in the rotated bases ($Y$ only on Qmio; `null` on IonQ) |
| `estimator_used_by_algorithm` | estimator the algorithm used to take its decisions in that run |
| `E_algorithm` | energy the algorithm saw for that circuit (the value stored by the run) |
| `E_Zrec` | $Z$-basis reconstruction recomputed from the counts (identical to `E_algorithm` whenever that was the estimator used) |
| `E_contributions_sum` | different-contributions sum recomputed from the counts |
| `E_statevector` | exact energy of the same circuit (noiseless statevector) |
| `fidelity_F` | $F = \big(\sum_x \sqrt{p_x q_x}\big)^2$ between the post-selected $Z$ distribution $p$ and the ideal one $q$ |
| `C_occupied_states`, `sigma_shot_infidelity` | number $C$ of occupied bit strings in the ideal circuit and the shot-noise standard deviation of $1 - F$, $\sigma_{\mathrm{shot}} = \sqrt{2(C-1)}/(4N)$ with $N$ = `n_postselected` |

**Conventions.**
- **Bit strings:** qubit 0 is the leftmost character. A $1$ means the HCB orbital is occupied.
- **Givens rotation:** in the subspace $\{|1_A 0_B\rangle, |0_A 1_B\rangle\}$, $G_{AB}(\theta)\,|1_A0_B\rangle = \cos\theta\,|1_A0_B\rangle + \sin\theta\,|0_A1_B\rangle$. This is the parameter of `Circuits_Composer` in `ggf_adapt/circuits.py`, implemented as Qibo's `GIVENS(A, B, -θ)`. On the hardware each rotation was decomposed into two CZ gates, `H H CZ RY(A, θ) RY(B, -θ) CZ H H` (same unitary; `hardware_circuit` in `Analysis_IonQ_O18.ipynb`).
- **Energies:** in MeV. The Hamiltonian is the seniority-zero projection of the shell-model Hamiltonian, whose single-particle energies (`sp.dat`) and two-body matrix elements (`H2b.dat`) are in `nuclei/<nucleus>_data/`:
  $$\hat H_Q = \sum_A g_{AA}\hat N_A + \sum_{A<B} g^{AB}_{AB}\hat N_A\hat N_B + \tfrac12\sum_{A<B} g_{AB}\,(\hat X_A\hat X_B + \hat Y_A\hat Y_B).$$
- **Estimators.** Both start from $E_{\mathrm{diag}} = \sum_A g_{AA}\,P(1_A) + \sum_{A<B} g^{AB}_{AB}\,P(11_{AB})$, computed with the post-selected $Z$ populations:
  - **$Z$-basis reconstruction:** $E = E_{\mathrm{diag}} + \sum_{A<B} g_{AB}\,\mathrm{sign}(s_{AB})\,2\sqrt{P(10_{AB})\,P(01_{AB})}$, with $s_{AB} = \langle \hat X_A\hat X_B\rangle$ on IonQ and $\langle \hat X_A\hat X_B\rangle + \langle \hat Y_A\hat Y_B\rangle$ on Qmio. On Qmio a term is set to 0 when $|s_{AB}| < 0.05$, as in the code of those runs.
  - **Different-contributions sum:** $E = E_{\mathrm{diag}} + \sum_{A<B} g_{AB}\,\bar s_{AB}/P(\hat N_{\mathrm{HCB}} = N)$, with $\bar s_{AB} = \langle \hat X_A\hat X_B\rangle$ on IonQ and $(\langle \hat X_A\hat X_B\rangle + \langle \hat Y_A\hat Y_B\rangle)/2$ on Qmio. The $X$/$Y$ bases cannot be post-selected, so they are divided by the post-selection probability, like the $Z$ populations.

### Corrections with respect to the files written by the runs

The files in `results/` already include these corrections:
- **`O18_IonQ`:** the code of that run (`QP_ADAPT_VQE_BATCH`) stores the probe angles as `[-d, -2d, d, 2d]`, while the executed circuits correspond to $[+d, +2d, -d, -2d]$, with $d = 0.4\pi$. The sign of the last angle of every probe is corrected. The trajectory angles were stored correctly. Lines 161–217 are layer 5, run on 22/11/2026 with `QP_ADAPT_VQE_BATCH_resume`, which stores the kind of circuit (`kind`), the probe operator and the probe angle correctly; no correction is applied to them. They were appended unchanged to the 161 lines of layers 1–4.
- **`Be6_IonQ`, `Be6_Qmio`, `He8_Qmio`:** the code of these runs does not store the operator and angle of the probes. They are reconstructed from the execution order of the algorithm: for each candidate (the whole pool except the last operator added, in the order (0,1), (0,2), (1,2)), 4 probes at $\theta = +0.8\pi, +0.4\pi, -0.8\pi, -0.4\pi$. Two independent checks confirm the reconstruction: the fidelity of every probe with its reconstructed circuit is ≥ 0.89 (≥ 0.995 for ⁶Be), and the Fourier fits of the stored energies reproduce exactly the angles chosen by the algorithm. The original Qmio files carry operators and angles annotated by hand after the run; these annotations are not used (5 of them are wrong for ⁶Be, and the ⁸He ones are rounded).
- **Qmio, field `E_hop` of the original files:** it stores $\sum g_{AB}(\langle XX\rangle + \langle YY\rangle)$ without the factor $\tfrac12$. This field is not used. `E_contributions_sum` is recomputed with the correct factor.
- **`Be6_Qmio`, line 0 (reference state):** the $Z$ measurement of the reference in the run (2500 shots) was anomalous: $P_{\mathrm{ok}} = 0.409$, with 43 % of the shots in $|101\rangle$. Its $Z$ counts and `P_ok` have been replaced by another Qmio measurement of the same reference with 1000 shots (Fig. 5.2 of the [Master's thesis](https://hdl.handle.net/11441/192598)): $P_{\mathrm{ok}} = 0.955$, $Z$ fidelity 0.616 raw and 0.955 after readout correction. That measurement did not include $X$ or $Y$, so the $X$ and $Y$ counts of line 0 are still those of the 2500-shot measurement. The energy the algorithm used is unchanged (1.5679 MeV in both measurements, since $|100\rangle$ is the only state that survives post-selection).
- **`Be6_IonQ`:** the energy stored by the run (`E_algorithm`) is the different-contributions sum. The $Z$-basis reconstruction is recomputed from the counts. Had the algorithm used it, it would have chosen the same operators, with angles within 0.02 rad, and reached a statevector energy of −3.040 MeV instead of −3.048 MeV.

## Hardware calibration: `hardware_calibrations/`

Error rates published by the providers for each QPU on the days of each run: the calibration in effect, and in brackets its mean ± standard deviation over ±7 days around the run, which gives the day-to-day spread of the machine. 1q and 2q errors are randomized-benchmarking infidelities; SPAM is the state-preparation-and-measurement error (IonQ) or the readout error (Qmio).

| QPU | Run | Date | 1q error (%) | 2q error (%) | SPAM / readout error (%) |
|---|---|---|---|---|---|
| **IonQ Forte 1** (`qpu.forte-1`) | `Be6_IonQ` | 17/01/2026 | 0.020 (0.020 ± 0.000) | 0.51 (0.54 ± 0.17) | 0.37 (0.37 ± 0.01) |
| **IonQ Forte Enterprise 1** (`qpu.forte-enterprise-1`) | `O18_IonQ` (L = 1–4) | 10–11/10/2026 | 0.035 (0.026 ± 0.006) | 0.88 (0.81 ± 0.11) | 0.39 (0.41 ± 0.04) |
| | `O18_IonQ` (L = 5) | 22/11/2026 | 0.020 (0.020 ± 0.000) | 1.06 (1.21 ± 0.12) | 0.39 (0.39 ± 0.01) |
| **Qmio** (CESGA) | `Be6_Qmio` | 28/01/2026 | 0.202 (0.191 ± 0.021) | 3.23 (3.27 ± 0.19) | 12.04 (11.50 ± 0.52) |
| | `He8_Qmio` | 17/02/2026 | 0.146 (0.168 ± 0.023) | 3.86 (3.52 ± 0.32) | 11.05 (10.99 ± 0.29) |

- **IonQ** publishes one characterization per day (00:00 UTC, median of the previous 24 h over the whole machine), from its public API (`/v0.4/backends/<backend>/characterizations`). It gives only machine-wide medians, not per-qubit values, and the qubits used by each job are assigned by IonQ's compiler. For the two days of `O18_IonQ` (L = 1–4) the value in effect is the mean of both days.
- **Qmio** publishes one calibration per working day (12:00) with the values of every qubit and coupler, and each job loads the last one before it. The qubits used by the analysed jobs were chosen by the Qiskit transpiler and are not recorded, so the table gives the median over the 32 qubits (1q and readout) and over the coupled pairs (ECR). Median T1 / T2: 51 / 66 µs (Be6) and 57 / 69 µs (He8).
- Between the two `O18_IonQ` sessions the machine was out of service (no characterizations from 19/10 to 14/11/2026), and its 2-qubit error came back higher: 1.21 ± 0.12 % over ±7 days around layer 5, against 0.81 ± 0.11 % around layers 1–4.
- These values describe the noise conditions; they are not used to correct any measurement. The table, with the ±14-day values and the number of calibrations in each window, is in `hardware_calibrations/calibration_during_runs.csv`, together with the calibration files of the days of the runs and the median parameters of each processor (`hardware_calibrations/device_parameters.csv`); see `hardware_calibrations/README.md`.

## Reproducing the analysis

1. Install the packages in `requirements.txt`.
2. Open any notebook in `analysis_notebooks/` and run all cells. The notebooks find the root of the repository automatically, import `ggf_adapt`, read `results/<run>.jsonl` and recompute everything else: the exact simulation of every circuit, the ideal trajectories, the energy landscapes, the fidelities and the final states. The figures are shown in the notebooks and not saved.

The statevector simulations use Qibo, and the circuit depths of ¹⁸O use the Qiskit transpiler.

## How to cite

```bibtex
@article{Moron2026,
  author = {Mor{\'o}n, Arnau and Costa, Emanuele and Ainaud-Fondevila, Joan and Gallego-Lizarribar, Kerman and Men{\'e}ndez, Javier and Rios, Arnau},
  title  = {Simulation of $^6${Be}, $^8${He} and $^{18}${O} in Noisy Digital Quantum Hardware},
  year   = {2026}
}
```

The details of the method are in the Master's thesis:

```bibtex
@mastersthesis{MoronRodriguezTFM2026,
  author = {Mor{\'o}n Rodr{\'i}guez, Arnau},
  title  = {Simulation of Atomic Nuclei in Noisy Digital Quantum Hardware},
  school = {Universidad de Sevilla},
  type   = {Master's thesis, M{\'a}ster Interuniversitario en F{\'i}sica Nuclear},
  year   = {2026},
  url    = {https://hdl.handle.net/11441/192598}
}
```

## License

MIT (see `LICENSE`). The calibration files in `hardware_calibrations/` were published by IonQ and CESGA (see `hardware_calibrations/README.md`).
