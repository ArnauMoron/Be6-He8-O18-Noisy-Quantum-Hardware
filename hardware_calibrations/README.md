# Calibration of the quantum processors during the runs

Calibration data published by the providers for the days of each run.

| File | Content |
|---|---|
| `IonQ/qpu.forte-1_2026-01-17.json` | IonQ Forte 1, characterization in effect during `Be6_IonQ` (17/01/2026). |
| `IonQ/qpu.forte-enterprise-1_2026-10-10.json`, `..._2026-10-11.json` | IonQ Forte Enterprise 1, during `O18_IonQ` layers 1–4 (10–11/10/2026). |
| `IonQ/qpu.forte-enterprise-1_2026-11-22.json` | IonQ Forte Enterprise 1, during `O18_IonQ` layer 5 (22/11/2026, jobs 14:06–14:19 UTC). |
| `Qmio/2026_01_28__12_00_02.json` | Qmio (CESGA), calibration loaded by the jobs of `Be6_Qmio` (28/01/2026, 15:23–15:32). |
| `Qmio/2026_02_17__12_00_02.json` | Qmio, calibration loaded by the jobs of `He8_Qmio` (17/02/2026, 18:17–18:23). |
| `calibration_during_runs.csv` | For each run and metric: the value in effect and its mean, standard deviation and number of calibrations over ±7 and ±14 days around the run. |
| `device_parameters.csv` | For each processor: median and standard deviation over the days around its runs (±7 days around each run) of the 1q, 2q and SPAM errors, T1, T2 and gate times. |

**IonQ.** One characterization per day, at 00:00 UTC, with the median of the previous 24 h over the whole machine, from IonQ's public API (`https://api.ionq.co/v0.4/backends/<backend>/characterizations`). Fidelities are machine-wide medians (`1q`, `2q`, `spam`); there are no per-qubit values, and the qubits of each job are assigned by IonQ's compiler. `timing` gives T1, T2 and the gate, readout and reset times (in s); IonQ publishes them as fixed nominal values. The connectivity (all-to-all, 36 qubits) has been left out.

**Qmio.** One calibration per working day at 12:00, copied from `qmio.cesga.es:/opt/cesga/qmio/hpc/calibrations`; each job loads the last one before it. For each of the 32 qubits: T1, T2, frequencies, readout fidelity and duration (`Qubits`) and the randomized-benchmarking fidelity and duration of the SX gate (`Q1Gates`; Rz is virtual); for each coupled pair, the fidelity and duration of the ECR gate (`Q2Gates(RB)`). The qubits used by the analysed jobs were chosen by the Qiskit transpiler and are not recorded, so the tables use the median over the 32 qubits and over the coupled pairs.

**Processor parameters** (`device_parameters.csv`): median ± standard deviation over the days around the runs. The IonQ times and T1/T2 and the Qmio gate times are the same every day.

| Device | Qubits | 1Q error | 2Q error | SPAM | T1 | T2 | 1Q time | 2Q time |
|---|---|---|---|---|---|---|---|---|
| IonQ Forte 1 | 36 | 0.02 (< 0.01)% | 0.44 ± 0.17% | 0.37 ± 0.01% | 100 s | 1 s | 130 μs | 970 μs |
| IonQ Forte Enterprise 1 | 36 | 0.020 ± 0.006% | 0.88 ± 0.22% | 0.39 ± 0.03% | 188 s | 0.95 s | 63 μs | 650 μs |
| Qmio | 32 | 0.19 ± 0.02% | 3.25 ± 0.29% | 11.1 ± 0.5% | 53.1 ± 2.3 μs | 69.3 ± 6.2 μs | 32 ns | 464 ns |

Days used: Forte 1, 15 characterizations (10–24/01/2026); Forte Enterprise 1, 26 (3–18/10 and 15–24/11/2026, the last day available); Qmio, 22 calibrations (21/01–24/02/2026). The 2Q error of the Forte Enterprise 1 combines the two sessions of `O18_IonQ`: 0.84 ± 0.11 % around layers 1–4 and 1.20 ± 0.12 % around layer 5 (median ± standard deviation). The full calibration histories used for the averages are not included; they can be downloaded again from the same sources.
