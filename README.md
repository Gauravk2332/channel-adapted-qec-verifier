# Channel-adapted quantum code verifier

**Can a quantum code protect more information by targeting a smaller class of errors?**

A quantum error-correcting code protects logical information from physical errors. Not every device experiences every type of error equally often. A code tailored to a particular kind of disturbance can sometimes encode more information than a code that must handle every possible single-qubit error.

This repository reproduces a published six-qubit example from [Jackson, Grassl and Zeng](https://arxiv.org/abs/1601.05763) and provides a reusable checker for stabilizer codes. It is a CPU-based mathematical reproduction, not a new code or hardware experiment.

## Start here

[Walkthrough](docs/WALKTHROUGH.md) explains the motivation, a worked parity example, the algorithm, and what the results mean.

## What we tested

| Code | Physical qubits | Logical qubits | Error detection set | Tested | Undetected |
|---|---:|---:|---|---:|---:|
| Standard perfect code | 5 | 1 | All Pauli operators of weight ≤2 | 106 | 0 |
| Channel-adapted code | 6 | 2 | E1 (channel-derived) | 79 | 0 |
| Channel-adapted code | 6 | 2 | All Pauli operators of weight ≤2 | 154 | 7 |

Here E1 is the product closure of the identity and all single-qubit X/Y errors. It includes identity, single X/Y/Z and pairs of X/Y errors on distinct qubits. Detection of E1 establishes exact correction of the corresponding single-X/Y error family; it does not establish exact correction of the full physical amplitude-damping channel.

The six-qubit example satisfies its intended model, but seven broader detection operators fail. The five-qubit example is a positive control, not a matched resource comparison. Table I of the source paper reports K=4 vs K=2 dimensions at six physical qubits under channel-adapted versus general single-error correction. This project verifies an example, not that optimum.

The public reproduction contains 4,491 deterministic case/operator comparisons (overlapping sets). The binary symplectic and complex-matrix methods agree on each one.

## Beyond the Pauli model: real amplitude damping

The exact result above is for the Pauli stand-in. A companion check applies the full amplitude-damping Kraus operators (Eq. 4 of the paper) to both codes and measures how far the Knill–Laflamme condition is from exact. For the six-qubit code the maximum residual is numerically zero at γ=0, 3.5×10⁻⁴ at γ=0.01 and 9.1×10⁻³ at γ=0.1; for small γ (10⁻⁴ to 10⁻²) it grows roughly as γ^1.5, and more slowly at larger γ. So the correction is exact for the Pauli set and only approximate for the physical channel. Residuals are not fidelities or error probabilities, and they are not used to rank the two codes. See [Physical channel](docs/PHYSICAL_CHANNEL.md) for a beginner-friendly explanation and [results/amplitude_damping.csv](results/amplitude_damping.csv) for every value (14 cases, 35,840 full-family and 595 one-jump Kraus pairs).

## Reproduce
Python 3.12; pinned NumPy and Matplotlib.

```sh
python -m pip install -r requirements.txt
python -B -m unittest -v
python -B run_experiment.py --out rerun
python -B check_code.py --generators XXIIZZ XZIZIX ZIYZYZ IIZXIZ --set E1
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B amplitude_damping.py --out rerun
```

The unittest command runs both test files (17 tests). Saved console logs: results/tests.txt and results/run_log.txt (Pauli check), results/amplitude_damping_tests.txt and results/amplitude_damping_run_log.txt (physical channel).

To regenerate the figure, run `python -B make_figure.py` from a fresh copy; it reads the saved summary. It overwrites results/primary_detection.png, and the image depends on the installed fonts, so afterwards SHA256SUMS will report that file as changed even though the plotted counts are identical. `python -B verify_witnesses.py` likewise rewrites results/witnesses.json (identical content expected). On another operating system or BLAS library, the last digits of numerical residuals in the CSV files may differ; compare the values and counts rather than the bytes. The CLI accepts 2–9 qubits with independent commuting positive Pauli generators, explicit error sets, and optional per-qubit I/H/R basis transformations. The included reproducibility examples use five and six qubits only.

- [results/summary.csv](results/summary.csv): exact counts.
- [results/per_error.csv](results/per_error.csv): every checked operator, class and numerical residual.
- [verifier.py](verifier.py): binary and matrix methods.
- [test_verifier.py](test_verifier.py): unit and CLI tests.
- [ATTRIBUTION.md](ATTRIBUTION.md): contributions and review.
- [review/](review/): the reviewer's rerun and release-gate logs, plus two independent checks written without this package's code (every per_error.csv row, and the amplitude-damping residuals).

No error-rate estimates, hardware timing, fidelity, recovery map, new code, or claim of optimality. The exact evidence is for the specified Pauli model and examples; the physical-channel check only measures deviation from the exact condition.

Sources: [Jackson, Grassl & Zeng, arXiv:1601.05763v1, Sec. II Eq. 4, Sec IV.A, Eq. 8 and Table I](https://arxiv.org/pdf/1601.05763); [Gottesman, arXiv:quant-ph/9705052, Table 3.2](https://arxiv.org/abs/quant-ph/9705052).
