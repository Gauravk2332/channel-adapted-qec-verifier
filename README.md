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

## Reproduce
Python 3.12; pinned NumPy and Matplotlib.

```sh
python -m pip install -r requirements.txt
python -B -m unittest -v
python -B run_experiment.py --out rerun
python -B check_code.py --generators XXIIZZ XZIZIX ZIYZYZ IIZXIZ --set E1
```

To regenerate the figure, run `python -B make_figure.py` from a fresh copy; it reads the saved summary. The CLI accepts 2–9 qubits with independent commuting positive Pauli generators, explicit error sets, and optional per-qubit I/H/R basis transformations. The included reproducibility examples use five and six qubits only.

- [results/summary.csv](results/summary.csv): exact counts.
- [results/per_error.csv](results/per_error.csv): every checked operator, class and numerical residual.
- [verifier.py](verifier.py): binary and matrix methods.
- [test_verifier.py](test_verifier.py): unit and CLI tests.
- [ATTRIBUTION.md](ATTRIBUTION.md): contributions and review.

No error-rate estimates, hardware timing, fidelity, new code, or claim of optimality. The evidence is for the specified Pauli model and examples.

Sources: [Jackson, Grassl & Zeng, arXiv:1601.05763v1, Sec IV.A, Eq. 8 and Table I](https://arxiv.org/pdf/1601.05763); [Gottesman, arXiv:quant-ph/9705052, Table 3.2](https://arxiv.org/abs/quant-ph/9705052).
