# Beyond the Pauli model: the real amplitude-damping channel

The main check in this repository asks an exact yes-or-no question: does the six-qubit code detect every operator in the Pauli set E1? It does. This page asks a harder question. What happens when the code faces the physical amplitude-damping channel itself, rather than its Pauli stand-in?

## The physical channel

Amplitude damping models energy loss, for example an excited qubit decaying to its ground state. On one qubit it has two Kraus operators, as in Eq. (4) of Jackson, Grassl and Zeng:

- A0 = diag(1, √(1−γ)), meaning *no decay happened, but the qubit's state was slightly reshaped*;
- A1 = [[0, √γ], [0, 0]], meaning *a decay (a "jump") happened*.

Here γ is the decay probability of an excited qubit. On n qubits, each qubit independently gets A0 or A1, which gives 2^n Kraus operators.

The paper replaces these operators with Pauli errors. A1 is a combination of X and Y. A0 is close to the identity, but it contains a small Z part of size about γ/4. The code is designed to handle exactly the Pauli version. The real A0 and A1 are not Pauli operators, so the exact result does not automatically carry over.

## What is computed

A code corrects a set of operators {K_a} exactly when the Knill–Laflamme (KL) condition holds. For every pair a, b, the compressed matrix C_ab = V† K_a† K_b V must be a multiple of the identity. V holds an orthonormal basis of the code. For each pair, the script removes the identity part, R_ab = C_ab − (Tr C_ab / K) I, and reports:

- **max residual**: the largest ‖R_ab‖_F / √K over all pairs;
- **aggregate residual**: √(Σ_ab ‖R_ab‖_F² / K);
- **omitted-event weight**: the largest probability, over all code states, of the events left out of the truncated family. The truncated family keeps "no jump" and "exactly one jump".

A residual of exactly zero means the KL condition holds exactly. A nonzero residual means it does not hold exactly. **A residual is not a fidelity and not an error probability.** It shows only how far the exact condition is from being met.

## Results (saved in `results/amplitude_damping.csv`)

| γ | 6-qubit code, max residual | 5-qubit code, max residual (one-jump family) | 6-qubit omitted weight |
|---:|---:|---:|---:|
| 0 | ≈ 0 (numerical) | ≈ 0 | ≈ 0 |
| 0.001 | 1.12 × 10⁻⁵ | 1.25 × 10⁻⁷ | 4.0 × 10⁻⁶ |
| 0.01 | 3.47 × 10⁻⁴ | 1.24 × 10⁻⁵ | 3.9 × 10⁻⁴ |
| 0.1 | 9.11 × 10⁻³ | 1.13 × 10⁻³ | 3.5 × 10⁻² |

For the six-qubit code, the full family and the one-jump family give the same maximum. The largest residual comes from the pair "no jump" × "one jump".

## How to read it

1. **The exact guarantee is for the Pauli set only.** At γ = 0 the residual is numerically zero. For any γ > 0 it is not zero. The six-qubit code therefore corrects the X/Y Pauli family exactly, but it corrects the real amplitude-damping channel only approximately.
2. **Look at how fast the residual grows.** For small γ (10⁻⁴ to 10⁻²), a tenfold increase in γ makes the six-qubit residual grow about 31-fold (∝ γ^1.5) and the five-qubit one-jump residual about 100-fold (∝ γ²). At larger γ both grow more slowly (for the six-qubit code, an exponent of about 1.2 between γ = 0.1 and 0.2). These exponents are read off the saved numbers for these two codes only; they are not a general law.

   A likely reason, from a first-order expansion that matches the numbers here, is the small Z part of A0 (about γ/4) multiplied by the jump amplitude (about √γ). That product creates weight-two terms such as ZYIIII and IXIIIZ. These operators are outside the code's designed set E1, and the main check already shows that some of them are undetectable.
3. **Do not rank the codes from this table.** The codes have different sizes: 5 qubits with K = 2, and 6 qubits with K = 4. They were also designed for different error sets. A smaller residual does not by itself mean a better code.
4. **The paper's fidelity statement is not tested here.** The paper aims to improve fidelity from 1 − γ to 1 − γ². Testing that requires a recovery operation and an entanglement-fidelity calculation. Neither is in this repository, so these residuals neither confirm nor contradict the paper's fidelity claim.

## Checks built into the script

- The full Kraus family is trace-preserving to about 10⁻¹⁵.
- Two implementations agree to 10⁻¹⁶ or better: dense tensor products, and a separate computational-basis "bit-action" implementation.
- Residuals do not change under a change of code basis (this is tested).
- An unencoded qubit gives a clearly nonzero residual (a negative control).

The reported numbers were also reproduced to about 10⁻¹⁵ by a separate script written without this package's code.

## Reproduce

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B -m unittest test_amplitude_damping -v
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B amplitude_damping.py --out rerun
```

Then compare `rerun/amplitude_damping.csv` with `results/amplitude_damping.csv`.
