# Attribution and reproducibility

The published six-qubit generators, channel-derived Pauli set and amplitude-damping Kraus operators come from Jackson, Grassl and Zeng (2016), arXiv:1601.05763v1. The five-qubit control is a standard stabilizer-code construction.

Gaurav Kumar selected the scope. ChatGPT implemented and ran the verifier, and Claude independently reviewed the original method, code and results, including a rerun and CLI validation improvements. The public copy contains a smaller, revalidated set of examples from that private reviewed package. ChatGPT also implemented and ran the physical amplitude-damping check (amplitude_damping.py); Claude independently reviewed it, reran it and reproduced its numbers with a separate script, and wrote docs/PHYSICAL_CHANNEL.md. Personal hands-on verification by the project owner has not yet been recorded. This is not formal academic peer review.

The public evidence is an algebraic reproduction, not a novel code, a hardware noise experiment, a fidelity or recovery calculation, or independent implementation by the owner.
