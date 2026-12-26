# Understanding the verifier

## Why study different error sets?

Imagine a classical memory that usually flips bits rather than producing arbitrary errors. Designing around the actual mistakes lets us use the available redundancy more effectively. Quantum codes face several different kinds of disturbances, including bit flips (X), phase flips (Z) and their combination (Y).

A quantum stabilizer code is specified by commuting Pauli operators, called generators. The protected states have eigenvalue +1 for every generator. For an independent set of r generators on n physical qubits, the protected space encodes k=n−r logical qubits.

## An intuitive example

For three classical bits, the parity checks e1 XOR e2 and e2 XOR e3 return (1,1) for both error patterns 010 and 101. A syndrome shows which checks disagree; it does not always identify the precise error. Quantum error correction similarly needs different candidate errors to be distinguishable, or act identically on the encoded space.

Let P project onto the code space. An error E is detectable if PEP is a scalar multiple of P. If E anticommutes with a stabilizer generator, it maps the code to an orthogonal sector. If it belongs to the stabilizer (ignoring phase), it acts as a scalar. Otherwise, an error that commutes with all generators may act as an undetectable logical operation. To correct an error family, apply this condition to every pairwise product E†F in that family.

## How the software checks it

The binary method translates Pauli strings into two bit vectors (X component and Z component). The symplectic parity gives the commutation relation, and generator products determine stabilizer membership. The matrix method separately constructs the code eigenspace, compresses each Pauli operator to it, and compares the result with a scalar identity. The two methods must agree on every operator.

The six-qubit code has four independent stabilizer generators, so it encodes two logical qubits. The E1 set has 79 distinct operators, including the identity. All are detectable. Under the broader set of 154 Pauli operators of weight at most two, seven are undetected. One example, IIYZII, commutes with every generator but is not in the stabilizer group. This makes the limitation concrete rather than relying on a success percentage.

The five-qubit perfect code verifies the general-error control: all 106 operators of weight at most two are detectable. The code sizes differ, so this is not a speed or equal-resource competition.

## Read the chart

![Exact detection check](../results/primary_detection.png)

Bars are counts of undetectable distinct operators, not error probabilities. The denominator is shown for each set. The six-qubit code can correct the intended family exactly in this model, yet cannot correct all single-qubit Pauli errors. This illustrates why the assumed error set matters.

## Next steps beyond this reproduction

The [physical-channel check](PHYSICAL_CHANNEL.md) applies the real amplitude-damping Kraus operators and shows that the Knill–Laflamme condition is then met only approximately. Measuring fidelity would additionally need a recovery map; code construction and hardware validation are other possible extensions. None of those are demonstrated here.
