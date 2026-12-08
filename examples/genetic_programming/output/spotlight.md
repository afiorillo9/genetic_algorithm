
# Spotlight: Symbolic Regression via Linear Genetic Programming (LGP)

As a stress test for heterogeneous chromosomes with high epistasis, the engine was tasked with evolving a linear register-machine program (6 evolvable `DOUBLE` constants + 20 `UINT` instruction quadruples `[opcode, dest, src1, src2]`) to rediscover the damped harmonic function:

$$f_{\text{target}}(x) = 10 \cdot \sin(x) \cdot e^{-0.5x}, \quad x \in [0, 4\pi]$$

## Evolved Result & Algebraic Equivalence
Without modifying the standard crossover or mutation operators, the engine converged to the following symbolic expression:

$$f_{\text{LGP}}(x) = 10.0004 \cdot \frac{\sin(x)}{\sqrt{\cos(e^{-7.8638}) \cdot e^x} + K \cdot \sqrt{\cos(e^{-7.8638}) \cdot e^x}}$$

where $K = \left(e^{-10.2311}\right)^{(\cos(e^{-7.8638}))^{7.8129}} \approx 3.603 \times 10^{-5}$.

By applying algebraic simplification:
1. **Unit synthesis:** $\cos(e^{-7.8638}) \approx \cos(0.00038) \approx 1$.
2. **Fractional exponent identity:** Lacking the constant $-0.5$ in its initial register bank, the evolution discovered the identity $\frac{1}{\sqrt{e^x}} = e^{-0.5x}$ and placed the radical in the denominator.
3. **Self-calibrating amplitude:** The small additive term $K \approx 3.6 \times 10^{-5}$ in the denominator compensates for the numerator constant ($10.0004$), yielding:

$$f_{\text{LGP}}(x) \approx \frac{10.0004}{1.000036} \cdot \sin(x) \cdot e^{-0.5x} \approx 10.00004 \cdot \sin(x) \cdot e^{-0.5x}$$

This confirms that the engine preserves building blocks even in tightly coupled, non-linear representations where mutating a single destination register alters the semantics of downstream instructions.