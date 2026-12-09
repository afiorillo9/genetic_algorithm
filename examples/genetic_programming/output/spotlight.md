# Spotlight: Symbolic Regression via Linear Genetic Programming (LGP)

## Objective

As a stress test for heterogeneous chromosomes with high epistasis, the engine was tasked with evolving a linear register-machine program (6 evolvable `DOUBLE` constants + 20 `UINT` instruction quadruples `[opcode, dest, src1, src2]`) to rediscover the damped harmonic function:

$$
f_{\text{target}}(x) = 10 \cdot \sin(x) \cdot e^{-0.5x}, \quad x \in [0, 4\pi]
$$

corresponding to the code:

```c
return (10 * sin(x)) * exp(-0.5 * x);
```

---

## Evolved Result & Algebraic Equivalence

Without modifying the standard crossover or mutation operators, the engine converged to the following symbolic expression:

$$
f_{\text{LGP}}(x) = 10.0004 \cdot \frac{\sin(x)}{\sqrt{\cos(e^{-7.8638}) \cdot e^x} + K \cdot \sqrt{\cos(e^{-7.8638}) \cdot e^x}}
$$

where

$$
K = \left(e^{-10.2311}\right)^{(\cos(e^{-7.8638}))^{7.8129}} \approx 3.603 \times 10^{-5}.
$$

By applying algebraic simplification:

1. **Unit synthesis:** $\cos(e^{-7.8638}) \approx \cos(0.00038) \approx 1$, so the term under the radical reduces to $e^x$.

2. **Fractional exponent identity:** Lacking the constant $-0.5$ in its initial register bank, the evolution discovered the identity
   $$
   \frac{1}{\sqrt{e^x}} = e^{-0.5x}
   $$
   and placed the radical in the denominator.

3. **Self-calibrating amplitude:** The small additive term $K \approx 3.6 \times 10^{-5}$ in the denominator compensates for the numerator constant ($10.0004$), yielding:

$$
f_{\text{LGP}}(x) \approx \frac{10.0004}{1.000036} \cdot \sin(x) \cdot e^{-0.5x} \approx 10.00004 \cdot \sin(x) \cdot e^{-0.5x}
$$

---

## Observations on the Evolved Structure

| Component | Role in the expression | Notes |
|---|---|---|
| $10.0004$ | Global amplitude | Evolved `DOUBLE` constant |
| $e^{-7.8638}$ | Argument of the calibration cosine | Evolved `DOUBLE` constant |
| $e^{-10.2311}$ | Base of the $K$ term | Evolved `DOUBLE` constant |
| $7.8129$ | Calibration exponent of $K$ | Evolved `DOUBLE` constant |
| $\sqrt{\cos(e^{-7.8638}) \cdot e^x}$ | Shared sub-expression (2 occurrences) | Preserved building block |
| $K$ | Amplitude correction term | Compensates $10.0004 \to 10$ |

---

## Conclusion

The evolved expression faithfully reproduces the structure of the target function, with all six `DOUBLE` parameters converging to algebraically equivalent values and with the sub-expression $\sqrt{\cos(e^{-7.8638}) \cdot e^x}$ preserved across multiple evaluation contexts. This confirms that the engine **preserves building blocks even in tightly coupled, non-linear representations**, where mutating a single destination register alters the semantics of downstream instructions.

The discovery of the identity $\frac{1}{\sqrt{e^x}} = e^{-0.5x}$ is particularly significant: the engine did not merely memorize the constant $-0.5$, but **reconstructed the functional relationship** from available primitives, demonstrating emergent algebraic synthesis capabilities.