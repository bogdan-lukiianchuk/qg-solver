# What the engine does not compute yet

Notation is that of [formulas.md](formulas.md). Nothing in this list has been judged negligible and dropped: every item is either missing or only estimated.

**The main question is open.** The quantity of interest is y′/y, the graviton contribution to the running of the Yukawa couplings at the fixed point s = 0. If it is negative, nonzero fermion masses are possible; if it is positive, the Yukawa couplings stay zero at this fixed point. Its sign is not determined yet. At D(0) = 1.25, y′/y is +0.014 with simple vertices and the wide scalar regulator, and from −0.024 to +0.006 with the seven sets of shifted h³ and h⁴ vertices. With the narrow regulator the same sets give +0.003 to +0.014. All these numbers use the full rate Ẏ of the graviton line; with the rate of the regulator alone y′/y is −0.06 at D(0) = 1.25 and negative on every shipped solution ([formulas.md](formulas.md#14-values-of-yy-on-the-shipped-solutions), section 14). Sizes below are given in units of y′/y, so they should be compared with about 0.01.

## 1. Vertices with three and four gravitons (the largest uncertainty)

| What is missing | What exists | Size in y′/y |
|---|---|---|
| The part of the h³ and h⁴ corrections that shifts of w, C and D do not describe: h⁴ with a scalar pair, legs \|l\| > 1 | `inner own` fits shifts of w, C, D; rows with the scalar pair keep a remainder of 38–100 % | unknown, possibly large: the whole h⁴ term is worth 0.023 |
| The constant part (order p⁰) of these vertices | subtracted from the equations; 23 % of the h⁴ loops at legs up to 0.4k | unknown |
| The propagator, η_h and the corrected h³, h⁴ solved as one system | `inner solve` uses simple vertices; `inner own` keeps the propagator fixed; `ray --shifts` takes the shifts from a file | unknown |
| The matter triangle in h³ and h⁴ inside that system | `inner ratio` and `inner line` give the size to first order | h³: 0.002–0.004; ±10 % of the matter contribution moves the answer at D(0) = 1.5 from −0.0035 to +0.0070 |
| Matter inside the vertices at loop momenta \|q\| > 2 | the local form S[L], valid up to about 2 | unknown |

**First measurement** (simple vertices, `cd rs/inner && cargo run --release --example share -- data/own80.txt`). Share of the graviton loops in the right-hand side of ⟨hh⟩ by the pair of modes and by the momenta of the two legs, D(0) = 1:

| p/k | external mode | all graviton loops | two spin-2 | mixed | scalar pair | both legs below k | both above | one of each |
|---|---|---|---|---|---|---|---|---|
| 0.3 | spin 2 | +0.050 | −0.000 | −0.040 | +0.091 | +0.015 | +0.034 | +0.002 |
| 0.6 | spin 2 | +0.241 | +0.007 | −0.316 | +0.550 | +0.155 | +0.139 | −0.052 |
| 1 | spin 2 | +1.508 | +0.032 | −1.988 | +3.465 | +1.023 | +0.846 | −0.361 |
| 0.3 | scalar | +0.035 | −0.001 | −0.011 | +0.047 | −0.011 | +0.020 | +0.026 |
| 0.6 | scalar | +0.040 | −0.001 | −0.049 | +0.090 | −0.014 | +0.031 | +0.023 |
| 1 | scalar | +0.111 | −0.001 | −0.144 | +0.255 | −0.038 | +0.086 | +0.063 |

- The scalar pair is the largest part, 1.3–2.3 times the sum, and the mixed pair cancels a part of it. Two spin-2 lines give almost nothing. A fit that leaves 38–100 % in the rows with the scalar pair is therefore an error of the order of the whole graviton contribution to κ.
- At p = 0.3k legs above k give two thirds of the sum for the external spin 2 and more than half for the external scalar. They cannot be dropped.
- In y′/y the scalar mode gives −0.031 below k and +0.026 above it at a sum of +0.010 (formulas.md, section 14).
- So step 1 of the suggested order has to start from the scalar pair, at all leg momenta up to 2–3k.

## 2. Vertices of a field with gravitons

| What is missing | What exists | Size in y′/y |
|---|---|---|
| h(p) on an inner graviton line and h(−p) on an outer one, together with its whole group: both h on the outer graviton, both in one vertex, the vertex with five h | not computed; this arrangement alone grows as p⁶, so the group has to be computed together | unknown |
| The output of the one-h vertex | only the input is computed directly (`ray`) | unknown; the input gave +0.003 to +0.010 |
| Vertices with three h, and those on the field line | transition rule between two exact limits | unknown |
| Second-order corrections inside the two-h vertices | simple vertices inside | unknown |
| Field η and y′/y in the equation along the ray taken from the final answer | taken from the first-order solution | unknown |
| Field η in the rates of the field regulators inside the two-h vertices | not included | 0.7 % of the ψ vertex at p = 2 |
| The one-h vertex of the vector | not included in `joint`; enters y′/y only through η_A in graviton loops | unknown |
| The third constant at tr h², y − ψ − ½ϕ, which should vanish but does not on the solutions | its size only | up to 0.008 at D(0) = 1, 0.003 at 1.25 |

## 3. The system as a whole

| What is missing | What exists | Size in y′/y |
|---|---|---|
| Coefficients of the six cubic curvature terms | the terms are in the solver with coefficients set by hand (`--cubes`); their sources on the current solutions are not computed | +0.003 to +0.009 for a trial R³ |
| Fourth and higher powers of curvature in the fluctuation system | not included | unknown |
| The new field η fed back into κ, C, D and η_h | trial only, without the corrected h³ and h⁴ vertices | 0.0001–0.0002 in the trial; not computed for the shipped solutions |
| Two matter lines inside one graviton loop | not included | unknown |
| Ghost vertices | the ghost kinetic term is computed: its shape changes by at most 2.3 % | about 10⁻⁵ [estimate] |
| Couplings S·F·F and C·F·F of the vector as part of the system | separate estimates | up to 0.0003 |

## 4. Standard Model couplings

- **Gauge couplings at the fixed point** are set to zero. A nonzero hypercharge would change y′/y by −0.0004 to −0.0008. Separately, an estimate of the largest hypercharge coupling that can come out of the point gives 0.21–0.30 at the Planck scale, against 0.47 in the Standard Model. The estimate rests on a small η_A that is the result of a cancellation, so it is not final.
- **ξφ²R and the quartic coupling λ** are set to zero. This is consistent while the gauge and Yukawa couplings vanish; with the hypercharge they must be included. Size ≈ 0.0007 [estimate]; not computed on the shipped solutions of the fluctuation system.
- **A fixed point with nonzero Yukawa couplings** is not searched for on the current solutions.
- **Masses** are not predicted. The Higgs relation λ ≈ 0 at the Planck scale was not examined on the shipped solutions of the fluctuation system.

## 5. Choice of the solution

- **D(0) is a free parameter.** Solutions with consistent rates were found for D(0) from 0.9 to 2.1, and nothing in the system selects one of them.
- **The background equations are not satisfied together.** The program `bgeq` of `rs/psicurv` evaluates them: the one for C² holds near D(0) ≈ 1.2, the one for R² at no D(0) from 0.8 to 2.5. The engine does not solve them together with the fluctuation equations, so the current solutions are not complete fixed points.
- **Solutions with ε > 0** (formulas.md, 2.4) are fixed by a continuation to timelike momentum. The shipped ones were found with the condition at z = −ε instead of the singular point z*, and have to be recomputed with `loops --exact 1`; for `line1.st` this and the edge of the fit window move w by up to 8 %. The points of `rs/quartic/data` with a = 1.3 and 1.5 are of this kind. The points with ε < 0 are not affected.
- **The rate of the graviton line.** The sign of y′/y is opposite with Ṙ and with Ẏ (formulas.md, 13 and 14). Ẏ is supported by an argument and one check, a derivation is missing.
- **Regulator.** Only a few shapes, strengths and widths were tried. y′/y should not depend on them, but it does: see the wide and narrow regulators above.
- **Metric parametrization.** The current system uses g = e^h. For g = 1 + h no solution satisfying the condition on η_h was found, in a computation made before the matter contribution was added.
- **s ≠ 0** is not covered by the current fluctuation system.

## 6. From the fixed point to low energies

- **Descent from the current solutions.** The descent code (`descent`, examples in `loops`) works with the points of `rs/higgs/data` and `rs/quartic/data`, where the background and the fluctuation share one propagator. There is no descent for the solutions of `fluct` and `inner`.
- **The subtraction of the constant 10J** is a choice of scheme and can change the outcome of a descent (formulas.md, sections 5 and 10).
- **Poles of the full propagator** at physical (timelike) momenta are not computed on the current solutions, so ghosts and tachyons are neither found nor excluded. On the Euclidean half-axis (`cd rs/inner && cargo run --release --example zeros -- data/own80.txt`) κ_T without the regulator has no zero on any of the nine solutions, and κ_S has one on each, at p from 1.09k at D(0) = 0.8 to 0.99k at 2.5; the regulator removes it from the loops. Zeros at complex z cannot be taken from the Taylor series of C and D at z = 0: its orders 1, 2 and 3 disagree by a factor of two.

## Suggested order

1. Compute the corrections to h³ and h⁴ with the scalar mode directly from the loops, without fitting w, C and D. The first measurement is done (section 1): the scalar pair is the largest part, and legs above k are not small.
2. Put the corrected vertices into `inner solve` together with κ and η_h, first at D(0) = 1.25, then at the other values.
3. Add the group of vertices with h on inner and outer graviton lines, and the output of the one-h vertex.
4. Take the coefficients of the cubes from order p⁶ of the same loops.
5. Recompute the background equations, and include the hypercharge, ξ and λ.
6. Only then evaluate the sign of y′/y, for several regulators and values of D(0).
