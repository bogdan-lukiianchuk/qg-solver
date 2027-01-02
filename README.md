# Quantum Gravity Solver

A numerical engine in Rust for quantum gravity by the functional renormalization group. It finds
solutions of the fixed-point equations of gravity coupled to the matter of the Standard Model, and
computes how gravitons change the running of the matter couplings.

**This is research code, and its main question is open.** The quantity of interest is y′/y, the
graviton contribution to the running of the Yukawa couplings at the fixed point s = 0. If it is
negative, nonzero fermion masses are possible; if it is positive, the Yukawa couplings stay zero there.
The sign is not established yet: corrections that are still missing are as large as the answer itself.
They are listed in [docs/next_steps.md](docs/next_steps.md).

## What it computes

The gravitational action contains the curvature term and two functions of momentum, C(p²) and D(p²):

    −w·R + Ric·D·Ric − ⅓·R·D·R − ½·R·C·R

The matter is 4 scalars, 12 vectors and 24 Dirac fermions. The engine computes

- solutions for w, C(p²) and D(p²) at the fixed point, with the anomalous dimensions of matter;
- the same system with a separate fluctuation graviton, and its vertices with three and four legs;
- the graviton contribution to the running of the Yukawa, gauge and scalar couplings;
- two-graviton exchange, corrected vertices, four-field couplings and couplings of matter to curvature;
- the flow from the fixed point to low energies.

Formulas, their derivations and the accuracy of every number are in [docs/formulas.md](docs/formulas.md).

## Requirements

- Rust (tested with 1.100) and git. There are no external crates.
- x86-64 with AVX2 and FMA is the main platform. ARM is supported by the same code without the special
  instructions: on Linux aarch64 (a container on an Apple M5 Max, Rust 1.99) all tests pass and the table of
  section 14 of the formulas is reproduced. On macOS itself only the build has been checked.
- For x86-64 without AVX2 and FMA, set `RUSTFLAGS="--cfg plain_simd"`. This is slow.

## Quick start

Run every program from the folder of its crate: the processor settings are read from there.

Graviton contribution to the matter couplings on the shipped solutions with regulator strength a = 2
(a moment after the build):

```bash
cd rs/higgs
cargo run --release -- data/line2.st 2
```

y′/y on the solutions with a separate fluctuation graviton, with each correction separately and with all
together (about half a minute after the build):

```bash
cd rs/joint
cargo run --release --bin joint -- ../inner/data/own80.txt --threads 4
```

The output is explained in [section 14 of the formulas](docs/formulas.md#14-values-of-yy-on-the-shipped-solutions).
The options of a program are described at the top of its `main.rs` or example file.

## Layout

| Crate in `rs/` | Purpose |
|---|---|
| `kern` | kernels of the loops on waves and spheres, constants of matter |
| `loops` | contribution of gravitons to the equations for C and D, solution of the fixed point, flow in k |
| `descent` | the same equations through tables of traces; flow to ordinary gravity |
| `higgs` | graviton contribution to the running of the scalar, Yukawa and gauge couplings |
| `quartic` | four-field matter couplings that gravitons generate |
| `gamma2` | geometry of the matter loop |
| `fluct` | system with separate background and fluctuation gravitons at s = 0 |
| `inner` | matter and graviton loops with external gravitons at any momenta |
| `psicurv` | couplings of fermions to curvature, background equations |
| `joint` | common system for the matter fields with all corrections to y′/y |
| `ray` | vertices "matter field and two gravitons" at any momenta, computed directly |
| `testtimes` | runs the tests and compares their times |

Shipped solutions are in the `data` folders of the crates.

## Tests

From the repository root, for one crate or, without a name, for all of them:

```bash
cargo run -q --release --manifest-path rs/testtimes/Cargo.toml -- higgs
```

Before a pull request, check that the tests pass and have not become slower than in `main`. Both versions
are built and timed on your computer, so the first run takes several minutes:

```bash
cargo run -q --release --manifest-path rs/testtimes/Cargo.toml -- --base main
```

## Contributing

The rules for code, computations and tests are in [AGENTS.md](AGENTS.md). They are written for AI agents
and apply to people too. Open problems, with a suggested order, are in
[docs/next_steps.md](docs/next_steps.md).

## License

[MIT](LICENSE)
