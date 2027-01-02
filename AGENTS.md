# Rules for agents

These rules are mandatory for every agent and subagent that works in this repository. When you
delegate work, tell the subagent to follow this file. Numbers in brackets are the
largest gains measured on this engine; "up to Nx" without a noun means speed.

## Language

- Write everything in the repository in English: code, comments, doc comments, program output,
  documentation and commit messages.

## Autonomy

- Take the next step within the current question without asking for permission.
- Ask the user first only if the step changes the postulates or requirements, closes a research
  direction, or needs a computation longer than 2 hours.
- Check warnings left by earlier work and by subagents. Do not treat them as prohibitions.

## Writing code

- Write numerical code in Rust.
- Write optimized code from the first version. Do not write a slow version with the intention of
  speeding it up later. Apply the section "Optimization" while writing.
- Make every speed-up of the kernel, even one of a few percent. Do not reject it because it makes the
  code more complex. Cover the added complexity with a fast test. The kernel is the code executed for
  every integration point, mode, step or iteration.
- Optimize speed first, then RAM, then disk space.
- Never buy speed with accuracy: do not loosen a tolerance, drop a check or omit a contribution.
- Use exact rules by default. Put every approximation behind an option that is off by default.
- Before using new or changed computational or data-preparation code for results:
  1. optimize it;
  2. pass its tests;
  3. have it reviewed by an agent that did not write it and starts from a fresh context; fix each
     finding or record why it is declined;
  4. commit it.
- In the commit message of a speed-up, name the techniques applied and give the time before and after.

## Running computations

- Before a new computation, bring the latest fixes and optimizations from `main` into your branch. Run
  an old version only to track down a discrepancy, and record its commit in the log.
- Before a long computation, run the tests, then a short trial, and estimate the full time from it. For
  repeated runs, estimate the total time of all runs.
- Run independent parts in parallel. The total number of threads, counting all agents and
  processes, must not exceed the number of physical cores (not logical ones).
- Run cargo from the crate's folder. Otherwise `.cargo/config.toml` with `target-cpu=native` is not read.
- Wait for a result with one command that exits as soon as the result is ready and lasts at most
  4.5 minutes. Do not chain short `sleep` calls.

## Optimization

Measure where the time goes before optimizing existing code: one place usually takes 60–90 % of it.
Check new code, reviewed code and slow code against every item below.

### Repeated work

- Compute everything that does not depend on the unknowns (grids, vertices, angular factors, basis
  functions, spline positions) once per process, outside the iteration (up to 50x).
- Move out of a loop all work that does not depend on its variable: Gauss rules, subtractions, parts of
  a mode shared by all pairs of modes (up to 3x).
- Compute shared parts once per point, step or Jacobian: series, matrix factorizations, rows common to
  several points or channels.
- Compute the halves of a chain shared by several orderings of a diagram once, and add them up before
  the contraction (up to 2.5x).
- Process several states, momenta or tasks in one pass over the tables.
- Give one process the whole list of tasks. Do not start a process per task when start-up costs more
  than the task (up to 2.7x). If the program is restarted often, keep the tables
  in a separate process (up to 2x).
- Build tables on first use, not at start-up (up to 4x).
- Do not recompute a value that must stay the same: a rounding error makes a cache that compares for
  equality miss every time.

### Form of the calculation

- Replace tables, matrices of modes and inner integrals with closed forms, exact polynomials and
  recurrences (up to 12x, up to 770x less RAM).
- Reduce a family of integrals to a common set of moments (up to 4x).
- Use exact values or known asymptotics at the ends (p = 0, large z), not a dense grid.
- If the inner integral of a double sum depends on one combination of variables, accumulate it once
  along that variable (up to 13x).
- Do not build a matrix product or a tensor only to contract it. Apply the matrix to a vector, or do
  the polarization sum by formula (up to 40x).
- If a parameter enters as a low-degree polynomial, compute the coefficients once, not the whole
  calculation at every value.
- Skip everything that is identically zero or equal by symmetry or parity: imaginary parts, components,
  matrix elements, directions, orders, blocks (up to 4x).

### Grids, steps and fits

- Put nodes where the integrand changes: near zero, at a narrow dip, around each propagator's own
  centre. Do not use equal segments there (up to 5x fewer points, and more accurate).
- Do not use one origin for terms that peak in different places: it has given a wrong sign.
- Make the number of angles depend on the radius.
- Choose the density from the tolerance: do not compute to 1e-8 where 1e-5 is needed.
- Check every thinner grid against a dense one on real states, including the hardest ones. A grid
  checked on smooth states only has produced a false root.
- Do not add nodes that make the problem stiff, and do not leave kinks of an interpolated table inside a
  step: the step is then limited by the grid, not by the solution (up to 6x longer steps without them).
- Do not fit with a high-degree or global polynomial that amplifies rounding or quadrature noise:
  iterations stall or diverge.

### Solvers

- Compute Jacobians by reverse accumulation or analytic derivatives, not by finite differences or unit
  vectors (up to 18x). If the function is linear in the argument, or its weights at the nodes are
  known, accumulate the derivative in the same reverse pass.
- Use Broyden updates between full Jacobians (up to 2.5x fewer Jacobians). Do not recompute rows after an
  accepted step.
- With strong feedback, put the quantity into the Newton system or use Anderson acceleration, not plain
  iterations (up to 20x fewer steps).
- Start from a formula, the nearest known solution or an extrapolation of the last two (up to 10x).
- Use high-order steps with an estimate of the method's own error. Make only the stiff direction
  implicit. Remove large cancelling terms analytically before stepping.
- Do not put a small fixed limit on the step of a path: let the prediction error set it
  (up to 3x).
- Stop as soon as the residual no longer falls over a window of steps. Do not stop at its first rise:
  secant steps do not decrease monotonically, and correct solutions have been rejected.

### Processor

- Set `target-cpu=native` in `.cargo/config.toml` and `opt-level = 3` in the release profile of every
  computational crate.
- Write hot loops with AVX2/FMA, four points at a time, with several accumulators in sums. Provide a
  fallback for processors without these instructions and test that it gives the same results
  (`rs/descent/src/simd.rs`).
- Do not allocate memory inside hot loops. Reuse buffers.

### Threads

- Let each thread build and process its own whole part. Use many more parts than threads, but not parts
  so small that the overhead dominates.
- Do not start threads inside threads.
- Keep freed blocks in the thread (`rs/descent/src/pool.rs`): the Windows heap serves blocks over 16 KB
  under one lock, and threads queue for it (up to 2x).
- When memory bandwidth is the limit, do more work per pass over the data instead of adding threads.
- Fix the order of summation, or state the noise that a random order gives.

### Memory and disk

- Use flat contiguous arrays, not many small blocks.
- Do not store zero columns, repeated rows or second copies. Store common rows once with multipliers.
- Do not assemble a copy of a large table in advance if each thread can combine it point by point in its
  own buffer.
- Process large tables in parts and keep only the sums (up to 7x less RAM).
- Compress without loss. Use `f32` only where a test shows that it is enough: it has broken derivatives.
- Write to disk only what is slower to recompute than to read.
- Include in a cache key everything the data depends on, the code version too.

### Verifying a speed-up

- Compare the results with the previous version on real inputs, including the hardest states: bit for
  bit, or to a stated error.
- Make sure the comparison can fail: do not let the new code rebuild a missing reference, and do not let
  `f64::max` drop a NaN.
- Before removing code or skipping a table, find the checks it performs as a side effect and keep them
  (a skipped table took a test for a pole with it).
- After rewriting a test for speed, confirm that it still fails when the parameter it checks is wrong.
- Time both versions side by side and compare CPU time. Do not compare with an old record or time them
  on a loaded machine.
- Put the timing example or test next to the code.

## Tests

- Keep each test within seconds, and all tests of a crate well under a minute.
- If a test takes more than 10 s of wall time or noticeably longer than usual, find the cause and remove
  it. Do not just wait.
- Build a table shared by several tests once (up to 9x less CPU time).
- Do not check on a dense integration grid an identity that holds at every point.
- Do not run the same tests from several crates.
- Do not write tests that only print: every test must assert something.
- After changing code or tests, run this from the repository root:

  ```
  cargo run -q --release --manifest-path rs/testtimes/Cargo.toml -- --base main [--features ...]
  ```

  It builds your working tree and the commit where your branch left `main`, runs the tests of the
  changed crates and of all crates that use them in both versions on this computer, and compares the
  times. It reports failed tests, tests that became 1.5 times slower, new tests and tests that
  disappeared. Do not run `cargo test` as well. Update `main` first. To check one crate, add its name.
- Compare only times measured on the same computer in the same run. Do not accept times sent by someone
  else as proof that a change is not slower: run the command yourself.
- Fix or explain every slowdown before moving on to the next step or merging.
- In the pull request, list every test that became slower, how many times, and why this is unavoidable.
- For a quicker check, record the times of your own computer once with `--write` instead of
  `--base main`, then run the command without either option. The record, `rs/test-times.tsv`, is valid
  only on that computer and is not in git: do not commit it. Before recording a test again, fix or
  explain its slowdown.
- State in every `#[ignore]` used because of a test's length why it is ignored and when to run it. Run
  such a test before merging a change to the code it checks.
