# Changelog

## 1.1.0

### Added

- `SNOPT.with_snopt_lock(f)` runs `f` while the task holds the lock that serializes
  the calls into the SNOPT library, so that a package built on the low-level
  interface can keep workspace creation, the solve and the read of the results
  together.
- `SNOPT.dual_infeasibility(workspace)` returns the largest dual infeasibility of the
  last solve.
- The documented type `SNOPT.SnoptWorkspace` is declared `public`.
- `SnoptResult(problem)` returns the result of a solved `SnoptB` or `SnoptC` problem
  in the type that `snopt` returns.
- `make_usrfun_c(eval_all, J, workspace)` takes one function for the objective, the
  constraints and their derivatives, so that a model which gives them together runs
  one time for each point. `make_objfun(eval_fg, workspace)` and
  `make_confun(eval_cj, J, workspace)` are the same forms for `SnoptB`.
- `make_objfun`, `make_confun` and `make_usrfun_c` accept the workspace in place of
  its field `iw`.
- The method `snmemb(workspace, m, n, neJ, negCon, nnCon, nnObj, nnJac)` is
  documented.

### Fixed

- With `SnoptC`, a return value of `false` from `callback` did not stop the solve.
  It stops the solve at the current evaluation, as it does with `SnoptB`.
- An error in a user function did not stop the solve at once: SNOPT took the point as
  one where the function is not defined, shortened the step and called the user
  functions again, and the error was thrown only after the solve. The solve stops at
  the evaluation that throws.
- The documentation of `snlog` stated that a return value of `false` stops the solve.
  SNOPT ignores the return value of `snlog`; only `snstop` and `callback` can stop
  the solve. The documentation now also states that `snlog` replaces SNOPT's
  major-iteration lines in the print and summary files.

## 1.0.1

### Changed

- Added support for Julia 1.10. On Julia 1.10, the names that are `public` on
  later versions are ordinary unexported names.
- The documented function `has_snopt` is declared `public`.

## 1.0.0

### Breaking

- Minimum Julia version is now 1.11.
- `SnoptResult.status` is now a `SnoptStatus.T` enum value, whose integer value is
  the SNOPT status code; `Int(result.status)` gives the code. The `status_symbol`
  field and the `SNOPT_STATUS` dictionary are removed. Replace
  `result.status_symbol == :Solve_Succeeded` and `result.status == 1` by
  `result.status == SnoptStatus.Optimal`. The enum holds the codes of the SNOPT 7.7
  user guide; the undocumented codes 4 and 999 of the old dictionary are gone, and
  any unlisted code gives `SnoptStatus.Unknown`.
- The high-level `snopt` rejects `start = "Hot"` with an `ArgumentError`.
  SNOPT's hot start reuses factorization state stored inside the previous
  solve's workspace; the high-level entry point builds a fresh workspace per
  call, so a hot start read uninitialized memory and crashed. Use
  `start = "Warm"` with a `basis`, or drive the low-level interface with one
  workspace.
- `SnoptResult` gained a `basis` field, and `SnoptB`/`SnoptC` gained a trailing
  `nS` field. The previous positional constructors for the problem types still
  work and default `nS` to `0`, so existing code that builds them by hand is
  unaffected.
- `snopt` rejects `start = "Warm"` or `"Hot"` without a `basis`, and rejects a
  `basis` on a cold start. Both were previously accepted and silently ignored.

### Added

- `SnoptBasis` and the `basis` keyword of `snopt`, which make `start = "Warm"`
  reuse the previous basis instead of silently starting cold.
- `snlog` now works on `SnoptA` solves, through SNOPT's `snKerA` kernel.
- `snstop`, SNOPT's `snSTOP` termination hook, is available on `snopt`, `snopt!`,
  `snopta!`, `snoptb!`, and `snoptc!`. It delivers a `SnoptStopEvent` per major
  iteration - everything `snlog` reports plus the objective gradient, Jacobian
  values, row multipliers, reduced costs, and reduced gradient - and returning
  `false` from it stops the solve with `SnoptStatus.StopInMonitor`. Use it for custom
  termination criteria.
- Objective, gradient, and constraint callbacks accept any callable object, not
  only `Function` subtypes.

### Fixed

- `snoptb!` and `snoptc!` reject Jacobians whose shape does not match the
  problem, instead of letting SNOPT read past the end of `locJ`.
- Concurrent solves are serialized internally rather than corrupting one
  another's workspace. Workspace sizing, creation, option application, and the
  solve are held as a single transaction.
- Library discovery probes every `f_*` interface symbol the package calls
  (solvers, kernels, options, specs, memory), so a `libsnopt7` built without
  the C interface — or with only part of it — is reported at load time instead
  of at the first solve. The resolved library path is normalized to an
  absolute path.
- `set_option!` accepts any `Integer`/`Real` value width as documented, not
  just `Int`/`Float64`.
- The scratch summary file used for suppressed output is created eagerly in a
  writable location, so an unwritable temporary directory no longer leaves the
  session broken with every later solve returning status 82.

## 0.2.2

### Fixed

- `snopta!` start modes: `snOptA` uses SNOPT's own convention (0 cold, 1 basis
  file, 2 warm, 3 hot), which differs from the `snOptB`/`snOptC` wrappers.
  `"Warm"` previously requested a basis-file start.
- `NaN` is rejected in `x0`, bounds, and constraint bounds; `x0` must be finite.
- The `Float64` form of `set_option!` rejects non-finite values.
- The preflight evaluation clamps `x0` into the variable bounds, matching
  SNOPT's own projection before its first evaluation.
- `free!` no longer calls `snEnd` for a workspace that never reached
  `f_sninitx`, and `initialize` frees the workspace if the defaults reset fails.
- Library discovery warns and falls back when `SNOPTDIR` is set but unloadable,
  and finally searches the system loader's default paths.
- Inform code 33 is reported as `:Superbasics_Limit_Too_Small` rather than as an
  iteration limit.

### Added

- `THIRD_PARTY_NOTICE.md` recording SNOPT's commercial license, as the Julia
  General registry requires for wrappers of restrictive libraries.
- Aqua is part of the test suite, and runs before the solver tests so that
  library-free CI still checks packaging hygiene.
