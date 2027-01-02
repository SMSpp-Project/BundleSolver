# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Added

- `tools/install_torch.sh` (`.ps1`), which installs the archive of libtorch
  for the CPU at the version of `deps.tsv` of the umbrella under
  `$HOME/torch` (`C:\torch`) by default, by which `BundleSolverML` and
  `LagrangianDualSolverML` are built, in place of the code of `INSTALL.sh`
  (`INSTALL.ps1`) of the umbrella, which calls it, with the contract of the
  installers of the modules of SMS++; it exits with 3 where there is no
  libtorch (macOS x86_64, MSYS2)

- `dblMPAcc` [0.5], the error allowed on the value of the master problem as
  a fraction of the accuracy required to the `BundleSolver`: the `Solver` of
  the `MasterProblemBlock` is given it as `dblAbsAcc` before each master
  problem, unless it has a tighter one already; 0 leaves the accuracies of
  that `Solver` as they are; `master_accuracy_test` checks it

- after each master problem, and before the components are computed, the
  `BundleSolver` measures the error of its solution: if it is more than the
  fraction `dblMPAcc` of what the step tolerates, then `dblFAccSol` and / or
  `dblAbsAcc` of the `Solver` of the master problem are tightened and the
  same master problem is solved again. An inexact master problem is so told
  from inexact oracles, which call for noise reduction, and the log of a
  stop with `kLowPrecision` says which of the two is inexact

- the predicted decrease `v*` that the targets of the step, the cutoffs of
  `intTrgtMng` and the test of the null step use is the value of the model
  at the trial point, that of the linearizations and of the lower bounds
  there, instead of what the solution of the master problem says that it is.
  The `Solver` of the master problem gives it if it has it [see
  `MasterProblemModelValueSolver`], otherwise the `MasterProblemBlock`
  computes it

- the cutoffs and the accuracies of `intTrgtMng`: those of a component are
  no longer dropped because the condition of the null step holds if nothing
  has been inserted in the bundle; the lower cutoff follows the lower target
  also with `dblm1` <= 0; the accuracy of bit 3 is the share of the error
  that the step tolerates of the component, scaled to `t` and to the value
  of the component, and so is the least accuracy that is asked for, which
  was `dblRelAcc` for each of the components

- `intVrtMng` [0], how long the vertical linearizations stay in the
  bundle: 0 as the diagonal ones (removed out of base for `intBPar1`
  iterations unless the stabilization is the trust region, freed or
  aggregated when the bundle is full), 1 never removed for age whatever the
  stabilization, as the trust region does, 2 never removed, freed nor
  aggregated (`OOBase = -Inf` when they enter the bundle or come back from
  a pool), the rule of the first versions, which ends in the `kError` "no
  space in the bundle" when the bundle is full of them; `aggregation_test`
  (`BSPar-agg.txt`) runs a `BundleSolver` with 2, which may end so with
  vertical rows and is checked never to remove, free nor aggregate one
- with `intLogVerb` >= 1, when some vertical item has entered the bundle or
  some bundle has been found full, two lines after the summary of the call:
  `vertical: G new (R again) of N rows, D removed, F freed, X deleted, A
  in Z aggregates, P% of the slots at most` and `bundle full: K times in C
  components; null steps: longest run L, V vertical of its W rows`, the
  vertical items that enter the bundle (and those identical to one that
  has left it before in the call, each item gone matching one new item at
  most), removed, freed for a new item, deleted because their component
  says so, folded into a vertical aggregate, the largest share of the
  slots they hold, how many times and in how many components a new item
  finds the bundle full, and the longest run of iterations that do not
  move the stability centre;
  `get_vertical_stats()` gives the same numbers to the tests, and the line
  `Call` and `BUNDLESTAT` are as before
- bit 2 (+4) of `intCmpAggrRule` (now in [0, 7]): the absolute accuracies
  of a group of components are shared out among its members in equal parts
  [see `C05SumFunction::set_equal_shares()`] instead of in proportion to
  what each of them is worth, the default

- the estimate of `set_value_estimate()` serves the next `compute()` of
  `BundleSolver`, and `BundleSolver::set_value_estimate()` keeps only its
  end below the function that is minimized (the lower one for a convex
  function, the upper one for a concave one), the other being neither read
  nor kept: that end is a global lower bound, as that of the `Block`, the
  larger of the two being the one that the master problem, the level and
  the stopping test use; at the start of the following `compute()` the
  bounds proved within the accuracy of the estimate go and those clearly
  above it stay, so that the estimate serves one call only
- each hard component is given, before each `compute()`, the value of its
  model at the point (at least its lower bound) by `set_value_estimate()`,
  the lower end for a convex component and the upper one for a concave one,
  the value that the master problem has already computed; it is not given
  when it may not be one of the model at the point: with `Modification`
  waiting to be processed, no linearization of the component in the bundle,
  a master solved with low precision or with no mass on the rows of each
  component (as the primal pure level one may have), integer `Variable`, or
  a point scaled, clamped into the box or rounded; `value_estimate_test`
  (CMake and makefile, `BSPar-estimate.txt`) checks both, with each
  stabilization of the master, a valid and a wrong estimate

- `aggregation_test` also checks that each master problem gives d* = - t~
  z* and - v* = Sigma* + 2 D*_{t~}( z* ) >= Delta*, t~ its step scale
  [see `MasterProblemBlock::get_step_scale()`], in both forms

- `aggregation_test`, whose bundles of three items per component are
  aggregated at almost each iteration, with each stabilization of both forms
  of the master and with and without a global lower bound: a Solver of the
  master checks that its rows are below the function, that the aggregated
  error of each component is that of its aggregate, that the predicted
  decrease is the sum of those of the components and that a reference value
  +INF changes no stored constant, and the bound of each run is checked
  against the minimum of the problem, computed as that of a linear program
  (`BSPar-agg-lp.txt`); its 4th argument cuts the domain of the first
  component by vertical rows, and then each run is also checked not to end
  for lack of room in the bundle; two more runs take two new rows per
  component at each point (`intBPar3`, with the local pool of
  `BCfg-agg.txt`), and the Solver of the master checks that the first row
  of the last point evaluated is in it; a last instance starts out of the
  domain of a component with no lower bound of its own, whose bundle fills
  with vertical items while the global lower bound, the cutoff, has all the
  mass; the Solver of the master also checks that every row of the master
  is a linearization in the global pool of its component, that with
  vertical rows the master has aggregates and that the combination of
  `MasterProblemBlock::get_aggregate_combination()` is a convex one, and
  each run is checked not to end in `kInfeasible` or `kUnbounded`, while a
  master Solver that returned `kError` is treated as one that threw; the
  4th argument is 5 and 10 in `aggregation_test_vert5` and
  `aggregation_test_vert10`; `easy_tminor_test` checks that the predicted decrease of its hard
  component is finite, by a Solver of the master (`EasyProbe` of
  `MPBCfg-easy.txt`)

- `m1_m2_test`, the condition | `dblm1` | <= `dblm2` with the two set in
  either order

- `intMPAlphaRef` of `BundleSolver`, which with r > 0 has the constants of
  the rows of the master problem recomputed from the raw constants of the
  linearizations at every r-th move of its reference, with a compensated
  scalar product and sum [see `MasterProblemBlock::set_alpha_refresh()`],
  rather than shifted by the move; 0, the default, always shifts them

- `intBoxLB` of `BundleSolver`, which lower bound over the box of the
  variables `box_lower_bound()` gives: 0, the default, the Hölder bound on
  the aggregate z*, -inf as soon as a coordinate with z*_j != 0 has an
  infinite bound; 1, the minimum by sign of the aggregate of the rows only,
  z* plus the multipliers of the box [see
  `MasterProblemBlock::get_box_multipliers()`], never below the former and
  finite on a Lagrangian dual as soon as the convexified primal solution is
  feasible; 2, the same over an enclosure of the minima given by an
  aggregate that points strictly to the finite bound of every coordinate
  with one infinite bound (the residual of a strictly feasible primal
  solution), finite whatever the sign of the current aggregate;
  `linear_constraints_test` has it in its 9th to 12th BundleSolver

- `intPoolSep` and `dblPoolSepTol` of `BundleSolver`, the separation from
  the global pools before the oracles are called: at each trial point the
  largest linearization of each hard component among those removed from
  the bundle and kept in its pool enters the bundle if it exceeds the model
  value by more than `dblPoolSepTol` times the margin of the null step,
  shared among the components, and it gives the lower estimate of the
  component; with bit 1 the null step is declared with no oracle call when
  these rows prove it (or a vertical one has entered), and with bit 2 a
  group is valued by the pools of its members; with `intPoolSep` != 0 the
  linearizations removed from the bundle stay in the pool, `intBPar7` 2
  and 3 acting as 0; 0, the default, does nothing

- `dblRecMPThr` of `BundleSolver`, the share of the mass of the dual master
  problem taken by its lower bound rows (the global one, which is also the
  cutoff, and those of the components) above which, before `compute()`
  returns, the master problem is solved once more without them, so that
  the dual solution is a convex combination whose residual is not
  amplified by the mass of the bounds; 1, the default, never does it, and
  `recovery_master_test` checks it against 0 with a cutoff just below the
  optimal value

- `intTScale` of `BundleSolver`, which makes `dbltInit`, `dbltMinor`,
  `dbltMaior`, `dbltEmpty` and `dbltStar` relative to a reference value of
  t, computed at the first master problem in which every hard component has
  a diagonal linearization: the step of Polyak (f - LB) / ||g||^2 with a
  valid lower bound, otherwise ||x|| / ||g|| or |f| / ||g||^2, so that the
  method does not change when f or the variables are scaled; another bit
  takes t* from the t of the serious steps of the call, which makes the
  stopping test scale free alone; 0, the default, leaves the parameters
  absolute, and `tscale_test` solves a polyhedral function at six scales
  with three BundleSolver

- `dblIncrPred` of `BundleSolver`, which goes on evaluating the components
  when those evaluated so far show a null step but the value of f at the
  trial point predicted from their past model errors (the average of e_k /
  (-v*) of each component) is still that of a serious step, and stops at
  once when the step is null whatever the others give; 0, the default,
  takes the null step as soon as it is shown, as before; the parallel inner
  loops apply it too

- `intIncrOrder` of `BundleSolver`, which with 1 makes the sequential inner
  loop evaluate first the component with the largest ratio between its
  average model error and its average time of evaluation, a component with
  no measure or not evaluated for as many inner loops as there are hard
  components first; 0, the default, is the round-robin as before

- formulae 1 and 2 of the beta_k of the cutoffs (bits 5- of `intTrgtMng`):
  1 is that of van Ackooij and Frangioni (2018, section 3.6), |v_k^*| /
  (|f_k(x)| + 1) normalized, 2 the same times the average time of
  evaluation of the component; 0, the default, is the uniform one as before

- bit 11 (+2048) of `inttSPar1`, which at a null step decreases t by
  Kiwiel's proximity control (1990): only if the linearization errors at
  the stability center of the new subgradients exceed `dbltSPar5` times
  the predicted decrease -v*, and then to the minimizer of the quadratic
  through f at the center, the slope v* and f at the trial point, within
  [t `dblmxDecr`, t]; `dbltSPar5`, 1 by default, is the factor of the
  test (10 in Kiwiel's paper). With the bit off, the default, nothing
  changes

- `dblCutOffGap` of `BundleSolver`, the margin of a cutoff reached by the
  stability centre, `Inf` by default: with a finite cutoff and a finite
  value g, `compute()` stops at the cutoff only once the stability centre
  reaches it and the improvement that the last master predicts (or the gap
  to the global lower bound of the master) is at most g times the distance
  of the centre from the cutoff; the cutoff is then not the lower bound of
  the master, and neither a trial point beyond it nor the "optimal at the
  bound" exit stops `compute()`. It is ignored with integer Variable and
  with level or doubly stabilized master problems; NaN and negative values
  are rejected. The tester is `cutoff_gap_test` of `tests/BundleSolver` in
  the umbrella

- bit 2 of `intFrcLstSS` of `BundleSolver`: at the beginning of
  `compute()` every non-easy component whose value at the stability centre
  is not known (after a Modification with `shift()` NaN, a reset of the
  component, a change of its local Variable, bit 1 after `put_State()`) is
  computed there once, with no time limit, the accuracy `dblRelAcc` and no
  cutoff, so that the method goes on from the same centre with its value
  known, while otherwise the first trial point with a finite value becomes
  the centre whatever that value is. Nothing is done at the first call,
  with integer Variable and with bit 2 of `intRstAlg`. With bit 3 of
  `intRstAlg` the lower bound kept is compared with the value so computed,
  and `compute()` may end at its first iteration. The evaluations of this
  computation and of the one of bit 0 at the end are now counted in the
  `BUNDLESTAT ... evaluations` of the log. The testers are
  `center_reeval_test` and `center_reeval_shf_test` of `tests/BundleSolver`
  in the umbrella, whose master is `BDMinQuadSolver`

- `intMPSupports` [0] of `BundleSolver`: with 1 and the sparse
  multipliers, each row of the master problem of a hard component has only
  the entries of the Variable of the component, its support in
  `MasterProblemBlock`, in the order of the Variable of the component
  (`master_cut()`); a component that loses some Variable that others keep,
  or gets some that others have, has its rows changed in place
  (`MasterProblemBlock::remove_from_support()` and `add_to_support()`)
  rather than reloaded from its global pool. With 0, the default, the rows
  have all the Variable, as `BDMinQuadSolver` needs. `mpb_supports_test`
  compares the master with dense rows and the one with the supports,
  primal and dual, at each change, including those of one support, and
  `support_change_test` (`BSPar-supports.txt`, `MPBCfg-supports.txt`)
  checks that no row leaves the master when one component changes, and
  that the optimal value is that without the supports

- `test/osbdo/makefile`, which builds the four OSBDO testers
  `osbdo_{mcf,sc,ics,fl}_test`

- `dblMPXRefTol` of `BundleSolver`, the tolerance of the lazy reference of
  the displacement form of the dual master problem [see
  `MasterProblemBlock::set_xref_tol()`], which the environment variable
  `BUNDLE_MPB_XREFTOL` gave before and no longer gives; 0, the default, is
  the plain displacement form, as without the variable;
  `linear_constraints_test` has it in its 7th BundleSolver and, with
  `intMPFixQuad` 1, in its 8th

- `intMPFixQuad` of `BundleSolver`, which with 1 forms the dual master
  problem of the proximal stabilization with its quadratic term fixed and t
  in the coefficients of its rows [see
  `MasterProblemBlock::set_fixed_curvature()`], so that GUROBI keeps its
  basis when t changes; 0, the default, leaves the master as it was, and
  `linear_constraints_test` has it as a 6th BundleSolver

- `dblMLTPenalty` of `BundleSolverML`, the weight lambda of a penalty
  lambda t^2 / 2 on the predicted t in the loss of `intMLLoss` 0, which
  then has its minimum in t = |f| / lambda instead of pushing t up without
  end; 0, the default, leaves the loss as it was

- `get_dual_solution()`, and `get_var_solution()` for the easy components,
  read the "meta" Configuration of `Solver::get_var_solution()`: a
  component is written whole if the Block it stands for, or a Block below
  it, is chosen by `classname()`, all of them if the Block of the Solver is;
  `partial_dual_test` checks it next to the positional format

- bit 3 of `intRstAlg`: a component whose change is only known to lie in
  an interval [ lo , hi ] at every point [see `FunctionMod::shift_lower()`],
  as that of a `LagBFunction` whose costs change, moves the lower estimates
  and the global lower bound by lo rather than dropping them, and in the
  next call a value at the stability centre within the accuracy of the
  bound so kept stops it; on by default [see Changed]

### Changed

- with the primal proximal master, no easy components and no integer
  `Variable`, the `Solver` of the master problem is asked the accuracy that
  the previous master was allowed [see `dblMPAcc`], instead of a fraction of
  the final one however large the predicted decrease is

- inside `compute()`, i.e., to an event handler, `get_dual_solution()` gives
  for an easy component the solution of the master problem whose solution is
  the point evaluated last, so that it is at the same point as the
  information of the hard components: at `eEverykIteration` and
  `eBeforeTermination`, which come after the next master problem, it is the
  one of the master problem before the last, which is kept in a second
  `MasterProblemBlockSolution` only while a handler of either event is
  there. If the point evaluated last is not that of a master problem (the
  starting point, or one scaled, put into the box or made integer), nothing
  is written for the easy components and `has_dual_solution()` is false.
  After `compute()` it is that of the last master problem, as before. The
  dual values and the reduced costs of the easy components that
  `get_var_solution()` gives follow the same rule, with a third
  `MasterProblemBlockSolution`, and `has_var_solution()` is false to a
  handler when they are kept (`intDoEasy` & 2) and there are none. The
  handlers are called through `Solver::call_event_handler()`, so that
  `in_event_handler()` tells them apart

- to an event handler, as the comments to `set_event_handler()` of
  `ThinComputeInterface` ask, `get_var_solution()` writes the point
  evaluated last (the trial point, or the stability centre evaluated
  again), `get_var_value()` gives its value, i.e., the upper estimate of
  the function minimized there with the sign of the `Objective`, or the
  infinite value of the sense if it is not known, and `has_var_solution()`
  is false if no point has been evaluated yet in the call or the trial
  point has been formed and not evaluated, where before they gave the
  stability centre (or the best point) and the default of `Solver`

- to an event handler, `get_dual_solution()` gives for a hard component
  the combination of its linearizations with the multipliers of the master
  problem whose solution is the point evaluated last, saved when it is
  solved only while a handler of `eEverykIteration` or `eBeforeTermination`
  is there, where before it gave that of the last master problem; if there
  is none, or one of its linearizations has since left the global pool or
  been replaced there, nothing is written and `has_dual_solution()` is
  false

- the linearizations of a component that has lost some of its `Variable` are
  no longer reloaded in the master problem if no other component has these
  `Variable` any longer, since then the master problem loses them too and the
  linearizations are still those there; so far this was only so if all the
  components lost them in the same `GroupModification`

- the master problem is solved by calling `compute()` of its `Solver`
  directly, rather than by `MasterProblemBlock::solve_master()`, now
  removed: the `BundleSolver` sets the time limit, the integrality tolerance
  and the improvement cutoff of the `Solver` itself, and saves the solution
  of the easy components in a `MasterProblemBlockSolution`

- the stability centre, the values of the components there and t are given
  to the master problem together, right before it is solved, rather than the
  former as soon as they change, so that what depends on all of them is
  written, and reaches the `Solver`, only once

- a change of a component that is only known to be in an interval
  [ lo , hi ] [see `FunctionMod::shift_upper()` and bit 3 of `intRstAlg`]
  moves the upper values by hi, if it is finite, rather than dropping them if
  hi > 0: the stability centre is kept, with an upper bound on its value, and
  the first point of the next call becomes the centre only if it improves on
  it. The upper value of a component computed anyway at the centre by bit 2
  of `intFrcLstSS` is still dropped

- the "hard" long-term t-strategy (`inttSPar1`, +8) chooses t by the
  `Sensitivity` of `MasterProblemBlock`, asked to the `Solver` of the master
  if it is a `MasterProblemSensitivitySolver` and to the
  `MasterProblemBlock` otherwise: it now works also with the primal form of
  the master, where t used to jump to `dbltStar`, and t at least doubles
  when what is known is only a bound

- the "hard" long-term t-strategy also works if `dbltStar` is negative, which
  only disables the stopping criterion based on it: t is then at most
  `| dbltStar |`, as documented, while the strategy used to be ignored

- `has_dual_solution()` is false when a hard component has no diagonal
  linearization with a positive multiplier (only vertical ones or the lower
  bounds in the base): there is no point to combine, while a combination of
  vertical linearizations divided by lambda was given

- Delta* = Sigma* + D*_{t~}( z* ), which the null step target, the lower
  cutoffs of the components and the noise reduction read, is taken at the
  step scale t~ of the master under the quadratic stabilizations (t ( 1 +
  eta ) doubly stabilized, eta in pure level) rather than at t, i.e., it
  is that of the proximal master whose step is d* [see
  `MasterProblemBlock::get_step_scale()`]; under the trust region it is
  still at t

- the tolerance on the multipliers of the aggregate is 1e-12 times
  `MasterProblemBlock::aggregate_mass()`, and the aggregation of a full
  bundle reads lambda from `MasterProblemBlock::get_lambda()`, in every
  stabilization, pure level included, with the same values as before

- With every component easy the master problem is solved with no
  stabilization whatever `intMPStbl` says, so that the solution is the
  optimum and its dual is exact; before, only the trust region dropped its
  box, and the proximal, level and doubly stabilized masters returned the
  proximal point at `dbltMaior`; `easy_tminor_test` solves a problem with
  only an easy component under each stabilization (`BSPar-easy-stbl.txt`),
  whose optimum, point, unboundedness and emptiness have to be exact
- With integer variables and the level stabilization the expected decrease
  is max{eps, (1 - `dblLStabM`) gap}, the placement of the continuous level
  method; before it was max{eps, `dblLStabM` gap}, the same at the default
  0.5; `integer_test` solves the binary instance with the level and
  `dblLStabM` 0.5 and 0.25 (`BSPar-int-lvl.txt`)
- when the bundle of a component is full, `BStrategy()` compares only items
  of the same kind: among those out of base for the longest time a
  diagonal one goes first, by the largest alpha, and a vertical one is
  chosen by the largest alpha / || g ||, the distance of the stability
  centre from its boundary, instead of alpha, which changes with the scale
  of the ray; when all are in base, which kind is freed depends only on
  how many diagonal items are there, as before, save that one diagonal item
  in base is enough when an aggregate of the component is already in the
  bundle, which holds its multiplier; a vertical item with a null g is
  freed first

- when an item after the first of a call to the oracle finds no room in the
  bundle, it is dropped with a warning instead of ending the run in kError

- the default of `intRstAlg` is 10 (since SMS++ 0.9.0), i.e., 2 with bit 3
  on, so that the lower estimates and the global lower bound are kept
  through a change known in an interval unless asked otherwise; 2 gives
  back the previous behaviour, which only reads `shift()`

- the double parameters of `BundleSolverML` and of `ParallelBundleSolver`
  move up by one index, after `dblCutOffGap` of `BundleSolver`; their names
  are unchanged

- with `intMLLoss` 0, `BundleSolverML` records at each iteration only the
  features, the scale and the type of the step and the best value of the
  function, and no longer the subgradients of the bundle, their Gram
  matrix, the linearization errors and z*, which entered neither the value
  of the loss nor its gradient; the memory of a training no longer grows
  with the bundle times the number of variables at each iteration, and the
  losses and the weights learnt are the same; the comments and the Doxygen
  of the loss say what it is, and those of `intMLWindow` say that a null
  step enters it only as the last iteration of its window

- bit 0 of `intFrcLstSS` evaluates the hard components at the returned
  point also after kStopTime, and with no time limit on that evaluation,
  which may go beyond `dblMaxTime` by one evaluation of all of them: the
  information of the components is then that of the returned point after
  every return with a solution, as a dual solution taken from them (e.g.,
  by `LagrangianDualSolver`) needs; before, a time limit reached in that
  evaluation, or before it, left them at the last trial point

- the Doxygen of `intTrgtMng` gives the cutoffs of each component in
  formula, those of the incremental bundle method of van Ackooij and
  Frangioni (2018), and the accuracies of bits 2 and 3

- the Doxygen of `inttSPar1` gives the t of Heuristic1-4 in formula, the
  first three as our construction and the fourth with its sources
  (Lemarechal and Sagastizabal 1997, Rey and Sagastizabal 2002), and the
  argument of Heuristic5 (`dbltSPar4`); the title of Rey and Sagastizabal
  2002 in `BundleSolver.cpp` is the right one

- the Doxygen of `intMPStbl` lists its values 0-4 with the source of each
  stabilization, that of `intTDisc` says where t (1 + lambda) comes from,
  and that of `dblLStabIncr` gives the stagnation rule of the pure level
  stabilization, which multiplies Delta by `dblLStabIncr` squared

- the Doxygen of `intMPV2Form`, `intMPHScaling`, `intMPFixQuad` and
  `dblMPXRefTol` gives the cuts, the scaling factors and the changes of
  variable in formula, and that of `BundleSolverML` documents
  `intMLIterFirst`, `intMLIterLast` and `intMLWindow`

- the master problems of the tests are given to the barrier after
  `intIPMFallback` 100000 simplex iterations, with `BarConvTol` 1e-12: on
  large data the simplex of the QP may otherwise stall for millions of
  iterations that the barrier does in a few dozen, and only that tight a
  gap gives multipliers that the stopping test accepts

- `intMaxThread` of `ParallelBundleSolver` and of `BundleSolverML` follows
  the convention of `ThinComputeInterface`: 1, the default, evaluates the
  components one after the other on the calling thread (and gives Torch one
  thread), k > 1 on k threads, as before, and 0 on one thread per core,
  where 0 was sequential and 1 one task besides the calling thread

- `ParallelBundleSolver` gives the thread that ends the evaluation of a
  component the next one before gathering the linearizations of the former,
  so that it does not wait for them: with the completion-order formulation
  (`intParFrm` 0) always, a component so launched when the inner loop then
  stops being consumed with the others still in flight, and with the
  deterministic ones only when this launches the same components in the
  same order, i.e., in batch mode (`intParFrm` 5) or while fewer components
  than `dblMinNrEvls` asks have been evaluated; `integer_test` checks the
  formulations on the continuous relaxation [see `BSPar-par.txt`]

- the box of the `Variable` of the master [see `effective_bounds()`] is
  copied once after the Modification are processed, and read from the copy
  (`box_of()`) by the many loops that need it

- `get_index_of_component()` finds a component through a hash map from the
  `Function` to its index, rebuilt when found stale, rather than by a linear
  search

- `SimpleBStrat()` removes the cuts it deletes from the master all at once,
  with one `MasterProblemBlock::remove_cuts()` per component, and
  synchronizes the fictitious lower bounds once after them

- a positive `dbltEmpty` is the t of the master problem with the empty
  bundle also below `dbltMinor`, which bounds t only once the bundle has
  something, so that a short first step is kept with a large `dbltMinor`

- the makefiles give the shared library of the module by default, a DLL on
  Windows, as CMake does, and its objects with `SMSppSTATIC` [see
  `lib/makefile-shared` of SMS++]

- the quadratic 0-th component is allowed also with the trust region
  (`intMPStbl` 4) and with no stabilization (`intMPStbl` 3) [see
  `MasterProblemBlock::set_zeroth_quadratic()` of SMS++];
  `zeroth_quadratic_e2e_test` compares with the monolithic quadratic program
  the proximal, the trust region and the cutting plane, the last two also in
  raw form, from `BSPar-rho.txt`

- `BundleSolver` finds the type of a `Modification`, of a `Function` and
  of a `Constraint` by `memo_cast()` [see `SMSTypedefs.h` of SMS++]

- the class of a component whose C05Function is not a Block is that of the
  Block whose Objective it is in [see `component_Block()`], for vstrNoEasy
  too, where it changes nothing since such a component is never easy

- the library is kept in whoever links it by a source that calls its
  `SMSpp_force_load_` function, the tests and the tools take the static
  libraries whole by the `WHOLE_ARCHIVE` feature of CMake and copy the DLLs
  next to them only where there are any, and the installed run-time path is
  the one of `smspp_install_rpath()`, with no test on the system or on the
  compiler [see `SMSppModule.cmake` of SMS++]; CMake 3.24 or later is needed

- the makefiles put `BundleSolverML` in a plugin of its own,
  `obj/libBundleSolverML.so`, as CMake does, so that the library of the
  module and whoever links it need no Torch, which is loaded only when
  `BundleSolverML` is asked for [see `SMSppSOplugin` in
  `lib/makefile-shared` of SMS++]

### Removed

- `intModelEst`, which was added after 0.8.0 and is in no release: the
  value of the model is given to the components always, when it is one
  [see the Added entry on `set_value_estimate()`]

- The products of `ResetAlfa()`, which read the coefficients of every item
  of the bundle and did not use them, and the vector of the changes of the
  components that `GotoLambda1()` built and did not use

- `cmake/FindCPLEX.cmake` and `cmake/FindGUROBI.cmake`, which nothing used

### Fixed

- with the primal proximal master the `BundleSolver` did not stop, and could
  make hundreds of tiny serious steps, at a point that the multipliers of the
  master prove optimal, if the gap that its `Solver` had left was more than
  the accuracy required: the error was taken as one of the linearizations

- an event handler of `eEverykIteration` that asked for the dual solution
  got for the easy components the solution of the master problem that gives
  the next point, and for the hard ones the information at the point
  evaluated last, and so it did with the dual values and the reduced costs
  of the easy components; `easy_tminor_test` checks that they are at the
  same point [see Changed]

- the value of an easy component at a trial point along a step scaled by
  the ratio of the t (`Tau` other than the t of the master problem) is no
  longer claimed exact: its lower estimate is the value there of the
  solution of the master, and its upper one the value at the point of the
  master plus the Lipschitz constant of the component times the distance,
  unknown if the constant is; at the point of the master put into the box
  or made integer, i.e., moved within the tolerance of the master, it is
  the value of that solution at the point itself, where before it was the
  value at the point of the master in both cases

- `get_dual_solution()` gives for an easy component the solution of its
  inner `Block`, where with the mass lambda of the master other than 1 it
  gave lambda times it when the master sizes that `Block` by lambda, also
  after `compute()` [see `kEasyUnit` of `MasterProblemBlockSolution`]; the
  master gets lambda times it back after the event handlers

- with the level stabilization (`intMPStbl` 1), the level reset by a change
  of the components (e.g., a `Variable` that leaves them) is probed with the
  proximal master at the first iteration of the next `compute()` as well, as
  at the other iterations: it was set `dblLStabDlt` times max{ |f| , 1 }
  below the value at the centre, and with the primal master, when the centre
  was already optimal, the halved levels ended at one empty only within the
  accuracy, which the restarts of the level took again, so that `compute()`
  returned `kError`; `var_change_test` checks it, now with the dual and the
  primal master

- with no stabilization (`intMPStbl` 3, or the trust region with an infinite
  t) an item that has left the base since the value of the master problem
  last rose is no longer removed for age (`intBPar1`): while that value is
  flat, say because it is that of a lower bound, the points already cut away
  could be given again, and `compute()` could end by `intMaxIter` far from
  the optimum

- the comments of `get_lb()` / `get_ub()` and of the return status `kOK`
  say that the accuracy of a `kOK` by the ordinary stopping test is claimed
  on the value at the stability centre only: the bound reported is always a
  valid one, but it may be further from that value than the accuracy (- INF
  with no global lower bound, or the one kept from the previous call by bit
  3 of `intRstAlg`)

- when the true global lower bound of the `Block` (the upper one for a
  concave function) gets looser, or is removed, `compute()` no longer uses
  what the previous call proved with the old one: if nothing else had
  changed it returned the previous value again; `value_estimate_test`
  checks it

- in the primal master problem under the proximal stabilization, with a
  positive gap of its `Solver`, the stopping test and the lower bound of
  z* = 0 are made on the aggregate of the optimal solution, which the gap
  bounds by strong convexity, and the bound over the box is not used: an
  answer d* = 0 gives z* = 0 whatever the function is, and the
  `BundleSolver` stopped there with `kOK` and a lower bound above the
  minimum; a gap within 1e-12 max{ 1 , | f | }, the least accuracy ever
  asked of that `Solver`, is taken as none; `inexact_master_test` checks it

- the share of the decrease that the oracles may use under bit 3 of
  `intTrgtMng` is ( 1 - chi ) m2 - m1 for `dblm1` m1 >= 0, never below 0,
  where before it was ( 1 - chi ) ( m2 - m1 ), larger by chi m1 than what
  the error of the master problem leaves them; chi = min{ `dblMPAcc` , 0.9 }
  is now the same in the accuracy given to the `Solver` of the master
  problem, in the test of its error and in that share, where the test took
  `dblMPAcc` up to 1, which accepts an answer d* = 0 whose error is the
  whole Delta*

- an empty level set is no longer recorded as a lower bound while some
  component has a fictitious lower bound, with which the model is not a
  minorant of the function (as after the emergency deletion of the last row
  of a component under the pure level stabilization)

- with integer `Variable`, the lower bound with reverse local branching
  constraints is f( x_bar ) less ( 1 + 1e-3 ) times the accuracy rather
  than f( x_bar ), since the excluded regions are only known not to be
  better than the centre by more than the cutoff of the stabilized master
  problem, which is that much below it; the enlargements of the region of
  the trust region are counted, the fraction being min{ 1 , ( k + 1 )
  `dblIntRad` } after k of them, so that the region is the whole one after
  ceil( 1 / `dblIntRad` ) - 1 enlargements, where the sum of the fractions
  took one more with the default 0.1

- with integer `Variable` and the level stabilization, the level is also
  moved when the value at the centre is no longer above it, and when the
  value has decreased by exactly the accuracy: a trial point at the level
  moved the centre there and left the level where it was, and the method
  could go on with that level until `intMaxIter`

- with a quadratic 0-th component, a sparse Lambda found when the
  components are grouped [see `dblCmpAggr`] is reported by
  `aggregate_components()`, whose name the exception now gives, and the
  requirement of the dense Lambda is in the Doxygen of the class

- in the primal proximal master problem solved with an error eps (the gap
  of its `Solver` plus the excess of the model over the value it gives),
  the "ex-ante" noise reduction of `dblm3` tests Sigma* + max{ 2 , 1 / m3 }
  eps: with exact oracles Sigma* may be as low as - max{ || z* || sqrt( 2 t
  eps ) , eps + D*_t( z* ) }, and before t was increased (or `compute()`
  ended with `kLowPrecision`) for a fault of the master problem; with the
  other stabilizations Sigma* is tested as it is

- an iteration in which the level row of the doubly stabilized master
  problem is removed after a failure of its `Solver` counts as one in which
  the master problem fails, so that such iterations are finitely many
  between two serious steps, where before nothing bounded them

- the time that is left of `dblMaxTime`, which `compute()` gives to the
  components and to the `Solver` of the master problem, is no longer there
  after it: each of them has its own `dblMaxTime` back, where before a
  `BundleSolver` whose time limit was then removed could still be stopped by
  what was left to an earlier call. They have it back also when an exception
  ends the call, when the `BundleSolver` is given another `Block` and when it
  is deleted, so that no `Function` that outlives it keeps the time that was
  left. During the call the smaller of the two holds, where before a shorter
  one of their own was overwritten; `time_limit_test` checks it
- an exception of a component while it is computed at the stability centre,
  with no time limit [see bit 2 of `intFrcLstSS` and the final recomputation
  of bit 0], no longer leaves the `BundleSolver` and the components with no
  time limit, nor the `BundleSolver` with one evaluation per call;
  `time_limit_test` checks it

- a component that gains or loses a `Variable` makes the `BundleSolver`
  forget the global lower bound of the previous `compute()`: its value at
  the stability centre may be the same and the minimum lower, and with
  bit 3 of `intRstAlg` (the default) the next `compute()` ended at once at
  the old point with `kOK`; `var_change_test` checks it

- a `GroupModification` that adds or removes `Variable` of all the
  components is processed for each of them when they do not all have the
  same `Variable`: only the first one was, whence a wrong access to memory,
  or an exception if the names were not the same in all of them

- `easy_tminor_test` also solves the problem with copies of a unit with two
  `BundleSolver` at once, for each pair of its configurations, and after the
  easy component has lost its Lagrangian term and got it back

- `is_dual_feasible()` also requires that the residual of the dual solution
  that `get_dual_solution()` gives is zero, within `dblNZEps`, `dbltStar`
  or the accuracy, instead of a finite global lower bound only. The dual
  solution leaves out the lower bound rows of the master problem, that of
  a cutoff comprised, and with them in base it need not be feasible: a
  `LagrangianDualSolver` using a `BundleSolver` and stopped at a cutoff said
  that its solution was feasible, and the `LagBFunction` it was the `Solver`
  of gave linearizations above the function, with which the Lagrangian Dual
  of Lagrangian Duals with `intTrgtMng` did not converge;
  `dual_feasible_test` checks it

- a level that the master problem says is empty, while the function has
  already been found to be below it at some point, is known not to be empty:
  it was taken as a lower bound, discarded as wrong and found empty again,
  possibly forever

- the pure level stabilization no longer repeats the same steps forever when
  the master problem is solved less accurately than the improvement it has to
  tell: a null step with the master unchanged after which the level is lowered
  by the long-term rule counts for `intMaxLevelNR`, as a noise reduction does

- `BundleSolverML::compute()` holds the mutex of the `Solver` also
  before and after `BundleSolver::compute()`, so that the state of the
  network that it resets and trains is not changed by another thread at
  the same time [see `Solver::compute()`]

- after a change of a component with a finite `shift()` the master problem
  kept the old reference value of the component, so that its linearization
  errors, and with them `v*`, the targets, the lower bounds and the stopping
  test, were wrong by the shift: with the level stabilization the value and
  the bound of the next call could be wrong, and if the change was a
  `NothingChanged`, as the one of the constant term of a `LagBFunction` is,
  this happened with every stabilization, also with `kOK`, if the previous
  call had not reached the optimum. The master problem is now given the new
  reference value, and the constants of the linearizations are read again;
  `fmod_weight_test` checks it

- the shift of the `Function` of a component with a weight other than 1
  [see `Block::set_objective_weight()`], finite or an interval of a
  `FunctionMod`, moves its values and bounds by the shift times the weight,
  as they are all multiplied by it; before, it moved them by the shift
  alone, so that the value at the stability centre and the lower bound
  kept were wrong; `fmod_weight_test` checks it

- `set_Block()` gives the lock of the `Block` back also when it refuses
  the `Block` by an exception, which left it locked forever (by the
  `BlockLock` of SMS++); `set_Block_lock_test` checks it

- `ParallelBundleSolver` runs on the threads of its pool that the process
  can create (`std::system_error` on the next one), and keeps their number,
  which it asks no more of until `intMaxThread` is set again; with none, it
  runs the sequential inner loop and evaluates the members of the groups
  one at a time. Before, the threads created before the failure were left
  joinable and the process ended in `std::terminate()`, or, once that was
  avoided, they were created and joined again at each iteration;
  `thread_limit_test` (CMake and makefile, only where the compiler finds
  `<sys/resource.h>`, which Windows does not have, MSYS2 included, while
  the makefile built it everywhere and failed under MSYS2) solves under a
  limit on the address space that leaves a single thread and under one on
  the processes that leaves none

- `num_outstanding_Modification()` reads the queue of the `Modification`
  under its active lock, as `mod_outstanding()` does, while the threads that
  push into it raced with the read

- `BundleSolver::compute()` called within itself gives the mutex of the
  Solver back before it throws `std::logic_error`, while it kept it, and
  the mutex, which is recursive, stayed locked after the outer call, so
  that every other thread waited for it forever; the checks before the
  iterations start give it back by a scoped lock, and `compute_lock_test`
  checks that another thread can lock the `BundleSolver` after each of them

- the count R of the line `vertical:` of the log (`regenerated` of
  `get_vertical_stats()`) took for the same two vertical items that differ
  in the signs of an even number of coefficients, as the hash of their
  coefficients was FNV-1a on whole words, where the sign of a coefficient
  reaches only the top bit of the hash, and it is now on their bytes: on
  the instance 2n of `run-tab-vertical` (kind none, default arm), whose
  vertical items have coefficients 0.5 or -0.5, R was 35 against 14 items
  removed, while none of its 72 vertical items is equal to one gone, and
  it is now 0; each item gone is also matched by one new item at most, its
  hash is recorded when it enters the bundle, as its linearization may be
  no longer in the global pool when it leaves, and the items deleted
  because their component says so (X, new in the line) and those whose
  place a vertical aggregate takes are counted among those gone, so that
  R <= D + F + X + Z always

- the active locks on the queue of the `Modification` of `BundleSolver`
  are given back also when an operation under them throws (say, the
  `std::bad_alloc` of a `push_back()` in the flattening of the queue), by a
  scoped lock, while it was left held and every later `add_Modification()`
  spun forever

- a change of the coefficients of a Lagrangian term of an easy component
  reaches the master, which kept the old ones and could end with a wrong
  bound; `easy_tminor_test` checks it, with copies of a unit in an easy
  component whose number and Lagrangian term change between two calls, and
  with a change of the term of an easy component alone, each with the inner
  `Block` in the master and with a sized copy of it (bit 4 of `intDoEasy`,
  `BSPar-easy-copy.txt` and `BSPar-easy-cp-copy.txt`)

- under the pure level stabilization with lambda fixed to 1 (an easy
  component that is not scaled, see bits 3 and 4 of `intDoEasy`), when the
  master is a proximal one that no level changes [see `LevelIsProximal()`],
  a null step after which the master is unchanged asks the proximal noise
  reduction, which increases t, instead of that of the level, which
  doubled Delta without changing the master, so that the same iterates
  came back until `intMaxLevelNR` stopped the solver in `kLowPrecision`
  (with an inexact oracle, whose QP are solved within a tolerance, the
  model value at the trial point can be below the lower target, and the
  null step was taken as uninformative); the level is installed once and
  neither updated after a step nor installed again, while its long-term
  escapes took it to 1e88, a coefficient of omega in the master; and the
  stopping test with `dbltStar` on the aggregate of the level master, when
  it is valid, also certifies the centre without lambda fixed, save at the
  initial proximal probe, whose stop has to come with the lower bound that
  the next call starts from (`value_estimate_test` checks it with the
  primal master);
  `osbdo_sc_level_test` (`BSPar-level-sc.txt`, at most 1000 iterations)
  solves the instance of sc in 448 iterations, where it ended in
  `kLowPrecision` after 438, and `BSPar-level.txt` takes its
  `ComputeConfig` from `BSCfg-level.txt`, which the new file overrides

- the groups of components of `dblCmpAggr` get the absolute accuracies of
  their members (`dblAbsAcc`, `dblAAccLin` and `dblAAccMlt`, the tightest
  of them, `dblAAccMlt` at most 1e-7), which they share out among the
  members at each evaluation: `set_Block()` gave them to the components
  before forming the groups, and passed to the groups only `dblRelAcc`, the
  cutoffs and the time, so that each member kept its whole accuracy and the
  group summed their errors (with 1e-7 on the multipliers of each, k times
  that on the group of k members); `aggregation_test` checks that a single
  group of two components (the 10th `BundleSolver` of `BSPar-agg.txt`,
  registered on the `Block` next to the other 9 in every run) shares the
  accuracy of a component alone, which it did not (2e-10 against 1e-10)

- the last line of the log of a `compute()` that has found no point of the
  domain (the function undefined at the stability center, e.g., an
  `InvestmentFunction` whose inner `Block` is infeasible at every point it
  is asked, with no feasibility cut) says `Fi* = INF` (`-INF` for a concave
  function), while it gave the value of the reference, 0

- under the pure level stabilization a null step shown on part of the
  components no longer ends the incremental evaluation while the serious
  step is still possible, i.e., while the lower estimate of f at the point
  is below the target of the serious step: each null step raises the level
  by v^l <- m_l v^l (de Oliveira and Solodov), which assumes that the
  descent test has failed, and these null steps took the level below the
  accuracy of the master, and a run could reach the limit of 100000
  iterations where it now takes 66; `osbdo_{mcf,ics,fl}_level_test` solve
  the small OSBDO instances with it within 100 iterations
  (`BSPar-level.txt`), where they took 125 to 642

- with some easy component that is not scaled (`intDoEasy` 1 with no size
  Variable and no copy of the inner Block, or bit 3), the dual master
  problem has lambda fixed to 1 and the pure level master (`intMPStbl` 1)
  is a proximal one, which no level makes empty: the stopping test, which
  waited for the level gap to close, then also uses the proximal one,
  valid there since the aggregate has a mass of at least 1, and so does
  the global lower bound of the aggregate; the run used to end with
  `kLowPrecision` when `intMaxLevelNR` was reached [see
  `BundleSolver::LevelIsProximal()` and
  `MasterProblemBlock::is_lambda_fixed()`]

- a later `compute()` whose `Modification` have left the value at the
  stability centre unknown, and have removed items from the bundle, solves
  its first master problem, if it has the proximal term (alone or with the
  level), with the t of an empty bundle [see `dbltEmpty`], as a bundle
  with no subgradient of some component does, so that the first point is
  the centre or close to it: the first point with a finite value becomes
  the centre whatever its value, and with the t of the previous call (up
  to `dbltMaior`) and a model that had lost some of its linearizations it
  could be very far, as in the Lagrangian decomposition of
  `MMCFMaxMinSolver` on `b4-b1-o` once `LagBFunction` gave the direction of
  its change (shift() + INF instead of NaN), which ended on "inexact
  oracle" with a bound 1000 times off; a model that has kept all its items
  keeps its t, since with `dbltMinor` its master is so badly conditioned
  that the Lagrangian duals of `TSSB_test/batches/batch-ec`, whose inner
  bundle has the costs of a scenario changed at each call, took 60 times
  as long (5 to 8 seconds for a call of 3 iterations, against 0.02)

- a `C05FunctionMod` of type `GlobalPoolRemoved` with a nonempty `which()`
  removes from the bundle the linearizations it names whatever its
  `shift()`, NaN included, the others staying: with NaN it emptied the
  bundle of its component, to avoid the jump above, which the t of the
  empty bundle now avoids; `pool_removed_test` (CMake and makefile) removes
  the linearizations active at the solution of a convex and of a concave
  `PolyhedralFunction`, and its active rows with them, with each kind of
  `shift()`, and checks the new optimum

- with concave components, maximized as - f, the quadratic 0-th component
  (a `DQuadFunction`) is accepted with nonpositive coefficients q, and the
  master gets rho = - 2 q, the quadratic part of - f, while it was rejected
  for q < 0 and would have given rho = 2 q; `zeroth_quadratic_e2e_test`
  also maximizes the negation of each instance and checks the optimum

- a change of the quadratic coefficients of the quadratic 0-th component
  reaches the master, which kept those read by `set_Block()`;
  `zeroth_quadratic_e2e_test` changes them between two `compute()`, of a
  convex and of a concave function, and checks the new optimum

- with a quadratic 0-th component the cutoff no longer enters the row of
  the master that bounds the value of its model: the cutoff is a value of
  the whole function, the row lacks the quadratic term, and it could cut
  off the optimum; the global lower bound, which there has to be one of
  the function without the quadratic part, stays in the row, tightened by
  the value of the quadratic part at the stability centre

- with the primal master in the iterate form (`intMPV2Form` 1), the global
  lower bound, the cutoff and the level are decreased by the constant of the
  0-th component, which the row of the value of the master has not; a
  constant above 0 made the row too strong, and it could cut off the optimum

- a Variable added to or removed from the quadratic 0-th component reaches
  the master with its rho, and the map of its Variable in Lambda follows
  the changes of Lambda (`map_zeroth_quadratic()`); a Variable added to or
  removed from the 0-th component, linear or quadratic, forgets the best
  value and the global lower bounds, as a change of its coefficients does,
  the minimum being possibly lower after an addition and the value of the
  best point different after a removal, while they were kept and the
  next `compute()` could stop at once with the optimum of the old function;
  `zeroth_quadratic_e2e_test` adds one and removes it between two
  `compute()`, of a convex and of a concave function

- the box of the master starts from both bounds of the type of each
  `ColVariable` (`ColVariable::get_lb()`), so that a unitary one, in
  [ -1 , 1 ], is no longer left unbounded below

- the diagonal aggregate of a full bundle enters the master problem as the
  row given to the global pool, the diagonal items of the base divided by
  their mass, read back from the pool as the vertical aggregate is, while
  the master received the combination of all the items of the base and of
  the lower bound of the component divided by their mass, a different row
  that also a reset of the bundle changed into the one of the pool; the
  combination comes from `MasterProblemBlock::get_aggregate_combination()`,
  and the dual solution divides the multipliers by the mass of the diagonal
  items, lambda - gamma_k, instead of lambda, the vertical items of the
  base staying on the same scale also next to the aggregate

- In the primal doubly stabilized form the norm of z*, Sigma* and
  D*_{t*}( z* ) of the stopping test were those of ( 1 + eta ) z* and
  ( 1 + eta ) Sigma*: both forms now read the normalized aggregate, - d* /
  t~ in the primal one [see `MasterProblemBlock::get_step_scale()`], so
  the stopping test and the t rules are the same in the two forms

- With integer variables, the cutoff of the stabilized master is
  f(x̄) - (1 + 1e-3) eps rather than f(x̄) - eps: a point at which the
  master Solver stopped could have a predicted decrease of exactly -eps, and
  then be taken as a proof that the centre is optimal in the region;
  `integer_test` solves | x - 1 | with eps 1 and 1e-9
  (`BSPar-int-eps.txt`)

- with no stabilization (`intMPStbl` 3), or the trust region with an
  infinite t, and easy components, a cutting-plane master unbounded
  because of the cutting-plane model of a hard component is no longer
  reported as `kUnbounded`, which it does not prove: `FormD()` solves it
  again in a bounded box around the centre, which bounds the models but
  not a direction of the easy components that leaves the point where it
  is, and returns `kUnbounded` only if it is still unbounded, `kError`
  otherwise, as without easy components; `easy_tminor_test` has two more
  cases, with the cutting-plane master (`BSPar-easy-cp.txt`, which
  changes `BSCfg-easy.txt`, the ComputeConfig of `BSPar-easy.txt`)

- an empty level set, i.e., an unbounded dual master, is a lower bound only
  if the master without the level row agrees, i.e., if its model value is
  not below the level, otherwise the level row is removed (in the level
  stabilization the master is the one that was there before it); the
  active set QP solver of HiGHS declares unbounded a dual level master
  that is not, and the doubly stabilized method returned a lower bound
  above the minimum

- when the master problem of the doubly stabilized method fails, its level
  row is removed and the master solved again before any item is deleted,
  as a level whose multiplier is large makes the master hard to solve
  while the items do not; the run ended in kError

- the aggregate written by `BStrategy()` is divided by the mass of the rows
  of its component [see `MasterProblemBlock::get_component_mass()`], so
  that it is a convex combination of the rows also where lambda is small

- the aggregate row that `BStrategy()` writes into the master when a bundle
  is full is divided by the mass of the rows once, as its constant is:
  `MasterProblemBlock::get_aggregated_subgradient()` divides by it already,
  so that a level row next to the proximal term or a global lower bound,
  which make the mass other than 1, gave a row that was no linearization of
  the function

- when the bundle of a component is full and a single item in base has a
  positive multiplier, `BStrategy()` keeps it as it is, being its own
  aggregate, and if it is the one chosen to be freed it frees another item
  in base, a diagonal one first, items of the same kind compared as the
  item chosen is, where it gave no place; the position of the last
  aggregate is reused only if it is not the item being freed, which then
  lost the aggregate, and only for a diagonal aggregate and while it holds
  the last one, which a new item of the iteration that took its place no
  longer is, where a later item of the same point wrote the aggregate over
  it; a vertical aggregate, or a single item kept as it is, is the
  aggregate of the component until the master problem is solved again, as
  a diagonal one, where a later item formed another one from the same
  multipliers; with the trust region a vertical item out of base is freed
  only if no diagonal one out of base can be, as `SimpleBStrat()` keeps
  them; with a null mass lambda, as when the global lower bound takes all of
  it while the bundle is full of vertical items in base, the vertical
  aggregate is formed, which does not need lambda, where `BStrategy()` gave
  no place and the run ended in kError

- the condition | `dblm1` | <= `dblm2` is checked by `compute()`, which
  throws `std::invalid_argument` if it does not hold, instead of by
  `set_par( dblm2 )` alone: `dblm1` set after `dblm2` was accepted above it,
  and `dblm2` could not be set below the current | `dblm1` | before this was
  lowered

- `Heuristic4()` has || g ||^2 in the denominator of its formula, where it
  had || g ||

- `UpdtaBP3()` applies the rules 2-4 of `intBPar6` only with a finite upper
  estimate of the function at the current point, as the Doxygen says,
  computes the new number of items as a signed one before clipping it to
  [`intBPar4`, `intBPar3`], so that a negative `dblBPar5` no longer gives a
  negative `Index`, and with rule 1 counts the iterations by
  max{ | `dblBPar5` | , 1 }, never by 0

- `set_Block()` no longer has the branch of `intBPar2` 0, which `set_par()`
  refuses

- the comments and the Doxygen say what the code does: the file comment of
  `BundleSolver.h` and the class one on the 0-th component and the bounds,
  the accuracy of bit 3 of `intTrgtMng` (`EpsU` / 1.01, never below
  `dblRelAcc` / 1.01), `dblmxDecr` and `dblmnDecr` in (0, 1] and the
  order in which `dblmnIncr` and `dblmnDecr` are clipped, `intMaxSol`,
  whose best point `get_var_solution()` writes instead of the centre,
  `intMPV2Form` on the constants of the dual master in the iterate form,
  the masks of the heuristics, the scaling of the aggregate in
  `BStrategy()`, and `GotoLambda1()` and `GotoLambda()`, whose
  `set_reference()` shifts the constants of the rows of the master

- the t heuristics 1, 3 and 4 read the Euclidean norm of z*, which their
  formulas need, whatever `intWZNorm`, which chooses the norm of the
  stopping test only, and heuristics 1 to 3 test the convexity of their
  quadratic against a threshold relative to the magnitude of its terms
  instead of the absolute 1e-16

- the alpha of heuristic 2 is the linearization error of the new
  subgradient in the stability center, as its formula needs, instead of
  that in the trial point (about 0 with an exact oracle), and the
  components not evaluated in the iteration no longer add to it the raw
  constant of their linearization in the master problem

- `BundleSolverML_test`, `zeroth_quadratic_e2e_test`, `reattach_test`,
  `cutoff_test`, `linear_constraints_test`, `easy_tminor_test`,
  `partial_dual_test`, `recovery_master_test`, `tscale_test` and the five
  `osbdo_*_test`, whose files name `GRBMILPSolver`, and `integer_test`,
  whose files name `HiGHSMILPSolver`, end with code 77, which `ctest`
  counts as a skip, in a build without that Solver, where they failed

- `test/makefile` builds every tester of `test/CMakeLists.txt`, besides
  `LSTMBlock_test` and `BundleSolverMLCheckpoint_test` when Torch is there,
  and no longer only `BundleSolverML_test`

- bit 0 of `intFrcLstSS` computes the components at the returned point
  also after `kCutOff`, as its Doxygen says, and also when a Modification
  has changed the value or the linearizations of a non-easy component since
  they were computed there (e.g., an `AlphaChanged` with a finite
  `shift()` followed by a `kCutOff` or a `kOK` at the first iteration);
  conversely, the centre that the cutoff of a trial point or the end of the
  phase 0 moves to the point just computed is not computed again. This
  changes the number of evaluations and the log of the configurations that
  have the bit, e.g., `LDCfg-stop.txt` of `LagrangianDualSolver` and those
  of the SDDP batteries of `tests/InvestmentBlock`, not their values. The
  tester is `cutoff_frc_test` of `tests/BundleSolver` in the umbrella; the
  stop "optimal at the bound" after null steps has no tester

- `BundleSolver`, `ParallelBundleSolver` and `BundleSolverML` keep in view
  all the `set_par()` and `get_*_par()` of their base, by index and by name,
  which those they redefine hid when the class is the static type of the
  call (e.g., `set_par( "intMaxIter" , 5 )` did not compile)

- a component whose `LagBFunction` has an Objective weight of its own, as
  each unit of each scenario of a recursive `LagrangianDualSolver` has the
  probability of its scenario, is no longer made easy: the master problem
  reads the Objective of the inner `Block` without that weight, and with
  `intDoEasy` 1 the recursive dual of `TSSB_EC_CO_Test_TUB.nc4` gave
  7.632e+06 for an optimum of 3.552e+06 (since SMS++ 0.9.0)

- a null step proven on part of the components needs the lower target not
  below the model at the trial point, rather than strictly above it: with
  v* = 0, as when the master problem is the stability centre after the
  recovery from its failures, the target is the model, and the null step
  was refused, which made `time_limit_test` end in kError in place of
  kStopIter

- a null step proven on part of the components needs the lower target to
  be above the model at the trial point, so that it is proven by what the
  components return: with an inexact oracle an aggregate linearization
  error sigma* < 0 within the accuracy may give a model with no descent
  (v* >= 0) that is above the target before any evaluation, and every
  iteration was a null step that left the master problem as it was; the
  backward pass of `batch-man0euvre` with the Lagrangian dual had the stage
  10 of its 6th iteration stop at 10000 iterations because of it, and now
  all the components are evaluated and a noise reduction increases t

- an exception crossing `compute()` (e.g., of a component) ends the call
  with `kError` and leaves the `BundleSolver` unlocked, and the `Block`
  read-unlocked if it was read-locked to process the `Modification`, so
  that the next `compute()` is no longer refused as called within itself

- a master Solver that fails on every item of an iteration, which the
  recovery deletes one by one down to the empty bundle, made `compute()`
  repeat the same iteration until the limit on the master failures: the
  master of the empty bundle gives d* = 0, the trial point is the
  stability centre, whose items are those that made the master fail. Now
  `compute()` stops with `kError` at the second such iteration in a row,
  whose bundle is the one the next would build. On a Benders master with
  HiGHS or MOSEK as master Solver and 8000 items it went on for 8000
  iterations, and it now stops at the 3rd; `time_limit_test` expects
  `kError` instead of `kStopIter` from its BundleSolver with no time limit

- the Doxygen of `inttSPar1` says that the soft and hard t-strategies inhibit
  the decreases of t at a null step when |v*| <= tSPar2 EpsU eps, eps the
  accuracy of the stopping test, and that the hard one also sets t by the
  sensitivity analysis of the master problem

- the Doxygen of `intBPar6` names `dblBPar5`, the only parameter it works
  with, instead of the nonexistent `dblBPar3` and `dblBPar4`, and gives its
  rules in formula with the clipping to [`intBPar4`, `intBPar3`]; that of
  `intMPStbl` points to `MasterProblemBlock::stabilization_type` instead of
  a stale line number, and `dblmnDecr` is the minimum decreasing t-factor,
  not the maximum

- the title of Frangioni and Gorgone (2014) in `BundleSolver.h` and in the
  README is the published one, "Bundle Methods for Sum-Functions with
  'Easy' Components"
- a finite cutoff given at the first `compute()` (`dblUpCutOff` for a
  concave function, `dblLwCutOff` for a convex one, say the incumbent of a
  Branch-and-Bound), with easy components, no longer makes the first
  master unbounded with no evaluation: the global lower bound row it gives
  the dual master bounds nothing when an easy component cannot be scaled
  (lambda is then fixed to 1), and the hard components with no
  linearization now keep their fictitious lower bound with easy components
  in the master; before, `compute()` returned `kUnbounded` at iteration 1,
  which `LagrangianDualSolver` turned into a false `kInfeasible`.
  `easy_tminor_test` has three more cases, with an unbounded hard
  component, with and without a cutoff

- `get_lb()` and `get_ub()` give the infinity of `Solver.h` after
  `compute()` returned `kUnbounded` or `kInfeasible` [see
  `proven_bound()`]; before, they gave the value at the stability centre,
  which with no evaluation was the opposite infinity

- the Solver of the Master Problem gets the log of `BundleSolver` also when
  `set_log()` comes before the Master Problem is built, as it does when
  the Solver is configured before its Block is set: before, it had none,
  and its `intLogVerb` printed nothing
- in integer mode the lower bound of each component
  [see `C05Function::get_global_lower_bound()`] is given to the master, as
  in the continuous one, so that the master of the cutting-plane method is
  not unbounded before the first linearization of a component; and a trial
  point where a component is +INF no longer stops the method with
  kLowPrecision as if the gap left were that of the master Solver: the
  vertical linearizations cut it away and the master is solved again

- A `C05FunctionMod` of type `GlobalPoolRemoved` with `shift()` NaN, which
  removes linearizations of a component whose value is no longer known
  anywhere, empties the bundle of that component, as one with `which()`
  empty does, and no longer leaves it with its other linearizations and an
  unknown value at the stability centre: the first finite trial point then
  became the centre whatever its value, and in the Lagrangian dual of the
  LPs of `MMCFMaxMinSolver` (the costs zeroed, the pairs frozen one level
  after the other, `intRstAlg` 2) the centre jumped far from the optimum,
  the method stopped on `kLowPrecision` (or "optimal" too high) and the
  next LP was infeasible; the other components keep their bundle

- `BundleSolver` puts exactly on a finite bound of a variable the new point
  `lambda + d` that lies within its rounding, i.e., not farther than
  `4 eps (|lambda_i| + |d_i|)` from it: a multiplier that the master
  problem put on its bound 0 came out as `2^-50`, and a `LagBFunction`
  wrote it into the Lagrangian costs of the inner `Block`

- `BundleSolver` keeps t at `dbltEmpty` while some hard component has no
  subgradient, as `dbltEmpty` says, and not only while no component has
  anything in the bundle: with a vertical linearization of one component
  and no item of others, t went back to its value, and with a nonzero
  0-th component (the right-hand sides of the rows that
  `LagrangianDualSolver` relaxes) the master moved the point by t times
  it, far from the domain of the components not yet evaluated; the
  Lagrangian dual of the PyPSA-Eur instance of `batch-pypsa` of UCBlock
  with the balance rows in the `UCBlock` never reached a point where every
  component is finite, and its master stopped on numerical difficulties;
  a master that is empty at that t is believed only if it is also empty
  with t at its value, since with the vertical linearizations of a centre
  far from the domain a small t makes it so badly scaled that its `Solver`
  may say it is empty when it is not

- `BundleSolver::integer_master()` takes a `kCutOff` of the master for a
  step only at a point that reaches the improvement cutoff: one of a
  `dblUpCutOff` given to its `Solver`, at a point that is not better than
  the centre or with no point at all, is returned as it is, rather than
  as a `kOK` with `vStar` read from that point or from a solution that is
  not there [see `MasterProblemBlock::solve_master()`], so that the
  bundle stops with `kError`; `test_integer.cpp` checks both with the
  masters of `MPBCfg-int-upcut.txt`, whose ComputeConfig is that of
  `MPBCfg-int.txt`, now in `MILPCfg-int.txt`, with a `dblUpCutOff`, and of
  `MPBCfg-int-upcut-lp.txt`, which also solves the continuous relaxation

- `ParallelBundleSolver` runs the inner loop of `BundleSolver` when at most
  one component is not "easy", as its ordered variant already did: with
  every component easy it waited forever for an evaluation that it had
  never started

- `BundleSolver` takes no global lower bound from an aggregate subgradient
  equal to 0 while the linearization errors are not computed w.r.t. the value
  at the stability centre: after a change of the 0-th component, such as the
  one that a new right-hand side of the relaxed constraints gives the
  Lagrangian dual of `LagrangianDualSolver`, the master was still the one of
  the old function, and its bound, equal to the value at the centre, made the
  next `compute()` with a finite cutoff stop at once with `kCutOff`; the
  `BendersDecompositionSolver` with a bundle master that sets the upper
  targets of Lagrangian subproblems (bit 1 of `intTrgtMng`) ended with a
  wrong optimum

- `put_State( State && )` moves what the `BundleSolverState` owns out of the
  one it is given, rather than out of a copy of it that MSVC made of the
  `dynamic_cast` to an rvalue reference, after which both deleted the same
  `State` of the components

- a `BundleSolver` that leaves its `Block` deletes its `MasterProblemBlock`
  and the `Solver` registered on it, and builds new ones for the next
  `Block`: the master was cleared and built again, and kept the `Solver` of
  the previous `Block` with its state, so that a `BundleSolver` detached and
  attached again to the same `Block` did not start as the first time (a
  branch-and-bound searched another tree), and the master of a
  `BundleSolver` was never deleted

- a `GroupModification` that changes the `Variable` of all the components
  at once is recognised only if all its `Modification` are of the same
  type, instead of whatever their type

- `get_dual_solution()` with a `SimpleConfiguration< std::vector< int > >`
  and no easy component at all asked the master for the dual solution of
  an easy component, and threw: it writes the hard ones, as with nullptr
- `BundleSolver` compares the types of the `Modification` of a
  `GroupModification` through references, and no longer through expressions
  with side effects inside `typeid`, and gives the status of an empty level
  refresh with no conditional between two enumerations
- `Heuristic4` (bits 6-7 or 8-9 of `inttSPar1` at 11) divides by
  ||g||^2 + 2 < g , d* > / t + ||z*||^2, as the reversal form of the
  poorman's quasi-Newton update asks, rather than by ||g|| in place of
  ||g||^2
- `vstr_par_idx2str()` names `vstr_C05_SPAR_Vals` without a trailing
  space, so that `vstr_par_str2idx()` takes the name back

## [0.8.0] - 2026-11-16

### Added

- `dbltEmpty`, the t of the master problem while the bundle is empty: 0,
  the default, is `dbltMinor` as before, a positive value is used as t and a
  negative one leaves t as it is
- `intXtrLife` and `intXtrOnNS`, for the items fetched from a component
  beyond the first at an evaluation (e.g., the epsilon-optimal solutions of a
  Solver with `intMaxSol` > 1): with `intXtrLife` > 0 they are removed after
  that many steps with a zero multiplier rather than `intBPar1`, and with
  `intXtrOnNS` = 1 they are fetched only after a null step; both 0 by
  default, which leaves the algorithm as it is

### Changed

- with `intMLFeatures` = 1 the network of `BundleSolverML` gives the factor
  tau by which t changes, the new t being tau t, rather than the fraction
  of the estimate of the gap, t = tau ( Sigma* + D_t*( z* ) ) / || z* ||^2,
  which bounded t from below by tau t* / 2 whatever the network said and
  grew with Sigma*, which the steps of a large t make grow, so that t
  could only grow up to `dbltMaior`; the last feature is || z* || relative
  to the norm of the first subgradient rather than the latter, which is not
  dimensionless; weights trained with the former do not apply
- `intMLFeatures` of `BundleSolverML` is 1 by default, the dimensionless
  features, with which on MMCF the network takes as many iterations as the
  rule of `BundleSolver`, against more than twice as many with the scaled
  ones (0, the former default); with 1 the last layer of the network starts
  null, so that tau = 1 and t is left as it is until the network has learnt
  otherwise, rather than random, which gave a tau far from 1 on every input
  and hence a t decreasing or increasing geometrically from the first
  iteration; changing `intMLFeatures` rebuilds the network, as
  `intMLModel` and `intMLHidden` do; the log of `Heuristic()` also prints
  the cosine of the step
- `BundleSolver::concerned_by()` is `eModAbst`: the physical Modification
  of the Block, which the BundleSolver has no use for, no longer reach it

- the fictitious bound v^k >= 0 of an empty hard component (no diagonal
  item and no lower bound of its own) is not set when the master has a
  finite global lower bound, which keeps it bounded with the component left
  free (the model is then the bound alone); the bounds are kept in step by
  `sync_fictitious_LB()`, also when the cutoff is taken out of the global
  lower bound and when an item is deleted
- the global lower bound is given to the primal master as well, when there
  are no easy components, and v* of a component with the fictitious bound
  is +INF, the master giving it the value of the bound rather than of a
  model, now that the master with all the components empty is solved by its
  Solver
- `mp_recovery_test` and `time_limit_test` have their master problems fail
  only with a nonempty bundle, a Solver of the master being expected to
  solve the master with no cut, and the BundleSolver of `time_limit_test`
  with no time limit stops at `intMaxIter` 10

### Fixed

- the tester uses `smspp_terminate()` of the core, with which it aborts with
  a message when `std::terminate()` is called with no exception, e.g., by the
  destructor of a `std::thread` that can still be joined, where rethrowing
  the null exception crashed

- `ParallelBundleSolver.h` is installed, which the installed module
  `smspp.bundlesolver` includes and which the library always builds

- the installed module `smspp.bundlesolver` could not be imported, since its
  package gave the interface of the module the target of the library by its
  name in the build tree, which an installed package does not have

- a change of the coefficients of the linear part (the 0-th component) left
  the global lower bound, that of `box_lower_bound()` and the level target
  where they were, although the minimum may have moved anywhere

## [0.7.0] - 2026-11-03

### Added

- the stabilization `kNone` (`intMPStbl` 3), the cutting-plane method of
  Kelley on the primal master problem, with continuous and with integer
  Variable (`intIntVars` 1, the cutting-plane master from the start): t has
  no effect, the stopping test is the gap between the centre and the master,
  and an unbounded master stops the method with `kError` rather than
  emptying the bundle; `trust_region_radius()`, t under the trust region and
  infinite under `kNone`, is what the step is measured against in the noise
  reduction and in the counter of the serious steps

- the weight of the Objective of a `Block` [see
  `Block::set_objective_weight()`]: the value, bounds, Lipschitz constant and
  linearizations of each component are multiplied by the weight of the
  Objective of its sub-Block, and the cutoffs given to it divided, in
  `BundleSolver`, `ParallelBundleSolver` and `BundleSolverML`; a component with
  a weight is not easy, since the master would have to multiply by it both the
  Objective of the inner Block and its coupling with the multipliers

- `dblIntFeasTol`, the integrality tolerance that the `BundleSolver` gives to
  the Solver of the master with integer `Variable` [see `intIntVars`], 0 by
  default, i.e., the smallest that the Solver allows; `BSPar-int-prox.txt`
  and `BSCfg-int-prox.txt` solve the instances of `integer_test` with only
  binary `Variable` with the proximal stabilization, whose master is then a
  mixed-integer linear program that HiGHS solves

- the makefiles build the C++20 module `smspp.bundlesolver` when `SMSppMOD`
  is not empty (e.g., `make SMSppMOD=1`), with clang++ 16 or later [see
  `lib/makefile-mod` of SMS++]

- the primal master problem hosts the Block, when its coordinates are all
  ColVariable of the Block itself and the Block has Constraint other than the
  box [see `MasterProblemBlock::set_hosted_Block()`]: the Solver of the master
  then has these Constraint as they are, of any type it can read (e.g., a
  `FRowConstraint` with a `DQuadFunction`) and possibly on Variable of the
  Block that are not coordinates, the feasible set being the projection of
  the one of the Block, and their Modification reach it directly. A point
  the master has not written is checked on each `RowConstraint` of the Block,
  with the other Variable at the value of the last master; the dual master
  keeps the linear rows. `linear_constraints_test` also adds a ball and a
  Variable that is no coordinate, for the BundleSolver with the primal master

- linear `Constraint` in the Block: a `FRowConstraint` with a
  `LinearFunction` of the `ColVariable` that the components have, which the
  master problem has as rows (the primal one) or as multipliers in the
  aggregate (the dual one, also with easy components). What is minimized is
  the function plus the indicator of the set they define, i.e., a point out
  of the set has value + INF while the linearizations of the components there
  are kept, so that a starting point out of it is left at the first serious
  step; the points of the master problem are in it by construction, and the
  others are checked within 1e-9 relative. The first master is solved with
  the empty components given their fictitious bound, rather than skipped, and
  an empty master is the set being empty, or under the trust region being out
  of reach, which enlarges the region as the vertical linearizations do. Any
  Modification of them (sides, coefficients, a row added, removed, relaxed or
  enforced) has them read again once the Variable have changed, and given
  anew to the master problem, the values at the stability centre and at the
  trial point being then computed again, since the indicator may have changed
  there

- a lower bound that needs no test on z*: at each master problem of the
  proximal method or of the trust region, the model at the trial point minus
  the Hölder term sum_i | s_i | max | Lambda_i - y*_i | over the bounds of
  the variables, s being the subgradient of the model plus the indicator of
  the box that the master gives (`box_lower_bound()`). It is finite when
  every variable with s_i != 0 has finite bounds, the largest one is kept as
  the global bound, and `IsOptimal()` stops when the value at the centre is
  within the accuracy of it, whatever `dblNZEps` is

- `intMLModel` and `intMLHidden` of `BundleSolverML`: the recurrent core of
  the network (0 = none, the feed-forward network, 1 = RNN, 2 = GRU, 3 =
  LSTM) and its hidden size, so that the cores already in `Net` can be
  chosen from the configuration; changing either rebuilds the network,
  seeded with `intMLSeed` if that is >= 0, so that the initial weights do
  not depend on the order in which the parameters are set. The state of the
  core is cleared at the beginning of each `compute()`, and `Backward()`
  replays the recorded iterations of a recurrent core in their order, with
  the gradient truncated at each window [see `intMLWindow`]

- `intMLLoss` and `intMLFeatures` of `BundleSolverML`, whose defaults 0 keep
  the loss and the features it had. With `intMLLoss` = 1 each prediction of
  t is paired with the step it has produced, and the loss is the mean of
  c log t, c being the cosine of the angle between the new subgradient and
  the step, which decreases t where the step went too far and increases it
  where it did not go far enough, whatever the sign of the function. With
  `intMLFeatures` = 1 the features are dimensionless (the values of the
  function relative to its value at the center, the step-size through the
  decrease the model predicts, the norms through their ratios), and the
  network gives the fraction tau of the current estimate of the gap that
  the decrease predicted by the model has to be, t = tau ( Sigma* +
  D_t*( z* ) ) / || z* ||^2, rather than t itself, so that one network
  applies to instances of different size and scale; weights trained with
  the other features do not apply

- the heuristic of t 5, selected by the bit 10 of `inttSPar1` both after a
  serious and after a null step: t is multiplied by exp( - beta c ), c being
  the cosine of the angle between the new subgradient and the step from the
  stability center to the trial point, and beta the new `dbltSPar4` (0.3 by
  default), so that t increases when the step was too short and decreases
  when it was too long

- the C++20 module `smspp.bundlesolver` (`src/BundleSolver.cppm`), which
  exports every name that the headers declare at namespace scope and
  re-exports `smspp.milpsolver`, so that a source file can write `import
  smspp.bundlesolver;` in place of the `#include` of the headers; it is
  built with the CMake option `SMSpp_BUILD_MODULE`, as the target
  `SMS++::BundleSolver_module`. The headers of `BundleSolverML`, which needs
  Torch, are not in it

### Changed

- the README leaves the channels that distribute SMS++ to the
  installation guide of the wiki (Installing-SMS++), keeping the names
  of the packages of the module

- with integer `Variable` the stabilized master, proximal or with the trust
  region, is solved only until its Solver finds a point that the model says
  is better than the centre by more than `max_error()`, which is then the
  trial point [see `MasterProblemBlock::set_improvement_cutoff()`]: it is
  solved to optimality only when the centre is optimal in its region, and
  the cutting-plane master, whose value is the lower bound, always

- the pipeline builds the module also with its makefiles, after CMake, and
  runs on a change of the makefiles too [see `ci/makefile` of the umbrella]

- `SMSpp_BUILD_MODULE` no longer stops the configuration when the C++20
  module cannot be built, i.e., with a CMake older than 3.28, a generator
  other than Ninja or Visual Studio, a compiler other than Clang 16 (with
  `clang-scan-deps`) or MSVC 19.34, or a module it imports that is not
  there: the option is turned off with a warning that says why, and the
  build goes on with the headers [see `cmake/CheckModule.cmake` of SMS++]

- with integer Variable and a stability centre, the hard components are no
  longer all evaluated at each trial point: the evaluation stops at the first
  linearization above the value the master gives its component at the point,
  which cuts the point away and makes the step a null one, as in the
  continuous method `dblMinNrEvls` and `dblIncrCost` telling whether to go on
  all the same (with `dblMinNrEvls` -1 every component is evaluated, as
  before); the serious step still needs F lower than at the centre, hence
  every component. The conditions for the master to change are in
  `MP_changes()`, which the `ParallelBundleSolver` uses too, and whose row of
  `BSPar-int.txt` takes the evaluations in the sequential order
  (`intParFrm` 3) to follow the path of the `BundleSolver`

- the cutoff that is the global lower bound of the master is no longer called
  a conditional bound (`f_cutoff_LB`, formerly `f_cond_LB`), the conditional
  bound being the one of `Block::get_valid_lower_bound()`; the bound that
  z* = 0 gives is that of the last iteration because the upper bound of a
  Lagrangian function is the value of the primal solution of that iteration,
  as the comment now says

- the bits of `intDoEasy` are renumbered with no gap, bit 1 being free
  since its use was dropped: +1 the easy components, +2 (formerly +8) their
  reduced costs, +4 together with +2 (formerly +12) also the dual values of
  their rows, +8 (formerly +16) no size Variable, +16 (formerly +32) the
  sized copies; a configuration written for the old bits has to be
  translated (e.g., 13 is now 7, 45 is now 23)

- the prediction of `BundleSolverML` no longer builds an autograd graph

### Fixed

- on Windows, the executables that copy their DLLs next to themselves
  are linked one at a time (a job pool of Ninja), since two copies of the
  same DLL into one directory collided (e.g., with the clang++ of MSYS2)

- with the compilers of MinGW (MSYS2) the target asks whoever links it
  for the symbol that forces the module in, as with MSVC and on macOS:
  the linker imports a DLL only for the symbols asked for, so that a
  program that used none had the module left out and its classes
  missing from the factory

- `cmake/FindCPLEX.cmake` and `cmake/FindGUROBI.cmake` keep the version of a
  found library in the cache, with the include directory it is read from, and
  read it again when that directory changes: the check of the cache wanted
  the version, which was not cached, so that every configure searched the
  library again

- `cmake/FindCPLEX.cmake` and `cmake/FindGUROBI.cmake` drop the cached paths
  of CPLEX and Gurobi when one of them does not exist any more (e.g., in a
  build directory configured once outside and once inside a container, or
  after an upgrade), so that all of them are searched again; the stale
  include directory was kept, since `find_path()` does not search a cached
  one again, and the configuration stopped on reading the version from a
  header that is not there

- `cmake/FindGUROBI.cmake` (`cmake/FindCPLEX.cmake` on Windows) searches the
  include directory again whenever it takes the library from the directory of
  the version it finds, so that both come from the same version

- with the trust region, as long as no point of the domain is known each
  master problem starts from `dbltMinor` and t comes back afterwards, but
  what came back was the `dbltMinor` an empty bundle had already brought t
  down to, so that the method went on from there whatever `dbltInit` was;
  the t an empty bundle puts aside is now held by a NaN rather than by
  `Inf< double >()`, which t may be (`dbltMaior` and `dbltInit` infinite),
  and `FormLambda1()` does not scale the step of the trust region, nor one
  whose t is infinite, which gave NaN with an infinite t

- a change of the linear `Constraint` drops the global lower bound, as it
  does the level target: a larger set may have a lower minimum, and with
  the level stabilization the stale bound, above the new minimum, kept
  the level gap from closing [see `linear_constraints_test`]

- with the level stabilization the initial probe, which is a proximal
  master, gives the lower bound of its aggregate as the other masters do:
  at a stability centre that is already optimal the probe predicts no
  decrease, the level goes to the centre, and its master, with no
  multiplier on the level row, ran out of restarts

- with the level stabilization and a cutoff, a master problem with no
  usable aggregate first removes the cutoff as its global lower bound,
  as any other failing master does, and only then restarts the level:
  with the stability centre within the accuracy of the cutoff, the
  restarts ran out and `compute()` returned `kLowPrecision` rather than
  `kCutOff` [see `cutoff_test`]

- the makefiles of the tests and of the tools build also with g++: they
  take the option that stops at the first error and the one of the
  debugging information, which clang++ and g++ spell differently
  (`-ferror-limit=1` and `-glldb` against `-fmax-errors=1` and `-ggdb`),
  from `SMSppSWERR` and `SMSppSWDBG` of `lib/makefile-OS` of SMS++

- with `intIntVars` 1 the `ParallelBundleSolver` evaluates the components
  on its threads: the method with integer Variable evaluated them in a loop
  of its own, which no derived class redefines, and now does it by
  `InnerLoop()` with the new argument `all`, which evaluates every hard
  component collecting the linearizations with no stop on a serious or null
  step; with `all` the `ParallelBundleSolver` consumes the evaluations in
  the order of the sequential version, hence it takes the same iterations.
  `integer_test` has several polyhedral components, and the
  `ParallelBundleSolver` as a second Solver of `BSPar-int.txt`

- the tests are registered with ctest also in a fresh build of the
  umbrella, where `include(CTest)` was commented out and the tests were
  built but never run

- a master Solver that fails on the master itself, rather than on the
  bundle, made `compute()` run until `intMaxIter`: the recovery deleted an
  item, the master was solved without it, and the new trial point gave the
  item back. This happens, e.g., with an active-set QP Solver that stops at
  its iteration limit where it cannot tell that the master is empty. Now
  `compute()` stops with `kError` once the master has failed in more
  iterations since the last serious step than the items the bundle can hold

- a true global lower bound [see `set_valid_lower_bound()`] within the
  accuracy of the value at the centre now stops `compute()` with `kOK`, and
  `get_lb()` / `get_ub()` give the largest of it and of the bound found by
  the algorithm, while the latter used to hide the former as soon as it was
  finite, however worse

- a serious step accepted a point worse than the stability centre when some
  hard component had no item in the bundle: the targets were then infinite,
  which is right when the value at the centre is not known yet, but the
  recovery from failures of the master problem can empty the bundle in the
  middle of a call. On a two-stage stochastic unit commitment the
  Lagrangian Dual moved its centre from 3.81e9 to -3.78e12 and stopped
  there; the upper target is now the value at the centre whenever this is
  known, so that only an improving step is serious

- the recovery from a numerical failure of the master problem declared it
  unrecoverable as soon as the bundle had only items of the current
  iteration (the new linearizations and the aggregated ones, not removable
  until the next one), as at the first master of a call or right after a
  serious step: these are now removed as well, the model without them being
  still a model of the function, and only an empty bundle, whose master is
  the stability centre itself, is left. On `pHydro_18` of plan4res the
  Lagrangian Dual ended in `kError` at the 149-th iteration, its master
  failing on GUROBI's dual simplex right after a serious step

- the time limit (`dblMaxTime`) did not hold while the master problem was
  failing: the recovery, which removes an item from the bundle and solves
  the master again until it works or the bundle is empty, did not look at
  the time, and gave the master Solver the time left even when this was
  negative, which GUROBI refuses, keeping its previous limit. On an AC unit
  commitment over 24 hours the Lagrangian Dual stopped at 600 seconds went
  on for 200 more in the recovery and ended in `kError`; it now stops with
  `kStopTime` as soon as the time is up, and the time left that the master
  Solver and the components are given is never below zero

- `NeedsG1()` did not ask for the new subgradient when the heuristic of t 4
  is used after a serious step only, as it compared the bits 6 and 7 of
  `inttSPar1` with 172 rather than with 192: the heuristic then read a G1
  that had not been computed

- the scalar product < g , d* > of the new subgradient and the direction
  that the heuristics of t 2 and 3 use (`inttSPar1`) and that
  `BundleSolverML` takes as a feature, which was z* d* plus the product of
  each new subgradient with the stability center rather than with d*

## [0.6.0] - 2026-10-09

### Added

- the master problem can be stabilized by a level instead of a proximal term
  (`intMPStbl` 1, pure level) or by both (`intMPStbl` 2, doubly
  stabilized): the level is the value at the stability centre minus an
  expected decrease Delta, which is ( 1 - `dblLStabM` ) times the gap to a
  reliable lower bound when there is one, and is shortened by `dblLStabM`
  after the null steps that `intMnNSC` allows; with no reliable lower bound
  Delta is seeded by a proximal probe of the master (or is `dblLStabDlt`
  times the value at the centre), in pure level it is enlarged by
  `dblLStabIncr` after the serious steps that `intMnSSC` allows, provided
  that the last one has decreased the function by at least Delta /
  `dblLStabIncr` and that the model error at the step, relative to the
  model value, is at most `dblLStabSmall`, and it is enlarged by
  `dblLStabIncr` squared when small serious and null steps alternate; an
  empty level set is a lower bound, and in the doubly stabilized mode each
  serious step multiplies t by one plus the multiplier of the level row;
  with the primal master in the displacement form, a gap closed by empty
  levels whose aggregate certificate is not yet within the tolerance
  restarts the target from the scale-based Delta at most once per centre

- the non-easy components can be aggregated before the master problem sees
  them (`dblCmpAggr`): with 0 every component is a component of the master
  problem, with 1 all of them are summed into one, and with x in between
  there are round( 1 / x ) groups of about the same size, each a
  `C05SumFunction` that is computed by computing all its members and whose
  linearizations are the sums of theirs; `intCmpAggrRule` says how the
  components are assigned to the groups (at random with the seed
  `intCmpAggrSeed`, by scale, by similar or by spread supports), so that
  the same configuration gives the same groups, and fewer components give a
  smaller master problem and a coarser model; each group draws the
  combinations of linearizations it hands out with `intCmpAggrSeed` told
  apart by its position, and takes the threads it spends on its members
  from the pool of the parallel solver driving it [see
  `C05SumFunction::set_member_runner()`], evaluating one of them in the
  thread that waits for the others

- the 0-th component of the sum-function may be a separable quadratic one,
  b . x + ( 1 / 2 ) sum_j rho_j x_j^2 written as a `DQuadFunction` (what a
  regularised risk has in front of the sum), besides a linear one: the
  master problem carries it in its stabilization [see
  `MasterProblemBlock::set_zeroth_quadratic()`], the gradient of the
  component being b_j + rho_j x_j, and it need not span all the Variable; a
  linear one, also after a quadratic one in the master that is recycled
  across Block [see `CreateMPB()`], leaves the master with no quadratic
  term

- bit 4 (+16) of `intDoEasy`: the dual master problem does not scale the
  easy components by a size Variable, i.e., the mass lambda of the lower
  model is fixed to 1 and the global lower bound has no effect there, which
  gives a master that may be cheaper to solve; without it every easy
  component whose inner Block owns or takes a size Variable is scaled [see
  `MasterProblemBlock::use_easy_size_variables()`]. It is read when the
  Block is set, as which components are easy

- bit 5 (+32) of `intDoEasy`: an easy component whose inner Block neither
  owns nor takes a size Variable is scaled through a sized copy of its
  inner Block that the master has in its place [see
  `MasterProblemBlock::use_easy_mirrors()`]; off by default, so that such a
  component is not scaled and lambda stays fixed to 1, and of no effect
  with bit 4

- `BundleSolverML` listens to `intMaxThread`: at the beginning of each
  `compute()` the number of threads of Torch is set to max( 1 ,
  intMaxThread ), hence to one with the default 0, so that the predictions of
  the network, and with them the whole trajectory, are the same from a run to
  the next; with more threads the order of the floating-point sums may
  change them

- the trust region (intMPStbl == 4) without integer Variable, i.e., the
  stabilized cutting-plane method with the box || x - x_bar ||_inf <= t,
  whose master is linear: D*_t( z* ) is t || z* ||_1, the heuristic t
  is not used and t only changes by the significant increases and
  decreases, a serious step counting only if d* reaches the side of the
  box. As long as no point of the domain is known each master starts from
  tMinor and the box is enlarged only as much as the vertical
  linearizations ask, which keeps the point close to the centre; the
  master solved once without it tells an empty domain from a far one, and
  vertical linearizations are never deleted; with every component easy the
  master, which is then the problem itself, is solved without the box, so
  that a side of the box is not taken for an optimum

- `BundleSolver` listens to `dblUpCutOff` and `dblLwCutOff` of `Solver`:
  in the concave case it stops as soon as the best value found is at least
  `dblUpCutOff`, or as soon as the bound of the model certifies that the
  optimal value is at most `dblLwCutOff`, and vice versa in the convex case,
  returning `kCutOff`; with the default (infinite) cutoffs nothing changes.
  With the dual master, the cutoff that a point reaches (`dblUpCutOff` in
  the concave case, `dblLwCutOff` in the convex one) is also the global
  lower bound of the master, when it is above the true one, as whoever set
  it does not care where the optimum is beyond it: in a Branch-and-Bound,
  the incumbent stabilizes the dual of the node. The cutoff is not a
  bound: what the master proves is recorded as a global bound, and
  reported by `get_lb()` / `get_ub()`, only if it is above the cutoff, the
  level target is never put beyond it, and an optimality test passed with
  the value at the stability centre within the accuracy of the cutoff ends
  with `kCutOff` rather than `kOK`; a master that fails with the bound is
  solved again without it, which then stays out until `compute()` returns

- a component that gains an "active" Variable the master already has, e.g.,
  a `LagBFunction` given the dual pair of a multiplier that other
  components also have, keeps the master right: a hard component is reset,
  so that its cuts are reloaded from its global pool through the new
  local-to-global map, which gives them their coefficient on that
  coordinate, and an easy one gets its terms in the coupling row of the
  coordinate [see `MasterProblemBlock::add_easy_coupling()`], with the
  local index the Variable has at the end of the batch; if the coordinate
  is nonzero in the stability centre, the value of the component there is
  declared unknown, as for a removal

- a component that gains an "active" Variable no longer needs the master
  problem to be built anew: for each cut in the bundle,
  `process_outstanding_Modification()` asks the component that owns it,
  with the local indices of that component, for its coefficients on the
  new coordinates alone, which strong quasi-additivity makes valid, and
  gives them to `MasterProblemBlock::add_vars()` indexed by bundle slot. A
  coordinate is born at zero in the stability centre as in the point of
  every cut, hence nothing of the algorithm is reset. The `BlockModAD` of a
  dynamic Variable or Constraint added to the Block is dropped, since the
  change of the components reaches the Solver as a `FunctionModVars`

- `intIntVars`: with 1 the integer Variable of the C05Function are kept
  integer, i.e., what is minimized is the function over the integer points of
  its domain, by the stabilized cutting-plane method of van Ackooij, Frangioni
  and de Oliveira (Comput. Optim. Appl. 65, 2016): a proximal (mixed-integer
  quadratic) or trust-region (mixed-integer linear) master, and the master
  without stabilization, whose bound is a global lower bound, when the
  stabilized one sees nothing better than the stability centre even after its
  region has been enlarged by degrees: with the proximal term t is multiplied
  by `dblmxIncr` up to `dbltMaior`, with the trust region the region grows by
  the fraction `dblIntRad` of the whole one, every Variable with a finite box
  moving by that fraction of its width and the others by t, until after ceil( 1
  / `dblIntRad` ) enlargements it is the whole one, as in the stabilized
  Benders' method of Baena, Castro and Frangioni (Manag. Sci. 66, 2020); with
  the trust region the binary Variable, the integer ones with box [ 0 , 1 ],
  get in place of it the local branching constraint [see
  `MasterProblemBlock::set_local_branching()`], whose radius is the same
  fraction of their number, and a region in which the centre is optimal is
  excluded with the reverse constraint whenever the trust region has not
  restricted the other Variable while exploring it; `integer_test` has
  instances with all, half and a third of the Variable binary. The method is
  run by the main loop of `compute()` itself, which calls
  `integer_direction()`, `integer_trial_point()` and `integer_step()` where the
  continuous method calls `FormD()`, `continuous_trial_point()` and
  `continuous_step()`; with the level (`intMPStbl` 1) it is the level method of
  the same paper, whose levels follow its rule (19) with `dblLStabM` and which
  solves the cutting-plane master each time a level set is empty, whose bound
  is exact (the hybrid variant of the paper) [see `integer_level_direction()`];
  the default 0 keeps the continuous relaxation that was always minimized. The
  test `integer_test` compares it with the same problem written out as one
  mixed-integer program

- `vstrNoEasy`, the classname() of the components that must never be
  treated as easy, in addition to those whose index is in `vintNoEasy`: the
  class of a component is that of the first nested Block of its
  `C05Function` (the inner Block of a `LagBFunction`), or that of the
  `C05Function` itself if it is a Block with no nested Block, so that a
  configuration names the hard components of any instance without knowing
  their position; which components are easy is a concept of this Solver

- the tests of this directory and of the OSBDO examples carry the label of the
  module, so that the pipeline, which selects with `ctest -L <module>`, runs
  them: they were built and never run

- `test/osbdo`, the four examples of OSBDO (multicommodity flow, supply chain,
  intersection of convex sets and federated learning) solved by `BundleSolver`
  in the same form, the agents as `BendersBFunction` or `LogisticFunction` and
  the coupling as an easy `LagBFunction`, each on an instance out of a verbatim
  copy of the generator of OSBDO and checked against a reference value, the
  whole problem as one LP or QP where there is one

### Changed

- a change of the linear part of a component no longer throws away the rows
  the master problem holds for it: a `C05FunctionModLin` moves every
  linearization by the same delta and leaves the constant of each of them
  where it is, hence the deltas that reach the solver between two solves of
  the master are summed, one dense vector per component, and handed to
  `MasterProblemBlock::shift_cuts()` in one call, together with the
  reference `f_k( x_bar )`, which moves by `delta . x_bar`; a component that
  is being reset anyway, an easy one, or a delta that speaks of a `Variable`
  this solver does not know, all fall back to asking the component again.
  The values of the sequence of re-optimizations of the facility location do
  not move in any of the four forms of the master problem, primal or dual by
  iterate or displacement

- the noise reduction has a global memory: it sets t to dblmxIncr times the
  largest among t and the values it has set since the last serious step,
  and it stops the solver when that value is already dbltMaior, so that the
  decreases of t in a sequence of null steps can no longer undo it and let
  it happen forever; the two noise reductions, before the stopping test and
  after an evaluation that gives neither a serious nor a null step, are one
  method

- the makefile asks for `-O3 -DNDEBUG` and nothing else, the macro of the
  patch for `boost::any` on macOS having no reason to be there since there is
  no `boost::any` left in the core

- whoever links the module keeps it: the classes of a module register
  themselves in the factory from a static initialiser, and a linker that
  drops what looks unused takes the registration away with it, so the target
  now tells whoever links it to keep the symbol that forces the module in,
  and on ELF, where naming the symbol is not enough, the library as a whole

- the master of the tests asks Gurobi for its least numerical care and not
  for none of it, and declares the residual zero on the scale of the model:
  the extra care is paid at every one of the thousands of solves of a run

- the tests of the ML variant link `SMS++::BundleSolverML`, which is where
  `BundleSolverML` now lives

- the configuration that is installed no longer looks for NDOSolver/FiOracle,
  which the library does not link any more

- the three places where the parallel loop names a failing component write
  the log at the same verbosity, and the log says which status the component
  that stopped the loop returned, a stop with no reason having left whoever
  read it to guess among the components

- `ParallelBundleSolver` keeps its threads alive and wakes up when an
  evaluation ends, rather than starting and joining a thread per component at
  every iteration, and never lets a thread wait on one that has already
  finished

- the master problem is a `MasterProblemBlock`, i.e., a Block of the model
  solved by whichever Solver is attached to it, in place of the `MPSolver`
  hierarchy of the previous versions: what the bundle asks of it is said
  through the abstract representation and the Modification, so that the
  master is built, solved and changed as any other Block, and the parameters
  that only the old hierarchy understood are refused where they no longer
  mean anything. With the MPSolver hierarchy go the NDOSolver/FiOracle
  submodule and the Osi and Clp requirements: a BundleSolver needs the core
  library and MILPSolver, and the Solver of the master is the one the
  BlockSolverConfig that `strMPBSolverCfg` points at attaches

- the Modification that `MasterProblemBlock` issues in a loop travel in one
  channel: the shift of the constant of every cut at a move of the reference
  [see `set_reference()`], the refresh of the box, the linear part of the
  0-th component and the quadratic term of every z at a change of t. A
  Solver able to write a whole set of coefficients, or of sides, in one
  operation then does that instead of one call per cut, per variable or per
  coupling row

- the fifth loop of `process_outstanding_Modification()` asks whether any of
  the Variable a Modification speaks of is still "active" in the component it
  comes from, that component being reloaded from its global pool whatever has
  changed. It used to actualise the names against the first component, "which
  is fairly taken as a representative since all the C05Function have the same
  active Variable", into a range that nothing read: an assumption that no
  longer holds when the Lambda is sparse, in sixty lines whose only effect
  was to decide whether the component is reloaded at all

- BundleSolverML is a library of its own, SMS++::BundleSolverML: Torch is
  some hundreds of megabytes of shared objects, and a program linking
  BundleSolver paid the loading of every one of them at each start, 0.2 s per
  process on our machines, whether or not the ML variant was ever used.
  Whoever wants that variant links the new library, which brings BundleSolver
  along with it

### Fixed

- the global lower bound of the dual master, which is in the frame of the
  stability centre, is translated again whenever the centre moves, rather
  than only when the bound changes: once the multiplier of its row is free
  in the Solver of the master [see `MasterProblemBlock::set_global_LB()`],
  a translation made with a centre where the function was lower cuts off
  the optimum

- with an empty bundle and t at `dbltMinor` the master is solved again with
  the previous t before a verdict of the easy components is trusted: the
  master of a Bundle with easy components and t at `dbltMinor` is badly
  scaled, and a master Solver may declare it empty or unbounded when it is
  not (the first master of a Lagrangian dual of a unit commitment instance,
  whose objective was only 1e-10 times the squared norm of z, was declared
  unbounded by Gurobi with FeasibilityTol 1e-8, and the dual reported
  unbounded)

- `has_dual_solution()` answers false when a Modification of a component
  has taken away from its global pool, before the next `compute()`, a
  linearization of the bundle with a nonzero multiplier, since the dual
  solution is made with it, and when no linearization of a component has a
  nonzero multiplier, as a master problem that failed leaves them, since
  there is then no combination to give

- the global lower bound that a null aggregate subgradient certifies is
  `UpFiLmb + min( v^* , 0 )`: with an inexact oracle (or by rounding) the
  linearization errors may be negative and `v^*` positive, and then
  `UpFiLmb + v^*` is above the function at the current point; a Lagrangian
  Dual over inexact components reported it as the upper bound of the dual,
  below the lower one. The stop that the null subgradient certifies is the
  same as before

- `FormD()` takes an empty or unbounded master problem that the easy
  components could explain (an empty region of theirs, or a direction of
  negative cost the coupling term does not see) as their answer only at the
  first master solved after they changed, or without stabilization: since
  neither depends on the stability centre or on the bundle, with a proximal,
  trust-region or level master any later one is a numerical error in
  disguise, and so is one that follows a failure of the master Solver in the
  same call. With easy components, a master that Gurobi called unbounded
  after failing on numerical difficulties made the Lagrangian dual of
  pHydro_4 report the problem infeasible, and an empty easy region was taken
  for a numerical error; with the level, whose pure master cannot be
  unbounded, an empty easy region that the relaxation of the level cannot
  fix is reported as infeasible rather than as an error or a low precision

- `IsOptimal()` no longer certifies a point with an empty bundle when t was
  at tMinor already, so that Prevt had not been set

- a BundleSolver detached from a Block and attached to another one, or to
  the same one again, gives the linear part of the 0-th component to its
  new master problem: the flag telling that the master already had it
  survived the change of Block, so that the new master was left without
  it, which gave wrong directions and a wrong bound; a
  `LagrangianDualSolver` moved to another Block, which carries its inner
  Solver along, ended its next `compute()` for an inexact oracle

- `intDoEasy` keeps all its bits: it was stored in a `bool`, so that the
  dual values and reduced costs of the easy components (bits 4 and 8) were
  never kept and `get_var_solution()` always refused to give them; also,
  setting it after the Block, as a BlockSolverConfig does, now decides
  whether those of the next solves of the master are kept

- the aggregate subgradient `G1` has one entry per Variable rather than one
  per component: it was sized with the number of components, so that with
  the sparse Lambda the sum of the subgradients wrote past its end and
  corrupted the heap whenever it is needed, which with `BundleSolverML`
  (whose `NeedsG1()` is always true) is always; with the dense Lambda it
  was only truncated, and its norm, a feature of the network, was wrong

- a Variable removed from a component and given back to it in the same
  batch stays in the master: its global index was still queued for removal
  although its reference count was positive again, so that the
  local-to-global map pointed to another Variable ("duplicate global
  Variable in a component", or a corrupted heap)

- an easy component that loses a coordinate added in the same batch, not
  yet in the master, no longer asks the master to drop its terms from a
  coupling row that does not exist; and the local-to-global maps of the easy
  components are given to the master also when a component has only gained
  a coordinate it already had

- a stability centre already beyond the conditional lower bound, as left by
  a previous call that stopped there as unbounded, is reported unbounded
  rather than optimal when nothing has changed in between: the test of the
  conditional bound came after that of optimality, which with exact easy
  components fires at the first iteration

- removing coordinates while the algorithm runs works, the master
  shrinking through `MasterProblemBlock::remove_vars()`: the `BlockModAD` of
  a removal is dropped as that of an addition, the components reporting the
  change themselves; in the dense path the removed coordinates leave
  `LamVcblr`, which kept pointers to destroyed Variable, and when one of
  them is nonzero at the stability center the values there are declared
  unknown, the function after the removal being the one before with that
  coordinate at zero, so that the next finite evaluation becomes the center
  (the bundle stopped at a wrong value); in the sparse path the linear part
  losing a Variable is handled through `Lambda2Idx`, and a Variable added
  and removed in the same batch is no longer passed to the master, which
  never had it

- a `FunctionModVars` coming from a Function that is not a component, the
  linear part being one, no longer reads the arrays that hold one entry per
  component with the index `Inf< Index >()` that
  `get_index_of_component()` returns for it: it happened in
  `process_outstanding_Modification()`, both where the values of the
  components are refreshed and where the local-to-global map of a sparse
  Lambda is extended, and either one was a segmentation fault. The linear
  part is marked out of date instead, so that the master receives its
  coefficients on the new coordinates

- `BundleSolver::get_var_solution()` read `IsEasy`, which is empty when no
  component is easy, up to the number of components, hence out of its range
  whenever the Configuration of the solution (e.g., a `GetInnerVarSolConfig`
  of the `LagrangianDualSolver`) asked for the easy components of a problem
  without any; it now finds nothing to give, and an index given explicitly
  is rejected as that of a component that is not easy

- on macOS a program linking the module lost the classes the module
  registers in the factories when the linker dropped the library, as it
  does under `-dead_strip_dylibs`, which conda sets: the target now asks the
  linker for the symbol that forces the module in (`-u`), which ld64,
  unlike the ELF linker, counts as a use of the library

- a problem whose components are all easy is solved instead of being refused:
  the master problem then carries the exact model of each of them, hence it is
  the problem itself once the proximal term is out of the way, and one solve of
  it gives the answer. `t` is therefore taken to its maximum, not to its
  minimum as it is while the bundle of a hard component is empty: with a finite
  `t` the master is the stabilized problem and not the problem, and on one of
  the PyPSA networks it gave a dual value of 3.1e9 against the 2.4e11 of the
  reference. The rule that
  collapses t while the bundle is empty, the error raised when no component is
  found to evaluate and the norm of the aggregate, which is divided by a mass
  that is then zero, all apply to the components that are hard and are skipped
  when there is none

- the combination of linearizations given back to a component when its
  bundle is full is divided by the mass its diagonal rows carry, lambda
  minus the share of its individual lower bound, rather than by 1 - r, so
  that it is a convex combination also with a level row or an individual
  lower bound; with all the mass on the lower bounds the item is replaced
  without any aggregation

- a full bundle frees an item in base that is a vertical row only when fewer
  than two diagonal ones are in base, the aggregate being made of the
  diagonal rows alone and the multiplier of the vertical one being otherwise
  lost

- `is_subgradient_global()` asks the master by the hard component and the
  global name of the item, as the other helpers do, rather than by the
  position in the pool, which with easy components made every row vertical

- the duals of an easy component, and the reduced costs of its columns, are
  the ones of the last solve of the master: the sub-Block of an easy
  component is a Block of the model, which any Solver may write into between
  that solve and the question, so what it held when asked was not what the
  master had left there, as was already the case for its primal. They are
  saved only when `intDoEasy` says that they will be asked for

- a master that the Solver could not solve, and whose bundle held no item
  to remove, was the end of the run: it is now solved once more with t as
  it was before the empty bundle brought it down to its minimum, where the
  quadratic term vanishes against the data of the easy components and
  leaves the master a badly scaled problem

- the part of an easy component in the solution of a LagrangianDualSolver
  was whatever its inner Block held when the solution was asked for: the
  Solver of the master writes there after each solve, but the inner Block
  is a Block of the model, which any other Solver may write into after it,
  so that the solution could mix the multipliers of the master for the hard
  components with the solution of another Solver for the easy ones. The
  master now saves what it writes there, and `get_dual_solution()` writes
  it back [see `MasterProblemBlock::restore_easy_primal()`]

- a variable change of one component that is not wrapped in a
  `GroupModification` (a "naked" `FunctionModVars`) threw when there were
  more components, and the throw only hid what went wrong behind it. It is
  now processed per component, and three things it needs have been put
  right: (i) with the sparse representation of the Variable the
  linearizations reloaded into the master were read as dense, which put
  their coefficients on the wrong global Variable; (ii) a component that
  stops depending on some of its Variable, while the others still do, has
  its linearizations reloaded from its global pool (a reset of that
  component only, the others being no longer reset), and its value in the
  stability centre is marked unknown if one of those Variable is not 0
  there; (iii) an easy component has its Lagrangian terms dropped from the
  coupling rows of the Variable it no longer has, through the new
  `MasterProblemBlock::drop_easy_coupling()`, and the master is given the
  new local-to-global maps of the easy components

- the component index passed to `MasterProblemBlock`: it keeps a bundle only
  for the "hard" components and indexes them by their position among those,
  while BundleSolver counts the components of Fi globally, the "easy" ones
  included. With no easy component the two numbers coincide, so the
  difference showed up only under `intDoEasy`, where it addressed the wrong
  `PolyhedralFunctionBlock` or ran past the last one; the translation is now
  made explicit by `hard_k()` and, for the easy components, by `easy_k()`

- a Modification changing the linearizations of a component without
  changing its Variable only asked the Solver of the master to read the
  subgradients again, but the master holds copies of them and so gave back
  the stale ones; the component is now reset, which reloads its
  linearizations from its global pool as they are

- when a component had used up its share of the bundle with constraints
  (vertical linearizations, which are never removed), a new one was still
  put in a free spot elsewhere in the bundle, beyond the global pool of the
  component, and the C05Function then refused to store it with "invalid
  linearization name"; this happens when a Lagrangian subproblem is unbounded
  over and over, and now the solve ends with kError and says that the bundle
  of that component is full of constraints

- a component answering kLowPrecision stopped the whole solve with an error:
  that code sorts after kError among the return codes, and the two places
  that read the status of a component only asked whether it was at least
  kError. A component saying kLowPrecision has found a solution and says it
  could not prove it optimal, which is inexact information and not a
  failure, so it is now let through and used as such

## [0.5.0] - 2026-09-12

### Added

- BundleSolverML, a BundleSolver variant whose step-size t is predicted by
  a neural network (Torch) trainable online across solves, with shared
  weights among multiple instances and TorchScript model save / load; it is
  only built if Torch is available.

### Changed

- the version of the module is the git tag of its repository, or the
  VERSION.txt of a release tarball, and the shared library carries it: its
  SONAME is major.minor while the major is 0, and it is installed with an
  RPATH relative to itself, so that an installed tree keeps working wherever
  it is moved

### Fixed

- the documentation of the int parameters, which did not say that
  intMaxThread is ignored, the implementation being sequential

- BPar5 and RstAlgPrm were never initialized in the BundleSolver
  constructor, leading to nondeterministic behavior (up to complete stalls
  of the algorithm) whenever dblBPar5 / intRstAlg were not explicitly set
  by the ComputeConfig.

- the package configuration file finds the libraries the module links, so that
  a project using the installed module needs nothing more than find_package()

## [0.4.5] - 2025-12-12

### Added

- check for when all components are easy

- temporary solution to management of putting an
  inconsistent BundleSolverState (see comments to
  intFrcLstSS)

- useful option to get\_var\_solution() for duals/reduced
  costs of all easy components

- support for reading primal and dual solutions out of
  easy components

- CHECK_BAD_F (warnings to show possible oracle issues)

- algo information getters

### Changed

- Heuristic() are protected and virtual (so that we can
  develop new ML-based ones)

- support to un\_any\_thing\_count\_*

- adapted to new standard organization of makefiles

- avoided const vectors prone to static initialization fiasco

- deactivated useless warnings

### Fixed

- huge logical flaw whereby a problem that was empty due to
  easy components making it so was not properly recognised
  as being so

- allow to terminate in exactly one iteration

## [0.4.4] - 2024-02-27

### Changed

- makefiles and Cmake files updated to new global SMS++ scheme

- documentation updated accordingly

- default OSISolver is Gurobi

- improved BundleSolverState by keeping all upper and lower values for each component

### Fixed

- fixed sloppy setting of OSI parameters

- fixed `has_*_solution()` and `has_*_feasible()`

## [0.4.3] - 2023-05-23

### Added

- handling the constant term Modification for hard
  components

- handling constant term for "easy" components

- support for OsiGrbSolverInterface

### Changed

- better printing in case of errors in a Fi

### Fixed

- missing check of max number of iterations in one case

- issues in put_State()

- issue in one case of process_outstanding_Modification (adding
  Linearization was not properly managed)

- management of numerical errors in the MPSolver

- typos and spaces

## [0.4.2] - 2022-06-28

### Added

- added new parameter intTrgtMng controlling different aspects of how models
  are used to pass targets and accuracy to the C05Function and to forecast
  the value (using the Lipschitz_constant)

### Changed

- generate the abstract representation in set_Block()

- minor improvements in logging and comments

- quite significant rehaul of t heuristics: reshuffled the bits in tSPar1
  (basically keeping compatibility with develop branch) and added the "reversal
  form of the poorman's quasi-Newton update". This requires the computation of
  the norm of the "aggregated representative subgradient", doing which called
  for some nontrivial changes in the computation of Alfa1 and ScPr1

### Fixed

- ParallelBundleSolver now properly counts the computed components; previously
  those of the ramp-down phase were not, which may lead to getting an error if
  the last step was not a SS and intFrcLstSS was true

- fixed get\_dual\_solution() when there is no easy component

## [0.4.1] - 2021-12-07

### Changed

- improved Modification handling (no over-reacting to easy ones, important bugfix)

- better log, printing times for each component in verbosity 4 and higher

- fixed several flaws

- improved namespace handling and similar stuff

## [0.4.0] - 2021-05-02

### Changed

Several major improvements:

- restructured stopping conditions, with a new one on the norm (INF, 1 or 2)
  of zStar, possibly relative to subgradient ; tStar anyway remains the driver
  of t-strategies.

- BundleSolver now detects when "zStar == 0" (see previous point) and uses
  this to algorithmically produce globally valid lower bounds.

- BundleSolver now checks if the objectives are (all) convex or concave and
  adapts accordingly (by sneakily converting the concave problem internally
  into a convex one and adapting the results on the fly when they go out).

- Box constraints are now handled, either by means of NNConstraint/BoxConstraint
  or as NN constraints "inherent" in the ColVariable.

- Changes in the costs or RHS/bounds in easy components now are allowed and managed.

- Changes in the 0-th component now allowed.

- Added hooks for perspective handling of changes in easy components.

- Complete rehaul of Modification in "easy" components.

- Better bad termination reporting.

- Allowing to switch away Cplex.

- Added ComputeConfig for hard and easy and NoEasy.

- Added individual Configurations.

### Fixed

- Many fixes throughout the code, too many to list.

## [0.3.0] - 2020-09-16

### Changed

- Support for better modification framework.

### Fixed

- Minor fixes.

## [0.2.0] - 2020-03-06

### Fixed

- Minor fixes.

## [0.1.2] - 2020-03-02

### Fixed

- Minor fixes.

## [0.1.1] - 2020-02-17

### Fixed

- Minor bug in CMake configuration file.

## [0.1.0] - 2020-02-10

### Added

- First test release.

[Unreleased]: https://gitlab.com/smspp/bundlesolver/-/compare/0.8.0...develop
[0.8.0]: https://gitlab.com/smspp/bundlesolver/-/compare/0.7.0...0.8.0
[0.7.0]: https://gitlab.com/smspp/bundlesolver/-/compare/0.6.0...0.7.0
[0.6.0]: https://gitlab.com/smspp/bundlesolver/-/compare/0.5.0...0.6.0
[0.5.0]: https://gitlab.com/smspp/bundlesolver/-/compare/0.4.5...0.5.0
[0.4.5]: https://gitlab.com/smspp/bundlesolver/-/compare/0.4.4...0.4.5
[0.4.4]: https://gitlab.com/smspp/bundlesolver/-/compare/0.4.3...0.4.4
[0.4.3]: https://gitlab.com/smspp/bundlesolver/-/compare/0.4.2...0.4.3
[0.4.2]: https://gitlab.com/smspp/bundlesolver/-/compare/0.4.1...0.4.2
[0.4.1]: https://gitlab.com/smspp/bundlesolver/-/compare/0.4.0...0.4.1
[0.4.0]: https://gitlab.com/smspp/bundlesolver/-/compare/0.3.0...0.4.0
[0.3.0]: https://gitlab.com/smspp/bundlesolver/-/compare/0.2.0...0.3.0
[0.2.0]: https://gitlab.com/smspp/bundlesolver/-/compare/0.1.2...0.2.0
[0.1.2]: https://gitlab.com/smspp/bundlesolver/-/compare/0.1.1...0.1.2
[0.1.1]: https://gitlab.com/smspp/bundlesolver/-/compare/0.1.0...0.1.1
[0.1.0]: https://gitlab.com/smspp/bundlesolver/-/tags/0.1.0
