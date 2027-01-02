# test

The internal testers of `BundleSolver`; the first, `BundleSolverML_test`,
is a self-contained internal test which provides validation for
`BundleSolverML`, the `BundleSolver` variant whose step-size t is predicted
by a neural network (implemented with the Torch C++ API) instead of the
classical rule-based heuristics, trained online across successive solves.

This executable constructs a "random" convex `PolyhedralFunction` and puts
it as the only `Objective` of an otherwise "empty" `AbstractBlock`, save for
the `ColVariable` active in the `PolyhedralFunction`.

The `AbstractBlock` is first solved by a standard `BundleSolver`, whose
optimal value is taken as the reference. Then four `BundleSolverML` are
attached, one for each core of the network (none, i.e., a feed-forward
network, RNN, GRU and LSTM, see `intMLModel`), and the `AbstractBlock` is
repeatedly solved with each of them; configured with `intMLTrainOnline`, the
solver trains its network online by itself at the end of each solve, so no
explicit `Backward()` is needed. For each solver the tester checks that the
network has the core asked by `intMLModel`; at each epoch the optimal value
is compared with the reference one and the network parameters are checked
to change (which also certifies that the network actually drove the
step-size during the solve), and then the `SaveModel()` / `LoadModel()`
round-trip is checked to exactly restore the weights. It also checks
that the shared-network mechanism (`set_shared_net()`, `get_shared_net()`,
`clear_shared_net()`) correctly redirects the active network among multiple
`BundleSolverML` objects.

The reference (`BundleSolver`) and the ML (`BundleSolverML`) configurations
are read from `BSPar.txt` and `BSPar-ML.txt` in the current directory, the
latter including the ComputeConfig of `BSCfg-ML.txt`; their master
problems are solved by `GRBMILPSolver`, and without it the test ends with
code 77, which `ctest` counts as a skip. The usage of the executable is the
following:

       ./BundleSolverML_test [seed nvar dens epochs]
       seed:   pseudo-random generator seed [0]
       nvar:   number of variables [10]
       dens:   rows / variables [4]
       epochs: training epochs [5]

A batch file is provided that runs a small set of tests with different sizes
and seeds of the random generator; all these passing is a good sign that no
regressions have been introduced in `BundleSolverML`.

The other testers are the following; each reads its Configuration files
from the current directory, and those whose master problem is solved by a
`:MILPSolver` (the one in parentheses) that is not in the build end with
code 77 as well.

- `zeroth_quadratic_test` checks the arithmetic by which the primal master
  problem carries the quadratic 0-th component ( rho / 2 ) || x ||^2 [see
  `MasterProblemBlock::set_zeroth_quadratic()`], with no Solver, and that
  the value of the model and v* are the global lower bound plus the change
  of the quadratic part when the bound is above the rows;
  `zeroth_quadratic_e2e_test` solves the same regularised risk with the
  bundle and as one quadratic program, and compares (Gurobi); it also
  maximizes the negation of each instance, a concave function, and checks
  that the optimum is negated, and changes the quadratic coefficients
  between two `compute()`, as well as its Variable.

- `xref_tol_test` checks `dblMPXRefTol`: its default, its name, the values
  it refuses; `m1_m2_test` checks that the condition | m1 | <= m2 on
  `dblm1` and `dblm2`, set in either order, is checked by `compute()`;
  `compute_lock_test` checks that `compute()` gives the mutex back when it
  throws before iterating (called within itself, or | m1 | > m2).

- `master_accuracy_test` checks `dblMPAcc`: its default, its name, the values
  it refuses, the accuracies that the `Solver` of the master problem is
  given, by one that only records them, when a master problem is too inexact
  for the step to be decided, and what is tightened then;
  `trgt_mng_test` checks the cutoffs and the accuracy that `intTrgtMng`
  gives to a component, and that the values of the model that the
  `MasterProblemBlock` computes are those of its rows.

- `set_Block_lock_test` checks that a `Block` refused by `set_Block()` by
  an exception can be locked again, and that one owned already is still
  owned.

- `reattach_test` carries one `BundleSolver` across `Block` with different
  0-th components, each value against that of a `BundleSolver` attached to
  that `Block` only (Gurobi).

- `pool_removed_test` removes linearizations from the global pool of a
  convex and of a concave `PolyhedralFunction` with each kind of `shift()`
  (0, + INF or - INF, NaN), the active ones or those of the active rows,
  which are deleted, each value against that of a `BundleSolver` attached
  to the changed `Block` only (Gurobi).

- `thread_limit_test` solves with the `ParallelBundleSolver` of
  `BSPar-par.txt` under a limit on the address space that leaves the
  process a single thread, which has to give the value and the iterations
  of the `BundleSolver` and to be kept by the pool, and under one on the
  processes that leaves none (HiGHS; only where `<sys/resource.h>` is).

- `integer_test` solves the bundle with a mixed-integer master problem
  [see `intIntVars`] against the same problem written as one mixed-integer
  program (HiGHS).

- `cutoff_test` checks `dblUpCutOff` and `dblLwCutOff`, never reached,
  reached and reached at the optimum, with the proximal, level and doubly
  stabilized master problems (Gurobi).

- `value_estimate_test` checks the estimate of `set_value_estimate()`, valid
  and wrong, given to the solver, and the value of the model given to the
  components, with the proximal, level and doubly stabilized master
  problems, dual and primal (Gurobi).

- `fmod_weight_test` checks the shift of a component with a weight, finite
  and an interval, with the proximal, level and doubly stabilized master
  problems, dual and primal (Gurobi), also after a first call that has not
  reached the optimum.

- `linear_constraints_test` checks the `FRowConstraint` of the `Block` in
  the primal and in the dual master problem, under each stabilization and
  form, against the Linear Program, also after changes between two calls
  of `compute()` (Gurobi).

- `easy_tminor_test` checks the verdict of the easy components at the first
  master problem, whose bundle is empty and t is `dbltMinor`, and that
  weights and changes of an easy component are seen, also by two
  BundleSolver sharing it, and that its solution given to a handler of
  `eEverykIteration`, with its reduced costs, is at the point evaluated
  last, which is the solution that the handler gets, with its value, as
  the combination of the hard component is of its master problem
  (Gurobi).

- `partial_dual_test` checks that the positional and the "meta"
  Configuration of `get_dual_solution()` give the important linearization
  to the components they ask for, and only to them (Gurobi).

- `time_limit_test` and `mp_recovery_test` give the master problem to a
  Solver that fails, and check `dblMaxTime` and the recovery that empties
  the bundle (HiGHS).

- `inexact_master_test` gives the first primal master problem to a Solver
  that answers it with d* = 0 and a gap, and checks that the BundleSolver
  neither stops there nor declares a lower bound above the minimum
  (HiGHS).

- `aggregation_test` aggregates a bundle of three items at almost each
  iteration, with each stabilization of both forms of the master problem,
  with and without a global lower bound, and checks the rows of the master
  problem, the aggregated error and each bound against a Linear Program
  (HiGHS).

- `recovery_master_test` checks `dblRecMPThr` with a cutoff just below and
  just above the optimal value: the important linearization of each
  component is a convex combination, and the run is the same as without
  the recovery master problem (Gurobi).

- `dual_feasible_test` checks `is_dual_feasible()` with cutoffs and lower
  bounds of the components at a few distances from the optimal value: it is
  true if and only if the combination of the linearizations that the dual
  solution gives has a zero subgradient (Gurobi).

- `var_change_test` adds and removes `Variable` of the components so that
  their value at the stability centre does not change and the minimum goes
  down: the next `compute()` finds the new one, and does not stop on the
  lower bound of the previous one, with the dual and the primal master and
  each stabilization (Gurobi).

- `tscale_test` solves the same polyhedral function at a few scales of its
  value and of its variables, and checks that with `intTScale` the
  iterations and the scaled value do not change (Gurobi).

- `LSTMBlock_test` and `BundleSolverMLCheckpoint_test` check the recurrent
  layer of `BundleSolverML` and the round trip of its checkpoints (Torch,
  built but not run by CMake).

The examples of OSBDO are in [osbdo](osbdo/README.md).

A makefile is also provided that builds all the executables including the
`BundleSolver` module and all its dependencies, i.e., the core SMS++ library
and `MILPSolver` (which is why it can be in the `BundleSolver` repo as
opposed to the `tests` one); `make <tester>` builds one of them. Note that
`BundleSolverML` is only compiled into `BundleSolver` if Torch is available,
see the BundleSolver README, hence the three testers of `BundleSolverML`
require Torch to be installed at `$(Torch_ROOT)` (makefile builds) or
findable by `find_package(Torch)` (CMake builds).


## Authors

- **Francesca Demelas**  
  Laboratoire d'Informatique de Paris Nord  
  Université Sorbonne Paris Nord

- **Donato Meoli**  
  Dipartimento di Informatica  
  Università di Pisa

## License

This code is provided free of charge under the [GNU Lesser General Public
License version 3.0](https://opensource.org/licenses/lgpl-3.0.html),
see the [LICENSE](LICENSE) file for details.
