# --------------------------------------------------------------------------- #
#    CMake file for BundleSolver/test                                         #
#                                                                             #
#    This is the internal test of the BundleSolver module: a small,           #
#    self-contained test of BundleSolverML that depends only on the SMS++     #
#    core and BundleSolver itself. Since BundleSolverML is only built into    #
#    BundleSolver when Torch is available, the test is added only if Torch    #
#    is found.                                                                #
#                                                                             #
#                                Donato Meoli                                 #
#                         Dipartimento di Informatica                         #
#                             Universita' di Pisa                             #
# --------------------------------------------------------------------------- #

find_package(Torch QUIET HINTS ${Torch_ROOT})

if (Torch_FOUND)

    # The classes of the modules register themselves in the factories from
    # static objects, which nothing here names: a shared library is kept by
    # what its module asks of the linker, while an archive has to be taken
    # whole [see SMSppModule.cmake of SMS++].
    smspp_keep_modules()

    # ----- BundleSolverML_test --------------------------------------------- #

    add_executable(${modName}ML_test test.cpp)
    target_link_libraries(${modName}ML_test PRIVATE
                          SMS++::BundleSolverML
                          ${TORCH_LIBRARIES})

    add_executable(LSTMBlock_test LSTMBlock_test.cpp)
    target_link_libraries(LSTMBlock_test PRIVATE
                          SMS++::BundleSolverML
                          ${TORCH_LIBRARIES})

    add_executable(BundleSolverMLCheckpoint_test
                   BundleSolverMLCheckpoint_test.cpp)
    target_link_libraries(BundleSolverMLCheckpoint_test PRIVATE
                          SMS++::BundleSolverML
                          ${TORCH_LIBRARIES})

    smspp_copy_runtime(${modName}ML_test)

    # the test reads BSPar.txt, BSPar-ML.txt and BSCfg-ML.txt from the working
    # directory, and it is skipped without Gurobi
    add_test(NAME ${modName}ML_test
             COMMAND ${modName}ML_test
             WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
    set_tests_properties(${modName}ML_test PROPERTIES SKIP_RETURN_CODE 77)

endif ()

# --------------------------------------------------------------------------- #

# ----- the quadratic 0-th component ---------------------------------------- #
# Neither of these needs Torch: the first checks the arithmetic the master
# absorbs the component with, the second solves the same regularised risk
# twice, with the bundle and as one quadratic program, and compares. The
# linker has to be told to keep the libraries whose objects only register
# themselves into the factories
add_executable(zeroth_quadratic_test test_zeroth_quadratic.cpp)
target_link_libraries(zeroth_quadratic_test PRIVATE SMS++::BundleSolver)
add_test(NAME zeroth_quadratic_test COMMAND zeroth_quadratic_test)

if (TARGET SMS++::MILPSolver)
    add_executable(zeroth_quadratic_e2e_test test_zeroth_quadratic_e2e.cpp)
    target_link_libraries(zeroth_quadratic_e2e_test PRIVATE
                          SMS++::BundleSolver
                          SMS++::MILPSolver)
    # the test reads BSPar-rho.txt and MPBCfg-rho.txt from the working
    # directory, and it is skipped without Gurobi
    add_test(NAME zeroth_quadratic_e2e_test
             COMMAND zeroth_quadratic_e2e_test
             WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
    set_tests_properties(zeroth_quadratic_e2e_test PROPERTIES
                         SKIP_RETURN_CODE 77)
endif ()

# ----- the lazy reference of the master [see dblMPXRefTol] ----------------- #
# The parameter alone, its default, its name and the values it refuses; the
# master it gives is checked by the tester of PolyhedralFunction
add_executable(xref_tol_test test_xref_tol.cpp)
target_link_libraries(xref_tol_test PRIVATE SMS++::BundleSolver)
add_test(NAME xref_tol_test COMMAND xref_tol_test)

# ----- the accuracy of the master [see dblMPAcc] --------------------------- #
# The accuracies that the Solver of the master is given, with a Solver that
# only records them
add_executable(master_accuracy_test test_master_accuracy.cpp)
target_link_libraries(master_accuracy_test PRIVATE SMS++::BundleSolver)
# it reads MPBCfg-accuracy.txt from the working directory
add_test(NAME master_accuracy_test
         COMMAND master_accuracy_test
         WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})

# ----- the targets of the components [see intTrgtMng] ---------------------- #
# The cutoffs and the accuracy that a component is given, and the value of
# the model that they depend on, against their formulae: nothing is solved
add_executable(trgt_mng_test test_trgt_mng.cpp)
target_link_libraries(trgt_mng_test PRIVATE SMS++::BundleSolver)
# it reads MPBCfg-accuracy.txt from the working directory
add_test(NAME trgt_mng_test
         COMMAND trgt_mng_test
         WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})

# ----- the lock of a Block refused by set_Block() -------------------------- #
# A Block that set_Block() refuses by an exception can be locked again, and
# one owned already is still owned
add_executable(set_Block_lock_test test_set_Block_lock.cpp)
target_link_libraries(set_Block_lock_test PRIVATE SMS++::BundleSolver)
add_test(NAME set_Block_lock_test COMMAND set_Block_lock_test)

# ----- the condition | m1 | <= m2 ------------------------------------------ #
# dblm1 and dblm2 set in either order, the condition being checked by
# compute()
add_executable(m1_m2_test test_m1_m2.cpp)
target_link_libraries(m1_m2_test PRIVATE SMS++::BundleSolver)
add_test(NAME m1_m2_test COMMAND m1_m2_test)

add_executable(compute_lock_test test_compute_lock.cpp)
target_link_libraries(compute_lock_test PRIVATE SMS++::BundleSolver)
add_test(NAME compute_lock_test COMMAND compute_lock_test)

# ----- a BundleSolver moved from Block to Block ---------------------------- #
# One BundleSolver carried across Block with different 0-th components, each
# value against that of a BundleSolver attached to that Block only
if (TARGET SMS++::MILPSolver)
    add_executable(reattach_test test_reattach.cpp)
    target_link_libraries(reattach_test PRIVATE
                          SMS++::BundleSolver
                          SMS++::MILPSolver)
    # it reads BSPar-rho.txt and MPBCfg-rho.txt from the working directory,
    # and it is skipped without Gurobi
    add_test(NAME reattach_test
             COMMAND reattach_test
             WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
    set_tests_properties(reattach_test PROPERTIES SKIP_RETURN_CODE 77)
endif ()

# ----- linearizations removed from the global pool ------------------------- #
# A GlobalPoolRemoved with each kind of shift: the linearizations it names
# leave the bundle, each value against that of a BundleSolver attached to
# the changed Block only
if (TARGET SMS++::MILPSolver)
    add_executable(pool_removed_test test_pool_removed.cpp)
    target_link_libraries(pool_removed_test PRIVATE
                          SMS++::BundleSolver
                          SMS++::MILPSolver)
    # it reads BSPar-rho.txt and MPBCfg-rho.txt from the working directory,
    # and it is skipped without Gurobi
    add_test(NAME pool_removed_test
             COMMAND pool_removed_test
             WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
    set_tests_properties(pool_removed_test PROPERTIES SKIP_RETURN_CODE 77)
endif ()

# ----- the threads the process cannot create ------------------------------- #
# The ParallelBundleSolver of BSPar-par.txt under a limit on the address space
# that leaves a single thread, and under one on the processes that leaves
# none; the limits are set by setrlimit() of <sys/resource.h> [see
# test_thread_limit.cpp], which Windows does not have, MSYS2 included
include(CheckIncludeFileCXX)
check_include_file_cxx(sys/resource.h BundleSolver_HAVE_SYS_RESOURCE_H)
if (TARGET SMS++::MILPSolver AND BundleSolver_HAVE_SYS_RESOURCE_H)
    add_executable(thread_limit_test test_thread_limit.cpp)
    target_link_libraries(thread_limit_test PRIVATE
                          SMS++::BundleSolver
                          SMS++::MILPSolver)
    # it reads BSPar-par.txt, BSCfg-par.txt, BSCfg-int.txt, MPBCfg-int.txt and
    # MILPCfg-int.txt from the working directory, and it is skipped without
    # HiGHS
    add_test(NAME thread_limit_test
             COMMAND thread_limit_test
             WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
    set_tests_properties(thread_limit_test PROPERTIES SKIP_RETURN_CODE 77)
endif ()

# ----- the integer Variable [see intIntVars] ------------------------------- #
# The bundle with a mixed-integer master against the same problem written out
# as one mixed-integer program, both solved by HiGHS
if (TARGET SMS++::MILPSolver)
    add_executable(integer_test test_integer.cpp)
    target_link_libraries(integer_test PRIVATE
                          SMS++::BundleSolver
                          SMS++::MILPSolver)
    # the test reads BSPar-int.txt, BSPar-int-prox.txt, BSPar-int-lvl.txt,
    # BSPar-int-eps.txt, BSPar-relax.txt, BSPar-par.txt, BSPar-int-upcut.txt,
    # BSCfg-int.txt, BSCfg-int-prox.txt, BSCfg-par.txt, MPBCfg-int.txt,
    # MPBCfg-int-upcut.txt, MPBCfg-int-upcut-lp.txt and MILPCfg-int.txt from
    # the working directory, and it is skipped without HiGHS
    add_test(NAME integer_test
             COMMAND integer_test
             WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
    set_tests_properties(integer_test PROPERTIES SKIP_RETURN_CODE 77)
endif ()

# ----- the cutoffs [see dblUpCutOff and dblLwCutOff] ----------------------- #
# The cutoff that a point reaches, which is the global lower bound of the dual
# master, never reached, reached and reached at the optimum, with each of its
# stabilizations
if (TARGET SMS++::MILPSolver)
    add_executable(cutoff_test test_cutoff.cpp)
    target_link_libraries(cutoff_test PRIVATE
                          SMS++::BundleSolver
                          SMS++::MILPSolver)
    # the test reads BSPar-cutoff.txt, BSCfg-cut.txt and MPBCfg.txt from the
    # working directory, and it is skipped without Gurobi
    add_test(NAME cutoff_test
             COMMAND cutoff_test
             WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
    set_tests_properties(cutoff_test PROPERTIES SKIP_RETURN_CODE 77)
endif ()

# ----- the estimate of the value [see set_value_estimate()] ---------------- #
# The estimate given to the solver, valid and wrong, and the model value given
# to the components, with each stabilization of the dual and primal master
if (TARGET SMS++::MILPSolver)
    add_executable(value_estimate_test test_value_estimate.cpp)
    target_link_libraries(value_estimate_test PRIVATE
                          SMS++::BundleSolver
                          SMS++::MILPSolver)
    # the test reads BSPar-estimate.txt, BSCfg-cut.txt and MPBCfg.txt from
    # the working directory, and it is skipped without Gurobi
    add_test(NAME value_estimate_test
             COMMAND value_estimate_test
             WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
    set_tests_properties(value_estimate_test PROPERTIES SKIP_RETURN_CODE 77)
endif ()

# ----- the shift of a component with a weight [see FModChg()] -------------- #
# A finite shift and an interval of the shift of a component whose sub-Block
# has weight 3, with each stabilization of the dual and primal master
if (TARGET SMS++::MILPSolver)
    add_executable(fmod_weight_test test_fmod_weight.cpp)
    target_link_libraries(fmod_weight_test PRIVATE
                          SMS++::BundleSolver
                          SMS++::MILPSolver)
    # the test reads BSPar-fmod.txt, BSCfg-cut.txt and MPBCfg.txt from the
    # working directory, and it is skipped without Gurobi
    add_test(NAME fmod_weight_test
             COMMAND fmod_weight_test
             WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
    set_tests_properties(fmod_weight_test PROPERTIES SKIP_RETURN_CODE 77)
endif ()

# ----- the Constraint of the Block ----------------------------------------- #
# The FRowConstraint of the Block, which the primal master hosts and the dual
# one has as multipliers, displacement and iterate form, proximal, level and
# trust region, against the Linear Program, also after a side, a coefficient,
# a row added, relaxed and removed between two calls of compute(), and then,
# for the primal master alone, a quadratic row and a Variable that is no
# coordinate
if (TARGET SMS++::MILPSolver)
    add_executable(linear_constraints_test test_linear_constraints.cpp)
    target_link_libraries(linear_constraints_test PRIVATE
                          SMS++::BundleSolver
                          SMS++::MILPSolver)
    # the test reads BSPar-lc.txt, BSCfg-cut.txt, MPBCfg.txt, MPBCfg-qcp.txt
    # and MILPCfg-MPB.txt from the working directory, and it is skipped
    # without Gurobi
    add_test(NAME linear_constraints_test
             COMMAND linear_constraints_test
             WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
    set_tests_properties(linear_constraints_test PROPERTIES
                         SKIP_RETURN_CODE 77)
endif ()

# ----- the supports of the hard components of the master ------------------- #
# The same cuts in a master with rows on all the variables and in one with
# the supports of the components, in the primal and in the dual form: the
# two masters have to give the same results at each change
if (TARGET SMS++::MILPSolver)
    add_executable(mpb_supports_test test_mpb_supports.cpp)
    target_link_libraries(mpb_supports_test PRIVATE
                          SMS++::BundleSolver
                          SMS++::MILPSolver)
    # the test reads MPBCfg.txt from the working directory
    add_test(NAME mpb_supports_test
             COMMAND mpb_supports_test
             WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
endif ()

# ----- the verdict of the easy components at the first master -------------- #
# An easy LagBFunction next to a hard component, whose first master has an
# empty bundle and t at dbltMinor: a master that is not unbounded at the
# previous t is not taken for the easy components' answer, one that still is
# gives kUnbounded; then a hard component with no bound, with and without a
# cutoff, which must not make the first master unbounded; and every component
# easy, under each stabilization; then copies of a unit in an easy component,
# whose number and whose Lagrangian term change between two calls; last, the
# solution of an easy component given to a handler of eEverykIteration
if (TARGET SMS++::MILPSolver)
    add_executable(easy_tminor_test test_easy_tminor.cpp)
    target_link_libraries(easy_tminor_test PRIVATE
                          SMS++::BundleSolver
                          SMS++::MILPSolver)
    # it reads BSPar-easy*.txt, BSCfg-easy.txt and MPBCfg-easy.txt from the
    # working directory, and it is skipped without Gurobi
    add_test(NAME easy_tminor_test
             COMMAND easy_tminor_test
             WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
    set_tests_properties(easy_tminor_test PROPERTIES SKIP_RETURN_CODE 77)
endif ()

# ----- the part of the dual solution [see get_dual_solution()] ------------- #
# Two hard components in sub-Blocks of two classes: the positional and the
# "meta" Configuration of get_dual_solution() give the important
# linearization to the components they ask for, and only to them
if (TARGET SMS++::MILPSolver)
    add_executable(partial_dual_test test_partial_dual.cpp)
    target_link_libraries(partial_dual_test PRIVATE
                          SMS++::BundleSolver
                          SMS++::MILPSolver)
    # it reads BSPar.txt and MPBCfg.txt from the working directory, and it is
    # skipped without Gurobi
    add_test(NAME partial_dual_test
             COMMAND partial_dual_test
             WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
    set_tests_properties(partial_dual_test PROPERTIES SKIP_RETURN_CODE 77)
endif ()

# ----- the time limit while the master fails [see dblMaxTime] -------------- #
# A master Solver that fails at each call after the first few, whose failures
# the BundleSolver recovers from by emptying the bundle one item at a time:
# with no time limit it ends in kLowPrecision at the stability centre, with
# one in kStopTime soon after it
if (TARGET SMS++::MILPSolver)
    add_executable(time_limit_test test_time_limit.cpp)
    target_link_libraries(time_limit_test PRIVATE
                          SMS++::BundleSolver
                          SMS++::MILPSolver)
    # it reads BSPar-time.txt, BSCfg-cut.txt, MPBCfg-fail.txt,
    # MILPCfg-dual.txt and MILPCfg-int.txt from the working directory, and
    # it is skipped without HiGHS
    add_test(NAME time_limit_test
             COMMAND time_limit_test
             WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
    set_tests_properties(time_limit_test PROPERTIES SKIP_RETURN_CODE 77)
endif ()

# ----- a failure of the master on the items of this iteration -------------- #
# A master Solver that fails at its first calls, when the bundle only has the
# items of the first iteration, which are not removable at this iteration:
# the recovery removes them as well, and the call ends in kOK with the value
# of a BundleSolver whose master does not fail
if (TARGET SMS++::MILPSolver)
    add_executable(mp_recovery_test test_mp_recovery.cpp)
    target_link_libraries(mp_recovery_test PRIVATE
                          SMS++::BundleSolver
                          SMS++::MILPSolver)
    # it reads BSPar-recovery.txt, BSCfg-cut.txt, MPBCfg-transient.txt,
    # MPBCfg-dual.txt, MILPCfg-dual.txt and MILPCfg-int.txt from the working
    # directory, and it is skipped without HiGHS
    add_test(NAME mp_recovery_test
             COMMAND mp_recovery_test
             WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
    set_tests_properties(mp_recovery_test PROPERTIES SKIP_RETURN_CODE 77)
endif ()

# ----- the primal master solved inexactly ---------------------------------- #
# A master Solver that answers the first master problem with d* = 0 and a
# gap: the BundleSolver must neither stop there nor declare a lower bound
# above the minimum
if (TARGET SMS++::MILPSolver)
    add_executable(inexact_master_test test_inexact_master.cpp)
    target_link_libraries(inexact_master_test PRIVATE
                          SMS++::BundleSolver
                          SMS++::MILPSolver)
    # it reads BSPar-inexact.txt, BSCfg-cut.txt, MPBCfg-inexact.txt,
    # MILPCfg-dual.txt and MILPCfg-int.txt from the working directory, and
    # it is skipped without HiGHS
    add_test(NAME inexact_master_test
             COMMAND inexact_master_test
             WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
    set_tests_properties(inexact_master_test PROPERTIES SKIP_RETURN_CODE 77)
endif ()

# ----- the aggregate of a full bundle [see BStrategy()] -------------------- #
# A bundle of three items, aggregated at almost each iteration, with each
# stabilization of both forms of the master, with and without a global lower
# bound: a Solver of the master checks that its rows are below the function
# and that the aggregated error is that of the aggregate, and each bound is
# checked against the minimum of a linear program; two of them take two new
# rows per component at each point, and the master has to hold the first
if (TARGET SMS++::MILPSolver)
    add_executable(aggregation_test test_aggregation.cpp)
    target_link_libraries(aggregation_test PRIVATE
                          SMS++::BundleSolver
                          SMS++::MILPSolver)
    # it reads BSPar-agg.txt, BSPar-agg-lp.txt, BSCfg-agg.txt, BSCfg-cut.txt,
    # MPBCfg-agg.txt, MILPCfg-dual.txt, MILPCfg-int.txt, BCfg-agg.txt,
    # PFBCfg-agg.txt and PFCfg-agg.txt from the working directory, and it is
    # skipped without HiGHS
    add_test(NAME aggregation_test
             COMMAND aggregation_test
             WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
    set_tests_properties(aggregation_test PROPERTIES SKIP_RETURN_CODE 77)
    # the domain of the first component cut by 5 and by 10 vertical rows,
    # which share its bundle with the diagonal ones
    add_test(NAME aggregation_test_vert5
             COMMAND aggregation_test 0 10 40 5
             WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
    add_test(NAME aggregation_test_vert10
             COMMAND aggregation_test 0 5 20 10
             WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
    set_tests_properties(aggregation_test_vert5 aggregation_test_vert10
                         PROPERTIES SKIP_RETURN_CODE 77)
endif ()

# ----- the recovery master [see dblRecMPThr] ------------------------------- #
# A cutoff just below and just above the optimal value, which is the global
# lower bound of the dual master: with the recovery master the important
# linearization of each component is a convex combination, and the run is
# the same as without it
if (TARGET SMS++::MILPSolver)
    add_executable(recovery_master_test test_recovery_master.cpp)
    target_link_libraries(recovery_master_test PRIVATE
                          SMS++::BundleSolver
                          SMS++::MILPSolver)
    # the test reads BSPar-recmp.txt, BSCfg-cut.txt and MPBCfg.txt from the
    # working directory, and it is skipped without Gurobi
    add_test(NAME recovery_master_test
             COMMAND recovery_master_test
             WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
    set_tests_properties(recovery_master_test PROPERTIES SKIP_RETURN_CODE 77)
endif ()

# ----- the feasibility of the dual solution [see is_dual_feasible()] ------- #
# The dual solution is declared feasible only if the combination of the
# linearizations it gives has a zero subgradient, whatever weight a cutoff
# or the lower bounds of the components have in the master problem
if (TARGET SMS++::MILPSolver)
    add_executable(dual_feasible_test test_dual_feasible.cpp)
    target_link_libraries(dual_feasible_test PRIVATE
                          SMS++::BundleSolver
                          SMS++::MILPSolver)
    # the test reads BSPar-recmp.txt, BSCfg-cut.txt and MPBCfg.txt from the
    # working directory, and it is skipped without Gurobi
    add_test(NAME dual_feasible_test
             COMMAND dual_feasible_test
             WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
    set_tests_properties(dual_feasible_test PROPERTIES SKIP_RETURN_CODE 77)
endif ()

# ----- the changes of the Variable of the components ----------------------- #
# A component that gains or loses a Variable may have the same value at the
# stability centre and yet a lower minimum: the global lower bound of the
# previous compute() must not stop the next one at the old point
if (TARGET SMS++::MILPSolver)
    add_executable(var_change_test test_var_change.cpp)
    target_link_libraries(var_change_test PRIVATE
                          SMS++::BundleSolver
                          SMS++::MILPSolver)
    # the test reads BSPar-varchg.txt, BSCfg-cut.txt and MPBCfg.txt from the
    # working directory, and it is skipped without Gurobi
    add_test(NAME var_change_test
             COMMAND var_change_test
             WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
    set_tests_properties(var_change_test PROPERTIES SKIP_RETURN_CODE 77)
endif ()

# ----- the changes of the support of one component [see intMPSupports] ---- #
# A component that gains a Variable that another one has, or loses one that
# another one keeps: with the supports in the master its rows are changed in
# place, without them they are reloaded, and the optimal value is the same
if (TARGET SMS++::MILPSolver)
    add_executable(support_change_test test_support_change.cpp)
    target_link_libraries(support_change_test PRIVATE
                          SMS++::BundleSolver
                          SMS++::MILPSolver)
    # the test reads BSPar-supports.txt, BSCfg-cut.txt, MPBCfg-supports.txt
    # and MILPCfg-MPB.txt from the working directory, and it is skipped
    # without Gurobi
    add_test(NAME support_change_test
             COMMAND support_change_test
             WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
    set_tests_properties(support_change_test PROPERTIES SKIP_RETURN_CODE 77)
endif ()

# ----- the parameters of t relative to a reference value ------------------- #
# The same polyhedral function at a few scales of its value and of its
# variables: with intTScale the iterations and the scaled value do not
# change
if (TARGET SMS++::MILPSolver)
    add_executable(tscale_test test_tscale.cpp)
    target_link_libraries(tscale_test PRIVATE
                          SMS++::BundleSolver
                          SMS++::MILPSolver)
    # it reads BSPar-tscale.txt, BSCfg-cut.txt and MPBCfg.txt from the
    # working directory, and it is skipped without Gurobi
    add_test(NAME tscale_test
             COMMAND tscale_test
             WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
    set_tests_properties(tscale_test PROPERTIES SKIP_RETURN_CODE 77)
endif ()

# the examples of OSBDO, see osbdo/README.md
add_subdirectory(osbdo)


# ----- the label of this module's tests ------------------------------------ #

# The label lets the module CI select exactly the tests exercising this module
# with `ctest -L <module>` (see tests/cmake/TestLabels.cmake in the umbrella
# for the system-tests counterpart): without it these tests are built and
# never run.
get_property(_tests DIRECTORY PROPERTY TESTS)
if (_tests)
    set_tests_properties(${_tests} PROPERTIES LABELS "${modName}")
endif ()
