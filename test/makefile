##############################################################################
################################ makefile ####################################
##############################################################################
#                                                                            #
#   makefile of test (for BundleSolver)                                      #
#                                                                            #
#   Note: BundleSolverML_test, LSTMBlock_test and                            #
#   BundleSolverMLCheckpoint_test require Torch, hence they can only be      #
#   built if Torch is installed at $(Torch_ROOT) (see                        #
#   extlib/makefile-default-paths-*)                                         #
#                                                                            #
#                             Antonio Frangioni                              #
#                         Dipartimento di Informatica                        #
#                             Universita' di Pisa                            #
#                                                                            #
##############################################################################

# module name: the testers that need Torch, then all the others
MLNAME = BundleSolverML_test LSTMBlock_test BundleSolverMLCheckpoint_test
NAME = $(MLNAME) zeroth_quadratic_test zeroth_quadratic_e2e_test \
	xref_tol_test m1_m2_test compute_lock_test reattach_test \
	pool_removed_test integer_test \
	cutoff_test linear_constraints_test easy_tminor_test partial_dual_test \
	time_limit_test mp_recovery_test inexact_master_test aggregation_test \
	recovery_master_test tscale_test value_estimate_test \
	fmod_weight_test set_Block_lock_test master_accuracy_test \
	trgt_mng_test dual_feasible_test var_change_test \
	mpb_supports_test support_change_test

# basic directory
DIR = .

# common flags
COMMON_SW = -std=c++20 $(SMSppSWERR)

# debug switches
SW_DEBUG = -g $(SMSppSWDBG) -fno-inline $(COMMON_SW)
# debug switches with address sanitizer and extra pedantic warning
SW_DEBUG_ASAN = -g3 $(SMSppSWDBG) -fno-inline $(COMMON_SW) \
	-fsanitize=undefined -fsanitize=address -fno-omit-frame-pointer \
	-Wpedantic -Wextra -Wno-unused-parameter
# production switches
SW_RELEASE = -O3 $(COMMON_SW) -DNDEBUG

# compiler
CC = clang++

# default target- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

default: release

# debug target- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

debug: SW = $(SW_DEBUG)
debug: $(NAME)

# debug_asan target - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

debug_asan: SW = $(SW_DEBUG_ASAN)
debug_asan: $(NAME)

# release target- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

release: SW = $(SW_RELEASE)
release: $(NAME)

# clean target- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

clean::
	rm -f $(DIR)/*.o $(DIR)/*~ $(NAME)

# define & include the necessary modules- - - - - - - - - - - - - - - - - - -
# each module outputs some macros to be used here:
# *OBJ is the final object(s) / library
# *LIB is the external libraries + -L< libdirs >
# *H   is the list of all include files
# *INC is the -I< include directories >

# core SMS++
SMS++SDR = ../../SMS++
include $(SMS++SDR)/lib/makefile-c

# BundleSolver, which already includes MILPSolver (and embeds BundleSolverML
# when Torch is available)
BNDSLVSDR = ..
include $(BNDSLVSDR)/makefile-s

# main module (linking phase) - - - - - - - - - - - - - - - - - - - - - - - -

# object files
MOBJ =  $(BNDSLVOBJ) $(SMS++OBJ)

# libraries
MLIB =  $(BNDSLVLIB) $(SMS++LIB)

# without Torch there is no BundleSolverML to test
ifneq ($(BNDSLVML),)
$(DIR)/BundleSolverML_test: $(MOBJ) $(DIR)/test.o
	$(CC) -o $@ $(DIR)/test.o $(MOBJ) $(MLIB) $(SW)

$(DIR)/LSTMBlock_test: $(MOBJ) $(DIR)/LSTMBlock_test.o
	$(CC) -o $@ $(DIR)/LSTMBlock_test.o $(MOBJ) $(MLIB) $(SW)

$(DIR)/BundleSolverMLCheckpoint_test: $(MOBJ) \
	$(DIR)/BundleSolverMLCheckpoint_test.o
	$(CC) -o $@ $(DIR)/BundleSolverMLCheckpoint_test.o $(MOBJ) $(MLIB) \
	$(SW)
else
$(MLNAME):
	@echo "$@ is not built: Torch is not found [see Torch_ROOT]"
endif

$(DIR)/zeroth_quadratic_test: $(MOBJ) $(DIR)/test_zeroth_quadratic.o
	$(CC) -o $@ $(DIR)/test_zeroth_quadratic.o $(MOBJ) $(MLIB) $(SW)

$(DIR)/zeroth_quadratic_e2e_test: $(MOBJ) $(DIR)/test_zeroth_quadratic_e2e.o
	$(CC) -o $@ $(DIR)/test_zeroth_quadratic_e2e.o $(MOBJ) $(MLIB) $(SW)

$(DIR)/xref_tol_test: $(MOBJ) $(DIR)/test_xref_tol.o
	$(CC) -o $@ $(DIR)/test_xref_tol.o $(MOBJ) $(MLIB) $(SW)

$(DIR)/master_accuracy_test: $(MOBJ) $(DIR)/test_master_accuracy.o
	$(CC) -o $@ $(DIR)/test_master_accuracy.o $(MOBJ) $(MLIB) $(SW)

$(DIR)/trgt_mng_test: $(MOBJ) $(DIR)/test_trgt_mng.o
	$(CC) -o $@ $(DIR)/test_trgt_mng.o $(MOBJ) $(MLIB) $(SW)

$(DIR)/dual_feasible_test: $(MOBJ) $(DIR)/test_dual_feasible.o
	$(CC) -o $@ $(DIR)/test_dual_feasible.o $(MOBJ) $(MLIB) $(SW)

$(DIR)/var_change_test: $(MOBJ) $(DIR)/test_var_change.o
	$(CC) -o $@ $(DIR)/test_var_change.o $(MOBJ) $(MLIB) $(SW)

$(DIR)/mpb_supports_test: $(MOBJ) $(DIR)/test_mpb_supports.o
	$(CC) -o $@ $(DIR)/test_mpb_supports.o $(MOBJ) $(MLIB) $(SW)

$(DIR)/support_change_test: $(MOBJ) $(DIR)/test_support_change.o
	$(CC) -o $@ $(DIR)/test_support_change.o $(MOBJ) $(MLIB) $(SW)

$(DIR)/m1_m2_test: $(MOBJ) $(DIR)/test_m1_m2.o
	$(CC) -o $@ $(DIR)/test_m1_m2.o $(MOBJ) $(MLIB) $(SW)

$(DIR)/compute_lock_test: $(MOBJ) $(DIR)/test_compute_lock.o
	$(CC) -o $@ $(DIR)/test_compute_lock.o $(MOBJ) $(MLIB) $(SW)

$(DIR)/reattach_test: $(MOBJ) $(DIR)/test_reattach.o
	$(CC) -o $@ $(DIR)/test_reattach.o $(MOBJ) $(MLIB) $(SW)

$(DIR)/pool_removed_test: $(MOBJ) $(DIR)/test_pool_removed.o
	$(CC) -o $@ $(DIR)/test_pool_removed.o $(MOBJ) $(MLIB) $(SW)

# the limits on the threads and on the address space of a process, set by
# setrlimit() of <sys/resource.h>, which Windows does not have, MSYS2
# included [see test_thread_limit.cpp]
RLIMIT_PRESENT := $(shell $(CC) -E -x c++ -include sys/resource.h \
	/dev/null > /dev/null 2>&1 && echo yes)
ifneq ($(RLIMIT_PRESENT),)
    NAME += thread_limit_test
debug debug_asan release: $(DIR)/thread_limit_test
endif

$(DIR)/thread_limit_test: $(MOBJ) $(DIR)/test_thread_limit.o
	$(CC) -o $@ $(DIR)/test_thread_limit.o $(MOBJ) $(MLIB) $(SW)

$(DIR)/integer_test: $(MOBJ) $(DIR)/test_integer.o
	$(CC) -o $@ $(DIR)/test_integer.o $(MOBJ) $(MLIB) $(SW)

$(DIR)/cutoff_test: $(MOBJ) $(DIR)/test_cutoff.o
	$(CC) -o $@ $(DIR)/test_cutoff.o $(MOBJ) $(MLIB) $(SW)

$(DIR)/value_estimate_test: $(MOBJ) $(DIR)/test_value_estimate.o
	$(CC) -o $@ $(DIR)/test_value_estimate.o $(MOBJ) $(MLIB) $(SW)

$(DIR)/fmod_weight_test: $(MOBJ) $(DIR)/test_fmod_weight.o
	$(CC) -o $@ $(DIR)/test_fmod_weight.o $(MOBJ) $(MLIB) $(SW)

$(DIR)/set_Block_lock_test: $(MOBJ) $(DIR)/test_set_Block_lock.o
	$(CC) -o $@ $(DIR)/test_set_Block_lock.o $(MOBJ) $(MLIB) $(SW)

$(DIR)/linear_constraints_test: $(MOBJ) $(DIR)/test_linear_constraints.o
	$(CC) -o $@ $(DIR)/test_linear_constraints.o $(MOBJ) $(MLIB) $(SW)

$(DIR)/easy_tminor_test: $(MOBJ) $(DIR)/test_easy_tminor.o
	$(CC) -o $@ $(DIR)/test_easy_tminor.o $(MOBJ) $(MLIB) $(SW)

$(DIR)/partial_dual_test: $(MOBJ) $(DIR)/test_partial_dual.o
	$(CC) -o $@ $(DIR)/test_partial_dual.o $(MOBJ) $(MLIB) $(SW)

$(DIR)/time_limit_test: $(MOBJ) $(DIR)/test_time_limit.o
	$(CC) -o $@ $(DIR)/test_time_limit.o $(MOBJ) $(MLIB) $(SW)

$(DIR)/mp_recovery_test: $(MOBJ) $(DIR)/test_mp_recovery.o
	$(CC) -o $@ $(DIR)/test_mp_recovery.o $(MOBJ) $(MLIB) $(SW)

$(DIR)/inexact_master_test: $(MOBJ) $(DIR)/test_inexact_master.o
	$(CC) -o $@ $(DIR)/test_inexact_master.o $(MOBJ) $(MLIB) $(SW)

$(DIR)/aggregation_test: $(MOBJ) $(DIR)/test_aggregation.o
	$(CC) -o $@ $(DIR)/test_aggregation.o $(MOBJ) $(MLIB) $(SW)

$(DIR)/recovery_master_test: $(MOBJ) $(DIR)/test_recovery_master.o
	$(CC) -o $@ $(DIR)/test_recovery_master.o $(MOBJ) $(MLIB) $(SW)

$(DIR)/tscale_test: $(MOBJ) $(DIR)/test_tscale.o
	$(CC) -o $@ $(DIR)/test_tscale.o $(MOBJ) $(MLIB) $(SW)

# dependencies: every .o from its .cpp + every recursively included .h- - - -

# include directives
MINC =  $(SMS++INC) $(BNDSLVINC)

# includes
MH =    $(SMS++H) $(BNDSLVH)

# compile command

$(DIR)/test.o: $(DIR)/test.cpp $(MH)
	$(CC) -c $*.cpp -o $@ $(MINC) $(SW)

$(DIR)/LSTMBlock_test.o: $(DIR)/LSTMBlock_test.cpp $(MH)
	$(CC) -c $*.cpp -o $@ $(MINC) $(SW)

$(DIR)/BundleSolverMLCheckpoint_test.o: \
	$(DIR)/BundleSolverMLCheckpoint_test.cpp $(MH)
	$(CC) -c $*.cpp -o $@ $(MINC) $(SW)

$(DIR)/test_zeroth_quadratic.o: $(DIR)/test_zeroth_quadratic.cpp $(MH)
	$(CC) -c $*.cpp -o $@ $(MINC) $(SW)

$(DIR)/test_zeroth_quadratic_e2e.o: $(DIR)/test_zeroth_quadratic_e2e.cpp $(MH)
	$(CC) -c $*.cpp -o $@ $(MINC) $(SW)

$(DIR)/test_xref_tol.o: $(DIR)/test_xref_tol.cpp $(MH)
	$(CC) -c $*.cpp -o $@ $(MINC) $(SW)

$(DIR)/test_master_accuracy.o: $(DIR)/test_master_accuracy.cpp $(MH)
	$(CC) -c $*.cpp -o $@ $(MINC) $(SW)

$(DIR)/test_m1_m2.o: $(DIR)/test_m1_m2.cpp $(MH)
	$(CC) -c $*.cpp -o $@ $(MINC) $(SW)

$(DIR)/test_compute_lock.o: $(DIR)/test_compute_lock.cpp $(MH)
	$(CC) -c $*.cpp -o $@ $(MINC) $(SW)

$(DIR)/test_reattach.o: $(DIR)/test_reattach.cpp $(MH)
	$(CC) -c $*.cpp -o $@ $(MINC) $(SW)

$(DIR)/test_pool_removed.o: $(DIR)/test_pool_removed.cpp $(MH)
	$(CC) -c $*.cpp -o $@ $(MINC) $(SW)

$(DIR)/test_thread_limit.o: $(DIR)/test_thread_limit.cpp $(MH)
	$(CC) -c $*.cpp -o $@ $(MINC) $(SW)

$(DIR)/test_integer.o: $(DIR)/test_integer.cpp $(MH)
	$(CC) -c $*.cpp -o $@ $(MINC) $(SW)

$(DIR)/test_cutoff.o: $(DIR)/test_cutoff.cpp $(MH)
	$(CC) -c $*.cpp -o $@ $(MINC) $(SW)

$(DIR)/test_value_estimate.o: $(DIR)/test_value_estimate.cpp $(MH)
	$(CC) -c $*.cpp -o $@ $(MINC) $(SW)

$(DIR)/test_fmod_weight.o: $(DIR)/test_fmod_weight.cpp $(MH)
	$(CC) -c $*.cpp -o $@ $(MINC) $(SW)

$(DIR)/test_set_Block_lock.o: $(DIR)/test_set_Block_lock.cpp $(MH)
	$(CC) -c $*.cpp -o $@ $(MINC) $(SW)

$(DIR)/test_linear_constraints.o: $(DIR)/test_linear_constraints.cpp $(MH)
	$(CC) -c $*.cpp -o $@ $(MINC) $(SW)

$(DIR)/test_easy_tminor.o: $(DIR)/test_easy_tminor.cpp $(MH)
	$(CC) -c $*.cpp -o $@ $(MINC) $(SW)

$(DIR)/test_partial_dual.o: $(DIR)/test_partial_dual.cpp $(MH)
	$(CC) -c $*.cpp -o $@ $(MINC) $(SW)

$(DIR)/test_time_limit.o: $(DIR)/test_time_limit.cpp $(MH)
	$(CC) -c $*.cpp -o $@ $(MINC) $(SW)

$(DIR)/test_mp_recovery.o: $(DIR)/test_mp_recovery.cpp $(MH)
	$(CC) -c $*.cpp -o $@ $(MINC) $(SW)

$(DIR)/test_inexact_master.o: $(DIR)/test_inexact_master.cpp $(MH)
	$(CC) -c $*.cpp -o $@ $(MINC) $(SW)

$(DIR)/test_aggregation.o: $(DIR)/test_aggregation.cpp $(MH)
	$(CC) -c $*.cpp -o $@ $(MINC) $(SW)

$(DIR)/test_recovery_master.o: $(DIR)/test_recovery_master.cpp $(MH)
	$(CC) -c $*.cpp -o $@ $(MINC) $(SW)

$(DIR)/test_dual_feasible.o: $(DIR)/test_dual_feasible.cpp $(MH)
	$(CC) -c $*.cpp -o $@ $(MINC) $(SW)

$(DIR)/test_var_change.o: $(DIR)/test_var_change.cpp $(MH)
	$(CC) -c $*.cpp -o $@ $(MINC) $(SW)

$(DIR)/test_mpb_supports.o: $(DIR)/test_mpb_supports.cpp $(MH)
	$(CC) -c $*.cpp -o $@ $(MINC) $(SW)

$(DIR)/test_support_change.o: $(DIR)/test_support_change.cpp $(MH)
	$(CC) -c $*.cpp -o $@ $(MINC) $(SW)

$(DIR)/test_trgt_mng.o: $(DIR)/test_trgt_mng.cpp $(MH)
	$(CC) -c $*.cpp -o $@ $(MINC) $(SW)

$(DIR)/test_tscale.o: $(DIR)/test_tscale.cpp $(MH)
	$(CC) -c $*.cpp -o $@ $(MINC) $(SW)

# distclean target- - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

distclean: clean

# phony targets - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

.PHONY: debug debug_asan release clean distclean

############################ End of makefile #################################
