##############################################################################
################################ makefile ####################################
##############################################################################
#                                                                            #
#   makefile of BundleSolver and ParallelBundleSolver                        #
#                                                                            #
#   The makefile takes in input the -I directives for all the external       #
#   libraries needed by BundleSolver, i.e., core SMS++.                      #
#                                                                            #
#   Note that, conversely, $(SMS++INC) is also assumed to include any        #
#   -I directive corresponding to external libraries needed by SMS++, at     #
#   least to the extent in which they are needed by the parts of SMS++       #
#   used by BundleSolver.                                                    #
#                                                                            #
#   Input:  $(CC)          = compiler command                                #
#           $(SW)          = compiler options                                #
#           $(SMS++INC)    = the -I$( core SMS++ include directory )         #
#           $(SMS++OBJ)    = the core SMS++ library                          #
#           $(MILPSINC)    = the -I$( MILPSolver include directory )         #
#           $(MILPSH)      = the .h files to include for MILPSolver          #
#           $(BNDSLVSDR)   = the directory where the source is               #
#                                                                            #
#   Output: $(BNDSLVOBJ)   = the final object(s) / library                   #
#           $(BNDSLVH)     = the .h files to include                         #
#           $(BNDSLVINC)   = the -I$( source directory )                     #
#           $(BNDSLVPLGLIB) = the libraries of BundleSolverML (Torch)        #
#                                                                            #
#                             Antonio Frangioni                              #
#                         Dipartimento di Informatica                        #
#                             Universita' di Pisa                            #
#                                                                            #
##############################################################################

# macros to be exported - - - - - - - - - - - - - - - - - - - - - - - - - - -

BNDSLVOBJ = $(BNDSLVSDR)/obj/ParallelBundleSolver.o \
	$(BNDSLVSDR)/obj/BundleSolver.o

BNDSLVINC = -I$(BNDSLVSDR)/include

BNDSLVH   = $(BNDSLVSDR)/include/ParallelBundleSolver.h \
	$(BNDSLVSDR)/include/BundleSolver.h

# BundleSolverML requires Torch: it is only compiled if $(BNDSLVML) is
# set (see makefile-c / makefile-s), in which case $(libTorchINC) is the
# -I< include directories > for Torch and $(libTorchLIB) its libraries;
# it is in $(BNDSLVOBJ), with Torch in $(BNDSLVPLGLIB), and where the
# library of the module is made it goes in a plugin of its own instead, so
# that Torch is loaded only when BundleSolverML is asked for [see
# SMSppSOplugin in makefile-shared of SMS++]
BNDSLVPLGLIB =
ifdef BNDSLVML
    $(eval $(call SMSppSOplugin,BNDSLV,$(BNDSLVSDR),BundleSolverML, \
	$(BNDSLVSDR)/obj/BundleSolverML.o,$(libTorchLIB)))
    BNDSLVH += $(BNDSLVSDR)/include/BundleSolverML.h
endif

# the C++20 module smspp.bundlesolver - - - - - - - - - - - - - - - - - - - -
# [see makefile-mod of SMS++]

$(eval $(call SMSppMODrule,BNDSLV,$(BNDSLVSDR),BundleSolver,\
	smspp.bundlesolver,MILPS))

# clean - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

clean::
	rm -f $(BNDSLVOBJ) $(BNDSLVSDR)/*~

# dependencies: every .o from its .cpp + every recursively included .h- - - -

$(BNDSLVSDR)/obj/ParallelBundleSolver.o: \
	$(BNDSLVSDR)/src/ParallelBundleSolver.cpp \
	$(BNDSLVH) $(SMS++OBJ) $(MILPSH)
	$(CC) -c $(BNDSLVSDR)/src/ParallelBundleSolver.cpp -o $@ \
	$(BNDSLVINC) $(SMS++INC) $(MILPSINC) $(SW)

$(BNDSLVSDR)/obj/BundleSolver.o: $(BNDSLVSDR)/src/BundleSolver.cpp \
	$(BNDSLVSDR)/include/BundleSolver.h $(SMS++OBJ) $(MILPSH)
	$(CC) -c $(BNDSLVSDR)/src/BundleSolver.cpp -o $@ \
	$(BNDSLVINC) $(SMS++INC) $(MILPSINC) $(SW)

ifdef BNDSLVML
$(BNDSLVSDR)/obj/BundleSolverML.o: $(BNDSLVSDR)/src/BundleSolverML.cpp \
	$(BNDSLVSDR)/include/BundleSolverML.h \
	$(BNDSLVSDR)/include/BundleSolver.h $(SMS++OBJ) $(MILPSH)
	$(CC) -c $(BNDSLVSDR)/src/BundleSolverML.cpp -o $@ $(BNDSLVINC) \
	$(SMS++INC) $(MILPSINC) $(libTorchINC) $(SW)
endif

########################## End of makefile ###################################
