/*--------------------------------------------------------------------------*/
/*----------------------- File BundleSolver.h ------------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for the BundleSolver class, which implements the
 * Solver interface, in particular in its CDASolver version, using a
 * "Generalized Bundle" algorithm for the solution of convex nondifferentiable
 * problems.
 *
 * The user is assumed to be familiar with the algorithm: refer to
 *
 *  A. Frangioni "Generalized Bundle Methods"
 *  SIAM Journal on Optimization 13(1), 117--156, 2002
 *
 * available at
 *
 *  http://www.di.unipi.it/~frangio/abstracts.html#SIOPT02
 *
 * or
 *
 *  A. Frangioni "Standard Bundle Methods: Untrusted Models and Duality"
 *  in Numerical Nonsmooth Optimization: State of the Art Algorithms,
 *  A.M. Bagirov, M. Gaudioso, N. Karmitsa, M. Mäkelä, S. Taheri (Eds.),
 *  61 - 116, Springer, 2020
 *
 * available at
 *
 *  http://www.di.unipi.it/~frangio/abstracts.html#NDOB18
 *
 * In particular, BundleSolver implements the Incremental version of
 * the (Generalized) Proximal Bundle approach using upper models (for all the
 * components that provide a Lipschitz constant) described in
 *
 *  W. van Ackooij, A. Frangioni "Incremental Bundle Methods Using Upper
 *  Models" SIAM Journal on Optimization 28(1), 379 – 410, 2018
 *
 * available at
 *
 *  http://www.di.unipi.it/~frangio/abstracts.html#SIOPT16
 *
 * BundleSolver is capable of solving any Block such that:
 *
 * - only has "continuous" ColVariable (is_integer() == false), or has the
 *   integer ones treated as such (intIntVars == 0, the default), unless
 *   they are kept integer with intIntVars == 1 [see intIntVars];
 *
 * - has no Constraint, except possibly BoxConstraint (any bounds L <= U on
 *   the ColVariable), and any Constraint the Solver of the primal
 *   Master Problem (intMPPrimal == 1) can read, possibly on Variable of the
 *   Block other than the ColVariable of the components, since the primal
 *   Master Problem hosts the Block [see host_Block()]; with the dual one,
 *   only FRowConstraint containing a LinearFunction of the ColVariable,
 *   which it has as multipliers;
 *
 * - either its Objective is a FRealObjective containing a C05Function, and
 *   it has no sub-Block;
 *
 * - or its Objective is a FRealObjective containing a LinearFunction or a
 *   DQuadFunction (or is empty), the "0-th component" of the sum, and each
 *   of its sub-Block has no Constraint and Variable, and its Objective is a
 *   FRealObjective containing a C05Function [see the comments to the class
 *   for the details].
 *
 * A special treatment is given to the case where some of the C05Function
 * actually are LagBFunction whose inner Block only contains ColVariable, whose
 * Objective is linear (a FRealObjective containing a LinearFunction) and whose
 * Constraint are linear (either FRowConstraint containing a LinearFunction, or
 * BoxConstraint). These can be passed to the Master Problem of the bundle
 * algorithm as "easy components", see
 *
 *   A. Frangioni, E. Gorgone "Bundle Methods for Sum-Functions
 *   with "Easy" Components: Applications to Multicommodity Network Design"
 *   Mathematical Programming 145(1), 133 – 161, 2014
 *
 * available at
 *
 *  http://www.di.unipi.it/~frangio/abstracts.html#MP11c
 *
 * In that case, the LagBFunction is never evaluated, which means that there is
 * no need for a Solver to be attached to the inner Block.
 *
 * If the Block has multiple Objective (that is, it has sub-Block whose
 * Objective is a FRealObjective containing a C05Function), a very strong
 * assumption is required on them:
 *
 *     ALL THE Function IN THE Objective HAVE EXACTLY THE SAME SET OF
 *     "ACTIVE" Variable, ORDERED IN THE SAME WAY, AT ALL TIMES; THIS MEANS
 *     THAT IF THE SET OF "ACTIVE" Variable IS MODIFIED FOR ONE OF THE
 *     Function, IT MUST BE MODIFIED FOR ALL OF THEM AT THE SAME TIME
 *
 * The only exception is that
 *
 *     THE Objective OF THE Block CAN BE EMPTY, I.E., EITHER THERE IS NO
 *     Objective, OR THE FRealObjective HAS NO Function, OR THE
 *     LinearFunction IN THE FRealObjective HAS EXACTLY ZERO "ACTIVE"
 *     Variable; IN THE LATTER CASE, THE SET OF "ACTIVE" Variable IN THE
 *     LinearFunction MUST NEVER CHANGE
 *
 * To ensure that the rule about the list of "ACTIVE" Variable in the
 * (multiple) Objective is respected, an analogous very strong assumption is
 * made on the Modification that change that:
 *
 *     ALL THE Modification THAT CHANGE THE "ACTIVE" Variable MUST BE
 *     BUNCHED TOGETHER IN A SINGLE GroupModification. THIS MUST CONTAIN
 *     EXACTLY AS MANY Modification AS THERE ARE sub-Block (AND, THEREFORE,
 *     DIFFERENT OBJECTIVE), PLUS ONE IF THE (LinearFunction IN THE)
 *     Objective OF THE Block IS NOT EMPTY. ALL Modification MUST BE OF
 *     THE VERY SAME TYPE, I.E., EITHER ALL C05FunctionModVarsAddd, OR ALL
 *     C05FunctionModVarsRngd, OR ALL C05FunctionModVarsSbst, AND THEY MUST
 *     CHANGE THE "ACTIVE" Variable IN PRECISELY THE SAME WAY.
 *
 * \author Enrico Calandrini \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \author Antonio Frangioni \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \author Donato Meoli \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \copyright &copy; by Enrico Calandrini, Antonio Frangioni, Donato Meoli
 */
/*--------------------------------------------------------------------------*/
/*----------------------------- DEFINITIONS --------------------------------*/
/*--------------------------------------------------------------------------*/

#ifndef __BundleSolver
 #define __BundleSolver
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include <array>
#include <cmath>
#include <chrono>
#include <queue>
#include <memory>
#include <future>
#include <random>
#include <set>
#include <unordered_map>
#include <unordered_set>

#include "CDASolver.h"

#include "C05Function.h"
#include "LinearFunction.h"

#include "DQuadFunction.h"

#include "Block.h"
#include "ColVariable.h"
#include "FRealObjective.h"
#include "FRowConstraint.h"

#include "MILPSolver.h"

#include "C05SumFunction.h"

#include "MasterProblemBlock.h"

/*--------------------------------------------------------------------------*/
/*-------------------------- NAMESPACE & USING -----------------------------*/
/*--------------------------------------------------------------------------*/

/// namespace for the Structured Modeling System++ (SMS++)
namespace SMSpp_di_unipi_it
{
 class BundleSolverState;     // forward declaration of the state

/*--------------------------------------------------------------------------*/
/*------------------------------- CLASSES ----------------------------------*/
/*--------------------------------------------------------------------------*/
/** @defgroup BundleSolver_CLASSES Classes in BundleSolver.h
 *  @{ */

/*--------------------------------------------------------------------------*/
/*------------------------- CLASS BundleSolver -----------------------------*/
/*--------------------------------------------------------------------------*/
/*--------------------------- GENERAL NOTES --------------------------------*/
/*--------------------------------------------------------------------------*/
/// A CDASolver using a (Generalized) Bundle algorithm
/** BundleSolver implements the Solver interface, in particular
 * in its CDASolver version, using a "Generalized Bundle" algorithm.
 *
 * The user is assumed to be familiar with the algorithm: refer to
 *
 *  A. Frangioni "Generalized Bundle Methods"
 *  SIAM Journal on Optimization 13(1), p. 117 - 156, 2002
 *
 * available at
 *
 *  http://www.di.unipi.it/~frangio/abstracts.html#SIOPT02
 *
 * or
 *
 *  A. Frangioni "Standard Bundle Methods: Untrusted Models and Duality"
 *  in Numerical Nonsmooth Optimization: State of the Art Algorithms,
 *  A.M. Bagirov, M. Gaudioso, N. Karmitsa, M. Mäkelä, S. Taheri (Eds.),
 *  61 - 116, Springer, 2020
 *
 * available at
 *
 *  http://www.di.unipi.it/~frangio/abstracts.html#NDOB18
 *
 * In particular, BundleSolver implements the Incremental version of
 * the (Generalized) Proximal Bundle approach using upper models (for all the
 * components that provide a Lipschitz constant) described in
 *
 *  W. van Ackooij, A. Frangioni "Incremental Bundle Methods Using Upper
 *  Models" SIAM Journal on Optimization 28(1), 379 – 410, 2018
 *
 * available at
 *
 *  http://www.di.unipi.it/~frangio/abstracts.html#SIOPT16
 *
 * BundleSolver is capable of solving any Block such that:
 *
 * - only has "continuous" ColVariable (is_integer() == false), or has the
 *   integer ones treated as such unless intIntVars == 1 [see intIntVars],
 *   whose own bounds (those of their type, e.g., [ -1 , 1 ] for a unitary
 *   one) enter the box of the master as those of the Constraint below;
 *
 * - has no Constraint, except possibly NNConstraint (bounds >= 0) or
 *   BoxConstraint (any bounds L <= U, which together with those of the
 *   ColVariable make the box of the master [see effective_bounds()]), and
 *   FRowConstraint containing a LinearFunction of the ColVariable that the
 *   C05Function have, which the Master Problem has as rows (the primal
 *   one) or as multipliers in the aggregate (the dual one); what is
 *   minimized is then the function plus the indicator of the set they
 *   define, i.e., + INF out of it, so that a starting point out of it is
 *   left at the first serious step, the points the master problem gives
 *   being in it;
 *
 * - the Objective of the Block and of all the sub-Block must be all
 *   FRealObjective containing a C05Function, and:
 *
 *   = either the Objective of the Block is a "generic" C05Function and the
 *     Block has no sub-Block;
 *
 *   = or the Objective of the Block is a LinearFunction or a DQuadFunction
 *     (or is empty, which is taken to be the constantly 0 LinearFunction),
 *     the "0-th component" of the sum, and each of its sub-Block
 *     has no Constraint and Variable and its Objective is a "generic"
 *     C05Function; if the DQuadFunction has some positive quadratic
 *     coefficient, a true lower bound of the Block [see
 *     set_valid_lower_bound() in Block.h] has to be one of the function
 *     without the quadratic part of the DQuadFunction, i.e., of its linear
 *     part plus the other components, which is also one of the function;
 *     the master bounds the model of the former with it [see
 *     global_LB_row()], and a bound of the whole function may cut off the
 *     optimum, hence if none of the former is known none has to be set;
 *     a DQuadFunction as the 0-th component also requires that every
 *     other component, and every group of them [see dblCmpAggr], has all
 *     the Variable active in the same order (the "dense" Lambda),
 *     otherwise set_Block() [aggregate_components()] throws
 *     std::logic_error;
 *
 * - all the C05Function in all the Objective are either all convex or all
 *   concave (note that a linear function is both convex and concave and
 *   therefore is fine in both cases), and so is the DQuadFunction of the
 *   0-th component, if any: its quadratic coefficients are all nonnegative
 *   with convex sub-Block and all nonpositive with concave ones.
 *
 * A special treatment is given to the case where some of the C05Function
 * actually are LagBFunction whose inner Block only contains ColVariable, whose
 * Objective is linear (a FRealObjective containing a LinearFunction) and whose
 * Constraint are linear (either FRowConstraint containing a LinearFunction, or
 * OneVarConstraint). These can be passed to the Master Problem of the bundle
 * algorithm as "easy components", see
 *
 *   A. Frangioni, E. Gorgone "Bundle Methods for Sum-Functions
 *   with "Easy" Components: Applications to Multicommodity Network Design"
 *   Mathematical Programming 145(1), 133–161, 2014
 *
 * available at
 *
 *  http://www.di.unipi.it/~frangio/abstracts.html#MP11c
 *
 * In that case, the LagBFunction is never evaluated, which means that there is
 * no need for a Solver to be attached to the inner Block.
 *
 * If the Block has multiple Objective (that is, it has sub-Block whose
 * Objective FRealObjective containing a C05Function), a very strong assumption
 * is required on them:
 *
 *     ALL THE Function IN THE Objective HAVE EXACTLY THE SAME SET OF
 *     "ACTIVE" Variable, ORDERED IN THE SAME WAY, AT ALL TIMES; THIS MEANS
 *     THAT IF THE SET OF "ACTIVE" Variable IS MODIFIED FOR ONE OF THE
 *     Function, IT MUST BE MODIFIED FOR ALL OF THEM AT THE SAME TIME
 *
 * The only exception is that
 *
 *     THE Objective OF THE Block CAN BE EMPTY, I.E., EITHER THERE IS NO
 *     Objective, OR THE FRealObjective HAS NO Function, OR THE
 *     LinearFunction IN THE FRealObjective HAS EXACTLY ZERO "ACTIVE"
 *     Variable; IN THE LATTER CASE, THE SET OF "ACTIVE" Variable IN THE
 *     LinearFunction MUST NEVER CHANGE
 *
 * To ensure that the rule about the list of "ACTIVE" Variable in the
 * (multiple) Objective is respected, an analogous very strong assumption is
 * made on the Modification that change that:
 *
 *     IF THE Block HAS MORE THAN ONE C05Function, THAT IS, IT HAS A
 *     NON-EMPTY SET OF sub-Block AND THE (LinearFunction IN THE)
 *     Objective OF THE Block IS NOT EMPTY, THEN THE FunctionModVar THAT
 *     CHANGE THE "ACTIVE" Variable MUST BE BUNCHED TOGETHER IN A SINGLE
 *     GroupModification. THIS MUST CONTAIN EXACTLY AS MANY Modification AS
 *     THERE ARE C05Function, I.E., THE NUMBER OF sub-Block PLUS ONE IF
 *     THE (LinearFunction IN THE) Objective OF THE Block IS NOT EMPTY. ALL
 *     Modification MUST BE OF THE VERY SAME TYPE, I.E., EITHER ALL
 *     C05FunctionModVarsAddd, OR ALL C05FunctionModVarsRngd, OR ALL
 *     C05FunctionModVarsSbst, AND THEY MUST CHANGE THE "ACTIVE" Variable IN
 *     PRECISELY THE SAME WAY.
 *
 * Failure to comply with the above rules will result in an exception being
 * thrown, either at set_Block() time (if the rules are violated from the
 * start), or when the offending Modification is processed. */

class BundleSolver : public CDASolver {

/*--------------------------------------------------------------------------*/
/*----------------------- PUBLIC PART OF THE CLASS -------------------------*/
/*--------------------------------------------------------------------------*/

public:

/*--------------------------------------------------------------------------*/
/*---------------------------- PUBLIC TYPES --------------------------------*/
/*--------------------------------------------------------------------------*/
/** @name Public Types
 *
 * "Import" basic types from Function, C05Function.
 *
 *  @{ */

 using Index = Function::Index;
 using c_Index = Function::c_Index;

 using Range = Function::Range;
 using c_Range = Function::c_Range;

 using Subset = Function::Subset;
 using c_Subset = Function::c_Subset;

 using VarValue = Function::FunctionValue;
 using c_VarValue = Function::c_FunctionValue;

 using Vec_VarValue = Function::Vec_FunctionValue;
 using c_Vec_VarValue = Function::c_Vec_FunctionValue;

 using LinearCombination = C05Function::LinearCombination;
 using c_LinearCombination = C05Function::c_LinearCombination;

/*----------------------------- CONSTANTS ----------------------------------*/

 static constexpr auto NaNshift
                              = std::numeric_limits< VarValue >::quiet_NaN();
 ///< convenience constexpr for "NaN", *not* to be used with ==

 static constexpr auto INFshift = Inf< VarValue >();
 ///< convenience constexpr for "Infty"

/*--------------------------------------------------------------------------*/
 /// public enum for the int algorithmic parameters
 /** Public enum describing the different algorithmic parameters of int type
  * that BundleSolver has in addition to these of CDASolver. The
  * value intLastBndSlvPar is provided so that the list can be easily further
  * extended by derived classes. */

 enum int_par_type_BndSlv {

 intBPar1 = intLastParCDAS ,
 ///< remove linearizations unused for more than this consecutive iterations

 intBPar2 ,  ///< max number linearizations per component

 intBPar3 ,  ///< max number of new linearizations per iteration per component

 intBPar4 ,  ///< min number of new linearizations per iteration per component

 intBPar6 ,  ///< control how the min/max number of new linearizations changes

 intBPar7 ,  ///< how well-behaved GBS is w.r.t. other Solver

 intMnSSC ,  ///< minimum number of consecutive Serious Steps

 intMnNSC ,  ///< minimum number of consecutive Null Steps

 inttSPar1 ,  ///< first t-strategy parameter

 intMaxNrEvls ,  ///< max number of function evaluation for each iteration

 intDoEasy ,  ///< whether "easy" components are considered

 intWZNorm ,  ///< how to compute the norm of z*

 intFrcLstSS ,  ///< whether to force the last step to be a SS

 intTrgtMng ,   ///< how to manage targets and accuracy in the functions

 intMPStbl ,  ///< type of stabilization for the master problem

 intMPPrimal ,  ///< whether the MP is in its primal or dual form

 intRstAlg ,  ///< reset parameter

 intMPV2Form ,  ///< MP storage frame: displacement or iterate form

 intMPHScaling ,  ///< bit-wise scaling of hard-component PFBs

 intMaxLevelNR ,  ///< maximum number of NR steps allowed

 intCmpAggrSeed ,  ///< seed of the assignment to the aggregated components

 intCmpAggrRule ,  ///< how the components are assigned to the aggregated ones

 intTDisc ,        ///< iterations of the discovery of t, doubly stabilized

 intIntVars ,      ///< whether the integer Variable are kept integer

 intXtrLife ,      ///< zero-multiplier age that removes an extra item

 intXtrOnNS ,      ///< extra items fetched only after a null step

 intMPFixQuad ,    ///< t out of the quadratic term of the dual MP

 intMPAlphaRef ,   ///< moves of the reference between exact constants

 intBoxLB ,        ///< which lower bound over the box of the variables

 intPoolSep ,      ///< separation from the global pools before the oracle

 intTScale ,       ///< t parameters relative to a reference value of t

 intIncrOrder ,    ///< order of the incremental evaluation

 intVrtMng ,       ///< how long the vertical linearizations are kept

 intMPSupports ,   ///< rows of the master on the supports of the components

 intLastBndSlvPar  ///< first allowed new int parameter for derived classes
                   /**< Convenience value for easily allow derived classes
                    * to extend the set of int algorithmic parameters. */

 };  // end( int_par_type_BndSlv )

/*--------------------------------------------------------------------------*/
 /// public enum for the double algorithmic parameters
 /** Public enum describing the different algorithmic parameters of double
  * type that BundleSolver has in addition to these of CDASolver. The
  * value dblLastBndSlvPar is provided so that the list can be easily further
  * extended by derived classes. */

 enum dbl_par_type_BndSlv {
  dblNZEps = dblLastParCDAS ,
               ///< parameter for declaring z* "almost 0"

  dbltStar ,   ///< optimality parameter: "scaling" of the linearizations

  dblMinNrEvls ,  ///< min fraction of components to evaluate at each iter.

  dblBPar5 ,   ///< see intBPar6 above

  dblm1 ,      ///< m1 factor in NS/SS decision

  dblm2 ,      ///< m2 factor in NS/SS decision

  dblm3 ,      ///< m3 factor in NS/SS decision

  dblmxIncr ,  ///< maximum increasing t-factor

  dblmnIncr ,  ///< minimum increasing t-factor

  dblmxDecr ,  ///< maximum decreasing t-factor

  dblmnDecr ,  ///< minimum decreasing t-factor

  dbltMaior ,  ///< maximum value of t

  dbltMinor ,  ///< minimum value of t

  dbltInit ,   ///< initial value of t

  dbltSPar2 ,  ///< numerical parameter for the long-term t-strategies

  dbltSPar3 ,  ///< numerical parameter for "small" heuristic-based t changes

  dblLStabM ,  ///< m_l factor for level stabilization updates

  dblLStabDlt ,   ///< exogenous Delta fraction when no reliable LB is known

  dblLStabIncr ,  ///< exogenous Delta increase factor after consecutive SS

  dblLStabSmall , ///< small model-error threshold for level Delta increases

  dblCmpAggr ,    ///< share of the components each aggregated one holds

  dblIncrCost ,   ///< how much evaluation a null step may defer, in masters

  dblIntRad ,     ///< growth of the region of the integer method

  dbltSPar4 ,     ///< numerical parameter of the cosine t-heuristic

  dbltEmpty ,     ///< t of the master problem while the bundle is empty
  dblIntFeasTol , ///< integrality tolerance of the integer master
  dblMPXRefTol ,  ///< tolerance of the lazy reference of the master
  dblPoolSepTol , ///< share of the margin a recovered row has to exceed

  dblRecMPThr ,   ///< share of the bounds that asks for the recovery master

  dblIncrPred ,   ///< weight of the predicted error of a deferred null step

  dbltSPar5 ,     ///< factor of the gate of Kiwiel's control at a NS

  dblCutOffGap ,  ///< margin of a cutoff reached by the stability centre

  dblMPAcc ,      ///< error of the master problem w.r.t. the required accuracy

  dblLastBndSlvPar ///< first allowed new double parameter for derived classes
                   /**< Convenience value for easily allow derived classes
                    * to extend the set of double algorithmic parameters. */

  };  // end( dbl_par_type_BndSlv )

/*--------------------------------------------------------------------------*/
 /// public enum for the string algorithmic parameters
 /** Public enum describing the different algorithmic parameters of string
  * type that BundleSolver has in addition to these of CDASolver. The
  * value strLastBndSlvPar is provided so that the list can be easily further
  * extended by derived classes. */

 enum str_par_type_BndSlv {
  strEasyCfg = strLastParCDAS ,  ///< string name for "easy" Configurations

  strHardCfg ,                   ///< string name for not-easy Configurations

  strMPBSolverCfg ,              ///< string name for Configuration of the
                                 ///  solver associated with the MPBlock

  strLastBndSlvPar ///< first allowed new string parameter for derived classes
                   /**< Convenience value for easily allow derived classes
                    * to extend the set of string algorithmic parameters. */
  };  // end( str_par_type_BndSlv )

/*--------------------------------------------------------------------------*/
 /// public enum for the vector-of-int parameters
 /** Public enum describing the different algorithmic parameters of
  * vector-of-int type that BundleSolver has in addition to these of
  * CDASolver. The value vintLastBndSlvPar is provided so that the list can be
  * easily further extended by derived classes. */

 enum vint_par_type_BndSlv {
  vintNoEasy = vintLastParCDAS ,
  ///< parameter for excluding certain components from being "easy"
  /**< The vector vintNoEasy is assumed to contain the indices (numbers in
   * 0, ..., total number of components - 1, ordered in increasing sense and
   * therefore not repeated) of the components of the problem that must not be
   * treated as "easy" even if they could. This clearly only applies if
   * intDoEasy != 0, for otherwise no component is ever treated as "easy".
   */

  vintLastBndSlvPar ///< first allowed new vector-of-int parameter
                    /**< Convenience value for easily allow derived classes
                     * to extend the set of vector-of-int parameters. */

  };  // end( vint_par_type_BndSlv )

/*--------------------------------------------------------------------------*/
 /// public enum for the vector-of-string parameters
 /** Public enum describing the different parameters of vector-of-string type
  * that BundleSolver has in addition to these of CDASolver. The
  * value vstrLastBndSlvPar is provided so that the list can be easily further
  * extended by derived classes. */

 enum vstr_par_type_BndSlv {
  vstrCmpCfg = vstrLastParCDAS ,
  ///< parameter for configuring (possibly) each component individually

  vstr_C05_SPAR_Names ,
  ///< string parameters names that are set differently to each C05Function

  vstr_C05_SPAR_Vals ,
  ///< baseline values for different string parameters to each C05Function

  vstr_C05_EI_SPAR_Names ,
  /**< string parameters names that are changed at every iteration and call
   * differently to each C05Function */

  vstr_C05_EI_SPAR_Vals ,
  /**< baseline values for string parameters changed at every iteration and
   * call differently to each C05Function */

  vstrNoEasy ,
  ///< parameter for excluding the components of given classes from "easy"
  /**< The vector vstrNoEasy is assumed to contain the classname() of the
   * components of the problem that must not be treated as "easy" even if
   * they could, in addition to those that vintNoEasy gives by index; see
   * set_par( std::vector< std::string > ) for what the class of a component
   * is. This clearly only applies if intDoEasy != 0, for otherwise no
   * component is ever treated as "easy". */

  vstrLastBndSlvPar ///< first allowed new vector-of-string parameter
                    /**< Convenience value for easily allow derived classes
                     * to extend the set of vector-of-string parameters. */

  };  // end( vstr_par_type_BndSlv )

/** @} ---------------------------------------------------------------------*/
/*--------------- CONSTRUCTING AND DESTRUCTING BundleSolver ----------------*/
/*--------------------------------------------------------------------------*/
/** @name Constructing and destructing BundleSolver
 *  @{ */

 /// constructor: ensure every field is initialized

 BundleSolver( void ) : CDASolver() , Result( kUnEval ) ,
  NumVar( 0 ) , NrFi( 0 ) , SCalls( 0 ) , ParIter( 0 ) , NrEasy( 0 ) ,
  LHasChgd( true ) , tHasChgd( true ) , MPchgs( 0 ) , G1Norm( 0 ) ,
  ScPr1( 0 ) , Alfa1( 0 ) , f_global_LB( -INFshift ) , t( 0 ) ,
  Prevt( NaNshift ) ,
  Sigma( 0 ) , DSTS( 0 ) , DeltaFi( 0 ) , EpsU( 0 ) , CSSCntr( 0 ) ,
  CNSCntr( 0 ) , TrueLB( false ) , SSDone( true ) , f_wFi( 0 ) ,
  f_lf( nullptr ) , f_convex( true ) , MasterPB( nullptr ) ,
  UpTrgt( 0 ) , LwTrgt( 0 ) , RifeqFi( false ) ,
  CmptdinL( false ) , UpFiBest( INFshift ) , UpFiLmb1def( 0 ) ,
  LwFiLmb1def( 0 ) , UpFiLmbdef( 0 ) , LwFiLmbdef( 0 ) , Fi0Lmb( 0 ) ,
  Fi0Lmb1( 0 ) , DST( 0 ) , NrmD( 0 ) , NrmDInf( 0 ) , NrmZ( 0 ) ,
  NrmZ2( 0 ) , NrmZFctr( 1 ) , c_start() , aBP3( 0 ) , LevelNRCntr( 0 ) ,
  NRtMax( 0 ) , LevelStagCntr( 0 )
 {
  // ensure all parameters are properly given their default value
  MaxIter = CDASolver::get_dflt_int_par( intMaxIter );
  MaxSol = CDASolver::get_dflt_int_par( intMaxSol );
  EverykIt = CDASolver::get_dflt_int_par( intEverykIt );
  LogVerb = CDASolver::get_dflt_int_par( intLogVerb );
  BPar1 = Index( get_dflt_int_par( intBPar1 ) );
  BPar2 = Index( get_dflt_int_par( intBPar2 ) );
  BPar3 = Index( get_dflt_int_par( intBPar3 ) );
  BPar4 = Index( get_dflt_int_par( intBPar4 ) );
  BPar6 = get_dflt_int_par( intBPar6 );
  BPar7 = get_dflt_int_par( intBPar7 );
  MnSSC = get_dflt_int_par( intMnSSC );
  MnNSC = get_dflt_int_par( intMnNSC );
  tSPar1 = get_dflt_int_par( inttSPar1 );
  MaxNrEvls = get_dflt_int_par( intMaxNrEvls );
  DoEasy = get_dflt_int_par( intDoEasy );
  WZNorm = char( get_dflt_int_par( intWZNorm ) );
  FrcLstSS = get_dflt_int_par( intFrcLstSS );
  TrgtMng = Index( get_dflt_int_par( intTrgtMng ) );
  MPStbl = static_cast< MasterProblemBlock::stabilization_type >(
                                              get_dflt_int_par( intMPStbl ) );
  IsMPPrimal = bool( get_dflt_int_par( intMPPrimal ) );
  MPV2Form = get_dflt_int_par( intMPV2Form );
  MPHScaling = get_dflt_int_par( intMPHScaling );
  RstAlgPrm = get_dflt_int_par( intRstAlg );

  MaxTime = CDASolver::get_dflt_dbl_par( dblMaxTime );
  RelAcc = CDASolver::get_dflt_dbl_par( dblRelAcc );
  AbsAcc = CDASolver::get_dflt_dbl_par( dblAbsAcc );
  EveryTTm = CDASolver::get_dflt_dbl_par( dblEveryTTm );
  NZEps = get_dflt_dbl_par( dblNZEps );
  tStar = get_dflt_dbl_par( dbltStar );
  MinNrEvls = get_dflt_dbl_par( dblMinNrEvls );
  BPar5 = get_dflt_dbl_par( dblBPar5 );
  m1 = get_dflt_dbl_par( dblm1 );
  m2 = get_dflt_dbl_par( dblm2 );
  m3 = get_dflt_dbl_par( dblm3 );
  mxIncr = get_dflt_dbl_par( dblmxIncr );
  mnIncr = get_dflt_dbl_par( dblmnIncr );
  mxDecr = get_dflt_dbl_par( dblmxDecr );
  mnDecr = get_dflt_dbl_par( dblmnDecr );
  tMaior = get_dflt_dbl_par( dbltMaior );
  tMinor = get_dflt_dbl_par( dbltMinor );
  tInit = get_dflt_dbl_par( dbltInit );
  tSPar2 = get_dflt_dbl_par( dbltSPar2 );
  tSPar3 = get_dflt_dbl_par( dbltSPar3 );
  LStabM = get_dflt_dbl_par( dblLStabM );
  LStabDlt = get_dflt_dbl_par( dblLStabDlt );
  LStabIncr = get_dflt_dbl_par( dblLStabIncr );
  LStabSmall = get_dflt_dbl_par( dblLStabSmall );
  MaxLevelNR = get_dflt_int_par( intMaxLevelNR );
  CmpAggrSeed = get_dflt_int_par( intCmpAggrSeed );
  CmpAggrRule = get_dflt_int_par( intCmpAggrRule );
  TDisc = get_dflt_int_par( intTDisc );
  IntVars = get_dflt_int_par( intIntVars );
  XtrLife = get_dflt_int_par( intXtrLife );
  XtrOnNS = get_dflt_int_par( intXtrOnNS );
  MPFixQuad = get_dflt_int_par( intMPFixQuad );
  MPAlphaRef = get_dflt_int_par( intMPAlphaRef );
  BoxLB = get_dflt_int_par( intBoxLB );
  PoolSep = get_dflt_int_par( intPoolSep );
  TScale = get_dflt_int_par( intTScale );
  IncrOrder = get_dflt_int_par( intIncrOrder );
  VrtMng = get_dflt_int_par( intVrtMng );
  MPSupports = get_dflt_int_par( intMPSupports );
  LastNS = false;
  CmpAggr = get_dflt_dbl_par( dblCmpAggr );
  IncrCost = get_dflt_dbl_par( dblIncrCost );
  IntRad = get_dflt_dbl_par( dblIntRad );
  tSPar4 = get_dflt_dbl_par( dbltSPar4 );
  tSPar5 = get_dflt_dbl_par( dbltSPar5 );
  tEmpty = get_dflt_dbl_par( dbltEmpty );
  f_t_par = { tInit , tMinor , tMaior , tEmpty , tStar };
  IntFeasTol = get_dflt_dbl_par( dblIntFeasTol );
  MPXRefTol = get_dflt_dbl_par( dblMPXRefTol );
  PoolSepTol = get_dflt_dbl_par( dblPoolSepTol );
  RecMPThr = get_dflt_dbl_par( dblRecMPThr );
  IncrPred = get_dflt_dbl_par( dblIncrPred );
  CutOffGap = get_dflt_dbl_par( dblCutOffGap );
  MPAcc = get_dflt_dbl_par( dblMPAcc );

  v_events.resize( max_event_number() );
  }

/*--------------------------------------------------------------------------*/
 /// destructor: cleanly detaches the BundleSolver from the Block

 virtual ~BundleSolver() { set_Block( nullptr ); }

/** @} ---------------------------------------------------------------------*/
/*-------------------------- OTHER INITIALIZATIONS -------------------------*/
/*--------------------------------------------------------------------------*/
/** @name Other initializations
 *
 *  @{ */

 /// set the (pointer to the) Block that the Solver has to solve
 /** Gives the BundleSolver access to the Block it has to solve;
  * note that this does not register the BundleSolver among the
  * Solver of the Block, because the converse happens. Extensive checks are
  * performed during set_Block() to ensure that the Block does satisfy the
  * requirements of BundleSolver, and all the nontrivial internal
  * data structures of BundleSolver are set up.
  *
  * If \p block == nullptr, the BundleSolver is completely cleaned up and
  * prepared for either destruction or receiving an entirely unrelated Block to
  * solve. */

 void set_Block( Block * block ) override;

/*--------------------------------------------------------------------------*/
 /// the kinds of Modification the BundleSolver reads: the abstract ones
 /** The BundleSolver reads the Modification of the Objective, of the
  * Variable and of the Constraint of its Block, i.e., of the abstract
  * representation [see Solver::concerned_by()]: the physical Modification,
  * which it has no use for, do not reach it. Those that come through its
  * own Observer [see GroupObserver] do not pass through the Block, and are
  * not filtered. */

 [[nodiscard]] Modification::ModConcern concerned_by( void ) const override {
  return( Modification::eModAbst );
  }

/*--------------------------------------------------------------------------*/
 using CDASolver::set_par;  // restore the hidden overloaded methods
 using CDASolver::get_int_par;
 using CDASolver::get_dbl_par;
 using CDASolver::get_str_par;
 using CDASolver::get_vint_par;
 using CDASolver::get_vstr_par;

 /// set the int parameters of BundleSolver
 /** Set the int parameters specific of BundleSolver, together with the
  * parameters of CDASolver that BundleSolver actually "listens to". Note
  * that intMaxThread is not one of them, the implementation being entirely
  * sequential: setting it has no effect, and reading it back gives the
  * default, i.e., 1 [see ParallelBundleSolver for the one that listens to
  * it]. The parameters are:
  *
  * - intMaxIter [Inf< int >]: maximum iterations for the next call to solve()
  *
  * - intMaxSol [1]: maximum number of different solutions to report. Since
  *                  Bundle methods are "almost" monotone ones, they typically
  *   produce only one solution, which is the stability center at termination.
  *   However, this is "almost" true: in fact, that solution may not be the
  *   best one ever found. If intMaxSol > 1, the best solution is kept, and
  *   get_var_solution() writes it instead of the stability center when it
  *   is strictly better than the latter.
  *
  * - intEverykIt [0]: after how many iterations call the
  *                    eEverykIteration events
  *
  * - intLogVerb [0]: "verbosity" of the BundleSolver log
  *                   0 = no log
  *                   1 = only final state of the call and errors
  *                   2 = detailed step-by-step log
  *                   3 = as 2 + print every linearization added/removed
  *                   4 = as 3 + print every function value computed
  *                   5 = as 4 + print the tentative point at every iteration
  *                   6 = as 5 + print all the UB/LB at the tentative point
  *   From 1 on, each call ends with the line "Call", the line "BUNDLESTAT"
  *   and, if the components are grouped [see dblCmpAggr] or the pools are
  *   searched [see intPoolSep], a line on each; if some vertical item has
  *   entered the bundle or some bundle has been found full, two more lines
  *
  *     vertical: G new (R again) of N rows, D removed, F freed, X deleted,
  *               A in Z aggregates, P% of the slots at most
  *     bundle full: K times in C components; null steps: longest run L,
  *                  V vertical of its W rows
  *
  *   (each on one line), i.e., G of the N new items of the call are
  *   vertical, R of them with the same coefficients (element-wise) as a
  *   vertical item that has left the bundle before in the call, each item
  *   gone matching at most one new item, hence R <= D + F + X + Z; D
  *   vertical items are removed (out of base for too long, or to save a
  *   failed master problem), F freed to make room for a new item, X
  *   deleted because their component says so (a Modification that removes
  *   them from its global pool or resets it, or the reset of the bundle at
  *   the start of the call [see intRstAlg]), A folded into Z vertical
  *   aggregates, each of which takes the place of one of them; the
  *   vertical items fill at most P% of the slots of the bundle at the start
  *   of an iteration; K times a new item finds the bundle of its component
  *   full, in C distinct components; the longest run of consecutive
  *   iterations that do not move the stability centre is L long, and V of
  *   the W new items of its iterations are vertical. The same numbers are
  *   given by get_vertical_stats().
  *
  * - intBPar1 [10]: if an item has had a zero multiplier for the last
  *                  intBPar1 steps, it is eliminated; if intBPar1 is "too
  *   small" precious information may be lost, but keeping the "bundle" small
  *   obviously makes the Master Problem cheaper; with no stabilization
  *   (intMPStbl == 3), the items that have left the base since the value of
  *   the Master Problem last rose are kept nonetheless, since without them
  *   the algorithm may never end
  *
  * - intBPar2 [100]: maximum number of linearizations that are kept *for
  *                   each C05Function*; hence, the maximum total number
  *   is intBPar2 * < number of C05Function >. Note that intBPar2 must be
  *   >= 2, with the "poorman's" case intBPar2 == 2 forcing the
  * BundleSolver to perform aggregation at every iteration (for every
  *   C05Function). Of course, keeping the "bundle" small makes the Master
  *   Problem cheaper, but on the other hand acquiring enough first-order
  *   information is typically the name of the game, hence keeping this
  *   value too low can have a dramatic effect on convergence speed that
  *   can easily counterbalance any improvement in Master Problem cost.
  *
  * - intBPar3 [1]: maximum number of new linearizations to be fetched from
  *                 each (non-easy) C05Function at each function evaluation
  *
  * - intBPar4 [1]: minimum number of new linearizations to be fetched from
  *                 each (non-easy) C05Function at each function evaluation
  *
  * - intBPar6 [0]: together with dblBPar5, controls how the number aBP3
  *                 of linearizations requested to each (non-easy)
  *   C05Function at each evaluation evolves as the algorithm proceeds,
  *   between intBPar4 and intBPar3 (what varies in practice is the
  *   maximum number, as it is always legal for the C05Function to refuse
  *   giving other items, although BundleSolver complains and stops if
  *   fewer than intBPar4 are given). The rules use the estimate
  *   \f[
  *     \epsilon_U = \frac{ \sigma + D^*_{t^*}( z^* ) }
  *                       { \max\{ |f(\bar{x})| , 1 \} }
  *   \f]
  *   of the relative gap of the stability center \f$\bar{x}\f$, where
  *   \f$\sigma = \sum_i f_{i,B}^*( z_i^* ) + \sigma_L( w )\f$ and
  *   \f$z^* = - \sum_i z_i^*\f$ is the optimal solution of the
  *   stabilized Dual Master Problem; IsOptimal() returns true if
  *   \f$\epsilon_U \leq\f$ RelAcc, hence \f$\rho = \f$ RelAcc /
  *   \f$\epsilon_U < 1\f$ and \f$\rho\f$ typically increases as the
  *   algorithm proceeds. With \f$b = \f$ intBPar4 if dblBPar5 > 0 and
  *   \f$b = \f$ intBPar3 otherwise, and \f$\beta = \f$ dblBPar5:
  *
  *    0: aBP3 = intBPar3, never changed;
  *
  *    1: aBP3 starts at \f$b\f$ and is increased by 1 every
  *       \f$\max\{ [ \beta ] , 1 \}\f$ iterations if \f$\beta > 0\f$,
  *       decreased by 1 every \f$\max\{ [ -\beta ] , 1 \}\f$
  *       iterations if \f$\beta < 0\f$;
  *
  *    2: aBP3 \f$= b + [ \beta \rho ]\f$;
  *
  *    3: aBP3 \f$= b + [ \beta \sqrt{\rho} ]\f$;
  *
  *    4: aBP3 \f$= b + [ \beta / \log_{10}( 1 / \rho ) ]\f$,
  *
  *   with \f$[ \cdot ]\f$ the truncation to an integer.
  *
  *   In all cases aBP3 is then clipped to [ intBPar4 , intBPar3 ], and
  *   nothing changes if dblBPar5 == 0. Rules 2-4 are only applied when
  *   a finite upper estimate of the function value at the current point
  *   is available. These are heuristic rules of BundleSolver, with no
  *   source in the literature: with dblBPar5 > 0 the number grows from
  *   intBPar4 towards intBPar3 as the gap closes (few linearizations
  *   early, when the model is far from the function anyway, more near
  *   the optimum), with dblBPar5 < 0 it shrinks from intBPar3.

  * - intBPar7 [3]: This parameter, coded bit-wise, controls if
  *                 BundleSolver "tries to play nice" with any
  *   other Solver that may concurrently be using the same C05Function. The
  *   point is that each of these Solver is producing new linearizations,
  *   and possibly storing them in, or removing them from, the "finite
  *   resource" of the global pool(s) of the C05Function(s). Hence, what
  *   the BundleSolver does to the global pool may have an
  *   impact on the other Solver, if any. This parameter controls whether
  *   BundleSolver tries as hard as possible to avoid impacting
  *   the other Solver operations, or if it rather assumes to be "the only
  *   one" working with the C05Function, and therefore "treats the global
  *   pool as its exclusive property". To do so, BundleSolver
  *   handles the slot of the global pool in different ways according to
  *   the value in the first two bits of intBPar7 ( intBPar7 & 3 ):
  *
  *   = 0 means that BundleSolver will never override any
  *       position in the global pool unless it strictly needs to. This
  *       means that even if a linearization is removed from the bundle
  *       (the master problem), it is kept in the global pool of the
  *       corresponding component until the latter is completely full.
  *       Only then linearizations are removed, when necessary to make
  *       space for newly generated ones. Note that BundleSolver
  *       always "proceeds from left to right", i.e., selects the
  *       linearization in the global pool with smallest "name". This
  *       creates a sort of FIFO order whereby the oldest linearizations
  *       are removed first, which makes general sense.
  *
  *   = 1 means that BundleSolver will not immediately delete
  *       from the global pool a linearization that it removes from the
  *       bundle (the master problem). While the linearization is kept
  *       there, BundleSolver considers it "free", and can
  *       immediately after re-use that position to store a newly computed
  *       linearization. Again, the order is that if smaller names first,
  *       so if a linearization with "large name" is removed from the
  *       global pool it may take some time before it is actually
  *       overwritten by BundleSolver, thereby leaving it
  *       available to other Solver.
  *
  *   = 2 means that BundleSolver will immediately delete from
  *       the global pool any linearization that it removes from the
  *       bundle (the master problem). This makes sense if
  *       BundleSolver is the only Solver producing and
  *       consuming linearizations in these C05Function(s), since it
  *       allows them to immediately delete all the memory (which may be
  *       significant) associated with that linearization in the global
  *       pool. However, if a linearization is found to be a "better copy"
  *       of a known one (the new linearization has the same linear part
  *       but a larger constant, and therefore provides a tighter
  *       constraint on the epigraph of the convex function, so that no
  *       Solver should complain if the weaker constraint is removed
  *       provided that the better one is added), still the old
  *       linearization is kept in the global pool (but not in the bundle)
  *       unless it is strictly necessary to do so. Note that this
  *       setting is not implemented yet, and 2 is currently handled as 1.
  *
  *   = 3 means that BundleSolver will immediately delete from
  *       the global pool any linearization that it removes from the
  *       bundle (the master problem); furthermore, if it finds a "better
  *       copy" of an existing linearization the new one immediately
  *       replaces the old one, in the global pool as well as in the
  *       bundle.
  *
  *   The bit 2 ( intBPar7 & 4 ) rather decides how BundleSolver
  *   reacts to Modification telling that some other Solver have generated
  *   a new linearization. If the bit is 0, then BundleSolver
  *   plainly ignores it, which is likely the best strategy if producing
  *   linearizations is "cheap". However, if ( intBPar7 & 3 ) < 3
  *   BundleSolver does take note that a linearization is there
  *   in order to avoid to touch it "unless strictly necessary". If the
  *   bit is 1 instead, then BundleSolver will right away add
  *   the linearization to its bundle (the master problem), which is
  *   likely the best strategy if producing linearizations is "costly" and
  *   therefore it makes sense to profit from the effort that the
  *   C05Function(s) has done on behalf of the other Solver(s).
  *
  *   The bit 3 ( intBPar7 & 8 ) has a similar role for the initialization
  *   phase: if it is == 1, then BundleSolver will also scan
  *   the global pool of each component when it is attached to the Block,
  *   and immediately add to the bundle every linearization it finds
  *   there.
  *
  *   Of course, setting these bits to 1 has no impact if no other Solver is
  *   attached to the same Block, which is why the default value is 0 (to
  *   pair with the default value of 3 for the first two bits, indicating
  *   exclusive ownership).
  *
  *   With intPoolSep != 0, the first two bits equal to 2 or 3 act as 0: the
  *   separation from the global pools needs the linearizations removed
  *   from the bundle, which are therefore kept in the pool until their slot
  *   is needed.
  *
  * - intMnSSC [0]: minimum number of consecutive SS with the same t that
  *                 have to be performed before t is allowed to grow
  *
  * - intMnNSC [3]: minimum number of consecutive NS with the same t that
  *                 have to be performed before t is allowed to diminish
  *
  * - inttSPar1 [12]: select the t-strategy used. This field is coded
  *                   bit-wise in the following way.
  *   The first two bits control if heuristics are used compute a new value
  *   of t when increasing/decreasing it:
  *
  *    bit 0:    1 (+1) if the heuristic is used during a SS, 0 otherwise
  *
  *    bit 1:    1 (+2) if the heuristic is used during a NS, 0 otherwise
  *
  *   The following 2 bits (bit 2 and 3) of inttSPar1 tell which long-term
  *   t-strategy is used, with the following values:
  *
  *    00 (+ 0): none, only the heuristics (if any) are used
  *
  *    01 (+ 4): the "soft" long-term t-strategy is used: the value EpsU is
  *              maintained (cf. intBPar6) which estimates the current
  *              relative error, and decreases of t at a NS are inhibited
  *              whenever | v* | <= tSPar2 * EpsU * eps, with eps the
  *              accuracy of the stopping test (see dblRelAcc and dblAbsAcc)
  *
  *    10 (+ 8): the "hard" long-term t-strategy is used: decreases of t at
  *              a NS are inhibited as above, and furthermore, whenever
  *              | v* | <= tSPar2 * EpsU * max( | FiVal | , 1 ), before the
  *              trial point is formed t is increased (but not above
  *              | dbltStar |, whatever the stopping criterion that its sign
  *              chooses) until | v* | reaches that threshold. The next t is
  *              that where the sensitivity analysis of the master problem
  *              says that this happens, if it can, and otherwise at least
  *              twice the largest t that it covers. How far this is depends
  *              on the Solver of the master, a
  *              MasterProblemSensitivitySolver knowing more than what
  *              MasterProblemBlock::sensitivity_analysis() can say
  *
  *    11 (+12): the "balancing" long-term t-strategy is used, where the two
  *              terms D*_t*( -z* ) and Sigma* are kept of "roughly the same
  *              size": if D*_t*( -z* ) <= tSPar2 * Sigma* then t increases
  *              are inhibited at a SS (increasing t causes a decrease of
  *              D*_t*( -z* ) that is already small), if tSPar2 * D*_t*( -z* )
  *              >= | Sigma* | then t decreases are inhibited at a NS
  *              (decreasing t causes an increase of D*_t*( -z* ) that is
  *              already big)
  *
  *   These three long-term t-strategies are mutually exclusive. The following
  *   2 bits (bit 4 and 5) of inttSPar1 can instead be used to specify
  *   t-strategies that can be activated in addition to these, with the
  *   following values:
  *
  *    bit 4: 1 (+16) if the "endgame" t-strategy is used, where if
  *           D*_t*( -z* ) = ( | t* | / 2 ) || z* ||^2 is "small" (below 1/10
  *           of the epsilon of the stopping test, see dblRelAcc and
  *           dblAbsAcc) t is decreased no matter what the other strategies
  *           dictated.
  *           The rationale is that we are "towards the end" of the
  *           optimization and here t needs decrease. However, note that
  *           having D*_t*( -z* ) "small" is no guarantee that we actually
  *           are at the end, especially if the oracle dynamically
  *           generates its variables, so use with caution
  *
  *    bit 5: currently reserved
  *
  *   The following 2 bits (bits 6 and 7) dictate which of the available
  *   heuristics are used to select t during a SS, if this is activated (see
  *   the bit 0). There are four heuristics available. With
  *   \f$d^* = - t z^*\f$ the step, g the new subgradient at
  *   \f$\bar{x} + d^*\f$, \f$\alpha\f$ its linearization error at
  *   \f$\bar{x}\f$ and \f$\Delta f = f( \bar{x} + d^* ) - f( \bar{x} )\f$
  *   (its lower estimate when not all components have been evaluated),
  *   the first three fit a quadratic \f$m( \tau )\f$ to some of the data
  *   \f$m'( 0 ) = -\| z^* \|^2\f$, \f$m( t ) = \Delta f\f$ and
  *   \f$m'( t ) = \langle g , d^* \rangle / t\f$, together with a value at
  *   0, and return its minimizer:
  *   \f[
  *     t_1 = \frac{ t^2 \| z^* \|^2 }
  *                { 2 ( \Delta f + t \| z^* \|^2 + \sigma^* ) } , \quad
  *     t_2 = t \, \frac{ 2 \alpha - \langle g , d^* \rangle }{ 2 \alpha } ,
  *     \quad
  *     t_3 = \frac{ t \| z^* \|^2 }
  *                { \langle g , d^* \rangle / t + \| z^* \|^2 }
  *   \f]
  *   (Heuristic1 uses \f$m( 0 ) = -\sigma^*\f$, \f$m'( 0 )\f$ and
  *   \f$m( t )\f$, Heuristic2 \f$m( 0 ) = 0\f$, \f$m( t )\f$, in the form
  *   \f$\langle g , d^* \rangle - \alpha\f$, and \f$m'( t )\f$, Heuristic3
  *   the two derivatives only, which fix the minimizer; when
  *   the quadratic is not convex the result is dbltMaior or dbltMinor by
  *   the sign of its slope); these are our construction, the derivation
  *   is in BundleSolver.cpp. The fourth is the reversal form of the
  *   poorman's quasi-Newton update
  *   \f[
  *     t_4 = t + \frac{ \langle g - z^* , d^* \rangle }
  *                    { \| g - z^* \|^2 }
  *   \f]
  *   [C. Lemarechal, C. Sagastizabal, "Variable Metric Bundle Methods:
  *   from Conceptual to Implementable Forms", Math. Program. 76(3), 1997;
  *   P.A. Rey, C. Sagastizabal, "Dynamical Adjustment of the
  *   Prox-Parameter in Bundle Methods", Optimization 51(2), 2002], meant
  *   for a SS. The proposed t then goes through the long-term
  *   t-strategies and the factors dblmxIncr, dblmnIncr, dblmxDecr,
  *   dblmnDecr; no heuristic is used with the level and trust-region
  *   stabilizations, nor at a SS with the doubly stabilized one.
  *   The setting of the bits is:
  *
  *     00 (+  0):  Heuristic1 is used
  *     01 (+ 64):  Heuristic2 is used
  *     10 (+128):  Heuristic3 is used
  *     11 (+192):  Heuristic4 is used
  *
  *   The following two bits (8 and 9) are analogous to the previous two ones
  *   in that they dictate which of the available heuristics are used to
  *   select t during a NS:
  *
  *     00 (+  0):  Heuristic1 is used
  *     01 (+256):  Heuristic2 is used
  *     10 (+512):  Heuristic3 is used
  *     11 (+768):  Heuristic4 is used
  *
  *   Bit 10 (+1024), if set, replaces the heuristics of bits 6 to 9 with
  *   Heuristic5 both during a SS and during a NS: t is multiplied by
  *   exp( - dbltSPar4 c ), with c the cosine of the angle between the new
  *   subgradient g and the step d from the stability center to the trial
  *   point, i.e., t increases if < g , d > < 0 (the step was too short)
  *   and decreases if < g , d > > 0 (it was too long). This is our
  *   construction: by convexity \f$f( \bar{x} + d ) - f( \bar{x} ) \leq
  *   \langle g , d \rangle\f$, and along the path \f$d( t )\f$ of the
  *   proximal master the derivative of \f$f( \bar{x} + d( t ) )\f$ is
  *   about \f$\langle g , d \rangle / t\f$, so the sign of the cosine
  *   tells whether a larger or a smaller t would have done better, and
  *   the factor is within \f$[ e^{-\beta} , e^{\beta} ]\f$, with
  *   \f$\beta\f$ = dbltSPar4.
  *
  *   Bit 11 (+2048), if set, replaces at a NS the heuristic of bits 8 and
  *   9 and the factor dblmnDecr with the proximity control of
  *   [K.C. Kiwiel, "Proximity Control in Bundle Methods for Convex
  *   Nondifferentiable Minimization", Math. Program. 46, 1990]. When the
  *   counter of intMnNSC and the long-term t-strategy allow a decrease, t
  *   is decreased only if the new linearizations are far from the model,
  *   i.e.,
  *   \f[
  *     \sum_{k \in E} \alpha_k > c \, ( - v^* ) ,
  *   \f]
  *   with E the components evaluated in the iteration, \f$\alpha_k\f$
  *   the linearization error at \f$\bar{x}\f$ of the first new
  *   subgradient of component k and c = dbltSPar5; otherwise the NS is due
  *   to the model, not to the length of the step, and t is kept (and the
  *   counter too, so that the next NS tests again). With some component
  *   not evaluated the sum is a lower bound of the error of the whole new
  *   linearization, and the test is stricter. The new t is the minimizer
  *   of the quadratic in the fraction of the step with slope v* in 0 and
  *   value \f$\Delta f\f$ in 1,
  *   \f[
  *     t_K = t \, \frac{ - v^* }{ 2 ( \Delta f - v^* ) } ,
  *   \f]
  *   taken in [ t dblmxDecr , t ] (Kiwiel's [ t / 10 , t ] with the
  *   default dblmxDecr): t never increases at a NS, as the convergence
  *   theory asks. Kiwiel's gate is \f$\alpha > \max\{ \varepsilon_v ,
  *   - 10 v^* \}\f$, with \f$\varepsilon_v\f$ a running estimate of
  *   the "variation" of f that depends on the scale of the variables,
  *   which is left out here, and c is 1 by default. As the heuristics,
  *   the control is not used with the level and trust-region
  *   stabilizations.
  *
  * - intMaxNrEvls [2]: max number of function evaluations for each
  *                (non-easy) C05Function for each iteration; multiple
  *   iterations may be needed if the C05Function has something like time
  *   or resource limits which causes it to stop its computation before
  *   having reached the required thresholds/accuracy. computation may be
  *   resumed multiple time to try to reach the required results, and this
  *   is the limit on how many times this will be attempted (for each
  *   non-easy C05Function) before giving up for good
  *
  * - intDoEasy [1]: bit-wise encoding of whether BundleSolver uses the
  *                  "easy components" approach on the components that
  *   allow it (LagBFunction with linear constraints, objective and
  *   continuous variables only), and of which of their dual values it keeps:
  *
  *   - with 0 all components are treated as "hard" even if they could be
  *     treated as "easy", and with any nonzero value all the "easy"
  *     components are treated as such; with every component easy the
  *     Master Problem is the problem itself, and it is solved with no
  *     stabilization whatever intMPStbl says;
  *
  *   - bit 1 (+2): the dual values of the easy components are saved at each
  *     solution of the Master Problem, so that get_var_solution() can write
  *     back into the easy sub-Block the reduced costs of their ColVariable;
  *
  *   - bits 1 and 2 together (+6): the same holds for the dual values of
  *     their RowConstraint;
  *
  *   - bit 3 (+8): the easy components are not scaled by a size Variable,
  *     i.e., the Master Problem is the one with the mass lambda of the
  *     lower model fixed to 1. Without it, each easy component is scaled
  *     by lambda through a size Variable that its inner Block owns or
  *     takes [see Block::get_size_variable() and
  *     Block::set_size_variable()], or else, with bit 4, through a copy of
  *     its inner Block; if all of them are, lambda is free, so that the
  *     global lower bound enters the Master Problem; with bit 3, or if some
  *     easy component cannot be scaled, lambda is 1 and the global lower
  *     bound has no effect there, which gives a model that may be cheaper
  *     to solve [see MasterProblemBlock::use_easy_size_variables()]; the
  *     level master (intMPStbl == 1) is then the proximal one with the t
  *     of the solver, which no level at or above the cutoff makes empty
  *     (and the level is never set below it), and its stopping test
  *     and its noise reduction, which increases t, are the proximal ones
  *     [see LevelIsProximal()]. As which components are easy, it is read
  *     when the Block is set;
  *
  *   - bit 4 (+16): an easy component whose inner Block neither owns nor
  *     takes a size Variable is scaled through a copy of its inner Block
  *     [see AbstractBlock::mirror()], sized by lambda [see
  *     AbstractBlock::set_size_variable()], that the Master Problem has in
  *     its place and that follows the changes of the inner Block; a change
  *     the copy cannot follow puts the inner Block back, unscaled, with
  *     lambda fixed to 1 [see MasterProblemBlock::use_easy_mirrors()].
  *     Without it such a component is not scaled, and lambda is fixed to 1
  *     as with bit 3. It has no effect with bit 3, and it is read when the
  *     Block is set.
  *
  *   Hence 1 treats the easy components as such without keeping any of
  *   their dual values, and 7 also keeps all of them, as needed by whoever
  *   reads the dual solution of the easy components [see
  *   get_var_solution()], which throws if asked for dual values that have
  *   not been kept; 9 and 15 are the same without the size Variable, 17
  *   and 23 with the copies. Bit 2 (+4) alone, without bit 1, is ignored.
  *   The structure of an easy component can change in any of its parts,
  *   which the MasterProblemBlock handles.
  *
  * - intWZNorm [2]: Proving that some point Lambda is epsilon-optimal for a
  *                  NonDifferentiable Optimization problem involves finding
  *   an all-0 epsilon-subgradient of the function at Lambda; see dbltStar for
  *   more comments. This is (tentatively) done at each iteration by, roughly
  *   speaking computing a convex combination (called z*) of the currently
  *   available epsilon-subgradients, and the corresponding convex combination
  *   of the linearization errors (called Sigma*). If z* is "almost 0" and
  *   Sigma* is "small", the algorithm can stop. While defining what "small"
  *   means for Sigma* is easy, since it is directly tied to the magnitude of
  *   the optimal function value (see comments to dblRelAcc, dblAbsAcc and
  *   again dbltStar), defining what "almost 0" means it is much less so. The
  *   typical format is that some norm of z* is smaller than some given
  *   threshold, but both the norm and the threshold may be nontrivial to set.
  *   This field is coded bit-wise and control these aspects. The first two
  *   bits control the choice of the norm, with the meaning
  *
  *    0 = INF-norm, 1 = 1-norm, 2 = 2-norm (Euclidean norm)
  *
  *   While the numerical value of the threshold is specified by the different
  *   parameter dblNZEps, the following two bits control how this is used,
  *   with the following meaning:
  *
  *    0 = the parameter is taken as an absolute value (norm <= dblNZEps)
  *
  *    1 = the parameter is taken as a scaling factor of the corresponding
  *        norm of the gradient of the 0-th component of the objective
  *        (fixed if it is linear, at the point where the factor is computed
  *        if it is quadratic); if that is not present the setting is
  *        equivalent to 0 (absolute value)
  *
  *    2 = the parameter is taken as a scaling factor of the corresponding
  *        norm of the "the first available full subgradient of the whole
  *        objective": the first time that one diagonal linearization is
  *        available for each component (which should happen quite early on)
  *        these are summed (if more then one is available for a component,
  *        the choice is arbitrary among them) and the norm of the obtained
  *        vector is used as the scaling factor for dblNZEps.
  *
  *   Besides for the stopping condition, these choices are crucial for the
  *   capability of BundleSolver to produce global valid lower
  *   bounds (for a minimization problem, upper bounds for a maximization
  *   one). Indeed, these can only be produced when z* is "0"; this is
  *   taken to mean "almost 0" in the specific sense dictated by this
  *   parameter together with dblNZEps.
  *
  * - intFrcLstSS [0]: bit-wise encoding that controls three issues about
  *                    "trusting" input/output state.
  *     bit 0: if 1, it ensures that all the non-easy components have been
  *            evaluated the last time on the point that is returned
  *            (first) by get_var_solution(). Some approaches using
  *            BundleSolver may require this because they use
  *            some other information provided by the compute()-tion
  *            process of the components that need be "current" with the
  *            optimal solution. This may happen automatically if the very
  *            last iteration that the algorithm performs before stopping
  *            is a "serious step", but in general this is not guaranteed,
  *            whence the need for this parameter. Note that setting it
  *            to 1 may be as expensive as computing all components is.
  *            This is done also after a kStopTime return, with no time
  *            limit on that evaluation, which may therefore go beyond
  *            dblMaxTime by the time of one evaluation of all the hard
  *            components: the information of the components is then that
  *            of the returned point after kOK, kStopIter, kStopTime,
  *            kLowPrecision and kCutOff alike, as a dual solution taken
  *            from them
  *            (e.g., by LagrangianDualSolver) needs to be at the point of
  *            the bound [see CDASolver::has_dual_solution()]. Before SMS++
  *            0.9.0 the time limit stopped this evaluation, kStopTime was
  *            not followed by it, and it could turn a kOK into a kStopTime.
  *     bit 1: if 1, it makes it so that the function values stored in a
  *            BundleSolverState [see] are not trusted when it
  *            is put() back in BundleSolver. This causes the
  *            re-computation of all function values at the first
  *            iteration before the algorithm can declare optimality.
  *            This is provided in case the state of the Block to which
  *            BundleSolver is registered is not the same as
  *            that when the BundleSolverState was get(),
  *            which may happen either if they are actually two different
  *            (similar, but not identical) Block, or if
  *            BundleSolver was detached, some changes were
  *            effected in the Block and then BundleSolver was
  *            re-attached. This way of using BundleSolverState
  *            is explicitly permitted by the definition of State, with
  *            the provision that the Solver must be able to identify
  *            somehow the inconsistencies that it can create. Since
  *            BundleSolver has no way to check what had
  *            happened to the Block "when it was not listening to
  *            Modification", this setting provides a (crude but
  *            functional) way to ensure consistency for this use case.
  *     bit 2: if 1, at the beginning of compute() every non-easy component
  *            whose value at the stability center is not known, for whatever
  *            reason (a Modification with shift() NaN, a reset of the
  *            component, local Variable removed or added, bit 1 after
  *            put_State()), or is only bounded from above (bit 3 of
  *            intRstAlg), is computed at the stability center, as bit 0
  *            does at the end, so that the method goes on from the same
  *            center with its value known; otherwise the first trial point
  *            with a finite value becomes the center whatever that value is.
  *            It costs one evaluation of each such component, which, as the
  *            one of bit 0, dblMaxTime does not stop: the time limit is
  *            lifted for it, and that of the components then given back, so
  *            that a kStopTime never leaves a center with an unknown value;
  *            each component is computed once, and with target management on
  *            it is given dblRelAcc as accuracy (intTrgtMng & 12), since its
  *            target one is infinite while its value is unknown, and no
  *            cutoff (intTrgtMng & 3), since with bit 3 of intRstAlg the
  *            lower estimate kept through a change known in an interval would
  *            become one. Nothing is done with integer Variable, with bit 2
  *            of intRstAlg (the bundle emptied at every call), and at the
  *            first call; an easy component with a NaN shift cannot be
  *            evaluated by its oracle, and the first trial point still
  *            becomes the center there. If the value of a component at the
  *            center is +INF (the center out of its domain) the first trial
  *            point with a finite value becomes the center, as it does with
  *            0; so it does after a change of the linear constraints, which
  *            leaves the value of every component known but not their sum.
  *            With bit 3 of intRstAlg the lower bound kept through a change
  *            known in an interval is compared with the value at the center
  *            so computed, and compute() may stop at the first iteration, the
  *            center being optimal within the accuracy as it was at the end
  *            of the previous call.
  *
  * - intTrgtMng [0]: bit-wise encoding of several details of the algorithm
  *                   pertaining to how the upper and lower model are used to
  *   set targets and accuracies for the compute()-tion of the components.
  *     bit 0: if 1, then a lower/upper target is set to each convex/concave
  *            component (the role of lower and upper target is exchanged
  *            for convex and concave functions)
  *     bit 1: if 1, then a upper/lower target is set to each convex/concave
  *            component (the role of lower and upper target is exchanged
  *            for convex and concave functions)
  *     bit 2: if 1, then the accuracy in compute() is set as the difference
  *            between the upper and lower target save for what bit 3 says
  *     bit 3: if 1, then the accuracy in compute() is set as the share of
  *            the component of the error that the step tolerates, given the
  *            current achieved accuracy (Delta* as computed via tStar);
  *            note that if both bit 2 and bit 3 are 1, then the accuracy is
  *            set as the *maximum* between the two
  *     bit 4: if 1, then the Lipschitz constant is requested to all the
  *            components and used to compute the value of the upper model,
  *            which is useful to perform SS without having to necessarily
  *            compute() all the components; this is optional in that the
  *            computation of the Lipschitz constant may be costly
  *     bit 5- : the following bits encode different formulae for computing
  *              the "\beta_k" factors, i.e., a positive number for each
  *              component summing to one telling how the required global
  *              decrease or increase is partitioned between the different
  *              components. currently available formulae are:
  *
  *              = 0: all beta_k = 1 / number of non-easy components
  *              = 1: \f$\beta_k = \gamma_k / \sum_h \gamma_h\f$ with
  *                   \f$\gamma_k = | v_k^* | / ( | \bar{f}_k( \bar{x} ) |
  *                   + 1 )\f$, the share of the predicted decrease of
  *                   component k relative to its value [van Ackooij,
  *                   Frangioni 2018, section 3.6]
  *              = 2: as 1, with \f$\gamma_k c_k\f$ in place of
  *                   \f$\gamma_k\f$, \f$c_k\f$ the average seconds of an
  *                   evaluation of k [see intIncrOrder]: a cheaper
  *                   component gets a smaller share of the margin, i.e.,
  *                   it is asked a tighter accuracy
  *
  *              the sums run over the hard components; when one of them
  *              has no model yet (\f$v_k^*\f$ infinite) or the sum is
  *              not positive, formula 0 is used at that trial point
  *
  *              note that the values of these bits is only significant if
  *              at least one among the bits 0, 1 and 2 is 1.
  *
  *   The cutoffs are those of the incremental bundle method [W. van
  *   Ackooij, A. Frangioni, "Incremental Bundle Methods Using Upper
  *   Models", SIAM J. Optim. 28(1), 2018]. With \f$\bar{\tau}\f$ and
  *   \f$\underline{\tau}\f$ the upper and lower targets of dblm2 and
  *   dblm1, \f$\bar{f}( x )\f$ and \f$\underline{f}( x )\f$ the current
  *   upper and lower estimates of the total value at the trial point x
  *   (\f$\bar{f}_k\f$, \f$\underline{f}_k\f$ those of component k),
  *   \f$v^* = \sum_k v_k^*\f$ the predicted decrease and \f$\Delta\f$
  *   what multiplies \f$m_1\f$ in the lower target, i.e.,
  *   \f$\Delta^* = D^*_t( z^* ) + \sigma^*\f$ if \f$m_1 > 0\f$ and
  *   \f$- v^*\f$ otherwise [see dblm1], component k gets
  *   \f[
  *     \bar{u}_k = \max\{ \, \bar{\tau} - ( \bar{f}( x ) - \bar{f}_k( x ) )
  *                 \, , \, \bar{f}_k( \bar{x} ) + v_k^*
  *                 - m_2 \beta_k v^* \, \}
  *   \f]
  *   \f[
  *     \underline{u}_k = \min\{ \, \underline{\tau}
  *                 - ( \underline{f}( x ) - \underline{f}_k( x ) )
  *                 \, , \, \bar{f}_k( \bar{x} ) + v_k^*
  *                 + | m_1 | \beta_k \Delta \, \}
  *   \f]
  *   (the first term only if the current estimate is finite), set as
  *   dblUpCutOff / dblLwCutOff of the component scaled by its weight
  *   (with sign and roles exchanged for concave components). The second
  *   term splits the required decrease among the components by
  *   \f$\beta_k\f$, so that the SS test holds if every component meets
  *   its share (and symmetrically for the NS test), the first is what
  *   component k alone has to reach given the current estimates of the
  *   others, and the component may stop as soon as it crosses either
  *   cutoff. No cutoff is set if the step is decided already, i.e., the SS
  *   test holds, or the NS one does and something has been inserted in the
  *   bundle, or if some component has no linearization yet. The accuracy of
  *   bit 2 is \f$( \bar{u}_k - \underline{u}_k ) / \max\{ 1 ,
  *   |\bar{f}_k( \bar{x} )| \}\f$, the one of bit 3 is
  *   \f[
  *     \beta_k \rho \min\{ 1 , t / t^* \} \,
  *     \Delta^*_{t^*} / \max\{ 1 , |\bar{f}_k( \bar{x} )| \}
  *   \f]
  *   with \f$\Delta^*_{t^*}\f$ the \f$\Delta^*\f$ of the stopping test,
  *   i.e., with \f$t^*\f$ = | dbltStar | in place of t, and
  *   \f$\rho = \max\{ ( 1 - \chi ) m_2 - m_1 , 0 \}\f$ if
  *   \f$m_1 \geq 0\f$, \f$\rho = ( 1 - \chi ) ( m_2 + m_1 )\f$ otherwise.
  *   This is what component k may be wrong by for the step to be decided,
  *   the fraction \f$\chi\f$ = min{ dblMPAcc , 0.9 } of
  *   \f$\Delta^*\f$ being left to the error of the master problem. The
  *   accuracy is never below the same formula with the accuracy required to
  *   the BundleSolver [see dblMPAcc] in place of \f$\Delta^*_{t^*}\f$,
  *   since at that point compute() stops.
  *
  * - intMPStbl [0]: type of stabilization of the Master Problem, i.e.,
  *                  the value of MasterProblemBlock::stabilization_type
  *   [see MasterProblemBlock.h]:
  *
  *    0: proximal, the term \f$ \frac{1}{2t} \| x - \bar{x} \|_2^2 \f$
  *       of the generalized bundle method [A. Frangioni, "Generalized
  *       Bundle Methods", SIAM J. Optim. 13(1), 2002];
  *
  *    1: level, the constraint \f$ f_B( x ) \leq f_{lev} \f$ with the
  *       target \f$ f_{lev} \f$ moved by dblLStabM, dblLStabDlt,
  *       dblLStabIncr and dblLStabSmall [C. Lemarechal, A. Nemirovskii,
  *       Yu. Nesterov, "New Variants of Bundle Methods", Math. Program.
  *       69, 1995];
  *
  *    2: doubly stabilized, proximal and level together [W. de Oliveira,
  *       M. Solodov, "A Doubly Stabilized Bundle Method for Nonsmooth
  *       Convex Optimization", Math. Program. 156, 2016];
  *
  *    3: none, the cutting-plane master of Kelley [J.E. Kelley, "The
  *       Cutting-Plane Method for Solving Convex Programs", J. SIAM 8(4),
  *       1960];
  *
  *    4: trust region, the box
  *       \f$ \| x - \bar{x} \|_\infty \leq t \f$ in place of the
  *       proximal term, a special case of the stabilizing terms of the
  *       generalized bundle method [Frangioni, 2002].
  *
  *   In doubly-stabilized mode (2), each serious step sets
  *   t_new = t * (1 + level multiplier), subject to dbltMinor/dbltMaior.
  *   This overrides serious-step t heuristics, the intMnSSC gate for t,
  *   and the endgame t strategy. Null-step and level-target updates retain
  *   their own existing rules.
  *   With the trust region (4) t is the radius of the box
  *   \f$ \| x - \bar{x} \|_\infty \leq t \f$ that replaces the proximal
  *   term, so that the Master Problem is linear; D*_t( z* ) is then
  *   \f$ t \| z^* \|_1 \f$ instead of \f$ ( t / 2 ) \| z^* \|_2^2 \f$, and
  *   so are Sigma* + D*_{t*}( z* ) in the stopping test and D*_t( 1 ) in the
  *   long-term t-strategies. The heuristic t of inttSPar1, which comes from
  *   a quadratic model of the function along -z*, is not used: t only
  *   changes by the significant increases and decreases of the long-term
  *   t-strategies, and a serious step whose d* does not reach the side of
  *   the box does not count towards intMnSSC, since a larger box would not
  *   have changed it. dbltMaior, and with it dbltInit, may be
  *   Inf< double >(), which removes the box.
  *   With no stabilization (3) the master is the cutting-plane one of
  *   Kelley, i.e., the one of the trust region with an infinite t whatever
  *   t is, with either the primal or the dual MP: it is meant for
  *   Variable bounded by their box (e.g., binary), since the master is
  *   unbounded below as long as the cuts do not bound the model, which then
  *   stops the method with kError; with easy components as well, whose
  *   direction of unboundedness is told apart by solving the master again
  *   in a bounded box [see easy_says_it()], so that kUnbounded is returned
  *   only if they make the problem unbounded. t, and all that moves it, has
  *   no effect, and D*_t( z* ) is 0, so that the stopping test is Sigma* <=
  *   dblRelAcc * | Fi |, i.e., the gap between the value of the centre and
  *   the one of the master.
  *   With every component easy [see intDoEasy] the Master Problem is the
  *   problem itself, and it is built with no stabilization (3) whatever
  *   intMPStbl says, so that one solve gives the optimum and the dual
  *   values of the easy components, or kUnbounded or kInfeasible;
  *   get_par( intMPStbl ) still gives the value that was set.
  *
  * - intMPPrimal [0]: tells which formulation should be used for the Master
  *                    Problem. If 1 then the primal version of the MP will be
  *                    initialized, otherwise MasterProblemBlock will use the
  *                    dual one. Note that if intDoEasy is not 0
  *                    and there are easy components, then the only possibility
  *                    is to solve the dual representation.
  *
  * - intRstAlg [10]: parameter to handle the reset of the algorithm when
  *                  a new Block is set, bit-wise coded:
  *                  0 bit == 1 -> don't reset algorithmic parameters
  *                  1 bit == 1 -> set current point to using current values
  *                                of the Variable (otherwise reset to all-0)
  *                  2 bit == 1 -> at every call of compute() after the first
  *                                one the bundle is emptied and the
  *                                algorithm is reset as at the first call,
  *                                according to bits 0 and 1 (in particular
  *                                with bit 1 == 1 the current point is taken
  *                                from the Variable, which after a compute()
  *                                hold the last stability center), so that
  *                                each call solves the problem from
  *                                scratch; this is not
  *                                meant for production, where keeping the
  *                                bundle across calls is what re-optimization
  *                                is, but to measure what it is worth
  *                  3 bit == 1 -> a component whose change is only known
  *                                to lie in an interval [ lo , hi ] at
  *                                every point [see
  *                                FunctionMod::shift_lower()] moves the
  *                                lower estimates and the global lower
  *                                bound by lo, and the upper estimates
  *                                by hi, times the weight of the
  *                                component rather than dropping them,
  *                                and in the next call a value at the
  *                                stability centre within the accuracy of
  *                                the bound so kept proves it optimal [see
  *                                FModChg()]; otherwise only shift() is
  *                                read, as an interval is not there. The
  *                                default 10 has bits 1 and 3
  *
  * - intMPV2Form [0]: storage frame of the Master Problem, in both its
  *                    primal and its dual form: 0 selects the displacement
  *                    form, while 1 selects the iterate form, where the
  *                    primal variables are the absolute point x and the
  *                    constants of the primal cuts are raw [see
  *                    MasterProblemBlock::set_v2_form()]. A cut with
  *   subgradient \f$g_i\f$ and linearization error \f$\alpha_i\f$ at
  *   the stability center \f$\bar{x}\f$ reads
  *   \f$v \geq \langle g_i , d \rangle - \alpha_i\f$ in the variable
  *   \f$d = x - \bar{x}\f$ in the displacement form (constants close to
  *   0 at the cuts that matter, re-shifted at each move of the center),
  *   and \f$v \geq \langle g_i , x \rangle + f( \bar{x} ) - \alpha_i
  *   - \langle g_i , \bar{x} \rangle\f$ in the variable x in the iterate
  *   form, whose constants in the primal master are the raw ones and do
  *   not depend on \f$\bar{x}\f$, while the dual master stores them as
  *   differences from \f$f( \bar{x} )\f$, shifted by the change of
  *   \f$f( \bar{x} )\f$ at each move of the center. The two problems are
  *   the same.
  *
  * - intMPHScaling [1]: bit-wise numerical scaling of the
  *                     PolyhedralFunctionBlock representing each hard
  *                     component in the Master Problem:
  *                     bit 0 enables local row scaling, bit 1 enables global
  *                     epigraph scaling. Hence 0 = none, 1 = local only,
  *                     2 = global only, 3 = both. Local scaling multiplies
  *   the row \f$\langle a_i , x \rangle + b_i\f$ of each cut by
  *   \f$1 / \sqrt{ \max\{ 1 , \| a_i \|_\infty , | b_i | \} }\f$,
  *   global scaling the epigraph variable by one factor given by the same
  *   formula on the median of these measures over the rows (recomputed
  *   only when the median moves by more than two orders of magnitude)
  *   [see PolyhedralFunctionBlock], the row half of one iteration of the
  *   infinity-norm equilibration of Ruiz (2001); both leave the problem
  *   unchanged. The default is the local row scaling, which changes by a
  *   few per cent, in either direction, the times of the instances that are
  *   well conditioned, and rescues the instances whose rows differ by orders
  *   of magnitude, e.g., those written with a sentinel instead of a bound.
  *
  * - intMaxLevelNR [5]: maximum number of consecutive level noise
  *                     reductions under the pure level stabilization. A
  *   Null Step after which the Master Problem is unchanged (no new
  *   linearization has changed it) and the level-row multiplier is at most
  *   1 is a level noise reduction: Delta is multiplied by dblLStabIncr
  *   instead of being shortened, and the level L = Fi( Lambda ) - Delta is
  *   set again. A Null Step with the Master Problem unchanged after which
  *   Delta is enlarged because the steps have been tiny for a while counts
  *   as well. The count is reset by a Serious Step or by a change of the
  *   Master Problem; when it reaches intMaxLevelNR the solver stops with
  *   kLowPrecision. It does not apply to the level master with lambda
  *   fixed to 1 [see bits 3 and 4 of intDoEasy], which is a proximal one
  *   that no level changes: there a Null Step that leaves the Master
  *   Problem unchanged is followed by the proximal noise reduction, which
  *   increases t [see LevelIsProximal()].
  *
  * - intCmpAggrSeed [42]: the seed of the random generator that assigns the
  *                       components to the aggregated ones the master
  *   problem sees [see dblCmpAggr]; the same seed gives the same groups.
  *
  * - intCmpAggrRule [0]: how the groups of non-easy components are formed
  *                      and run [see dblCmpAggr]; bits 0 and 1 say how
  *   the components are assigned to the groups:
  *
  *   0 = at random, with the seed intCmpAggrSeed;
  *
  *   1 = by scale: every component is computed once at the current point
  *       when the Block is set, the components are sorted by the norm of
  *       their linearization there, and each group takes consecutive ones,
  *       so that the members of a group have similar scale;
  *
  *   2 = similar supports: the components are sorted by the (ordered) set
  *       of their active Variable, and each group takes consecutive ones,
  *       so that the members of a group share as many Variable as possible;
  *
  *   3 = spread supports: the same order as 2, but the components are dealt
  *       to the groups in turn, so that the members of a group share as few
  *       Variable as possible.
  *
  *   Ties (e.g., all the supports equal) keep the original order of the
  *   components. Bit 2 (+4) says how the groups are run: without it, the
  *   absolute accuracies of a group (the tightest of those of its members,
  *   dblAAccMlt at most 1e-7) are shared out among its members in
  *   proportion to what each of them was worth at its last evaluation, and
  *   with it in equal parts [see C05SumFunction::set_equal_shares()].
  *
  * - intTDisc [0]: if positive and intMPStbl == 2 (doubly stabilized), the
  *                first intTDisc iterations of every call of compute() are
  *   doubly stabilized, and they are used to discover the proximal parameter:
  *   after them the level row is switched off for the rest of the call, and
  *   t is set to the geometric mean of the last 5 values of t * ( 1 +
  *   lambda ), lambda being the multiplier of the level row, i.e., of the
  *   proximal parameters the level steps have implicitly used; from there on
  *   the method is proximal, with the usual rules for t. With 0 the doubly
  *   stabilized method is used throughout. The values
  *   \f$t ( 1 + \lambda )\f$ are those the doubly stabilized method
  *   gives to t at a serious step [W. de Oliveira, M. Solodov, Math.
  *   Program. 156, 2016, Algorithm 1], i.e., the proximal parameters
  *   that the level row has chosen; the geometric mean and the switch are
  *   our construction.
  *
  * - intIntVars [0]: with 0 every Variable of the C05Function is treated as
  *   continuous, even when ColVariable::is_integer() says otherwise, so that
  *   what is minimized is the continuous relaxation; with 1 the integer
  *   Variable are kept integer, i.e., what is minimized is f over the
  *   integer points of its domain, along the lines of the stabilized
  *   Benders' methods of van Ackooij, Frangioni and de Oliveira (Comput.
  *   Optim. Appl. 65, 2016) [see integer_direction()]. The Master Problem must
  *   then be primal (intMPPrimal == 1), in raw form (intMPV2Form == 1), and
  *   either proximal (intMPStbl == 0) or level (intMPStbl == 1), which
  *   make it a mixed-integer quadratic problem, linear if all the integer
  *   Variable are binary [see integer_level_direction()], or with the trust
  *   region (intMPStbl == 4) or no stabilization (intMPStbl == 3), which
  *   make it a mixed-integer linear one that any :MILPSolver can solve, the
  *   latter being the cutting-plane master from the start; its Solver must
  *   keep the integer Variable integer (e.g., a :MILPSolver with
  *   intRelaxIntVars == 0), with the integrality tolerance dblIntFeasTol,
  *   and its relative gap has to be tighter than dblRelAcc, since the value
  *   of the cutting-plane master is the lower bound. Otherwise compute()
  *   throws std::logic_error; the
  *   bundle is never cleaned of the linearizations that are not in the
  *   optimal base, since without the multipliers of a continuous master
  *   there is no base, hence intBPar2 has to be large enough for all of
  *   them. The stabilized Master Problem is given the cutoff
  *   \f$ F( \bar{x} ) - ( 1 + 10^{-3} ) \varepsilon \f$, \f$ \varepsilon \f$
  *   = max_error(), so that a point where its Solver stops is better than
  *   the centre by more than \f$ \varepsilon \f$ in the model [see
  *   integer_master()]. If no Variable is integer, 1 is the same as 0.
  *
  * - intXtrLife [0]: if positive, an "extra" item, i.e., one fetched from a
  *   component beyond the first at the same function evaluation [see
  *   intBPar3], is eliminated once it has had a zero multiplier for the last
  *   intXtrLife steps, rather than intBPar1 ones; the extra items, e.g., the
  *   epsilon-optimal solutions that a Solver gives with intMaxSol > 1, are
  *   not as valuable as the first one, and keeping them as long makes the
  *   Master Problem grow with their number. With 0 they are treated as the
  *   other items.
  *
  * - intXtrOnNS [0]: with 1, more than intBPar4 items are fetched from a
  *   component only at the evaluations that follow a null step, i.e., when
  *   the model has been found inaccurate, and intBPar4 ones otherwise; with
  *   0, up to the current number [see intBPar3 and intBPar6] at every
  *   evaluation.
  *
  * - intMPFixQuad [0]: with 1, the dual Master Problem with the proximal
  *   stabilization keeps its quadratic term fixed and has t in the
  *   coefficients of z in its rows instead [see
  *   MasterProblemBlock::set_fixed_curvature()]: with
  *   \f$z' = \sqrt{t} \, z\f$ the term \f$( t / 2 ) \| z \|_2^2\f$
  *   becomes \f$( 1 / 2 ) \| z' \|_2^2\f$, and \f$z_j\f$ appears as
  *   \f$z'_j / \sqrt{t}\f$ in the rows. It is the same problem, but a
  *   Solver that drops the basis when the quadratic term changes (as
  *   GUROBI does) re-optimizes from it after each change of t; it is read
  *   when the Master Problem is formed.
  *
  * - intMPAlphaRef [0]: with r > 0, at every r-th move of the reference of
  *   the Master Problem (a serious step, or the values of the components
  *   at the stability centre read again) the constants of its rows are
  *   recomputed from the raw constants of the linearizations, e.g., the
  *   linearization error
  *   \f$\alpha_i = f_k( \bar{x} ) - a_i - g_i^\top \bar{x}\f$, with a
  *   compensated scalar product and sum, rather than shifted by the move,
  *   \f$\alpha_i' = \alpha_i + ( f_k( \bar{x}' ) - f_k( \bar{x} ) ) -
  *   g_i^\top ( \bar{x}' - \bar{x} )\f$, whose roundings add up over the
  *   moves [see MasterProblemBlock::set_alpha_refresh()]; with 0 they are
  *   always shifted. The two are the same in exact arithmetic.
  *
  * - intBoxLB [0]: which lower bound on f over the box \f$ [ L , U ] \f$
  *   of the variables box_lower_bound() computes at each master problem,
  *   with \f$ y^* \f$ its trial point and \f$ M = f( \bar\Lambda ) +
  *   \min\{ v^* , 0 \} \f$ the value of the model there:
  *
  *   0 = the Hölder bound on the aggregate \f$ z^* \f$, \f$ M - \sum_j
  *       | z^*_j | \max\{ | L_j - y^*_j | , | U_j - y^*_j | \} \f$, which
  *       is \f$ - \infty \f$ as soon as a \f$ j \f$ with \f$ z^*_j \neq 0
  *       \f$ has an infinite bound;
  *
  *   1 = the bound by sign on the aggregate \f$ c = z^* + lo - up \f$ of
  *       the rows only, without the normals \f$ lo \f$, \f$ up \f$ of the
  *       box [see MasterProblemBlock::get_box_multipliers()],
  *       \f[
  *         M + \sum_j \min\{ c_j ( L_j - y^*_j ) , c_j ( U_j - y^*_j ) \}
  *       \f]
  *       (\f$ 0 \cdot \infty = 0 \f$), never below the one of 0 and finite
  *       as soon as \f$ c \f$ points to a finite bound on every
  *       coordinate; for the Lagrangian dual of \f$ A u \leq b \f$ over
  *       \f$ \Lambda \geq 0 \f$, \f$ c \f$ is the residual \f$ b - A \hat u
  *       \f$ of the convexified primal solution, and the bound is finite
  *       as soon as \f$ \hat u \f$ is feasible;
  *
  *   2 = as 1, but over an enclosure of the minima. Any \f$ c \f$ of 1
  *       gives the minorant \f$ a + \langle g , \Lambda \rangle \leq f(
  *       \Lambda ) \f$, with \f$ g = c \f$; if \f$ g_j \f$ is nonzero and
  *       points to the finite bound \f$ B_j \f$ of every \f$ j \in J \f$,
  *       the coordinates with one infinite bound, and is 0 on the free
  *       ones, then every minimum \f$ \Lambda^* \f$ has
  *       \f[
  *         \sum_{ j \in J } | g_j | \, | \Lambda^*_j - B_j | \leq R =
  *         f( \bar\Lambda ) - a - \sum_{ j \in J } g_j B_j
  *         - \sum_{ j \notin J } \min_{ [ L_j , U_j ] } g_j \Lambda_j
  *       \f]
  *       (the Slater argument: for a Lagrangian dual, \f$ g \f$ is the
  *       residual of a strictly feasible convexified primal solution),
  *       and the bound of 1 is taken over this set, i.e., the terms of
  *       \f$ J \f$ give \f$ \sum_{ j \in J } c_j ( B_j - y^*_j ) + R
  *       \min\{ 0 , \min_{ j \in J } \pm c_j / | g_j | \} \f$, finite
  *       whatever the sign of \f$ c_j \f$. The minorant kept is the one
  *       with the smallest \f$ R / \min_J | g_j | \f$; it is dropped when
  *       f changes.
  *
  *   The bound is a certified one: the center is optimal if its value is
  *   within \f$ \varepsilon \f$ of it [see IsOptimal()], and it is the
  *   global lower bound of the solver if larger. Only the proximal (not
  *   pure level) and the trust region masters are covered.
  *
  * - intPoolSep [0]: separation from the global pools before the oracles
  *                   are called [see pool_separation()]. With 0 nothing is
  *   done. Otherwise, at each trial point \f$x_+\f$ the rows of each hard
  *   component k that are in its global pool but not in the bundle (those
  *   that left it, kept there whatever intBPar7 says) are valued at
  *   \f$x_+\f$: with \f$\ell_k = \max_i \{ \langle g_i , x_+ \rangle +
  *   \alpha_i \}\f$ over the diagonal ones and \f$M_k\f$ the model value
  *   of k at \f$x_+\f$ (its lower estimate there), the row attaining
  *   \f$\ell_k\f$ enters the bundle if
  *   \f[
  *     \ell_k - M_k > \tau \mu / H \; ,
  *   \f]
  *   with \f$\tau\f$ = dblPoolSepTol, H the number of hard components and
  *   \f$\mu\f$ the distance of the lower estimate of the function at
  *   \f$x_+\f$ from the null-step target, and the lower estimate of k
  *   becomes \f$\ell_k\f$; the most violated vertical row enters as well.
  *   Every row of a pool is a valid linearization, computed by the oracle at
  *   some earlier point, hence it is a lower oracle in the sense of de
  *   Oliveira, Sagastizabal and Lemarechal (Math. Program. 148, 2014) and
  *   the null-step test with these lower estimates is that of the
  *   incremental method [see dblMinNrEvls]; the rows only enter the bundle,
  *   so the optimal dual solution of the last Master Problem stays
  *   feasible and the beta-strategy stays monotone (Frangioni, SIAM J.
  *   Optim. 13, 2002, Definition 4.6). Bit 1 (+2) adds the null step
  *   without oracles of Wolf, Fabian, Koberstein and Suhl (Eur. J. Oper.
  *   Res. 239, 2014): if the rows that have entered prove the null step, or
  *   a vertical one has entered, no component is evaluated at
  *   \f$x_+\f$; this only happens when the incremental evaluation would
  *   stop at its first evidence anyway (dblMinNrEvls is 0 and dblIncrCost
  *   does not ask for more) and the linearization errors are those of the
  *   true values. Bit 2 (+4) values a group of components [see
  *   dblCmpAggr] by the pools of its members: with \f$h\f$ the members,
  *   \f[
  *     \ell_g = \sum_h \max \{ \max_n \{ \langle g_{h,n} , x_+ \rangle +
  *               \alpha_{h,n} \} , LB_h \}
  *   \f]
  *   is the value of a linearization of the group (the sum of minorants of
  *   the members), at least as large as each row of the group, which is
  *   stored in the pool of the group and enters the bundle in place of
  *   the largest row of the group [see
  *   C05SumFunction::set_current_combination()]. The scan costs one dot
  *   product per row of the pools, and the pools keep the linearizations
  *   (e.g., a Solution each in a LagBFunction) that intBPar7 would delete.
  *   The rows are read back from the pools by name, hence a component has to
  *   give back, under a name, the linearization it stored there, whatever
  *   was computed afterwards (as LagBFunction and BendersBFunction do).
  *
  * - intTScale [0]: whether the parameters of t are relative to a
  *   reference value \f$t_{ref}\f$, and how this is computed. Under
  *   \f$f \to a f\f$ and \f$x \to b x\f$ the subgradients scale as
  *   \f$a / b\f$ and the master problem is the same iff \f$t \to ( b^2 /
  *   a ) t\f$; the factors of the t-strategies follow this law, the
  *   absolute values of dbltInit, dbltMinor, dbltMaior, dbltEmpty and
  *   dbltStar do not. The value is bit-wise:
  *
  *   = bit 0 (+1): the five parameters above (dbltEmpty only if positive)
  *     are multiplied by \f$t_{ref}\f$, which scales as \f$b^2 / a\f$,
  *     so that the whole method is invariant under the two changes of
  *     scale (up to the \f$\max\{ | f | , 1 \}\f$ of the relative
  *     accuracy). \f$t_{ref}\f$ is computed at the first Master Problem
  *     in which every hard component has a diagonal linearization, from
  *     the value \f$f( \bar{x} )\f$ at the stability center and from
  *     \f$\hat{g}\f$, the gradient of the 0-th component plus, for each
  *     hard component, its diagonal linearization with the smallest
  *     linearization error; before it, \f$t_{ref} = 1\f$. When
  *     \f$t_{ref}\f$ changes, t and the values derived from it are
  *     multiplied by the ratio of the new value to the old one. The value
  *     is left as it is if \f$\hat{g} = 0\f$;
  *
  *   = bit 1 (+2): \f$t_{ref} = ( f( \bar{x} ) - LB ) / \| \hat{g}
  *     \|_2^2\f$ when a finite valid lower bound \f$LB < f( \bar{x}
  *     )\f$ is known (the global lower bound of the Block or the one the
  *     algorithm has proven), i.e., the step of Polyak [B.T. Polyak,
  *     "Minimization of unsmooth functionals", USSR Comput. Math. Math.
  *     Phys. 9(3):14-29, 1969], at which the linear model along \f$-
  *     \hat{g}\f$ reaches \f$LB\f$;
  *
  *   = bit 2 (+4): otherwise \f$t_{ref} = | f( \bar{x} ) | / \| \hat{g}
  *     \|_2^2\f$, the step of Polyak with 0 as the guess of \f$LB\f$,
  *     scale free under \f$f \to a f\f$ but not under \f$f \to f +
  *     c\f$; with bit 2 not set \f$t_{ref} = \| \bar{x} \|_2 / \| \hat{g}
  *     \|_2\f$, the step that moves by the size of the point, and the
  *     former only if \f$\bar{x} = 0\f$ (1 in place of \f$| f |\f$ if
  *     this is 0 as well). With the trust region t is a radius, which
  *     scales as \f$b\f$, and \f$t_{ref}\f$ is the value above times
  *     \f$\| \hat{g} \|_2\f$, i.e., the length of that step;
  *
  *   = bit 3 (+8): \f$t^* = \f$ dbltStar \f$\tau\f$, where
  *     \f$\tau\f$ is the largest value of t that has given a serious step
  *     in this call of compute(), or t before the first one, whatever bit
  *     0 is. If \f$f\f$ has
  *     quadratic growth with modulus \f$\mu\f$ (\f$f( x ) - f^* \geq (
  *     \mu / 2 ) \mathrm{dist}( x , X^* )^2\f$) and \f$\mu t^* > 1\f$,
  *     the test \f$\sigma^* + ( t^* / 2 ) \| z^* \|_2^2 \leq
  *     \varepsilon\f$ gives \f$f( \bar{x} ) - f^* \leq \varepsilon \mu
  *     t^* / ( \mu t^* - 1 )\f$; \f$\mu\f$ scales as \f$a / b^2\f$, so
  *     the certificate is scale free only with a relative \f$t^*\f$, and
  *     the values of t of the serious steps are of the order of \f$1 /
  *     \mu\f$. After the first serious step \f$t^*\f$ is nondecreasing
  *     in a call, and the test can only become stricter;
  *
  *   = bit 4 (+16): \f$t_{ref}\f$ is computed anew at each call of
  *     compute(); otherwise, only when t is set to its initial value,
  *     i.e., at the first call, at the resets of the algorithm [see
  *     intRstAlg] and of the bundle, and after a change of intTScale.
  *
  *   Since \f$t_{ref}\f$ is computed a finite number of times in a call,
  *   dbltMinor and dbltMaior are constants along any infinite sequence of
  *   steps, which is all the convergence of the method needs.
  *
  * - intIncrOrder [0]: the order in which the sequential inner loop
  *                     evaluates the hard components at a trial point.
  *   With 0, round-robin from the one after the last evaluated. With 1,
  *   the component with the largest \f$r_k / c_k\f$ first, with
  *   \f$r_k\f$ the average relative model error of dblIncrPred and
  *   \f$c_k\f$ the exponential average of the seconds of its evaluations
  *   (the mean of the others when it has none): the greedy choice to show
  *   a null step at the least cost of oracle. A component with no
  *   \f$r_k\f$ yet, or not evaluated in as many inner loops as there are
  *   hard components, comes first, so that each one is evaluated within a
  *   bounded number of iterations; ties go round-robin. The parallel inner
  *   loops always go round-robin.
  *
  * - intVrtMng [0]: how long the vertical linearizations (the feasibility
  *                  cuts of the components) stay in the bundle:
  *
  *   0 = as the diagonal ones: one out of base for intBPar1 iterations is
  *       removed, unless the stabilization is the trust region or there is
  *       none, which keep them out of base [see SimpleBStrat()], and when
  *       the bundle of the component is full one may be freed or folded
  *       into a vertical aggregate [see BStrategy()];
  *
  *   1 = never removed for age, whatever the stabilization, as the trust
  *       region and no stabilization do with 0; they may still be freed or
  *       aggregated when the bundle of the component is full, a diagonal item
  *       out of base being freed first;
  *
  *   2 = never removed, freed nor aggregated, the rule of the first
  *       versions of the code: a bundle full of vertical items has no room
  *       for the next one, and compute() ends with kError ("no space in the
  *       bundle"). With a finite intBPar2 this does not guarantee anything
  *       more than 1, the feasible region needing not be a polyhedron.
  *
  *   What happens to the vertical items in a compute() is summarized in its
  *   log [see intLogVerb] and by get_vertical_stats().
  *
  * - intMPSupports [0]: with 1, and the sparse multipliers (the components
  *   not all on the same Variable), each row of the master problem of a
  *   hard component has only the entries of the Variable of the component,
  *   its support \f$ S_k \f$ [see MasterProblemBlock::configure()], rather
  *   than one per Variable of the BundleSolver: the memory of the rows and
  *   the time of whatever goes through them scale with
  *   \f$ \sum_k |S_k| \f$ rather than with n times the number of
  *   components. A component that loses some of its Variable while others
  *   keep them, or gets one that others have already, then has its rows
  *   changed in place [see MasterProblemBlock::remove_from_support() and
  *   MasterProblemBlock::add_to_support()], keeping its bundle, while with 0
  *   its linearizations are reloaded from its global pool. It is read when
  *   the master problem is built, i.e., at the first compute() after
  *   set_Block(). With 0, the default, the rows have all the Variable, as
  *   the Solver of the master problem may expect [e.g., BDMinQuadSolver].
  *
  * Before each compute() of a hard component, the BundleSolver gives it the
  * value of its model at the point (at least the lower bound of the
  * component, if any) as the estimate of its value [see
  * ThinComputeInterface::set_value_estimate()]: a lower one for a convex
  * component, an upper one for a concave one, the other end infinite. The
  * model is made of linearizations of the component, and hence it is below
  * a convex one and above a concave one; the value is the one that the
  * master problem has already computed, and it is given only when it is
  * the model at the point that is evaluated: not with Modification waiting
  * to be processed, with no linearization of the component in the bundle,
  * with a master solved with low precision or whose rows of each component
  * have no mass (as the primal pure level one may have), with integer
  * Variable, nor at a point that is not the one of the master, scaled,
  * clamped into the box or rounded [see SetupFiEstimate()].
  *
  * Conversely, the estimate given to the BundleSolver itself
  * [see ThinComputeInterface::set_value_estimate()] serves its next
  * compute(): its lower end for a convex function, its upper end for a
  * concave one, the only one it keeps [see set_value_estimate()], is a
  * global bound on the optimal value as the one of the
  * Block [see get_valid_lower_bound() in Block.h], and the larger of the two
  * is the one that the master problem, the level and the stopping test
  * use, for that compute() only. What the master problem proves with it in
  * the master is a bound on max{ f , L }, L being the estimate: at the
  * start of the next compute() the bounds within the accuracy of L go,
  * while those clearly above it, which hold for f whatever L is, stay, and
  * the global lower bound is again that of the Block [see
  * forget_global_LB()]. */

 void set_par( idx_type par , int value ) override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// set the double parameters of BundleSolver
 /** Set the double parameters specific of BundleSolver, together
  * with the parameters of CDASolver that BundleSolver actually
  * "listens to":
  *
  * - dblMaxTime [Inf< double >()]: maximum CPU time for the next call to
  *                               compute(), in seconds; a non-positive value
  *                               says that the time is already up, so that a
  *                               caller handing down what is left of a budget
  *                               need not special-case the exhausted case,
  *                               and compute() returns kStopTime having done
  *                               no work. The components and the Solver of
  *                               the MasterProblemBlock are given what is
  *                               left of it, unless their own dblMaxTime is
  *                               shorter, and have the latter back when
  *                               compute() ends, also by an exception
  *
  * - dblRelAcc [1e-6]: relative accuracy for declaring a solution optimal
  *                     (the "easy part", see dbltStar below for the
  *                     "complicated part")
  *
  * - dblAbsAcc [Inf< double >()]: absolute accuracy for declaring a solution
  *                              optimal; if INF, it is disabled; see dbltStar
  *   below for a detailed recount on how this is used
  *
  * - dblUpCutOff [Inf< double >()], dblLwCutOff [- Inf< double >()]: the
  *   cutoffs of Solver.h. compute() stops with kCutOff as soon as a point
  *   is at least as good as asked, i.e., its value is at least dblUpCutOff
  *   for a concave function (which is maximized) and at most dblLwCutOff for
  *   a convex one, the point becoming the stability centre so that get_lb()
  *   / get_ub() report its value; or as soon as the certified global bound
  *   on the optimal value (not a conditional one, see set_valid_lower_bound()
  *   in AbstractBlock.h) proves that no point can be, i.e., it is at most
  *   dblLwCutOff for a concave function and at least dblUpCutOff for a
  *   convex one. An infinite cutoff is never reached.
  *   The former cutoff (dblLwCutOff for a convex function, dblUpCutOff for a
  *   concave one) is also a lower bound L on the function f the solver
  *   minimizes [see cutoff_point()] below which the caller does not care
  *   where the minimum is: either min f >= L, and L is a valid bound, or a
  *   point with f <= L exists, and compute() stops with kCutOff as soon as
  *   it finds one. Thus, with either Master Problem, L is the global lower
  *   bound of the master, or the largest between it and the true one, if
  *   any [see global_LB_row()]; in a Branch-and-Bound whose
  *   relaxation this solver computes, the cutoff is the value of the
  *   incumbent, which then stabilizes the dual of the node. Yet L is a
  *   cutoff, not a bound: what the master proves is a bound on max{ f , L },
  *   which is one on f only if it is above L, and only then it is recorded
  *   as the global lower bound that get_lb() / get_ub() report; the level
  *   target is never put below L, so that an empty level keeps proving that
  *   min f is above it. A master optimal at the bound, i.e., an optimality
  *   test passed with the value at the stability centre within the accuracy
  *   of L, has only found a point as good as asked up to the accuracy, and
  *   compute() returns kCutOff rather than kOK. A master that fails with
  *   the bound is solved again without it, which then stays out until
  *   compute() returns. With infinite cutoffs, with a quadratic 0-th
  *   component (L is a value of f, while the value row of the master has
  *   f without the quadratic part [see global_LB_row()]), or with the
  *   primal master and easy components (its value row has the hard
  *   components only),
  *   nothing of this happens; with the dual master and easy components
  *   that it cannot scale, which fix lambda to 1 [see MasterProblemBlock],
  *   the bound is in the master but bounds nothing, and the hard
  *   components with no linearization keep their fictitious bound [see
  *   sync_fictitious_LB()]
  *
  * - dblCutOffGap [Inf< double >()]: margin of a cutoff reached by the
  *   stability centre. With a finite cutoff L (dblUpCutOff for a concave
  *   function, dblLwCutOff for a convex one) and a finite value g >= 0,
  *   compute() does not stop as soon as a point reaches L, but only once
  *   the stability centre, with value \f$ \bar{f} \f$, reaches it and the
  *   improvement the last master solved in this call predicts,
  *   \f$ - v^* \f$ (only if finite, i.e., if every component has a
  *   linearization in the bundle), or the gap to the global lower bound of
  *   the master, if any, is at most \f$ g | \bar{f} - L | \f$; with
  *   neither, it does not stop there. The predicted improvement is an
  *   uncertified surrogate of the distance to the optimum (the master is
  *   stabilized, and the set may be unbounded): with
  *   \f$ g = ( 1 - \sigma ) / \sigma \f$ the centre is worth about
  *   \f$ \sigma \f$ times the value the model predicts, the stopping
  *   rule of an inexact Dinkelbach / Newton method on the sign of a dual
  *   function. With g finite the cutoff is not put in the master as a
  *   lower bound, a trial point reaching it does not stop compute(), and
  *   the "optimal at the bound" exit is off. It is ignored with integer
  *   Variable and with level or doubly stabilized master problems. Inf,
  *   the default, stops at once, as without it; NaN and negative values
  *   are rejected.
  *
  * - dblMPAcc [0.5]: the error allowed on the value of the master problem,
  *   as a fraction of the accuracy required to the BundleSolver, i.e., of
  *   eps = min( dblRelAcc * max( 1 , | Fi | ) , dblAbsAcc ). Before each
  *   master problem its Solver is given chi * eps as dblAbsAcc, with
  *   chi = min{ dblMPAcc , 0.9 } [see below], unless it has a tighter one
  *   already, so that the Configuration [see
  *   strMPBSolverCfg] can ask for more and not for less. With the primal
  *   proximal master, no easy components and no integer Variable, where the
  *   stopping test takes the gap of the master problem into account, this is
  *   so only for the first one of each compute(): the others are asked for
  *   what was allowed to the one before [see below], which is much more than
  *   chi * eps as long as Delta* is large. dblRelAcc of that
  *   Solver is never changed, since it is relative to the value of the
  *   master problem, which may have nothing to do with that of Fi: a Solver
  *   that only honours that one, or that stops as soon as either is
  *   reached, has to be given a proper value by the Configuration.
  *   With the pure level stabilization the value is a squared distance that
  *   plays no such role, and it is left to the Solver, unless lambda is
  *   fixed to 1 [see bits 3 and 4 of intDoEasy].
  *
  *   Also, after each master problem and before any component is computed
  *   the error that has actually been made is measured: how much the value
  *   of the model at the trial point, that of the linearizations and of the
  *   lower bounds there, is above what the Solver says that it is, plus the
  *   gap between the bounds of the Solver (in the dual form, where that
  *   excess already contains the gap, the larger of the two). If it is more
  *   than chi times Delta* [see dblm1], or chi * eps * min{ 1 , t / | tStar
  *   | } if this is larger, and in any case than 1e-12 * max{ 1 , | Fi | }
  *   (which is also the least dblAbsAcc given to the Solver), then the
  *   oracles may be unable to decide the step
  *   however accurate they are: hence, dblFAccSol of the Solver, its
  *   dblAbsAcc, or both, according to where the error comes from, are
  *   tightened and the same master problem is solved again, with the same t.
  *   The former is divided by 10 until the end of compute(), and left as it is
  *   until then. With the pure level stabilization the model must also give at
  *   least 1 - chi times the decrease that the level asks for. The rest of
  *   the margin of the step is left to the oracles [see bit 3 of
  *   intTrgtMng]. A value of dblMPAcc above 0.9 is used as 0.9, since with
  *   chi = 1 an answer d* = 0 whose error is the whole Delta* would be
  *   accepted; the larger chi, the cheaper the master problem and the more
  *   accurate the oracles have to be. A step that is not decided with a master
  *   problem that is accurate enough, or that its Solver cannot make so, calls
  *   for noise reduction. If this ends with kLowPrecision, the log says which
  *   of the two is inexact.
  *
  *   With dblMPAcc == 0 all the accuracies of the Solver are left as they
  *   are. Note that a Solver may have a tightest value that it accepts
  *   (e.g., 1e-9 for the feasibility tolerance of Gurobi), which then is
  *   the one used.
  *
  * - dblEveryTTm [0]: periodicity of eEveryTTime events
  *
  * - dblNZEps [0]:    parameter controlling when the norm of the aggregated
  *                    subgradient z* is declared to be "almost 0". See
  *   intWZNorm for the details of how this is done in terms of which norm
  *   is used and how this constant is treated, as well as on the impact
  *   it has on the ability of BundleSolver to declare globally
  *   valid lower bounds (for a minimization problem, upper bounds for a
  *   maximization one). Choosing a very small value for dblNZEps may
  *   result in BundleSolver not being able to declare any
  *   global valid lower bound (especially if the alternative stopping
  *   criterion is used, see dbltStar), but on the other hand using a
  *   loose tolerance may result in declaring invalid global upper bound.
  *
  *   A relevant case where choosing a fair value for dblNZEps can be easier
  *   is that when the C05Function(s) is (are) Lagrangian function(s), since
  *   then z* is the violation of the relaxed constraints. Hence, the right
  *   value for dblNZEps (and its actual form, see intWZNorm) is the one
  *   corresponding to the tolerance required for declaring a solution of the
  *   original problem feasible.
  *
  * - dbltStar [1e+2]: optimality parameter related to subgradient scaling.
  *                    Proving that some point Lambda is optimal for a convex
  *   NonDifferentiable Optimization problem involves finding an all-0
  *   subgradient of the function at Lambda. If an all-0 vector is found in
  *   the epsilon-subdifferential of Lambda, then the point is
  *   epsilon-optimal. Note that if the minimization problem is subject to
  *   constraints, i.e., Fi() has to be minimized only on the points Lambda
  *   belonging to a convex set L, then the above is referred to a
  *   subgradient of the "actual function" ( Fi + I_L )( Lambda ), where I_L
  *   is the indicator function of L (evaluating to 0 inside L and to +INF
  *   otherwise). In other words, one has to show that there exists a(n
  *   epsilon-)subgradient of Fi() at Lambda that, *after projection on the
  *   frontier of L*, is all-0. Similar relationships hold for maximising
  *   concave NonDifferentiable functions with obvious changes.
  *
  *   A significant issue with this is that one typically cannot expect a true
  *   all-0 subgradient to be produced in practice; this eventually should
  *   happen but at the very least numerical errors have to be taken into
  *   account. Even worse, often the algorithm may find a "good" solution
  *   Lambda rapidly enough, but then struggle a long time to produce the
  *   corresponding all-0 subgradient that certifies its (almost) optimality.
  *   Of course, accepting a (projected) subgradient as being "almost 0" too
  *   early incurs the risk of stopping way before the optimal value is
  *   approached.
  *
  *   A stopping condition that may offer a good compromise between
  *   reliability (not stopping too far from the true optimum) and efficiency
  *   is
  *
  *     ( | tStar | / 2 ) * || z* ||^2_2 + Sigma*
  *                   <= min( dblAbsAcc , dblRelAcc * max( | Fi | , 1 ) )
  *
  *   where Fi is the current estimate of the optimal solution value (the
  *   value of the objective at the current stability center), tStar is an
  *   estimate of the longest step that can be performed, z* is the current
  *   aggregated Sigma*-subgradient (both z* and Sigma* being produced by the
  *   master problem) and || ||_2 is the Euclidean norm. tStar is related to
  *   the "scaling" of  Fi(), and it can be seen as the longest possible step
  *   that one can perform along (the opposite of) any (epsilon-)subgradient
  *   and still achieve a decrease; this means that
  *
  *      < - tStar * z* , z* > - Sigma*
  *
  *   an estimate of the maximum decrease in objective value that one can
  *   expect to achieve because of the mere existence of the non-0
  *   Sigma*-subgradient z*. Estimating tStar is nontrivial, although in
  *   proximal and trust-region Bundle methods tStar should be "just
  *   consistently larger, but not too much, of the value of t that actually
  *   results in SS". This may make it possible to find good values for the
  *   parameter by experiments, which are often stable enough between
  *   different instances of the same kind. This is why this stopping
  *   criterion is offered. Furthermore, a proper choice of tStar may help in
  *   the on-line adjustment of the crucial proximal parameter t, see
  *   inttSPar1, dbltSPar2 and all the numerous corresponding parameters.
  *
  *   In some cases, estimating tStar is not easy, while it may be easier to
  *   come up with a direct estimate of "when the norm is small enough"; see
  *   dblNZEps and intWZNorm. Thus, the alternative stopping criterion
  *
  *        Sigma* <= min( dblAbsAcc , dblRelAcc * max( | Fi | , 1 ) )
  *
  *        || z* || <= dblNZEps * < scaling factor >
  *
  *   is *always* used, where the choice of the norm and the scaling factor
  *   are controlled by intWZNorm. If tStar <= 0, this is actually the
  *   *only* stopping criterion employed, with (the absolute value of)
  *   tStar then only playing a role in the t-strategies (if any). This may be
  *   appropriate e.g. if the value of tStar providing the best performances
  *   turns out not to give a reliable stopping test. If, instead, tStar > 0,
  *   then both stopping tests are employed in parallel; note that it is
  *   always easy to ensure that the second stopping condition never "wrongly
  *   fires" by just setting dblNZEps == 0 (although this will make it very
  *   difficult to ever generate a valid global upper bound).
  *
  * - dblMinNrEvls [0]: min number/fraction of non-easy C05Function evaluated
  *                     at each iteration. The solver can stop computing
  *   function values (and linearizations) as soon as the conditions required
  *   to declare either a SS or a NS are satisfied. If there are many non-easy
  *   C05Function, this may lead to many master problems being solved, which
  *   may not be convenient depending on the relative cost of the master
  *   problem and of the oracle. This parameter specifies the number/fraction
  *   of the total number of non-easy components that need be evaluated before
  *   the conditions for NS/SS conditions are even checked and the function
  *   values. If the parameter is >= 0, then the minimum number of evaluated
  *   components is just int( dblMinNrEvls ). If, instead, dblMinNrEvls < 0,
  *   then the minimum number of evaluated components is
  *   < number of non-easy C05Function > * ( - dblMinNrEvls ), i.e.,
  *   (-) dblMinNrEvls indicates the fraction of components that necessarily
  *   have to be evaluated.
  *
  * - dblBPar5 [30]: parameter controlling the dynamic number of
  *                  linearizations to be fetched from each oracle at each
  *   iteration, see intBPar6 for details  *
  *
  * - dblm1 [0.01]: m1 factor in the all-important NS/SS decision. This
  *                 factor sets the lower target for the objective function
  *   value at the new iterate Lambda1, with the following formula: if
  *   m1 > 0, then
  *
  *        lower_target = UpFi + v* + m1 * Delta*
  *
  *   otherwise (m1 <= 0)
  *
  *        lower_target = UpFi + ( 1 + m1 ) * v*
  *
  *   where UpFi is the current upper estimate of the value of the objective
  *   function at the current stability center Lambda, v* < 0 is the
  *   predicted decrease at the new iterate Lambda1, i.e., the value there of
  *   the model (that of its linearizations and lower bounds, which is not
  *   exactly what an inexact Master Problem says that it is), and
  *   Delta* = D*_t( z* ) + Sigma* <= - v* is minus the optimal value of the
  *   Master Problem (that of its dual), with t the step scale t~ under the
  *   quadratic stabilizations, i.e., that of the proximal Master Problem
  *   whose step is d* [see MasterProblemBlock::get_step_scale()].
  *   Typically, lower_target should be "just a bit above UpFi + v*", which
  *   is the lowest possible value of Fi( Lambda1 ). Whenever a lower bound
  *   on Fi( Lambda1 ) is found that is >= lower_target, a Null Step can be
  *   safely declared.
  *
  * - dblm2 [0.99]: m2 factor in the all-important NS/SS decision. This
  *                 factor sets the upper target for the objective function
  *   value at the new iterate Lambda1, with the formula
  *
  *        upper_target = UpFi + ( 1 - m2 ) * v*
  *
  *   where UpFi is the current upper estimate of the value of the objective
  *   function at the current stability center Lambda and v* < 0 is the
  *   predicted decrease at the new iterate Lambda1. Typically, upper_target
  *   should be "just a bit below UpFi": whenever an upper bound on
  *   Fi( Lambda1 ) is found that is <= upper_target (which means that a
  *   "sizable decrease" has been achieved), a Serious Step can be safely
  *   declared. Note that it must be | m1 | < 1 and | m1 | <= m2 < 1; the
  *   latter is checked by compute(), which throws std::invalid_argument
  *   otherwise, so that m1 and m2 can be set in any order;
  *   m1 = m2 = 0 is theoretically possible, but not practically advisable,
  *   for polyhedral functions provided that both function values and v*
  *   are computed without numerical errors (which is typically
  *   impossible).
  *   Also, note that since | m1 | <= m2 the lower target is never above the
  *   upper one, hence both a SS and a NS may be possible
  *   at the same time, in which case the BundleSolver will
  *   typically favor the SS.
  *
  * - dblm3 [0.99]: factor governing the Noise Reduction for "unfaithful"
  *                 oracles that pretend to provide information with the
  *   required accuracy but in fact they do not. This results in negative
  *   linearization errors, and therefore possibly in detecting directions
  *   that are non-decreasing even for the model (hence even less so for
  *   the real function). To avoid this, if the aggregate linearization
  *   error \f$ \sigma^* \f$ is "too negative", i.e.,
  *
  *   \f[ \sigma^* \leq - m_3 \, D^*_t( z^* ) \f]
  *
  *   with \f$ D^*_t( z^* ) = ( t / 2 ) \| z^* \|_2^2 \f$, or
  *   \f$ t \| z^* \|_1 \f$ with the trust region (and \f$ \sigma^* \f$
  *   also below minus the accuracy),
  *   then a NR step is performed by increasing t (if this is still possible,
  *   otherwise compute() returns kLowPrecision). In the primal proximal
  *   master, whose Solver leaves the error \f$ \epsilon \f$ (its gap
  *   plus the excess of the model over the value it gives),
  *   \f$ \sigma^* \f$ may be as low as \f$ - \max \{ \| z^* \|
  *   \sqrt{ 2 t \epsilon } \, , \, \epsilon + D^*_t( z^* ) \} \f$ with
  *   exact oracles, and the test is made on \f$ \sigma^* + \max \{ 2 ,
  *   1 / m_3 \} \, \epsilon \f$, which the error of the master alone
  *   cannot make hold; with the other stabilizations no such bound is
  *   proved, and \f$ \sigma^* \f$ is used as it is. Traditionally
  *   m3 < 0.5 was required, but
  *   the latest developments have shown what m3 ~= 1 is possible, and it
  *   would appear that keeping m3 close to one could be preferable in
  *   practice.
  *
  * - dblmxIncr [10]: maximum increasing t-factor: each time t is increased
  *                   after a SS the new value of t must be <= t * dblmxIncr
  *   (t is the previous value). It must be dblmxIncr >= dblmnIncr > 1.
  *
  * - dblmnIncr [1.5]: minimum increasing t-factor: each time t is increased
  *                    after a SS the new value of t must be >= t * dblmnIncr
  *   (t is the previous value). It must be dblmxIncr >= dblmnIncr > 1: a
  *   value larger than the current dblmxIncr is taken to be dblmxIncr,
  *   hence dblmxIncr has to be set first.
  *
  * - dblmxDecr [0.1]: maximum decreasing t-factor: each time t is decreased
  *                    after a NS the new value of t must be >= t * dblmxDecr
  *   (t is the previous value). It must be 0 < dblmxDecr <= dblmnDecr <= 1.
  *
  * - dblmnDecr [0.66]: minimum decreasing t-factor: each time t is decreased
  *                     after a NS the new value of t must be <= t * dblmnDecr
  *   (t is the previous value). It must be 0 < dblmxDecr <= dblmnDecr <= 1:
  *   a value smaller than the current dblmxDecr is taken to be dblmxDecr,
  *   hence dblmxDecr has to be set first.
  *
  * - dbltMaior [1e+6]: maximum value of t; relative to \f$t_{ref}\f$
  *                     with bit 0 of intTScale, as are dbltMinor,
  *                     dbltInit, dbltEmpty (if positive) and dbltStar
  *
  * - dbltMinor [1e-6]: minimum value of t
  *
  * - dbltInit [1]: initial value of t. Choosing the "right" initial value
  *                 of t can clearly help the BundleSolver to perform
  *   better in the initial iterations, although the t-strategies should see
  *   to the fact that blatantly wrong t values are rapidly corrected.
  *   Giving a reasonable value to this parameter (and, consequently, to
  *   dbltMaior and dbltMinor) is in general nontrivial, but in practice a
  *   minor amount of tuning suffices to find reasonable values. Usually,
  *   there is a "right" order of magnitude for t, that is the one that is
  *   guessed by the t-heuristics during most of the run, even though the
  *   starting value is very different. Hence, a good setting for dbltInit
  *   is in that order of magnitude, while dbltMinor and dbltMaior should be
  *   set small/large enough to never enter into play. Also, a reasonable
  *   value for dbltInit typically provides good cues to a reasonable value
  *   for dbltStar (and vice-versa): a "good" value for dbltStar (i.e., one
  *   that actually ensures that the stopping point is RelAcc-optimal) is
  *   usually one or two orders of magnitude larger than a "good" tInit.
  *
  * - dbltSPar2 [1e-3]: numerical parameter for the long-term t-strategies;
  *                     see inttSPar1 for details
  *
  * - dbltSPar3 [0]: numerical parameter for "small heuristic changes in t".
  *                  The general gist of t-management is that there are three
  *   hierarchical levels: 1) on top, the long-term t-strategies that try to
  *   consider the stage at which the optimization process is [see inttSPar1
  *   and dbltSPar2 for details]; 2) in the middle, multi-step strategies
  *   that take into account what has happened "in the last few iterations"
  *   [see intMnSSC, intMnNSC, dblmxIncr, dblmnIncr, dblmxDecr, dblmnDecr];
  *   3) at the bottom, heuristic t-strategies that only look at information
  *   from the very current iteration [see inttSPar1]. In particular, both
  *   the top and the middle layer would stipulate that t cannot change unless
  *   conditions are met, and when it does the change satisfies other
  *   conditions (must be larger/smaller than ...), and then the heuristics
  *   are only used to help in picking the actual value. However, it can be
  *   useful to allow the heuristics to do "small changes in t" whatever the
  *   other levels dictate. This is the meaning of this parameter: if
  *   abs( dbltSPar3 ) > 1, then the heuristics are allowed to change the
  *   value of t even if it should be fixed according to the other mechanisms.
  *   The rub is that the change should be "small", that is:
  *
  *    = if dbltSPar3 > 1, then t can only get values in the interval
  *      [ t / dbltSPar3 , t * dbltSPar3 ] (for instance, with dbltSPar3 = 2
  *      t can at most double or halve); note that this implies that t can
  *      decrease during a SS and increase during a NS, which is contrary to
  *      usual practices but not necessarily wrong (the heuristics may "know
  *      better");
  *
  *    = if dbltSPar3 < - 1, then t can only be increased if a SS is being
  *      performed and decreased in a NS is being performed; in particular,
  *      for a SS t can be chosen in [ t , t * ( - dbltSPar3 ) ], while for
  *      a NS t can be chosen in [ t / ( - dbltSPar3 ) , t ].
  *
  *   Any value of dbltSPar3 such that abs( dbltSPar3 ) <= 1 is equivalent
  *   to 0, which means "t cannot be changed by the heuristics only".
  *
  * Level stabilization keeps an expected decrease Delta and installs the
  * level
  *
  *        L = Fi( Lambda ) - Delta .
  *
  * There are two regimes. If a reliable lower bound LB is known, Delta is
  * driven by the certified gap Fi( Lambda ) - LB. If no reliable LB is known,
  * Delta is exogenous: it is initialized heuristically and adjusted until the
  * level master either produces useful steps or proves a first valid LB. Pure
  * level stabilization does not use the usual t-strategy machinery; the
  * consecutive SS/NS counters are reused to decide when a level update is
  * significant enough to be performed.
  *
  * If the level master is empty, the current L is a valid lower bound. The
  * solver records it, switches to the reliable-LB regime if necessary, and
  * recomputes Delta from the certified-gap formula below.
  *
  * - dblLStabM [0.5]: m_l parameter in (0,1) for level stabilization.
  *   When a reliable lower bound LB is available, the expected decrease is
  *
  *        Delta = (1 - m_l) * ( Fi( Lambda ) - LB )
  *
  *   and the level is L = Fi( Lambda ) - Delta. Under a Null Step, after
  *   the usual consecutive-NS gate controlled by intMnNSC allows a significant
  *   stabilization update, Delta is shortened as
  *
  *        Delta <- m_l * Delta .
  *
  *   In doubly-stabilized mode this additionally requires the level-row
  *   multiplier from the last master solve to exceed 1e-8 (mu > 1 up to
  *   numerical tolerance). If either test fails, no NS relaxation is made.
  *   Pure-level mode keeps the counter gate alone. Empty-level recovery
  *   is independent of these gates.
  *
  *   With integer Variable the level has the same placement,
  *
  *        L = Fi( Lambda ) - max( eps , (1 - m_l) * ( Fi( Lambda ) - LB ) )
  *
  *   [see integer_level_direction()].
  *
  *   Under a Serious Step, if LB is reliable and the usual consecutive-SS gate
  *   controlled by intMnSSC allows a significant update, Delta is capped at
  *   the new centre:
  *
  *        Delta <- min( Delta ,
  *                      (1 - m_l) * ( Fi( Lambda+ ) - LB ) ) .
  *
  * - dblLStabDlt [0.1]: fallback exogenous Delta fraction used while no
  *   reliable lower bound is known. Both level modes first seed Delta from
  *   the predicted decrease of a proximal master solve with the level row
  *   disabled. Doubly stabilized retains its objective and enables the level
  *   afterwards; pure level switches to its projection objective. Both
  *   repeat the initialization if model changes reset the level, at the
  *   first iteration of the next call to compute() as well. If the initial
  *   probe cannot provide a positive predicted decrease, the heuristic value
  *   is
  *
  *        Delta = dblLStabDlt * max( | Fi( Lambda ) | , 1 ) .
  *
  *   In doubly stabilized mode this heuristic also provides a minimum for
  *   the probe-based Delta: a tiny initial t must not lock the method into
  *   tiny steps by making the predicted decrease too small.
  *
  *   This exogenous initialization is abandoned as soon as the solver
  *   discovers a reliable lower bound, either from a global certificate or
  *   because the current level master is empty.
  *
  * - dblLStabIncr [2.0]: multiplicative factor used only by pure level
  *   stabilization while no reliable lower bound is known. If too many
  *   consecutive Serious Steps have been performed, i.e., the intMnSSC gate is
  *   open, the last one has decreased Fi by at least Delta / dblLStabIncr,
  *   and the model is accurate enough according to dblLStabSmall, the
  *   exogenous expected decrease is enlarged as
  *
  *        Delta <- dblLStabIncr * Delta .
  *
  *   The condition on the decrease keeps Delta within a factor dblLStabIncr
  *   of the decrease that the steps actually obtain: without it Delta grows
  *   at every opening of the gate, the level target soon becomes
  *   unattainable, and the level constraint no longer stabilizes the master.
  *
  *   The consecutive-SS counter is reset when this significant level update is
  *   performed.
  *
  *   Pure level stabilization also escapes stagnation, with or without a
  *   lower bound: after \f$\max\{ 3 , \f$ intMnNSC \f$\}\f$ steps,
  *   with no sizable change of Fi in between, in which the master
  *   direction is tiny
  *   (\f$D^*_1( z^* ) \leq\f$ dblLStabSmall
  *   \f$\cdot \max\{ D^*_t( z^* ) + \sigma^* , \epsilon \}\f$, with
  *   \f$\epsilon\f$ the absolute accuracy, while
  *   \f$D^*_t( z^* ) + \sigma^* > \epsilon\f$) and so is the change of
  *   Fi, then
  *
  *        Delta <- dblLStabIncr^2 * Delta ,
  *
  *   at least dblLStabDlt * max( | Fi | , 1 ) without a reliable lower
  *   bound, and within [ dblLStabDlt * gap , ( 1 - dblLStabM ) * gap ]
  *   with one, gap being the distance from Fi to the bound. One ordinary
  *   increase is immediately undone by the NS rule on the cycling cases
  *   that motivate the rule, hence the square; this is our construction.
  *
  * - dblLStabSmall [1e-2]: threshold used with dblLStabIncr while no reliable
  *   lower bound is known. The Delta increase above is performed only if the
  *   relative model-error ratio
  *
  *        ( Fi( Lambda1 ) - Fi_{B,Lambda}( d* ) )
  *        ------------------------------------------- <= dblLStabSmall
  *             max( | Fi_{B,Lambda}( d* ) | , 1 )
  *
  *   is small enough. Here Fi_{B,Lambda} is the cutting-plane lower model
  *   built from the current bundle B at the stability centre Lambda, and d*
  *   is the master displacement to Lambda1. Negative numerator values are
  *   clipped to zero in the implementation. Internally BundleSolver stores
  *   vStar as a predicted improvement, hence
  *
  *        Fi_{B,Lambda}( d* ) = Fi( Lambda ) + vStar .
  *
  * - dblCmpAggr [0]: how much the non-easy components are aggregated before
  *                  the master problem sees them. With 0 every component is
  *   a component of the master problem, with 1 all of them are summed into
  *   a single one, and with a value x in between each component of the
  *   master problem is the sum of about a fraction x of them, i.e., there are
  *   round( 1 / x ) of them (but no more than the non-easy components). The
  *   components are assigned to the groups as intCmpAggrRule says (by
  *   default at random, with the seed intCmpAggrSeed), and the groups are
  *   as equal in size as possible.
  *   A group is a C05SumFunction: it is computed by computing all its
  *   members, and its linearizations are sums of theirs, which it stores in
  *   their global pools next to those of the other Solver of the Block,
  *   keeping to its own. Fewer components make a smaller master problem and
  *   a coarser model, i.e., cheaper iterations but typically more of them.
  *   The parameter is read when the Block is set, as the components are.
  *
  * - dblIncrCost [0]: when the incremental evaluation of the components
  *                   (dblMinNrEvls not -1) has already shown that the step
  *   is a null one, the components not yet evaluated are evaluated anyway if
  *   what they are expected to cost is at most dblIncrCost times what a
  *   master problem is expected to cost, since a null step decided on part
  *   of the components may discard a point that the whole evaluation would
  *   have made a serious step. Both costs are exponential averages of the
  *   times measured in the current run (an evaluation of one component, a
  *   solution of the master problem), and the rule starts working once both
  *   have been measured. With 0 the null step is taken as soon as it is
  *   shown, as the incremental evaluation always did; a very large value
  *   evaluates every component whenever a null step is shown. Only the
  *   sequential inner loop applies it.
  *
  * - dblIntRad [0.1]: with integer Variable and the trust region [see
  *                    intIntVars], the fraction p of the whole region by
  *   which the region of the stabilized master grows each time the centre
  *   is optimal in it: the k-th region lets min( 1 , k p ) of the binary
  *   Variable change (the local branching, at least 1 of them) and every
  *   other Variable with a finite box move by min( 1 , k p ) of its width
  *   (at least 1 if it is integer), while those with no finite box move by
  *   t, multiplied by dblmxIncr at each enlargement within [ dbltMinor ,
  *   dbltMaior ]; the enlargement that would make the region the whole
  *   one, the ( ceil( 1 / p ) - 1 )-th, removes the stabilization
  *   altogether instead. It must be in ( 0 , 1 ].
  *
  * - dbltSPar4 [0.3]: the factor beta >= 0 of Heuristic5 [see bit 10 of
  *                    inttSPar1], which multiplies t by exp( - beta c ).
  *
  * - dbltSPar5 [1]: the factor c >= 0 of the gate of Kiwiel's proximity
  *                  control at a NS [see bit 11 of inttSPar1], which
  *   decreases t only if the new linearizations have error at the
  *   stability center larger than c times the predicted decrease - v*;
  *   Kiwiel (1990) uses 10.
  *
  * - dbltEmpty [0]: the t of the master problem while the bundle is empty,
  *                  i.e., some hard component has no subgradient yet (a
  *   vertical linearization, which only cuts its domain, does not count);
  *   t goes back to its value as soon as each of them has one. With the
  *   proximal term, alone or with the level, this is also the t of a later
  *   call of compute() as long as the value at the stability centre is not
  *   known, if the Modification that have changed it have also removed
  *   items from the bundle: the first point with a finite value becomes
  *   the centre whatever its value, and it has better be close to the
  *   current one (the trust region does the same with dbltMinor), while a
  *   model that has kept all its items keeps its t. With 0, t is
  *   dbltMinor, and the first master gives the point of the domain closest
  *   to the starting one (which is the starting one itself if it is
  *   feasible and the 0-th component, if any, is null); a positive value is
  *   used as t up to dbltMaior, also below dbltMinor, which bounds t
  *   only once every hard component has a subgradient, and a negative one
  *   leaves t as it is, so that the first step is a step of the current t.
  *   The latter can be better when the starting point is known to be poor,
  *   but evaluating it first is what one wants when it is a good one, as
  *   in a reoptimization that has lost most of the bundle.
  *   With the vertical linearizations of a starting point far from the
  *   domain, a small t makes the master so badly scaled that its Solver may
  *   say it is empty when it is not: an empty master is therefore solved
  *   again with the value of t before it is believed.
  *
  * - dblIntFeasTol [0]: with integer Variable [see intIntVars], the
  *                      integrality tolerance given to the Solver of the
  *   Master Problem at each call of compute() [see
  *   MasterProblemBlock::set_int_feas_tol()], which overrides the one in its
  *   configuration; the point of the master is rounded before it is
  *   evaluated, and with a larger tolerance the linearization there may not
  *   cut away the point of the master, hence the default 0, which a Solver
  *   takes as the smallest value it allows. It must be >= 0.
  *
  * - dblMPXRefTol [0]: the tolerance of the "lazy reference" of the
  *                     displacement form of the Master Problem [see
  *   intMPV2Form and MasterProblemBlock::set_xref_tol()]: with 0 the cuts
  *   are moved to the stability centre at each move of it, with a positive
  *   value they are moved only when the centre is farther than that from
  *   the point they were last moved to (in the infinity norm), the rest of
  *   the shift being carried by the coefficients of z: with
  *   \f$x_{ref}\f$ that point, the cuts are written at \f$x_{ref}\f$ and
  *   z has the linear term \f$s \, \langle \bar{x} - x_{ref} , z
  *   \rangle\f$ (s = -1 for a convex function, 1 for a concave one),
  *   and \f$x_{ref}\f$ is set to \f$\bar{x}\f$ when
  *   \f$\| \bar{x} - x_{ref} \|_\infty >\f$ dblMPXRefTol. Only the dual Master
  *   Problem has it, the primal one ignoring the value, and the Master
  *   Problem is the same for any value, which only trades the cost of a move
  *   of the centre against the size of the constants of the cuts; under
  *   the trust region, where z is fixed to 0, the dual one takes 0 whatever
  *   is given. It is given to the Master Problem when this is built, i.e.,
  *   in set_Block(), and it must be >= 0.
  *
  * - dblPoolSepTol [0.5]: the share \f$\tau\f$ of the distance from the
  *                        null-step target that the rows recovered from
  *   the global pools [see intPoolSep] have to exceed, divided among the
  *   hard components: those left out, the nearly inactive ones, add up to
  *   at most \f$\tau\f$ times that distance. With 0 every violated row
  *   enters. It must be >= 0.
  *
  * - dblRecMPThr [1]: the share of the mass of the dual Master Problem
  *                    taken by its lower bound rows above which, before
  *   compute() returns, the Master Problem is solved once more without
  *   them, and the multipliers of that solve are the dual solution [see
  *   get_dual_solution()]. With r the multiplier of the global lower bound
  *   (which is also the cutoff, if any), \f$\gamma_k\f$ that of the lower
  *   bound of the k-th component and \f$\lambda\f$ the mass of the rows of
  *   each component, the share is
  *   \f[
  *     \rho = \max\{ \, r / ( \lambda + r ) \, , \, \max_k
  *             \gamma_k / \lambda \, \}
  *   \f]
  *   (1 if \f$\lambda = 0\f$). The combination that the dual solution gives
  *   divides the multipliers by \f$\lambda\f$: it is a convex one only if
  *   \f$\gamma_k = 0\f$, and its residual \f$w\f$ (in the Lagrangian case,
  *   that of the relaxed constraints) is only bounded by
  *   \f$\frac{t}{2} \| w \|^2 \leq \Delta / \lambda^2\f$, \f$\Delta\f$
  *   the gap of the Master Problem, which grows without bound as the bound
  *   row takes the mass, i.e., when the cutoff of a branch-and-bound is
  *   nearly tight. Without the bound rows the combination u minimizes
  *   \f$D^*_t( w( u ) ) + \sigma( u )\f$ (\f$\sigma\f$ its linearization
  *   error at the stability centre) over the convex hull of the bundle,
  *   whence \f$\Delta \leq D^*_t( w ) + \sigma \leq \Delta / \lambda^2\f$
  *   with the proximal stabilization (with the level, t is replaced by
  *   \f$t ( 1 + \eta )\f$, \f$\eta\f$ the multiplier of the level row)
  *   [see A. Frangioni, "Generalized Bundle Methods", SIAM J. Optim. 13(1),
  *   2002, section 9, for the recovery itself]. The solve changes nothing
  *   of the iterates and of the bounds; it is not made with integer
  *   Variable, nor when a component has no diagonal linearization, and if
  *   it fails the multipliers are those of the last Master Problem. Since
  *   \f$\rho \leq 1\f$, the default 1 never makes it, and 0 makes it
  *   whenever a bound row has a positive multiplier. It must be >= 0.
  *
  * - dblIncrPred [0]: when the incremental evaluation of the components has
  *                    shown a null step but not a serious one, the
  *   components not yet evaluated are evaluated anyway if the value of f at
  *   the trial point predicted from their past model errors is still that
  *   of a serious step. Each hard component k keeps the average \f$r_k\f$
  *   of its relative model error \f$e_k / ( - v^* )\f$, with \f$e_k\f$
  *   the increase of the lower estimate of f that its evaluation at a
  *   trial point gives (i.e., \f$f_k( x ) - \check{f}_k( x )\f$ with an
  *   exact oracle) and \f$v^*\f$ the predicted decrease: \f$r_k\f$ is the
  *   first such ratio, then the mean of the previous \f$r_k\f$ and the new
  *   ratio. A component with no ratio yet takes the mean of the others, or
  *   of those measured at this trial point. With \f$\pi\f$ = dblIncrPred,
  *   \f$\underline{f}( x )\f$ the lower estimate and \f$\bar{\tau}\f$
  *   the upper target of dblm2, the evaluation goes on as long as
  *   \f[
  *     \underline{f}( x ) + \pi \, ( - v^* ) \sum_{k \text{ not
  *     evaluated}} r_k \;\leq\; \bar{\tau} \; .
  *   \f]
  *   A null step decided on part of the components may discard a point
  *   that the whole evaluation makes a serious step whenever the total
  *   model error lies between the two targets of dblm1 and dblm2; the
  *   rule continues on these points only, and it stops at once when the
  *   lower estimate exceeds \f$\bar{\tau}\f$, i.e., when the step is
  *   null whatever the other components give. The order of the
  *   evaluations and the choice to continue are immaterial for
  *   convergence [W. van Ackooij, A. Frangioni, "Incremental Bundle
  *   Methods Using Upper Models", SIAM J. Optim. 28(1), 2018, section 3].
  *   With 0 the null step is taken as soon as it is shown; larger values
  *   continue on fewer points. It acts together with dblIncrCost (either
  *   one continues) and, unlike it, in the parallel inner loops too; it
  *   must be >= 0. */

 void set_par( idx_type par , double value ) override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// move the string parameters of BundleSolver
 /** Move in the string parameters specific of BundleSolver,
  * together with the parameters of CDASolver that BundleSolver
  * actually "listens to":
  *
  * - strEasyCfg [empty]: filename from where the Configuration of the
  *                       "easy" components is taken. If not empty,
  *   strEasyCfg must be a filename (of either a text file or a netCDF
  *   one) out of which a ComputeConfiguration is loaded via a call to
  *   Configuration::deserialize( const std::string ); the ComputeConfig
  *   is then set to each of the "easy" components of the problem (via a
  *   call to set_ComputeConfig) at the time in which the
  *   BundleSolver is registered to the Block; if strEasyCfg
  *   is empty or deserialize() returns nullptr, then set_ComputeConfig()
  *   is not called.
  *
  * - strHardCfg [empty]: filename from where the Configuration of the
  *                       non-easy components is taken. If not empty,
  *   strHardCfg must be a filename (of either a text file or a netCDF one)
  *   out of which a ComputeConfiguration is loaded via a call to
  *   Configuration::deserialize( const std::string ); the ComputeConfig is
  *   then set to each of the non-easy components of the problem (via a call
  *   to set_ComputeConfig) at the time in which the BundleSolver is
  *   registered to the Block; if strHardCfg is empty or deserialize()
  *   returns nullptr, then set_ComputeConfig() is not called.
  *
  * - strMPBSolverCfg [empty]: filename from where the Configuration of
  *                            the Solver associated with the
  *   MasterProblemBlock is taken. If not empty, strMPBSolverCfg must be
  *   a filename from which a BlockSolverConfiguration is loaded via a
  *   call to Configuration::deserialize( const std::string ); the
  *   BlockSolverConfiguration is then used to identify which Solver
  *   should be attached to the MasterProblemBlock at the time in which
  *   the BundleSolver is registered to the Block. If
  *   strMPBSolverCfg is empty or deserialize() returns nullptr, the
  *   caller is required to attach a suitable Solver to the
  *   MasterProblemBlock by other means before compute() is invoked. */

 void set_par( idx_type par , std::string && value ) override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// move in the vector-of-int parameters of BundleSolver
 /** Move in the given vector-of-int parameters specific of
  * BundleSolver, together with the parameters of CDASolver that
  * BundleSolver actually "listens to":
  *
  * - vintNoEasy [empty]: the vector vintNoEasy is assumed to contain the
  *                       indices (numbers in 0, ..., total number of
  *   components - 1, ordered in increasing sense and therefore not repeated)
  *   of the components of the problem that must not be treated as "easy"
  *   even if they could. This clearly only applies if intDoEasy != 0,
  *   for otherwise no component is ever treated as "easy". The ordering of
  *   the components is as follows: if the Block only has a C05Function as
  *   Objective and no sub-Block then that it is component 0, otherwise the
  *   component i corresponds to the (the C05Function found in the
  *   FReal)Objective found in the i-th sub-Block of the Block
  *   (get_nested_Block( i )). The components can also be named by class,
  *   with vstrNoEasy [see]. */

 void set_par( idx_type par , std::vector< int > && value ) override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// move in the vector-of-string parameters of BundleSolver
 /** Move in the given vector-of-string parameters specific of
  * BundleSolver, together with the parameters of CDASolver that
  * BundleSolver actually "listens to":
  *
  * - vstrCmpCfg [empty]: the vector vstrCmpCfg is assumed to contain the
  *                       filenames of ComputeConfig to be passed to each
  *   of the components of the Block. The correspondence between vstrCmpCfg
  *   is positional: if vstrCmpCfg[ i ] is not empty then it is taken as a
  *   filename, used to load a ComputeConfig (with
  *   Configuration::deserialize( string ), see the comments to the
  *   method for details of the possible format of the string and of the
  *   supported file types) and used to configure the i-th component. The
  *   ordering of the components is as follows: if the Block only has a
  *   C05Function as Objective and no sub-Block then that it is component 0,
  *   otherwise the component i corresponds to the (the C05Function found
  *   in the FReal)Objective found in the i-th sub-Block of the Block
  *   (get_nested_Block( i )). This parameter overrides any other
  *   Configuration-related parameter, in particular strEasyCfg and
  *   strHardCfg: if a nonempty string is passed, then any other
  *   Configuration is ignored. If, instead, vstrCmpCfg[ i ].empty(), then
  *   the applicable one between strEasyCfg and strHardCfg, if nonempty,
  *   is applied. If everything is empty then the component is not
  *   configured (the existing configuration is not changed). Note that it
  *   is still possible to completely reset a component by passing it an
  *   "empty" ComputeConfig with diff() == true, which is different from
  *   no ComputeConfig at all.
  *
  * - vstr_C05_SPAR_Names [empty]: [vector-of-]string parameters names that
  *                                are set differently to each C05Function
  *   when BundleSolver is register()-ed to the Block. This
  *   parameter works in tandem with vstr_C05_SPAR_Vals [see].
  *
  * - vstr_C05_SPAR_Vals [empty]: baseline values for [vector-of-]string
  *                               parameters that are set differently to
  *   each C05Function when BundleSolver is register()-ed to
  *   the Block. This parameter works in tandem with vstr_C05_SPAR_Names
  *   as follows. They must have the same length. Then, for every
  *   h = 0, 1, ...,
  *   n_components() - 1, the parameter vstr_C05_SPAR_Names[ i ] is set to
  *   value \<prefix\>"_h"\<suffix\>, where \<prefix\> is the first part of
  *   vstr_C05_SPAR_Vals[ i ] up until the rightmost "." (if any) excluded,
  *   while \<suffix\> is the last part of vstr_C05_SPAR_Vals[ i ] from the
  *   rightmost "." included up until the end (empty if there is no ".").
  *   The parameter is set as a vector-of-string one containing one single
  *   value if the first 4 characters of vstr_C05_SPAR_Names[ i ] are
  *   exactly "vstr", and as a single string parameter otherwise. This is
  *   geared towards setting different filenames (e.g., log files,
  *   Configuration files, instance files, ...) to each of the compute() of
  *   each C05Function.
  *
  * - vstr_C05_EI_SPAR_Names [empty]: [vector-of-]string parameters names
  *                                   that are set differently to each
  *   C05Function at every iteration (and call). This parameter works in
  *   tandem with vstr_C05_EI_SPAR_Vals [see].
  *
  * - vstr_C05_EI_SPAR_Vals [empty]: baseline values for [vector-of-]string
  *                                  parameters that are set differently to
  *   each C05Function at every iteration (and call). This parameter works in
  *   tandem with vstr_C05_EI_SPAR_Names as follows. They must have the same
  *   length. Then, for every h = 0, 1, ..., n_components() - 1, at every
  *   iteration k [see get_elapsed_iterations()] of every call z [see
  *   get_elapsed_calls()], the parameter vstr_C05_EI_SPAR_Names[ i ] is set
  *   to value \<prefix\>"_h_z_k"\<suffix\>, where \<prefix\> is the first
  *   part of vstr_C05_EI_SPAR_Vals[ i ] up until the rightmost "." (if any)
  *   excluded, while \<suffix\> is the last part of vstr_C05_EI_SPAR_Vals[ i ]
  *   from the rightmost "." included up until the end (empty if there is no
  *   ".").
  *   The parameter is set as a vector-of-string one containing one single
  *   value if the first 4 characters of vstr_C05_EI_SPAR_Names[ i ] are
  *   exactly "vstr", and as a single string parameter otherwise. This is
  *   geared towards setting different filenames (e.g., log files,
  *   Configuration files, instance files, ...) to each of the compute() of
  *   each C05Function at every iteration (of every call).
  *
  * - vstrNoEasy [empty]: the vector vstrNoEasy is assumed to contain the
  *                       classname() of the components of the problem that
  *   must not be treated as "easy" even if they could, in addition to those
  *   whose index is in vintNoEasy. The class of a component is that of the
  *   Block its C05Function stands for: if the C05Function is also a Block
  *   with nested Block, as a LagBFunction is, whose nested Block is the
  *   inner Block it relaxes, it is the classname() of its first nested
  *   Block; otherwise, if the C05Function is a Block, it is its own
  *   classname(); otherwise it is that of the Block whose Objective the
  *   C05Function is in [see component_Block()], although such a component
  *   is never "easy" anyway. This lets one configuration say which components
  *   are "hard" for instances whose components are numbered differently.
  *   As for vintNoEasy, this clearly only applies if intDoEasy != 0, and
  *   the parameter is read when BundleSolver is register()-ed to the Block
  *   [see set_Block()]. */

 void set_par( idx_type par , std::vector< std::string > && value ) override;

/*--------------------------------------------------------------------------*/
 /// set the ostream for the BundleSolver log

 void set_log( std::ostream *log_stream = nullptr ) override;

/** @} ---------------------------------------------------------------------*/
/*----------------- METHODS FOR ACCESSING THE DATA OF THE Block ------------*/
/*--------------------------------------------------------------------------*/
/** @name Accessing the data of the Block
 *
 * These methods provide convenient shortcuts for directly asking to the
 * BundleSolver some relevant data about the Block it is solving.
 *  @{ */

 /// returns the number of "components", i.e., C05Function in the objective
 /** Returns the total number of "components", i.e., the C05Function whose
  * sum (possibly together with one LinearFunction) makes up the objective of
  * the Block that the BundleSolver is solving. This method should
  * not be called if set_Block() has not been called, or has last been called
  * with nullptr argument. */

 Index n_components( void ) const { return( NrFi ); }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// returns a pointer to the i-th C05Function in the objective
 /** Returns a pointer to the i-th C05Function, i.e., the i-th term of the
  * sum of C05Function that (possibly together with one LinearFunction) makes
  * up the objective of the Block that the BundleSolver is solving. It must ve
  * 0 <= \p i <= n_components(). All returned pointers are not nullptr provided
  * that set_Block() has last been called with not nullptr argument (otherwise
  * this method should not be called). */

 C05Function * component( Index i ) const {
  #ifndef NDEBUG
   if( i >= NrFi )
    throw( std::invalid_argument( "wrong component number" ) );
  #endif
  return( v_c05f[ i ] );
  }

 /*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// returns a pointer to the LinearFunction in the objective
 /** Returns a pointer to the single LinearFunction that is summed with the
  * C05Function in the objective, if any. If the method returns nullptr, there
  * is no such LinearFunction (it is constantly 0, i.e., all its coefficients
  * are 0). This method should not be called if set_Block() has not been
  * called, or has last been called with nullptr argument. */

 LinearFunction * l_component( void ) const { return( f_lf ); }

/*--------------------------------------------------------------------------*/
 /// the 0-th component whatever it is, or nullptr if there is none

 C05Function * zeroth_component( void ) const {
  return( f_lf ? static_cast< C05Function * >( f_lf )
               : static_cast< C05Function * >( f_qf ) );
  }

/** @} ---------------------------------------------------------------------*/
/*---------------------- METHODS FOR EVENTS HANDLING -----------------------*/
/*--------------------------------------------------------------------------*/
/** @name Set event handlers
 *
 *  BundleSolver heeds to all three "basic" types of events:
 *
 * - eBeforeTermination, called just before optimality stop (but not all
 *   other kinds of stop), with return action eForceContinue forcing one
 *   new iteration (master problem solution) to be performed;
 *
 * - eEverykIteration, called every intEverykIt iterations (if intEverykIt
 *   != 0), with possible return actions eStopOK and eStopError;
 *
 * - eEveryTTime, called every dblEveryTTm seconds (if dblEveryTTm != 0),
 *   with possible return actions eStopOK and eStopError;
 *
 * Of course, events have been set with set_event_handler() for them to be
 * called.
 *  @{ */

 EventID max_event_number( void ) const override { return( 3 ); }

/** @} ---------------------------------------------------------------------*/
/*--------------------- METHODS FOR SOLVING THE MODEL ----------------------*/
/*--------------------------------------------------------------------------*/
/** @name Solving the MCF encoded by the current MCFBlock
 *  @{ */

 /// keeps the end of the estimate below the function that is minimized
 /** Keeps, of the estimate [ \p lo , \p up ] of the optimal value for the
  * next compute() [see ThinComputeInterface::set_value_estimate()], only
  * the end below the function that is minimized, \p lo for a convex one and
  * - \p up for a concave one (as the Block has it when the estimate is
  * given), which replaces the one given before, if any; the other end is
  * neither read nor kept. The next compute() takes it as its global lower
  * bound, and forgets it [see set_par( int )]. */

 void set_value_estimate( double lo = - Inf< double >() ,
			  double up = Inf< double >() ) override {
  f_est_next = f_convex ? lo : - up;
  }

/*--------------------------------------------------------------------------*/
 /// (try to) solve the Block
 /** (Try to) solve the Block. A return of kOK by the ordinary stopping test
  * claims that the value \f$ f( \bar{x} ) \f$ at the stability centre is
  * within the accuracy [see max_error()] of the optimal value, and this
  * claim is not a proof: the bounds that get_lb() / get_ub() report are
  * only those that are proven, hence always valid, but possibly further
  * from \f$ f( \bar{x} ) \f$ than the accuracy, e.g., - INF if there is no
  * global lower bound, or the one kept from the previous call by bit 3 of
  * intRstAlg. */

 int compute( bool changedvars = true ) override;

/** @} ---------------------------------------------------------------------*/
/*---------------------- METHODS FOR READING RESULTS -----------------------*/
/*--------------------------------------------------------------------------*/
/** @name Accessing the found solutions (if any) and solution information
 *  @{ */

 /// returns the current number of variables in (all) the C0%Function(s)

 Index get_NumVar( void ) { return( NumVar ); }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// returns the number of calls to compute() (the current one included)

 long get_elapsed_calls( void ) const override { return( SCalls ); }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// returns the number of iterations in the current call to compute()
 /** Returns the number of iterations in the current call to compute(), the
  * last one included. Note that this is the number of master problem
  * solutions, as clearly the number of function evaluations may be rather
  * different. */

 long get_elapsed_iterations( void ) const override { return( ParIter ); }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// returns the number of evaluations of a component in the current compute()
 /** Returns the number of evaluations of the component \p i in the current
  * call to compute(). */

 Index n_f_eval( Index i ) const {
  #ifndef NDEBUG
   if( i >= NrFi )
    throw( std::invalid_argument( "wrong component number" ) );
  #endif
  return( CurrNrEvls[ i ] );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// returns the elapsed CPU time since the start of the last compute()

 double get_elapsed_time( void ) const override {
  auto end = std::chrono::system_clock::now();
  std::chrono::duration< double > elapsed = end - c_start;
  return( elapsed.count() );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// returns the best know global lower bound of the function.
 /** Returns the best know global lower bound of the function. If the
  *  objective function is convex, this is a true LB, otherwise the best
  *  solution found so far is returned. After compute() has returned
  *  kUnbounded or kInfeasible, it is the infinity Solver.h asks for [see
  *  proven_bound()]. The true LB is always a valid one, i.e., the certified
  *  global bound [see global_bound()], even after a kOK by the ordinary
  *  stopping test, which claims the accuracy on the value at the stability
  *  centre only [see compute()]: it may then be further from that value
  *  than the accuracy, e.g., - INF with no global bound, or the one kept
  *  from the previous call by bit 3 of intRstAlg. With integer Variable it
  *  is the bound that the convergence of the integer case proves, the value
  *  at the centre less kIntCutFrac times the accuracy, and never that value
  *  less the accuracy alone, which is not proven. */

 VarValue get_lb( void ) override {
  if( const auto pb = proven_bound() ; ! std::isnan( pb ) )
   return( pb );
  if( f_convex )  // the largest of the algorithmic bound and of the true
   return( global_bound() );  // one, if any [see set_valid_lower_bound()]
  else
   if( ( MaxSol > 1 ) && ( UpFiBest < UpFiLmb.back() ) )
    return( - UpFiBest );
   else
    return( - UpFiLmb.back() );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// returns the best know global upper bound of the function.
 /** Returns the best know global upper bound of the function. If the
  *  objective function is concave, this is a true UB, otherwise the best
  *  solution found so far is returned. After compute() has returned
  *  kUnbounded or kInfeasible, it is the infinity Solver.h asks for [see
  *  proven_bound()]. As for get_lb(), the true UB is always a valid one,
  *  which after a kOK by the ordinary stopping test may be further from the
  *  value at the stability centre than the accuracy. */

 VarValue get_ub( void ) override {
  if( const auto pb = proven_bound() ; ! std::isnan( pb ) )
   return( pb );
  if( f_convex )
   if( ( MaxSol > 1 ) && ( UpFiBest < UpFiLmb.back() ) )
    return( UpFiBest );
   else
    return( UpFiLmb.back() );
  else
   return( - global_bound() );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// the value of the problem that kUnbounded or kInfeasible proves
 /** - INF for a convex function and + INF for a concave one if the last
  * compute() returned kUnbounded, the opposite if it returned kInfeasible,
  * NaN otherwise: both bounds are then that value. */

 VarValue proven_bound( void ) const {
  if( ( Result != kUnbounded ) && ( Result != kInfeasible ) )
   return( NaNshift );
  return( ( ( Result == kUnbounded ) == f_convex ) ? - INFshift
                                                   : INFshift );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// the best global lower bound on the function the solver minimizes
 /** The largest of the algorithmically discovered one and of the true one
  * given by the Block [see set_valid_lower_bound() in Block.h], if any;
  * - INF if there is none. A conditional bound is never one. */

 VarValue global_bound( void ) const {
  const VarValue tlb = TrueLB ? LowerBound.back() : - INFshift;
  return( std::max( f_global_LB , tlb ) );
  }

/*--------------------------------------------------------------------------*/
 /// true if the primal solution can be given (maybe infeas.)
 /** Always outside the event handlers. To an event handler, the solution
  * is that of the current iteration, i.e., the point evaluated last [see
  * get_var_solution()], and it cannot be given if no point has been
  * evaluated yet in this call, or the trial point has been formed and not
  * evaluated (the global pools having decided the step), or if the dual
  * variables or the reduced costs of the easy components are kept [see
  * intDoEasy] and there are none at that point. */

 bool has_var_solution( void ) override {
  if( ! in_event_handler() )
   return( true );
  return( f_eval_at && ( ! ( NrEasy && ( DoEasy & 2 ) &&
                             ( ! easy_now( true ) ) ) ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// the value of the solution
 /** Outside the event handlers, that of Solver::get_var_value(), i.e.,
  * get_ub() for a convex function and get_lb() for a concave one. To an
  * event handler, the value of the point evaluated last, i.e., the upper
  * estimate of the function there that the evaluation has given (its
  * value, if every component is evaluated exactly), with the sign of the
  * Objective; + INF for a convex function (- INF for a concave one) if it
  * is not known [see has_var_solution()]. */

 OFValue get_var_value( void ) override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// true if the dual solution can be given, possibly unfeasible
 /** The dual solution is a combination of the linearizations in the global
  * pools of the components, as the last master problem solved has left it
  * (has_dual_solution() can only be called after compute(), hence the
  * master has been solved at least once). A Modification of a component
  * may remove from its global pool some of them (say, those that are no
  * longer feasible for it) before the next compute() updates the bundle:
  * then the dual solution, which is made with them, cannot be given. Nor
  * can it be when, for a component, no diagonal linearization has a
  * positive multiplier (only vertical ones or the lower bounds are in the
  * base, as also a master problem that failed leaves them): there is no
  * point to combine. To an event handler it refers to the master problem
  * whose solution is the point evaluated last [see get_dual_solution()]:
  * it is false if the easy components have no solution at that point, or
  * a hard component has no combination of that master problem that is
  * still in its global pool [see hard_now()]. */

 bool has_dual_solution( void ) override;

/*--------------------------------------------------------------------------*/

 bool is_var_feasible( void ) override {
  return( ( Result != kInfeasible ) && ( UpFiLmb.back() < INFshift ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 /// true if the dual solution that get_dual_solution() gives is feasible
 /** Besides a finite global lower bound, the residual w of the dual solution
  * [see dual_solution_residual()] has to be zero, by any of the ways in
  * which compute() takes \f$ z^* \f$ as such: its norm is within the
  * tolerance of dblNZEps, the test with dbltStar (if positive) is
  * satisfied, or over the box of the Variable w changes the value of the
  * linearization by no more than the accuracy. In the Lagrangian case w is
  * the violation of the relaxed constraints by the convexified solution.
  *
  * That \f$ z^* \f$ is zero is not enough, as the dual solution leaves out
  * the lower bound rows of the master and is divided by the mass of the
  * others. With a cutoff nearly tight, which is the global lower bound of
  * the master, that mass may well be 1e-9: after kCutOff the bound is then
  * valid, but the dual solution is feasible only by chance. A
  * LagBFunction whose inner Solver is a LagrangianDualSolver using this one
  * then has no linearization to give, rather than one above the function
  * [see LagBFunction::has_linearization()]. See dblRecMPThr for a dual
  * solution with a smaller residual.
  *
  * As has_dual_solution(), it has to be called after compute(), and before
  * the master problem is changed. */

 bool is_dual_feasible( void ) override;

/*--------------------------------------------------------------------------*/
 /// write the "current" solution
 /** Write the  "current" optimal solution in the Block. There are two
  * different pieces of optimal solution:
  *
  * - The optimal values of the ColVariable in the Block;
  *
  * - If some of the C05Function are LagBFunction and are handled as "easy"
  *   components, the primal optimal solution of the dual problem that the
  *   BundleSolver is using is actually the dual optimal
  *   solution of the constraints in the master problem, and the reduced
  *   costs of the variables, that represent that component; this can be
  *   fished out of the master problem and written in the Block inside
  *   the LagBFunction (via the MILPSolver that is attached to it).
  *
  * If \p solc is nullptr, then only the optimal values of the ColVariable in
  * the Block are written. Otherwise, \p solc can be:
  *
  * - a pointer to a
  *   SimpleConfiguration< std::vector< std::pair< int , int > > >, assumed
  *   to contain pairs < i , h > such that:
  *
  *   = i is the index of an "easy" component of which the dual solution has
  *     to be written;
  *
  *   = h is coded bit-wise, with the first bit (+1) representing if the
  *     dual variables need be written, and the second bit (+2) if the
  *     reduced costs need be written;
  *
  *   note that indices i *must* be of "easy" components, otherwise an
  *   exception will be thrown;
  *
  * - a pointer to a SimpleConfiguration< int > containing the number h with
  *   the same meaning in the previous case (coded bit-wise, with the first
  *   bit (+1) representing if the dual variables need be written, and the
  *   second bit (+2) if the reduced costs need be written) which is applied
  *   to *all easy* components.
  *
  * - a pointer to a SimpleConfiguration< std::map< std::string ,
  *   Configuration * > >, the "meta" format of Solver::get_var_solution():
  *   both the dual variables and the reduced costs are written of the easy
  *   components that it chooses [see component_selected()].
  *
  * IMPORTANT NOTE: getting access to dual variables / reduced costs of
  *                 any easy component requires access to that
  *   component's description, which is *deleted if not needed* as
  *   dictated by intDoEasy. Hence, if reduced costs are required then
  *   ( intDoEasy & 2 ) must be true; if dual variables are required then
  *   *both* ( intDoEasy & 2 ) and ( intDoEasy & 4 ) must be true, since
  *   the master pipeline reuses the same code path for reduced costs
  *   and dual variables.
  *
  * To an event handler [see in_event_handler()], the values written in
  * the ColVariable are those of the point evaluated last, the trial point
  * or the stability centre evaluated again, i.e., where the information
  * of the hard components is, and nothing is written if there is none
  * [see has_var_solution()]; after compute() they are those of the
  * stability centre (or of the best point, with intMaxSol > 1).
  *
  * The dual variables and the reduced costs of the easy components are
  * those of the last master problem after compute(), and to an event
  * handler those of the master problem whose solution is the point
  * evaluated last, as the primal solution that get_dual_solution() gives
  * [see easy_now()]: if there is none nothing is written for them, and
  * has_var_solution() is false. */

 void get_var_solution( Configuration *solc = nullptr ) override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 void get_var_solution_easy_pi( Index k );

 void get_var_solution_easy_rc( Index k );

/*--------------------------------------------------------------------------*/
 /// write the "current" dual solution
 /** Write the  "current" dual optimal solution in the Block. This is done
  * in two different ways for "easy" and "not easy" components:
  *
  * - for "not easy" ones, the optimal multipliers of the master problem
  *   for the linearizations of that component, divided by the mass of the
  *   diagonal ones, \f$ \lambda - \gamma_k \f$, so that the diagonal
  *   coefficients are convex and the vertical ones conic on the same scale
  *   [see MasterProblemBlock::get_aggregate_combination()], are used for
  *   forming the "important linearization" of that component and adding
  *   them to the corresponding linearizations pool; this is unless the
  *   optimal aggregate linearization has been inserted in the bundle for
  *   other reasons (making space in a full bundle), in which case the
  *   coefficients of the "important linearization" of that component are
  *   < 1 , index of the optimal aggregate linearization > and those of the
  *   vertical linearizations of the base on the same scale (that is, this
  *   costs nothing); with no diagonal linearization with a positive
  *   multiplier the combination is empty [see has_dual_solution()]. To
  *   an event handler they are the multipliers of the master problem whose
  *   solution is the point evaluated last, saved when it was solved (the
  *   master before the last one at eEverykIteration and
  *   eBeforeTermination), only while a handler of either event is there;
  *   if there are none, or some of their linearizations have since left
  *   the global pool or been replaced there, nothing is written for that
  *   component [see hard_now()];
  *
  * - for "easy" components, the dual solution for the dual problem that
  *   BundleSolver is solving is actually the primal optimal
  *   solution of the master problem for the variables that represent
  *   that component; this is fished out of the master problem and
  *   directly written in the Block inside the LagBFunction, divided by the
  *   mass lambda of the master when the latter sizes that Block by it
  *   [see MasterProblemBlock::use_easy_size_variables()], so that it is
  *   the solution of the Block in its own units whatever lambda is. After
  *   compute() this is the solution of the last master problem. Inside
  *   compute(), i.e., to an event handler, it is that of the master
  *   problem whose solution is the point evaluated last, so that it is at
  *   the same point as the information of the hard components, which for
  *   eEverykIteration and eBeforeTermination is the master problem before
  *   the last one [see easy_now()]; to keep it costs a second Solution
  *   of the easy components (and a third one for their dual variables and
  *   reduced costs, if they are kept [see intDoEasy]), only while a
  *   handler of either event is there. If the point evaluated last is not
  *   that of a master problem (the starting point, a point along a step
  *   scaled by the ratio of the t, or put into the box, or made integer)
  *   nothing is written for the easy components, and has_dual_solution()
  *   is false.
  *   The solution of an easy component is optimal at the point of its
  *   master problem since the master is exact for it, with one exception:
  *   under the level stabilization alone, with the level row inactive
  *   (its multiplier 0), the master problem says nothing on it, and what
  *   is written is the solution that the Solver of the master has found,
  *   feasible for the easy component but not optimal at that point, whose
  *   value there bounds the component on one side only (from above a
  *   concave one, which is a minimum over its solutions, from below a
  *   convex one).
  *
  * If \p solc is nullptr, then the solution for all components is written.
  * Otherwise, \p solc can be a pointer to a SimpleConfiguration<
  * std::vector< int > >, assuming to contain the indices of the components
  * of which the primal solution has to be written, or to a
  * SimpleConfiguration< std::map< std::string , Configuration * > >, the
  * "meta" format of Solver::get_var_solution(), and then the components it
  * chooses are written, each whole [see component_selected()].
  */

 void get_dual_solution( Configuration *solc = nullptr ) override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 void get_dual_solution_easy( Index k );

 void get_dual_solution_hard( Index k );

 /// the tolerance on the masses of the rows of the aggregate
 /** 1e-12 times the mass of all the rows of the master [see
  * MasterProblemBlock::aggregate_mass()]. */

 double aggregate_eps( void ) const;

/*--------------------------------------------------------------------------*/

 bool new_var_solution( void ) override
 {
  if( ( MaxSol > 1 ) && ( UpFiBest < UpRifFi.back() ) ) {
   // dirty trick: pretend that LmbdBst is not better than Lambda by
   // re-defining UpFiBest, so that next time Lambda is given
   // anyway, the value of UpFiBest is no longer used after that the
   // corresponding solution has been given and a new one if "generated"
   UpFiBest = UpRifFi.back();
   return( true );
   }
  else
   return( false );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 bool new_dual_solution( void )  override { return( false ); }

/*--------------------------------------------------------------------------*/
/*
  void set_unbounded_threshold( const VarValue thr ) override { }

  bool has_var_direction( void ) override { return( true ); }

  bool has_dual_direction( void ) override { return( true ); }

  void get_var_direction( Configuration *dirc = nullptr ) override {}

  void get_dual_direction( Configuration *dirc = nullptr ) override {}

  bool new_var_direction( void ) override { return( false ); }

  bool new_dual_direction( void ) override{ return( false ); }
*/

/** @} ---------------------------------------------------------------------*/
/*------------ METHODS FOR READING ALGORITHM PROGRESS DATA -----------------*/
/*--------------------------------------------------------------------------*/
/** @name Accessing data describing how the algorithm is progressing, useful
 *  e.g. inside events to track the algorithm performances or perform
 *  dynamic parameters adjustments
 *  @{ */

 /// returns the current value of the crucial t stabilization parameter

 VarValue get_t( void ) { return( t ); }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// returns the current aggregated linearization error
 /** Returns the value of Sigma, the current aggregated linearization error.
  *  If the C05Function(s) are computed without errors (with a "faithful
  *  oracle", i.e., one that thoes not cheat on the lower bounds) then
  *  Sigma >= 0, and the current aggregated subgradient is a
  *  Sigma-subgradient at the current point. This justifies why the
  *  standard stopping condition of BundleSolver roughly
  *  speaking reads
  *
  *     Sigma is small and the norm of the aggregated subgradient is small
  *
  *  (see get_DSTS() and get_DST()) since the optimality condition would
  *  be "0 is a subgradient at the current point". A crucial issue is how
  *  to define "small" for the two terms, but this is easy at least for
  *  Sigma: in fact, if the aggregated subgradient is small, then
  *
  *    Sigma <= RelAcc * | current value of Fi |
  *
  *  means that the current point is RelAcc-optimal (relative). */

 VarValue get_Sigma( void ) { return( Sigma ); }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// returns the scaled norm of the aggregated subgradient
 /** Returns D_{tStar}*( z* ), where z* is the aggregated subgradient. In
  *  the standard proximal stabilization, this is
  *
  *       ( tStar / 2 ) || z* ||_2^2
  *
  * (see get_DS()). Since z* is a Sigma-subgradient at the current point (see
  * get_Sigma()), justifies why one of the stopping condition of
  * BundleSolver is
  *
  *      Sigma + D_{tStar}*( z* ) <= RelAcc * | current value of Fi |
  *
  * assuming that tStar is a proper upper bound on the maximum possible step
  * that one could ever take in direction -z* in order to have the function
  * decrease (a rater big "if"). */

 VarValue get_DSTS( void ) { return( DSTS ); }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// returns the unscaled norm of the aggregated subgradient
 /** Returns D_{1}*( z* ), where z* is the aggregated subgradient. In
  *  the standard proximal stabilization, this is || z* ||_2^2 / 2. See
  *  get_DSTS() and get_Sigma() for how this number enters in the stopping
  *  conditions of the method. */

 VarValue get_DS( void ) const { return( read_DStart( 1 ) ); }
 /**< D*_{1}(z*) = || z* ||^2 / 2 under standard proximal stabilization;
  *   see the doc on dbltStar. */

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// returns the current estimate of the (un-)optimality of the current point
 /** Returns the current best estimate of how far from optimality the current
  *  point is, i.e.,
  *
  *    EpsU = ( Sigma + D_{tStar}*( z* ) )
  *           / max( | current value of Fi | , 1 )
  *
  *  (see get_Sigma() and get_DSTS()). tStar is a proper upper bound on the
  *  maximum possible step that one could ever take in direction -z* in order
  *  to have the function decrease (a rater big "if"), then
  *
  *    EpsU <= RelAcc
  *
  *  should reliably indicate that the current point is RelAcc-optimal
  *  (relative). */

 VarValue get_EpsU( void ) { return( EpsU ); }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// returns the number of consecutives Serious Steps
 /** Returns the current number of consecutives Serious Steps; this is > 0
  *  only if the last iteration has been a Serious Steps, as the counter is
  *  immediately reset when a Null Step is performed. Note that some
  *  t-strategies cause the master problem to be re-solved without the
  *  C05Function(s) being evaluated, these do not count as iterations. */

 Index get_CSSCntr( void ) { return( CSSCntr ); }

/*--------------------------------------------------------------------------*/
 /// returns the number of consecutives Null Steps
 /** Returns the current number of consecutives Null Steps; this is > 0
  *  only if the last iteration has been a Null Steps, as the counter is
  *  immediately reset when a Serious Step is performed. Note that some
  *  t-strategies cause the master problem to be re-solved without the
  *  C05Function(s) being evaluated, these do not count as iterations. */

 Index get_CNSCntr( void ) { return( CNSCntr ); }

/*--------------------------------------------------------------------------*/
 /// what has happened to the vertical items in the last compute()
 /** The numbers of the two lines of the log on the vertical items [see
  * intLogVerb], counted in the last (or current) call of compute(), which
  * starts them from zero; regenerated is only counted with intLogVerb >= 1
  * and a log, as it needs the coefficients of the items gone, and it is at
  * most removed + freed + deleted + aggregates. */

 struct VerticalStats {
  long generated = 0;    ///< new vertical items
  long regenerated = 0;  ///< of which identical to one gone before
  long rows = 0;         ///< new items, diagonal or vertical
  long removed = 0;      ///< vertical items removed
  long freed = 0;        ///< vertical items freed for a new item
  long deleted = 0;      ///< vertical items deleted by their component
  long aggregated = 0;   ///< vertical items folded into an aggregate
  long aggregates = 0;   ///< vertical aggregates formed
  long full = 0;         ///< times a new item found its bundle full
  long full_cmps = 0;    ///< components whose bundle has been found full
  long ns_run = 0;       ///< the longest run of iterations without a move
  long ns_run_rows = 0;  ///< the new items of its iterations
  long ns_run_vert = 0;  ///< of which vertical
  double max_share = 0;  ///< largest fraction of slots of vertical items
  };

 [[nodiscard]] VerticalStats get_vertical_stats( void ) const {
  return( f_vrt );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// returns the predicted improvement of the model at the tentative point

 VarValue get_vStar( void ) { return( vStar.back() ); }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// returns the norm of the first inserted subgradient in the last iteration

 VarValue get_G1Norm( void ) { return( G1Norm ); }

/** @} ---------------------------------------------------------------------*/
/*-------------- METHODS FOR READING THE DATA OF THE Solver ----------------*/
/*--------------------------------------------------------------------------*/
/*
 virtual bool is_dual_exact( void ) const override { return( true ); }
*/

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 c_Vec_VarValue & get_current_point( void ) const { return( Lambda ); }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 c_Vec_VarValue & get_tentative_point( void ) const { return( Lambda1 ); }

/*--------------------------------------------------------------------------*/
/*------------------- METHODS FOR HANDLING THE PARAMETERS ------------------*/
/*--------------------------------------------------------------------------*/
/** @name Handling the parameters of the BundleSolver
 *
 *  @{ */

 [[nodiscard]] idx_type get_num_int_par( void ) const override {
  return( idx_type( intLastBndSlvPar ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 [[nodiscard]] idx_type get_num_dbl_par( void ) const override {
  return( idx_type( dblLastBndSlvPar ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 [[nodiscard]] idx_type get_num_str_par( void ) const override {
  return( idx_type( strLastBndSlvPar ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 [[nodiscard]] idx_type get_num_vint_par( void ) const override {
  return( idx_type( vintLastBndSlvPar ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 [[nodiscard]] idx_type get_num_vstr_par( void ) const override {
  return( idx_type( vstrLastBndSlvPar ) );
  }

/*--------------------------------------------------------------------------*/

 [[nodiscard]] int get_dflt_int_par( idx_type par ) const override {
  static const std::array< int , 34 > dflt_int_par = {
    10 ,  // intBPar1
   100 ,  // intBPar2
     1 ,  // intBPar3
     1 ,  // intBPar4
     0 ,  // intBPar6
     3 ,  // intBPar7
     0 ,  // intMnSSC
     3 ,  // intMnNSC
    12 ,  // inttSPar1
     2 ,  // intMaxNrEvls
     1 ,  // intDoEasy
     2 ,  // intWZNorm
     0 ,  // intFrcLstSS
     0 ,  // intTrgtMng
     0 ,  // intMPStbl (default value is Proximal)
     0 ,  // intMPPrimal (default value is dual)
    10 ,  // intRstAlg = RstCrr (2) + RstShf (8): algorithmic parameters
          // reset, current point from the values of the Variable, bounds
          // kept through a change known in an interval
     0 ,  // intMPV2Form (default value is displacement form)
     1 ,  // intMPHScaling (default value is the local row scaling)
     5 ,  // intMaxLevelNR
    42 ,  // intCmpAggrSeed
     0 ,  // intCmpAggrRule (default value is random)
     0 ,  // intTDisc (default value is no discovery of t)
     0 ,  // intIntVars (default value is integrality ignored)
     0 ,  // intXtrLife (default value is the age of the other items)
     0 ,  // intXtrOnNS (default value is extra items at every evaluation)
     0 ,  // intMPFixQuad (default value is t in the quadratic term)
     0 ,  // intMPAlphaRef (default value is constants always shifted)
     0 ,  // intBoxLB (default value is the Hölder bound)
     0 ,  // intPoolSep (default value is no separation from the pools)
     0 ,  // intTScale (default value is absolute t parameters)
     0 ,  // intIncrOrder (default value is round-robin)
     0 ,  // intVrtMng (default value is vertical items as diagonal ones)
     0    // intMPSupports (default value is rows on all the Variable)
     };

  if( ( par >= intLastParCDAS ) && ( par < intLastBndSlvPar ) )
   return( dflt_int_par[ par - intLastParCDAS ] );

  return( CDASolver::get_dflt_int_par( par ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 [[nodiscard]] double get_dflt_dbl_par( idx_type par ) const override {
  static const std::array< double , 33 > dflt_dbl_par = {
   0 ,      // dblNZEps
   1e+2 ,   // dbltStar
   0 ,      // dblMinNrEvls
   30 ,     // dblBPar5
   0.01 ,   // dblm1
   0.99 ,   // dblm2
   0.99 ,   // dblm3
   10 ,     // dblmxIncr
   1.5 ,    // dblmnIncr
   0.1 ,    // dblmxDecr
   0.66 ,   // dblmnDecr
   1e+6 ,   // dbltMaior
   1e-6,    // dbltMinor
   1 ,      // dbltInit
   1e-3 ,   // dbltSPar2
   0 ,      // dbltSPar3
   0.5 ,    // dblLStabM
   0.1 ,    // dblLStabDlt
   2.0 ,    // dblLStabIncr
   1e-2 ,   // dblLStabSmall
   0 ,      // dblCmpAggr
   0 ,      // dblIncrCost
   0.1 ,    // dblIntRad
   0.3 ,    // dbltSPar4
   0 ,      // dbltEmpty (default value is dbltMinor)
   0 ,      // dblIntFeasTol
   0 ,      // dblMPXRefTol
   0.5 ,    // dblPoolSepTol
   1 ,      // dblRecMPThr (default value is never)
   0 ,      // dblIncrPred
   1 ,      // dbltSPar5
   Inf< double >() ,  // dblCutOffGap
   0.5      // dblMPAcc
   };

  if( ( par >= dblLastParCDAS ) && ( par < dblLastBndSlvPar ) )
   return( dflt_dbl_par[ par - dblLastParCDAS ] );

  return( CDASolver::get_dflt_dbl_par( par ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 const std::string & get_dflt_str_par( idx_type par ) const override {
  static std::string __empty;
  if( ( par == strEasyCfg ) || ( par == strHardCfg ) ||
      ( par == strMPBSolverCfg ) )
   return( __empty );

  return( CDASolver::get_dflt_str_par( par ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/* !! not necessary so far: CDASolver and Solver do not have vector-of-int
 *    parameters and the default is empty anyway

 const std::vector< int > & get_dflt_vint_par( idx_type par ) const override {
  static std::vector< int > __empty;
  if( par == vintNoEasy )
   return( __empty );

  return( CDASolver::get_dflt_vint_par( par ) );
  }
!!*/

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/* !! not necessary so far: CDASolver and Solver do not have vector-of-string
 *    parameters and the default is empty anyway

 const std::vector< std::string > & get_dflt_vstr_par( idx_type par )
  const override {
  static std::vector< std::string > __empty;
  if( par == vstrCmpCfg )
   return( __empty );

  return( CDASolver::get_dflt_vstr_par( par ) );
  }
!!*/

/*--------------------------------------------------------------------------*/

 [[nodiscard]] int get_int_par( idx_type par ) const override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 [[nodiscard]] double get_dbl_par( idx_type par ) const override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 [[nodiscard]] const std::string & get_str_par( idx_type par )
  const override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 [[nodiscard]] const std::vector< int > & get_vint_par( idx_type par )
  const override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 [[nodiscard]] const std::vector< std::string > & get_vstr_par(
                                               idx_type par ) const override;

/*--------------------------------------------------------------------------*/

 [[nodiscard]] idx_type int_par_str2idx( const std::string & name )
  const override {
  static const std::map< std::string , idx_type > int_pars_map = {
   { "intBPar1" , BundleSolver::intBPar1  } ,
   { "intBPar2" , BundleSolver::intBPar2  } ,
   { "intBPar3" , BundleSolver::intBPar3 } ,
   { "intBPar4" , BundleSolver::intBPar4 } ,
   { "intBPar6" , BundleSolver::intBPar6 } ,
   { "intBPar7" , BundleSolver::intBPar7 } ,
   { "intMnSSC" , BundleSolver::intMnSSC } ,
   { "intMnNSC" , BundleSolver::intMnNSC } ,
   { "inttSPar1" , BundleSolver::inttSPar1 } ,
   { "intMaxNrEvls" , BundleSolver::intMaxNrEvls } ,
   { "intDoEasy" , BundleSolver::intDoEasy } ,
   { "intWZNorm" , BundleSolver::intWZNorm } ,
   { "intFrcLstSS" , BundleSolver::intFrcLstSS } ,
   { "intTrgtMng" , BundleSolver::intTrgtMng } ,
   { "intMPStbl" , BundleSolver::intMPStbl } ,
   { "intMPPrimal" , BundleSolver::intMPPrimal } ,
   { "intRstAlg" , BundleSolver::intRstAlg } ,
   { "intMPV2Form" , BundleSolver::intMPV2Form } ,
   { "intMPHScaling" , BundleSolver::intMPHScaling } ,
   { "intMaxLevelNR" , BundleSolver::intMaxLevelNR } ,
   { "intCmpAggrSeed" , BundleSolver::intCmpAggrSeed } ,
   { "intCmpAggrRule" , BundleSolver::intCmpAggrRule } ,
   { "intTDisc" , BundleSolver::intTDisc } ,
   { "intIntVars" , BundleSolver::intIntVars } ,
   { "intXtrLife" , BundleSolver::intXtrLife } ,
   { "intXtrOnNS" , BundleSolver::intXtrOnNS } ,
   { "intMPFixQuad" , BundleSolver::intMPFixQuad } ,
   { "intMPAlphaRef" , BundleSolver::intMPAlphaRef } ,
   { "intBoxLB" , BundleSolver::intBoxLB } ,
   { "intPoolSep" , BundleSolver::intPoolSep } ,
   { "intTScale" , BundleSolver::intTScale } ,
   { "intIncrOrder" , BundleSolver::intIncrOrder } ,
   { "intVrtMng" , BundleSolver::intVrtMng } ,
   { "intMPSupports" , BundleSolver::intMPSupports }
   };

  const auto it = int_pars_map.find( name );
  if( it != int_pars_map.end() )
   return( it->second );
  else
   return( CDASolver::int_par_str2idx( name ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 [[nodiscard]] idx_type dbl_par_str2idx( const std::string & name )
  const override {
  static const std::map< std::string , idx_type > dbl_pars_map = {
   { "dblNZEps" , BundleSolver::dblNZEps } ,
   { "dbltStar" , BundleSolver::dbltStar } ,
   { "dblMinNrEvls" , BundleSolver::dblMinNrEvls } ,
   { "dblBPar5" , BundleSolver::dblBPar5 } ,
   { "dblm1" , BundleSolver::dblm1 } ,
   { "dblm2" , BundleSolver::dblm2 } ,
   { "dblm3" , BundleSolver::dblm3 } ,
   { "dblmxIncr" , BundleSolver::dblmxIncr } ,
   { "dblmnIncr" , BundleSolver::dblmnIncr } ,
   { "dblmxDecr" , BundleSolver::dblmxDecr } ,
   { "dblmnDecr" , BundleSolver::dblmnDecr } ,
   { "dbltMaior" , BundleSolver::dbltMaior } ,
   { "dbltMinor" , BundleSolver::dbltMinor } ,
   { "dbltInit" , BundleSolver::dbltInit } ,
   { "dbltSPar2" , BundleSolver::dbltSPar2 } ,
   { "dbltSPar3" , BundleSolver::dbltSPar3 } ,
   { "dblLStabM" , BundleSolver::dblLStabM } ,
   { "dblLStabDlt" , BundleSolver::dblLStabDlt } ,
   { "dblLStabIncr" , BundleSolver::dblLStabIncr } ,
   { "dblLStabSmall" , BundleSolver::dblLStabSmall } ,
   { "dblCmpAggr" , BundleSolver::dblCmpAggr } ,
   { "dblIncrCost" , BundleSolver::dblIncrCost } ,
   { "dblIntRad" , BundleSolver::dblIntRad } ,
   { "dbltSPar4" , BundleSolver::dbltSPar4 } ,
   { "dbltEmpty" , BundleSolver::dbltEmpty } ,
   { "dblIntFeasTol" , BundleSolver::dblIntFeasTol } ,
   { "dblMPXRefTol" , BundleSolver::dblMPXRefTol } ,
   { "dblPoolSepTol" , BundleSolver::dblPoolSepTol } ,
   { "dblRecMPThr" , BundleSolver::dblRecMPThr } ,
   { "dblIncrPred" , BundleSolver::dblIncrPred } ,
   { "dbltSPar5" , BundleSolver::dbltSPar5 } ,
   { "dblCutOffGap" , BundleSolver::dblCutOffGap } ,
   { "dblMPAcc" , BundleSolver::dblMPAcc }
   };

  const auto it = dbl_pars_map.find( name );
  if( it != dbl_pars_map.end() )
   return( it->second );

  return( CDASolver::dbl_par_str2idx( name ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 [[nodiscard]] idx_type str_par_str2idx( const std::string & name )
  const override {
  if( name == "strEasyCfg" )
   return( strEasyCfg );
  if( name == "strHardCfg" )
   return( strHardCfg );
  if( name == "strMPBSolverCfg" )
   return( strMPBSolverCfg );

  return( CDASolver::str_par_str2idx( name ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 [[nodiscard]] idx_type vint_par_str2idx( const std::string & name )
  const override {
  if( name == "vintNoEasy" )
   return( vintNoEasy );

  return( CDASolver::vint_par_str2idx( name ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 [[nodiscard]] idx_type vstr_par_str2idx( const std::string & name )
  const override {
  static const std::map< std::string , idx_type > vstr_pars_map = {
   { "vstrCmpCfg" , BundleSolver::vstrCmpCfg } ,
   { "vstr_C05_SPAR_Names" , BundleSolver::vstr_C05_SPAR_Names } ,
   { "vstr_C05_SPAR_Vals" , BundleSolver::vstr_C05_SPAR_Vals } ,
   { "vstr_C05_EI_SPAR_Names" ,
                 BundleSolver::vstr_C05_EI_SPAR_Names } ,
   { "vstr_C05_EI_SPAR_Vals" , BundleSolver::vstr_C05_EI_SPAR_Vals } ,
   { "vstrNoEasy" , BundleSolver::vstrNoEasy }
   };

  const auto it = vstr_pars_map.find( name );
  if( it != vstr_pars_map.end() )
   return( it->second );

  return( CDASolver::vstr_par_str2idx( name ) );
  }

/*--------------------------------------------------------------------------*/

 [[nodiscard]] const std::string & int_par_idx2str( idx_type idx )
  const override {
  static const std::array< std::string , 34 > int_pars_str = {
   "intBPar1" , "intBPar2" , "intBPar3" , "intBPar4" , "intBPar6" ,
   "intBPar7" , "intMnSSC" , "intMnNSC" , "inttSPar1" , "intMaxNrEvls" ,
   "intDoEasy" , "intWZNorm" , "intFrcLstSS" , "intTrgtMng" ,
   "intMPStbl" , "intMPPrimal" , "intRstAlg" , "intMPV2Form" ,
   "intMPHScaling" , "intMaxLevelNR" , "intCmpAggrSeed" , "intCmpAggrRule" ,
   "intTDisc" , "intIntVars" , "intXtrLife" , "intXtrOnNS" ,
   "intMPFixQuad" , "intMPAlphaRef" , "intBoxLB" , "intPoolSep" ,
   "intTScale" , "intIncrOrder" , "intVrtMng" , "intMPSupports" };

  if( ( idx >= intLastParCDAS ) && ( idx < intLastBndSlvPar ) )
   return( int_pars_str[ idx - intBPar1 ] );

  return( CDASolver::int_par_idx2str( idx ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 [[nodiscard]] const std::string & dbl_par_idx2str( idx_type idx )
  const override {
  static const std::array< std::string , 33 > dbl_pars_str = {
   "dblNZEps" , "dbltStar" , "dblMinNrEvls" , "dblBPar5" , "dblm1" ,
   "dblm2" , "dblm3" , "dblmxIncr" , "dblmnIncr" , "dblmxDecr" ,
   "dblmnDecr" , "dbltMaior" , "dbltMinor" , "dbltInit" , "dbltSPar2" ,
   "dbltSPar3" , "dblLStabM" , "dblLStabDlt" , "dblLStabIncr" ,
   "dblLStabSmall" , "dblCmpAggr" , "dblIncrCost" , "dblIntRad" ,
   "dbltSPar4" , "dbltEmpty" , "dblIntFeasTol" , "dblMPXRefTol" ,
   "dblPoolSepTol" , "dblRecMPThr" , "dblIncrPred" , "dbltSPar5" ,
   "dblCutOffGap" , "dblMPAcc" };

 if( ( idx >= dblLastParCDAS ) && ( idx < dblLastBndSlvPar ) )
   return( dbl_pars_str[ idx - dblLastParCDAS ] );

  return( CDASolver::dbl_par_idx2str( idx ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 [[nodiscard]] const std::string & str_par_idx2str( idx_type idx )
  const override {
  static const std::array< std::string , 3 > str_pars_str = {
   "strEasyCfg" , "strHardCfg" , "strMPBSolverCfg" };

  if( ( idx >= strLastParCDAS ) && ( idx < strLastBndSlvPar ) )
   return( str_pars_str[ idx - strLastParCDAS ] );

  return( CDASolver::str_par_idx2str( idx ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 [[nodiscard]] const std::string & vint_par_idx2str( idx_type idx )
  const override {
  static const std::string __psname = "vintNoEasy";
  if( idx == vintNoEasy )
   return( __psname );

  return( CDASolver::vint_par_idx2str( idx ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 [[nodiscard]] const std::string & vstr_par_idx2str( idx_type idx )
  const override {
  static const std::array< std::string , 6 > vstr_pars_str = { "vstrCmpCfg" ,
   "vstr_C05_SPAR_Names" , "vstr_C05_SPAR_Vals" , "vstr_C05_EI_SPAR_Names" ,
   "vstr_C05_EI_SPAR_Vals" , "vstrNoEasy" };

  if( ( idx >= vstrLastParCDAS ) && ( idx < vstrLastBndSlvPar ) )
   return( vstr_pars_str[ idx - vstrCmpCfg ] );

  return( CDASolver::vstr_par_idx2str( idx ) );
  }

/** @} ---------------------------------------------------------------------*/
/*------ METHODS FOR HANDLING THE State OF THE BundleSolver ----------------*/
/*--------------------------------------------------------------------------*/
/** @name Handling the State of the BundleSolver
 *  @{ */

 State * get_State( void ) const override;

/*--------------------------------------------------------------------------*/
 /// sets the current "internal state" of the BundleSolver
 /** This method reads \p state, which must be a BundleSolverState
  * (otherwise exception is thrown) and uses it to set the "internal state" of
  * the BundleSolver. \p state is not changed (could not, it's const)
  * so that it can be re-used later.
  *
  *     IMPORTANT NOTE: IT IS NOT ALLOWED TO CALL THIS METHOD WHILE compute()
  *                     IS RUNNING, SAY FROM WITHIN AN EVENT. */

 void put_State( const State & state ) override;

/*--------------------------------------------------------------------------*/
 /// sets the current "internal state" of the BundleSolver
 /** This method reads \p state, which must be a BundleSolverState
  * (otherwise exception is thrown) and uses it to set the "internal state" of
  * the BundleSolver. \p state is "moved inside" the
  * BundleSolver, hence at the end of the call is in a consistent
  * state but "empty", and therefore it will probably be immediately destroyed
  * as it has little remaining use.
  *
  *     IMPORTANT NOTE: IT IS NOT ALLOWED TO CALL THIS METHOD WHILE compute()
  *                     IS RUNNING, SAY FROM WITHIN AN EVENT. */

 void put_State( State && state ) override;

/*--------------------------------------------------------------------------*/

 void serialize_State( netCDF::NcGroup & group ,
                       const std::string & sub_group_name = "" )
  const override;

/** @} ---------------------------------------------------------------------*/
/*-------------------------------- FRIENDS ---------------------------------*/
/*--------------------------------------------------------------------------*/

 // make BundleSolverState friend
 friend class BundleSolverState;

/*--------------------------------------------------------------------------*/
/*--------------------- PROTECTED PART OF THE CLASS ------------------------*/
/*--------------------------------------------------------------------------*/

 protected:

/*--------------------------------------------------------------------------*/
/*--------------------------- PROTECTED TYPES ------------------------------*/
/*--------------------------------------------------------------------------*/

 using SIndex = int;                        ///< type for "signed" indices

 using Vec_SIndex = std::vector< SIndex >;  ///< a std::vector of SIndex

 using Vec_Bool = std::vector< bool >;      ///< a std::vector of bool



/*--------------------------------------------------------------------------*/
/*-------------------------- PROTECTED METHODS -----------------------------*/
/*--------------------------------------------------------------------------*/

 void guts_of_put_State( const BundleSolverState & state );

/*--------------------------------------------------------------------------*/
 /// read the linearization error of the item with global name \p name
 /** Routes to MasterPB->get_alpha mapped through ItemVcblr; returns 0
  * when MasterPB is not yet available. */

 VarValue read_alpha_global( Index name ) const;

/*--------------------------------------------------------------------------*/
 /// read the optimal multiplier theta of the item with global name \p name
 /** Routes to MasterPB->get_theta mapped through ItemVcblr; returns 0
  * when MasterPB is not yet available. */

 VarValue read_theta_global( Index name ) const;

/*--------------------------------------------------------------------------*/
 /// remove the cut with global name \p name from the master
 /** Routes the call to
  * MasterPB->remove_cut( ItemVcblr[ name ].first ,
  *                      ItemVcblr[ name ].second ). */

 void remove_cut_global( Index name );

/*--------------------------------------------------------------------------*/
 /// remove from the master the cuts collected while f_defer_cuts
 /** While f_defer_cuts is true, remove_cut_global() and Delete() only
  * collect the names of the cuts to be removed in v_deferred_cuts, one list
  * per component; this removes them, with one
  * MasterProblemBlock::remove_cuts() per component, synchronizes the
  * fictitious lower bounds [see sync_fictitious_LB()], which Delete() does
  * not do meanwhile, and sets f_defer_cuts to false. */

 void remove_deferred_cuts( void );

/*--------------------------------------------------------------------------*/
 /// returns the upper bound of valid global names in the bundle
 /** Used as the loop upper bound (i.e.
  * `for( i = 0 ; i < get_max_name() ; ++i ) ...`); returns the highest
  * occupied global slot index plus one, always <= ItemVcblr.size() ==
  * vBPar2.back(). The loop body still has to filter the empty entries out
  * with is_bundle_item(). */

 Index get_max_name( void ) const {
  return( f_max_name );
  }

/*--------------------------------------------------------------------------*/
 /// true if an item of the bundle occupies the global name \p name
 /** An entry of ItemVcblr that no item occupies is { InINF , InINF }, so the
  * component has to be looked at before it is used to index vBPar2: reading
  * vBPar2[ InINF ] is out of bounds, and it answers whatever happens to be
  * at that address. */

 bool is_bundle_item( Index name ) const {
  const auto & loc = ItemVcblr[ name ];
  return( ( loc.first < vBPar2.size() ) &&
	  ( loc.second < vBPar2[ loc.first ] ) );
  }

/*--------------------------------------------------------------------------*/
 /// component index of the item with global name \p name
 /** Returns the 1-based component index of the item with global name
  * \p name: 1 .. NrFi for a regular component, NrFi + 1 if the item
  * belongs to the linear "0-th component", Inf< Index >() otherwise.
  * The information is read straight from ItemVcblr[ name ].first + 1. */

 Index wcomponent_global( Index name ) const {
  if( name < ItemVcblr.size() &&
      ItemVcblr[ name ].second < Inf< Index >() )
   return( ItemVcblr[ name ].first + 1 );
  return( Inf< Index >() );
  }

/*--------------------------------------------------------------------------*/
 /// is the item with global name \p name a "true" subgradient?
 /** Returns true iff the item is a diagonal linearization (subgradient),
  * false if it is vertical (feasibility cut) or empty. Routes through
  * MasterPB->is_subgradient( k , slot ) via ItemVcblr. */

 bool is_subgradient_global( Index name ) const {
  if( MasterPB && name < ItemVcblr.size() ) {
   // the master indexes a row by the hard component and by the global
   // bundle name it was add_cut()-ed with [see read_alpha_global()]
   const auto & loc = ItemVcblr[ name ];
   if( loc.second < Inf< Index >() )
    return( MasterPB->is_subgradient( hard_k( loc.first ) , int( name ) ) );
   }
  return( false );
  }

/*--------------------------------------------------------------------------*/
 /// returns D*_{factor}( z* ), the conjugate of the stabilizing term at z*
 /** Returns MasterPB::get_conjugate_stabilization( factor ), i.e.,
  * ( factor / 2 ) * || z* ||_2^2, or factor * || z* ||_1 with the trust
  * region, z* the normalized aggregate in both forms: Delta* is Sigma*
  * plus the value at the step scale t~ of the master, t under the trust
  * region [see MasterProblemBlock::get_step_scale()]. Returns 0 if MasterPB
  * is not yet available. */

 VarValue read_DStart( double factor ) const {
  if( MasterPB )
   return( MasterPB->get_conjugate_stabilization( factor ) );
  return( 0 );
  }

/*--------------------------------------------------------------------------*/
 /// total number of vertical (feasibility) cuts in the master problem
 /** Routes to MasterPB::get_vertical_count(), which scans every
  * HardCmps[ k ] and tallies the is_row_vertical hits. */

 Index get_bc_size( void ) const {
  if( MasterPB )
   return( Index( MasterPB->get_vertical_count() ) );
  return( 0 );
  }

/*--------------------------------------------------------------------------*/
 /// whether an empty master problem may be the domain rather than an error
 /** The master problem is empty for real only if something in it cuts the
  * space: the vertical linearizations, or the Constraint of the Block [see
  * v_lc_A and f_host]; otherwise an empty master is a numerical error. */

 bool may_be_empty( void ) const {
  return( get_bc_size() || ( ! v_lc_A.empty() ) || f_host );
  }

/*--------------------------------------------------------------------------*/
 /// returns g_name . d for the cut with global name \p name
 /** Routes through MasterPB->get_Gid( k , slot ) via ItemVcblr. */

 VarValue read_Gid_global( Index name ) const {
  if( MasterPB && name < ItemVcblr.size() ) {
   const auto & loc = ItemVcblr[ name ];
   if( loc.second < Inf< Index >() )
    return( MasterPB->get_Gid( int( loc.first ) , int( loc.second ) ) );
   }
  return( 0 );
  }

/*--------------------------------------------------------------------------*/
 /// returns the aggregated z* . d
 /** Routes through MasterPB->get_Gid_aggregate(). */

 VarValue read_Gid_aggregate( void ) const {
  if( MasterPB )
   return( MasterPB->get_Gid_aggregate() );
  return( 0 );
  }

/*--------------------------------------------------------------------------*/
 /* FormD() just calls SolveMP() once and calculates the direction d:
    however, it also implements some strategies to survive to "fatal"
    failures in the subproblem solver, typically eliminating some of the
    items in the bundle.

    Leave Result at kStillRunning when a tentative direction is found.
    If an empty level certifies optimality from the centre-to-bound gap,
    set Result to kOK and return without a fresh master solution; compute()
    must then run its termination events without using master quantities.
    Otherwise report an unrecoverable master failure through Result so
    compute() can stop or handle it. An empty or unbounded master is
    reported as kInfeasible / kUnbounded only when it is an answer [see
    easy_says_it()]; with an empty bundle and t at dbltEmpty the master is
    solved again with the previous t (Prevt) before a verdict of the easy
    components is trusted, and the same is done before an unrecoverable
    failure of the master Solver is declared. */

 void FormD( void );

/*--------------------------------------------------------------------------*/
 /// the Master Problem step of compute() when some Variable are integer
 /** When intIntVars == 1 and some Variable are integer, what is minimized
  * is
  * \f[
  *   F( x ) = f_0( x ) + \sum_k f_k( x ) \; , \qquad x \in X = [ L , U ]
  *   \, , \; x_j \in \mathbb{Z} \; \forall j \in J \; ,
  * \f]
  * J being the set of integer Variable. It is the stabilized cutting-plane
  * method of van Ackooij, Frangioni and de Oliveira (Comput. Optim. Appl.
  * 65, 2016), run by the main loop of compute() itself, the parts that
  * differ from the continuous method being integer_direction(),
  * integer_trial_point() and integer_step(), with the proximal
  * stabilization in place of the trust region of the paper, to which it is
  * closely related, or with the trust region in its place (intMPStbl ==
  * 4), as in the paper but with the infinity norm, since the 1-norm of the
  * paper is the linear local branching constraint only with binary
  * Variable: each Variable j that is not binary stays within its radius
  * \f$ r_j \f$ around the centre, the current fraction of the width of
  * its box (at least 1 if it is integer) or t if the box is not finite,
  * and the binary ones under the local branching constraint [see
  * dblIntRad].
  * When all the Variable are binary and the centre is optimal in the region
  * of the trust region, that region is also excluded from then on by the
  * reverse local branching constraint, as the paper optionally does [see
  * MasterProblemBlock::add_reverse_local_branching()]: a stabilized master
  * that these constraints make empty has its region explored already, and
  * is taken as a local optimum, while a cutting-plane master that they make
  * empty proves the centre optimal. With
  * \f$ \check{F} \f$ the cutting-plane model and \f$ \bar{x} \f$ the
  * stability centre, which is the best point found so far [see
  * integer_start()], each iteration
  *
  * - solves the stabilized master, the proximal one
  *   \f$ x^p \in \arg\min \{ \check{F}( x ) + \frac{1}{2t} \| x - \bar{x}
  *   \|^2 : x \in X \, , \, x_J \in \mathbb{Z} \} \f$, a mixed-integer
  *   quadratic program, or the trust-region one
  *   \f$ x^p \in \arg\min \{ \check{F}( x ) : x \in X \, , \,
  *   | x_j - \bar{x}_j | \leq r_j \; \forall j \notin B \, , \,
  *   x_J \in \mathbb{Z} \} \f$ with the local branching constraint on
  *   the set B of the binary Variable, a mixed-integer linear one, whose
  *   predicted decrease is \f$ v^* = \check{F}( x^p ) - F( \bar{x} ) \f$. On a
  *   binary Variable \f$ x_j^2 = x_j \f$, and with only binary Variable the
  *   proximal master is a mixed-integer linear program as well [see
  *   MasterProblemBlock::set_integer()]. The stabilized master need not be
  *   solved to optimality: its Solver is asked to stop at the first point
  *   whose value is below the one of \f$ \bar{x} \f$ by more than
  *   \f$ \varepsilon \f$, which then has \f$ v^* < - \varepsilon \f$
  *   and is the trial point [see integer_master()], so that it is solved to
  *   optimality only when the centre is optimal in its region;
  *
  * - if \f$ v^* \geq - \varepsilon \f$, i.e., the stabilized master sees
  *   nothing better than \f$ \bar{x} \f$ in its neighbourhood, relaxes the
  *   stabilization by degrees, as in the stabilized Benders' method of
  *   Baena, Castro and Frangioni (Manag. Sci. 66, 2020): t is multiplied by
  *   dblmxIncr and the stabilized master is solved again, until t reaches
  *   dbltMaior, from which on the proximal term cuts nothing; with the trust
  *   region the region grows instead by the fraction dblIntRad of the
  *   whole one, the binary Variable having the local branching in its
  *   place, so that after ceil( 1 / dblIntRad ) - 1 enlargements it is the
  *   whole one. Then it removes the stabilization altogether, and solves
  *   the cutting-plane master
  *   \f$ x^c \in \arg\min \{ \check{F}( x ) : x \in X \, , \,
  *   x_J \in \mathbb{Z} \} \f$, i.e., the same with \f$ t = \infty \f$,
  *   whose value, less the gap of its Solver, is a lower bound \f$ \ell \f$
  *   on the minimum of F, since outside the convex case local and global
  *   optimality are not the same thing. If \f$ F( \bar{x} ) - \ell \leq
  *   \varepsilon \f$ the method stops, \f$ \bar{x} \f$ being
  *   \f$ \varepsilon \f$-optimal; otherwise \f$ x^c \f$ is the next trial
  *   point;
  *
  * - otherwise \f$ x^p \f$ is the next trial point;
  *
  * - evaluates the hard components at the trial point, adding the
  *   linearizations to the bundle, until the linearization of one of them
  *   is above the value \f$ v_k \f$ the master gives it there, which cuts
  *   the point of the master away and makes the step a null one whatever
  *   the components not evaluated yet [see integer_trial_point()];
  *   dblMinNrEvls and dblIncrCost tell whether to evaluate more of them
  *   all the same, as in the continuous method, and with dblMinNrEvls ==
  *   -1 all of them are evaluated. If every component is evaluated, it
  *   moves \f$ \bar{x} \f$ there if F is lower than at \f$ \bar{x} \f$,
  *   i.e., with the \f$ \beta = 0 \f$ of the experiments of the paper;
  *   after a cutting-plane trial point that is not lower the method keeps
  *   solving the cutting-plane master, the stabilization being restored
  *   only after the centre has moved, as the radius of the trust region of
  *   the paper is only reduced then [see integer_step()].
  *
  * The tolerance \f$ \varepsilon \f$ is max_error(), as for the continuous
  * method. With only integer Variable and a bounded X the method terminates
  * finitely: a null step on part of the components makes the model exact
  * at the trial point for one more of them, a proximal trial point with
  * \f$ v^* < - \varepsilon \f$ cannot be one where every component has
  * been evaluated already, since there the model is exact and the centre
  * is the best point, and a cutting-plane trial point cannot be either
  * while \f$ F( \bar{x} ) - \ell > \varepsilon \f$ (Theorem 1 of the
  * paper), and the integer points of X are finitely many. The bundle is
  * never cleaned, which the paper allows only finitely often anyway. If the
  * cutting-plane master is unbounded, as it may be when X is not, t is
  * increased tenfold and the method goes on with the stabilized master,
  * which is then never removed. t is never decreased, as in the paper the
  * radius is not reset after the centre has moved, and the parts of the
  * main loop that need the multipliers of a continuous master (the noise
  * reduction, the rules for t, the cleaning of the bundle) are skipped.
  *
  * This method solves the master(s) of an iteration; it returns
  * eIntGoOn if the trial point is the one of the last master,
  * eIntOptimal if the centre has been certified optimal, eIntRetry if t
  * has been increased and the master has to be solved again, and
  * eIntStop if the method has to stop, with Result telling why. */

 int integer_direction( void );

/*--------------------------------------------------------------------------*/
 /// the Master Problem step of compute() with integer Variable and level
 /** With the level stabilization [see intMPStbl] and integer Variable the
  * method is the level one of van Ackooij, Frangioni and de Oliveira
  * (Comput. Optim. Appl. 65, 2016, Algorithm 4): integer_direction() solves
  * the cutting-plane master until there is a stability centre and a lower
  * bound, then this method solves the level master
  * \f[
  *   \min \{ \frac{1}{2} \| x - \bar{x} \|^2 : \check{F}( x ) \leq
  *   F^{lev} \, , \, x \in X \, , \, x_J \in \mathbb{Z} \} \; ,
  * \f]
  * whose point is the next trial point. The level is
  * \f$ F^{lev} = F( \bar{x} ) - \max \{ \varepsilon ,
  * ( 1 - m_l ) \Delta \} \f$, with \f$ \Delta \f$ the gap between
  * \f$ F( \bar{x} ) \f$ and the lower bound and \f$ m_l \f$ = dblLStabM,
  * i.e., at the fraction \f$ m_l \f$ of the gap above the lower bound as
  * in the continuous level method; it is (19) of the paper with its
  * \f$ \alpha \f$ set to \f$ 1 - m_l \f$, and it is moved only when the
  * upper bound decreases by at least \f$ \varepsilon \f$, when it is no
  * longer above the level (a trial point at the level is a decrease of
  * \f$ \varepsilon \f$ exactly) or when the last level set was empty; an
  * empty level set makes
  * \f$ F^{lev} \f$ the new lower bound, and the method stops when the gap
  * is at most \f$ \varepsilon \f$ = max_error(), which has to be positive
  * since a level can never prove that it is the optimal value. Since each
  * empty level set only shrinks the gap by the factor \f$ 1 - m_l \f$, and
  * there may be many points within a level set before it is empty, with a
  * small \f$ \varepsilon \f$ the gap would close only after many
  * iterations: as in the hybrid variant of the paper, each time a level set
  * is empty the cutting-plane master is solved as well, whose bound is
  * exact. Every lower bound that the method gives is valid; the paper
  * analyses the case where all the Variable are integer and X is bounded,
  * but finiteness is not claimed here for this variant, whose levels and
  * cutoffs differ from those of the paper; with continuous Variable as
  * well the cutting-plane model need not become exact in finitely many
  * steps, and the method may reach intMaxIter with the right value and the
  * gap still open, which the trust region does not.
  * Returns as integer_direction(). */

 int integer_level_direction( void );

/*--------------------------------------------------------------------------*/
 /// what the main loop of compute() does after a step of it

 enum loop_action { eLoopGoOn = 0 , eLoopNext , eLoopStop };

/*--------------------------------------------------------------------------*/
 /// the trial point of the main loop of compute() without integer Variable
 /** The part of the main loop of compute() that, without integer Variable,
  * goes from the direction to the evaluation of the trial point: the
  * "ex-ante" noise reduction, the hard long-term t-strategy, the trial
  * point Lambda1, the cleaning of the bundle and the inner loop that
  * evaluates the components there, whose count it writes in \p cnt.
  * tot_time and tot_NrEvls are increased by the time and the number of the
  * evaluations. Returns eLoopNext if the master has to be solved again,
  * eLoopStop if the method has to stop, with Result telling why, and
  * eLoopGoOn otherwise. */

 int continuous_trial_point( double & tot_time , long & tot_NrEvls ,
                             Index & cnt );

/*--------------------------------------------------------------------------*/
 /// the step of the main loop of compute() without integer Variable
 /** The part of the main loop of compute() that, without integer Variable,
  * decides the step after the trial point has been evaluated: the cases of
  * a vertical linearization, of the "phase 0" and of the noise reduction,
  * the serious step / null step decision and the update of t. \p cnt is
  * the count of the inner loop [see continuous_trial_point()], and the
  * other arguments the multiplier of the level row of a doubly stabilized
  * master, read before the bundle changed. Returns the same as
  * continuous_trial_point(). */

 int continuous_step( Index cnt , bool doubly_stabilized ,
                      double ds_level_multiplier , double ds_mu );

/*--------------------------------------------------------------------------*/
 /// the outcomes of integer_direction()

 enum int_direction_outcome { eIntGoOn = 0 , eIntOptimal , eIntRetry ,
                              eIntStop };

/*--------------------------------------------------------------------------*/
 /// set up the method with integer Variable before the main loop
 /** Sets up the method of integer_direction() before the main loop: a
  * stability centre needs a finite value of F there, hence if the current
  * point has none, it is made integer and evaluated, and taken as the
  * centre if F is finite there. tot_time and tot_NrEvls are increased by
  * the time and the number of the evaluations. Returns false if the
  * evaluation stops the method, with Result telling why. */

 bool integer_start( double & tot_time , long & tot_NrEvls );

/*--------------------------------------------------------------------------*/
 /// evaluate the point of the last master with integer Variable
 /** Takes as Lambda1 the point of the last master solved by
  * integer_direction(), makes it integer [see PrepareLambda1()] and
  * evaluates the hard components there [see integer_evaluate()]. With a
  * stability centre the evaluation stops as soon as a NS is sure, i.e., as
  * soon as the linearization of a component is above the value the master
  * gives that component at its point, which is then cut away: the upper
  * target is F at the centre, below which a SS needs every component
  * evaluated [see MP_changes()]. Without a centre every component is
  * evaluated, since any finite F makes the point the centre. */

 bool integer_trial_point( double & tot_time , long & tot_NrEvls );

/*--------------------------------------------------------------------------*/
 /// evaluate every hard component at Lambda1 with integer Variable
 /** Evaluates every hard component at Lambda1, which PrepareLambda1() has
  * set up, inserting the linearizations in the bundle, by InnerLoop(),
  * hence in parallel in a derived class that evaluates them so: with all =
  * true every component is evaluated, otherwise InnerLoop() stops as soon
  * as the master is sure to change [see integer_trial_point()]. tot_time
  * and tot_NrEvls are increased by the time and the number of the
  * evaluations. Returns false if the evaluation stops the method, with
  * Result telling why (kError, kUnbounded or kStopTime). */

 bool integer_evaluate( double & tot_time , long & tot_NrEvls , bool all );

/*--------------------------------------------------------------------------*/
 /// the serious step / null step of the method with integer Variable
 /** The serious step / null step decision of integer_direction(): the
  * centre moves to the trial point if F is lower there, and otherwise the
  * method stays without stabilization after a cutting-plane trial point.
  * Returns false if the method has to stop, i.e., if a cutting-plane trial
  * point is no better than what the master predicted, so that what is left
  * is the gap of the master Solver, with Result = kLowPrecision. */

 bool integer_step( void );

/*--------------------------------------------------------------------------*/
 /// whether the stabilization can be removed with integer Variable
 /** True if the region of the trust region is the whole one [see dblIntRad],
  * or the proximal term has reached dbltMaior, so that the master is solved
  * without stabilization [see integer_direction()]; never true once the
  * cutting-plane master has been found unbounded. */

 [[nodiscard]] bool integer_region_full( void ) const;

/*--------------------------------------------------------------------------*/
 /// the radius of the local branching on the binary Variable
 /** The radius of the local branching on the binary Variable, the larger of
  * 1 and the current fraction of the region of their number [see
  * dblIntRad]. */

 [[nodiscard]] double integer_kappa( void ) const;

/*--------------------------------------------------------------------------*/
 /// solve the Master Problem with integer Variable and proximal parameter tm
 /** Solves the Master Problem of integer_direction() with proximal parameter
  * \p tm, Inf< double >() giving the cutting-plane master, and on success
  * reads vStar; returns the status of solve_master_problem(), kOK for a
  * kCutOff at a point that reaches the improvement cutoff, which is better
  * than the centre, while a kCutOff of a dblUpCutOff given to the Solver of
  * the master, with or without a point, is returned as it is, with vStar
  * not read. */

 int integer_master( double tm );

/*--------------------------------------------------------------------------*/
 /// the Solver of the Master Problem, nullptr if there is none

 [[nodiscard]] Solver * master_solver( void ) const;

/*--------------------------------------------------------------------------*/
 /// the time limit that \p f had when compute() started
 /** Returns the dblMaxTime of \p f, the Solver of the Master Problem or a
  * component, as it was before this call of compute() changed it, and
  * remembers it for restore_time_limits(). */

 double own_time_limit( ThinComputeInterface & f );

/*--------------------------------------------------------------------------*/
 /// give \p f the smaller of \p left and of its own time limit
 /** Has the next compute() of \p f, the Solver of the Master Problem or a
  * component, take no more than the time \p left to this call of compute(),
  * nor than the time limit that \p f has of its own, if shorter. */

 void limit_time( ThinComputeInterface & f , double left );

/*--------------------------------------------------------------------------*/
 /// give back their own time limit to those that limit_time() has changed
 /** Called at the end of each compute(), also when an exception ends it,
  * and by set_Block() before the components and the master problem go, so
  * that no Function outlives a call with the time that was left to it. */

 void restore_time_limits( void );

/*--------------------------------------------------------------------------*/
 /// give the Solver of the Master Problem the accuracies it has to have
 /** Sets dblAbsAcc and dblFAccSol of the Solver of the MasterProblemBlock,
  * if any, as dblMPAcc says, out of max_error() and of the tightenings done
  * by tighten_master(). The values that the Solver has been given by others
  * are kept, since what is set here depends on them each time. */

 void set_master_accuracy( void );

/*--------------------------------------------------------------------------*/
 /// solve the Master Problem with the accuracy it has to have
 /** Calls set_master_accuracy(), gives \p cutoff to the Solver of the
  * Master Problem as its dblLwCutOff (- INF, none, if one had been given
  * before), calls its compute() and has it write its solution, and the dual
  * one if needed, in the MasterProblemBlock, saving that of the easy
  * components. The solution is there if the status returned is
  *
  * - kOK or kLowPrecision;
  *
  * - kCutOff, provided that the Solver has a feasible one.
  *
  * Any other status is that of the Solver, or kError if it says that it has
  * a solution and this is infeasible or cannot be read. */

 int solve_master_problem( double cutoff = - INFshift );

/*--------------------------------------------------------------------------*/
 /// whether the Master Problem is too inexact for the step to be decided
 /** To be called before the oracles are, with the solution of the Master
  * Problem read. Let v be the value of the model at Lambda1 and gamma the
  * error of the Master Problem, i.e., how much the value at d* of its primal
  * objective, with v in it, is above that of its dual. This is measured as
  * the sum of
  *
  * - f_mp_gap, the gap between the bounds that the Solver gives;
  *
  * - f_mp_viol, by how much v is above what the solution says that it is,
  *   since the linearizations are violated, without the gap that is a part
  *   of this difference in the dual form.
  *
  * If gamma is at most chi * Delta*, chi = mp_share(), then v is negative
  * enough for the oracles to be able to decide the step, if they are
  * accurate enough, which is what is left to them. It is also enough that
  * gamma is at most the same fraction of max_error() * t_ratio(), what
  * Delta* is about when the BundleSolver stops.
  *
  * The pure level Master Problem also has to give at least 1 - chi
  * times the decrease that the level asks for, while f_mp_gap is taken as
  * zero, since it is that of a squared distance. */

 [[nodiscard]] bool master_inexact( void );

/*--------------------------------------------------------------------------*/
 /// have the Master Problem solved more accurately
 /** To be called if master_inexact(), to tighten what is responsible for
  * that: the feasibility tolerance of the Solver of the Master Problem,
  * divided by 10 until the end of compute(), its dblAbsAcc, or both. Returns
  * false if there is no point in solving the Master Problem again: dblMPAcc
  * is 0, the Solver does not accept any tighter value, or an error as small
  * as required has already been found to be out of its reach. */

 bool tighten_master( void );

/*--------------------------------------------------------------------------*/
 /// true if the stability center is optimal up to eps (RelAcc if eps <= 0)
 /** The test is \f$ D^*_{t^*}( z^* ) + \Sigma \leq \varepsilon \f$, with
  * \f$ t^* \f$ = dbltStar, where \f$ D^*_t \f$ is the conjugate of the
  * stabilizing term of the master problem: \f$ D^*_t( z ) = \frac{t}{2} \|
  * z \|_2^2 \f$ for the proximal term \f$ \frac{1}{2t} \| \cdot \|_2^2
  * \f$, and \f$ D^*_t( z ) = t \| z \|_1 \f$ for the trust region \f$ \|
  * \cdot \|_\infty \leq t \f$, whose indicator has the dual norm as
  * conjugate; hence the trust region has the same test as the proximal
  * term, with the norm dual to that of the region. Neither gives a lower
  * bound on its own: from the aggregated linearization and the Hölder
  * inequality,
  * \f[
  *   f( \Lambda ) \geq f( \bar\Lambda ) - \Sigma
  *                - \| z^* \|_1 \| \Lambda - \bar\Lambda \|_\infty
  * \f]
  * for every \f$ \Lambda \f$, which is a bound on the optimal value only
  * if \f$ z^* = 0 \f$, or if \f$ \| \Lambda - \bar\Lambda \|_\infty \f$
  * is bounded, i.e., there are finite bounds on all the variables (at
  * least on those with \f$ z^*_i \neq 0 \f$). The latter case gives the
  * bound of box_lower_bound(), and the center is also declared optimal if
  * its value is within \f$ \varepsilon \f$ of it, which is a stop that
  * holds whatever dblNZEps is. The other stop, \f$ \| z^* \| \leq \f$
  * NrmZFctr \f$ \cdot \f$ dblNZEps, rests on \f$ z^* = 0 \f$, and
  * therefore it is only as safe as dblNZEps is small.
  *
  * In the primal form under the proximal stabilization \f$ z^* = - d^* / t
  * \f$ is read from the solution of the master problem, and with a
  * positive gap of its Solver it need not be the aggregate of any
  * multipliers: an answer \f$ d^* = 0 \f$ gives \f$ z^* = 0 \f$ and
  * \f$ \Sigma = 0 \f$ whatever f is. Then the tests are made on the
  * aggregate \f$ z^o \f$ of the optimal solution, whose distance from
  * \f$ z^* \f$ the gap bounds by strong convexity [see f_z_err], and the
  * bound of box_lower_bound() is not used. Also, \f$ \Sigma \f$ is then
  * negative by about the gap, which says nothing against the optimality of
  * the center. */

 // Pure level requires an independently certified closed objective gap;
 // small projection/aggregate norms remain diagnostics, not global bounds.
 bool IsOptimal( double eps = 0 ) const;

/*--------------------------------------------------------------------------*/
 /// whether the stopping test accounts for the gap of the Master Problem
 /** If so a Master Problem whose Solver has left a large gap cannot be the
  * reason of a wrong stop [see IsOptimal()], and it can be asked for only as
  * much accuracy as the step needs. This is the case of the primal proximal
  * one; but the easy components have their value taken as exact, whatever
  * the gap is, and the integer Master Problem has a stop of its own. */

 [[nodiscard]] bool stop_has_gap( void ) const {
  return( MasterPB && MasterPB->is_primal() && ( ! NrEasy ) &&
          f_int_var.empty() &&
          ( master_stabilization() == MasterProblemBlock::kProximal ) );
  }

/*--------------------------------------------------------------------------*/
 /// how small t is w.r.t. tStar: min{ 1 , t / | tStar | }
 /** Where t is the parameter of the step, that of the proximal Master
  * Problem that has the same d* [see MasterProblemBlock::get_step_scale()].
  * With a t smaller than | tStar | the Delta* of the step is smaller than
  * the one of the stopping test, by this factor at most. */

 [[nodiscard]] double t_ratio( void ) const {
  const double ts = std::abs( tStar );
  return( f_t_step < ts ? f_t_step / ts : 1.0 );
  }

/*--------------------------------------------------------------------------*/
 /// the fraction of Delta* left to the error of the Master Problem
 /** It is dblMPAcc, although never more than kMaxMPAcc, since with a
  * fraction 1 an answer d* = 0 whose error is the whole Delta* would be
  * accepted [see dblMPAcc]. */

 [[nodiscard]] double mp_share( void ) const {
  return( std::min( MPAcc , kMaxMPAcc ) );
  }

/*--------------------------------------------------------------------------*/
 /// what the oracles may use of the decrease that the step is to give
 /** With chi = mp_share(), it is ( 1 - chi ) m2 - m1 if m1 >= 0 and
  * ( 1 - chi ) ( m2 + m1 ) otherwise [see dblm1 and dblm2], i.e., the
  * margin between the two targets of the step once the fraction chi of
  * Delta* is left to the error of the Master Problem, and never less than
  * 0. If both the error of the Master Problem and those of the oracles
  * are within their shares, the step is decided. */

 [[nodiscard]] double oracle_share( void ) const {
  const double chi = mp_share();
  return( std::max( m1 >= 0 ? ( 1 - chi ) * m2 - m1
                            : ( 1 - chi ) * ( m2 + m1 ) , 0.0 ) );
  }

/*--------------------------------------------------------------------------*/
 /// move Lambda1 into the Variable and compute the bounds there
 /** The part of FormLambda1() after Lambda1 has been set: clamps it into
  * the box, rounds its integer entries [see intIntVars], writes it into the
  * ColVariable and computes the upper and lower model values and the
  * targets there. A Lambda1 that comes out of the master problem satisfies
  * the linear Constraint of the Block, because the master has them, and
  * \p from_master says so; any other one is checked [see lc_feasible()]. */

 void PrepareLambda1( bool from_master = true );

/*--------------------------------------------------------------------------*/
 /// read the linear Constraint of the Block into v_lc_A, v_lc_l and v_lc_u
 /** At set_Block() and at any Modification of them: the FRowConstraint of
  * the Block with a LinearFunction of the ColVariable in Lambda, a relaxed
  * one being skipped, with the constant term of the LinearFunction moved to
  * the sides; any Constraint that is neither one of them nor a bound
  * makes it throw. */

 void read_linear_constraints( void );

/*--------------------------------------------------------------------------*/
 /// whether x satisfies the linear Constraint of the Block [see v_lc_A]
 /** The violation of each row is compared with 1e-9 times the largest of 1
  * and the absolute value of its side: x is a point the master has not
  * written, e.g., the initial one, and if it is out by more than that the
  * first master writes one that is not. */

 [[nodiscard]] bool lc_feasible( const Vec_VarValue & x ) const;

/*--------------------------------------------------------------------------*/
 /// whether the primal master hosts the Block
 /** The primal master hosts the Block [see
  * MasterProblemBlock::set_hosted_Block()] if the coordinates are all
  * ColVariable of the Block itself, and the Block has some Constraint other
  * than the box; otherwise the master has the linear Constraint as rows
  * [see read_linear_constraints()], and the Block cannot have any other. */

 [[nodiscard]] bool host_Block( void ) const;

/*--------------------------------------------------------------------------*/
 /// whether x is in the feasible set X of the Constraint of the Block
 /** With the rows, this is lc_feasible(). With the Block hosted, x is
  * written in the ColVariable, and each RowConstraint of the Block other
  * than the box is checked as lc_feasible() does; the other Variable of the
  * Block have what the master has last given them, so that a point found
  * in X is so, while one found out of it may not be, which only makes it
  * have value + INF, i.e., the first point of the master a serious step.
  * The same holds for a Constraint that is not a RowConstraint. */

 [[nodiscard]] bool in_X( const Vec_VarValue & x );

/*--------------------------------------------------------------------------*/
 /// take the rows binding the hosted Block out of the master
 /** The master has to lose them before it loses a coordinate [see
  * MasterProblemBlock::remove_vars()]; rebind_host() gives them back. */

 void unbind_host( void );

/*--------------------------------------------------------------------------*/
 /// bind the hosted Block to the coordinates, if not already so
 void rebind_host( void );

/*--------------------------------------------------------------------------*/
 /// whether \p f is the Function of a Constraint of the Block
 [[nodiscard]] bool root_row_function( const Function * f ) const;

/*--------------------------------------------------------------------------*/
 /// the value of the 0-th component at Lambda, + INF out of the feasible set
 /** What the method minimizes is f plus the indicator of the set the linear
  * Constraint of the Block define, which therefore is part of the 0-th
  * component: a point out of the set has value + INF, while the
  * linearizations of f found there are valid for the sum as well. */

 [[nodiscard]] VarValue Fi0_Lmb( void ) const
  { return( f_lc_lmb_ok ? Fi0Lmb : INFshift ); }

 /// the value of the 0-th component at Lambda1 [see Fi0_Lmb()]

 [[nodiscard]] VarValue Fi0_Lmb1( void ) const
  { return( f_lc_lmb1_ok ? Fi0Lmb1 : INFshift ); }

 /*-------------------------------------------------------------------------*/

 bool UsesLevelStabilization( void ) const {
  return( master_stabilization() == MasterProblemBlock::kLevel ||
          ( master_stabilization() == MasterProblemBlock::kDoublyStabilized &&
            ! f_tdisc_done ) );
  }

 /*-------------------------------------------------------------------------*/

 bool UsesPureLevelStabilization( void ) const {
  return( master_stabilization() == MasterProblemBlock::kLevel );
  }

/*--------------------------------------------------------------------------*/
 /// whether the pure level master is in fact a proximal one
 /** With some easy component not scaled by lambda the dual master has
  * lambda fixed to 1, and under the pure level its level row has the
  * multiplier 1 + r whatever the level is [see
  * MasterProblemBlock::is_lambda_fixed()]: the master is the proximal one
  * with the step scale t ( 1 + r ), which no level at or above the
  * cutoff makes empty (and the level is never set below it), so that
  * its aggregate, of mass at least 1, is read as that of a proximal master
  * by the stopping test and by the global lower bound, and a null step
  * that does not change it is followed by the noise reduction of the
  * proximal master, which increases t. The level changes nothing in it:
  * the first finite one stays in the master, and it is neither updated
  * after a step nor installed again. */

 bool LevelIsProximal( void ) const {
  return( UsesPureLevelStabilization() && MasterPB &&
          MasterPB->is_lambda_fixed() );
  }

/*--------------------------------------------------------------------------*/
 /// the stabilization the Master Problem is built with
 /** That of intMPStbl, except with every component easy, when the Master
  * Problem is the problem itself and has no stabilization
  * (MasterProblemBlock::kNone). */

 [[nodiscard]] MasterProblemBlock::stabilization_type
  master_stabilization( void ) const {
  return( ( NrEasy > 0 ) && ( NrEasy == NrFi )
          ? MasterProblemBlock::kNone : MPStbl );
  }

/*--------------------------------------------------------------------------*/
 /// the radius of the trust region: t, or infinite with no stabilization
 /** The radius \f$ \| d^* \|_\infty \f$ is measured against in the
  * stabilizations whose master is that of the trust region, i.e., t under
  * MasterProblemBlock::kTrustRegion and \f$ \infty \f$ with no
  * stabilization (MasterProblemBlock::kNone), whose master is the one of the
  * trust region with an infinite t [see
  * MasterProblemBlock::has_trust_region()]; 0 for the other ones. */

 [[nodiscard]] VarValue trust_region_radius( void ) const {
  if( master_stabilization() == MasterProblemBlock::kNone )
   return( INFshift );
  return( master_stabilization() == MasterProblemBlock::kTrustRegion ? t : 0 );
  }

 /*-------------------------------------------------------------------------*/

 /// true if an empty or unbounded master can be the easy components' answer
 /** With the easy components, the master problem can be empty or unbounded
  * because of them: their region being empty, or having a direction v of
  * negative cost c v < 0 that the coupling term does not see (A v = 0).
  * Neither depends on the stability centre nor on the bundle, hence with a
  * stabilized master (proximal, trust region) it shows up at the first
  * master solved after the easy components changed, and an empty or
  * unbounded master after that one can only be a numerical error in
  * disguise. With the level, the first master is the proximal probe, and the
  * pure level master cannot be unbounded at all, its objective being the
  * proximity term alone and the model value, the costs of the easy
  * components included, being in the level constraint; it can be empty,
  * either because of the level, which relaxing the level tells apart, or
  * because of the easy region, which shows up as above. Without
  * stabilization none of this holds, and the answer is always taken for an
  * empty master; an unbounded cutting-plane master may instead be so
  * because of the cutting-plane models of the hard components, which prove
  * nothing on f, and FormD() believes it only if the master solved again
  * in a bounded box around the centre, which bounds those models but not a
  * direction of the easy components with A v = 0, is still unbounded
  * (with all the components easy the master is the problem itself, and it
  * is always believed).
  * Two cases are excluded by FormD() even when this returns true: a master
  * that follows a failure of the master Solver in the same call, which is
  * the same error in disguise, and a master solved with an empty bundle,
  * whose t is at dbltEmpty and whose stabilizing term vanishes against the
  * data of the easy components, which is solved again with the previous t
  * and believed only if it is again empty or unbounded. */

 bool easy_says_it( void ) const {
  const bool stabilized =
   ( master_stabilization() != MasterProblemBlock::kNone ) &&
   ( UsesLevelStabilization() || ( t < INFshift ) );
  return( f_easy_first_MP || ( ! stabilized ) );
  }

 /*-------------------------------------------------------------------------*/

 bool UsesPrimalMaster( void ) const {
  return( IsMPPrimal && ! ( DoEasy && ( NrEasy > 0 ) ) );
  }

 /*-------------------------------------------------------------------------*/
 /// index of component \p k among the "hard" ones

 /** MasterProblemBlock only keeps a bundle for the "hard" components, and
  * indexes them by their position among those [see its B^k / HardCmps[ k ]
  * methods], while everything here counts the components of Fi globally,
  * the "easy" ones included. The two numbers coincide when no component is
  * easy, which is why passing the global index anyway goes unnoticed until
  * intDoEasy makes some of them easy. The one method that takes the global
  * index and translates on its own is get_FiBLambda(). */

 int hard_k( Index k ) const {
  if( ( ! NrEasy ) || ( IsEasy.size() < NrFi ) )
   return( int( k ) );
  int h = 0;
  for( Index i = 0 ; i < k ; ++i )
   if( ! IsEasy[ i ] )
    ++h;
  return( h );
  }

 /*-------------------------------------------------------------------------*/
 /// a cut of component k as the master takes it
 /** \p gk holds the \p loc_NV coefficients of a cut of component k on its
  * own Variable, i.e., on the global ones v_local2global[ k ] in sparse mode
  * and on all of them otherwise. If the master stores the cuts on the
  * supports of the components [see MasterProblemBlock::has_hard_supports()]
  * the cut is given on the support of k, in its order, which need not be
  * that of the Variable of k [see local2master()]; otherwise it is
  * scattered on the NumVar Variable. Either way, the coefficients of the
  * Variable not in the master yet are left out. */

 std::vector< double > master_cut( Index k , const double * gk ,
                                   Index loc_NV ) const;

 /// the position of each Variable of hard component k in its support
 /** Only with the supports in the master [see master_cut()]: the i-th entry
  * is the position in MasterProblemBlock::get_hard_support() of the i-th
  * local Variable of k, Inf< Index >() if it is not in the master (yet).
  * It is made anew after supports_changed(). */

 const std::vector< Index > & local2master( Index k ) const;

 /// the local-to-global maps or the supports in the master have changed
 void supports_changed( void ) const { v_l2m_ok.clear(); }

 /*-------------------------------------------------------------------------*/
 /// index of component \p k among the "easy" ones

 /** The counterpart of hard_k() for the components MasterProblemBlock holds
  * as easy ones: get_easy_component() indexes them by their position among
  * those [see EasyCmps], not by the global one. \p k must be easy. */

 int easy_k( Index k ) const {
  if( IsEasy.size() < NrFi )
   return( int( k ) );
  int e = 0;
  for( Index i = 0 ; i < k ; ++i )
   if( IsEasy[ i ] )
    ++e;
  return( e );
  }

 /*-------------------------------------------------------------------------*/
 /// the Block whose classname() component \p k is named by

 /** The (first) sub-Block of the C05Function of component \p k if this is a
  * Block with sub-Blocks, as the inner Block of a LagBFunction, else the
  * C05Function itself if it is a Block, else the Block whose Objective it
  * is in (nullptr if none); it is what vstrNoEasy and the "meta"
  * Configuration of get_var_solution() and get_dual_solution() look at. */

 Block * component_Block( Index k ) const;

 /// whether the "meta" \p map chooses component \p k
 /** True if \p map chooses the Block of this Solver, by its classname() or
  * by "*", or a Block of component \p k [see has_selected()], or if
  * component \p k has no Block to tell; the component is written whole. */

 bool component_selected( Index k ,
		  const std::map< std::string , Configuration * > & map ) const;

 /*-------------------------------------------------------------------------*/

 VarValue reliable_level_LB( void ) const;

 /*-------------------------------------------------------------------------*/

 /// Whether a finite centre and reliable bound meet the requested accuracy.
 bool level_gap_closed( void ) const;

 /*-------------------------------------------------------------------------*/

 void reset_level_stabilization( void );

 /*-------------------------------------------------------------------------*/

 void install_level_stabilization( void );

 /*-------------------------------------------------------------------------*/

 bool refresh_level_after_master( bool force = false );

 /*-------------------------------------------------------------------------*/

 void update_level_after_step( bool serious_step , bool gated_update ,
                               VarValue old_ref = INFshift );

 /*-------------------------------------------------------------------------*/

 /// Discard an algorithmic level bound contradicted by a feasible value.
 bool discard_inconsistent_level_bound( VarValue value );

 /// record the level of an empty level set as a lower bound on the function
 /** Nothing is recorded while some component has a fictitious lower bound
  * [see FictLB], since then the model is not a minorant of the function. */

 void record_level_lower_bound( VarValue lb );

 /// removes the level row of the doubly stabilized master
 /** The master becomes the proximal one until the level is installed
  * again, which is nearer to the value at the centre by the factor
  * dblLStabM of Delta; the cutoff as the global lower bound of the master
  * goes as well, since the level clamped at it would have the same side
  * as its row. */

 void drop_ds_level( void );

 /// true if the level that the master said empty is not
 /** The Solver of the master may say the level empty when it is not, and
  * an empty level is taken as a lower bound on the function [see
  * record_level_lower_bound()]. If the function has been found to be below
  * the level at some point, by more than the accuracy, the level is not
  * empty. Otherwise, the master is solved without the level row
  * (the proximal one under #kLevel, whose initial objective is restored),
  * and if the model at its step is at most the level, plus the accuracy,
  * the level is not empty. Then the master stays without it under
  * #kDoublyStabilized [see drop_ds_level()], and the level row is back,
  * and its objective under #kLevel, otherwise. */

 bool level_refuted( void );

 /// One master attempt; FormD() repeats it after a bounded level restart.
 void FormD_once( void );

 /// gives the master the global lower bounds of the components
 /** Reads the global lower bound of each component that is not easy [see
  * C05Function::get_global_lower_bound()] and gives the master those that
  * have changed, before it is solved: by FormD_once() in the continuous
  * method and by integer_direction() in the integer one. */

 void component_lower_bounds( void );

 /// Invalidate an unusable aggregate and request a fresh proximal probe.
 void recover_level_master( const char * reason );

 /// Bound used to choose targets, distinct from the best certificate.
 VarValue level_target_LB( void ) const;

/*--------------------------------------------------------------------------*/
 /* Performs a noise reduction step: t is set to dblmxIncr times the largest
  * among its current value and the largest value set by a noise reduction
  * since the last serious step, capped at dbltMaior (the "global memory" of
  * [van Ackooij, Frangioni, SIAM J. Optim. 28 (2018), p. 400]). Returns
  * false, and changes nothing, if either value has already reached
  * dbltMaior, in which case the noise cannot be reduced any further and
  * compute() stops with kLowPrecision, both before the oracles (the test
  * of dblm3) and after them. */

 bool noise_reduction( void );

/*--------------------------------------------------------------------------*/
 // Updates the out-of-base counters for all items in the Bundle.

 void UpdtCntrs( void );

/*--------------------------------------------------------------------------*/
 /* After a (successful) call to FormD(), sets the new tentative point Lambda1
  * as Lambda1 = Lambda + ( Tau / t ) * d. */

 void FormLambda1( double Tau );

/*--------------------------------------------------------------------------*/
 /* Performs the inner loop: repeatedly compute components up until the
  * conditions for either a SS or a NS (or both) are satisfied based on the
  * current value of UpTrgt and LwTrgt, or something very bad happens
  * (errors, out of time, ...). Sets MPchgs > 0 if the SS and/or NS
  * conditions are satisfied.
  *
  * It is virtual because this is precisely the point where a sequential and a
  * "basic" asynchronous implementation of the approach differ, and therefore
  * this is the obvious hook for a derived AsynchBundleSolver.
  *
  * The parameter extrastep, if true, means that InnerLoop() is not called from
  * within the normal main loop, but at the end to ensure that the components
  * are "current" with the returned optimal solution. This has two effects:
  *
  * - it disables all fancy early termination checks and forces all (non-easy)
  *   components to be evaluated;
  *
  * - it only compute function values (upper and lower estimates), but it does
  *   not collect any new linearization.
  *
  * The rationale for the latter choice is that the bundle contains enough
  * linearizations to stop already, hence new ones are not needed, and in fact
  * the Master Problem is not re-solved, hence even if they were collected they
  * would not be useful. This is potentially wasteful in that one does the
  * effort to compute() the functions but only collects "a small part" of the
  * ensuing information. However, producing linearizations may have a cost in
  * itself, so on the other hand it saves some time. Besides, if the
  * C05Function are re-compute()-d right after in Lambda, then if they are
  * "complex and costly" they will likely have checks to understand if the bulk
  * of the computation can be skipped because it has been done already.
  *
  * The parameter all, if true, means that every (non-easy) component is to
  * be evaluated, as with extrastep, but with its linearizations collected as
  * in the normal main loop: no condition for a SS or a NS stops the loop,
  * which ends when FindNext() finds nothing more to evaluate. This is what
  * the method with integer Variable needs at the points where any finite F
  * is a SS [see integer_evaluate()], and since it is the same hook a
  * derived class evaluating the components in parallel serves both
  * methods.
  *
  * The method returns the number of different components evaluated. It may
  * also internally set Result == kError if an irrecoverable error happens
  * during a component compute()-tion or Result == kStopTime if the available
  * running time runs up. */

 virtual Index InnerLoop( bool extrastep = false , bool all = false );

/*--------------------------------------------------------------------------*/
 /// whether bit 2 of intFrcLstSS computes the centre after done calls
 /** Tells whether, after done calls to compute(), bit 2 of intFrcLstSS
  * computes at the stability centre the components whose value there is
  * not known: not at the first call, not with bit 2 of intRstAlg and not
  * with integer Variable. */

 bool reevaluates_centre( Index done ) const;

/*--------------------------------------------------------------------------*/
 /// computes at the centre the components whose value there is not known
 /** Bit 2 of intFrcLstSS: each non-easy component k with UpFiLmb[ k ] ==
  * +INF is computed once at the stability centre by InnerLoop( true ), with
  * no time limit, the accuracy dblRelAcc and no cutoff, and if the value of
  * the centre is then known it becomes the reference value [see
  * GotoLambda()]. The time and the evaluations are added to tot_time and
  * tot_NrEvls. Returns false, with Result set to kError or kUnbounded, if
  * compute() has to stop. */

 bool reevaluate_centre( double & tot_time , long & tot_NrEvls );

/*--------------------------------------------------------------------------*/
 /* Tells whether what InnerLoop() has gathered after evaluating component
  * wFi guarantees that the Master Problem changes, i.e., whether the SS or
  * the NS condition holds, so that InnerLoop() may stop: f_insrtd tells
  * whether any component has inserted something in the bundle so far, and
  * got whether wFi has. With integer Variable the NS condition is also that
  * the linearization of wFi is above the value the master gives wFi at its
  * point, which cuts the point away [see integer_trial_point()]. */

 bool MP_changes( Index wFi , bool got ) const;

/*--------------------------------------------------------------------------*/
 /* Separation from the global pools at the trial point [see intPoolSep],
  * after PrepareLambda1() and before InnerLoop(): the rows of each hard
  * component that are in its global pool and not in the bundle are valued
  * at the trial point, and the largest diagonal one (with bit 2, for a
  * group, the sum of the largest ones of its members) enters the bundle if
  * it exceeds the model value of the component by more than
  * dblPoolSepTol * mu / H, mu being the distance of the lower estimate of
  * the function from the null-step target and H the number of hard
  * components; the lower estimate of the component becomes its value. The
  * most violated vertical one enters as well. Returns true if InnerLoop()
  * is not to be called: with bit 1, when a vertical row has entered or the
  * rows that have entered prove the null step. */

 bool pool_separation( void );

 /* The value at the current values of the active ColVariable of f of the
  * linearization name in the global pool of f, in the convex-min sense of
  * the solver and without the weight of the component. */

 double pool_row_value( C05Function * f , Index name ,
                        const std::vector< double > & x );

 /* The values of the active ColVariable of f, in the order of f. */

 static void active_values( C05Function * f , std::vector< double > & x );

 /* What intBPar7 & 3 says of the global pool, save that with intPoolSep
  * the removals are soft and the free slots are used first [see
  * intBPar7]. */

 int pool_mode( void ) const {
  return( ( PoolSep && ( ( BPar7 & 3 ) >= 2 ) ) ? 0 : ( BPar7 & 3 ) );
  }

 /* The state of dblIncrPred and intIncrOrder at a trial point:
  * incr_start() is called when the inner loop starts, incr_record() after
  * the first evaluation of component k at the trial point, with the
  * increase dlw of its lower estimate and the seconds sec it took (< 0 if
  * not measured), and incr_continue() tells whether a null step shown on
  * part of the components is deferred because the value predicted for f
  * at the trial point is still that of a serious step. */

 void incr_start( void );

 void incr_record( Index k , double dlw , double sec );

 [[nodiscard]] bool incr_continue( void ) const;

/*--------------------------------------------------------------------------*/
 /* Computes Fi[ wFi ]( Lambda1 ). In the "default mode", where getgi == true,
  * it also inserts the obtained linearizations in the bundle. If getgi ==
  * false instead this means that method is being called outside of the main
  * loop, with Lambda1 == Lambda, and that no linearizations need be collected.
  *
  * Returns true <=> at least one item was inserted. It also "sneakily" sets
  * MPchgs if appropriate. None of this clearly happens if getgi == false. */

 bool FiAndGi( Index wFi , bool getgi = true );

/*--------------------------------------------------------------------------*/
 /* Updates the estimates of component wFi out of the ones its compute() has
  * produced, in Lambda if getgi == false and in Lambda1 otherwise. Returns
  * true <=> the linearizations of the component have still to be fetched,
  * which is never the case if getgi == false. FiAndGi() and the parallel
  * inner loops, which compute the components in different orders, share it. */

 bool update_Fi_estimates( Index wFi , bool getgi , c_VarValue ue ,
			   c_VarValue le );

/*--------------------------------------------------------------------------*/
 // Set the component-specific string parameters, if any

 void SetupFiStrPar( Index wFi );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /* Gives component wFi its lower estimate at the point (the value of the
  * model there, at least) as the estimate of its value, when it is one
  * [see set_par( int )]. */

 void SetupFiEstimate( Index wFi );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /* The true global lower bound of the Block, - INF if none, with the sign
  * of the function that is minimized [see Block::get_valid_lower_bound()
  * and Block::get_valid_upper_bound()]. */

 VarValue block_global_LB( void ) const;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /* The global lower bound of the master (LowerBound, TrueLB and the bound
  * row) out of that of the Block and of the estimate of this compute()
  * [see set_value_estimate()], the larger of the two; FormD() calls it
  * before each master problem. */

 void update_global_LB( void );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /* Called at the start of compute() when L, that has been the global lower
  * bound of the master, may be one no longer: it was the end below the
  * function of an estimate given to a previous compute() [see f_est_LB_in],
  * or the bound of the Block, which now has a lower one, or none [see
  * block_global_LB()]. The bounds proved with L in the master
  * are bounds on max{ f , L }, and those within the accuracy of L
  * (f_global_LB, f_box_LB, those of the level) are dropped, those clearly
  * above or below it, which hold for f, are kept; then the global lower
  * bound is made anew without L [see update_global_LB()]. */

 void forget_global_LB( VarValue L );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /* Prepares component wFi for computation on Lambda1 by setting the
  * thresholds and accuracy. */

 void SetupFiLambda1( Index wFi );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /* Prepares component wFi for computation on Lambda by setting the
  * thresholds and accuracy. */

 void SetupFiLambda( Index wFi );

/*--------------------------------------------------------------------------*/
 /* Gets the new linearizations out of the freshly computed component wFi,
  * returns true <=> at least one item was inserted. It also "sneakily" sets
  * MPchgs if appropriate. */

 bool GetGi( Index wFi );

/*--------------------------------------------------------------------------*/

 void update_UpFiLambd1( Index wFi , VarValue nval )
 {
  // we assume the previous upper estimate to still be valid, hence if the
  // new upper estimate is >= then the old one nothing needs be done
  if( UpFiLmb1[ wFi ] <= nval )
   return;

  if( UpFiLmb1[ wFi ] == INFshift )
   ++UpFiLmb1def;

   if( UpFiLmb1def == NrFi ) {
   ++UpFiLmb1def;  // all components + the sum computed
   UpFiLmb1[ wFi ] = nval;
   UpFiLmb1.back() = std::accumulate( UpFiLmb1.begin() , --(UpFiLmb1.end()) ,
                                      Fi0_Lmb1() );
   // note that this is the point where the lower bound (if any) is
   // "baked in" the total function value
   if( TrueLB && ( UpFiLmb1.back() < LowerBound.back() ) )
    UpFiLmb1.back() = LowerBound.back();
   }
  else {
   if( UpFiLmb1def > NrFi ) {
    // the total value was already known, but since the value of this
    // component decreases, the total value decreases by the same amount
    UpFiLmb1.back() += nval - UpFiLmb1[ wFi ];

    // in fact the previous total value might have been == (or close to)
    // the global valid lower bound, so check that it remains >= that
    if( TrueLB && ( UpFiLmb1.back() < LowerBound.back() ) )
     UpFiLmb1.back() = LowerBound.back();
    }
   UpFiLmb1[ wFi ] = nval;
   }
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 void update_LwFiLambd1( Index wFi , VarValue nval )
 {
  // we assume the previous lower estimate to still be valid, hence if the
  // new lower estimate is <= then the old one nothing needs be done
  if( LwFiLmb1[ wFi ] >= nval )
   return;

  if( LwFiLmb1[ wFi ] == -INFshift )
   ++LwFiLmb1def;

  // the value of the global lower bound is in principle "baked in" the total
  // lower estimate of the function value in Lambda1: if the contribution of
  // this component grows it may bring the total above the lower bound while
  // previously it was below, so ensure the total is recomputed
  if( TrueLB && ( LwFiLmb1def > NrFi ) )
   LwFiLmb1def = NrFi;

  if( LwFiLmb1def == NrFi ) {
   ++LwFiLmb1def;  // all components + the sum computed
   LwFiLmb1[ wFi ] = nval;
   LwFiLmb1.back() = std::accumulate( LwFiLmb1.begin() , --(LwFiLmb1.end()) ,
                                      Fi0_Lmb1() );
   // note that this is the point where the lower bound (if any) is
   // "baked in" the total function value
   if( TrueLB && ( LwFiLmb1.back() < LowerBound.back() ) )
    LwFiLmb1.back() = LowerBound.back();
   }
  else {
   // the total value was already known, but since the value of this
   // component increases, the total value increases by the same amount;
   // note that this can only happen if TrueLB == false, which means that
   // there can be no global lower bound "baked in" the total value
   if( LwFiLmb1def > NrFi )
    LwFiLmb1[ NrFi ] += nval - LwFiLmb1[ wFi ];
   LwFiLmb1[ wFi ] = nval;
   }
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 void update_UpFiLambd( Index wFi , VarValue nval )
 {
  // we assume the previous upper estimate to still be valid, hence if the
  // new upper estimate is >= then the old one nothing needs be done
  if( UpFiLmb[ wFi ] <= nval )
   return;

  if( UpFiLmb[ wFi ] == INFshift )
   ++UpFiLmbdef;

  if( UpFiLmbdef == NrFi ) {
   ++UpFiLmbdef;  // all components + the sum computed
   UpFiLmb[ wFi ] = nval;
   UpFiLmb.back() = std::accumulate( UpFiLmb.begin() , --(UpFiLmb.end()) ,
                                     Fi0_Lmb() );
   // note that this is the point where the lower bound (if any) is
   // "baked in" the total function value
   if( TrueLB && ( UpFiLmb.back() < LowerBound.back() ) )
    UpFiLmb.back() = LowerBound.back();
   }
  else {
   if( UpFiLmbdef > NrFi ) {
    // the total value was already known, but since the value of this
    // component decreases, the total value decreases by the same amount
    UpFiLmb.back() += nval - UpFiLmb[ wFi ];

    // in fact the previous total value might have been == (or close to)
    // the global valid lower bound, so check that it remains >= that
    if( TrueLB && ( UpFiLmb.back() < LowerBound.back() ) )
     UpFiLmb.back() = LowerBound.back();
    }
   UpFiLmb[ wFi ] = nval;
   }
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 void update_LwFiLambd( Index wFi , VarValue nval )
 {
  // we assume the previous lower estimate to still be valid, hence if the
  // new lower estimate is <= then the old one nothing needs be done
  if( LwFiLmb[ wFi ] >= nval )
   return;

  if( LwFiLmb[ wFi ] == -INFshift )
   ++LwFiLmbdef;

  // the value of the global lower bound is in principle "baked in" the total
  // lower estimate of the function value in Lambda: if the contribution of
  // this component grows it may bring the total above the lower bound while
  // previously it was below, so ensure the total is recomputed
  if( TrueLB && ( LwFiLmbdef > NrFi ) )
   LwFiLmbdef = NrFi;

  if( LwFiLmbdef == NrFi ) {
   ++LwFiLmbdef;  // all components + the sum computed
   LwFiLmb[ wFi ] = nval;
   LwFiLmb.back() = std::accumulate( LwFiLmb.begin() , --(LwFiLmb.end()) ,
                                     Fi0_Lmb() );
   // note that this is the point where the lower bound (if any) is
   // "baked in" the total function value
   if( TrueLB && ( LwFiLmb.back() < LowerBound.back() ) )
    LwFiLmb.back() = LowerBound.back();
   }
  else {
   // the total value was already known, but since the value of this
   // component increases, the total value increases by the same amount;
   // note that this can only happen if TrueLB == false, which means that
   // there can be no global lower bound "baked in" the total value
   if( LwFiLmbdef > NrFi )
    LwFiLmb[ NrFi ] += nval - LwFiLmb[ wFi ];
   LwFiLmb[ wFi ] = nval;
   }
  }

/*--------------------------------------------------------------------------*/
 /* Move the current point to Lambda1. The master problem gets it later, see
  * set_master_reference(). */

 void GotoLambda1( void );

/*--------------------------------------------------------------------------*/
 /* Ensure that the linearization errors agree with the current point; the
  * master problem gets the new values later, see set_master_reference().  */

 void GotoLambda( void );

/*--------------------------------------------------------------------------*/
 /* Give the master problem the stability centre and the values of the hard
  * components there and, if with_t == true and t has changed since the last
  * master, also t, so that what depends on both is only written once.
  *
  * GotoLambda1() and GotoLambda() only record in f_ref_due that this has to
  * be done, as nothing needs it before the next master is solved: this is
  * done by FormD_once(), when t is final, or when the main loop ends.
  * Whatever reads the linearization errors, or anything else of the master
  * problem that depends on the stability centre, in between must call this
  * first if f_ref_due == true. */

 void set_master_reference( bool with_t = false );

/*--------------------------------------------------------------------------*/
 /* Ensure that the linearization errors of the component k; if k >= NrFi,
  * do it for all. */

 void ResetAlfa( Index k );

/*--------------------------------------------------------------------------*/
 /* Eliminate outdated items, i.e., these with "large" out-of-base counter. */

 void SimpleBStrat( void );

/*--------------------------------------------------------------------------*/
 /* Whether the vertical items out of base are kept rather than removed for
  * age [see intVrtMng], as the trust region and no stabilization always do
  * (trust_region_radius() is positive in both cases). */

 bool keeps_vertical( void ) const {
  return( ( VrtMng >= 1 ) || ( trust_region_radius() > 0 ) );
  }

/*--------------------------------------------------------------------------*/
 /* The hash of the coefficients g[ 0 .. n - 1 ] of a vertical item of
  * component k, the same for two items that are identical element-wise
  * [see VerticalStats::regenerated]. */

 std::size_t vertical_hash( Index k , const VarValue * g , Index n ) const;

/*--------------------------------------------------------------------------*/
 /* The hash of the coefficients of the vertical linearization in position
  * i of the global pool of component k, as vertical_hash() above. */

 std::size_t vertical_hash( Index k , Index i );

/*--------------------------------------------------------------------------*/
 /// how a vertical item leaves the bundle [see vertical_gone()]

 enum vertical_exit { eVrtRemoved = 0 , eVrtFreed , eVrtDeleted ,
                      eVrtFolded };

/*--------------------------------------------------------------------------*/
 /* Counts the vertical item i, which is leaving the bundle as how says (a
  * folded one is counted with its aggregate), and with intLogVerb >= 1
  * adds to those gone the hash of its coefficients recorded when it has
  * entered the bundle; nothing if i is diagonal or not in the bundle. It
  * is called while i is still in the master problem. */

 void vertical_gone( Index i , vertical_exit how );

/*--------------------------------------------------------------------------*/
 /* Closes the counts of the vertical items for the iteration that has just
  * ended, if any [see VerticalStats]. */

 void close_vertical_iteration( void );

/*--------------------------------------------------------------------------*/
 /* Compute the value of \beta_h for the given component, i.e., which
  * fraction of the total expected decrease is expected from that specific
  * component. */

 double BetaK( Index wFi );

/*--------------------------------------------------------------------------*/
 /* Compute the denominator of the formula of BetaK() selected by bits 5-
  * of intTrgtMng at the current trial point, <= 0 for the uniform one. */

 void compute_BetaK_den( void );

/*--------------------------------------------------------------------------*/
 /* The average seconds of an evaluation of component k [see intIncrOrder],
  * the mean of those of the components at the start of the inner loop if
  * k has none, 1 if no component has one. */

 [[nodiscard]] double incr_cost( Index k ) const;

/*--------------------------------------------------------------------------*/

 void Log1( void );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 void Log2( double ft );

/*--------------------------------------------------------------------------*/

 VarValue eps_fi( VarValue fi , VarValue releps ) const {
  if( fi < 0 ) fi = - fi;
  if( fi < 1 ) fi = 1;
  return( releps * fi );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 VarValue max_error( VarValue fi , VarValue releps ) const {
  return( std::min( eps_fi( fi , releps ) , AbsAcc ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 VarValue max_error( VarValue releps ) const {
  c_VarValue FiL = UpFiLmb[ NrFi ];
  if( ( FiL >= Inf< VarValue >() ) || ( FiL <= - Inf< VarValue >() ) )
   return( Inf< VarValue >() );
  else
   return( max_error( FiL , releps ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 VarValue max_error( void ) const { return( max_error( RelAcc ) ); }

/*--------------------------------------------------------------------------*/

 void compute_NrmZFctr( void );

/*--------------------------------------------------------------------------*/
 /// writes in \p tg the gradient of the 0-th component plus, if \p rows,
 /// one linearization of each hard component
 /** Returns false, leaving \p tg undefined, if \p rows and some hard
  * component has no linearization (no diagonal one if \p diag). With
  * \p diag the linearization of each component is its diagonal one in the
  * bundle with the smallest linearization error, otherwise the first one
  * in its global pool. tg has NumVar entries. */

 bool full_subgradient( std::vector< VarValue > & tg , bool rows ,
                        bool diag );

/*--------------------------------------------------------------------------*/
 /// reads into f_rho0 the rho of the quadratic 0-th component f_qf
 /** f_rho0[ i ] = 2 q_i, q_i the quadratic coefficient of the i-th Variable
  * of f_qf, for a convex f, and - 2 q_i for a concave one, which is
  * minimized as - f; throws std::logic_error if some of them is negative.
  * Called by set_Block() and by every change of the coefficients of f_qf,
  * after which compute() gives them to the master [see
  * MasterProblemBlock::set_zeroth_quadratic()]. */

 void read_zeroth_quadratic( void );

/*--------------------------------------------------------------------------*/
 /// writes in v_qf2global where the Variable of f_qf are in Lambda
 /** Called by process_outstanding_Modification() after Variable have been
  * added to or removed from Lambda, which may move them, before
  * read_zeroth_quadratic() reads their rho; throws std::logic_error if one
  * of them is not in Lambda. */

 void map_zeroth_quadratic( void );

/*--------------------------------------------------------------------------*/
 /// computes the reference value of t [see intTScale]
 /** Called by FormD_once() when every hard component has a diagonal
  * linearization; changes f_t_ref, the effective parameters and, unless
  * f_t_abs, multiplies the t-valued state by the ratio of the new
  * f_t_ref to the old one. */

 void update_t_ref( void );

/*--------------------------------------------------------------------------*/
 /// sets tInit, tMinor, tMaior, tEmpty and tStar from f_t_par and f_t_ref

 void apply_t_scale( void );

/*--------------------------------------------------------------------------*/
 /** Concave functions to be maximised are sneakily turned into convex
  * functions to be minimized inside by changing the sign of function values
  * and linearizations, but they have to be output with the right sign. */

 VarValue rs( const VarValue fv ) {
  return( f_convex ? fv : - fv );
  }

/*--------------------------------------------------------------------------*/
 /// the weight of the k-th component [see v_c05w]

 VarValue cw( Index k ) const { return( v_c05w[ k ] ); }

/*--------------------------------------------------------------------------*/
 /// the linearization coefficients of the k-th component, times its weight
 /** Each calls C05Function::get_linearization_coefficients() of the k-th
  * component with the same arguments and multiplies by cw( k ) what it has
  * written in \p g. */

 template< class... A >
 void lin_coeffs( Index k , VarValue * g , Range r , A... a ) {
  v_c05f[ k ]->get_linearization_coefficients( g , r , a... );
  scale_coeffs( k , g , std::min( r.second ,
                                  v_c05f[ k ]->get_num_active_var() ) ,
                r.first );
  }

 template< class... A >
 void lin_coeffs( Index k , VarValue * g , c_Subset & s , A... a ) {
  v_c05f[ k ]->get_linearization_coefficients( g , s , a... );
  scale_coeffs( k , g , s.size() , 0 );
  }

 void lin_coeffs( Index k , VarValue * g ) {
  v_c05f[ k ]->get_linearization_coefficients( g );
  scale_coeffs( k , g , v_c05f[ k ]->get_num_active_var() , 0 );
  }

 /// multiplies by cw( k ) the entries of g for the indices in [ f , l )
 void scale_coeffs( Index k , VarValue * g , Index l , Index f ) {
  if( const auto w = cw( k ) ; w != 1 )
   for( Index i = f ; i < l ; ++i )
    g[ i - f ] *= w;
  }

/*--------------------------------------------------------------------------*/
 /** Finds the next component to compute in the inner loop, writes is in
  * f_wFi; returns false if there is no other component to compute. */

 bool FindNext( void );

/*--------------------------------------------------------------------------*/
 /** Tells whether component k may be evaluated (again) at this trial point,
  * as FindNext() requires. */

 [[nodiscard]] bool eligible( Index k ) const;

/*--------------------------------------------------------------------------*/
 /** As FindNext(), with the order of intIncrOrder == 1. */

 bool FindNextOrdered( void );

/*--------------------------------------------------------------------------*/
 /// method implementing the short-term t-strategies
 /** The method is called after a SS if inttSPar1 & 1 and after a NS if
  * tSPar1 & 2 and should return a proposed new value for t using only
  * information pertaining to the current iteration (typically, the aggregated
  * subgradient and its linearization error, the newly obtained subgradient and
  * its linearization error). The base class implements four simple heuristics
  * chosen on the basis of the bits 6 and 7 of inttSPar1; see the comments to
  * set_par( inttSPar1 ) and those inside Heuristic1() to Heuristic4() for
  * details. However, the method is virtual so that derived classes can
  * implement new ones, typically using the remaining bits of inttSPar1 (from 8
  * on) to select them. */

 virtual double Heuristic( Index whch );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 double Heuristic1( void );

 double Heuristic2( void );

 double Heuristic3( void );

 double Heuristic4( void );

 double Heuristic5( void );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/** The t proposed at a NS by Kiwiel's proximity control [see bit 11 of
 * inttSPar1]: the minimizer t tau* of the quadratic in the fraction tau of
 * the step with value 0 and slope v* in 0 and value DeltaFi in 1, i.e.,
 * \f[
 *   t \, \tau^* = t \, \frac{ - v^* }{ 2 ( \Delta f - v^* ) } ;
 * \f]
 * t itself if v* is not finite and negative. */

 double KiwielT( void );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/** The heuristics make use of data about the newly obtained aggregate
 * subgradient in the tentative point (G1), such as its linearization error
 * (Alfa1) and its scalar product with the direction (ScPr1). Since this is
 * potentially costly to update, it is done only if "someone is actually
 * looking at it". This is specified by the three methods below, of which
 * BundleSolver gives an implementation based on which bits of inttSPar1
 * are set, i.e., which of its four baisc heuristics are used. However,
 * derived classes may have other heuristics and therefore have other needs,
 * which is why the three methods are virtual. */

 /// true if Alfa1 needs be computed
 virtual bool NeedsAlfa1( void );

 /// true if ScPr1 needs be computed
 virtual bool NeedsScPr1( void );

 /// true if G1 needs be computed
 virtual bool NeedsG1( void );

/*--------------------------------------------------------------------------*/
/*---------------------------- PROTECTED FIELDS  ---------------------------*/
/*--------------------------------------------------------------------------*/

 // algorithmic parameters - - - - - - - - - - - - - - - - - - - - - - - - - -

 int MaxSol;        ///< maximum number of different solutions to report
 Index MaxNrEvls;   ///< maximum total number of function evaluations

 double RelAcc;     ///< relative accuracy for declaring a solution optimal
 double AbsAcc;     ///< absolute accuracy for declaring a solution optimal
 double f_up_cutoff = Inf< double >();    ///< the upper cutoff [see
                                          ///< dblUpCutOff]
 double f_lw_cutoff = - Inf< double >();  ///< the lower cutoff [see
                                          ///< dblLwCutOff]
 double EveryTTm;   ///< periodicity of eEveryTTime events

 Index MaxIter;     ///< maximum number of iterations
 double MaxTime;    ///< maximum time (in seconds) for each call to Solve()

 double NZEps;      ///< parameter for declaring that the norm of z* is "0"

 double tStar;      ///< optimality related parameter: "scaling" of Fi

 double MinNrEvls;  ///< min fraction of components to evaluate at each iter.
 int LogVerb;       ///< "verbosity" of the log
 int EverykIt;      ///< periodicity of eEverykIteration events

 Index BPar1;       ///< parameter for removal of items (B-strategy)
 Index BPar2;       ///< max Bundle size
 Index BPar3;       ///< max number of items fetched from Fi() at each call
 Index BPar4;       ///< min number of items fetched from Fi() at each call
 double BPar5;      ///< control how the actual BPar3 changes over time
 int BPar6;         ///< control how the actual BPar3 changes over time
 int BPar7;         ///< if GBS "plays nice" with other Solver

 double mxIncr;     ///< max increase t parameter
 double mnIncr;     ///< min increase t parameter
 Index MnSSC;       ///< min good iterations to do a SS
 double mxDecr;     ///< max decrease t parameter
 double mnDecr;     ///< min decrease t parameter
 Index MnNSC;       ///< max bad iterations to do a NS

 double m1;         ///< m1 parameter for deciding if a SS/NS
 double m2;         ///< m2 parameter for deciding if a SS/NS
 double m3;         ///< m3 parameters for deciding if a SS/NS

 double tMaior;     ///< max value for t
 double tMinor;     ///< min value for t
 double tInit;      ///< initial value for t

 int tSPar1;        ///< int parameter for long-term t-strategy
 double tSPar2;     ///< double parameter for long-term t-strategy
 double tSPar3;     ///< double parameter for small heuristic t changes
 double tSPar4;     ///< double parameter of the cosine t-heuristic
 double tSPar5;     ///< factor of the gate of Kiwiel's control at a NS
 double tEmpty;     ///< t of the master problem while the bundle is empty

 int DoEasy;        ///< how "easy" components are managed [see intDoEasy]

 char WZNorm;       ///< how to compute the norm of z*

 int FrcLstSS;      /**<  bit 0 = 1: all components must be computed in
                     *               the optimum
                     *    bit 1 = 1: the State is not to be trusted */

 Index TrgtMng;     ///< how targets on components are managed

 MasterProblemBlock::stabilization_type MPStbl;
                    ///< type of stabilization for the master problem

 bool IsMPPrimal;   ///< whether the master problem is solved in its primal
                    ///< form (true) or in its dual one (false)

 int RstAlgPrm;     ///< reset parameter, bit-wise coded

 int MPV2Form;      ///< dual MP storage frame: 0 = displacement, 1 = iterate

 int MPHScaling;    ///< bit-wise hard-component PFB scaling: local / global

 int MaxLevelNR;    ///< max number of consecutive NoiseReduction steps

 std::string EasyCfg;
 ///< filename for the Block[Solver]Config of easy components

 std::string HardCfg;
 ///< filename for the Block[Solver]Config of non-easy components

 std::string MPBSolverCfg;
 ///< filename for the SolverConfig of the Solver to be used in the MPBlock

 std::vector< int > NoEasy;  ///< which components never treat as "easy"

 std::vector< std::string > NoEasyCls;
 ///< the classname() of the components never treated as "easy"

 std::vector< std::string > CmpCfg;  ///< individual Configurations

 std::vector< std::string > v_C05_SPAR_Names;
 ///< string parameters names that are set differently to each C05Function

 std::vector< std::string > v_C05_SPAR_Vals;
 ///< baseline values for different string parameters to each C05Function

 std::vector< std::string > v_C05_EI_SPAR_Names;
 /**< string parameters names that are changed at every iteration and call
  * differently to each C05Function */

 std::vector< std::string > v_C05_EI_SPAR_Vals;
 /**< baseline values for string parameters changed at every iteration and
  * call differently to each C05Function */

 // generic fields- - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

 int Result;        ///< result of the latest call to Solve()

 Index NumVar;      ///< (current) number of variables
 Index NrFi;        ///< number of components of Fi()

 Index SCalls;      ///< number of calls to compute() (the current included)
 Index ParIter;     ///< number of iterations in this call to compute()

 std::vector< bool > IsEasy;
 ///< true if the component k has found to be easy

 Index NrEasy;      ///< number of "easy" component of Fi

 Vec_VarValue Lambda;   ///< the current point

 Vec_VarValue Lambda1;  ///< the tentative point

 Vec_VarValue LmbdBst;  ///< the best point found so far

 bool LHasChgd;       /**< true if Lambda has changed since the latest call
                       * to FiAndGi(): allows repeated calls in the same
                       * Lambda, e.g. with increasing precision */
 bool tHasChgd;       ///< true if t has changed since the last MP

 bool f_ref_due = false;  /**< true if the stability centre, or the values
                           * there, have changed but the master problem has
                           * not been told [see set_master_reference()] */

 char MPchgs;         ///< nonzero if we can prove no cycling will occur
                      /**< MPchgs == 1 means that the conditions for
                       * ensuring that no cycle will occur have been found
  * due to the function value (a SS can be done) or a diagonal linearization (a
  * NS can be done); MPchgs == 2 means that a vertical linearization (cutting
  * off Lambda1) has been found, and this by itself ensures no cycling. */

 Subset whisZ;     /**< the position in the bundle where the "aggregate
                    * subgradient" Z[ k ] of component k is kept in whisZ[ k ];
                    * Inf< Index >() == it is not in the bundle */
 std::vector< bool > Zvalid;  /**< Zvalid[ k ] == true if the item in position
                               * whisZ[ k ] is exactly Z[ k ] as computed by
 * the last master problem. Zvalid[ k ] == true ==> whisZ[ k ] < INF. if
 * Zvalid[ k ] == false and whisZ[ k ] < INF, then Z[ k ] had been previously
 * stored in position whisZ[ k ], but the master problem has been re-solved
 * since and therefore Z[ k ] is no longer current. */

 std::vector< LinearCombination > ZVert;
 /**< ZVert[ k ] holds the pairs ( name in the bundle , coefficient ) of the
  * vertical items in the base of the master that formed Z[ k ], their
  * multipliers divided by the mass of the diagonal ones, as the dual
  * solution has them [see get_dual_solution_hard()]; meaningful only while
  * Zvalid[ k ], an item leaving the bundle leaving it too. */

 std::vector< bool > Zformed;  /**< Zformed[ k ] == true if an aggregate
                                * of component k other than Z[ k ] has been
 * formed since the last master problem, i.e., a vertical one or a single
 * item in the combination kept as it is; like Zvalid[ k ], it means that
 * the aggregate of the iteration is already in the bundle [see
 * BStrategy()]. */

 Subset whisG1;    ///< "representative subgradient" for each component
                   /**< whisG1[ k ] is the first subgradient inserted in the
                    * bundle for component k in the latest call to InnerLoop
 * in which component k has actually been evaluated. This is used as the
 * "representative subgradient" for component k for the computation of the t
 * heuristics, which use information about an "aggregate representative
 * subgradient" obtained by summing all the individual "representative
 * subgradients". NOTE 1: the first subgradient is chosen, rather than the
 *         one with smallest Alfa1k and largest ScPr1k, since either choice
 *         is heuristic and the first one keeps the logic simple (ideally,
 *         "the first should be the best").
 * NOTE 2: "easy" components do not have a "representative subgradient" and
 *         are therefore excluded from the "aggregate representative
 *         subgradient": THIS IS WRONG and probably means that most t
 *         heuristics are unreliable with "easy" components, but the solution
 *         is not obvious so this is it for now.
 * NOTE 3: since not all components may be evaluated during one InnerLoop
 *         (especially in the NS case, but also in the SS one), the
 *         "representative subgradient" for one component may in fact have
 *         been inserted several iterations ago or even be missing in the
 *         (unlikely) case it has been removed in the meantime: this may
 *         not be ideal but there is not much else we can do.
 * NOTE 4: A component k s.t. whisG1[ k ] < InINF && CurrNrEvls[ k ] == 0
 *         has not been compute()-d in the latest InnerLoop and therefore
 *         its contribution to ScPr1 (see below) must be added separately,
 *         as it has not inside InnerLoop(); it gives none to Alfa1. */

 Vec_VarValue G1;  ///< the aggregate "representative subgradient"
 VarValue G1Norm;  ///< norm( G1 , 2 )

 VarValue ScPr1;   ///< ideally, ScalarProduct( dir , G1 )
 VarValue Alfa1;   /**< the sum of the linearization errors in the
                    * stability center Lambda of the representative
                    * subgradients of the components evaluated in the
                    * current iteration. */

 Vec_VarValue LowerBound;  ///< Lower Bound over (each component of) Fi
 VarValue f_global_LB;     ///< an algorithmically discovered global LB

 VarValue f_box_LB = -INFshift;
 ///< the bound of box_lower_bound() at the last master problem, which needs
 ///< no test on z*; - INF if there is none

 std::vector< double > f_encl_g;
 ///< the g of the minorant a + g Lambda <= f that gives the enclosure of
 ///< the minima [see intBoxLB], empty if there is none

 VarValue f_encl_a = 0;  ///< the a of that minorant

 VarValue f_kept_LB = -INFshift;
 ///< the global lower bound of the previous call, moved by the changes of
 ///< the components since then [see FModChg( lo , hi , wFi )]; - INF if
 ///< there is none

 VarValue f_cutoff_LB = -INFshift;
 ///< the cutoff that is the global lower bound of the master, which is a
 ///< bound on f only if f is above it [see global_LB_row()]; -INF if there
 ///< is none

 VarValue f_LB_row = -INFshift;
 ///< the global lower bound last set in the master, translated with the
 ///< stability centre [see global_LB_row()]; -INF if there is none

 bool f_cutoff_LB_off = false;
 ///< true if the master has failed with the cutoff as its global lower
 ///< bound in this call to compute(), which then goes on without it

 bool f_vstar_fresh = false;
 ///< true if vStar.back() is finite and comes from a master solved in this
 ///< iteration for the current function [see dblCutOffGap]

 Index f_mp_fail_its = 0;
 ///< number of iterations, since the last serious step of this call to
 ///< compute(), in which the master has been solved only after deleting
 ///< items [see FormD()]

 Index f_mp_null_its = 0;
 ///< number of iterations in a row, since the last serious step of this
 ///< call to compute(), in which the master has been solved only after
 ///< deleting every item that can be deleted, giving d* = 0 [see FormD()]

 VarValue f_level_Delta = 0;
 ///< expected decrease used by level stabilization

 VarValue f_level_value = INFshift;
 ///< current level target

 VarValue f_level_LB = -INFshift;
 ///< reliable lower bound that last drove f_level_Delta

 bool f_level_reliable_LB = false;
 ///< true once f_level_Delta is driven by a reliable global LB

 bool f_level_initialized = false;
 ///< true after the first level target has been installed

 VarValue f_level_restart_centre = INFshift;
 ///< value of the centre at which a closed but unconfirmed level gap has
 ///< restarted the target, INFshift if none [see level_gap_closed()]

 Index f_level_recoveries = 0;  ///< bounded retries at the current centre
 bool f_level_retry = false;   ///< FormD_once() requests another attempt
 bool f_aggregate_valid = false; ///< fresh, consistent aggregate certificate
 VarValue f_level_target_LB = -INFshift; ///< restartable target-bound memory

 VarValue LStabM;      ///< m_l parameter for level stabilization

 VarValue LStabDlt;    ///< initial exogenous Delta fraction, level stab.

 VarValue LStabIncr;   ///< exogenous Delta increase factor, level stab.

 VarValue LStabSmall;  ///< threshold for a small model error, level stab.

 int CmpAggrSeed;      ///< seed of the assignment to the aggregated components

 int CmpAggrRule;      ///< how the components go to the aggregated ones

 int TDisc;            ///< iterations of the discovery of t [see intTDisc]

 int IntVars;          ///< integer Variable kept integer [see intIntVars]

 int XtrLife;          ///< age that removes an extra item [see intXtrLife]

 int XtrOnNS;          ///< extra items only after a NS [see intXtrOnNS]

 int MPFixQuad;        ///< t out of the quadratic term [see intMPFixQuad]

 int MPAlphaRef;       ///< exact constants every that moves [see
                       ///< intMPAlphaRef]

 int BoxLB;            ///< which bound over the box [see intBoxLB]

 int PoolSep;          ///< separation from the pools [see intPoolSep]

 int TScale;           ///< relative t parameters [see intTScale]

 /// dbltInit, dbltMinor, dbltMaior, dbltEmpty and dbltStar as given
 /** The values set_par() has been given; tInit, tMinor, tMaior, tEmpty
  * and tStar are these times f_t_ref when bit 0 of intTScale is set [see
  * apply_t_scale()], and these otherwise. */
 std::array< double , 5 > f_t_par{};

 double f_t_ref = 1;       ///< the reference value of t [see intTScale]
 bool f_t_ref_due = true;  ///< f_t_ref to be computed at the next master
 bool f_t_abs = false;     ///< t is absolute: f_t_ref only sets the bounds
 double f_t_ss_max = 0;    ///< largest t of a serious step in this call

 bool LastNS;          ///< whether the last step was a null step

 /// which Variable of the C05Function are integer, empty if none is
 std::vector< bool > f_int_var;

 bool f_int_centre = false;  ///< with integer Variable, there is a centre
 bool f_int_cp = false;      ///< ... the last master was not stabilized
 VarValue f_int_model = 0;   ///< ... the model value at the trial point
 bool f_int_partial = false; ///< ... a NS needs not every component
 std::vector< VarValue > f_int_mdl;  ///< ... the master value of each
 VarValue f_int_cuteps = 0;  ///< ... how much a cut is violated at least
 VarValue f_int_c0 = 0;      ///< ... the constant of the 0-th component
 double f_int_tfull = 0;     ///< ... the t from which on nothing is cut
 Index f_int_nnb = 0;        ///< ... the number of the non-binary ones
 bool f_int_nofull = false;  ///< ... the stabilization stays [see above]
 std::vector< bool > f_int_bin;  ///< ... which are binary
 bool f_int_lbranch = false; ///< ... the binary ones have local branching
 bool f_int_level = false;   ///< ... the master is the level one
 VarValue f_int_vlev = 0;    ///< ... the current level
 VarValue f_int_vup_lev = 0; ///< ... the upper bound when it was set
 bool f_int_lev_empty = false;  ///< ... the last level set was empty
 Index f_int_nb = 0;         ///< ... the number of the binary ones
 double f_int_frac = 0;      ///< ... the fraction of the region
 Index f_int_nenl = 0;       ///< ... the enlargements done of the region

 /// with integer Variable, the master is not stabilized: after a
 /// cutting-plane step that has not improved the centre the method stays
 /// so until it does, as the trust region is only reduced after a SS
 bool f_int_global = false;

 bool f_tdisc_done = false;  ///< the discovery of t is over in this call

 std::vector< double > v_tdisc;  ///< the t * ( 1 + lambda ) seen so far

 double CmpAggr;       ///< share of the components each aggregated one holds

 double IncrCost;      ///< deferral of null steps [see dblIncrCost]

 double IncrPred;      ///< weight of the predicted error [see dblIncrPred]

 int IncrOrder;        ///< order of the evaluation [see intIncrOrder]
 int VrtMng;           ///< life of the vertical items [see intVrtMng]
 int MPSupports;       ///< rows of the master on the supports [see
                       ///< intMPSupports]

 bool f_lmb1_scaled = false;  ///< Lambda1 is along a step scaled by
                              ///< FormLambda1(), not the point of the master

 bool f_lw1_model = false;  ///< LwFiLmb1 is the model at Lambda1 [see
                            ///< SetupFiEstimate()]

 bool f_lw_model = false;   ///< LwFiLmb was so when it became LwFiLmb

 VarValue f_est_next = - Inf< VarValue >();
                       ///< the bound below of the estimate of the optimal
                       ///< value given for the next compute(), - INF if
                       ///< none [see set_value_estimate()]

 VarValue f_est_LB = - Inf< VarValue >();
                       ///< the bound below of the estimate of the optimal
                       ///< value given for this compute(), - INFshift if
                       ///< none [see set_value_estimate()]

 VarValue f_est_LB_in = - Inf< VarValue >();
                       ///< the largest f_est_LB that has been the global
                       ///< lower bound of the master since the start of
                       ///< this compute(), - INFshift if none [see
                       ///< forget_global_LB()]

 std::vector< double > v_incr_err;   ///< r_k [see dblIncrPred], < 0 if none

 std::vector< double > v_incr_cost;  ///< c_k [see intIncrOrder], < 0 if none

 std::vector< Index > v_incr_last;  ///< inner loop of the last evaluation

 Index f_incr_loop = 0;     ///< number of inner loops started

 double f_incr_rem = 0;     ///< sum of r_k not yet evaluated, known r_k

 Index f_incr_unk = 0;      ///< components not yet evaluated, unknown r_k

 double f_incr_mean = -1;   ///< mean of the known r_k at the loop start

 double f_incr_cmean = -1;  ///< mean of the known c_k at the loop start

 double f_incr_lsum = 0;    ///< sum of the ratios measured in this loop

 Index f_incr_ln = 0;       ///< number of the ratios measured in this loop

 double f_beta_den = 0;     ///< denominator of BetaK(), <= 0 if uniform

 double IntRad;      ///< radius of the local branching [see dblIntRad]
 double IntFeasTol;  ///< integrality tolerance [see dblIntFeasTol]
 double MPXRefTol;   ///< lazy reference of the master [see dblMPXRefTol]
 double PoolSepTol;  ///< share of the margin [see dblPoolSepTol]
 double RecMPThr;    ///< threshold of the recovery master [see dblRecMPThr]
 double CutOffGap;   ///< margin of a cutoff [see dblCutOffGap]
 double MPAcc;       ///< error of the master problem [see dblMPAcc]

 std::unordered_map< const ThinComputeInterface * , double > f_own_time;
 ///< the time limits to be given back [see restore_time_limits()]

 const Solver * f_MPS = nullptr;
 ///< the Solver that set_master_accuracy() has last set the accuracies of

 bool f_MPS_cut = false;  ///< if it has a cutoff [see solve_master_problem()]

 double f_MPS_abs_given = 0;  ///< its dblAbsAcc as it was given to it

 double f_MPS_abs = 0;        ///< the same after set_master_accuracy()

 double f_MPS_fea_given = 0;  ///< its dblFAccSol as it was given to it

 double f_MPS_fea = 0;        ///< the same after set_master_accuracy()

 double f_MP_feas = 1;
 ///< what the feasibility tolerance is multiplied by [see tighten_master()]

 bool f_MP_fault = false;
 ///< the last step that was not decided was so due to the Master Problem

 double f_MP_abs = Inf< double >();
 ///< the error that the last master problem was allowed, or what it has to be
 ///< tightened to: the largest dblAbsAcc for the next one if stop_has_gap()
 ///< or if smaller than what dblMPAcc says [see set_master_accuracy()]

 double f_MP_prev = Inf< double >();
 ///< the error of the master problem when tighten_master() was last called

 double f_MP_least = 0;
 ///< an error that the Solver of the master problem cannot go below

 double f_MP_tol = 0;  ///< the error allowed by master_inexact()

 VarValue f_model_top = -INFshift;
 ///< the value of the model when it last rose in this call to compute()

 Index f_model_flat = 0;
 ///< iterations since the value of the model last rose [see UpdtCntrs()]

 double f_mp_viol = 0;
 ///< the value of the model at Lambda1 minus the one that the solution of
 ///< the master problem says (and minus f_mp_gap in the dual form), if
 ///< positive [see master_inexact()]

 double f_mp_gap = 0;  ///< the gap of the Solver of the master problem

 double f_z_err = 0;
 ///< a bound on the distance, in the norm of intWZNorm, of z* from the
 ///< aggregate of the optimal solution of the primal proximal master
 ///< problem, which the gap of its Solver gives [see IsOptimal()]; 0 in the
 ///< other cases, where nothing of this is taken into account

 double f_t_step = 0;  ///< the t that DST is computed with [see t_ratio()]

 bool f_insrtd = false;
 ///< something has entered the bundle at the current trial point

 /// no accuracy is ever asked to be below what double precision allows
 static constexpr double kMinMPAcc = 1e-12;

 /// the largest fraction of Delta* left to the Master Problem [see mp_share()]
 static constexpr double kMaxMPAcc = 0.9;

 /// with integer Variable, how many times the accuracy the stabilized master
 /// is asked to be below the centre [see integer_master()]
 static constexpr double kIntCutFrac = 1 + 1e-3;

 double f_ev_ema = -1;  ///< average seconds of an evaluation of a component

 long f_pool_rows = 0;  ///< rows recovered from the pools in compute()

 long f_pool_nss = 0;   ///< null steps decided by the pools in compute()

 VerticalStats f_vrt;   ///< the vertical items in compute()
                        ///< [see get_vertical_stats()]

 std::unordered_map< std::size_t , long > f_vrt_gone;
 ///< the hashes of the coefficients of the vertical items that have left
 ///< the bundle in compute(), each with how many of them no new item has
 ///< matched yet, with intLogVerb >= 1 [see VerticalStats::regenerated]

 std::vector< std::size_t > f_vrt_hash;
 ///< the hash of the coefficients of the item of each name, 0 for a
 ///< diagonal one, with intLogVerb >= 1 [see vertical_gone()]

 std::vector< char > f_vrt_full;  ///< the components found full

 long f_vrt_run = 0;       ///< the current run of iterations without a move
 long f_vrt_run_rows = 0;  ///< the new items of its iterations
 long f_vrt_run_vert = 0;  ///< of which vertical
 long f_vrt_it_rows = 0;   ///< the new items of the current iteration
 long f_vrt_it_vert = 0;   ///< of which vertical
 bool f_vrt_moved = false;  ///< the current iteration has moved the centre
 Index f_vrt_iter = 0;     ///< ParIter at the last close_vertical_iteration()

 bool f_pool_insrtd = false;  ///< rows recovered at the current trial point

 bool f_pool_ns = false;  ///< null step decided by the pools, no oracle

 std::vector< double > f_pool_g;  ///< coefficients of a row of a pool

 double f_mp_ema = -1;  ///< average seconds of a master problem

 /// the Observer through which the sums of components speak to this solver
 /** A \ref C05SumFunction reports what happens to it to its Observer, and the
  * sums this solver builds out of the components have no Block of their own:
  * this is the Observer they are given, and all it does is to put what they
  * say in the queue where the Modification coming from the Block are put. */

 class GroupObserver : public Observer
 {
  public:

  explicit GroupObserver( BundleSolver * slvr ) : f_slvr( slvr ) {}

  [[nodiscard]] Block * get_Block( void ) const override {
   return( f_slvr->f_Block );
   }

  [[nodiscard]] bool anyone_there( void ) const override { return( true ); }

  void add_Modification( sp_Mod mod , ChnlName chnl = 0 ) override {
   f_slvr->Solver::add_Modification( mod );
   }

  ChnlName open_channel( ChnlName chnl = 0 ,
                         GroupModification * gmpmod = nullptr ) override {
   return( 0 );
   }

  void close_channel( ChnlName chnl , bool force = false ) override {}

  void set_default_channel( ChnlName chnl = 0 ) override {}

  private:

  BundleSolver * f_slvr;   ///< the solver the sums speak to

  };  // end( class( GroupObserver ) )

 GroupObserver f_grp_obs{ this };
 ///< what the sums of components report to [see GroupObserver]

 std::vector< std::unique_ptr< C05SumFunction > > v_groups;
 ///< the aggregated components, if any, which v_c05f points to

 std::unordered_map< const Function * , Index > f_member2cmp;
 ///< the component of v_c05f each member of an aggregated one is in

 VarValue t;           ///< the (tremendous) t parameter

 bool f_easy_first_MP = true;  ///< no master solved since the easy changed
 /**< true until a master problem has been solved since the master was
  * created or the easy components last changed [see easy_says_it()] */
 VarValue Prevt;       ///< what t were before being changed for funny reasons
 /**< the value of t before an empty bundle changed it [see dbltEmpty],
  * NaNshift if t has not been changed so (t may be INFshift [see
  * dbltMaior]); FormD() restores it as soon as
  * the bundle is not empty, or within the same call when the master solved
  * with that t is empty or unbounded as an answer of the easy components,
  * or fails with no item left to remove */
 bool f_items_lost = false;  ///< Modification have removed items from the
                             ///< bundle since the value at the stability
                             ///< centre was last known [see FormD()]
 bool f_tr_open = false;  ///< the last master was solved without the trust
                          ///< region, whose radius is still t [see FormD()]
 VarValue f_tr_t0 = 0;    ///< the radius of the trust region before the MP
                          ///< looked for the domain [see FormD()], 0 if not

 VarValue Sigma;       ///< Sigma*: convex combination of the Alfa's
 VarValue DSTS;        /**< D*_{t*}( -z* ), the other part of the dual
                        * objective */
 Vec_VarValue vStar;   ///< v*, the predicted improvement

 VarValue DeltaFi;     ///< FiLambda - FiLambda1
 VarValue EpsU;        ///< precision required by the long-term t-strategy

 Index CSSCntr;        ///< counter of consecutive SS

 Index CNSCntr;        ///< counter of consecutive NS

 Index LevelNRCntr;    ///< counter of consecutive level NR steps

 VarValue NRtMax;      ///< largest t set by a NR since the last SS

 Index LevelStagCntr;  ///< persistent counter of tiny pure-level steps

 Subset vBPar2;        ///< size of the global pools of each component

 std::priority_queue< Index , std::vector< Index > ,
                      std::greater< Index > > FreList;
 ///< list of free positions in the bundle
 /**< FreList is the priority queue of free positions in the bundle, where
  * the position with higher priority is that with smaller name. This is why
  * the comparison parameter has to be explicitly set to std::greater< Index >,
  * since a priority queue with the default std::less< Index > spits out the
  * element with larger value. */

 /** NrItems[ k ] contains the number of items in the bundle (master problem)
  * for component k. If ( BPar7 & 3 ) < 3, this number may be strictly less
  * than the number of linearizations in the global pool of component k, since
  * removals from the bundle do not imply removals from the global pool
  */

 Subset NrItems;  ///< number of items in the bundle for each component

 /** FictLB[ k ] tracks whether a *fictitious* model lower bound is
  * currently installed on hard component k inside MasterProblemBlock,
  * to keep the dual master feasible while k's bundle is transiently
  * empty and k has no genuine individual lower bound. Set when k is
  * empty, cleared as soon as it receives a real cut. Only meaningful
  * when MasterPB != nullptr; sized NrFi. */

 std::vector< bool > FictLB;

 bool f_defer_cuts = false;  ///< whether removals from the master wait
			     ///< [see remove_deferred_cuts()]

 std::vector< std::vector< int > > v_deferred_cuts;
 ///< the names of the cuts waiting for removal
 ///< from the master, per component

 /** FrFItem[ k ] contains the index of the first position in the global
  * pool of component k where BundleSolver can put a new
  * linearization when the corresponding item is added to the bundle
  * (master problem). Note that whether a position is suitable to this
  * depends on BPar2: if ( BPar7 & 3 == 0 ), then the position must be
  * completely empty (InvItemVcblr[ k ][ i ] == INF), while if
  * ( BPar7 & 3 != 0 ) then another linearization can be in that position
  * already provided that there is no corresponding item in the bundle
  * (vBPar2[ k ] <= InvItemVcblr[ k ][ i ] < INF). */

 Subset FrFItem;  ///< the first free item in each global pool

 /** MaxItem[ k ] contains 1 + the maximum index of a position in the
  * global pool of component k where a linearization is stored; if MaxItem[ k ]
  * == 0, then the global pool is empty. Note that this ignores the fact that a
  * position in the global pool corresponds or not to an item in the bundle:
  * all linearizations count. As a consequence it must always be MaxItem[ k ]
  * >= FrFItem[ k ]. */

 Subset MaxItem;  ///< the first unused item in each global pool

 /** Vocabulary of items: ItemVcblr[ i ].first is the component name
  * and ItemVcblr[ i ].second is the name in the global pool of that component
  * for item in position i of the bundle (master problem). ItemVcblr[ i
  * ].second == INF means that position i in the bundle is not used. */

 std::vector< std::pair< Index , Index > > ItemVcblr;

 /** Inverse vocabulary of items. InvItemVcblr[ k ] is a Subset of size
  * vBPar2[ k ] and describes the global pool of component k. With p =
  * InvItemVcblr[ k ][ i ], if p < vBPar2[ NrFi ], then the linearization with
  * name i in the global pool of h is in the bundle at position p. If p == INF,
  * then there is no linearization with name i in the global pool of k. If
  * vBPar2[ NrFi ] <= p < INF, then there is a linearization with name i in the
  * global pool of h, but it is not in the bundle.
  *
  * NOTE: THE GLOBAL POOL OF SOME C05Function CAN BE LARGER THAN vBPar2[ k ],
  * BUT ALL ELEMENTS WITH NAME LARGER THAN vBPar2[ k ] ARE NEVER USED OR
  * CHANGED BY BundleSolver. */

 std::vector< Subset > InvItemVcblr;

 /// the change of the linear part of each component, not yet given to the
 /// master
 /** A C05FunctionModLin says that the linear part of a component has changed
  * by a given delta, which moves every linearization of it by that same
  * delta and leaves the constants where they are. The deltas that reach the
  * solver between two solves of the master are summed here, one dense vector
  * per component, and handed to MasterProblemBlock::shift_cuts() once; an
  * empty vector means that the component has nothing pending. */

 std::vector< std::vector< double > > v_lin_shift;

 /** Highest global slot index occupied in ItemVcblr plus one, i.e. the
  * current upper bound of valid global names. Always in
  * [0, ItemVcblr.size()]; bumped by add_to_global_pool() and trimmed
  * by remove_from_global_pool(). */

 Index f_max_name{ 0 };

  /** Out-Of-Base counters: if OOBase[ i ]
   * = Inf< SIndex >() then there is no item in position i of the bundle = k >
   * 0 means that the item in position i is out of base since k
   *   iterations
   * = 0 means in the current base but potentially removable = a *finite*
   * negative value - k means not removable for the next k
   *   iterations: note that some items in base may be such
   * = - Inf< SIndex >() means unremovable */

 Vec_SIndex OOBase;

 /// whether each item of the bundle was fetched beyond the first one of its
 /// component at an evaluation [see intXtrLife]
 std::vector< char > Xtra;

 bool TrueLB;         /**< true if LowerBound is a "true" lower bound rather
                       * than a "conditional" one */
 bool SSDone;         ///< true if the last step was a SS

 Index f_wFi;         ///< which component was evaluated last

 Subset FiStatus;     ///< status of last computation of each component

 std::vector< C05Function * > v_c05f;
 ///< the vector of (pointers to) the components of the sum function

 std::unordered_map< Function * , Index > m_c05f_index;
 ///< the position of each Function in v_c05f, the first one if repeated,
 ///< rebuilt when it is found stale [see get_index_of_component()]

 std::vector< VarValue > v_c05w;
 ///< the weight of each component, that of the Objective of its sub-Block
 ///< [see Block::set_objective_weight()], by which its values, bounds,
 ///< Lipschitz constant and linearizations are multiplied, and the cutoffs
 ///< given to it divided [see cw() and lin_coeffs()]

 LinearFunction * f_lf;  ///< the 0-th component of the sum function

 /* The 0-th component may also be a separable quadratic one,
  * b . lambda + ( 1 / 2 ) sum_j rho_j lambda_j^2, which is what a regularised
  * risk has in front of the sum: f_qf is then the DQuadFunction it is written
  * as and f_rho0 the rho, f_lf being nullptr; with a concave f, which is
  * maximized by minimizing - f, f_rho0 is the rho of - f, i.e., the
  * DQuadFunction has the coefficients - rho / 2 <= 0. The master carries
  * it, in its stabilization if it is the proximal one and as it is under
  * the trust region and with none [see
  * MasterProblemBlock::set_zeroth_quadratic()], so the only thing that
  * changes here is that the gradient of the component is no longer
  * constant, being b + rho * lambda, and that a change of the coefficients
  * or of the Variable of f_qf changes f_rho0 and v_qf2global [see
  * read_zeroth_quadratic() and map_zeroth_quadratic()]. Coefficients are
  * allowed to be zero, and the component need not span the whole Lambda:
  * v_qf2global maps the position of each of its Variable, in the order the
  * DQuadFunction keeps them, to the index of that Variable in LamVcblr. */

 DQuadFunction * f_qf = nullptr;  ///< the quadratic 0-th component, if any
 std::vector< double > f_rho0;    ///< its quadratic coefficients
 std::vector< Index > v_qf2global;  ///< where its Variable sit in Lambda

 bool f_convex;          ///< true if all objectives are convex

 MasterProblemBlock * MasterPB;  ///< the Master Problem Block

 std::unique_ptr< MasterProblemBlockSolution > f_easy_primal;
 ///< primal solution of the easy components at the last Master Problem

 std::unique_ptr< MasterProblemBlockSolution > f_easy_eval_primal;
 ///< that of the master problem which gave the point evaluated last
 /**< Kept only while a handler of eEverykIteration or eBeforeTermination
  * is there, which run after the master problem that gives the next
  * point: f_easy_primal is swapped into it when the master problem after
  * the one of the point evaluated is solved [see easy_now()]. */

 unsigned long f_easy_nsol = 0;       ///< the solves of the master so far
 unsigned long f_easy_eval_nsol = 0;  ///< which one f_easy_eval_primal is
 unsigned long f_easy_at_eval = 0;    ///< which one gave the point, or 0
 bool f_lmb1_master = false;          ///< Lambda1 is the point of the master

 /// the point evaluated last: 0 none, 1 Lambda1, 2 Lambda
 /** What an event handler gets as the current iteration [see
  * get_var_solution() and get_var_value()]: the trial point Lambda1, or
  * the stability centre Lambda evaluated again; none at the start of
  * compute() and while a trial point is formed and not evaluated. */
 unsigned char f_eval_at = 0;
 double f_eval_value = 0;             ///< the upper estimate at that point

 std::unique_ptr< MasterProblemBlockSolution > f_easy_dual;
 ///< the dual one, if it is kept [see intDoEasy]

 std::unique_ptr< MasterProblemBlockSolution > f_easy_eval_dual;
 ///< the dual one of f_easy_eval_primal, swapped with it

 /// the dual solution of the hard components that a master problem gives
 /** For each component, the combination of the linearizations in its
  * global pool that get_dual_solution_hard() would give, whether it could
  * (ok), and the generation of each of these positions of the pool [see
  * pool_changed()], which tells whether the linearization there is still
  * the one of the combination. */
 struct HardComb {
  std::vector< LinearCombination > lc;         ///< the combinations
  std::vector< std::vector< unsigned long > > gen;  ///< the generations
  std::vector< bool > ok;                      ///< whether each is there
  };

 std::unique_ptr< HardComb > f_hard_last;  ///< that of the last master
 std::unique_ptr< HardComb > f_hard_eval;  ///< that of the point evaluated
 ///< kept as f_easy_eval_primal, only while a handler of eEverykIteration
 ///< or eBeforeTermination is there [see hard_now()]

 unsigned long f_hard_eval_nsol = 0;  ///< which master f_hard_eval is of
 unsigned long f_hard_at_eval = 0;    ///< which master gave the point, or 0
 bool f_lmb1_from_master = false;     ///< Lambda1 comes from the master
 const HardComb * f_hard_comb_now = nullptr;  ///< what hard_now() found

 /// how many times each position of each global pool has been written
 std::vector< std::vector< unsigned long > > f_pool_gen;

 std::vector< ColVariable * > LamVcblr;  ///< map Lambda -> ColVariable

 // per-component local->global Lambda index map for sparse Lambda mode.
 // v_local2global[ h ] has size get_num_active_var() + 1 for v_c05f[ h ];
 // entries [ 0 .. loc_NV - 1 ] are the indices in LamVcblr of h's active
 // Variables in the order get_linearization_coefficients writes them, and
 // the last slot is Inf< Index >() so v_local2global[ h ].data() is a
 // ready-to-use Inf-terminated SGBse for the gather logic. Empty
 // (size 0) when f_sparse_lambda is false (dense path).
 //
 // Owned by BundleSolver (not by the C05Function), in line
 // with the policy that Solver-specific bookkeeping never leaks into
 // the Function interface.
 std::vector< std::vector< Index > > v_local2global;

 mutable std::vector< std::vector< Index > > v_local2master;
                       ///< the map of each component [see local2master()]
 mutable std::vector< bool > v_l2m_ok;
                       ///< whether that of component k is up to date

 // true iff at least one v_c05f[ h ] (or f_lf) exposes a strict subset
 // of LamVcblr as its active variables (or the same set in a different
 // order). Auto-detected in two places: at set_Block, by comparing per-
 // component active sets against the union LamVcblr; and at runtime in
 // process_outstanding_Modification's 4th loop, where a naked
 // FunctionModVars* (i.e. one that did NOT arrive as a lockstep
 // GroupModification covering all components) promotes a dense Solver
 // to sparse on the spot (materialising identity local-to-global maps
 // in v_local2global[ * ] and rebuilding Lambda2Idx / v_ref_count from
 // the dense invariant) before the sparse handlers below process the
 // Mod. When false, every gather site falls back to the dense
 // "all components see the same Lambda" code path.
 bool f_sparse_lambda = false;

 // pointer -> global Lambda index map, the inverse of LamVcblr. Kept live
 // (and incrementally maintained) only when f_sparse_lambda == true;
 // used to resolve ColVariable * coming from a FunctionModVars* against
 // the global Lambda index space when v_c05f[ h ] is sparse (i.e. when
 // the dense invariant "all components have identical active vars in
 // the same order" does not hold and the Mod's first()/range()/subset()
 // entries cannot be interpreted globally). In dense mode this map is
 // cleared after set_Block to save memory.
 std::unordered_map< ColVariable * , Index > Lambda2Idx;

 // per-LamVcblr-slot refcount: v_ref_count[ i ] is the number of
 // v_c05f (+ f_lf if any) that have LamVcblr[ i ] as an active
 // variable. Built in set_Block alongside LamVcblr; decremented by the
 // sparse FunctionModVarsRngd / FunctionModVarsSbst handlers, and when
 // it reaches 0 the slot is queued for global removal: at the end of
 // the 4th Modification loop we compact LamVcblr / Lambda / Lambda2Idx
 // / v_local2global[ * ] and call MasterPB->remove_vars to reclaim the
 // master row. Kept live only when f_sparse_lambda == true.
 std::vector< Index > v_ref_count;

 VarValue UpTrgt;        ///< upper target
 VarValue LwTrgt;        ///< lower target

 VarValue UpFiBest;      ///< Fi best value vector

 Vec_VarValue UpRifFi;   /** The value of Fi[ k ]() where the zero of the
                          * translated Cutting Plane models are fixed */
 bool RifeqFi;           ///< true if UpRifFi == UpFiLmb
 bool f_linear_part_set = false;
 ///< guard that allows the constant linear gradient of f_lf to be handed
 /// to MasterPB exactly once during a solver instance lifetime: f_lf is
 /// the affine "0-th" component of the original sum-function and its
 /// LinearFunction coefficients are problem data, hence invariant across
 /// successive calls to compute()
 bool CmptdinL;          ///< true if all components are "current"
                         /**< true if the last point in which all non-easy
                          * components have been compute()-d is the current
                          * point Lambda. */

 /// true while reevaluate_centre() computes the centre
 bool f_reeval = false;

 Vec_VarValue UpFiLmb1;  ///< upper function values at Lambda1
 Vec_VarValue LwFiLmb1;  ///< lower function values at Lambda1
 Index UpFiLmb1def;      ///< how many entries of UpFiLmb1 are < INF
 Index LwFiLmb1def;      ///< how many entries of LwFiLmb1 are > -INF

 Vec_VarValue UpFiLmb;   ///< upper function value vector at Lambda
 Vec_VarValue LwFiLmb;   ///< lower function value vector at Lambda
 Index UpFiLmbdef;       ///< how many entries of UpFiLmb are < INF
 Index LwFiLmbdef;       ///< how many entries of LwFiLmb are > -INF

 VarValue Fi0Lmb;        ///< value of the linear 0-th component in Lambda
 VarValue Fi0Lmb1;       ///< value of the linear 0-th component in Lambda1

 std::vector< MasterProblemBlock::LinearRow > v_lc_A;
                         ///< the linear Constraint of the Block, as rows on
                         ///< the positions of their ColVariable in LamVcblr
 Vec_VarValue v_lc_l;    ///< their lower sides, the constant term out
 Vec_VarValue v_lc_u;    ///< and their upper ones
 std::unordered_set< const Function * > f_lc_fun;
                         ///< their LinearFunction [see
                         ///< process_outstanding_Modification()]

 bool f_host = false;    ///< whether the master hosts the Block [see
                         ///< host_Block()]
 std::vector< ColVariable * > v_host_x;
                         ///< the ColVariable the master has the hosted
                         ///< Block bound with, empty if none

 bool f_lc_lmb_ok = true;   ///< whether Lambda satisfies the v_lc_A
 bool f_lc_lmb1_ok = true;  ///< whether Lambda1 does

 Subset CurrNrEvls;      /**< how many times compute() has been called for
                          * each component in the current iteration */

 double DST;             ///< D_{t~}( z* ), used to compute the crucial
                         ///< Delta* = DST + Sigma*, t~ the step scale
                         ///< [see MasterProblemBlock::get_step_scale()]
 double NrmD;            ///< Euclidean norm of the current direction d*
 double NrmDInf;         ///< infinity norm of the current direction d*
 double NrmZ;            ///< some norm of the aggregated subgradient z*
 double NrmZ2;           ///< Euclidean norm of z*, read by the t heuristics
 double NrmZFctr;        ///< scaling factor to declare NrmZ "small"

 // fields for events - - - - - - - - - - - - - - - - - - - - - - - - - - - -

 std::chrono::time_point< std::chrono::system_clock > c_start;
 ///< starting instant of last call to compute()

/*--------------------------------------------------------------------------*/
/*--------------------- PRIVATE PART OF THE CLASS --------------------------*/
/*--------------------------------------------------------------------------*/

 private:

/*--------------------------------------------------------------------------*/
/*-------------------------- PRIVATE METHODS -------------------------------*/
/*--------------------------------------------------------------------------*/

 void CreateMPB( void );

 void DeleteMPB( void );

/*--------------------------------------------------------------------------*/

 /// the box of var: the bounds of its type [see ColVariable::get_lb() and
 /// ColVariable::get_ub()] intersected with those of its OneVarConstraint
 static std::pair< double , double >
 effective_bounds( const ColVariable * var );

 /// effective_bounds() of LamVcblr[ i ], from a copy made for all of them
 /** The box of the Variable changes only by the Modification, hence the
  * copy is made at the first call after these have been processed [see
  * process_outstanding_Modification()], or after set_Block(). */

 const std::pair< double , double > & box_of( Index i ) const;

 mutable std::vector< std::pair< double , double > > f_box;
 ///< the copy of the box [see box_of()]
 mutable bool f_box_ok = false;  ///< whether f_box is valid

/*--------------------------------------------------------------------------*/

 void InitMPB( void );

/*--------------------------------------------------------------------------*/

 /// the item to be replaced in a full bundle of component wFi
 /** If all the items of component wFi are in base or not removable, they
  * are replaced by their aggregate, which the C05Function stores in its
  * global pool and the master gets back from there [see add_to_bundle()],
  * as a new item is: the combination of the items of the base given by
  * MasterProblemBlock::get_aggregate_combination(), i.e., the diagonal
  * ones with their multipliers divided by their sum
  * \f$ \lambda - \gamma_k \f$ (the vertical ones of the base stay in the
  * bundle), or the vertical ones divided by theirs if there is no diagonal
  * one, as with \f$ \lambda = 0 \f$. Returns the item to be replaced, InINF
  * if there is none. */

 Index BStrategy( Index wFi );

/*--------------------------------------------------------------------------*/

 Index FindAPlace( Index wFi );

/*--------------------------------------------------------------------------*/

 void UpdateHeuristicInfo( void );

/*--------------------------------------------------------------------------*/

 void guts_of_destructor( void );

/*--------------------------------------------------------------------------*/

 void ReSetAlg( unsigned char RstLvl = 0 );

 /* Resets the internal state of the Bundle algorithm. Since several
    different things can be reset independently, RstLvl is coded bit-wise:

    - bit 0: if 0, all the algorithmic parameters are reset to the default
      values read by the stream/set by SetPar(), while if 1 they are left
      untouched;

    - bit 1: if 0 the current point is reset to the all-0 vector, while if
      1 it is set to the value currently in the active Variable of the
      C05Function.

    The other bits of intRstAlg are not used here. */

/*--------------------------------------------------------------------------*/

 void Delete( Index i , bool ModDelete = false );

/*--------------------------------------------------------------------------*/

 void UpdtaBP3( void );

/*--------------------------------------------------------------------------*/

 /// a lower bound on f valid whatever z* is, or - INF if there is none
 /** At the trial point \f$ y^* \f$ of the last master problem, the model is
  * \f$ f( \bar\Lambda ) + v^* \f$, and the master gives a subgradient
  * \f$ s \f$ of the model plus the indicator of the box of the variables;
  * hence, by the Hölder inequality,
  * \f[
  *   \min f \geq f( \bar\Lambda ) + v^* - \sum_i | s_i |
  *   \max\{ u_i - y^*_i , y^*_i - l_i \}
  * \f]
  * which is finite if every \f$ i \f$ with \f$ s_i \neq 0 \f$ has finite
  * bounds \f$ [ l_i , u_i ] \f$. This is the bound of intBoxLB = 0; 1 and
  * 2 take the minimum by sign of the aggregate of the rows only, over the
  * box or over an enclosure of the minima [see intBoxLB], and 2 updates
  * the minorant that gives the latter. Only the proximal and the trust
  * region masters are covered; the level and doubly stabilized ones have
  * their own bounds, and so has the integer master. */

 VarValue box_lower_bound( void );

 /// the cutoff on the value of a point, in the minimization the solver does
 /** A point whose value is at most this is at least as good as asked [see
  * dblUpCutOff and dblLwCutOff]; - INF if there is none. */

 VarValue cutoff_point( void ) const {
  return( f_convex ? f_lw_cutoff : - f_up_cutoff );
  }

 /// the cutoff on the global lower bound, in the minimization the solver does
 /** A certified global lower bound at least this proves that no point can be
  * as good as asked [see dblUpCutOff and dblLwCutOff]; INF if there is
  * none. */

 VarValue cutoff_bound( void ) const {
  return( f_convex ? f_up_cutoff : - f_lw_cutoff );
  }

 /// true if the cutoff of the stability centre has a margin
 /** That is, if dblCutOffGap is finite, there is a cutoff on the value of
  * a point, no integer Variable and neither level nor doubly stabilized
  * master problem [see dblCutOffGap]. */

 bool gap_cutoff( void ) const {
  return( ( CutOffGap < INFshift ) && ( cutoff_point() > - INFshift ) &&
          f_int_var.empty() &&
          ( MPStbl != MasterProblemBlock::kLevel ) &&
          ( MPStbl != MasterProblemBlock::kDoublyStabilized ) );
  }

 /// the distance of the stability centre to the optimum of dblCutOffGap
 /** The smaller of the improvement \f$ - v^* \f$ the last master
  * predicts, if fresh [see f_vstar_fresh], and of the gap between the
  * value at the stability centre and the global lower bound, if any; INF
  * if neither is there. */

 VarValue cutoff_gap_distance( void ) const {
  VarValue D = f_vstar_fresh ? - vStar.back() : INFshift;
  if( f_global_LB > - INFshift )
   D = std::min( D , UpFiLmb.back() - f_global_LB );
  return( D );
  }

 /// true if the stability centre or the global lower bound reach a cutoff
 /** With a margin [see gap_cutoff()], the stability centre reaches the
  * cutoff L only if, besides, cutoff_gap_distance() is at most
  * dblCutOffGap times its distance to L. */

 bool cutoff_reached( void ) const {
  const auto cp = cutoff_point();
  const auto cb = cutoff_bound();
  if( ( cb < INFshift ) && ( f_global_LB >= cb ) )
   return( true );
  if( ! ( ( cp > - INFshift ) && ( UpFiLmb.back() <= cp ) ) )
   return( false );
  if( ! gap_cutoff() )
   return( true );
  const auto D = cutoff_gap_distance();
  return( ( D < INFshift ) && ( D <= CutOffGap * ( cp - UpFiLmb.back() ) ) );
  }

 /// the global lower bound of the master
 /** Sets the global lower bound of the master to the largest between the
  * true one, if any, and cutoff_point(), recording the latter in f_cutoff_LB
  * when it is the larger. A point with value at most cutoff_point() is as
  * good as asked, so whoever set the cutoff does not care where the minimum
  * is if it is below: either min f >= cutoff_point(), and the bound is
  * valid, or compute() stops with kCutOff as soon as it finds such a point.
  * The cutoff is not a bound, as a bound that the master then proves is
  * one on f only if it is above it [see dblUpCutOff and
  * dblLwCutOff]. The global lower bound of the master is in the frame of
  * the stability centre [see LB_translation()], hence it is set again
  * whenever the centre moves; with no value at the stability centre to
  * translate it with, the master is left as it is. The primal master has it
  * in the value row, of the hard components and b only, hence with the
  * primal master and easy components nothing is done. Since
  * with the cutoff the master may be badly conditioned, a master that fails
  * with it is solved again without it, which then stays out until compute()
  * returns [see f_cutoff_LB_off]. With a quadratic 0-th component
  * Q( x ) = sum_j ( rho_j / 2 ) x_j^2 [see
  * MasterProblemBlock::set_zeroth_quadratic()] the value row has the model
  * of f - Q, hence the true bound has to be one of f - Q [see the comments
  * to the class], which is also one of f since Q >= 0, and it is
  * translated with the value of f - Q at the stability centre, i.e., the
  * one of LB_translation() minus Q( x_bar ) when the values at the centre
  * are those of the reference (minus nothing otherwise, which only makes
  * the row weaker); the cutoff, a value of f, is left out, and f_cutoff_LB
  * is - INF. */

 void global_LB_row( void );

/*--------------------------------------------------------------------------*/
 /// the fictitious lower bounds of the empty hard components
 /** Gives the fictitious bound of MasterProblemBlock::set_fictitious_LB()
  * to every hard component with no diagonal item and no lower bound of its
  * own, unless the master has a finite global lower bound [see
  * global_LB_row()] and no easy components, which may fix the mass of the
  * hard ones to 1 and with it leave the row idle, and takes it away from
  * the others. */

 void sync_fictitious_LB( void );

/*--------------------------------------------------------------------------*/
 /// the residual of the dual solution that get_dual_solution() gives
 /** Writes in \p w the subgradient, of the function that the solver
  * minimizes, that the dual solution gives: that of the 0-th component plus
  * the combinations of the linearizations of the components, without the
  * part in the normal cone of the box of the Variable. It is
  * \f$ z^* \f$ if no lower bound row of the master has a multiplier.
  * Otherwise it is computed out of the linearizations; with easy
  * components, linear Constraint or a quadratic 0-th component, whose part
  * only the master has, it is \f$ z^* \f$ times \f$ ( \lambda + r ) /
  * \lambda \f$ [see dblRecMPThr], plus the difference that the lower
  * bounds of the components make. Returns false if there is no combination
  * to compute it with. */

 bool dual_solution_residual( std::vector< double > & w );

/*--------------------------------------------------------------------------*/
 /// the master without its lower bound rows, for the dual solution
 /** If the share of the mass of the master taken by its lower bound rows
  * exceeds dblRecMPThr, solves it once more with them removed and puts
  * them back. If that solve succeeds, the multipliers of the master are
  * those of that solve, which the dual solution reads, and as after any
  * solve of the master the aggregates are no longer valid (Zvalid and
  * f_aggregate_valid), while the Modification of the bound rows reach the
  * Solver of the master at its next solve; if it fails, the master is
  * solved again with them, which gives back the multipliers of the method
  * [see dblRecMPThr]. */

 void recovery_master( void );

/*--------------------------------------------------------------------------*/
 /// the value of the model of each component at the step of the master
 /** Those of MasterProblemBlock::get_model_values(), from the Solver of the
  * Master Problem if it has them [see MasterProblemModelValueSolver]. */

 void master_model( std::vector< double > & v ) const;

/*--------------------------------------------------------------------------*/
 /// set vStar out of the values of the model
 /** Sets vStar out of \p v, which has the form of what master_model()
  * gives: vStar[ k ] is +INF if component k has no model, in particular if
  * it has the fictitious bound [see sync_fictitious_LB()], in which case the
  * total vStar.back() is so as well, and the total is what the function is
  * predicted to change by, the easy components included. */

 void read_vStar( const std::vector< double > & v );

/*--------------------------------------------------------------------------*/
 /// gives the master back lambda u^k after an event handler [see
 /// MasterProblemBlockSolution::write_sized()]

 void restore_easy_master( void );

/*--------------------------------------------------------------------------*/
 /// the solution of the easy components that is written now
 /** The primal one that get_dual_solution() writes, or with \p dual the
  * dual one (dual variables and reduced costs) that get_var_solution()
  * writes. Outside the event handlers, f_easy_primal (f_easy_dual), that of
  * the last master problem. To an event handler [see in_event_handler()],
  * that of the master problem whose solution is the point evaluated last,
  * so that it is at the same point as the information of the hard
  * components: f_easy_primal (f_easy_dual) at eEveryTTime,
  * f_easy_eval_primal (f_easy_eval_dual) at eEverykIteration and
  * eBeforeTermination, which come after the next master problem. nullptr
  * if there is none: the point evaluated last is not that of a master
  * problem (the first point, the stability centre evaluated again, a
  * point along a step scaled by the ratio of the t, put into the box or
  * made integer), or no handler of the two events was there when the
  * master problem after it was solved. */

 MasterProblemBlockSolution * easy_now( bool dual ) const;

/*--------------------------------------------------------------------------*/
 /// the position \p i of the global pool of component \p k is written
 /** It has got a new linearization or lost it, which a combination saved
  * before that refers to it can no longer use [see hard_now()]. */

 void pool_changed( Index k , Index i );

 /// how many times the position i of the global pool of k has changed
 unsigned long pool_gen( Index k , Index i ) const {
  return( ( ( k < f_pool_gen.size() ) && ( i < f_pool_gen[ k ].size() ) )
          ? f_pool_gen[ k ][ i ] : 0 );
  }

 /// saves in \p hc the dual solution of the hard components of the master
 void save_hard_combinations( HardComb & hc );

/*--------------------------------------------------------------------------*/
 /// true if the dual solution of hard component \p k is there now
 /** To an event handler, that of the master problem whose solution is
  * the point evaluated last (that of the master before the last one at
  * eEverykIteration and eBeforeTermination, which come after the next
  * master problem), saved when that master problem was solved, if
  * component k had one then, and its linearizations are in the global
  * pool still, none having been deleted or written anew since; it is left
  * in f_hard_comb_now. False if the point evaluated last does not come
  * from a master problem (the starting point, the stability centre
  * evaluated again), or if no handler of the two events was there when
  * the master after it was solved. */

 bool hard_now( Index k );

/*--------------------------------------------------------------------------*/
 /// the translation of the global lower bound of the master
 /** The value that the global lower bound of the master is decreased by, that
  * of the function at the stability centre in the frame of the master [see
  * intMPV2Form]: without the easy components in the displacement form, and
  * with only the hard ones in the dual iterate form; in the primal iterate
  * form, where the row of the value is absolute, the constant of the 0-th
  * component, which the master has not. */

 VarValue LB_translation( void ) const;

/*--------------------------------------------------------------------------*/

 /* Replaces the non-easy components in v_c05f with C05SumFunction, each
  * summing about a share CmpAggr of them chosen as CmpAggrRule says [see
  * dblCmpAggr and intCmpAggrRule]; the groups come first in v_c05f and the
  * easy components follow in their order. Called at the end of set_Block(),
  * it rebuilds what set_Block() had computed per component (the sizes of the
  * global pools, the maps of the active Variable and the dense / sparse
  * decision). The active Variable of the members must not change
  * afterwards. */

 void aggregate_components( void );

/*--------------------------------------------------------------------------*/

 Index get_index_of_component( Function * f )
 {
  auto it = m_c05f_index.find( f );
  if( ( it != m_c05f_index.end() ) && ( it->second < v_c05f.size() ) &&
      ( v_c05f[ it->second ] == f ) )
   return( it->second );

  // m_c05f_index is stale, or f is not a component: rebuilt and searched
  m_c05f_index.clear();
  for( Index k = v_c05f.size() ; k-- > 0 ; )
   m_c05f_index.insert_or_assign( v_c05f[ k ] , k );
  it = m_c05f_index.find( f );
  return( it != m_c05f_index.end() ? it->second : Inf< Index >() );
  }

/*--------------------------------------------------------------------------*/

 void remove_from_global_pool( Index k , Index i , bool hard );

 Index find_place_in_global_pool( Index k );

 void add_to_global_pool( Index k , Index i , Index wh = Inf< Index >() );

 void reload_component_bundle( Index k );

 void add_to_bundle( Index k , Index i );

 void reset_bundle( void );

/*--------------------------------------------------------------------------*/

 Lst_sp_Mod::size_type num_outstanding_Modification( void );

 /// true if some Modification is waiting to be processed, read under the
 /// lock of the list [see SetupFiEstimate()]
 bool mod_outstanding( void );

 bool is_special_GroupMod( GroupModification & gmod );

 void flatten_Modification_list( Lst_sp_Mod & vmt , sp_Mod mod );

 void process_outstanding_Modification( void );

/*--------------------------------------------------------------------------*/

 /// the Function of the component wFi has changed by shift
 /** shift is that of FunctionMod::shift() of the Function of the component
  * wFi; a finite one is multiplied by the weight cw( wFi ) of the component
  * before it moves the values of the component and those of the sum, which
  * are all multiplied by it [see v_c05w]. */

 void FModChg( VarValue shift , Index wFi );

 /// the component wFi has changed by an amount in [ lo , hi ]
 /** At every point the function value of the Function of the component wFi
  * has changed by an amount in [ lo , hi ] [see FunctionMod::shift_lower()],
  * either end possibly infinite, and so that of the component by an amount
  * in [ cw( wFi ) lo , cw( wFi ) hi ], as in FModChg( shift , wFi ). A
  * finite lo = hi is the shift of FModChg( lo , wFi ), and so are lo = 0 ,
  * hi = INF (INFshift), lo = - INF , hi = 0 (- INFshift) and both infinite
  * (NaN). Otherwise, the lower estimates keep valid moved by lo: if
  * \f$ \underline{f} \leq f_{old}( x ) \f$ for all x, then
  * \f$ \underline{f} + lo \leq f( x ) \f$ for all x, and the same holds at
  * a given point. This is the case of LwFiLmb, f_global_LB and f_box_LB,
  * while the level target is set anew; the lower bound so kept is recorded
  * in f_kept_LB [see IsOptimal()]. In the same way the upper estimates
  * UpFiLmb and UpFiBest keep valid moved by hi, and the reference values
  * UpRifFi move with them. The value at the stability centre is then only
  * known to be not larger than UpFiLmb, which is all that the method needs:
  * the linearization errors are not negative, the steps decrease UpFiLmb,
  * and the stop proves that UpFiLmb, hence the value, is within the accuracy
  * of the minimum. An end that is not finite drops the estimates of its
  * side; those at the stability centre are dropped also if the component is
  * computed there at the start of the next call [see
  * reevaluates_centre()]. */

 void FModChg( VarValue lo , VarValue hi , Index wFi );

/*--------------------------------------------------------------------------*/

#ifndef NDEBUG

 void CheckBundle( void );

 void CheckAlpha( void );

 void CheckLBs( void );

 void PrintBundle( void );

#endif

/*--------------------------------------------------------------------------*/
/*------------------------------ PRIVATE FIELDS  ---------------------------*/
/*--------------------------------------------------------------------------*/

 Index aBP3;       // current max number of items to be fetched

/*--------------------------------------------------------------------------*/

 SMSpp_insert_in_factory_h;

/*--------------------------------------------------------------------------*/

 };  // end( class BundleSolver )

/*--------------------------------------------------------------------------*/
/*---------------------- CLASS BundleSolverState ---------------------------*/
/*--------------------------------------------------------------------------*/
/// class to describe the "internal state" of a BundleSolver
/** Derived class from State to describe the "internal state" of a
 * BundleSolver: the current stability centre, the proximal parameters, and the
 * global pool of all non-easy components. In a better world the State should
 * comprise the State of the Solver used to solve the Master Problem; this will
 * hopefully happen one day. */

class BundleSolverState : public State {

/*----------------------- PUBLIC PART OF THE CLASS -------------------------*/

 public:

/*----------------------------- PUBLIC TYPES -------------------------------*/

 using Index = BundleSolver::Index;
 using VarValue = BundleSolver::VarValue;
 using Vec_VarValue = BundleSolver::Vec_VarValue;

/*------- CONSTRUCTING AND DESTRUCTING BundleSolverState -------------------*/

 /// constructor, doing everything or nothing.
 /** Constructor of BundleSolverState. If provided with a pointer
  * to a BundleSolver it immediately copies its "internal state",
  * which is the only way in which the BundleSolverState can be
  * initialised out of an existing BundleSolverState. If nullptr is
  * passed (as by default), then an "empty" BundleSolverState is
  * constructed that can only be filled by calling deserialize(). */

 BundleSolverState( const BundleSolver * bs = nullptr )
   : State() {
  if( ! bs ) {
   NrFi = NumVar = 0;
   return;
   }
  t = bs->t;
  NrFi = bs->NrFi;
  NumVar = bs->NumVar;
  Lambda = bs->Lambda;
  UpFiLmbdef = bs->UpFiLmbdef;
  if( UpFiLmbdef )
   UpFiLmb = bs->UpFiLmb;
  LwFiLmbdef = bs->LwFiLmbdef;
  if( LwFiLmbdef )
   LwFiLmb = bs->LwFiLmb;
  Fi0Lmb = bs->Fi0Lmb;
  global_LB = bs->f_global_LB;
  v_comp_State.resize( NrFi , nullptr );
  for( BundleSolver::Index i = 0 ; i < NrFi ; ++i ) {
   if( bs->NrEasy && bs->IsEasy[ i ] )
    continue;
   v_comp_State[ i ] = bs->v_c05f[ i ]->get_State();
   }
  }

/*--------------------------------------------------------------------------*/
 /// de-serialize a BundleSolverState out of netCDF::NcGroup
 /** De-serialize a BundleSolverState out of netCDF::NcGroup; see
  * BundleSolverState::serialize() for a description of the format.
  */

 void deserialize( const netCDF::NcGroup & group ) override;

/*--------------------------------------------------------------------------*/
 /// destructor

 virtual ~BundleSolverState() {
  for( auto el : v_comp_State )
   delete el;
  }

/*---- METHODS DESCRIBING THE BEHAVIOR OF A BundleSolverState --------------*/

 /// serialize a BundleSolverState into a netCDF::NcGroup
 /** The method serializes the BundleSolverState into the provided
  * netCDF::NcGroup, so that it can later be read back by deserialize().
  *
  * After the call, \p group will contain:
  *
  * - The dimension "BundleSolver_NumVar" containing the (current) number
  *   of variables of all the components.
  *
  * - The variable "BundleSolver_Lambda", of type netCDF::NcDouble and
  *   indexed over the dimension BundleSolver_NumVar, which contains
  *   the current stability centre.
  *
  * - The scalar variable "BundleSolver_t", of type netCDF::NcDouble,
  *   which contains the current value of the (tremendous) t parameter.
  *
  * - The dimension "BundleSolver_NrFi" containing the total number of
  *   components (comprised the "easy" ones).
  *
  * - The dimension "BundleSolver_UpFiLmbdef" containing the number of
  *   components for which a non-+INF upper bound value in Lambda is known.
  *   The dimension is optional, if it is not present then 0 is assumed.
  *
  * - The dimension "BundleSolver_LwFiLmbdef" containing the number of
  *   components for which a non--INF lower bound value in Lambda is known.
  *   The dimension is optional, if it is not present then 0 is assumed.
  *
  * - The variable "BundleSolver_UpFiLmb", of type netCDF::NcDouble and
  *   indexed over the dimension BundleSolver_NrFi, which contains the
  *   known opper bound value on each component in Lambda. The variable
  *   must be there if "BundleSolver_UpFiLmbdef" (is defined and) has a
  *   value > 0, but it is ignored (and therefore is optional) otherwise.
  *
  * - The variable "BundleSolver_LwFiLmb", of type netCDF::NcDouble and
  *   indexed over the dimension BundleSolver_NrFi, which contains the
  *   lower opper bound value on each component in Lambda. The variable
  *   must be there if "BundleSolver_LwFiLmbdef" (is defined and) has a
  *   value > 0, but it is ignored (and therefore is optional) otherwise.
  *
  * - The variable "BundleSolver_Fi0Lmb", of type netCDF::NcDouble and
  *   indexed over no dimension (scalar), which contains the value of the
  *   linear part of the objective. The variable is optional, if it is not
  *   present then 0 (typically "no linear part") is assumed.
  *
  * - The variable "BundleSolver_global_LB", of type netCDF::NcDouble and
  *   indexed over no dimension (scalar), which contains the value of the
  *   algorithmic global LB. The variable is optional, if it is not present
  *   then - INF is assumed.
  *
  * - At most BundleSolver_NrFi netCDF::NcGroup with name
  *   "Component_State_X", with X an integer between 0 and
  *   BundleSolver_NrFi - 1, each one containing the State af the
  *   corresponding non-easy component. If a group is not there for some
  *   X then no State has been saved for that component, which surely
  *   happens for "easy" ones. */

 void serialize( netCDF::NcGroup & group ) const override;

/*-------------------------------- FRIENDS ---------------------------------*/

 friend class BundleSolver;  // make BundleSolver friend

/*-------------------- PROTECTED PART OF THE CLASS -------------------------*/

 protected:

/*-------------------------- PROTECTED METHODS -----------------------------*/

 void print( std::ostream &output ) const override {
  output << "BundleSolverState [" << this << "] with NrFi = " << NrFi
         << " and NumVar = " << NumVar;
  }

/*--------------------------- PROTECTED FIELDS -----------------------------*/

 Index NrFi;             ///< total number of components

 Index NumVar;           ///< number of variables

 Vec_VarValue Lambda;    ///< the current point

 VarValue t;             ///< the proximity parameter

 Index UpFiLmbdef;       ///< number of known upper bounds

 Index LwFiLmbdef;       ///< number of known lower bounds

 Vec_VarValue UpFiLmb;   ///< the upper bounds

 Vec_VarValue LwFiLmb;   ///< the lower bounds

 VarValue Fi0Lmb;        ///< value of the linear component

 VarValue global_LB;     ///< the global lower bound

 std::vector< State * > v_comp_State;  ///< the States of each component

/*---------------------- PRIVATE PART OF THE CLASS -------------------------*/

 private:

/*---------------------------- PRIVATE FIELDS ------------------------------*/

 SMSpp_insert_in_factory_h;

/*--------------------------------------------------------------------------*/

 };  // end( class( BundleSolverState ) )

/** @} end( group( BundleSolver_CLASSES ) ) --------------------------------*/
/*--------------------------------------------------------------------------*/

}  // end( namespace SMSpp_di_unipi_it )

/*--------------------------------------------------------------------------*/
/*--------------------------------------------------------------------------*/

#endif  /* BundleSolver.h included */

/*--------------------------------------------------------------------------*/
/*----------------------- End File BundleSolver.h --------------------------*/
/*--------------------------------------------------------------------------*/
