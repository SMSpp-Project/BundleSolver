/*--------------------------------------------------------------------------*/
/*---------------------- File BundleSolver.cpp -----------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Implementation of the BundleSolver class.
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
/*---------------------------- IMPLEMENTATION ------------------------------*/
/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include "BundleSolver.h"

#include <algorithm>
#include <cstdint>
#include <cstring>
#include <mutex>
#include <numeric>
#include <random>

#include "LagBFunction.h"

#include "OneVarConstraint.h"

#include <iomanip>
#include <unordered_set>
#include <utility>

/*--------------------------------------------------------------------------*/
/*-------------------------------- MACROS ----------------------------------*/
/*--------------------------------------------------------------------------*/

#define BLOG( l , x ) if( f_log && ( LogVerb > l ) ) *f_log << x

#define BLOG2( l , c , x ) if( f_log && ( LogVerb > l ) && c ) *f_log << x

/*--------------------------------------------------------------------------*/

#ifndef NDEBUG
 #define CHECK_DS 0
 /* Perform long and costly checks on the data structures, coded bit-wise:
  *
  * - CHECK_DS & 1 == checks the data structures representing the bundle and
  *                   the global pools against the MasterProblemBlock and
  *                   the C05Function(s) [see CheckBundle()]
  *
  * - CHECK_DS & 4 == checks that the linearization errors directly computed
  *                   with fresh data (linearization + constant) out of the
  *                   C05Function agree with these stored in the
  *                   MasterProblemBlock [see CheckAlpha()]
  *
  * - CHECK_DS & 8 == checks that the global lower bound out of the
  *                   C05Function agrees with the one stored in the
  *                   MasterProblemBlock [see CheckLBs()] */

#else
 #define CHECK_DS 0
 // never change this
#endif

#define CHECK_BAD_F 0
/* Bundle methods are supposed to work on convex functions. Technically,
 * this boils down to the fact that each (eps-)subgradient produced by
 * each orcale must be a linear lower approximation of the corresponding
 * function on all the space. This is immediately tested right away for the
 * current stability centre Lambda by computing the linearization error of
 * the subgradient (for the corresponding component) w.r.t. that point. If
 *
 * - the function is convex to start with
 *
 * - the function values and (eps-)subgradients (and the value of eps) are
 *   correctly computed
 *
 * - the oracle is "faithful", i.e., it correctly reports the subgradients
 *   as eps-ones (with the correct value of eps) rather than pretending that
 *   they are exact, i.e., it correctly computes and returns the upper and
 *   lower bounds on the function value
 *
 * then no negative linearization error should ever appear. Sometimes this is
 * not the case. In Lagrangian optimization, for instance, some oracles may
 * not solve the Lagrangian subproblem exactly and they may not be capable
 * (or willing) to compute correct upper/lower bounds on the objective value
 * so as to correctly declare the subgradient as an eps-one and provide a
 * correct estimate of the eps; rather, these "cheating" oracles may just
 * pretend the subgradient to be an exact one and leave the poor Bundle
 * method to fend off with the consequences. These may be particularly
 * nefarious in that the linearization errors are then used to compute the
 * aggregate linearization error (Sigma) which enters in the crucial
 * stopping criterion of the algorithm. Negative linearization errors may
 * lead to a negative Sigma, which breaks the stopping criterion.
 *
 * BundleSolver is engineered to be "resistant" to Negative linearization
 * errors by detecting negative Sigma and performing "noise reduction steps"
 * to try to make them go away. However, in general one may expect that, for
 * some applications, this should never happen as the functions are convex
 * linearization and especially negative Sigma, would be a sign that the
 * oracles are not behaving as expected. This macro, coded bitwose, causes
 * checks on negative linearization errors and/or negative Sigma to be
 * performed and warnings to be printed on std::cerr if "negative enough"
 * values are found. The exact coding is:
 *
 * - CHECK_BAD_F & 1 == checks the sign of the aggregate linearization error
 *                      (Sigma) as soon as produced by the Master Problem
 *
 * - CHECK_BAD_F & 2 == checks the sign of any linearization error of any
 *                      new subgradient w.r.t. the current stability centre
 *                      Lambda as soon as the subgradient is extracted from
 *                      the corresponding oracle; the check is disable at
 *                      the first iteration and in general whenever the
 *                      reference value of the corresponding component is
 *                      undefined, as in this case linearization errors are
 *                      computed w.r.t. an arbitrary reference value (say, 0)
 *                      and them being negative does not mean anything
 *                      untowards having happened.
 *
 * Note that the warnings are printed whatever the value of the log verbosity
 * and on std::cerr rather than on the BundleSolver log stream (if any), hence
 * they are "rather invasive". */

#if CHECK_BAD_F
 #define CHECK_BAD_F_EPS 1e-6
 // the relative threshold for checking negative linearization errors
#endif

/*--------------------------------------------------------------------------*/
/*------------------------- NAMESPACE AND USING ----------------------------*/
/*--------------------------------------------------------------------------*/

using namespace SMSpp_di_unipi_it;

using Index = BundleSolver::Index;
using SIndex = int;
using VarValue = BundleSolver::VarValue;
using Subset = BundleSolver::Subset;
using c_Subset = BundleSolver::c_Subset;
using Range = BundleSolver::Range;
using LinearCombination = BundleSolver::LinearCombination;
using Vec_VarValue = BundleSolver::Vec_VarValue;

std::pair< double , double >
BundleSolver::effective_bounds( const ColVariable * var )
{
 double lb = var->get_lb();
 double ub = var->get_ub();

 for( Index i = 0 ; i < var->get_num_active() ; ++i ) {
  const auto c = var->get_active( i );
  const auto b = memo_cast< const OneVarConstraint * >( c );
  if( ! b )
   continue;

  // Only one-variable rows can tighten a column bound. Read their generic
  // interval once instead of trying each concrete bound subclass in turn.
  lb = std::max( lb , double( b->get_lhs() ) );
  ub = std::min( ub , double( b->get_rhs() ) );
  }

 return( std::pair< double , double >( lb , ub ) );
}

/*--------------------------------------------------------------------------*/

const std::pair< double , double > & BundleSolver::box_of( Index i ) const
{
 if( ( ! f_box_ok ) || ( f_box.size() != LamVcblr.size() ) ) {
  f_box.resize( LamVcblr.size() );
  for( Index k = 0 ; k < LamVcblr.size() ; ++k )
   f_box[ k ] = effective_bounds( LamVcblr[ k ] );
  f_box_ok = true;
  }

 return( f_box[ i ] );
 }

/*--------------------------------------------------------------------------*/
/*-------------------------------- CONSTANTS -------------------------------*/
/*--------------------------------------------------------------------------*/

static constexpr double Nearly  = 1.01;
static constexpr double Nearly2 = 1.02;

// Absolute tolerance for the nonnegative level-row multiplier. Its scale
// is fixed by the unit model coefficient in the doubly stabilized master.
static constexpr double kLevelMultiplierTol = 1e-8;

/*--------------------------------------------------------------------------*/
/*----------------------------- LOCAL CLASSES ------------------------------*/
/*--------------------------------------------------------------------------*/

namespace
{

/// calls \p F when the scope is left, also by an exception, which \p F is
/// not allowed to add to
template< class F >
class OnExit
{
 public:
  explicit OnExit( F f ) : f_f( std::move( f ) ) {}
  ~OnExit() {
   try {
    f_f();
    }
   catch( ... ) {}  // there may be an exception already
   }
  OnExit( const OnExit & ) = delete;
  OnExit & operator=( const OnExit & ) = delete;
 private:
 F f_f;
 };

}  // end( unnamed namespace )

// the largest absolute accuracy of the multipliers that the components and
// the groups of them are given [see set_Block() and aggregate_components()]
static constexpr double MltEps = 1e-7;

static constexpr char LogBnd = 16;        // log Bundle changes
static constexpr char LogVar = 32;        // log variables changes

static constexpr Index tSP1Msk = 12;  // mask for tSPar1: the long-term t-s
static constexpr Index kSLTTS =  4;   // "soft" long-term t-strategy
static constexpr Index kHLTTS =  8;   // "hard" long-term t-strategy
static constexpr Index kBLTTS = 12;   // "balancing" long-term t-strategy
static constexpr Index kEGTTS = 16;   // "endgame" long-term t-strategy
static constexpr Index tSPHMsk1 = 192;  // mask for heuristics: bits 6 and 7
static constexpr Index tSPHMsk2 = 768;  // mask for heuristics: bits 8 and 9
static constexpr Index kKwlTS = 2048;   // Kiwiel's proximity control at a NS

static constexpr unsigned char RstAlg = 1;  // don't reset algorithmic params
static constexpr unsigned char RstCrr = 2;  // don't reset current point to
                                            // all-0, use Variable value()
static constexpr unsigned char RstCmp = 4;  // empty the bundle and reset t at
                                            // every call of compute()
static constexpr unsigned char RstShf = 8;  // keep the lower bounds through a
                                            // change known in an interval

static constexpr auto InINF = SMSpp_di_unipi_it::Inf< Index >();

/*--------------------------------------------------------------------------*/
/*-------------------------------- FUNCTIONS -------------------------------*/
/*--------------------------------------------------------------------------*/
// set precision for long floats (10 digits) in scientific notation

static inline std::ostream & def( std::ostream & os ) {
 os.setf( std::ios::scientific , std::ios::floatfield );
 os << std::setprecision( 10 );
 return( os );
 }

/*--------------------------------------------------------------------------*/
// set precision for short floats (2 digits) in scientific notation

static inline std::ostream & shrt( std::ostream & os ) {
 os.setf( std::ios::scientific , std::ios::floatfield );
 os << std::setprecision( 2 );
 return( os );
 }

/*--------------------------------------------------------------------------*/
// set precision for short floats (4 digits) in fixed notation

static inline std::ostream & fixd( std::ostream & os ) {
 os.setf( std::ios::fixed , std::ios::floatfield );
 os << std::setprecision( 4 );
 return( os );
 }

/*--------------------------------------------------------------------------*/
// set precision for short floats (4 digits) in scientific notation

static inline std::ostream & shrt4( std::ostream & os ) {
 os.setf( std::ios::scientific , std::ios::floatfield );
 os << std::setprecision( 4 );
 return( os );
 }

/*--------------------------------------------------------------------------*/
// cleanly print +/-INF

static inline void pval( std::ostream & os , double val ) {
 if( val == BundleSolver::INFshift )
  os << "INF";
 else
  if( val == -BundleSolver::INFshift )
   os << "-INF";
  else
   os << val;
 }

/*--------------------------------------------------------------------------*/

static void Compact( BundleSolver::Vec_VarValue & g ,
                     BundleSolver::c_Subset & B )
{
 // takes a "dense" n-vector g and "compacts" it deleting the elements whose
 // indices are in B; all elements of B must be in the range 0 .. n, B must
 // be ordered in increasing sense
 // the remaining entries in g are shifted left of the minimum possible
 // amount in order to fill the holes left by the deleted ones
 // g is *not* resized in here

 auto Bit = B.begin();
 auto i = *(Bit++);
 auto git = g.begin() + (i++);

 for( ; Bit != B.end() ; ++i ) {
  auto h = *(Bit++);
  while( i < h )
   *(git++) = g[ i++ ];
  }

 std::copy( g.begin() + i , g.end() , git );

 }  // end( Compact )

/*--------------------------------------------------------------------------*/

static void set_difference_in_place( BundleSolver::Subset & S1 ,
                                     BundleSolver::c_Subset & S2 )
{
 // removes from S1 all elements in S2, resizing it accordingly
 // both S1 and S2 are assumed to be ordered and with unique elements

 if( S1.empty() || S2.empty() )  // nothing to delete, or from
  return;                        // nothing to do

 auto S1it = S1.begin();
 auto S2it = S2.begin();

 // first phase: find the first element present in both S1 and S2

 for( ; ; ) {
  while( ( S1it != S1.end() ) && ( *S1it < *S2it ) )
   ++S1it;
  if( S1it == S1.end() )
   break;
  while( ( S2it != S2.end() ) && ( *S1it > *S2it ) )
   ++S2it;
  if( S2it == S2.end() )
   break;
  if( *S1it == *S2it )
   break;
  }

 if( ( S1it == S1.end() ) || ( S2it == S2.end() ) ) // if there are none
  return;                                           // all done

 // now S1it points to the first element in S1 == than the first in S2
 // elements in S1 after the common one(s) will have to be moved
 auto S1wit = S1it++;  // skip the first equal element
 S2it++;

 for( ; ( S1it != S1.end() ) && ( S2it != S2.end() ) ; ) {
  while( ( S1it != S1.end() ) && ( *S1it < *S2it ) )
   *(S1wit++) = *(S1it++);
  if( S1it == S1.end() )
   break;
  while( ( S2it != S2.end() ) && ( *S1it > *S2it ) )
   ++S2it;
  if( S2it == S2.end() )
   break;
  if( *S1it == *S2it ) { ++S1it; ++S2it; }
  }

 while( S1it != S1.end() )  // copy the part remaining after the end of S2
  *(S1wit++) = *(S1it++);

 S1.resize( std::distance( S1.begin() , S1wit ) );

 }  // end( set_difference_in_place )

/*--------------------------------------------------------------------------*/

static void set_union_in_place( BundleSolver::Subset & S1 ,
                                BundleSolver::c_Subset & S2 )
{
 // make S1 to be the union of S1 and S2
 if( S2.empty() )
  return;

 if( S1.empty() )
  S1 = S2;
 else {
  BundleSolver::Subset tmp;
  std::set_union( S1.begin() , S1.end() , S2.begin() , S2.end() ,
                  std::back_inserter( tmp ) );
  S1 = std::move( tmp );
  }
 }  // end( set_union_in_place )

/*--------------------------------------------------------------------------*/

static void set_union_in_place( BundleSolver::Subset & S1 ,
                                BundleSolver::Subset && S2 )
{
 // make S1 to be the union of S1 and S2, if useful destroy S2 in the process
 if( S2.empty() )
  return;

 if( S1.empty() )
  S1 = std::move( S2 );
 else {
  BundleSolver::Subset tmp;
  std::set_union( S1.begin() , S1.end() , S2.begin() , S2.end() ,
                  std::back_inserter( tmp ) );
  S1 = std::move( tmp );
  }
 }  // end( set_union_in_place )

/*--------------------------------------------------------------------------*/

static double norm( const BundleSolver::Vec_VarValue & v , char t )
{
 double res = 0;
 if( t == 0 ) {    // INF-norm
  for( auto el : v )
   if( std::abs( el ) > res )
    res = std::abs( el );
  }
 else
  if( t == 1 )    // 1-norm
   for( auto el : v )
    res += std::abs( el );
  else {          // 2-norm
   for( auto el : v )
    res += el * el;

   res = sqrt(  res );
   }

 return( res );
 }

/*--------------------------------------------------------------------------*/

static void vect_sum( BundleSolver::Vec_VarValue & v1 , double * v2 )
{
 for( auto & el : v1 )
  el += *(v2++);
 }

/*--------------------------------------------------------------------------*/

static void chgsign( double * v , Index n )
{
 for( const auto ev = v + n ; v < ev ; ++v )
  *v = - *v;
 }

/*--------------------------------------------------------------------------*/

static std::string ps_insert( const std::string & name ,
                              const std::string & insert )
{
 auto pos = name.rfind('.');
 if( pos != std::string::npos )
  return( name.substr( 0 , pos ) + insert + name.substr( pos ) );
 else
  return( name + insert );
 }

/*--------------------------------------------------------------------------*/
/*----------------------------- STATIC MEMBERS -----------------------------*/
/*--------------------------------------------------------------------------*/

// register BundleSolver to the Solver factory

SMSpp_insert_in_factory_cpp_0( BundleSolver );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

// register BundleSolverState to the State factory

SMSpp_insert_in_factory_cpp_0( BundleSolverState );

/*--------------------------------------------------------------------------*/
/*------------- METHODS OF BundleSolver ------------------------------------*/
/*--------------------------------------------------------------------------*/

BundleSolver::VarValue
BundleSolver::read_alpha_global( Index name ) const
{
 if( MasterPB && name < ItemVcblr.size() ) {
  const auto & loc = ItemVcblr[ name ];
  // ItemVcblr[ name ].second == InINF means "empty slot"; nothing to read
  if( loc.second < Inf< Index >() )
   return( MasterPB->get_alpha( hard_k( loc.first ) , int( name ) ) );
  }
 return( 0 );
 }

/*--------------------------------------------------------------------------*/

BundleSolver::VarValue
BundleSolver::read_theta_global( Index name ) const
{
 if( MasterPB && name < ItemVcblr.size() ) {
  const auto & loc = ItemVcblr[ name ];
  if( loc.second < Inf< Index >() )
   return( MasterPB->get_theta( hard_k( loc.first ) , int( name ) ) );
  }
 return( 0 );
 }

/*--------------------------------------------------------------------------*/

void BundleSolver::remove_cut_global( Index name )
{
 if( MasterPB && name < ItemVcblr.size() ) {
  const auto & loc = ItemVcblr[ name ];
  if( loc.second < Inf< Index >() ) {
   // a vertical item next to the aggregate is no longer in the bundle
   if( loc.first < ZVert.size() )
    std::erase_if( ZVert[ loc.first ] ,
                   [ name ]( const auto & p ) { return( p.first == name ); } );
   if( f_defer_cuts ) {
    if( v_deferred_cuts.size() < NrFi )
     v_deferred_cuts.resize( NrFi );
    v_deferred_cuts[ loc.first ].push_back( int( name ) );
    }
   else
    MasterPB->remove_cut( hard_k( loc.first ) , int( name ) );
   }
  }
 }

/*--------------------------------------------------------------------------*/

void BundleSolver::remove_deferred_cuts( void )
{
 f_defer_cuts = false;
 for( Index k = 0 ; k < v_deferred_cuts.size() ; ++k ) {
  if( v_deferred_cuts[ k ].empty() )
   continue;
  MasterPB->remove_cuts( hard_k( k ) , v_deferred_cuts[ k ] );
  v_deferred_cuts[ k ].clear();
  }
 sync_fictitious_LB();
 }

/*--------------------------------------------------------------------------*/

int BundleSolver::compute( bool changedvars )
{
 // ensure no concurrent accesses - - - - - - - - - - - - - - - - - - - - - -
 // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

 // ... either from other threads; the mutex is given back by guard if a
 // check below throws, and by leave or at BundleSolver_error_return once
 // guard has released it
 std::unique_lock< std::recursive_mutex > guard( f_mutex );

 if( Result == kStillRunning )  // ... or from the same
  throw( std::logic_error( "BundleSolver::compute() called within itself" )
         );

 // the estimate of the optimal value serves this call only: its end below
 // the function that is minimized is a global lower bound of this call,
 // and the one of the previous call goes [see forget_global_LB()]
 f_est_LB = std::exchange( f_est_next , - Inf< VarValue >() );

 if( std::abs( m1 ) > m2 )  // outside the convergence theory
  throw( std::invalid_argument( "BundleSolver::compute: "
                                "| m1 | must be <= m2" ) );

 // basic sanity checks - - - - - - - - - - - - - - - - - - - - - - - - - - -
 // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

 if( ! f_Block ) {    // no Block is there to compute
  Result = kBlockLocked;
  guard.release();

  BundleSolver_error_return:
  f_mutex.unlock();  // unlock the mutex
  return( Result );
  }

 if( MaxIter == 0 ) {  // no iteration must be performed
  Result = kStopIter;
  guard.release();
  goto BundleSolver_error_return;
  }

 Result = kStillRunning;    // still working
 guard.release();           // from now on leave gives the mutex back

 // an exception (say, of a component) ends the call as an error, gives the
 // components and the Solver of the master problem their own time limit
 // back, and leaves the BundleSolver unlocked, so that the next call is not
 // taken for one within itself
 class Leave {
  public:
   explicit Leave( BundleSolver & bs ) : f_bs( bs ) {}
   ~Leave() {
    if( f_on ) {
     try {
      f_bs.restore_time_limits();
      }
     catch( ... ) {}  // there is an exception already
     f_bs.Result = Solver::kError;
     f_bs.unlock();
     }
    }
   void dismiss( void ) { f_on = false; }
   Leave( const Leave & ) = delete;
   Leave & operator=( const Leave & ) = delete;
  private:
   BundleSolver & f_bs;
   bool f_on = true;
  } leave( *this );

 // an event handler asks for what refers to the point evaluated last [see
 // easy_now() and f_eval_at]
 f_easy_at_eval = 0;
 f_hard_at_eval = 0;
 f_eval_at = 0;

 NRtMax = 0;                // no noise reduction yet in this call
 f_pool_rows = 0;           // nothing recovered from the pools yet
 f_pool_nss = 0;
 f_vrt = VerticalStats();   // nor anything happened to the vertical items
 f_vrt_gone.clear();
 f_vrt_full.assign( NrFi , 0 );
 f_vrt_run = f_vrt_run_rows = f_vrt_run_vert = 0;
 f_vrt_it_rows = f_vrt_it_vert = 0;
 f_vrt_moved = false;
 f_vrt_iter = 0;            // ParIter starts from 0 below
 f_pool_ns = false;
 f_cutoff_LB_off = false;     // the cutoff may be the bound of the master
 f_mp_fail_its = 0;         // the master has not failed yet
 f_mp_null_its = 0;         // nor given a null step after a failure
 f_level_recoveries = 0;

 // start timer now (so that processing Modification is included) - - - - - -
 // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

 c_start = std::chrono::system_clock::now();

 double tot_time = 0;  // independently keep function evaluation time
 long tot_NrEvls = 0;  // total number of C05Function evaluations

 // a call that an exception has ended may not have told the master problem
 // that the stability centre has moved
 if( f_ref_due )
  set_master_reference();

 // first, process any outstanding Modification - - - - - - - - - - - - - - -
 // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 // v_mod is atomically copied in a temporary data structure to be processed,
 // but while the latter happens new Modification may come in; hence,
 // process_outstanding_Modification() may be called more than once

 while( num_outstanding_Modification() ) {
  bool owned = f_Block->is_owned_by( f_id );       // check if already locked
  if( ( ! owned ) && ( ! f_Block->read_lock() ) ) {  // if not read_lock now
   leave.dismiss();                                 // [see below]
   Result = kBlockLocked;                           // return error on failure
   goto BundleSolver_error_return;
   }

  // process any other Modification, giving the read_lock back also if an
  // exception (say, a change that is not supported) comes first
  try {
   process_outstanding_Modification();
   }
  catch( ... ) {
   if( ! owned )
    f_Block->read_unlock();
   throw;
   }

  if( ! owned )             // if the Block was actually read_locked
   f_Block->read_unlock();  // read_unlock it
  }

 // initializations - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 // the tightenings of the master problems are those of this call
 f_MP_feas = 1;
 f_MP_abs = f_MP_prev = INFshift;
 f_MP_least = 0;
 f_MP_fault = false;

 // if there is a 0-th component and the value had not been computed before
 // (maybe because the 0-th component has changed), do it now. Fi0Lmb is
 // reset to INFshift both at the very first call and whenever a
 // C05FunctionModLin* mutates the linear part's coefficients, so it
 // doubles as the "the master's linear part is out of date" signal below
 const bool lin_recompute = zeroth_component() && ( Fi0Lmb == INFshift );
 if( lin_recompute ) {
  zeroth_component()->compute( true );
  Fi0Lmb = rs( zeroth_component()->get_upper_estimate() );
  if( UpFiLmbdef == NrFi ) {  // ready to compute the total upper bound
   ++UpFiLmbdef;              // do so
   UpFiLmb.back() = std::accumulate( UpFiLmb.begin() , --(UpFiLmb.end()) ,
                                     Fi0_Lmb() );
   }
  if( LwFiLmbdef == NrFi ) {  // ready to compute the total lower bound
   ++LwFiLmbdef;              // do so
   LwFiLmb.back() = std::accumulate( LwFiLmb.begin() , --(LwFiLmb.end()) ,
                                     Fi0_Lmb() );
   }
  }

 // hand the constant gradient of the linear 0-th component f_lf to the
 // master problem so that the dual coupling rows pick up the affine drift
 //   z_j = b_j - sum_k sum_i theta^k_i * A^k_{i,j}
 // This must be (re)done at the first call and again every time the
 // LinearFunction's coefficients change (e.g. a "change linear objective"
 // oracle Modification): lin_recompute, captured above, is exactly that
 // signal. A stale linear part silently corrupts the dual coupling RHS and
 // hence the search direction. For problems treated as concave maxima
 // (f_convex == false) the gradient is flipped in sign to match the
 // convex-min convention used inside MasterProblemBlock
 if( MasterPB && zeroth_component() &&
     ( ( ! f_linear_part_set ) || lin_recompute ) ) {
  std::vector< double > b( NumVar , 0.0 );
  if( f_lf ) {
   const auto & cf = f_lf->get_v_var();
   for( Index i = 0 ; i < cf.size() && i < NumVar ; ++i )
    b[ i ] = f_convex ? cf[ i ].second : - cf[ i ].second;
   }
  else {
   /* The quadratic 0-th component gives the master its linear part and its
    * rho separately: the master absorbs the latter into the stabilization,
    * which is where the term rho * x_bar of the linear part comes from and
    * why it is not added here [see
    * MasterProblemBlock::set_zeroth_quadratic()]. */
   const auto & tr = f_qf->get_v_var();
   std::vector< double > rho( NumVar , 0 );
   for( Index i = 0 ; i < tr.size() ; ++i ) {
    const auto j = v_qf2global[ i ];
    b[ j ] = f_convex ? std::get< 1 >( tr[ i ] )
                      : - std::get< 1 >( tr[ i ] );
    rho[ j ] = f_rho0[ i ];
    }
   MasterPB->set_zeroth_quadratic( rho );
   }
  MasterPB->set_linear_part( b );
  f_linear_part_set = true;
  }

 f_wFi = NrFi - 1;  // since not all components are necessarily evaluated
                    // at all iterations, the order in which they are seen
 // may be important; keep track of the last evaluated component so as to
 // proceed round-robin-like across multiple iterations
 double lastETT = 0;  // last "time" eEveryTTime events have been called
 ParIter = 0;         // number of iterations in this call
 ++SCalls;            // one more call

 // the functions may have changed: the value of the model is compared
 // [see UpdtCntrs()] with those of this call only
 f_model_top = -INFshift;
 f_model_flat = 0;

 // every call discovers t anew [see intTDisc]
 f_tdisc_done = false;
 v_tdisc.clear();

 // no serious step yet in this call, and t_ref anew if so asked [see
 // intTScale]
 f_t_ss_max = 0;
 if( ( TScale & 17 ) == 17 )
  f_t_ref_due = true;

 // each call starts from an empty bundle and the algorithm reset as at the
 // first call if so asked, i.e., the problem is solved from scratch
 if( ( RstAlgPrm & RstCmp ) && ( SCalls > 1 ) ) {
  reset_bundle();
  ReSetAlg( RstAlgPrm );
  }
 RifeqFi = ( UpRifFi == UpFiLmb );  // true if the reference values are right

 // what the previous call proved only thanks to its estimate goes with it,
 // and the global lower bound is that of the Block and of the estimate of
 // this call [see forget_global_LB()]
 if( f_est_LB_in > -INFshift )
  forget_global_LB( f_est_LB_in );

 // likewise if the true global lower bound of the Block is lower than in the
 // previous call, which no Modification tells [see
 // Block::get_valid_lower_bound()]: what was proved with the previous one
 // may no longer hold
 if( TrueLB &&
     ( std::max( block_global_LB() , f_est_LB ) < LowerBound.back() ) )
  forget_global_LB( LowerBound.back() );

 // the global lower bound that the previous calls leave, moved by the
 // changes since then [see FModChg( lo , hi , wFi )]
 f_kept_LB = ( RstAlgPrm & RstShf ) ? f_global_LB : -INFshift;
 if( f_kept_LB > -INFshift )
  BLOG( 1 , " ~ kept LB = " << def << rs( f_kept_LB ) << std::endl );

 // G1 is a subgradient, i.e., it lives in the space of the Variable
 if( NeedsG1() )
  G1.resize( NumVar );
 else
  G1.clear();

 // the integer Variable, if they are to be kept integer [see intIntVars]
 f_int_var.clear();
 if( IntVars && MasterPB ) {
  std::vector< bool > iv( NumVar , false );
  for( Index i = 0 ; i < NumVar ; ++i )
   iv[ i ] = LamVcblr[ i ]->is_integer();
  if( std::find( iv.begin() , iv.end() , true ) != iv.end() ) {
   if( ( ! UsesPrimalMaster() ) || ( ! MPV2Form ) ||
       ( ( MPStbl != MasterProblemBlock::kProximal ) &&
         ( MPStbl != MasterProblemBlock::kTrustRegion ) &&
         ( MPStbl != MasterProblemBlock::kNone ) &&
         ( MPStbl != MasterProblemBlock::kLevel ) ) ) {
    // the error and the unlock come from leave
    throw( std::logic_error( "BundleSolver::compute: integer Variable need "
                             "a primal proximal, trust-region, level or "
                             "cutting-plane Master Problem in raw form" ) );
    }
   f_int_var = std::move( iv );
   }
  }
 if( MasterPB ) {
  MasterPB->set_integer( f_int_var );
  if( ! f_int_var.empty() )
   if( const auto slv = master_solver() ) {
    const auto idx = slv->dbl_par_str2idx( "dblIntFeasTol" );
    if( idx < slv->get_num_dbl_par() )
     slv->set_par( idx , IntFeasTol );
    }
  }

 // with bit 2 of intFrcLstSS the components whose value at the stability
 // centre is not known are computed there [see reevaluate_centre()]
 if( f_int_var.empty() && reevaluates_centre( SCalls - 1 ) &&
     ( ! reevaluate_centre( tot_time , tot_NrEvls ) ) )
  goto BundleSolver_final_printouts;

 // with integer Variable the method needs a stability centre, if any
 if( ( ! f_int_var.empty() ) && ( ! integer_start( tot_time , tot_NrEvls ) ) )
  goto BundleSolver_final_printouts;

 // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 // main cycle starts here- - - - - - - - - - - - - - - - - - - - - - - - - -
 // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

 for( ; ; ) {
  // the iteration that has just ended, if any, for the vertical items
  close_vertical_iteration();
  // v* is fresh only after a master of this iteration [see dblCutOffGap]
  f_vstar_fresh = false;

  // check if time is over- - - - - - - - - - - - - - - - - - - - - - - - - -
  //- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  if( ( MaxTime < INFshift ) && ( get_elapsed_time() > MaxTime ) ) {
   BLOG( 1 , " ~ stop due to max time" << std::endl );
   Result = kStopTime;
   break;
   }

  // run time-periodic events - - - - - - - - - - - - - - - - - - - - - - - -
  //- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  if( EveryTTm && ( get_elapsed_time() >= lastETT + EveryTTm ) ) {
   for( auto & ev : v_events[ eEveryTTime ] ) {
    auto res = call_event_handler( ev );
    if( res == eStopOK ) { Result = kOK; break; }
    if( res == eStopError ) { Result = kError; break; }
    }
   restore_easy_master();

   lastETT = get_elapsed_time();  // reset counter
   }

  if( Result != kStillRunning ) {
   BLOG( 1 , " ~ stop due to time-periodic event" << std::endl );
   break;
   }

  // construct the direction d- - - - - - - - - - - - - - - - - - - - - - - -
  //- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
  //!! PrintBundle();

  bool level_gap_optimal = false;
  bool int_optimal = false;
  int int_dir = eIntGoOn;

  if( f_int_var.empty() ) {
   {
    const auto mp0 = std::chrono::steady_clock::now();
    FormD();
    const double dt = std::chrono::duration< double >(
                             std::chrono::steady_clock::now() - mp0 ).count();
    f_mp_ema = ( f_mp_ema < 0 ) ? dt : 0.9 * f_mp_ema + 0.1 * dt;
    }

   // some log - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

   // FormD can certify the centre from the level gap without obtaining a
   // new master solution. Do not log or consume stale master quantities.
   level_gap_optimal = ( Result == kOK );
   if( Result == kStillRunning )
    Log1();
   }
  else {
   int_dir = integer_direction();
   int_optimal = ( int_dir == eIntOptimal );
   }

  // another iteration (master problem solution)- - - - - - - - - - - - - - -

  ++ParIter;

  // with integer Variable, the master may have to be solved again or the
  // method may have to stop
  if( int_dir == eIntRetry ) {
   if( ParIter >= MaxIter ) {
    BLOG( 1 , " ~ stop due to max iter" << std::endl );
    Result = kStopIter;
    break;
    }
   continue;
   }

  if( int_dir == eIntStop )
   break;

  // check for "bad" termination- - - - - - - - - - - - - - - - - - - - - - -
  //- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  if( Result == kStopTime )  // time is up
   continue;                 // return at the start and stop

  if( Result == kInfeasible ) {  // the Master Problem is infeasible
   /* An empty primal Master Problem has two possible causes when both a
    * level target and vertical linearizations are there: the level set is
    * empty, which says the level value is a valid lower bound, or the
    * domain is, which says the problem is. They are told apart by relaxing
    * the level: if the master is still empty afterwards, the refresh makes
    * no progress and the domain is the culprit. */

   const bool level_empty = UsesPrimalMaster();
   if( UsesLevelStabilization() && f_level_initialized &&
       ( f_level_value < INFshift ) && ( UpFiLmb.back() < INFshift ) &&
       level_empty ) {
    BLOG( 1 , " ~ level empty: LB = " << def << f_level_value
              << std::endl );
    record_level_lower_bound( f_level_value );
    if( level_gap_closed() ) {
     level_gap_optimal = true;
     Result = kOK;
     }
    else {
     if( ! refresh_level_after_master( true ) ) {
      BLOG( 1 , " ~ stop (empty level refresh made no progress)"
                << std::endl );
      // the domain is empty: because of the vertical linearizations or of
      // the linear Constraint, or of the easy components at the first
      // master after they changed [see easy_says_it()]
      Result = ( may_be_empty() || ( NrEasy && easy_says_it() ) ) ?
	       kInfeasible : kLowPrecision;
      break;
      }
     continue;
     }
    }
   else {
    BLOG( 1 , " ~ stop (infeasible)" << std::endl );
      break;
    }
   }

  if( Result == kUnbounded ) {  // the Master Problem is unbounded
   const bool level_empty = ! UsesPrimalMaster();
   if( UsesLevelStabilization() && f_level_initialized &&
       ( f_level_value < INFshift ) && ( UpFiLmb.back() < INFshift ) &&
       level_empty ) {
    // the level is never below the cutoff that is the global lower bound
    // of the master [see install_level_stabilization()], hence its being
    // empty proves that the function is above it
    const auto lev = std::max( f_level_value , f_cutoff_LB );
    BLOG( 1 , " ~ level empty: LB = " << def << lev << std::endl );
    record_level_lower_bound( lev );
    if( level_gap_closed() ) {
     level_gap_optimal = true;
     Result = kOK;
     }
    else {
     if( ! refresh_level_after_master( true ) ) {
      BLOG( 1 , " ~ stop (empty level refresh made no progress)"
                << std::endl );
      Result = kLowPrecision;
      break;
      }
     continue;
     }
    }
   else {
    BLOG( 1 , " ~ stop (MP unbounded)" << std::endl );
    break;
    }
   }

  if( Result >= kError ) {  // problems in the Master Problem solver
   BLOG( 1 , " ~ error in the master problem Solver" << std::endl );
    break;
   }

  // a stability centre already beyond the conditional lower bound, which
  // happens when a previous call has stopped as unbounded there and nothing
  // has changed since, would otherwise be found optimal at once
  if( ( ! TrueLB ) && ( UpFiLmb.back() < INFshift ) &&
      ( UpFiLmb.back() <= LowerBound.back() *
                    ( 1 - ( LowerBound.back() > 0 ? RelAcc : - RelAcc ) ) )
      ) {
   BLOG( 1 , " ~ stop (Fi at the centre " );
   BLOG2( 1 , f_convex , "< conditional LB" );
   BLOG2( 1 , ! f_convex , "> conditional UB" );
   BLOG( 1 , ": unbounded)" << std::endl );
   Result = kUnbounded;
   break;
   }

  // check for the cutoffs - - - - - - - - - - - - - - - - - - - - - - - - -
  //- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
  // the stability centre may be at least as good as asked already (e.g.,
  // at the first iteration of a call), or the global lower bound may have
  // proven that no point can be [see dblUpCutOff and dblLwCutOff]

  // with a margin, the centre stops at the cutoff only when the master
  // predicts little more [see dblCutOffGap]
  if( gap_cutoff() && f_vstar_fresh ) {
   BLOG( 1 , "cutoff gap: Fi = " << UpFiLmb.back() << " ~ Fi + v* = "
             << UpFiLmb.back() + vStar.back() << " ~ L = " << cutoff_point()
             << " ~ D = " << cutoff_gap_distance() << std::endl );
   }

  if( cutoff_reached() ) {
   BLOG( 1 , " ~ stop (cutoff)" << std::endl );
   Result = kCutOff;
   break;
   }

  // with the cutoff as the global lower bound of the master, an optimality
  // certificate is one for max{ f , f_cutoff_LB }: if the value at the centre
  // is within the accuracy of it, the minimum of f may well be below, and
  // the centre is only as good as asked up to the accuracy [see
  // global_LB_row()]
  if( ( f_cutoff_LB > -INFshift ) && ( ! level_gap_optimal ) &&
      f_int_var.empty() && ( ! gap_cutoff() ) && IsOptimal() &&
      ( UpFiLmb.back() - max_error() <= f_cutoff_LB ) ) {
   BLOG( 1 , " ~ stop (cutoff, optimal at the bound)" << std::endl );
   Result = kCutOff;
   break;
   }

  // check for optimality - - - - - - - - - - - - - - - - - - - - - - - - - -
  //- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  if( level_gap_optimal || int_optimal ||
      ( f_int_var.empty() && IsOptimal() ) ) {  // optimality is detected
   // run optimality events - - - - - - - - - - - - - - - - - - - - - - - - -
   int res = eContinue;
   for( auto & ev : v_events[ eBeforeTermination ] )
    if( ( res = call_event_handler( ev ) ) != eContinue )
     break;

   if( res == eForceContinue ) {
    BLOG( 1 , " ~ optimal stop aborted by optimality event" << std::endl );
    Result = kStillRunning;
    continue;  // go back to master problem solution
    }

   if( res == eStopError ) {
    BLOG( 1 , " ~ stop (error) by optimality event" << std::endl );
    Result = kError;
    break;
    }

   BLOG( 1 , " ~ stop (optimal"
             << ( level_gap_optimal ? ", certified level gap" : "" )
             << ")" << std::endl );
   Result = kOK;
   break;
   }

  // Save only a successfully solved master's multiplier, before any
  // bundle/oracle/centre update can invalidate it. mu = 1 + lambda_level.
  const bool doubly_stabilized = f_int_var.empty() &&
   ( master_stabilization() == MasterProblemBlock::kDoublyStabilized ) &&
   ( ! f_tdisc_done );
  const auto ds_level_multiplier = doubly_stabilized
                                    ? MasterPB->get_level_multiplier() : 0.0;
  const auto ds_mu = 1.0 + ds_level_multiplier;
  // with the trust region t is a radius, and the heuristic t, which comes
  // from a quadratic model of the function along -z*, has no meaning, nor
  // has t with no stabilization
  const bool trust_region = ( trust_region_radius() > 0 );

  // run iteration-periodic events- - - - - - - - - - - - - - - - - - - - - -
  //- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  if( EverykIt && ( ! ( ParIter % EverykIt ) ) ) {
   for( auto & ev : v_events[ eEverykIteration ] ) {
    auto res = call_event_handler( ev );
    if( res == eStopOK ) { Result = kOK; break; }
    if( res == eStopError ) { Result = kError; break; }
    }
   restore_easy_master();
   }

  if( Result != kStillRunning ) {
   BLOG( 1 , " ~ stop due to time-periodic event" << std::endl );
   break;
   }

  // the next trial point: the Lagrangian-like one of the convex bundle, or
  // with integer Variable the point of the master, made integer
  Index cnt = 0;
  if( f_int_var.empty() ) {
   const int r = continuous_trial_point( tot_time , tot_NrEvls , cnt );
   if( r == eLoopStop )
    break;
   if( r == eLoopNext )
    continue;
   }
  else
   if( ! integer_trial_point( tot_time , tot_NrEvls ) )
    break;

  // compute DeltaFi- - - - - - - - - - - - - - - - - - - - - - - - - - - - -
  //- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  if( UpFiLmb1.back() == INFshift )
   DeltaFi = INFshift;
  else
   if( UpFiLmb1.back() == -INFshift )
    DeltaFi = -INFshift;
   else
    DeltaFi = UpFiLmb1.back() - UpRifFi.back();

  // update FiBest- - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
  //- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  if( UpFiLmb1.back() < UpFiBest ) {
   UpFiBest = UpFiLmb1.back();
   if( MaxSol > 1 )
    LmbdBst = Lambda1;
   }

  // A newly evaluated feasible point can disprove an older level bound,
  // even after that bound has been put aside for target selection.
  if( discard_inconsistent_level_bound( UpFiBest ) )
   refresh_level_after_master();

  // a point at least as good as asked [see dblUpCutOff and dblLwCutOff]
  // ends compute(): it becomes the stability centre, as at a serious step,
  // so that its value is the one get_lb() / get_ub() report
  // with a margin, the point becomes the centre only by a serious step
  // [see dblCutOffGap]
  if( ( cutoff_point() > - INFshift ) && ( ! gap_cutoff() ) &&
      ( UpFiLmb1.back() <= cutoff_point() ) ) {
   if( ( UpFiLmb1.back() > - INFshift ) &&
       ( UpFiLmb1.back() < UpFiLmb.back() ) ) {
    GotoLambda1();
    // the centre is the point just evaluated [see intFrcLstSS]
    CmptdinL = ( cnt == NrFi - NrEasy );
    }
   BLOG( 1 , "            stop (cutoff)" << std::endl );
   Result = kCutOff;
   break;
   }

  // update the "aggregated" Alfa1 and ScPr1- - - - - - - - - - - - - - - - -

  if( f_int_var.empty() ) {
   UpdateHeuristicInfo();

   // some log about the newly obtained information- - - - - - - - - - - - -
   //- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

   Log2( tot_time );
   }

  // check whether either any error has occurred or time has expired- - - - -
  //- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  if( UpFiLmb1.back() == -INFshift ) {
   BLOG2( 1 , f_convex , " ~ stop (Fi = -INF)" << std::endl );
   BLOG2( 1 , ! f_convex , " ~ stop (Fi = INF)" << std::endl );
   Result = kUnbounded;
   break;
   }

  if( Result == kError ) {
   BLOG( 1 , " ~ stop (error)" << std::endl );
   break;
   }

  if( Result == kStopTime )  // time has ran up inside InnerLoop()
   continue;                 // go back at the beginning to stop

  // check for the conditional lower bound- - - - - - - - - - - - - - - - - -
  //- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  if( ( ! TrueLB ) &&
      ( UpFiBest <= LowerBound.back() *
                    ( 1 - ( LowerBound.back() > 0 ? RelAcc : - RelAcc ) ) )
      ) {
   BLOG( 1 , "            FiBest " );
   BLOG2( 1 , f_convex , "< conditional LB" );
   BLOG2( 1 , ! f_convex , "> conditional UB" );
   BLOG( 1 , ": unbounded " << std::endl );
   if( UpFiLmb1.back() < UpFiLmb.back() )  // Lambda1 is better than Lambda
    GotoLambda1();                         // go to Lambda1
   else                                    // if not
    if( ! RifeqFi )    // and the alfas are not computed w.r.t. UpFiLmb
     GotoLambda();     // ensure they are so

   Result = kUnbounded;
   break;
   }

  // with integer Variable, the step is decided by the integer method
  if( ! f_int_var.empty() ) {
   if( ! integer_step() )
    break;
   }
  else {
   const int r = continuous_step( cnt , doubly_stabilized ,
                                  ds_level_multiplier , ds_mu );
   if( r == eLoopStop )
    break;
   if( r == eLoopNext )
    continue;
   }

  // check max number of iterations - - - - - - - - - - - - - - - - - - - - -
  //- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  if( ParIter >= MaxIter ) {
   BLOG( 1 , " ~ stop due to max iter" << std::endl );
   Result = kStopIter;
   break;
   }
  }  // end( main loop )

 // the master, and the linearization errors with it, agree with the
 // stability centre also when it has moved after the last solution
 if( f_ref_due )
  set_master_reference();

 // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 // main cycle ends here- - - - - - - - - - - - - - - - - - - - - - - - - - -
 // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

 // if necessary, force one last SS to the stability center - - - - - - - - -
 // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

 // with integer Variable, the master goes back to the t of the method
 if( ! f_int_var.empty() )
  MasterPB->set_t( t );

 if( f_int_var.empty() && ( FrcLstSS & 1 ) && ( ! CmptdinL ) &&
     ( ( Result == kOK ) || ( Result == kStopIter ) ||
       ( Result == kStopTime ) || ( Result == kLowPrecision ) ||
       ( Result == kCutOff ) ) ) {
  BLOG( 1 , "            Recomputing the current point" << std::endl );

  UpFiLmb1 = UpFiLmb;
  LwFiLmb1 = LwFiLmb;
  f_lw1_model = f_lw_model;
  Fi0Lmb1 = Fi0Lmb;
  f_lc_lmb1_ok = f_lc_lmb_ok;
  UpTrgt = UpFiLmb1.back();
  LwTrgt = LwFiLmb1.back();

  FiStatus.assign( NrFi , kUnEval );
  for( Index i = 0 ; i < NumVar ; i++ )
   LamVcblr[ i ]->set_value( Lambda[ i ] );

  // note that Alfa1, ScPr1, G1 are computed inside GetGi() that is not
  // called inside this call to InnerLoop(), so they are not initialised
  CurrNrEvls.assign( NrFi , Index( 0 ) );
  MPchgs = 0;  // != 0 if the MP is guaranteed to change enough after the
               // insertion of new information to ensure convergence

  // the time limit does not stop this evaluation, which may go beyond it
  // by the time of one evaluation of all the hard components: the value
  // and the information of the components have to be those of the point
  // returned also when the limit has stopped the method, so that a dual
  // solution taken from the components is at the point of the bound
  const auto max_time = MaxTime;
  Index cnt = 0;
  auto start = std::chrono::system_clock::now();
  {
   OnExit back( [ this , max_time ]() { MaxTime = max_time; } );
   if( max_time < INFshift ) {
    MaxTime = INFshift;
    for( Index k = 0 ; k < NrFi ; ++k )
     if( ! ( NrEasy && IsEasy[ k ] ) ) {
      own_time_limit( *v_c05f[ k ] );  // to be given back at the end
      v_c05f[ k ]->set_par( dblMaxTime , INFshift );
      }
    }

   cnt = InnerLoop( true );
   }

  auto end = std::chrono::system_clock::now();
  std::chrono::duration< double > elapsed = end - start;

  tot_time += elapsed.count();
  tot_NrEvls += std::accumulate( CurrNrEvls.begin() , CurrNrEvls.end() , 0 );

  CmptdinL = ( cnt == NrFi - NrEasy );

  // not being able to compute all non-easy components is an error
  if( ! CmptdinL )
   Result = kError;
  }

 // the dual solution, from the master without its lower bound rows - - - - -
 // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

 if( ( Result == kOK ) || ( Result == kStopIter ) || ( Result == kStopTime )
     || ( Result == kLowPrecision ) || ( Result == kCutOff ) )
  recovery_master();

 // final printouts - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

 BundleSolver_final_printouts:

 restore_time_limits();
 close_vertical_iteration();

 if( f_log && ( LogVerb >= 1 ) ) {
  *f_log << std::endl << "Call " << SCalls << ": "  << fixd << ParIter
         << " ~ " << tot_NrEvls  << " ~ " << get_elapsed_time() << " ~ "
         << tot_time << " -> ";
  switch( Result ) {
   case( kOK ):           *f_log << "optimal"; break;
   case( kStopTime ):     *f_log << "max time"; break;
   case( kStopIter ):     *f_log << "max iter"; break;
   case( kInfeasible ):   *f_log << "infeasible"; break;
   case( kUnbounded ):    *f_log << "unbounded"; break;
   case( kLowPrecision ): *f_log << ( f_MP_fault ? "inexact master problem"
                                                 : "inexact oracle" ); break;
   case( kCutOff ):       *f_log << "cutoff"; break;
   default:               *f_log << "error";
   }
  // with no point of the domain found the function is undefined at the
  // stability center, whatever value the reference has
  if( ( Result != kInfeasible ) && ( Result != kUnbounded ) ) {
   *f_log << " ~ Fi* = " << def;
   pval( *f_log , rs( UpFiLmb.back() == INFshift ? INFshift
                                                 : UpRifFi.back() ) );
   }
  *f_log << std::endl;

  // the evaluations above are those of the components the master problem
  // sees: when these are groups, each of them has cost one evaluation per
  // member, and that is the number to compare with a disaggregated run
  if( ! v_groups.empty() ) {
   long members = 0;
   for( const auto & g : v_groups )
    members += g->get_member_evaluations();
   *f_log << "        " << v_groups.size() << " groups, "
          << members << " evaluations of their members" << std::endl;
   }

  if( PoolSep )
   *f_log << "        pools: " << f_pool_rows << " rows recovered, "
          << f_pool_nss << " iterations without oracle" << std::endl;

  // what has happened to the vertical items [see get_vertical_stats()]
  if( f_vrt.generated || f_vrt.full ) {
   const auto flags = f_log->flags();
   const auto precision = f_log->precision();
   *f_log << "        vertical: " << f_vrt.generated << " new ("
          << f_vrt.regenerated << " again) of " << f_vrt.rows << " rows, "
          << f_vrt.removed << " removed, " << f_vrt.freed << " freed, "
          << f_vrt.deleted << " deleted, "
          << f_vrt.aggregated << " in " << f_vrt.aggregates
          << " aggregates, " << std::fixed << std::setprecision( 1 )
          << 100 * f_vrt.max_share << "% of the slots at most" << std::endl;
   f_log->flags( flags );
   f_log->precision( precision );
   *f_log << "        bundle full: " << f_vrt.full << " times in "
          << f_vrt.full_cmps << " components; null steps: longest run "
          << f_vrt.ns_run << ", " << f_vrt.ns_run_vert << " vertical of "
          << "its " << f_vrt.ns_run_rows << " rows" << std::endl;
   }
  }

 if( f_log && ( LogVerb >= 1 ) ) {
  const auto flags = f_log->flags();
  const auto precision = f_log->precision();
  *f_log << std::defaultfloat << std::setprecision(17)
         << "BUNDLESTAT calls " << SCalls << " iterations " << ParIter
         << " evaluations " << tot_NrEvls << " seconds " << get_elapsed_time()
         << " evaluation_wall_seconds " << tot_time << std::endl;
  f_log->flags(flags);f_log->precision(precision);
 }
 leave.dismiss();
 unlock();  // unlock the mutex

 return( Result );

 }  // end( BundleSolver::compute )

/*--------------------------------------------------------------------------*/

bool BundleSolver::reevaluates_centre( Index done ) const
{
 // not at the first call, not if the bundle is emptied at every call and
 // not with integer Variable, which compute() reads in the same way
 if( ( ! ( FrcLstSS & 4 ) ) || ( done < 1 ) || ( RstAlgPrm & RstCmp ) )
  return( false );

 if( IntVars && MasterPB )
  for( Index i = 0 ; i < NumVar ; ++i )
   if( LamVcblr[ i ]->is_integer() )
    return( false );

 return( true );

 }  // end( BundleSolver::reevaluates_centre )

/*--------------------------------------------------------------------------*/

bool BundleSolver::reevaluate_centre( double & tot_time , long & tot_NrEvls )
{
 // the non-easy components whose value at the centre is not known; out of
 // the linear Constraint the value of the centre is not finite anyway, and
 // the first trial point with a finite value becomes the centre
 if( ! f_lc_lmb_ok )
  return( true );

 bool some = false;
 for( Index k = 0 ; k < NrFi ; ++k )
  if( ( ! ( NrEasy && IsEasy[ k ] ) ) && ( UpFiLmb[ k ] == INFshift ) ) {
   some = true;
   break;
   }
 if( ! some )
  return( true );

 BLOG( 1 , "            Recomputing the stability centre" << std::endl );

 // the same preparation as the final recomputation in compute()
 UpFiLmb1 = UpFiLmb;
 LwFiLmb1 = LwFiLmb;
 Fi0Lmb1 = Fi0Lmb;
 f_lc_lmb1_ok = f_lc_lmb_ok;
 UpTrgt = UpFiLmb1.back();
 LwTrgt = LwFiLmb1.back();

 FiStatus.assign( NrFi , kOK );
 for( Index k = 0 ; k < NrFi ; ++k )
  if( ( ! ( NrEasy && IsEasy[ k ] ) ) && ( UpFiLmb[ k ] == INFshift ) )
   FiStatus[ k ] = kUnEval;

 for( Index i = 0 ; i < NumVar ; i++ )
  LamVcblr[ i ]->set_value( Lambda[ i ] );

 CurrNrEvls.assign( NrFi , Index( 0 ) );
 MPchgs = 0;

 // neither the time limit nor a second evaluation: a component stopped
 // by the time would leave the centre with an unknown value, and InnerLoop(
 // true ) adds nothing to the bundle, so that a second one would repeat
 // the first; the limits, of the BundleSolver and of the components, are
 // then given back, also if a component throws
 const auto max_time = MaxTime;
 const auto max_evls = MaxNrEvls;
 const bool timed = ( max_time < INFshift );
 Index cnt = 0;
 auto start = std::chrono::system_clock::now();
 {
  OnExit back( [ this , max_time , max_evls , timed ]() {
   f_reeval = false;
   MaxNrEvls = max_evls;
   MaxTime = max_time;
   if( timed )
    for( Index k = 0 ; k < NrFi ; ++k )
     if( ! ( NrEasy && IsEasy[ k ] ) )
      v_c05f[ k ]->set_par( dblMaxTime , own_time_limit( *v_c05f[ k ] ) );
   } );

  if( timed ) {
   MaxTime = INFshift;
   for( Index k = 0 ; k < NrFi ; ++k )
    if( ! ( NrEasy && IsEasy[ k ] ) ) {
     own_time_limit( *v_c05f[ k ] );
     v_c05f[ k ]->set_par( dblMaxTime , INFshift );
     }
   }
  MaxNrEvls = 1;
  f_reeval = true;

  cnt = InnerLoop( true );
  }

 auto end = std::chrono::system_clock::now();
 std::chrono::duration< double > elapsed = end - start;

 tot_time += elapsed.count();
 tot_NrEvls += std::accumulate( CurrNrEvls.begin() , CurrNrEvls.end() , 0 );

 if( Result == kError ) {
  BLOG( 1 , " ~ stop (error at the stability centre)" << std::endl );
  return( false );
  }

 // InnerLoop() looks for an unbounded component in UpFiLmb1 only
 for( Index k = 0 ; k < NrFi ; ++k )
  if( UpFiLmb[ k ] == -INFshift ) {
   BLOG2( 1 , f_convex , " ~ stop (Fi = -INF)" << std::endl );
   BLOG2( 1 , ! f_convex , " ~ stop (Fi = INF)" << std::endl );
   Result = kUnbounded;
   return( false );
   }

 if( UpFiLmb.back() < UpFiBest )
  UpFiBest = UpFiLmb.back();

 CmptdinL = ( cnt == NrFi - NrEasy );

 // the value at the centre is known: it becomes the reference value
 if( UpFiLmbdef == NrFi + 1 )
  GotoLambda();

 return( true );

 }  // end( BundleSolver::reevaluate_centre )

/*--------------------------------------------------------------------------*/
/*-------------------------- OTHER INITIALIZATIONS -------------------------*/
/*--------------------------------------------------------------------------*/

void BundleSolver::set_Block( Block * block )
{
 f_box_ok = false;  // a new Block, a new box [see box_of()]

 if( f_Block == block )  // registering to the same Block
  return;                // cowardly and silently return

 if( f_Block ) {  // changing from a previous oracle - - - - - - - - - - - - -
                 // - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
  restore_time_limits();  // the components have their own time limit back
  guts_of_destructor();   // deallocate memory
  DeleteMPB();            // and the master problem goes with its Block
  }

 Solver::set_Block( block );  // attach to the new Block

 if( ! f_Block )  // that was actually clearing the Block
  return;         // all done

 /* Immediately create the MasterProblemBlock. This is needed because
  * in this phase two things will happen involving MPB:
  *   - it will populate the structure needed for the master problem
  *     using all the information coming from the Block;
  *   - it will silently register itself as father of the easy components.
  *     This is needed because MPB will have to respond to all the
  *     Modifications affecting such components, and hence must be informed.
 .*/
 CreateMPB();

 // lock the Block - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 //- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

 // the Block is given back however this method is left, also by one of
 // the exceptions that refuse a Block below
 BlockLock lck( f_Block , f_id );
 if( ! lck )
  throw( std::runtime_error(
             "BundleSolver::set_Block: unable to lock the Block" ) );

 // generate the abstract representation
 f_Block->generate_abstract_variables();
 f_Block->generate_abstract_constraints();
 f_Block->generate_objective();

 /* Two types of block can be handled by the BundleSolver:

     1. Only one single non-smooth function
     2. a sum of some non-smooth functions

    The algorithm here developed aims at solving non-constrained non-smooth
    optimization. The block can have box constraints at the most.
    It is expected the block to have in the first case a FRealObjective
    whose the function is a C05Function one and having no children, while in
    the second case a FRealObjective one whose the function is a
    LinearFunction and having as many sub-blocks as the number of components.
    In the latter case, each sub-block must not contain any Variable or
    Constraint. cVariable may have a lower and upper bound. If the lower
    bound  has a finite value, it must be 0. */

 /* A sub-Block that this Solver has been told to ignore [see
    Solver::set_excluded_blocks()] is not a component of the sum-function:
    whoever installed the exclusion list is taking care of it by other means,
    as BendersDecompositionSolver does with the subproblems it has moved
    inside a BendersBFunction, and the Block is scanned as if it were not
    there. */

 std::vector< Block * > sb;
 sb.reserve( f_Block->get_number_nested_Blocks() );
 for( auto blk : f_Block->get_nested_Blocks() )
  if( ! is_excluded( blk ) )
   sb.push_back( blk );

 if( sb.empty() ) {  // no sub-Block
  // the objective function of the Block must be a C05Function  - - - - - - -

  auto obj = memo_cast< FRealObjective * >( f_Block->get_objective() );
  if( ! obj )
   throw( std::invalid_argument(
              "BundleSolver::set_Block: "
              "objective is not a FRealObjective" ) );

  auto c05f = memo_cast< C05Function * >( obj->get_function() );
  if( ! c05f )
   throw( std::invalid_argument(
              "BundleSolver::set_Block: "
              "the objective is not a C05Function" ) );

  f_convex = c05f->is_convex();
  if( ( ! f_convex ) && ( ! c05f->is_concave() ) )
   throw( std::invalid_argument(
              "BundleSolver::set_Block: "
              "only convex or concave objectives allowed" ) );

  if( ( f_convex && ( obj->get_sense() == Objective::eMax ) ) ||
      ( ( ! f_convex ) && ( obj->get_sense() == Objective::eMin ) ) )
   throw( std::invalid_argument(
              "BundleSolver::set_Block: "
              "can only minimize convex / maximize concave" ) );
  v_c05f.push_back( c05f );
  v_c05w.push_back( 1 );  // the Objective of f_Block itself
  f_lf = nullptr;
  f_qf = nullptr;
  }
 else {  // there are sub-Block
  // the objective function of the block must be a LinearFunction- - - - - - -

  if( ! f_Block->get_objective() ) {  // there is no Objective
   f_lf = nullptr;
   f_qf = nullptr;
   }
  else {
   auto obj = memo_cast< FRealObjective * >( f_Block->get_objective() );
   if( ! obj )
    throw( std::logic_error(
               "BundleSolver::set_Block: "
               "the objective is not a real function" ) );

   if( ! obj->get_function() ) { // the FRealObjective has no Function
    f_lf = nullptr;
    f_qf = nullptr;
    }
   else {
    f_lf = memo_cast< LinearFunction * >( obj->get_function() );
    f_qf = f_lf ? nullptr
                : memo_cast< DQuadFunction * >( obj->get_function() );

    if( ( ! f_lf ) && ( ! f_qf ) )
     throw( std::logic_error(
                "BundleSolver::set_Block: "
                "the objective is neither a LinearFunction nor a "
                "DQuadFunction" ) );

    if( f_lf && ( ! f_lf->get_num_active_var() ) )
     f_lf = nullptr;  // the LinearFunction has no Variable

    }
   }

  v_c05f.resize( sb.size() );
  v_c05w.resize( sb.size() );

  for( Index i = 0 ; i < sb.size() ; ++i ) {  // for each sub-block
   // the objective function of each sub-block must be a C05Function - - - - -

   auto obj = memo_cast< FRealObjective * >( sb[ i ]->get_objective() );
   if( ! obj )
    throw( std::logic_error(
               "BundleSolver::set_Block: sub-Block "
               "objective is not a real function" ) );

   auto c05f = memo_cast< C05Function * >( obj->get_function() );
   if( ! c05f )
    throw( std::logic_error(
               "BundleSolver::set_Block: sub-Block "
               "objective is not a C05Function" ) );

   // all have to be the same convexity - - - - - - - - - - - - - - - - - - -
   v_c05f[ i ] = c05f;
   v_c05w[ i ] = sb[ i ]->get_objective_weight();
   if( ! i )
    f_convex = c05f->is_convex();
   else
    if( c05f->is_convex() != f_convex )
     throw( std::invalid_argument(
                "BundleSolver::set_Block: "
                "objectives must be all convex or all concave" ) );

   // all have to be max/min in the right way- - - - - - - - - - - - - - -
   if( ( ! f_convex ) && ( ! c05f->is_concave() ) )
    throw( std::invalid_argument(
               "BundleSolver::set_Block: "
               "only convex or concave objectives allowed" ) );

   if( ( f_convex && ( obj->get_sense() == Objective::eMax ) ) ||
       ( ( ! f_convex ) && ( obj->get_sense() == Objective::eMin ) ) )
    throw( std::invalid_argument(
               "BundleSolver::set_Block: "
               "can only minimize convex / maximize concave" ) );

   // nephews are not allowed- - - - - - - - - - - - - - - - - - - - - - - - -
   if( sb[ i ]->get_nested_Blocks().size() )
    throw( std::logic_error(
               "BundleSolver::set_Block: "
               "nephew sub-Blocks are not allowed" ) );

   // Variable not allowed - - - - - - - - - - - - - - - - - - - - - - - - - -
   if( ! sb[ i ]->get_static_variable_groups().empty() )
    throw( std::logic_error(
               "BundleSolver::set_Block: "
               "static Variable in sub-Block are not allowed" ) );

   if( ! sb[ i ]->get_dynamic_variable_groups().empty() )
    throw( std::logic_error(
               "BundleSolver::set_Block: "
               "dynamic Variable in sub-Block are not allowed" ) );

   // neither are Constraint - - - - - - - - - - - - - - - - - - - - - - - - -
   if( ! sb[ i ]->get_static_constraint_groups().empty() )
    throw( std::logic_error(
               "BundleSolver::set_Block: "
               "static Constraint in sub-Block are not allowed" ) );

   if( ! sb[ i ]->get_dynamic_constraint_groups().empty() )
    throw( std::logic_error(
               "BundleSolver::set_Block: "
               "dynamic Constraint in sub-Block are not allowed" ) );
   }  // end( for each sub-Block )
  }  // end( there are sub-Block )

 /* A separable quadratic 0-th component is carried by the master in its
  * stabilization [see MasterProblemBlock::set_zeroth_quadratic()], which is
  * why it costs nothing; its rho needs f_convex, read from the sub-Block
  * above, which is why this comes after them [see
  * read_zeroth_quadratic()]. */

 if( f_qf ) {
  read_zeroth_quadratic();

  if( ! f_qf->get_num_active_var() ) {  // no Variable: no component
   f_qf = nullptr;
   f_rho0.clear();
   }
  }

 // build LamVcblr as the union of "active" Variables across all v_c05f[ h ]
 // (and f_lf, if any), in first-encounter order. Each v_c05f[ h ] is
 // allowed to expose either the full union (dense path) or a strict
 // subset (sparse path) of LamVcblr. v_local2global[ h ] records,
 // for each h, the index in LamVcblr of h's i-th active Variable in the
 // order get_linearization_coefficients writes them, and is left empty
 // when the sparse path is not needed.- - - - - - - - - - - - - - - - - -
 //- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

 Lambda2Idx.clear();
 LamVcblr.clear();
 v_ref_count.clear();
 v_local2global.assign( v_c05f.size() , {} );
 f_sparse_lambda = false;

 auto register_active = [ & ]( C05Function * f ,
                               std::vector< Index > * map_out ) {
  const Index loc_NV = f->get_num_active_var();
  if( map_out )
   map_out->reserve( loc_NV + 1 );
  auto it_end = std::as_const( f )->end();
  for( auto it_v = std::as_const( f )->begin() ; it_v != it_end ; ++it_v ) {
   auto p = static_cast< ColVariable * >( & ( *it_v ) );
   auto [ jt , inserted ] = Lambda2Idx.try_emplace( p , LamVcblr.size() );
   if( inserted ) {
    LamVcblr.push_back( p );
    v_ref_count.push_back( 1 );
    }
   else
    ++v_ref_count[ jt->second ];
   if( map_out )
    map_out->push_back( jt->second );
   }
  };

 v_qf2global.clear();
 if( auto z0 = zeroth_component() )
  register_active( z0 , f_qf ? & v_qf2global : nullptr );

 for( Index i = 0 ; i < v_c05f.size() ; ++i )
  register_active( v_c05f[ i ] , & v_local2global[ i ] );

 NumVar = LamVcblr.size();

 // detect whether any v_c05f[ h ] (or f_lf) exposes a proper subset of
 // LamVcblr, or the full set in a non-identity order. In both cases
 // switch to the sparse Lambda path.
 if( f_lf && f_lf->get_num_active_var() != NumVar )
  f_sparse_lambda = true;
 for( Index h = 0 ; ! f_sparse_lambda && h < v_local2global.size() ; ++h ) {
  const auto & m = v_local2global[ h ];
  if( m.size() != NumVar ) {
   f_sparse_lambda = true;
   break;
   }
  for( Index i = 0 ; i < NumVar ; ++i )
   if( m[ i ] != i ) {
    f_sparse_lambda = true;
    break;
    }
  }

 if( f_sparse_lambda ) {
  // sanity: f_lf must cover the full LamVcblr in identity order when
  // sparse is engaged, otherwise the f_lf gather paths would also need
  // translation. Typical sparse-producing callers leave f_lf == nullptr
  // (the linear term is empty), so this check is mostly defensive.
  if( f_qf )
   throw( std::logic_error(
       "BundleSolver::set_Block: the quadratic 0-th component is only "
       "supported with the dense Lambda, every Variable being active in "
       "it in the same order" ) );

  if( f_lf ) {
   if( f_lf->get_num_active_var() != NumVar )
    throw( std::logic_error(
               "BundleSolver::set_Block: "
               "sparse Lambda mode requires f_lf to cover "
               "the full union of active variables" ) );
   auto v = f_lf->begin();
   for( auto vi = LamVcblr.begin() ; vi != LamVcblr.end() ; ++v , ++vi )
    if( static_cast< ColVariable * >( & ( *v ) ) != *vi )
     throw( std::logic_error(
                "BundleSolver::set_Block: "
                "sparse Lambda mode requires f_lf to follow "
                "the LamVcblr order" ) );
   }

  // each v_c05f[ h ]'s active Variables must be presented in an order
  // that is strictly increasing with respect to their position in
  // LamVcblr (= first-encounter order in the union across all v_c05f
  // and f_lf). If the caller broke this invariant, throw rather than
  // silently sort the dual pairs. The terminator Inf< Index >() at the
  // end of each map makes its .data() usable as an Inf-terminated index
  // array by the gather paths.
  for( Index h = 0 ; h < v_local2global.size() ; ++h ) {
   auto & m = v_local2global[ h ];
   for( Index li = 1 ; li < m.size() ; ++li )
    if( m[ li ] <= m[ li - 1 ] )
     throw( std::logic_error(
                "BundleSolver::set_Block: sparse Lambda mode: "
                "v_c05f[" + std::to_string( h ) + "] active Variables are "
                "not in strictly increasing LamVcblr order; the caller "
                "must present dual pairs sorted by global Variable "
                "position" ) );
   m.push_back( Inf< Index >() );
   }
  }
 else {
  // dense path: drop the per-component maps, the global lookup, and the
  // refcount. This is just defensive — the maps would all be the
  // identity, but we avoid keeping ~ f_nsb * NumVar of redundant Index
  // data live.
  v_local2global.clear();
  v_local2global.shrink_to_fit();
  Lambda2Idx.clear();
  Lambda2Idx.rehash( 0 );  // shrink the bucket array to 0
  v_ref_count.clear();
  v_ref_count.shrink_to_fit();
  }

 // if some Variable are present, they are of the ColVariable type - - - - - -
 //- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

 Index NumBVar = 0;  // count the number of Variable in the Block
 for( auto groups : { & f_Block->get_static_variable_groups() ,
		      & f_Block->get_dynamic_variable_groups() } )
  for( const auto & group : *groups ) {
   if( ! group )
    continue;
   if( ! group->elements_are< ColVariable >() )
    throw( std::logic_error(
               "BundleSolver::set_Block: "
               "some Variable is not a ColVariable" ) );
   NumBVar += group->get_num_elements();
   }

 if( NumBVar < NumVar )
  throw( std::logic_error(
             "BundleSolver::set_Block: "
             "too few ColVariable in the Block" ) );

 // check that the Variable in the Block agree with that in the C05Function- -
 //- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

 std::vector< ColVariable * > LamBVcblr( NumBVar );

 Index cnt = 0;
 for( auto groups : { & f_Block->get_static_variable_groups() ,
		      & f_Block->get_dynamic_variable_groups() } )
  for( const auto & group : *groups )
   if( group )
    group->for_each_as< ColVariable >( [ & ]( ColVariable & sv ) {
      LamBVcblr[ cnt++ ] = & sv; } );

 // these are the Block variables
 std::sort( LamBVcblr.begin() , LamBVcblr.end() );

 // these are the Objective variables, of the first sub-Block only
 std::vector< ColVariable * > LamVcblrO( LamVcblr );
 std::sort( LamVcblrO.begin() , LamVcblrO.end() );

 if( ! std::includes( LamBVcblr.begin() , LamBVcblr.end() ,
                      LamVcblrO.begin() , LamVcblrO.end() ) )
  throw( std::logic_error(
             "BundleSolver::set_Block: "
             "some ColVariable in C05Function are not in the Block" ) );

 LamVcblrO.clear();
 LamBVcblr.clear();

 // read information about the C05Function - - - - - - - - - - - - - - - - - -
 //- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

 NrFi = v_c05f.size();

 // check if there are "easy" components and deal with them- - - - - - - - - -
 //- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

 NrEasy = 0;
 if( DoEasy ) {
 // retrieve the ComputeConfig for the "easy" components, if any
 ComputeConfig * eCC = nullptr;
 if( ! EasyCfg.empty() ) {
  auto cfg = Configuration::deserialize( EasyCfg );
  if( ! ( eCC = dynamic_cast< ComputeConfig * >( cfg ) ) )
   delete cfg;
  }

 IsEasy.resize( NrFi , 0 );
 auto NEit = NoEasy.begin();
 for( Index k = 0 ; k < NrFi ; ++k ) {
  // check if component k is marked as being forbidden to be easy (this
  // assumes NoEasy ordered in increasing sense and without duplications)
  if( ( NEit != NoEasy.end() ) && ( Index( *NEit ) == k ) ) {
   ++NEit;
   continue;
  }

  // check if the class of component k is forbidden to be easy
  if( ! NoEasyCls.empty() )
   if( auto cb = component_Block( k ) )
    if( std::find( NoEasyCls.begin() , NoEasyCls.end() ,
		   cb->classname() ) != NoEasyCls.end() )
     continue;

   auto LagB = memo_cast< LagBFunction * >( v_c05f[ k ] );
   if( LagB ) {
    auto MILPs = new MILPSolver();
    try {  // check if the inner Block of the LagBFunction is all-linear
     // do this by trying to register the MILPSolver to the inner Block; if
     // the operation succeeds than the component may be easy (provided that
     // also all variables are continuous), otherwise it surely is not,
     // which is captured by the fact that exception is thrown; note that
     // [MILP]Solver::set_Block() does *not* call Block::register_Solver(),
     // which therefore may have to be done later
     MILPs->set_Block( LagB->get_inner_block() );
     // the component is easy only if it is a real LP: all variables are
     // continuous and there is no quadratic constraint (the master problem
     // cannot absorb quadratic rows; also, with them the coefficient matrix
     // is stored row-wise, while GetBDesc() hands the master the column-wise
     // description, see GetBNC())
     // a component whose sub-Block has a weight [see v_c05w] is not easy:
     // the master would have to multiply by it both the Objective of the
     // inner Block and its coupling with the multipliers, while as a hard
     // component it has it in its linearizations; nor is one whose
     // LagBFunction has a weight of its own (e.g., the probability of the
     // scenario of a unit that a recursive LagrangianDualSolver makes a
     // component), which multiplies the Objective of the inner Block in
     // the value of the LagBFunction and which the master, that registers
     // the inner Block as a sub-Block of its own, would not see
     if( ( ! MILPs->get_num_integer_vars() ) &&
	 ( ! MILPs->get_numquadrows() ) && ( cw( k ) == 1 ) &&
	 ( LagB->get_objective_weight() == 1 ) ) {
      // the master registers the inner Block of the easy component as a
      // sub-Block and reads its Objective whole, constant term included,
      // so nothing of its value has to be compensated for from outside
      IsEasy[ k ] = MILPs;
      ++NrEasy;
      }
    }
   catch( ... ) {  // exception means that something nonlinear is there
    }
   delete MILPs;
   }
  }

 if( ! NrEasy )
  IsEasy.clear();
 else {
  // with every component easy the master problem is the problem itself:
  // there is no bundle to build and no stopping test to pass, so the master
  // is built with no stabilization [see master_stabilization()], solved
  // once, and its solution is the answer
  if( NrEasy == NrFi )
   BLOG( 1 , "all the components are easy: the master problem is the problem"
             << std::endl );

 // ComputeConfig-ure the easy components: clone eCC once per component
 // that needs the shared template, except for the last such component
 // which receives eCC by ownership transfer (saving one clone + delete)
 Index last_using_eCC = NrFi;
 if( eCC )
  for( Index k = 0 ; k < NrFi ; ++k )
   if( IsEasy[ k ] &&
       ( k >= Index( CmpCfg.size() ) || CmpCfg[ k ].empty() ) )
    last_using_eCC = k;

 if( eCC || ( ! CmpCfg.empty() ) )
  for( Index k = 0 ; k < NrFi ; ++k ) {
   if( ! IsEasy[ k ] )
    continue;

   ComputeConfig * cfg = nullptr;
   if( ( k < Index( CmpCfg.size() ) ) && ( ! CmpCfg[ k ].empty() ) ) {
    auto tcfg = Configuration::deserialize( CmpCfg[ k ] );
    if( ! ( cfg = dynamic_cast< ComputeConfig * >( tcfg ) ) )
      delete tcfg;
   }

   if( ( ! cfg ) && eCC ) {
    if( k == last_using_eCC ) {
     cfg = eCC;
     eCC = nullptr;
     }
    else
     cfg = eCC->clone();
    }

   if( cfg )
    v_c05f[ k ]->set_ComputeConfig( cfg );
  }

 }

 delete eCC;  // no-op when ownership has been transferred above

 }  // end( if( DoEasy ) )

 // configure all non-easy components- - - - - - - - - - - - - - - - - - - - -
 //- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 // if the non-easy ComputeConfig is provided, apply it.
 //
 // in all cases, set the global pool size, *after* having configured them,
 // since the non-easy ComputeConfig may have just set it: BundleSolver
 // ensures that the size of the global pool is *at least* BPar2 (which is
 // at least 2) by increasing it if it is below. this means that:
 // - BundleSolver never *decreases* the size of the global pool
 // - BundleSolver only uses the first BPar2 linearizations in each global
 //   pool; if there are more, the other ones are ignored
 //
 // meanwhile, also set the accuracy of multipliers: the GBS master is a
 // generic [MILP]Solver attached to a MasterProblemBlock, whose effective
 // accuracy is bounded by the back-end (e.g. ~1e-8 for Gurobi barrier);
 // we therefore give the C05Function some slack with MltEps
 const double eps = MltEps;

 vBPar2.resize( NrFi + 1, 0 );
 InvItemVcblr.resize( NrFi );
 v_lin_shift.assign( NrFi , std::vector< double >() );

 // retrieve the ComputeConfig for the non-easy components, if any
 ComputeConfig * hCC = nullptr;
 if( ! HardCfg.empty() ) {
  auto cfg = Configuration::deserialize( HardCfg );
  if( ! ( hCC = dynamic_cast< ComputeConfig * >( cfg ) ) )
   delete cfg;
  }

 // mirror of the trick used above for eCC: the last hard component that
 // would borrow hCC takes it by ownership instead, sparing one clone
 Index last_using_hCC = NrFi;
 if( hCC )
  for( Index k = 0 ; k < NrFi ; ++k )
   if( ( ! NrEasy || ! IsEasy[ k ] ) &&
       ( k >= Index( CmpCfg.size() ) || CmpCfg[ k ].empty() ) )
    last_using_hCC = k;

 for( Index k = 0 ; k < NrFi ; ++k ) {
  if( NrEasy && IsEasy[ k ] )
   continue;

  // ComputeConfig-ure the non-easy component
  ComputeConfig * cfg = nullptr;
  if( ( k < Index( CmpCfg.size() ) ) && ( ! CmpCfg[ k ].empty() ) ) {
   auto tcfg = Configuration::deserialize( CmpCfg[ k ] );
   if( ! ( cfg = dynamic_cast< ComputeConfig * >( tcfg ) ) )
    delete tcfg;
   }

  if( ( ! cfg ) && hCC ) {
   if( k == last_using_hCC ) {
    cfg = hCC;
    hCC = nullptr;
    }
   else
    cfg = hCC->clone();
   }

  if( cfg )
   v_c05f[ k ]->set_ComputeConfig( cfg );

  // ensure that the accuracy of multipliers is at least eps
  if( v_c05f[ k ]->get_dbl_par( C05Function::dblAAccMlt ) > eps )
   v_c05f[ k ]->set_par( C05Function::dblAAccMlt , eps );

  // manage the global pool size
  Index gps = v_c05f[ k ]->get_int_par( C05Function::intGPMaxSz );
  // force the global pool size to be *at least* BPar2 (>= 2 [see
  // set_par()])
  if( gps < BPar2 )
   v_c05f[ k ]->set_par( C05Function::intGPMaxSz , int( BPar2 ) );
  vBPar2.back() += BPar2;
  vBPar2[ k ] = BPar2;

  InvItemVcblr[ k ].resize( vBPar2[ k ] , InINF );
  }

 delete hCC;  // no-op when ownership has been transferred above

 // set the component-specific string parameters, if any - - - - - - - - - - -
 //- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

 if( ! v_C05_SPAR_Names.empty() ) {
  if( v_C05_SPAR_Names.size() > v_C05_SPAR_Vals.size() )
   throw( std::logic_error(
              "BundleSolver::set_Block: "
              "vstr_C05_SPAR_Names.size() > vstr_C05_SPAR_Vals.size()" ) );

  for( Index k = 0 ; k < NrFi ; ++k ) {
   ComputeConfig Ck;
   Ck.set_diff( true );
   Ck.set_relax( true );
   auto Vit = v_C05_SPAR_Vals.begin();
   for( const auto & name : v_C05_SPAR_Names ) {
    auto par = ps_insert( *(Vit++) , "_" + std::to_string( k ) );
    if( ( name.size() > 4 ) && ( name.substr( 0 , 4 ) == "vstr" ) )
     Ck.set_par( std::string( name ) ,
                 std::vector< std::string >( { par } ) );
    else
     Ck.set_par( std::string( name ) , std::move( par ) );
    }

   v_c05f[ k ]->set_ComputeConfig( & Ck );
   }
  }

 // aggregate the non-easy components, if so required - - - - - - - - - - - -
 //- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

 if( CmpAggr > 0 )
  aggregate_components();

 // allocate memory- - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 //- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

 t = tInit;
 Prevt = NaNshift;
 f_t_ref_due = true;  // and its reference value [see intTScale]
 f_t_abs = false;

 Lambda.resize( NumVar );    // the default starting point
 Lambda1.resize( NumVar );   // the tentative point

 if( MaxSol > 1 )  // best point found so far
  LmbdBst.resize( NumVar );

 OOBase.resize( vBPar2.back() , Inf< SIndex >() );
 Xtra.assign( vBPar2.back() , 0 );
 // counter for eliminating outdated items: Inf< SIndex >() means empty

 ItemVcblr.resize( vBPar2.back() , std::make_pair( InINF , InINF ) );

 NrItems.resize( NrFi + 1 , 0 );
 FrFItem.resize( NrFi , 0 );
 MaxItem.resize( NrFi , 0 );
 FictLB.assign( NrFi , false );  // no fictitious LB installed yet

 FreList = {};
 whisZ.resize( NrFi , InINF );
 Zvalid.resize( NrFi , false );
 ZVert.resize( NrFi );
 Zformed.resize( NrFi , false );

 CurrNrEvls.resize( NrFi , 0 );

 FiStatus.resize( NrFi , kUnEval );
 TrueLB = false;

 UpFiBest = INFshift;      // best, ...
 UpRifFi.resize( NrFi + 1 , 0 );  // and reference Fi() values
 RifeqFi = false;                 // reference values != UpFiLmb
 UpFiLmb1.resize( NrFi + 1 );     // upper and lower function value
 LwFiLmb1.resize( NrFi + 1 );     // ... at the tentative point
 UpFiLmb.resize( NrFi + 1 ,  INFshift );  // upper
 LwFiLmb.resize( NrFi + 1 , -INFshift );  // ... and lower Fi-value
 UpFiLmbdef = LwFiLmbdef = 0;             // ... at the current point
 LowerBound.resize( NrFi + 1 , -INFshift );  // global lower bounds
 f_global_LB = -INFshift;         // algorithmic global LB
 f_box_LB = -INFshift;            // and the one of box_lower_bound()
 f_encl_g.clear();                // and the minorant of the enclosure

 vStar.resize( NrFi + 1 , 0 );
 whisG1.resize( NrFi , InINF );  // no representative yet

 Result = kError;
 SSDone = false;

 // the Constraint can be BoxConstraint, LB0Constraint and NNConstraint,
 // which make the box of Lambda [see effective_bounds()], and any other
 // Constraint the Solver of a primal master can read, which then hosts the
 // Block [see host_Block()]; for the dual master they have to be
 // FRowConstraint with a LinearFunction of the ColVariable in Lambda, which
 // it has as rows [see read_linear_constraints()] - - - - - - - - - - - - - -
 //- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

 f_host = host_Block();
 v_host_x.clear();
 read_linear_constraints();

 // initialize the MasterProblemBlock - - - - - - - - - - - - - -  - - - - - -
 // - - - -  - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

 InitMPB();
 reset_level_stabilization();

 // install the per-coordinate box L <= Lambda <= U on the dual master, so that
 // the proximal direction d* = Lambda1 - Lambda is projected onto the feasible
 // Lambda region (exactly the box FormLambda1 clamps Lambda1 against). Without
 // it the dual MasterProblemBlock returns the *unconstrained* d* = -t z*,
 // which inflates || z* || (and hence v*) and stalls the bundle on finite
 // optima. The effective bounds combine the
 // ColVariable's own bounds with any supported active bound constraint;
 // set_box() treats any non-finite entry as "no bound" (the matching slack
 // stays fixed to 0)
 if( MasterPB ) {
  std::vector< double > Lbox( NumVar ) , Ubox( NumVar );
  for( Index i = 0 ; i < NumVar ; ++i ) {
   const auto & bounds = box_of( i );
   Lbox[ i ] = bounds.first;
   Ubox[ i ] = bounds.second;
   }
  MasterPB->set_box( Lbox , Ubox );
  }

 // and the linear Constraint of the Block, if the master does not host it
 if( ( ! f_host ) && ( ! v_lc_A.empty() ) )
  MasterPB->set_linear_constraints( v_lc_A , v_lc_l , v_lc_u );

 // After the physical representation have been cretaed into the MPB, register
 // the solver. This will allow also solver using abstract representation to
 // correctly generate it.
 MasterPB->register_Solver( std::string( MPBSolverCfg ) );
 f_MPS = nullptr;  // its accuracies are to be looked at anew
 f_own_time.clear();

 // the Solver of the master is born here, after set_log() may have been
 // called: it gets the log now [see set_log()]
 if( const auto slv = master_solver() )
  slv->set_log( f_log );

 // the master hosts the Block only now: its Solver locks the master when it
 // is registered, sub-Block included, and the Block is locked here; it then
 // loads the problem again at its first compute() [see
 // MasterProblemBlock::set_hosted_Block()]
 rebind_host();

 // cleanup easy-component caches - - - - - - - - - - - - - - - - - - - - - -
 // - - - -  - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 // now that the MPSolver has read all the information it needs out of the
 // MILPSolver, cleanup all un-necessary data; note that clear_problem() tells
 // which data to delete with exactly the same bit mapping as DoEasy tells
 // which to keep, hence an xor works; the first bit gets zeroed (hence
 // ultimately set to 1) so that the coefficient matrix is always discarded,
 // as changing it is not managed by the MPSolver (and neither really is by
 // MILPSolver, currently)
 //
 // note that if "easy" components are fully static one may want to get rid
 // of the MILPSolver entirely; however, if new variables are added then
 // GetADesc() can be called, which relies on the MILPSolver. getting rid of
 // the MILPSolver would require knowing that the variables set is also
 // static, which would require one parameter; doable, but not now

 if( NrEasy && MasterPB ) {
  // The easy sub-Block is solved as part of the master MP, so the bulk
  // of the cleanup happens through the master Solver. No dedicated
  // per-easy clear_problem is needed here: the master Solver will
  // re-ingest the easy sub-Block on the next compute() through the
  // Modification it has already received.
  }

 // reset algorithm  - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 // - - - -  - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 // note: this has to be done before the next step since it sets Lambda, and
 //       if linearizations are added to the bundle their linearization error
 //       depends on Lambda

 ReSetAlg( RstAlgPrm );  // Lambda is reset inside

 // deal with existing linearizations- - - - - - - - - - - - - - - - - - - - -
 // - - - -  - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 // if BPar7 & 8, read from all the C05Function and immediately add to the
 // master problem each and every linearization found in their global pools
 //
 // otherwise read from all the C05Function and mark into InvItemVcblr each
 // and every linearization found in their global pools
 //
 // note that if ( BPar7 & 3 ) == 3 (2 being handled as 1), BundleSolver
 // will happily delete from the global pool any linearization it deletes
 // from the bundle; yet we do not immediately delete existing
 // linearizations from the global pools here.
 // these will likely be overwritten during the optimization, and if memory
 // is a problem they can be cleaned up by the user before set_Block() is
 // called. besides, in many scenarios there will be no linearizations anyway
 //
 // however, if ( BPar7 & 3 ) == 3 then BundleSolver does not care at all
 // about what linearizations are there in the global pool because it will
 // treat any position in the global pool as available for it regardless to
 // if there is anything there; hence, in this case we do not bother to even
 // look

 if( BPar7 & 8 ) {
  for( Index k = 0 ; k < NrFi ; ++k )
   for( Index i = 0 ; i < vBPar2[ k ] ; ++i )
    if( v_c05f[ k ]->is_linearization_there( i ) )
     add_to_bundle( k , i );
  }
 else
  if( pool_mode() < 3 ) {
   for( Index k = 0 ; k < NrFi ; ++k )
    for( Index i = 0 ; i < vBPar2[ k ] ; ++i )
     if( v_c05f[ k ]->is_linearization_there( i ) )
      add_to_global_pool( k , i );
   }

 //!! PrintBundle();
 #if CHECK_DS & 1
  CheckBundle();
 #endif
 #if CHECK_DS & 4
  CheckAlpha();
 #endif

 // finally, release the Block - - - - - - - - - - - - - - - - - - - - - - - -
 //- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

 lck.unlock();

 }  // end( BundleSolver::set_Block )

/*--------------------------------------------------------------------------*/

void BundleSolver::set_par( idx_type par , int value )
{
 switch( par ) {
  case( intMaxIter ):
   if( value < 0 )
    throw( std::invalid_argument(
               "BundleSolver::set_par: MaxIter must be >= 0" ) );
   MaxIter = value;
   break;
  case( intMaxSol ):
   if( value < 1 )
    throw( std::invalid_argument(
               "BundleSolver::set_par: MaxSol must be >= 1" ) );
   MaxSol = value;
   break;
  case( intEverykIt ):
   EverykIt = value;
   break;
  case( intLogVerb ): LogVerb = value; break;
  case( intBPar1 ):
   if( value < 1 )
    throw( std::invalid_argument(
               "BundleSolver::set_par: BPar1 must be >= 1" ) );
   BPar1 = value;
   break;
  case( intBPar2 ):
   if( value < 2 )
    throw( std::invalid_argument(
               "BundleSolver::set_par: BPar2 must be >= 2" ) );
   if( BPar2 == Index( value ) )
    break;
   if( f_Block )
    throw( std::invalid_argument(
               "BundleSolver::set_par: "
               "changing BPar2 not supported yet" ) );
   BPar2 = value;
   break;
  case( intBPar3 ):
   if( Index( value ) < BPar4 )
    throw( std::invalid_argument(
               "BundleSolver::set_par: BPar3 must be >= BPar4" ) );
   BPar3 = value;
   break;
  case( intBPar4 ):
   if( value < 1 )
    throw( std::invalid_argument(
               "BundleSolver::set_par: BPar4 must be >= 1" ) );
   BPar4 = value;
   if( BPar4 > BPar3 )
    BPar3 = BPar4;
   break;
  case( intBPar6 ): BPar6 = value; break;
  case( intBPar7 ): BPar7 = value; break;
  case( intMnSSC ): MnSSC = value; break;
  case( intMnNSC ): MnNSC = value; break;
  case( inttSPar1 ): tSPar1 = value; break;
  case( intMaxNrEvls ): MaxNrEvls = value; break;
  case( intDoEasy ):
   DoEasy = value;
   // which components are easy, and whether they are scaled by a size
   // Variable, is decided by set_Block(), but whether their duals are kept
   // can change at any time [see solve_master_problem()]
   break;
  case( intWZNorm ):
   if( WZNorm != char( value ) ) {
    WZNorm = char( value );
    if( ! ( WZNorm & ~3 ) )  // the easy case, constant
     NrmZFctr = 1;           // factor is known
    else
     NrmZFctr = INFshift;    // factor to be computed
    }
   break;
  case( intFrcLstSS ): FrcLstSS = value; break;
  case( intTrgtMng ):  TrgtMng = Index( value ); break;
  case( intMPStbl ):
   MPStbl = static_cast< MasterProblemBlock::stabilization_type >( value );
   break;
  case( intMPPrimal ): IsMPPrimal = bool( value ); break;
  case( intRstAlg ): RstAlgPrm = value; break;
  case( intMPV2Form ):
   if( value < 0 || value > 1 )
    throw( std::invalid_argument(
               "BundleSolver::set_par: MPV2Form must be either 0 or 1" ) );
   MPV2Form = value;
   break;
  case( intMPHScaling ):
   if( value < 0 || value > 3 )
    throw( std::invalid_argument(
               "BundleSolver::set_par: MPHScaling must be between 0 and 3" ) );
   MPHScaling = value;
   break;
  case( intMaxLevelNR ): MaxLevelNR = value; break;
  case( intCmpAggrSeed ): CmpAggrSeed = value; break;
  case( intCmpAggrRule ):
   if( ( value < 0 ) || ( value > 7 ) )
    throw( std::invalid_argument(
               "BundleSolver::set_par: CmpAggrRule must be in [0, 7]" ) );
   CmpAggrRule = value;
   break;
  case( intTDisc ):
   if( value < 0 )
    throw( std::invalid_argument(
                        "BundleSolver::set_par: TDisc must be >= 0" ) );
   TDisc = value;
   break;
  case( intIntVars ):
   if( ( value < 0 ) || ( value > 1 ) )
    throw( std::invalid_argument(
                     "BundleSolver::set_par: IntVars must be 0 or 1" ) );
   IntVars = value;
   break;
  case( intXtrLife ):
   if( value < 0 )
    throw( std::invalid_argument(
                     "BundleSolver::set_par: XtrLife must be >= 0" ) );
   XtrLife = value;
   break;
  case( intXtrOnNS ):
   if( ( value < 0 ) || ( value > 1 ) )
    throw( std::invalid_argument(
                     "BundleSolver::set_par: XtrOnNS must be 0 or 1" ) );
   XtrOnNS = value;
   break;
  case( intMPFixQuad ):
   if( ( value < 0 ) || ( value > 1 ) )
    throw( std::invalid_argument(
                     "BundleSolver::set_par: MPFixQuad must be 0 or 1" ) );
   MPFixQuad = value;
   break;
  case( intMPAlphaRef ):
   if( value < 0 )
    throw( std::invalid_argument(
                     "BundleSolver::set_par: MPAlphaRef must be >= 0" ) );
   MPAlphaRef = value;
   if( MasterPB )
    MasterPB->set_alpha_refresh( MPAlphaRef );
   break;
  case( intBoxLB ):
   if( ( value < 0 ) || ( value > 2 ) )
    throw( std::invalid_argument(
                     "BundleSolver::set_par: BoxLB must be 0, 1 or 2" ) );
   BoxLB = value;
   break;
  case( intPoolSep ):
   if( ( value < 0 ) || ( value > 7 ) )
    throw( std::invalid_argument(
                     "BundleSolver::set_par: PoolSep must be in [ 0 , 7 ]" ) );
   PoolSep = value;
   break;
  case( intTScale ):
   if( ( value < 0 ) || ( value > 31 ) )
    throw( std::invalid_argument(
                     "BundleSolver::set_par: TScale must be in [0, 31]" ) );
   if( TScale != value ) {
    // the reference value is computed again at the next master problem,
    // starting from 1, i.e., from the parameters as given
    TScale = value;
    f_t_ref = 1;
    f_t_ref_due = true;
    apply_t_scale();
    }
   break;
  case( intIncrOrder ):
   if( ( value < 0 ) || ( value > 1 ) )
    throw( std::invalid_argument(
                     "BundleSolver::set_par: IncrOrder must be 0 or 1" ) );
   IncrOrder = value;
   break;
  case( intVrtMng ):
   if( ( value < 0 ) || ( value > 2 ) )
    throw( std::invalid_argument(
                  "BundleSolver::set_par: VrtMng must be 0, 1 or 2" ) );
   VrtMng = value;
   break;
  case( intMPSupports ):
   if( ( value < 0 ) || ( value > 1 ) )
    throw( std::invalid_argument(
                  "BundleSolver::set_par: MPSupports must be 0 or 1" ) );
   MPSupports = value;
   break;
  default: CDASolver::set_par( par , value );
  }
 }  // end( BundleSolver::set_par( int ) )

/*--------------------------------------------------------------------------*/

void BundleSolver::set_par( idx_type par , double value )
{
 switch( par ) {
  case( dblMaxTime ):
   // a non-positive time is not an error: it says that the budget being
   // handed down is already spent, so that a caller passing what is left of
   // one need not special-case the exhausted case. compute() then stops on
   // the first check of the main loop, before doing any work, with kStopTime
   MaxTime = value;
   break;
  case( dblRelAcc ):
   if( ( value <= 0 ) || ( value >= INFshift ) )
    throw( std::invalid_argument(
               "BundleSolver::set_par: "
               "RelAcc must be > 0 and finite" ) );
   RelAcc = value;
   break;
  case( dblAbsAcc ):
   if( value <= 0 )
    throw( std::invalid_argument(
               "BundleSolver::set_par: AbsAcc must be > 0" ) );
   AbsAcc = value;
   break;
  case( dblEveryTTm ):
   if( value < 0 )
    throw( std::invalid_argument(
               "BundleSolver::set_par: EveryTTm must be >= 0" ) );
   EveryTTm = value;
   break;
  case( dblNZEps ):
   if( value < 0 )
    throw( std::invalid_argument(
               "BundleSolver::set_par: NZEps must be >= 0" ) );
   NZEps = value;
   break;
  case( dbltStar ):
   f_t_par[ 4 ] = value;
   apply_t_scale();
   break;
  case( dblMinNrEvls ):
   MinNrEvls = std::max( double( -1 ) , value );
   break;
  case( dblBPar5 ):
   BPar5 = value;
   break;
  case( dblm1 ):
   if( std::abs( value ) >= 1 )
    throw( std::invalid_argument(
               "BundleSolver::set_par: "
               "| m1 | must be in [0, 1)" ) );
   m1 = value;
   break;
  case( dblm2 ):
   // | m1 | <= m2 is checked by compute(), so that the two can be set in
   // any order
   if( ( value < 0 ) || ( value >= 1 ) )
    throw( std::invalid_argument(
               "BundleSolver::set_par: "
               "m2 must be in [0, 1)" ) );
   m2 = value;
   break;
  case( dblm3 ):
  if( ( value <= 0 ) || ( value >= 1 ) )
    throw( std::invalid_argument(
               "BundleSolver::set_par: m3 must be in (0, 1)" ) );
   m3 = value;
   break;
  case( dblmxIncr ):
  if( value <= 1 )
    throw( std::invalid_argument(
               "BundleSolver::set_par: mxIncr must be > 1" ) );
   mxIncr = value;
   break;
  case( dblmnIncr ):
   if( value <= 1 )
    throw( std::invalid_argument(
               "BundleSolver::set_par: mnIncr must be > 1" ) );
   mnIncr = std::min( value , mxIncr );
   break;
  case( dblmxDecr ):
   if( ( value <= 0 ) || ( value > 1 ) )
    throw( std::invalid_argument(
               "BundleSolver::set_par: "
               "mxDecr must be in (0, 1]" ) );
   mxDecr = value;
   break;
  case( dblmnDecr ):
   if( ( value <= 0 ) || ( value > 1 ) )
    throw( std::invalid_argument(
               "BundleSolver::set_par: "
               "mnDecr must be in (0, 1]" ) );
   mnDecr = std::max( value , mxDecr );
   break;
  case( dbltMaior ):
   if( value <= 0 )
    throw( std::invalid_argument(
               "BundleSolver::set_par: tMaior must be > 0" ) );
   f_t_par[ 2 ] = value;
   apply_t_scale();
   break;
  case( dbltMinor ):
   if( ( value <= 0 ) || ( value > f_t_par[ 2 ] ) )
    throw( std::invalid_argument(
               "BundleSolver::set_par: "
               "tMinor must be in (0, tMaior]" ) );
   f_t_par[ 1 ] = value;
   apply_t_scale();
   break;
  case( dbltInit ):
   if( ( value < f_t_par[ 1 ] ) || ( value > f_t_par[ 2 ] ) )
    throw( std::invalid_argument(
               "BundleSolver::set_par: "
               "tInit must be in [tMinor, tMaior]" ) );
   f_t_par[ 0 ] = value;
   apply_t_scale();
   break;
  case( dbltSPar2 ):
   if( value <= 0 )
    throw( std::invalid_argument(
               "BundleSolver::set_par: tSPar2 must be > 0" ) );
   tSPar2 = value;
   break;
  case( dbltSPar3 ):
   tSPar3 = std::abs( value ) > 1 ? value : 0;
   break;
  case( dblLStabM ):
   if( ( value <= 0 ) || ( value >= 1 ) )
    throw( std::invalid_argument(
               "BundleSolver::set_par: LStabM must be in (0, 1)" ) );
   LStabM = value;
   break;
  case( dblLStabDlt ):
   if( value <= 0 )
    throw( std::invalid_argument(
               "BundleSolver::set_par: LStabDlt must be > 0" ) );
   LStabDlt = value;
   break;
  case( dblLStabIncr ):
   if( value <= 1 )
    throw( std::invalid_argument(
               "BundleSolver::set_par: LStabIncr must be > 1" ) );
   LStabIncr = value;
   break;
  case( dblLStabSmall ):
   if( value <= 0 )
    throw( std::invalid_argument(
               "BundleSolver::set_par: LStabSmall must be > 0" ) );
   LStabSmall = value;
   break;
  case( dblCmpAggr ):
   if( ( value < 0 ) || ( value > 1 ) )
    throw( std::invalid_argument(
               "BundleSolver::set_par: CmpAggr must be in [0, 1]" ) );
   CmpAggr = value;
   break;
  case( dblIncrCost ):
   if( value < 0 )
    throw( std::invalid_argument(
               "BundleSolver::set_par: IncrCost must be >= 0" ) );
   IncrCost = value;
   break;
  case( dblUpCutOff ): f_up_cutoff = value; break;
  case( dblLwCutOff ): f_lw_cutoff = value; break;
  case( dblIntRad ):
   if( ( value <= 0 ) || ( value > 1 ) )
    throw( std::invalid_argument(
               "BundleSolver::set_par: IntRad must be in ( 0 , 1 ]" ) );
   IntRad = value;
   break;
  case( dblIntFeasTol ):
   if( std::isnan( value ) || ( value < 0 ) )
    throw( std::invalid_argument(
               "BundleSolver::set_par: IntFeasTol must be >= 0" ) );
   IntFeasTol = value;
   break;
  case( dblMPXRefTol ):
   if( std::isnan( value ) || ( value < 0 ) )
    throw( std::invalid_argument(
               "BundleSolver::set_par: MPXRefTol must be >= 0" ) );
   MPXRefTol = value;
   break;
  case( dblPoolSepTol ):
   if( std::isnan( value ) || ( value < 0 ) )
    throw( std::invalid_argument(
               "BundleSolver::set_par: PoolSepTol must be >= 0" ) );
   PoolSepTol = value;
   break;
  case( dblRecMPThr ):
   if( std::isnan( value ) || ( value < 0 ) )
    throw( std::invalid_argument(
               "BundleSolver::set_par: RecMPThr must be >= 0" ) );
   RecMPThr = value;
   break;
  case( dblIncrPred ):
   if( std::isnan( value ) || ( value < 0 ) )
    throw( std::invalid_argument(
               "BundleSolver::set_par: IncrPred must be >= 0" ) );
   IncrPred = value;
   break;
  case( dblCutOffGap ):
   if( std::isnan( value ) || ( value < 0 ) )
    throw( std::invalid_argument( "BundleSolver::set_par: dblCutOffGap "
                                  "must be non-negative" ) );
   CutOffGap = value;
   break;
  case( dblMPAcc ):
   if( ( ! ( value >= 0 ) ) || ( value >= INFshift ) )
    throw( std::invalid_argument( "BundleSolver::set_par: MPAcc must be "
                                  ">= 0 and finite" ) );
   MPAcc = value;
   break;
  case( dbltSPar4 ):
   if( value < 0 )
    throw( std::invalid_argument(
               "BundleSolver::set_par: tSPar4 must be >= 0" ) );
   tSPar4 = value;
   break;
  case( dbltSPar5 ):
   if( std::isnan( value ) || ( value < 0 ) )
    throw( std::invalid_argument(
               "BundleSolver::set_par: tSPar5 must be >= 0" ) );
   tSPar5 = value;
   break;
  case( dbltEmpty ):
   f_t_par[ 3 ] = value;
   apply_t_scale();
   break;
  default:
   CDASolver::set_par( par , value );
  }
 }  // end( BundleSolver::set_par( double ) )

/*--------------------------------------------------------------------------*/

void BundleSolver::set_par( idx_type par , std::string && value )
{
 switch( par ) {
  case( strEasyCfg ):
   EasyCfg = std::move( value );
   break;
  case( strHardCfg ):
   HardCfg = std::move( value );
   break;
  case( strMPBSolverCfg ):
   MPBSolverCfg = std::move( value );
   break;
  default:
   CDASolver::set_par( par , std::move( value ) );
  }
 }  // end( BundleSolver::set_par( std::string && ) )

/*--------------------------------------------------------------------------*/

void BundleSolver::set_par( idx_type par , std::vector< int > && value )
{
 if( par == vintNoEasy )
  NoEasy = std::move( value );
 else
  CDASolver::set_par( par , std::move( value ) );
 }

/*--------------------------------------------------------------------------*/

void BundleSolver::set_par( idx_type par ,
                            std::vector< std::string > && value )
{
 switch( par ) {
  case( vstrCmpCfg ): CmpCfg = std::move( value ); break;
  case( vstr_C05_SPAR_Names ):    v_C05_SPAR_Names = std::move( value );
                                  break;
  case( vstr_C05_SPAR_Vals ):     v_C05_SPAR_Vals = std::move( value );
                                  break;
  case( vstr_C05_EI_SPAR_Names ): v_C05_EI_SPAR_Names = std::move( value );
                                  break;
  case( vstr_C05_EI_SPAR_Vals ):  v_C05_EI_SPAR_Vals = std::move( value );
                                  break;
  case( vstrNoEasy ):             NoEasyCls = std::move( value ); break;
  default: CDASolver::set_par( par , std::move( value ) );
  }
 }

/*--------------------------------------------------------------------------*/

void BundleSolver::set_log( std::ostream * log_stream )
{
 f_log = log_stream;
 if( const auto slv = master_solver() )
  slv->set_log( f_log );
 }

/*--------------------------------------------------------------------------*/
/*---------------------- METHODS FOR READING RESULTS -----------------------*/
/*--------------------------------------------------------------------------*/

void BundleSolver::get_var_solution( Configuration *solc )
{
 // first take the values of the ColVariable in the Block: to an event
 // handler those of the point evaluated last, if any [see f_eval_at]

 if( in_event_handler() ) {
  if( f_eval_at ) {
   const auto & x = ( f_eval_at == 1 ) ? Lambda1 : Lambda;
   for( Index i = 0 ; i < NumVar ; i++ )
    LamVcblr[ i ]->set_value( x[ i ] );
   }
  }
 else
  if( ( MaxSol > 1 ) && ( UpFiBest < UpRifFi.back() ) ) {
   for( Index i = 0 ; i < NumVar ; i++ )
    LamVcblr[ i ]->set_value( LmbdBst[ i ] );
   }
  else
   for( Index i = 0 ; i < NumVar ; i++ )
    LamVcblr[ i ]->set_value( Lambda[ i ] );

 // now, if so instructed, also take the dual optimal solutions of the
 // (chosen) easy components

 // case where a subset of (easy) components is specified
 if( auto c = dynamic_cast< SimpleConfiguration< std::vector<
                                   std::pair< int , int > > > * >( solc ) ) {
  for( auto p : c->f_value ) {
   if( ( p.first < 0 ) || ( p.first >= int( NrFi ) ) )
    throw( std::invalid_argument(
               "BundleSolver::get_var_solution: invalid index " +
               std::to_string( p.first ) ) );
   // IsEasy is empty if no component is easy
   if( ( Index( p.first ) >= IsEasy.size() ) || ( ! IsEasy[ p.first ] ) )
    throw( std::invalid_argument(
               "BundleSolver::get_var_solution: component " +
               std::to_string( p.first ) + " is not easy" ) );
   if( p.second & 1 )
    get_var_solution_easy_pi( p.first );

   if( p.second & 2 )
    get_var_solution_easy_rc( p.first );
   }

  return;
  }

 // the "meta" format: the easy components with a Block in them chosen,
 // both their duals and their reduced costs [see get_dual_solution()]
 if( auto m = dynamic_cast< SimpleConfiguration< std::map< std::string ,
                                    Configuration * > > * >( solc ) ) {
  // IsEasy is empty if no component is easy, and then there is nothing
  for( Index k = 0 ; k < IsEasy.size() ; ++k )
   if( IsEasy[ k ] && component_selected( k , m->f_value ) ) {
    get_var_solution_easy_pi( k );
    get_var_solution_easy_rc( k );
    }
  return;
  }

 // case "all the easy components"
 if( auto c = dynamic_cast< SimpleConfiguration< int > * >( solc ) ) {
  auto h = c->f_value;
  if( ! ( h & 3 ) )  // it'd be funny, but ...
   return;

  // IsEasy is empty if no component is easy, and then there is nothing
  for( Index i = 0 ; i < IsEasy.size() ; ++i )
   if( IsEasy[ i ] ) {
    if( h & 1 )
     get_var_solution_easy_pi( i );

    if( h & 2 )
     get_var_solution_easy_rc( i );
    }

  return;
  }
 }  // end( BundleSolver::get_var_solution )

/*--------------------------------------------------------------------------*/

Block * BundleSolver::component_Block( Index k ) const
{
 auto fb = dynamic_cast< Block * >( v_c05f[ k ] );
 if( ! fb )  // the Block whose Objective the C05Function is in
  return( v_c05f[ k ]->get_Block() );
 return( fb->get_number_nested_Blocks() ? fb->get_nested_Block( 0 ) : fb );
 }

/*--------------------------------------------------------------------------*/

bool BundleSolver::component_selected( Index k ,
		       const std::map< std::string , Configuration * > & map )
 const
{
 // the Block of the Solver chosen, by its class or by "*", means all
 if( map.count( "*" ) || map.count( f_Block->classname() ) )
  return( true );
 auto cb = component_Block( k );
 return( ( ! cb ) || has_selected( cb , map ) );
 }

/*--------------------------------------------------------------------------*/

void BundleSolver::get_var_solution_easy_pi( Index k )
{
 if( ( DoEasy & 6 ) != 6 )
  throw( std::logic_error(
       "BundleSolver::get_var_solution_easy_pi: "
       "intDoEasy & 6 == 6 required to get easy components pi" ) );

 // The k-th easy sub-Block registered into MasterPB is the very same
 // inner Block exposed by v_c05f[ k ]->build_easy_master_block(): the
 // Solver of the master writes the dual values of its RowConstraint there
 // at each solve, but so may any other Solver of the model afterwards,
 // hence the ones of the last solve of the master are written back.

 if( ! MasterPB || ! MasterPB->get_easy_component( easy_k( k ) ) )
  throw( std::logic_error(
       "BundleSolver::get_var_solution_easy_pi: "
       "easy component " + std::to_string( k ) + " not registered "
       "in MasterProblemBlock" ) );

 // to an event handler those of the master problem that gave the point
 // evaluated last, if there is one [see easy_now()]
 if( const auto sol = easy_now( true ) )
  sol->write( MasterPB , k );

 }  // end( BundleSolver::get_var_solution_easy_pi() )

/*--------------------------------------------------------------------------*/

void BundleSolver::get_var_solution_easy_rc( Index k )
{
 if( ! ( DoEasy & 2 ) )
  throw( std::logic_error(
       "BundleSolver::get_var_solution_easy_rc: "
       "intDoEasy & 2 required to get easy components rc" ) );

 // Same observation as in get_var_solution_easy_pi: the reduced costs of
 // the easy sub-Block ColVariable are the duals of the rows that fence
 // them, which the master wrote at its last solve and which are written
 // back here, anybody having been free to write over them since.

 if( ! MasterPB || ! MasterPB->get_easy_component( easy_k( k ) ) )
  throw( std::logic_error(
       "BundleSolver::get_var_solution_easy_rc: "
       "easy component " + std::to_string( k ) + " not registered "
       "in MasterProblemBlock" ) );

 // to an event handler those of the master problem that gave the point
 // evaluated last, if there is one [see easy_now()]
 if( const auto sol = easy_now( true ) )
  sol->write( MasterPB , k );

 }  // end( BundleSolver::get_var_solution_easy_rc() )

/*--------------------------------------------------------------------------*/

void BundleSolver::get_dual_solution( Configuration * solc )
{
 // the dual solution of component k, the master giving it for the easy ones
 auto write = [ this ]( Index k ) {
  if( NrEasy && IsEasy[ k ] )
   get_dual_solution_easy( k );
  else
   get_dual_solution_hard( k );
  };

 if( auto m = dynamic_cast< SimpleConfiguration< std::map< std::string ,
                                    Configuration * > > * >( solc ) ) {
  // the "meta" format: a component is written whole if any Block in it is
  // chosen, or if it has no Block to tell [see Solver::get_var_solution()]
  for( Index k = 0 ; k < NrFi ; ++k )
   if( component_selected( k , m->f_value ) )
    write( k );
  return;
  }

 if( auto c = dynamic_cast< SimpleConfiguration< std::vector< int > > * >(
                                                                  solc ) ) {
  for( auto k : c->f_value ) {
   if( ( k < 0 ) || ( k >= int( NrFi ) ) )
    throw( std::invalid_argument(
               "BundleSolver::get_dual_solution: invalid index " +
               std::to_string( k ) ) );
   write( k );
   }
  return;
  }

 for( Index k = 0 ; k < NrFi ; ++k )
  write( k );

 }  // end( BundleSolver::get_dual_solution() )

/*--------------------------------------------------------------------------*/

bool BundleSolver::has_dual_solution( void )
{
 // to an event handler, the easy components may have no solution at the
 // point evaluated last [see easy_now()]
 if( NrEasy && in_event_handler() && ( ! easy_now( false ) ) )
  return( false );

 // and the hard ones that of the master problem of that point [see
 // hard_now()]
 if( in_event_handler() ) {
  for( Index k = 0 ; k < NrFi ; ++k )
   if( ! ( NrEasy && IsEasy[ k ] ) && ( ! hard_now( k ) ) )
    return( false );
  return( true );
  }

 for( Index k = 0 ; k < NrFi ; ++k ) {
  if( NrEasy && IsEasy[ k ] )
   continue;  // its dual solution is not made of linearizations

  if( Zvalid[ k ] ) {
   // the optimal aggregated linearization and the vertical items of the
   // base are the ones used [see get_dual_solution_hard()]
   if( ! v_c05f[ k ]->is_linearization_there(
					   ItemVcblr[ whisZ[ k ] ].second ) )
    return( false );
   for( const auto & p : ZVert[ k ] )
    if( ! v_c05f[ k ]->is_linearization_there(
					     ItemVcblr[ p.first ].second ) )
     return( false );
   continue;
   }

  if( ! MasterPB )
   continue;

  // the linearizations in the bundle with a positive multiplier, which make
  // the dual solution [see get_dual_solution_hard()], must be in the pool,
  // and a diagonal one at least must be there: with only vertical ones or
  // the lower bounds in the base, as also a master problem that failed
  // leaves them, there is no point to combine
  std::vector< std::pair< int , double > > comb;
  if( MasterPB->get_aggregate_combination( hard_k( k ) , comb ,
                                           aggregate_eps() , true ) ||
      comb.empty() )
   return( false );
  for( const auto & p : comb )
   if( ! v_c05f[ k ]->is_linearization_there(
					 ItemVcblr[ Index( p.first ) ].second ) )
    return( false );
  }

 return( true );

 }  // end( BundleSolver::has_dual_solution() )

/*--------------------------------------------------------------------------*/

bool BundleSolver::is_dual_feasible( void )
{
 if( f_global_LB <= - INFshift )
  return( false );

 // with no hard component the master is the problem, and with integer
 // Variable it may have no multipliers
 if( ( ! MasterPB ) || ( NrEasy == NrFi ) || ( ! f_int_var.empty() ) )
  return( true );

 std::vector< double > w;
 if( ! dual_solution_residual( w ) )
  return( false );

 // the ways in which compute() takes z* as zero: its norm - - - - - - - - -

 if( ( NrmZFctr < INFshift ) &&
     ( ::norm( w , WZNorm & 3 ) <= NrmZFctr * NZEps ) )
  return( true );

 // the test with t*, if active - - - - - - - - - - - - - - - - - - - - - - -

 const auto err = max_error();
 if( err >= INFshift )
  return( false );

 if( tStar > 0 ) {
  const double n = ::norm( w , ( trust_region_radius() > 0 ) ? 1 : 2 );
  if( ( ( trust_region_radius() > 0 ) ? tStar * n
                                      : tStar * n * n / 2 ) <= err )
   return( true );
  }

 // how much w changes the linearization over the box - - - - - - - - - - - -

 const auto d = MasterPB->get_d_vector();
 if( d.size() != NumVar )
  return( false );

 double loss = 0;
 for( Index i = 0 ; i < NumVar ; ++i ) {
  if( w[ i ] == 0 )
   continue;
  const auto & bounds = box_of( i );
  const double y = Lambda[ i ] + d[ i ];
  loss += std::abs( w[ i ] ) * std::max( std::abs( bounds.second - y ) ,
                                         std::abs( y - bounds.first ) );
  }

 return( loss <= err );

 }  // end( BundleSolver::is_dual_feasible() )

/*--------------------------------------------------------------------------*/

bool BundleSolver::dual_solution_residual( std::vector< double > & w )
{
 // the multipliers of the lower bound rows - - - - - - - - - - - - - - - - -

 const double r = ( f_LB_row > - INFshift ) ? MasterPB->get_r() : 0;
 bool bounds = ( r > 0 );
 std::vector< double > gamma( NrFi , 0 );
 for( Index k = 0 ; k < NrFi ; ++k )
  if( ( ! ( NrEasy && IsEasy[ k ] ) ) && ( LowerBound[ k ] > - INFshift ) ) {
   gamma[ k ] = std::max( MasterPB->get_gamma( hard_k( k ) ) , 0.0 );
   if( gamma[ k ] > 0 )
    bounds = true;
   }

 // what only the master has the multipliers of: the easy components, the
 // linear Constraint and the gradient of the quadratic 0-th component at
 // the trial point
 const bool scale = ( ! bounds ) || NrEasy || f_qf || f_host ||
                    ( ! v_lc_A.empty() );
 const double lambda = MasterPB->get_lambda();
 if( scale ) {
  // z* has the bound rows, whose subgradient is zero, in the mass it is
  // divided by, while the dual solution is divided by the rest of it
  if( ! ( lambda > 0 ) )
   return( false );
  try {
   w = MasterPB->get_z_vector();
   }
  catch( const std::domain_error & ) {  // the level row has no multiplier
   return( false );
   }
  if( w.size() != NumVar )
   return( false );
  if( ! bounds )
   return( true );
  const double c = MasterPB->aggregate_mass() / lambda;
  for( auto & wi : w )
   wi *= c;
  }
 else {
  // the subgradient of the 0-th component
  std::vector< VarValue > b;
  full_subgradient( b , false , false );
  w.assign( b.begin() , b.end() );
  if( ! f_convex )
   for( auto & wi : w )
    wi = - wi;
  }

 // the combination that get_dual_solution() gives for each component: all
 // of it, or what dividing it by lambda - gamma_k rather than by lambda
 // adds to z*
 std::vector< std::pair< int , double > > comb;
 std::vector< VarValue > g( NumVar );
 for( Index k = 0 ; k < NrFi ; ++k ) {
  if( ( NrEasy && IsEasy[ k ] ) || ( scale && ( gamma[ k ] <= 0 ) ) )
   continue;

  if( MasterPB->get_aggregate_combination( hard_k( k ) , comb ,
                                           aggregate_eps() , true ) ||
      comb.empty() )
   return( false );

  const double ck = rs( scale ? gamma[ k ] / lambda : 1.0 );
  const Index nv = f_sparse_lambda ? v_c05f[ k ]->get_num_active_var()
                                   : NumVar;
  for( const auto & [ name , c ] : comb ) {
   const auto i = ItemVcblr[ Index( name ) ].second;
   if( ! v_c05f[ k ]->is_linearization_there( i ) )
    return( false );
   lin_coeffs( k , g.data() , Range( 0 , nv ) , i );
   for( Index j = 0 ; j < nv ; ++j )
    w[ f_sparse_lambda ? v_local2global[ k ][ j ] : j ] += ck * c * g[ j ];
   }
  }

 if( scale )
  return( true );

 // the part in the normal cone of the box is not a residual: that of the
 // sign of the only finite bound of a Variable, or that of the bound the
 // trial point is at if both are
 const auto d = MasterPB->get_d_vector();
 if( d.size() != NumVar )
  return( false );
 for( Index i = 0 ; i < NumVar ; ++i ) {
  const auto & box = box_of( i );
  const bool lo = std::isfinite( box.first );
  const bool up = std::isfinite( box.second );
  const double y = Lambda[ i ] + d[ i ];
  const double tol = 1e-9 * std::max( 1.0 , std::abs( y ) );
  if( ( ( w[ i ] > 0 ) && lo && ( ( ! up ) || ( y <= box.first + tol ) ) ) ||
      ( ( w[ i ] < 0 ) && up && ( ( ! lo ) || ( y >= box.second - tol ) ) ) )
   w[ i ] = 0;
  }

 return( true );

 }  // end( BundleSolver::dual_solution_residual() )

/*--------------------------------------------------------------------------*/

void BundleSolver::get_dual_solution_easy( Index k )
{
 // The optimal primal u^k of the k-th easy component is the primal
 // solution of the easy sub-Block registered into MasterPB, which is the
 // very same inner Block exposed by v_c05f[ k ]->build_easy_master_block():
 // the Solver of the master writes it there, but so may any other Solver
 // of the model after it, hence the one of the last solve of the master is
 // written back, divided by the mass lambda of the master, whose Variable
 // hold lambda u^k when the inner Block is sized by it [see kEasyUnit in
 // MasterProblemBlockSolution].

 if( ! MasterPB || ! MasterPB->get_easy_component( easy_k( k ) ) )
  throw( std::logic_error(
       "BundleSolver::get_dual_solution_easy: "
       "easy component " + std::to_string( k ) + " not registered "
       "in MasterProblemBlock" ) );

 // to an event handler the one of the master problem that gave the point
 // evaluated last, if there is one [see easy_now()]
 if( const auto sol = easy_now( false ) )
  sol->write( MasterPB , k );

 }  // end( BundleSolver::get_dual_solution_easy() )

/*--------------------------------------------------------------------------*/

MasterProblemBlockSolution * BundleSolver::easy_now( bool dual ) const
{
 const auto & last = dual ? f_easy_dual : f_easy_primal;
 const auto & eval = dual ? f_easy_eval_dual : f_easy_eval_primal;

 if( ! in_event_handler() )
  return( last.get() );

 if( ! f_easy_at_eval )
  return( nullptr );

 if( f_easy_at_eval == f_easy_nsol )
  return( last.get() );

 if( eval && ( f_easy_at_eval == f_easy_eval_nsol ) )
  return( eval.get() );

 return( nullptr );

 }  // end( BundleSolver::easy_now() )

/*--------------------------------------------------------------------------*/

void BundleSolver::pool_changed( Index k , Index i )
{
 if( f_pool_gen.size() < NrFi )
  f_pool_gen.resize( NrFi );
 auto & g = f_pool_gen[ k ];
 if( g.size() <= i )
  g.resize( i + 1 , 0 );
 ++g[ i ];
 }

/*--------------------------------------------------------------------------*/

void BundleSolver::save_hard_combinations( HardComb & hc )
{
 // what get_dual_solution_hard() would give now, and whether it could,
 // with the generation of each position of the global pool used
 hc.lc.assign( NrFi , {} );
 hc.gen.assign( NrFi , {} );
 hc.ok.assign( NrFi , false );
 for( Index k = 0 ; k < NrFi ; ++k ) {
  if( NrEasy && IsEasy[ k ] )
   continue;
  std::vector< std::pair< int , double > > comb;
  if( MasterPB->get_aggregate_combination( hard_k( k ) , comb ,
                                           aggregate_eps() , true ) ||
      comb.empty() )
   continue;
  auto & lc = hc.lc[ k ];
  for( const auto & [ name , c ] : comb )
   lc.emplace_back( ItemVcblr[ Index( name ) ].second , c );
  std::sort( lc.begin() , lc.end() );
  bool ok = true;
  for( const auto & p : lc )
   if( ! v_c05f[ k ]->is_linearization_there( p.first ) ) {
    ok = false;
    break;
    }
  if( ! ok )
   continue;
  hc.ok[ k ] = true;
  for( const auto & p : lc )
   hc.gen[ k ].push_back( pool_gen( k , p.first ) );
  }
 }

/*--------------------------------------------------------------------------*/

bool BundleSolver::hard_now( Index k )
{
 // the combination of the master problem that gave the point evaluated
 // last, whose linearizations have to be in the global pool still, none
 // having been deleted or stored anew since
 f_hard_comb_now = nullptr;
 if( ! f_hard_at_eval )
  return( false );
 const HardComb * hc = nullptr;
 if( f_hard_last && ( f_hard_at_eval == f_easy_nsol ) )
  hc = f_hard_last.get();
 else
  if( f_hard_eval && ( f_hard_at_eval == f_hard_eval_nsol ) )
   hc = f_hard_eval.get();
 if( ( ! hc ) || ( k >= hc->ok.size() ) || ( ! hc->ok[ k ] ) )
  return( false );
 const auto & lc = hc->lc[ k ];
 for( Index j = 0 ; j < lc.size() ; ++j )
  if( ( ! v_c05f[ k ]->is_linearization_there( lc[ j ].first ) ) ||
      ( pool_gen( k , lc[ j ].first ) != hc->gen[ k ][ j ] ) )
   return( false );
 f_hard_comb_now = hc;
 return( true );
 }

/*--------------------------------------------------------------------------*/

BundleSolver::OFValue BundleSolver::get_var_value( void )
{
 if( ! in_event_handler() )
  return( CDASolver::get_var_value() );

 // the value of the point evaluated last, if it is known [see f_eval_at]
 if( f_eval_at && ( std::abs( f_eval_value ) < INFshift ) )
  return( f_convex ? f_eval_value : - f_eval_value );

 return( f_convex ? Inf< OFValue >() : - Inf< OFValue >() );

 }  // end( BundleSolver::get_var_value() )

/*--------------------------------------------------------------------------*/

void BundleSolver::restore_easy_master( void )
{
 // a handler may have asked for the dual solution, which has put u^k in
 // the inner Block of the easy components, in the master itself if it is
 // sized by lambda there, while the master still needs lambda u^k
 if( f_easy_primal && MasterPB )
  f_easy_primal->write_sized( MasterPB );
 }

/*--------------------------------------------------------------------------*/

void BundleSolver::get_dual_solution_hard( Index k )
{
 // to an event handler, the combination of the master problem that gave
 // the point evaluated last, if it is still in the global pool, otherwise
 // nothing [see hard_now()]
 if( in_event_handler() ) {
  if( hard_now( k ) )
   v_c05f[ k ]->set_important_linearization(
                             LinearCombination( f_hard_comb_now->lc[ k ] ) );
  return;
  }

 // construct the important linearization for the non-easy component (unless
 // it is already there, and signal to the C05Functions which one it is

 C05Function::LinearCombination lc;

 if( Zvalid[ k ] ) {
  // the optimal aggregated linearization for component k is in the
  // bundle (and, therefore, global pool) already: the optimal
  // coefficients are very simple, it's just that one, with the vertical
  // items of the base on the scale of the aggregate [see BStrategy()]
  lc.emplace_back( ItemVcblr[ whisZ[ k ] ].second , 1 );
  for( const auto & [ name , c ] : ZVert[ k ] )
   lc.emplace_back( ItemVcblr[ name ].second , c );
  }
 else if( MasterPB ) {
  // the multipliers of the master divided by the mass of the diagonal
  // items, lambda - gamma_k, so that the diagonal coefficients are convex
  // and the vertical ones conic on the same scale [see
  // MasterProblemBlock::get_aggregate_combination()]; none if no diagonal
  // item has a positive multiplier. The master names a cut by the global
  // bundle name it was add_cut()-ed with, a C05Function a linearization by
  // its position in the global pool
  std::vector< std::pair< int , double > > comb;
  if( ! MasterPB->get_aggregate_combination( hard_k( k ) , comb ,
                                             aggregate_eps() , true ) )
   for( const auto & [ name , c ] : comb )
    lc.emplace_back( ItemVcblr[ Index( name ) ].second , c );
  }
 std::sort( lc.begin() , lc.end() );

 v_c05f[ k ]->set_important_linearization( std::move( lc ) );

 }  // end( BundleSolver::get_dual_solution_hard() )

/*--------------------------------------------------------------------------*/

double BundleSolver::aggregate_eps( void ) const
{
 return( 1e-12 * MasterPB->aggregate_mass() );
 }

/*--------------------------------------------------------------------------*/

int BundleSolver::get_int_par( idx_type par ) const
{
 switch( par ) {
  case( intMaxIter ):   return( MaxIter );
  case( intMaxSol ):    return( MaxSol );
  case( intEverykIt ):  return( EverykIt );
  case( intLogVerb ):   return( LogVerb );
  case( intBPar1 ):     return( BPar1 );
  case( intBPar2 ):     return( BPar2 );
  case( intBPar3 ):     return( BPar3 );
  case( intBPar4 ):     return( BPar4 );
  case( intBPar6 ):     return( BPar6 );
  case( intBPar7 ):     return( BPar7 );
  case( intMnSSC ):     return( MnSSC );
  case( intMnNSC ):     return( MnNSC );
  case( inttSPar1 ):    return( tSPar1 );
  case( intMaxNrEvls ): return( MaxNrEvls );
  case( intDoEasy ):    return( DoEasy );
  case( intWZNorm ):    return( WZNorm );
  case( intFrcLstSS ):  return( FrcLstSS );
  case( intTrgtMng ):   return( TrgtMng );
  case( intMPStbl ):    return( MPStbl );
  case( intMPPrimal ):  return( int( IsMPPrimal ) );
  case( intRstAlg ):    return( RstAlgPrm  );
  case( intMPV2Form ):  return( MPV2Form );
  case( intMPHScaling ): return( MPHScaling );
  case( intMaxLevelNR ): return( MaxLevelNR );
  case( intCmpAggrSeed ): return( CmpAggrSeed );
  case( intCmpAggrRule ): return( CmpAggrRule );
  case( intTDisc ):     return( TDisc );
  case( intIntVars ):   return( IntVars );
  case( intXtrLife ):   return( XtrLife );
  case( intXtrOnNS ):   return( XtrOnNS );
  case( intMPFixQuad ): return( MPFixQuad );
  case( intMPAlphaRef ): return( MPAlphaRef );
  case( intBoxLB ):     return( BoxLB );
  case( intPoolSep ):   return( PoolSep );
  case( intTScale ):    return( TScale );
  case( intIncrOrder ): return( IncrOrder );
  case( intVrtMng ): return( VrtMng );
  case( intMPSupports ): return( MPSupports );
  default:              return( CDASolver::get_int_par( par ) );
  }
 }  // end( BundleSolver::get_int_par )

/*--------------------------------------------------------------------------*/

double BundleSolver::get_dbl_par( idx_type par ) const
{
 switch( par ) {
  case( dblMaxTime ):   return( MaxTime );
  case( dblRelAcc ):    return( RelAcc );
  case( dblAbsAcc ):    return( AbsAcc );
  case( dblEveryTTm ):  return( EveryTTm );
  case( dblNZEps ):     return( NZEps );
  case( dbltStar ):     return( f_t_par[ 4 ] );
  case( dblMinNrEvls ): return( MinNrEvls );
  case( dblBPar5 ):     return( BPar5 );
  case( dblm1 ):        return( m1 );
  case( dblm2 ):        return( m2 );
  case( dblm3 ):        return( m3 );
  case( dblmxIncr ):    return( mxIncr );
  case( dblmnIncr ):    return( mnIncr );
  case( dblmxDecr ):    return( mxDecr );
  case( dblmnDecr ):    return( mnDecr );
  case( dbltMaior ):    return( f_t_par[ 2 ] );
  case( dbltMinor ):    return( f_t_par[ 1 ] );
  case( dbltInit ):     return( f_t_par[ 0 ] );
  case( dbltSPar2 ):    return( tSPar2 );
  case( dbltSPar3 ):    return( tSPar3 );
  case( dblLStabM ):     return( LStabM );
  case( dblLStabDlt ):   return( LStabDlt );
  case( dblLStabIncr ):  return( LStabIncr );
  case( dblLStabSmall ): return( LStabSmall );
  case( dblCmpAggr ):    return( CmpAggr );
  case( dblIncrCost ):   return( IncrCost );
  case( dblUpCutOff ):   return( f_up_cutoff );
  case( dblLwCutOff ):   return( f_lw_cutoff );
  case( dblIntRad ):     return( IntRad );
  case( dblIntFeasTol ): return( IntFeasTol );
  case( dblMPXRefTol ):  return( MPXRefTol );
  case( dblPoolSepTol ): return( PoolSepTol );
  case( dblRecMPThr ):   return( RecMPThr );
  case( dblIncrPred ):   return( IncrPred );
  case( dblCutOffGap ):  return( CutOffGap );
  case( dblMPAcc ):      return( MPAcc );
  case( dbltSPar4 ):     return( tSPar4 );
  case( dbltSPar5 ):     return( tSPar5 );
  case( dbltEmpty ):     return( f_t_par[ 3 ] );
  default:               return( CDASolver::get_dbl_par( par ) );
  }
 }  // end( BundleSolver::get_dbl_par )

/*--------------------------------------------------------------------------*/

const std::string & BundleSolver::get_str_par( idx_type par ) const
{
 switch( par ) {
  case( strEasyCfg ):       return( EasyCfg );
  case( strHardCfg ):       return( HardCfg );
  case( strMPBSolverCfg ):  return( MPBSolverCfg );
  default:                  return( CDASolver::get_str_par( par ) );
  }
 }  // end( BundleSolver::get_str_par )

/*--------------------------------------------------------------------------*/

const std::vector< int > & BundleSolver::get_vint_par( idx_type par ) const
{
 if( par == vintNoEasy )
  return( NoEasy );

 return( CDASolver::get_vint_par( par ) );

 }  // end( BundleSolver::get_vint_par )

/*--------------------------------------------------------------------------*/

const std::vector< std::string > & BundleSolver::get_vstr_par( idx_type par )
 const
{
 switch( par ) {
  case( vstrCmpCfg ):             return( CmpCfg );
  case( vstr_C05_SPAR_Names ):    return( v_C05_SPAR_Names );
  case( vstr_C05_SPAR_Vals ):     return( v_C05_SPAR_Vals );
  case( vstr_C05_EI_SPAR_Names ): return( v_C05_EI_SPAR_Names );
  case( vstr_C05_EI_SPAR_Vals ):  return( v_C05_EI_SPAR_Vals );
  case( vstrNoEasy ):             return( NoEasyCls );
  }

 return( CDASolver::get_vstr_par( par ) );

 }  // end( BundleSolver::get_vstr_par )

/*--------------------------------------------------------------------------*/
/*----------- METHODS FOR HANDLING THE State OF THE BundleSolver -----------*/
/*--------------------------------------------------------------------------*/

State * BundleSolver::get_State( void ) const {
  return( new BundleSolverState( this ) );
  }  // end( BundleSolver::get_State )

/*--------------------------------------------------------------------------*/

void BundleSolver::put_State( const State & state )
{
 // if state is not a BundleSolverState &, exception will be thrown
 const auto & s = dynamic_cast< const BundleSolverState & >( state );

 guts_of_put_State( s );

 Lambda = s.Lambda;

 for( Index i = 0 ; i < NrFi ; ++i )
  if( s.v_comp_State[ i ] )
   v_c05f[ i ]->put_State( *(s.v_comp_State[ i ]) );

 }  // end( BundleSolver::put_State( const & ) )

/*--------------------------------------------------------------------------*/

void BundleSolver::put_State( State && state )
{
 // if state is not a BundleSolverState, exception will be thrown; the cast
 // is to an lvalue reference, so that what the State owns is moved out of
 // state itself and never out of a temporary copy of it
 auto & s = dynamic_cast< BundleSolverState & >( state );

 guts_of_put_State( s );

 Lambda = std::move( s.Lambda );

 for( Index i = 0 ; i < NrFi ; ++i )
  if( s.v_comp_State[ i ] ) {
   v_c05f[ i ]->put_State( std::move( *(s.v_comp_State[ i ]) ) );
   delete s.v_comp_State[ i ];
   }

 s.v_comp_State.clear();

 }  // end( BundleSolver::put_State( && ) )

/*--------------------------------------------------------------------------*/

void BundleSolver::serialize_State( netCDF::NcGroup & group ,
                                    const std::string & sub_group_name ) const
{
 if( ! sub_group_name.empty() ) {
  auto gr = group.addGroup( sub_group_name );
  serialize_State( gr );
  return;
  }

 // do it "by hand" since there is no BundleSolverState available to call
 // State::serialize() from
 group.putAtt( "type", "BundleSolverState" );

 auto nv = group.addDim( "BundleSolver_NumVar" , NumVar );

 ( group.addVar( "BundleSolver_Lambda" , netCDF::NcDouble() , nv ) ).putVar(
                                       { 0 } , {  NumVar } , Lambda.data() );

 ( group.addVar( "BundleSolver_t" , netCDF::NcDouble() ) ).putVar( &t );

 auto nfi = group.addDim( "BundleSolver_NrFi" , NrFi + 1 );

 if( UpFiLmbdef ) {
  group.addDim( "BundleSolver_UpFiLmbdef" , UpFiLmbdef );
  ( group.addVar( "BundleSolver_UpFiLmb" , netCDF::NcDouble() , nfi )
    ).putVar( { 0 } , { NrFi + 1 } , UpFiLmb.data() );
  }

 if( LwFiLmbdef ) {
  group.addDim( "BundleSolver_LwFiLmbdef" , LwFiLmbdef );
  ( group.addVar( "BundleSolver_LwFiLmb" , netCDF::NcDouble() , nfi )
    ).putVar( { 0 } , { NrFi + 1 } , LwFiLmb.data() );
  }

 if( Fi0Lmb != 0 )
  ( group.addVar( "BundleSolver_Fi0Lmb" , netCDF::NcDouble() )
    ).putVar( & Fi0Lmb );

 if( f_global_LB > - INFshift )
  ( group.addVar( "BundleSolver_global_LB" , netCDF::NcDouble() )
    ).putVar( & f_global_LB );

 for( Index i = 0 ; i < NrFi ; ++i ) {
  if( NrEasy && IsEasy[ i ] )
   continue;

  v_c05f[ i ]->serialize_State( group ,
                                "Component_State_" + std::to_string( i ) );
  }
 }  // end( BundleSolver::serialize_State )

/*--------------------------------------------------------------------------*/
/*----------------------- OTHER PROTECTED METHODS --------------------------*/
/*--------------------------------------------------------------------------*/

void BundleSolver::guts_of_put_State( const BundleSolverState & state )
{
 if( Result == kStillRunning )
  throw( std::logic_error(
        "BundleSolver::put_State() called within BundleSolver::compute()" ) );

 if( ( NrFi != state.NrFi ) || ( NumVar != state.NumVar ) )
  throw( std::invalid_argument(
                          "BundleSolver::put_State(): inconsistent State" ) );

 if( t != state.t ) {
  t = state.t;
  tHasChgd = true;
  }
 // the t of the State is absolute: the next reference value of t only sets
 // the parameters [see intTScale]
 f_t_ref_due = true;
 f_t_abs = true;

 if( state.UpFiLmbdef ) {
  UpFiLmbdef = state.UpFiLmbdef;
  UpFiLmb = state.UpFiLmb;
  }
 else {
  UpFiLmbdef = 0;
  std::fill( UpFiLmb.begin() , UpFiLmb.end() ,  INFshift );
  }

 if( state.LwFiLmbdef ) {
  LwFiLmbdef = state.LwFiLmbdef;
  LwFiLmb = state.LwFiLmb;
  f_lw_model = false;  // not known of a State [see SetupFiEstimate()]
  }
 else {
  LwFiLmbdef = 0;
  std::fill( LwFiLmb.begin() , LwFiLmb.end() ,  -INFshift );
  }

 // if Lambda has changed, the master problem need be informed
 if( Lambda != state.Lambda ) {
  Vec_VarValue foo( NrFi + 1 , 0 );

  if( UpFiLmbdef == NrFi + 1 ) {
   // the function value is known, so it has to be passed to the master:
   // see the comments inside GotoLambda1() for the rationale of the
   // curios definition
   foo.front() = UpFiLmb.back() - UpRifFi.back();
   std::transform( UpFiLmb.begin() , --(UpFiLmb.end()) , UpRifFi.begin() ,
                   ++(foo.begin()) , std::minus< double >() );
   UpRifFi = UpFiLmb;
   RifeqFi = true;
   }
  // else no change in the (unknown) f-values, so all-0 is OK

  if( MasterPB ) {
   std::vector< double > F_hard;
   F_hard.reserve( NrFi );
   for( Index k = 0 ; k < NrFi ; ++k ) {
    if( NrEasy && IsEasy[ k ] )
     continue;
    F_hard.push_back( UpRifFi[ k ] );
    }
   MasterPB->set_reference( state.Lambda , F_hard );
   }
  }

 if( FrcLstSS & 2 ) {
  // something may have changed in the Block in the meantime, force the
  // recomputation of all components before trusting the current state
  UpFiLmbdef = 0;
  std::fill( UpFiLmb.begin() , UpFiLmb.end() ,  INFshift );
  RifeqFi = false;
  }

 Fi0Lmb = state.Fi0Lmb;
 f_lc_lmb_ok = in_X( state.Lambda );
 // Old states do not distinguish approximate-stationarity bounds from
 // independently certified ones. Re-establish a level bound from its model.
 f_global_LB = master_stabilization() == MasterProblemBlock::kLevel
               ? -INFshift : state.global_LB;
 f_level_target_LB = -INFshift;
 f_aggregate_valid = false;
 f_box_LB = -INFshift;  // not saved: it waits for the next master problem
 f_encl_g.clear();

 }  // end( BundleSolver::guts_of_put_State )

/*--------------------------------------------------------------------------*/

BundleSolver::VarValue BundleSolver::reliable_level_LB( void ) const
{
 VarValue lb = -INFshift;
 if( f_global_LB > lb )
  lb = f_global_LB;
 if( TrueLB && ( LowerBound.back() > lb ) )
  lb = LowerBound.back();
 return( lb );
 }

/*--------------------------------------------------------------------------*/

bool BundleSolver::level_gap_closed( void ) const
{
 // This certificate uses only an evaluated centre and a reliable global
 // bound; it must not depend on a solution of the (empty) master.
 if( ! UsesLevelStabilization() || UpFiLmbdef != NrFi + 1 )
  return( false );

 const auto value = UpFiLmb.back();
 const auto lb = reliable_level_LB();
 if( ! std::isfinite( value ) || ! std::isfinite( lb ) )
  return( false );

 const auto gap = value - lb;
 const auto tolerance = max_error( value , RelAcc );
 // A bound substantially above the centre is inconsistent, not proof of
 // optimality. Allow only discrepancies within the requested tolerance.
 const bool closed = std::isfinite( gap ) && std::isfinite( tolerance ) &&
                     tolerance >= 0 && gap >= - tolerance &&
                     gap <= tolerance;
 if( ! closed )
  return( false );

 /* A primal displacement level can be declared empty when its last feasible
  * point is extremely close to a translated box boundary.  A lower bound
  * inferred from that numerical status is not enough to override a clearly
  * non-stationary aggregate: doing so can stop one master-feasibility
  * tolerance before the actual boundary.  Require the same complete
  * certificate used by IsOptimal() when the bound is only algorithmic.
  * Iterate form is not exposed to the translated-boundary ambiguity, and a
  * true user-provided bound remains an independent optimality certificate.
  * The gap that closes again at a centre where it has already restarted the
  * target from the scale-based Delta [see refresh_level_after_master()] is
  * accepted: a second sequence of empty levels converging to the same value
  * from far below is no longer a boundary effect, and refusing it would
  * restart the target for ever. */
 if( master_stabilization() != MasterProblemBlock::kLevel &&
     UsesPrimalMaster() && ( ! MPV2Form ) && ( ! TrueLB ) &&
     ( f_level_restart_centre != value ) ) {
  const auto certificate_error = DSTS + Sigma;
  if( ( ! std::isfinite( certificate_error ) ) ||
      ( certificate_error > tolerance ) )
   return( false );
  }

 return( true );
 }

/*--------------------------------------------------------------------------*/

BundleSolver::VarValue BundleSolver::level_target_LB( void ) const
{
 if( master_stabilization() != MasterProblemBlock::kLevel )
  return( reliable_level_LB() );
 auto lb = f_level_target_LB;
 if( TrueLB && LowerBound.back() > lb )
  lb = LowerBound.back();
 return( lb );
}

/*--------------------------------------------------------------------------*/

void BundleSolver::reset_level_stabilization( void )
{
 f_level_target_LB = -INFshift;
 // the count of consecutive noise-reduction steps refers to the level
 // target being reset here, so it goes with it: keeping it would have the
 // next call stop at its first null step
 LevelNRCntr = 0;
 LevelStagCntr = 0;
 f_level_Delta = 0;
 f_level_value = INFshift;
 f_level_LB = -INFshift;
 f_level_reliable_LB = false;
 f_level_initialized = false;
 f_level_restart_centre = INFshift;
 if( MasterPB && UsesLevelStabilization() ) {
  MasterPB->set_f_lev( INFshift );
  // An invalidated centre value cannot seed a fresh level yet. Restore the
  // proximal initialization master while the updated functions are evaluated,
  // retaining the existing bundle for reoptimization.
  MasterPB->restore_initial_level_objective();
  }
 }

/*--------------------------------------------------------------------------*/

void BundleSolver::install_level_stabilization( void )
{
 if( ! ( MasterPB && UsesLevelStabilization() ) )
  return;
 if( ( UpFiLmb.back() >= INFshift ) || ( f_level_value >= INFshift ) ) {
  MasterPB->set_f_lev( INFshift );
  return;
  }

 // with lambda fixed the level only shifts the objective of the master,
 // whose solution does not depend on it [see LevelIsProximal()]: the first
 // finite one stays
 if( LevelIsProximal() && ( MasterPB->get_level() < INFshift ) )
  return;

 // never below the cutoff that is the global lower bound of the master:
 // there the level would be empty because of that row alone, which proves
 // nothing, while above it an empty level proves that min f is above it
 auto lev = std::max( f_level_value , f_cutoff_LB );

 // the level is translated as the global lower bound: in the primal
 // iterate frame, where it is absolute, by the constant of the 0-th
 // component only; in the dual iterate frame the PFB constants still carry
 // F_k( x_bar ), so the hard component references must be removed from it
 MasterPB->set_f_lev( lev - LB_translation() );
 }

/*--------------------------------------------------------------------------*/

bool BundleSolver::refresh_level_after_master( bool force )
{
 const auto old_level = f_level_value;

 if( ! UsesLevelStabilization() )
  return( false );
 if( UpFiLmb.back() >= INFshift ) {
  if( MasterPB )
   MasterPB->set_f_lev( INFshift );
  return( false );
  }

 auto lb = level_target_LB();

 /* An empty level normally certifies a lower bound.  With a primal
  * displacement master, feasibility tolerances can occasionally classify a
  * level as empty even though the resulting algorithmic bound lies above the
  * already evaluated centre.  Keeping that bound makes gap = value - lb
  * negative, collapses Delta to zero and causes every forced refresh to
  * reproduce the same target.  Discard only the algorithmic bound (never a
  * user-provided true bound) and restart from the usual scale-based Delta. */
 if( std::isfinite( lb ) && std::isfinite( UpFiLmb.back() ) ) {
  const auto tolerance = max_error( UpFiLmb.back() , RelAcc );
  const auto gap = UpFiLmb.back() - lb;
  const auto certificate_error = DSTS + Sigma;
  const bool inconsistent_lb = lb > UpFiLmb.back() + tolerance;
  // at most once per centre [see level_gap_closed()]
  const bool unconfirmed_closed_gap =
   force && master_stabilization() != MasterProblemBlock::kLevel &&
   UsesPrimalMaster() && ( ! MPV2Form ) && ( ! TrueLB ) &&
   ( f_level_restart_centre != UpFiLmb.back() ) &&
   std::abs( gap ) <= tolerance &&
   ( ( ! std::isfinite( certificate_error ) ) ||
     ( certificate_error > tolerance ) );

  if( inconsistent_lb || unconfirmed_closed_gap ) {
   BLOG( 1 , " ~ "
           << ( inconsistent_lb ? "inconsistent" : "unconfirmed" )
           << " level LB " << def << lb << " at centre "
           << UpFiLmb.back() << ": restarting target" << std::endl );

   if( unconfirmed_closed_gap )
    f_level_restart_centre = UpFiLmb.back();

   if( ( ! TrueLB ) || ( LowerBound.back() <= UpFiLmb.back() + tolerance ) )
    f_global_LB = -INFshift;

   lb = reliable_level_LB();
   if( lb > UpFiLmb.back() + tolerance )
    lb = -INFshift;  // preserve, but do not drive this refresh from it

   f_level_LB = -INFshift;
   f_level_reliable_LB = false;
   f_level_Delta = 0;
   }
  }

 if( lb > -INFshift ) {
  if( force || ( ! f_level_initialized ) || ( ! f_level_reliable_LB ) ||
      ( lb > f_level_LB ) ) {
   const auto gap = UpFiLmb.back() - lb;
   f_level_Delta = gap > 0 ? ( 1.0 - LStabM ) * gap : 0.0;
   f_level_LB = lb;
   }
  f_level_reliable_LB = true;
  }
 else if( ( ! f_level_initialized ) || f_level_reliable_LB ||
          ( f_level_Delta <= 0 ) ||
          ( UpFiLmb.back() - f_level_Delta >= UpFiLmb.back() ) ) {
  f_level_Delta = LStabDlt * std::max( std::abs( UpFiLmb.back() ) , 1.0 );
  f_level_reliable_LB = false;
  }

 f_level_value = UpFiLmb.back() - f_level_Delta;
 f_level_initialized = true;
 install_level_stabilization();

 if( old_level == f_level_value )
  return( false );

 if( ( ! std::isfinite( old_level ) ) ||
     ( ! std::isfinite( f_level_value ) ) )
  return( true );

 const auto scale = std::max( { std::abs( old_level ) ,
                                std::abs( f_level_value ) , VarValue( 1 ) } );
 const auto tol = 16 * std::numeric_limits< VarValue >::epsilon() * scale;
 return( std::abs( f_level_value - old_level ) > tol );
 }

/*--------------------------------------------------------------------------*/

void BundleSolver::update_level_after_step( bool serious_step ,
                                           bool gated_update ,
                                           VarValue old_ref )
{
 if( ! ( UsesLevelStabilization() && f_level_initialized ) )
  return;

 // with lambda fixed the master does not depend on the level, which is
 // therefore left as it is [see LevelIsProximal()]
 if( LevelIsProximal() )
  return;

 auto lb = level_target_LB();
 if( lb > -INFshift ) {
  const auto gap = UpFiLmb.back() - lb;
  const auto from_lb = gap > 0 ? ( 1.0 - LStabM ) * gap : 0.0;
  if( ( ! f_level_reliable_LB ) || f_level_Delta <= 0 )
   f_level_Delta = from_lb;
  else if( serious_step ) {
   if( gated_update )
    f_level_Delta = std::min( f_level_Delta , from_lb );
   }

  f_level_LB = lb;
  f_level_reliable_LB = true;
  }

 // Long-term pure-level stagnation escape.
 //
 // The usual level updates are driven by consecutive SS/NS counters.  A
 // difficult unbounded model can instead alternate tiny serious and null
 // steps: both counters are then repeatedly reset, Delta never grows enough
 // to expose the recession direction, and the method can spend all its
 // iterations around the same centre.  This is the level counterpart of the
 // hard long-term t-strategy: a direction which is tiny compared with the
 // aggregate certificate error is not evidence of convergence while the full
 // DSTS + Sigma residual is still larger than the requested accuracy.
 //
 // With a reliable lower bound the same escape is safe provided that the
 // enlarged Delta is capped at the certified gap.
 if( UsesPureLevelStabilization() ) {
  const auto err = max_error();
  const auto d_one = read_DStart( 1 );
  const auto certificate_error = std::max( DSTS + Sigma , VarValue( 0 ) );
  const bool significant_certificate_error =
   ( err < INFshift ) && ( certificate_error > err );
  const bool tiny_direction = significant_certificate_error &&
   ( d_one <= LStabSmall * std::max( certificate_error , err ) );
  // Use both the stopping tolerance and the requested level displacement as
  // scales.  At a stalled level the trial-point variation can be several
  // accuracy units and still be negligible compared with Delta; treating
  // that as meaningful progress lets the ordinary NS rule immediately undo
  // every long-term increase.
  const auto accuracy_progress = err < INFshift ? 10 * err : VarValue( 0 );
  // On an unbounded recession the method can also make thousands of tiny,
  // monotone serious steps: each one is larger than the requested accuracy,
  // yet negligible compared with the still-open aggregate certificate.  Let
  // that persistent slow drift count as stagnation as well.  The factor 10
  // leaves ordinary progress alone (with the default LStabSmall this means
  // less than 10% of the unresolved certificate) and the tiny-direction plus
  // consecutive-step guards below still have to agree before Delta changes.
  const auto certificate_progress =
   10 * LStabSmall * certificate_error;
  const auto progress_scale = std::max( { accuracy_progress ,
                                         LStabSmall * f_level_Delta ,
                                         certificate_progress } );
  const bool tiny_progress = ( err < INFshift ) &&
   ( std::abs( DeltaFi ) <= progress_scale );
  bool has_reliable_lb = lb > -INFshift;
  // A valid global bound does not guarantee a well-conditioned projection.
  // Persistent tiny null steps must also trigger target recovery; excluding
  // them can shrink Delta to roundoff while the certified gap remains open.
  if( tiny_direction && tiny_progress )
   ++LevelStagCntr;
  else if( ( ! significant_certificate_error ) ||
           ( ( err < INFshift ) &&
             ( std::abs( DeltaFi ) > 10 * progress_scale ) ) )
   LevelStagCntr = 0;

  const auto stagnation_limit = std::max< Index >( 3 , MnNSC );
  if( LevelStagCntr >= stagnation_limit ) {
   // Keep an independent certificate even when it is too weak to guide the
   // next target. Otherwise the same bound immediately caps every escape
   // and can cause a tiny-step cycle. A later empty-level/model certificate
   // seeds a fresh sequence of targets; keep the best certificate separately.
   if( ! TrueLB && f_global_LB > -INFshift ) {
    f_level_target_LB = -INFshift;
    f_level_LB = -INFshift;
    f_level_reliable_LB = false;
    lb = -INFshift;
    has_reliable_lb = false;
    }

   // A single ordinary increase was insufficient on the cycling cases that
   // motivate this rule.  Take two geometric level increases at once, while
   // guarding the arithmetic used to form the absolute target.
   const auto old_delta = f_level_Delta;
   const auto increase = LStabIncr * LStabIncr;
   const auto max_delta = std::numeric_limits< VarValue >::max() / 4;
   if( f_level_Delta <= 0 )
    f_level_Delta = LStabDlt *
                    std::max( std::abs( UpFiLmb.back() ) , VarValue( 1 ) );
   if( f_level_Delta >= max_delta / increase )
    f_level_Delta = max_delta;
   else
    f_level_Delta *= increase;

   if( ! has_reliable_lb )
    f_level_Delta = std::max(
     f_level_Delta , LStabDlt *
     std::max( std::abs( UpFiLmb.back() ) , VarValue( 1 ) ) );

   if( has_reliable_lb ) {
    const auto gap = UpFiLmb.back() - lb;
    if( gap > 0 ) {
     // A tiny multiplicative change is immediately undone by the NS rule and
     // returns to the same local cycle.  Probe a genuinely different scale,
     // then let ordinary null-step relaxation search back from it.
     f_level_Delta = std::max( f_level_Delta , LStabDlt * gap );
     f_level_Delta = std::min( f_level_Delta ,
                               ( 1.0 - LStabM ) * gap );
     }
    else {
     LevelStagCntr = 0;
     return;
     }
    }

   BLOG( 1 , " ~ level LT: tiny direction (D*_1 = " << shrt << d_one
           << ", Sigma = " << Sigma << "), Delta " << old_delta
           << " -> " << f_level_Delta << ", LB = " << lb
           << ", TrueLB = " << TrueLB << std::endl );

   LevelStagCntr = 0;
   // a null step that has not changed the master is a noise reduction here
   // too: the count goes on, or the same few steps, this increase included,
   // could repeat forever without reaching the maximum
   if( serious_step || MPchgs )
    LevelNRCntr = 0;
   else
    ++LevelNRCntr;
   CSSCntr = 0;
   CNSCntr = 0;
   f_level_value = UpFiLmb.back() - f_level_Delta;
   install_level_stabilization();
   return;
   }
  }
 else
  LevelStagCntr = 0;

 // Pure-level safeguard:
 // If this is a null step but the master problem has not actually changed,
 // do not apply the ordinary NS rule Delta <- m_l Delta.
 // Instead, override it and enlarge Delta.
 //
 // Rationale: shrinking Delta raises the level and relaxes the target. This
 // is meaningful after an informative NS, but not after a non-informative
 // one, where no useful model information was generated.
 // The safeguard is only needed when the level multiplier is small: this is
 // the ill-conditioned regime where pure-level aggregation divides by eta.
 // With eta already sizeable, increasing Delta can over-tighten the level and
 // cause an increase/shrink cycle; let the ordinary NS rule relax it instead.
 const auto level_eta = MasterPB ? MasterPB->get_level_multiplier() : 0.0;
 const bool small_level_eta = level_eta <= 1.0;
 if( ( ! serious_step ) && UsesPureLevelStabilization() &&
        ( ! MPchgs ) && small_level_eta ) {
  f_level_Delta *= LStabIncr;

  if( f_level_reliable_LB ) {
   const auto rlb = reliable_level_LB();
   if( rlb > -INFshift ) {
    const auto gap = UpFiLmb.back() - rlb;
    if( gap > 0 )
     f_level_Delta = std::min( f_level_Delta , gap );
    }
  }

  // Count this as a special level-noise / non-informative NS event.
  ++LevelNRCntr;

  BLOG( 1 , " ~ level NR: MP unchanged, Delta increased to "
          << shrt << f_level_Delta << std::endl );

  if( f_level_Delta <= 0 &&
      ( ! f_level_reliable_LB || reliable_level_LB() <= -INFshift ) )
   f_level_Delta = LStabDlt * std::max( std::abs( UpFiLmb.back() ) , 1.0 );

  f_level_value = UpFiLmb.back() - f_level_Delta;
  install_level_stabilization();
  return;
  }

 if( serious_step && gated_update && UsesPureLevelStabilization() &&
     ( lb <= -INFshift ) && ( ! f_level_reliable_LB ) &&
     ( UpFiLmb.back() < INFshift ) && ( old_ref < INFshift ) &&
     ( vStar.back() < INFshift ) &&
     ( old_ref - UpFiLmb.back() >= f_level_Delta / LStabIncr ) ) {
  // the model value at d*: v* is relative to the center the step started
  // from, which old_ref holds, UpRifFi being already the new one
  const auto level_model_value = old_ref + vStar.back();
  const auto level_model_gap =
   std::max( UpFiLmb.back() - level_model_value , VarValue( 0 ) );
  const auto level_model_ratio =
   level_model_gap / std::max( std::abs( level_model_value ) , VarValue( 1 ) );

  if( level_model_ratio <= LStabSmall ) {
   f_level_Delta *= LStabIncr;
   CSSCntr = 0;
   }
  }

 // reset the NR counter if needed
 if( serious_step || MPchgs )
  LevelNRCntr = 0;

 if( ( ! serious_step ) && gated_update )
  f_level_Delta *= LStabM;

 if( f_level_Delta <= 0 &&
     ( ! f_level_reliable_LB || reliable_level_LB() <= -INFshift ) )
  f_level_Delta = LStabDlt * std::max( std::abs( UpFiLmb.back() ) , 1.0 );

 f_level_value = UpFiLmb.back() - f_level_Delta;
 install_level_stabilization();
 }

/*--------------------------------------------------------------------------*/

bool BundleSolver::discard_inconsistent_level_bound( VarValue value )
{
 if( ! UsesLevelStabilization() || ! std::isfinite( value ) ||
     ! std::isfinite( f_global_LB ) )
  return( false );
 const auto tolerance = max_error( value , RelAcc );
 if( ! std::isfinite( tolerance ) || tolerance < 0 ||
     f_global_LB <= value + tolerance )
  return( false );

 BLOG( 1 , " ~ inconsistent algorithmic level LB " << def << f_global_LB
           << " above evaluated value " << value << ": discarding bound"
           << std::endl );
 // A feasible value disproves this bound, but is not a replacement LB.
 // Keep user-provided bounds, the centre, bundle and master objective.
 f_global_LB = f_level_target_LB = f_level_LB = -INFshift;
 f_level_reliable_LB = false;
 f_level_Delta = 0;
 return( true );
}

/*--------------------------------------------------------------------------*/

void BundleSolver::drop_ds_level( void )
{
 MasterPB->set_f_lev( INFshift );
 if( f_level_Delta > 0 ) {
  f_level_Delta *= LStabM;
  f_level_value = UpFiLmb.back() - f_level_Delta;
  }
 // with the cutoff as the global lower bound of the master, the row of the
 // level clamped at the cutoff has the same side as the bound row
 if( ( f_cutoff_LB > -INFshift ) && ( ! f_cutoff_LB_off ) ) {
  f_cutoff_LB_off = true;
  global_LB_row();
  sync_fictitious_LB();
  }
 }

/*--------------------------------------------------------------------------*/

bool BundleSolver::level_refuted( void )
{
 if( ! ( MasterPB && RifeqFi && std::isfinite( UpRifFi.back() ) ) )
  return( false );

 // the level as the master has it [see install_level_stabilization()]
 const auto lev = std::max( f_level_value , f_cutoff_LB );
 const bool level = ( master_stabilization() == MasterProblemBlock::kLevel );

 // a point where the function is below the level is there already, and the
 // model is not above the function: no need to solve anything
 if( UpFiBest < lev - max_error() ) {
  BLOG( 1 , " ~ empty level " << def << lev << " refuted: the function is "
            << UpFiBest << " at a point" << std::endl );
  f_MP_fault = true;
  if( ! level )
   drop_ds_level();
  return( true );
  }

 MasterPB->set_f_lev( INFshift );
 if( level )
  MasterPB->restore_initial_level_objective();

 const auto rc = solve_master_problem();
 auto model = INFshift;
 if( ( rc == Solver::kOK ) || ( rc == Solver::kLowPrecision ) ) {
  // the value of the model at the step, as FormD_once() reads it
  std::vector< double > v;
  master_model( v );
  model = UpRifFi.back() + v.back();
  if( NrEasy )
   for( Index k = 0 ; k < NrFi ; ++k )
    if( IsEasy[ k ] )
     model -= UpRifFi[ k ];
  }

 // within the accuracy the level is taken as not empty: a level that is
 // empty by less than that is no bound worth having
 if( std::isfinite( model ) && ( model <= lev + max_error() ) ) {
  BLOG( 1 , " ~ empty level " << def << lev << " refuted: the model is "
            << model << " at the step of the master without it"
            << std::endl );
  f_MP_fault = true;
  if( ! level )
   drop_ds_level();
  return( true );
  }

 if( level )
  MasterPB->remove_initial_level_objective();
 install_level_stabilization();
 return( false );
 }

/*--------------------------------------------------------------------------*/

void BundleSolver::record_level_lower_bound( VarValue lb )
{
 if( ! std::isfinite( lb ) || lb <= -INFshift )
  return;
 // with a fictitious lower bound on some component the model is not a
 // minorant of the function, and an empty level proves nothing
 if( std::find( FictLB.begin() , FictLB.end() , true ) != FictLB.end() )
  return;
 if( f_global_LB < lb ) {
  f_global_LB = lb;
  }
 if( master_stabilization() == MasterProblemBlock::kLevel )
  f_level_target_LB = std::max( f_level_target_LB , lb );
 // Reject a new certificate too if a point evaluated earlier disproves it.
 discard_inconsistent_level_bound( std::min( UpFiBest ,
                  UpFiLmbdef == NrFi + 1 ? UpFiLmb.back() : INFshift ) );
 }

/*--------------------------------------------------------------------------*/

BundleSolver::VarValue BundleSolver::LB_translation( void ) const
{
 // the primal iterate frame is absolute, but its value row has no constant
 // of the 0-th component, which is removed [see integer_start()]
 if( UsesPrimalMaster() && MPV2Form ) {
  const auto z0 = zeroth_component();
  const VarValue c0 = z0 ? z0->get_constant_term() : 0;
  return( f_convex ? c0 : - c0 );
  }

 // the displacement frame removes the linear and hard-component reference
 // values (but not exact easy components); in the dual iterate frame
 // x_bar . z already translates the linear and exact-easy terms, as for the
 // level row, so only hard-component references are removed
 VarValue rf = 0;
 if( ( ! UsesPrimalMaster() ) && MPV2Form ) {
  for( Index k = 0 ; k < NrFi ; ++k )
   if( ( ! NrEasy ) || ( ! IsEasy[ k ] ) )
    rf += UpRifFi[ k ];
  }
 else {
  rf = UpRifFi.back();
  if( NrEasy )
   for( Index k = 0 ; k < NrFi ; ++k )
    if( IsEasy[ k ] )
     rf -= UpRifFi[ k ];
  }

 return( rf );
 }

/*--------------------------------------------------------------------------*/

void BundleSolver::global_LB_row( void )
{
 // the value row of the primal master has the hard components and b only,
 // hence it cannot bound the function when there are easy components
 if( ( ! MasterPB ) || ( UsesPrimalMaster() && NrEasy ) )
  return;

 // with no value at the stability centre there is nothing to translate the
 // bound with, and the master is left as it is; as the level, the bound is
 // absolute in the primal iterate frame, save for the constant of the 0-th
 // component
 const bool absolute = UsesPrimalMaster() && MPV2Form;
 VarValue rf = LB_translation();
 if( ! std::isfinite( rf ) )
  return;

 /* The row lacks the quadratic part Q( x ) = sum_j ( rho_j / 2 ) x_j^2 of
  * the 0-th component [see MasterProblemBlock::set_zeroth_quadratic()],
  * hence with it the true bound is one of f - Q [see global_LB_row() in
  * BundleSolver.h], which the row bounds; the cutoff is instead a value of
  * f, and it would cut off an optimum at which f - Q is below it, hence it
  * is left out. In the frame of the centre rf has Q( x_bar ), which the
  * model of f - Q has not: removing it, when the values at the centre are
  * those of the reference, gives the exact translation instead of one
  * weaker by Q( x_bar ) >= 0. */
 const auto & rho = MasterPB->get_zeroth_quadratic();
 const bool quad = std::any_of( rho.begin() , rho.end() ,
                                []( double r ) { return( r > 0 ); } );
 if( quad && ( ! absolute ) && RifeqFi )
  for( Index j = 0 ; j < rho.size() ; ++j )
   rf -= ( rho[ j ] / 2 ) * Lambda[ j ] * Lambda[ j ];

 // the cutoff, if it is above the true bound and has not been put aside
 const VarValue tlb = TrueLB ? LowerBound.back() : -INFshift;
 // (not with a margin, where the predicted decrease has to be free to go
 // below it [see dblCutOffGap])
 const VarValue cp = ( f_cutoff_LB_off || quad || gap_cutoff() )
                     ? -INFshift : cutoff_point();
 f_cutoff_LB = ( cp > tlb ) ? cp : -INFshift;

 // the row is in the frame of the stability centre, hence it changes as
 // the centre moves; the master is only told when it does
 const VarValue lb = std::max( tlb , f_cutoff_LB );
 const VarValue row = ( lb > -INFshift ) ? lb - rf : -INFshift;
 if( row != f_LB_row ) {
  f_LB_row = row;
  MasterPB->set_global_LB( row );
  }
 }

/*--------------------------------------------------------------------------*/

void BundleSolver::recovery_master( void )
{
 // with integer Variable the master may have no multipliers
 if( ( ! MasterPB ) || ( RecMPThr >= 1 ) || ( ! f_int_var.empty() ) )
  return;

 // the mass lambda of the rows of each component, by which the dual
 // solution divides their multipliers, and the share rho of the mass of the
 // master taken by the bound rows: r of the global one, gamma_k of that of
 // the k-th component [see dblRecMPThr]
 const bool glb = ( f_LB_row > -INFshift );
 const double r = glb ? MasterPB->get_r() : 0;
 const double lambda = MasterPB->get_lambda();
 auto share = []( double m , double mass ) {
  return( mass > 0 ? m / mass : ( m > 0 ? 1.0 : 0.0 ) );
  };

 double rho = share( r , lambda + r );
 for( Index k = 0 ; k < NrFi ; ++k ) {
  if( NrEasy && IsEasy[ k ] )
   continue;
  // without its bound, a component with no diagonal item would leave the
  // master unbounded, and it has no combination to give anyway
  if( MasterPB->get_diagonal_count( hard_k( k ) ) == 0 )
   return;
  if( LowerBound[ k ] > -INFshift )
   rho = std::max( rho , share( MasterPB->get_gamma( hard_k( k ) ) ,
                                lambda ) );
  }

 if( rho <= RecMPThr )
  return;

 // || R* || / lambda, the residual of the combination that the dual
 // solution gives, R* being the aggregate z* times the mass it is divided by
 auto residual = [ this ]( void ) {
  try {
   return( std::sqrt( MasterPB->get_dual_norm_squared() ) *
           MasterPB->aggregate_mass() / MasterPB->get_lambda() );
   }
  catch( const std::exception & ) {
   return( NaNshift );
   }
  };
 const double res0 = ( f_log && ( LogVerb > 0 ) ) ? residual() : NaNshift;

 // the bound rows out, the master solved, the bound rows back: their
 // Modification reach the Solver of the master at its next solve, while
 // the Variable keep the solution of this one, of which the aggregates
 // of the method, as after any solve, are not
 if( glb )
  MasterPB->set_global_LB( -INFshift );
 for( Index k = 0 ; k < NrFi ; ++k )
  if( ( ! ( NrEasy && IsEasy[ k ] ) ) && ( LowerBound[ k ] > -INFshift ) )
   MasterPB->set_LB( hard_k( k ) , -INFshift );

 const auto rc = solve_master_problem();
 const bool ok = ( rc == Solver::kOK ) || ( rc == Solver::kLowPrecision );
 const double res1 = ( f_log && ( LogVerb > 0 ) && ok ) ? residual()
                                                       : NaNshift;
 if( ok ) {
  Zvalid.assign( NrFi , false );
  Zformed.assign( NrFi , false );
  f_aggregate_valid = false;
  }

 if( glb )
  MasterPB->set_global_LB( f_LB_row );
 for( Index k = 0 ; k < NrFi ; ++k )
  if( ( ! ( NrEasy && IsEasy[ k ] ) ) && ( LowerBound[ k ] > -INFshift ) )
   MasterPB->set_LB( hard_k( k ) , LowerBound[ k ] );

 // a failed solve leaves no multipliers: those of the method are given
 // back by solving the master as it was
 if( ! ok )
  solve_master_problem();

 BLOG( 0 , "Recovery master: rho = " << def << rho << ", status " << rc
       << ", ||R*|| / lambda = " << res0 << " -> " << res1 << std::endl );

 }  // end( BundleSolver::recovery_master() )

/*--------------------------------------------------------------------------*/

void BundleSolver::master_model( std::vector< double > & v ) const
{
 // the Solver of the master may have the values already
 const auto & slvs = MasterPB->get_registered_solvers();
 auto mslv = slvs.empty() ? nullptr :
  dynamic_cast< MasterProblemModelValueSolver * >( slvs.front() );
 if( mslv )
  mslv->get_model_values( v );
 if( v.size() != NrFi + 1 )
  MasterPB->get_model_values( v );
 }

/*--------------------------------------------------------------------------*/

void BundleSolver::read_vStar( const std::vector< double > & v )
{
 // a component with no linearization and no lower bound has no model; nor
 // has one with the fictitious bound, the value of which is that of the
 // bound [see sync_fictitious_LB()], and then neither has the total, while
 // in the former case this may have the global lower bound
 for( Index k = 0 ; k < NrFi ; ++k )
  vStar[ k ] = std::isfinite( v[ k ] ) ? v[ k ] : INFshift;
 vStar.back() = std::isfinite( v.back() ) ? v.back() : INFshift;

 for( Index k = 0 ; k < NrFi ; ++k )
  if( ( k < FictLB.size() ) && FictLB[ k ] )
   vStar[ k ] = vStar.back() = INFshift;

 // the values of the hard components are translated by those at the centre,
 // while those of the easy ones are not
 if( NrEasy && ( vStar.back() < INFshift ) )
  for( Index k = 0 ; k < NrFi ; ++k )
   if( IsEasy[ k ] )
    vStar.back() -= UpRifFi[ k ];
 }

/*--------------------------------------------------------------------------*/

void BundleSolver::sync_fictitious_LB( void )
{
 if( ! MasterPB )
  return;

 // A hard component with no diagonal item (a vertical one enters the row
 // sum_i theta^k_i + gamma^k = lambda of the dual master with a zero
 // coefficient) models F_k as the max over an empty set of affine pieces,
 // i.e., the improper constant -infinity, and with no lower bound of its
 // own it leaves the primal master unbounded and the dual one infeasible
 // (gamma^k is fixed to 0, hence lambda = 0). If the master has a finite
 // global lower bound, this is all right: lambda = 0 and r = 1 satisfy the
 // normalization lambda + r - omega = 1 (in the primal one, the row
 // LB <= b*d + sum_k v^k bounds the components from below), and the
 // component is left as it is. Not so with easy components, which the dual
 // master may be unable to scale: then lambda is fixed to 1, r is 0 (with
 // omega = 0, i.e., under the proximal stabilization, the trust region or
 // none; r = omega - 1 under the level one and r = omega under the doubly
 // stabilized one, where the bound and the level leave only the term
 // r ( LB - f_lev )) and the row bounds nothing [see
 // MasterProblemBlock::set_global_LB()], and
 // the first master, which no evaluation precedes, is unbounded with
 // nothing of the easy components in it. Otherwise, i.e., with no global
 // lower bound or with easy components, it gets the fictitious bound
 // v^k >= 0 of MasterProblemBlock::set_fictitious_LB(), which makes it
 // "disappear" (gamma^k becomes a free multiplier absorbing lambda), also
 // when all the components are empty, a master that its Solver has to solve
 // as any other.
 // The next evaluation either refills the bundle (a cut is added, and the
 // bound removed here the next time) or returns F_k = -INF, which is
 // propagated as kUnbounded and not masked by the fictitious bound.
 // Components with a genuine lower bound never need it.
 const bool global_lb = ( f_LB_row > -INFshift ) && ( ! NrEasy );
 for( Index k = 0 ; k < NrFi ; ++k ) {
  if( NrEasy && IsEasy[ k ] )
   continue;
  const bool want = ( MasterPB->get_diagonal_count( hard_k( k ) ) == 0 ) &&
                    ( LowerBound[ k ] <= - INFshift ) && ( ! global_lb );
  // an active fictitious bound is set again at every call, since
  // set_reference() rebuilds the bound from the physical lower bound and
  // may overwrite it while FictLB[ k ] is still true
  if( want ) {
   MasterPB->set_fictitious_LB( hard_k( k ) , true );
   FictLB[ k ] = true;
   }
  else
   if( FictLB[ k ] ) {
    // a finite physical bound collected by FormD() has already replaced the
    // fictitious one through set_LB(), and set_fictitious_LB( false ) would
    // erase it: then only the flag is cleared
    if( LowerBound[ k ] <= - INFshift )
     MasterPB->set_fictitious_LB( hard_k( k ) , false );
    FictLB[ k ] = false;
    }
  }
 }

/*--------------------------------------------------------------------------*/

void BundleSolver::component_lower_bounds( void )
{
 // collect and set individual lower bounds, if any: if the MPSolver
 // accepts them, collect and if necessary set the individual
 // lower bounds. note that if all of them are finite and the 0-th component
 // is not there their sum would give an alternative valid global lower bound.
 // however, the same information is already encoded in the individual bounds,
 // hence it's of no use. The MasterProblemBlock accepts individual lower
 // bounds on every component, so they are forwarded unconditionally.

 for( Index k = 0 ; k < NrFi ; ++k ) {
  if( NrEasy && IsEasy[ k ] )  // skip easy components
   continue;

  // get the lower bound out of the C05Function
  auto LwrBndk = cw( k ) * ( f_convex ?   v_c05f[ k ]->get_global_lower_bound()
                          :  - v_c05f[ k ]->get_global_upper_bound() );

  // use it to update the lower estimate in Lambda
  update_LwFiLambd( k , LwrBndk );

  if( LwrBndk != LowerBound[ k ] ) {  // if it has changed
   LowerBound[ k ] = LwrBndk;         // record the new value

   // pass the raw lower bound to the master: MPB stores it as the
   // native bound of its PFB and handles any required translation
   // (gamma * LB term coefficient) internally as the reference
   // F_k( x_bar ) evolves via set_reference. The legacy pre-shift
   // " LwrBndk -= UpRifFi[ k ] " is gone, paralleling the removal of
   // the per-cut alpha promotion in GetGi
   if( MasterPB )
    MasterPB->set_LB( hard_k( k ) , LwrBndk );
   }
  }

 }  // end( BundleSolver::component_lower_bounds )

/*--------------------------------------------------------------------------*/

void BundleSolver::FormD( void )
{
 // New oracle cuts change the recovery problem. Bound retries for an
 // unchanged model, while allowing genuine cutting-plane progress at a NS.
 if( MPchgs )
  f_level_recoveries = 0;
 do {
  f_level_retry = false;
  f_aggregate_valid = false;
  FormD_once();
  } while( f_level_retry );
}

/*--------------------------------------------------------------------------*/

void BundleSolver::recover_level_master( const char * reason )
{
 f_aggregate_valid = false;
 Zvalid.assign( NrFi , false );
 Zformed.assign( NrFi , false );
 vStar.assign( NrFi + 1 , INFshift );
 Sigma = DSTS = DST = NrmZ = NrmZ2 = EpsU = INFshift;
 if( level_gap_closed() ) {
  Result = kOK;
  return;
  }
 // the cutoff as the global lower bound of the master is the first thing to
 // go, before any restart: with the centre within the accuracy of it the
 // level master is degenerate [see the error handling of FormD_once()]
 if( ( f_cutoff_LB > -INFshift ) && ( ! f_cutoff_LB_off ) ) {
  f_cutoff_LB_off = true;
  global_LB_row();
  if( f_cutoff_LB <= -INFshift ) {
   BLOG( 1 , " ~ unusable level aggregate (" << reason
             << "): cutoff bound removed" << std::endl );
   f_level_retry = true;
   Result = kStillRunning;
   return;
   }
  }
 if( ++f_level_recoveries > 2 ) {
  BLOG( 1 , " ~ unusable level aggregate (" << reason
            << "): restart limit reached" << std::endl );
  Result = kLowPrecision;
  return;
  }
 BLOG( 1 , " ~ unusable level aggregate (" << reason
           << "): restarting proximal probe " << f_level_recoveries
           << std::endl );
 const auto target_bound = f_level_target_LB;
 reset_level_stabilization();  // keeps the centre and the bundle
 f_level_target_LB = target_bound;
 t = tInit;
 tHasChgd = true;
 MasterPB->set_t( t );
 f_level_retry = true;
 Result = kStillRunning;
}

/*--------------------------------------------------------------------------*/

void BundleSolver::forget_global_LB( VarValue L )
{
 // with L in the master, what it proves is a bound on max{ f , L }, which
 // is one on f if it is clearly above L; one clearly below L does not come
 // from L, the master being at least L. Only a bound at L, up to the
 // accuracy, may be L itself, and it goes, the level with it
 auto tol = max_error( L , RelAcc );
 if( ! ( std::isfinite( tol ) && ( tol >= 0 ) ) )
  tol = RelAcc * std::max( VarValue( 1 ) , std::abs( L ) );
 const auto at_L = [ L , tol ]( VarValue lb ) {
  return( ( lb > -INFshift ) && ( std::abs( lb - L ) <= tol ) );
  };

 if( at_L( f_global_LB ) )
  f_global_LB = -INFshift;

 if( at_L( f_box_LB ) )
  f_box_LB = -INFshift;

 if( at_L( f_level_LB ) || at_L( f_level_target_LB ) ) {
  f_level_LB = f_level_target_LB = -INFshift;
  f_level_reliable_LB = false;
  f_level_Delta = 0;
  }

 // LowerBound, TrueLB and the bound row of the master anew, from the Block
 // and the estimate of this call only
 f_est_LB_in = -INFshift;
 if( MasterPB )
  update_global_LB();

 }  // end( BundleSolver::forget_global_LB )

/*--------------------------------------------------------------------------*/

BundleSolver::VarValue BundleSolver::block_global_LB( void ) const
{
 return( f_convex ?   f_Block->get_valid_lower_bound( false )
                  : - f_Block->get_valid_upper_bound( false ) );
 }

/*--------------------------------------------------------------------------*/

void BundleSolver::update_global_LB( void )
{
 auto LwrBnd = block_global_LB();

 // the estimate given to this compute() is a bound as well [see
 // set_value_estimate()], and what is proved with it goes with it at the
 // next call [see forget_global_LB()]
 if( f_est_LB > LwrBnd ) {
  LwrBnd = f_est_LB;
  f_est_LB_in = std::max( f_est_LB_in , f_est_LB );
  }

 if( LwrBnd != LowerBound.back() ) {
  if( TrueLB ) {  // if the global lower bound was a "true" one, its value
   // is "baked in" the total lower and upper estimate of the function value
   // in Lambda: ensure it is recomputed. this works both if the bound was
   // there and it is changed and if it is reset
   if( UpFiLmbdef > NrFi ) {
    --UpFiLmbdef;
    UpFiLmb.back() = INFshift;
    }
   if( LwFiLmbdef > NrFi ) {
    --LwFiLmbdef;
    LwFiLmb.back() = -INFshift;
    }
   }

  TrueLB = ( LwrBnd > -INFshift );  // if it's finite it's a true LB

  // if a true global lower bound was not there and it is set, then ensure
  // it will be properly "baked in" the total lower and upper estimate
  if( TrueLB ) {
   if( UpFiLmbdef > NrFi ) {
    --UpFiLmbdef;
    UpFiLmb.back() = INFshift;
   }
   if( LwFiLmbdef > NrFi ) {
    --LwFiLmbdef;
    LwFiLmb.back() = -INFshift;
    }
   }

  // if the total upper estimate in Lambda needs be recomputed, do it now
  // the only role of the total upper estimate in Lambda in the master
  // problem is to translate the global lower bound (if any); this will
  // be done during the final call to SetLowerBound()
  if( UpFiLmbdef == NrFi ) {
   ++UpFiLmbdef;  // all components + the sum computed
   UpFiLmb.back() = std::accumulate( UpFiLmb.begin() , --(UpFiLmb.end()) ,
                                     Fi0_Lmb() );
   // note that here the global lower bound (if any) is "baked in" the total
   // upper function estimate
   if( TrueLB && ( UpFiLmb.back() < LwrBnd ) )
    UpFiLmb.back() = LwrBnd;
   }

  // if the total lower estimate in Lambda needs be recomputed, do it now
  if( LwFiLmbdef == NrFi ) {
   ++LwFiLmbdef;  // all components + the sum computed
   LwFiLmb.back() = std::accumulate( LwFiLmb.begin() , --(LwFiLmb.end()) ,
                                     Fi0_Lmb() );
   // note that here the global lower bound (if any) is "baked in" the total
   // lower function estimate
   if( TrueLB && ( LwFiLmb.back() < LwrBnd ) )
    LwFiLmb.back() = LwrBnd;
   }

  // the reference value is still that at the stability centre
  if( RifeqFi )
   UpRifFi.back() = UpFiLmb.back();

  LowerBound.back() = LwrBnd;        // in all cases, record it

  }  // end( if( the global lower bound has changed ) )

 // the global lower bound of the master: the true one or the cutoff, as
 // the largest of the two, translated with the current stability centre
 // (this must come before the level is installed, which the cutoff bounds)
 global_LB_row();

 if( ! TrueLB )  // if no true LB, see if "conditional" one is there
  LowerBound.back() = f_convex
                      ?   f_Block->get_valid_lower_bound( true )
                      : - f_Block->get_valid_upper_bound( true );

 }  // end( BundleSolver::update_global_LB )

/*--------------------------------------------------------------------------*/

void BundleSolver::FormD_once( void )
{
 // initialize the Master Problem Solver- - - - - - - - - - - - - - - - - - -
 // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

 // change/set t as required- - - - - - - - - - - - - - - - - - - - - - - - -

 // Special treatment of the "empty Master Problem" case: some hard
 // component has no subgradient, so that the master knows nothing of its
 // value but a lower bound, possibly fictitious [see sync_fictitious_LB()].
 // This is a feasibility problem, which should give a feasible point as
 // close as possible to the starting one, as the quadratic stabilizing term
 // gives only if the 0-th component is null: with a linear one (e.g., the
 // right-hand sides of the rows a Lagrangian relaxation relaxes) a large t
 // moves the point along it, which can take it far from the domain of the
 // components still unknown. In order to "stay as close as possible", t is
 // temporarily decreased to its minimum value [see dbltEmpty]. As soon as
 // every hard component has a subgradient, the current value of t is
 // restored (Prevt is used to hold it).

 // the last master was solved without the trust region, or with one
 // enlarged past tMaior to reach the domain: its radius is back to t, and
 // within tMaior once a point of the domain is known
 if( f_tr_open ) {
  f_tr_open = false;
  tHasChgd = true;
  }
 if( ( master_stabilization() == MasterProblemBlock::kTrustRegion ) &&
     RifeqFi && ( t > tMaior ) ) {
  t = tMaior;
  tHasChgd = true;
  }

 // the bundle is empty if some hard component has no diagonal item, a
 // vertical one being a piece of its domain and not of its model
 bool empty_bundle = ( NrEasy < NrFi ) && ( ! MasterPB );
 if( ( NrEasy < NrFi ) && MasterPB )
  for( Index k = 0 ; k < NrFi ; ++k )
   if( ( ! ( NrEasy && IsEasy[ k ] ) ) &&
       ( MasterPB->get_diagonal_count( hard_k( k ) ) == 0 ) ) {
    empty_bundle = true;
    break;
    }

 // the reference value of t needs a diagonal linearization of every hard
 // component and the value at the centre [see intTScale]
 if( f_t_ref_due && ( ! empty_bundle ) && ( UpFiLmb.back() < INFshift ) )
  update_t_ref();

 // the same holds when a later call does not know the value at the
 // stability centre, which Modification have changed, and these have also
 // removed items from the bundle: the model that is left does not say
 // where the function is now, the first point with a finite value becomes
 // the centre whatever its value [see continuous_step()], and with a large
 // t that point can be far away; so the centre is evaluated first, the
 // master giving the point of the domain closest to it with the t of an
 // empty bundle. a model that has kept all its items, only changed by the
 // Modification, keeps its t, with which the master is also much better
 // conditioned than with a tiny one. this is for the proximal term, alone
 // or with the level: the trust region does the same below, and t means
 // nothing to the level alone and to no stabilization
 if( UpFiLmb.back() < INFshift )
  f_items_lost = false;
 const auto stbl = master_stabilization();
 const bool unknown_centre = ( SCalls > 1 ) && f_items_lost &&
                             ( UpFiLmb.back() >= INFshift ) &&
                             ( ( stbl == MasterProblemBlock::kProximal ) ||
                               ( stbl ==
                                 MasterProblemBlock::kDoublyStabilized ) );

 if( empty_bundle || unknown_centre ) {
  // the t of an empty bundle [see dbltEmpty], none if it is negative
  const VarValue te = tEmpty < 0 ? t : tEmpty == 0 ? tMinor
                      : std::min( tMaior , tEmpty );
  if( ( t != te ) && std::isnan( Prevt ) ) {
   Prevt = t;
   t = te;
   tHasChgd = true;
   }
  }
 else
  if( ! std::isnan( Prevt ) ) {
   if( t != Prevt ) {
    t = Prevt;
    tHasChgd = true;
    }
   Prevt = NaNshift;
   }

 // with the trust region, as long as no point of the domain is known the
 // MP has no subgradient to choose its point by (the bundle may well not be
 // empty, but it only has vertical linearizations), and the box is what
 // keeps it close to the centre, as the projection a quadratic term gives:
 // each MP starts from tMinor, enlarged only as much as needed to reach the
 // domain [see below], and t comes back once a point of the domain is known
 if( master_stabilization() == MasterProblemBlock::kTrustRegion ) {
  if( UpFiLmb.back() >= INFshift ) {
   if( f_tr_t0 == 0 )  // the t an empty bundle has put aside, if any
    f_tr_t0 = std::isnan( Prevt ) ? t : Prevt;
   if( t != tMinor ) {
    t = tMinor;
    tHasChgd = true;
    }
   }
  else
   if( f_tr_t0 > 0 ) {
    t = f_tr_t0;
    f_tr_t0 = 0;
    tHasChgd = true;
    }
  }

 // the stability centre, if it has moved since the last master, and t are
 // given together: what depends on both is only written once
 if( f_ref_due )
  set_master_reference( true );

 if( tHasChgd ) {
  if( MasterPB )
   MasterPB->set_t( t );
  tHasChgd = false;
  }

 component_lower_bounds();

 // collect and set the global lower bound, if any- - - - - - - - - - - - - -
 // note: this used to be done elsewhere, in particular after each function
 //       evaluation. the rationale was that in the Lagrangian case one would
 //       do heuristics as a part of the computation, and these could produce
 //       a better lower bound that one may immediately want to check. but
 //       the truth is that one does not: the real way in which a lower bound
 //       is useful is when it enters the master problem and helps in getting
 //       the optimality conditions. thus, the right place to check and
 //       update the lower bound(s) is right before the master problem is
 //       solved. the conditional lower bound ( TrueLB == false ) is indeed
 //       useful right after the function computation to prove unboundedness,
 //       but it is available then, and anyway it typically does not change
 //       when the function is computed, unlike the "hard" one

 update_global_LB();

 if( MasterPB && MasterPB->has_initial_level_objective() &&
     f_level_initialized ) {
  MasterPB->remove_initial_level_objective();
  install_level_stabilization();
  }

 // Without its level row the doubly stabilized master is already proximal:
 // use that first solve to seed Delta, without changing its objective or
 // invoking the pure-level objective-removal machinery. A reset after model
 // modifications may require a new probe; a reliable LB takes precedence.
 const bool doubly_level_probe = MasterPB &&
  ( master_stabilization() == MasterProblemBlock::kDoublyStabilized ) &&
  ( ! f_tdisc_done ) && ( ! f_level_initialized ) && ( ! empty_bundle ) &&
  ( reliable_level_LB() <= -INFshift ) &&
  ( UpFiLmbdef == NrFi + 1 );

 // the pure level master probes whenever it has its initial objective and
 // the value at the centre is known, at the first iteration of a call as
 // well: the restart of recover_level_master() may come there, and without
 // the probe it would take again the level that has just been refuted
 const bool initial_level_probe =
  MasterPB && UsesLevelStabilization() &&
  ( MasterPB->has_initial_level_objective() || doubly_level_probe ) &&
  RifeqFi &&
  std::isfinite( UpFiLmb.back() );

 if( initial_level_probe )
  MasterPB->set_f_lev( INFshift );
 else {
  refresh_level_after_master();
  // A repeated call may already have a certified closed level gap. Solving
  // its projection at the centre can produce a zero level multiplier, which
  // carries no normalized aggregate. Use the independent bound certificate
  // before asking the master for such an aggregate, as for an empty level.
  if( level_gap_closed() ) {
   Result = kOK;
   return;
   }
  }

 // the fictitious bounds of the empty components [see sync_fictitious_LB()]
 sync_fictitious_LB();

 // true if the master has already been tried again with t as it was
 // before the empty bundle brought it down to its minimum
 bool t_restored = false;
 bool domain_known = false;  // the MP without the trust region has points

 // true if the master Solver has already failed on a numerical error in
 // this call: what it says afterwards is not taken at face value
 bool mp_failed = false;

 // true if the level row of the doubly stabilized master has been removed
 // in this call, after a failure of the master Solver
 bool ds_level_off = false;

 // 1 while the cutting-plane master found unbounded is solved again in a
 // bounded box around the centre, 2 once it has been, 0 before; the
 // unbounded direction of the easy components does not move x, that of the
 // cutting-plane model of a hard component does [see easy_says_it()]
 int cp_boxed = 0;

 for( ; ; )  // error-handling loop - - - - - - - - - - - - - - - - - - - - - -
 {           // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  // ensure the master Solver will not take too much time; the recovery
  // from a failure of the master may solve it many times, and the time
  // limit holds there as well
  if( MaxTime < INFshift ) {
   const double left = MaxTime - get_elapsed_time();
   if( left <= 0 ) {
    BLOG( 2 , std::endl << "Bundle::FormD: time is up in the MP" );
    Result = kStopTime;
    return;
    }
   if( const auto slv = master_solver() )
    limit_time( *slv , left );
   }

  int mps = Solver::kOK;
  if( MasterPB ) {
   std::vector< double > Lbox( NumVar ) , Ubox( NumVar );
   for( Index i = 0 ; i < NumVar ; ++i ) {
    const auto & bounds = box_of( i );
    Lbox[ i ] = bounds.first;
    Ubox[ i ] = bounds.second;
    if( cp_boxed == 1 ) {  // [ L , U ] within 1 + | x_i | of the centre
     const double c = std::clamp( double( Lambda[ i ] ) , Lbox[ i ] ,
                                  Ubox[ i ] );
     const double r = 1 + std::abs( c );
     Lbox[ i ] = std::max( Lbox[ i ] , c - r );
     Ubox[ i ] = std::min( Ubox[ i ] , c + r );
     }
    }
   MasterPB->set_box( Lbox , Ubox );

   // the trust region is back unless the master is being solved without
   // it on purpose
   if( ( master_stabilization() == MasterProblemBlock::kTrustRegion ) &&
       ( ! f_tr_open ) && ( MasterPB->get_t() == Inf< double >() ) )
    MasterPB->set_t( t );

   const auto rc = solve_master_problem();
   // an OK or a low-precision OK from the inner Solver counts as kOK;
   // anything else is forwarded so the surrounding error-handling kicks in
   mps = ( rc == Solver::kOK || rc == Solver::kLowPrecision )
         ? Solver::kOK : rc;
   }

  /* The cutting-plane master solved again in a bounded box [see below]:
   * the box bounds the cutting-plane models of the hard components, not a
   * direction of the easy components that leaves x where it is, hence if
   * the master is still unbounded the easy components say it, and
   * otherwise the cuts do not bound the model, as without easy components.
   * Anything else the boxed master gives proves nothing either. */
  if( cp_boxed == 1 ) {
   cp_boxed = 2;
   const bool unbounded = UsesPrimalMaster()
                          ? ( mps == Solver::kUnbounded )
                          : ( mps == Solver::kInfeasible );
   if( MasterPB ) {  // the box of the next master is [ L , U ] again
    std::vector< double > Lbox( NumVar ) , Ubox( NumVar );
    for( Index i = 0 ; i < NumVar ; ++i ) {
     const auto & bounds = box_of( i );
     Lbox[ i ] = bounds.first;
     Ubox[ i ] = bounds.second;
     }
    MasterPB->set_box( Lbox , Ubox );
    }
   if( unbounded ) {
    Result = kUnbounded;
    return;
    }
   BLOG( 1 , std::endl << "Bundle::FormD: unbounded cutting-plane MP" );
   Result = kError;
   return;
   }

  /* With the trust region the primal MP may be empty only because its box
   * is too small to reach the region the vertical linearizations leave. The
   * box is then enlarged until the MP is no longer empty, which with a box
   * starting from tMinor [see above] gives a point of the domain close to
   * the centre, as the projection a quadratic term gives. Once the box is
   * as large as tMaior, the MP is solved once without it: if it is still
   * empty so is the domain, otherwise the domain is just far from the
   * centre, which may be anywhere as long as no point of it is known, and
   * the box goes on growing past tMaior (which bounds t as a
   * stabilization: t goes back within it once a point of the domain is
   * known). The step of the MP without the box is never used. */
  if( ( master_stabilization() == MasterProblemBlock::kTrustRegion ) &&
      may_be_empty() ) {
   const bool empty = UsesPrimalMaster() ? ( mps == Solver::kInfeasible )
                                         : ( mps == Solver::kUnbounded );
   if( f_tr_open && ( ! empty ) ) {  // the domain is not: the box is back
    f_tr_open = false;
    domain_known = true;
    t *= mxIncr;
    MasterPB->set_t( t );
    BLOG( 2 , std::endl << "Bundle::FormD: the domain is not empty, trust "
                           "region enlarged to t = " << t );
    continue;
    }
   if( empty && ( ! f_tr_open ) && ( ( t < tMaior ) || domain_known ) &&
       ( t * mxIncr < Inf< double >() ) ) {
    t *= mxIncr;
    MasterPB->set_t( t );
    BLOG( 2 , std::endl << "Bundle::FormD: empty MP, trust region "
                           "enlarged to t = " << t );
    continue;
    }
   if( empty && ( ! f_tr_open ) && ( ! domain_known ) ) {
    f_tr_open = true;
    MasterPB->set_t( Inf< double >() );
    BLOG( 2 , std::endl << "Bundle::FormD: empty MP, solved without the "
                           "trust region" );
    continue;
    }
   }

  if( mps == Solver::kOK ) {         // everything's alright
   if( MasterPB && UsesPureLevelStabilization() &&
       ! MasterPB->aggregate_is_valid() ) {
    recover_level_master( "normalization" );
    return;
    }
   f_easy_first_MP = false;          // see easy_says_it()

   /* Deleting items cures a master Solver that fails on the bundle, not
    * one that fails on the master itself, e.g., because it stops at its own
    * iteration limit where it cannot tell that the master is empty or
    * unbounded: then the master is solved without the item, the new trial
    * point gives that item (or a similar one) back, and the null steps go
    * on until MaxIter. Each iteration in which the master fails deletes at
    * least one item, hence after as many of them, with no serious step in
    * between, as the items the bundle can hold the whole bundle has been
    * renewed by the failures, and the master Solver is given up. When the
    * failures empty the bundle and the step is null it is given up sooner,
    * as the bundle the next iteration builds is the same [see below]. An
    * iteration in which the level row of the doubly stabilized master has
    * been removed after a failure counts as one in which the master fails,
    * although it deletes nothing, so that such iterations are finitely
    * many as well between two serious steps. */
   if( ( mp_failed || ds_level_off ) &&
       ( ++f_mp_fail_its > ItemVcblr.size() ) ) {
    BLOG( 1 , std::endl << "Bundle::FormD: MP failed in " << f_mp_fail_its
                        << " iterations since the last serious step" );
    Result = kError;
    return;
    }
   break;
   }

  /* see the twin test in compute(): with vertical linearizations around, an
   * empty primal master may be the level set rather than the domain, and
   * relaxing the level is what tells the two apart */

  const bool level_empty = UsesPrimalMaster()
                           ? ( mps == Solver::kInfeasible )
                           : ( mps == Solver::kUnbounded );

  if( UsesLevelStabilization() && f_level_initialized &&
      ( f_level_value < INFshift ) && level_empty && ! mp_failed ) {
   // an empty level is a lower bound only if the Solver of the master is
   // right, which it is not always: the master without the level row, which
   // has a solution, is solved, and if the model is at most the level there
   // the level is not empty [see level_refuted()]
   if( level_refuted() ) {
    if( master_stabilization() == MasterProblemBlock::kLevel ) {
     recover_level_master( "empty level refuted" );
     return;
     }
    break;  // the doubly stabilized master is the proximal one this time
    }

   // A conclusive empty-level status is the level method's bound update.
   // It does not require another optimization of the cutting-plane model.
   if( master_stabilization() == MasterProblemBlock::kLevel )
    f_aggregate_valid = false;
   record_level_lower_bound( f_level_value );
   BLOG( 2 , " ~ empty-level LB = " << def << f_level_value << std::endl );
   if( level_gap_closed() ) {
    Result = kOK;
    return;  // no fresh master solution: compute() uses the gap certificate
    }
   if( ! refresh_level_after_master( true ) ) {
    if( master_stabilization() == MasterProblemBlock::kLevel ) {
     recover_level_master( "empty level refresh made no progress" );
     return;
     }
    BLOG( 1 , std::endl
              << "Bundle::FormD: empty level refresh made no progress" );
    // the domain is empty: because of the vertical linearizations or of the
    // linear Constraint, or of the easy components at the first master
    // after they changed [see easy_says_it()]
    Result = ( may_be_empty() || ( NrEasy && easy_says_it() ) ) ?
	     int( kInfeasible ) : int( kError );
    return;
    }
   continue;
   }

  // An unreliable pure-level solve is retried with the unit-mass probe;
  // deleting valid cuts cannot cure an undefined level normalization.
  if( UsesPureLevelStabilization() && mps != Solver::kStopTime ) {
   recover_level_master( "master solve" );
   return;
   }

  /* If it's not OK, three things can happen: unfeasible, unbounded, or a
   * numerical error.
   *
   * The primal Master Problem is
   *
   *    P_{B,Lambda,t}:   inf{ Fi_{B,Lambda}( d ) + D_t( d ) }
   *
   * where Fi_{B,Lambda}() is the cutting-plane model and D_t() is the
   * stabilisation term, although with easy components the most natural
   * implementation is actually in terms of the dual
   *
   *    D_{B,Lambda,t}:   inf{ Fi_{B,Lambda}*( z ) + D_t*( -z ) }
   *
   * The primal Master Problem can therefore be unfeasible only if there
   * are vertical linearizations. With Quadratic or BoxStep stabilisation
   * the primal Master Problem can never be "naturally" unbounded. Yet,
   * it can still be unbounded if the dual Master Problem is empty,
   * which can happen if there are easy components. If there are not,
   * the inner Solver returning kInfeasible/unbounded can only be a
   * numerical error in disguise. */

  /* The status the inner Solver reports is that of the *formulation* the
   * Master Problem is written in, so it has to be read back into the primal
   * one before it can be interpreted: an empty primal shows up as an
   * unbounded dual, and an unbounded primal as an empty dual (the same
   * conversion the level-emptiness test above makes). */

  const bool primal_empty = UsesPrimalMaster()
                            ? ( mps == Solver::kInfeasible )
                            : ( mps == Solver::kUnbounded );
  const bool primal_unbounded = UsesPrimalMaster()
                                ? ( mps == Solver::kUnbounded )
                                : ( mps == Solver::kInfeasible );

  // an empty MP is an answer if the vertical linearizations make it so,
  // or if the easy components do at the first master after they changed;
  // an unbounded one only in the latter case [see easy_says_it()], and the
  // cutting-plane one only if it still is in a bounded box [see below];
  // after a failure of the MP Solver neither is believed
  const bool easy_answer = NrEasy && easy_says_it() && ( ! mp_failed );

  // with an empty bundle t is at dbltEmpty [see above], tMinor by default,
  // and the master of a Bundle with easy components is then a badly scaled
  // problem, the stabilizing term vanishing against their data, which a
  // master Solver may well declare empty or unbounded when it is not: the
  // verdict is the easy components' answer only if the master solved again
  // with t where it was before the empty bundle (Prevt) still gives it. The
  // same holds for an empty master with vertical linearizations: with a
  // centre far from the domain they cut, the step to reach it is large with
  // respect to tMinor, and a master Solver may say the master is empty when
  // only its scaling is bad
  if( ( ( easy_answer && ( primal_empty || primal_unbounded ) ) ||
        ( primal_empty && may_be_empty() && ( ! mp_failed ) ) ) &&
      ( ! t_restored ) && ( ! std::isnan( Prevt ) ) ) {
   t_restored = true;
   t = Prevt;
   Prevt = NaNshift;
   if( MasterPB )
    MasterPB->set_t( t );
   BLOG( 2 , std::endl << "Bundle::FormD: MP empty or unbounded with t at "
                          "its minimum, solving again with t = " << t );
   continue;
   }

  if( primal_empty ) {                // the MP is (primal) empty
   if( ( ( ! may_be_empty() ) || mp_failed ) && ( ! easy_answer ) )
    mps = Solver::kError;             // it must be a numerical error
   else {                             // vertical linearizations, rows or easy
    Result = kInfeasible;             // the MP can really be infeasible
    return;                           // nothing else to do
    }
   }

  // the cutting-plane master, i.e., with no stabilization or with the
  // trust region at an infinite t, is unbounded when the cuts do not bound
  // the model, which deleting items cannot cure
  if( primal_unbounded && ( ! easy_answer ) && ( ! mp_failed ) &&
      ( trust_region_radius() == INFshift ) ) {
   BLOG( 1 , std::endl << "Bundle::FormD: unbounded cutting-plane MP" );
   Result = kError;
   return;
   }

  // the cutting-plane master with hard components can be unbounded because
  // of their models as well as of the easy components: it is solved again
  // in a bounded box, where only the latter can make it unbounded
  if( primal_unbounded && easy_answer && ( NrEasy < NrFi ) &&
      ( trust_region_radius() == INFshift ) && ( ! cp_boxed ) ) {
   cp_boxed = 1;
   BLOG( 2 , std::endl << "Bundle::FormD: unbounded cutting-plane MP, "
                          "solving it again in a bounded box" );
   continue;
   }

  if( primal_unbounded ) {            // the MP is (primal) unbounded
   if( ! easy_answer )                // it is not the easy components'
    mps = Solver::kError;             // it must be a numerical error
   else {                             // the easy components say it
    Result = kUnbounded;              // the MP can really be unbounded
    return;                           // nothing else to do
    }
   }

  if( mps == Solver::kStopTime ) {  // stopped by time limit
   Result = kStopTime;
   break;
   }

  // mps == Solver::kError, i.e., there has been a numerical problem in
  // the inner Solver; it's not yet time to despair, as by eliminating
  // items it may be possible to solve the problem. An empty or unbounded
  // master after that is rather the same trouble in disguise (a Solver that
  // recovers badly from it may well say "infeasible or unbounded"), and it
  // is handled as an error as well [see above]
  // the level row of the doubly stabilized master is an aid as well, and
  // a level close to an empty one gives its multiplier values by which the
  // Solver may fail, which deleting items cannot cure: the master is solved
  // again without it, i.e., as the proximal one, and the next level is
  // nearer to the value at the centre
  if( ( master_stabilization() == MasterProblemBlock::kDoublyStabilized ) &&
      ( ! f_tdisc_done ) && f_level_initialized &&
      ( f_level_value < INFshift ) && ( ! mp_failed ) && ( ! ds_level_off ) ) {
   ds_level_off = true;
   drop_ds_level();
   BLOG( 2 , std::endl << "Bundle::FormD: error in MP, level row removed" );
   continue;
   }

  mp_failed = true;

  // the cutoff as the global lower bound of the master is only an aid, and
  // with it the master may be badly conditioned (say, with almost all the
  // mass on its row): it is the first thing to go, for the rest of the call
  if( ( f_cutoff_LB > -INFshift ) && ( ! f_cutoff_LB_off ) ) {
   f_cutoff_LB_off = true;
   global_LB_row();
   sync_fictitious_LB();  // without the cutoff, the empty components may
                          // need their fictitious bound again
   if( f_cutoff_LB <= -INFshift ) {
    BLOG( 2 , std::endl << "Bundle::FormD: error in MP, cutoff bound "
                           "removed" );
    continue;
    }
   }

  BLOG( 2 , std::endl << "Bundle::FormD: error in MP, emergency delete" );

  Index i = InINF;

  // the last *removable* item in the bundle is eliminated; walk all
  // global names from the top, pick the first removable one with
  // positive theta ("in base, non-zero multiplier")
  if( MasterPB ) {
   for( Index j = Index( ItemVcblr.size() ) ; j-- ; )
    if( ( OOBase[ j ] >= 0 ) &&
        ( read_theta_global( j ) >= 1e-15 ) ) {
     i = j;
     break;
     }
   }

  if( i == InINF )  // there are no *removable* items in Base - - - - - - - -
  for( Index j = get_max_name() ; j-- ; )  // pick any removable item
    if( ( OOBase[ j ] >= 0 ) && ( OOBase[ j ] < Inf< SIndex >() ) ) {
     i = j;
     break;
     }

  if( i == InINF ) {  // there are no removable items at all - - - - - - - -
   // with an empty bundle t has been brought down to its minimum [see
   // above], which leaves the master of a Bundle with easy components a
   // badly scaled problem, the quadratic term vanishing against their
   // data: before giving up, t goes back where it was and the master is
   // solved once more
   if( ( ! t_restored ) && ( ! std::isnan( Prevt ) ) ) {
    t_restored = true;
    t = Prevt;
    Prevt = NaNshift;
    if( MasterPB )
     MasterPB->set_t( t );
    BLOG( 2 , std::endl << "Bundle::FormD: MP failure with t at its "
                           "minimum, solving again with t = " << t );
    continue;
    }

   // the items that are not removable only for a while are the ones that
   // have entered the bundle at this iteration (the new linearizations, the
   // aggregated ones): without any of them the model is still a model of
   // the function, only a coarser one, and Delete() keeps the books of the
   // aggregated one and of the representative of the component as for any
   // other item, so when nothing else is left they go as well rather than
   // the whole call failing; the unremovable ones (OOBase == - Inf) stay
   for( Index j = get_max_name() ; j-- ; )
    if( ( OOBase[ j ] < 0 ) && ( OOBase[ j ] > - Inf< SIndex >() ) ) {
     i = j;
     break;
     }

   if( i == InINF ) {
    BLOG( 1 , std::endl << "Bundle::FormD: unrecoverable MP failure." );
    Result = kError;
    return;
    }

   BLOG( 2 , std::endl << "Bundle::FormD: error in MP, item " << i
	               << " of this iteration deleted" );
   }

  // i can be deleted, do it and try again hoping this will solve the
  // numerical issue in the master problem

  if( pool_mode() == 3 ) {
   // if BPar7 tells that the removal must be "hard", actually remove the
   // linearization from the global pool, as Delete() does not do that
   inhibit_Modification( true );
   v_c05f[ ItemVcblr[ i ].first ]->delete_linearization(
                                                   ItemVcblr[ i ].second );
   inhibit_Modification( false );
   pool_changed( ItemVcblr[ i ].first , ItemVcblr[ i ].second );
   }
  Delete( i );

  }  // end ( error-handling loop )- - - - - - - - - - - - - - - - - - - - -
     //- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

 if( Result == kStopTime )
  return;  // no fresh aggregate exists after an interrupted master solve

 // read Sigma* (aggregated linearization error)
 if( MasterPB )
  Sigma = MasterPB->get_aggregated_alpha();
 // read v*, the predicted decrease in Lambda1 w.r.t. the value in Lambda, in
 // total and of each component; it is the value of the model there, not the
 // one that the solution of the master says that it is, which may be below
 // it by as much as the master is not solved exactly; the difference is kept
 // for master_inexact()
 //
 // if any (non-easy) component does not have any subgradient in the bundle
 // this value is not well-defined (the master problem is added an
 // artificial constraint to make v[ k ] bounded), and it is +INF for that
 // component, and therefore for the total v* (the sum)
 //
 // for easy components, the master problem produces the *exact* Fi-value
 // (up = lw) at its point, which is stored unmodified in vStar[ k ] for it
 // to be retrieved later by FormLambda1(), and which is only a lower
 // estimate along a step that FormLambda1() has scaled [see
 // PrepareLambda1()]
 f_mp_viol = f_mp_gap = 0;
 f_lw1_model = ( MasterPB != nullptr );
 if( MasterPB ) {
  std::vector< double > v;
  master_model( v );
  f_mp_viol = std::max( v.back() - MasterPB->get_FiBLambda() , 0.0 );
  if( ! std::isfinite( f_mp_viol ) )
   f_mp_viol = 0;
  read_vStar( v );

  // the gap that the Solver of the master has left
  if( ! MasterPB->get_registered_solvers().empty() ) {
   const auto slv = MasterPB->get_registered_solvers().front();
   f_mp_gap = slv->get_ub() - slv->get_lb();
   }
  if( ! ( std::isfinite( f_mp_gap ) && ( f_mp_gap > 0 ) ) )
   f_mp_gap = 0;

  // in the dual form the former difference has all of the error, the gap
  // being a part of it: the two are to be summed in both forms
  if( ! MasterPB->is_primal() )
   f_mp_viol = std::max( f_mp_viol - f_mp_gap , 0.0 );
  }

 // Sigma* in the primal form comes out of the value of v that the Solver
 // gives, with z* = - d* / t, and is the error of no aggregate: it may be
 // below minus the gap, and - D*_t - Sigma* - gap is the lower bound of the
 // Solver, a bound on f only up to the proximal term; in the dual form it is
 // that of the multipliers
 const VarValue SigmaErr = MasterPB && MasterPB->is_primal() ? f_mp_gap : 0;

 // get_aggregated_alpha() returns Sigma* *translated* by the reference
 // Fi-value for the HARD components (their cuts are stored in
 // linearization-error form, refreshed against the current reference by
 // set_reference), while the EASY ones have their value entered into the
 // model un-translated, so their reference Fi-value has to be added here
 if( NrEasy )
  for( Index k = 0 ; k < NrFi ; ++k )
   if( IsEasy[ k ] )
    Sigma += UpRifFi[ k ];

 // v* of this master, for the function the bundle has [see dblCutOffGap]
 f_vstar_fresh = RifeqFi && ( vStar.back() < INFshift );

 // Validate before bound publication, aggregate-cut creation or stopping.
 // The error is meaningful only against a known reference function value.
 if( master_stabilization() == MasterProblemBlock::kLevel && RifeqFi &&
     ( ! std::isfinite( Sigma ) ||
       Sigma < - max_error( UpRifFi.back() , RelAcc ) ) ) {
  recover_level_master( "linearization error" );
  return;
  }
 f_aggregate_valid = true;

 #if CHECK_BAD_F & 1
  // if so required, check for "very negative Sigma" and print a warning on
  // std::cerr if it is found; however, do that only if (an upper bound on
  // the correct value of) Fi is known, for otherwise the linearization
  // errors have been computed against an arbitrary reference value and
  // they easily be negative "by chance", so the same holds for Sigma,
  // without this indicating a problem; this may happen either at the very
  // first call to compute(), or at the first iteration of a subsequent
  // call to compute() where Modification have made the Fi-value invalid
  if( UpFiLmb.back() < INFshift ) {
   auto rel_error = ( Sigma / std::max( std::abs( UpRifFi.back() ) , 1.0 ) );
   if( rel_error < - CHECK_BAD_F_EPS )
    std::cerr << std::endl << "Warning[ " << SCalls << ", " << ParIter
              << " ]: Sigma = " << rel_error << std::endl;
   }
 #endif

 // t* relative to the t of the serious steps [see intTScale]
 if( TScale & 8 )
  tStar = f_t_par[ 4 ] * ( f_t_ss_max > 0 ? f_t_ss_max : t );

 DSTS = read_DStart( std::abs( tStar ) );  // D_{t*}( z* )

 // Sigma* + D*_{t*}( -z* ) is the "maximum expected increase" used in
 // the stopping criterion, EpsU is that relative to Fi( Lambda )
 if( UpFiLmb.back() < INFshift )
  EpsU = ( DSTS + Sigma ) / std::max( std::abs( UpFiLmb.back() ) ,
                                      double( 1 ) );
 else
  EpsU = 1;  // ensure EpsU is initialized somehow

 Zvalid.assign( NrFi , false );    // the z[ i ] are no longer valid
 Zformed.assign( NrFi , false );

 // D_{t~}( z* ) under the level stabilizations, t~ the parameter of the
 // proximal master whose step is d* [see
 // MasterProblemBlock::get_step_scale()], and D_t( z* ) under the proximal
 // one, where t~ is t, and under the trust region
 {
  const double ts = ( MasterPB && ( trust_region_radius() <= 0 ) &&
                      ( master_stabilization() !=
                        MasterProblemBlock::kProximal ) )
                    ? MasterPB->get_step_scale() : t;
  f_t_step = ( ts > 0 ) && std::isfinite( ts ) ? ts : t;
  DST = read_DStart( f_t_step );
  }

 // Delta* = DST + Sigma* is <= - v*, and a weaker requirement about
 // how much the (total) function must increase for a NS to be declared;
 // however, this only holds if v* is "true", which means that all the
 // components have some diagonal linearization in their bundle; otherwise
 // v* is "fake" and so is Delta* (but anyway, this means that any finite
 // lower bound is much better than what we currently have)

 // Compute || d* ||_2 from the physical step: its relation to the
 // normalized aggregate depends on the stabilization and multiplier mass.
 NrmD = NrmDInf = 0;
 if( MasterPB ) {
  const auto d = MasterPB->get_d_vector();
  for( const auto v : d ) {
   NrmD += v * v;
   NrmDInf = std::max( NrmDInf , std::abs( v ) );
   }
  }
 NrmD = sqrt( NrmD );

 /* The recovery from a failure of the master Solver may delete every item
  * it can, and the master of what is left then gives d* = 0: the trial
  * point is the stability centre, whose items are all the next bundle has.
  * If this happens at two iterations in a row, the items of the second come
  * from the centre as well, the next master is the same as that of the
  * second but for t, and so is its failure: rather than going round until
  * the limit on f_mp_fail_its [see above], the master Solver is given up. */
 if( mp_failed && ( NrmD == 0 ) &&
     std::none_of( OOBase.begin() , OOBase.begin() + get_max_name() ,
                   []( SIndex o ) {
                    return( ( o > - Inf< SIndex >() ) &&
                            ( o < Inf< SIndex >() ) );
                    } ) ) {
  if( ++f_mp_null_its > 1 ) {
   BLOG( 1 , std::endl << "Bundle::FormD: MP failed with an empty bundle "
                          "and d* = 0 at " << f_mp_null_its
                       << " iterations in a row" );
   Result = kError;
   return;
   }
  }
 else
  f_mp_null_its = 0;

 // Reuse ||d*|| for the Euclidean norm when the stabilization provides a
 // scalar relation to MPB's aggregate, including the box/domain normals;
 // NrmZ2 is the Euclidean norm, which the t heuristics read, and NrmZ the
 // one of intWZNorm, which the stopping test reads
 NrmZ = NrmZ2 = 0;
 if( MasterPB ) {
  // d* = - t~ z* in both forms, the initial level probe included [see
  // MasterProblemBlock::get_step_scale()]
  double step_scale = 0.0;
  if( master_stabilization() == MasterProblemBlock::kProximal ||
      master_stabilization() == MasterProblemBlock::kDoublyStabilized ||
      master_stabilization() == MasterProblemBlock::kLevel )
   step_scale = MasterPB->get_step_scale();

  const bool scalar = ( step_scale > 0.0 ) && std::isfinite( step_scale );
  if( scalar )
   NrmZ2 = NrmD / step_scale;
  if( ( ! scalar ) || ( ( WZNorm & 3 ) != 2 ) ) {
   // Other norms/stabilizations, or an unusable scalar denominator:
   // retain get_z_vector()'s handling of the aggregate and zero mass.
   auto tZ = MasterPB->get_z_vector();
   if( ! scalar )
    NrmZ2 = ::norm( tZ , 2 );
   NrmZ = ( ( WZNorm & 3 ) == 2 ) ? NrmZ2 : ::norm( tZ , WZNorm & 3 );
   }
  else
   NrmZ = NrmZ2;
  }

 // with no hard component there is no aggregate to take the norm of, and
 // the mass the rows of a component share, which the norm is divided by, is
 // zero: the master problem is the problem, and the essential subgradient at
 // its optimum is zero
 if( NrEasy == NrFi )
  NrmZ = NrmZ2 = NrmD = NrmDInf = 0;

 /* In the primal proximal master z* = - d* / t comes from d*, which is the
  * optimal one only if the master is solved exactly. The objective of the
  * master is strongly convex with modulus 1 / t, hence the optimal d^o is
  * within sqrt( 2 t gap ) of d*, gap being that of its Solver, and the
  * aggregate z^o = - d^o / t of the optimal multipliers within
  * sqrt( 2 gap / t ) of z* in the 2-norm (sqrt( n ) times as much in the
  * 1-norm); also, D_t( z^o ) + Sigma^o is minus the optimal value, i.e., at
  * most DST + Sigma* + gap. This is what the stopping test and the lower
  * bound of z* = 0 have to use [see IsOptimal()], since z* = 0 with a
  * positive gap may well be that of an answer d* = 0 of a Solver that has
  * stopped early. A gap within the least accuracy that the Solver is ever
  * asked for [see kMinMPAcc] is taken as none, as in master_inexact(). */
 f_z_err = 0;
 if( MasterPB && MasterPB->is_primal() &&
     ( f_mp_gap > eps_fi( UpFiLmb.back() , kMinMPAcc ) ) &&
     ( master_stabilization() == MasterProblemBlock::kProximal ) &&
     ( f_t_step > 0 ) && std::isfinite( f_t_step ) && ( NrEasy < NrFi ) ) {
  f_z_err = std::sqrt( 2 * t * f_mp_gap ) / f_t_step;
  if( ( WZNorm & 3 ) == 1 )
   f_z_err *= std::sqrt( double( NumVar ) );
  }

 // if still needed, compute the scaling factor for z*
 if( NrmZFctr == INFshift )
  compute_NrmZFctr();

 // if the scaling factor could be computed one can check if z* == 0
 // has happened and declare a globally valid LB
 // the bound is the one of the last iteration, not the largest ever found:
 // with a Lagrangian function the upper bound is the value of the
 // convexified primal solution that has become feasible, i.e., of the one
 // that get_dual_solution() gives (and get_var_solution() of a
 // LagrangianDualSolver after it), which is the one of the last iteration,
 // and so has to be the bound. Whether z^* is "zero" is decided by NZEps,
 // which nobody really knows how to set, so that the bound may be wrong at
 // any iteration, the last one as well as any other; taken at the same
 // iteration as the value it comes from it is "that value + v^*" with v^*
 // not positive, hence it is at least never above the upper bound
 // In pure-level mode the aggregate is obtained by dividing the master
 // multipliers by the level multiplier.  With a very aggressive target this
 // can make NrmZ numerically tiny while DSTS + Sigma still proves that the
 // aggregate is far from an optimality certificate.  Promoting that vector to
 // a global LB makes the level gap-driven, collapses Delta, and recreates the
 // tiny-step cycle.  Require the complete certificate error to be accurate
 // before treating an approximately-zero pure-level vector as a reliable
 // bound.
 const bool accurate_level_aggregate =
  ( ! UsesPureLevelStabilization() ) ||
  ( DSTS + Sigma <= max_error() );

 // v^*, the value of the model, gives a bound only if the master is solved
 // exactly, while - ( D*_t + Sigma* ) gives one whatever d* is: the smaller
 // of the two is taken;
 // and v^* is taken as not positive: an exact oracle guarantees it by
 // convexity, while with an inexact one (or by rounding) the linearizations
 // may be above the function, the errors Sigma negative and v^* positive,
 // and UpFiLmb + v^* would then be above the value at the current point; the
 // bound is that value, i.e., z^* = 0 still certifies the stop, with no gap
 // with the cutoff as the global lower bound of the master, the bound is one
 // on max{ f , f_cutoff_LB }, hence one on f only if it is above f_cutoff_LB
 // (by more than the accuracy, as otherwise it may just be that row); the
 // pure level master has no such bound, save at its initial probe and with
 // lambda fixed, when it is a proximal master [see LevelIsProximal()]; and,
 // as for IsOptimal() and box_lower_bound(), the linearization errors have
 // to be computed w.r.t. the value at the centre (RifeqFi), which a change
 // of the 0-th component, say, makes no longer true while that value is
 // known: the master is then one of the old function, and z* = 0 certifies
 // nothing of the new one
 if( ( ( master_stabilization() != MasterProblemBlock::kLevel ) ||
       initial_level_probe || LevelIsProximal() ) && RifeqFi &&
     f_aggregate_valid &&
     ( UpFiLmb.back() < INFshift ) && ( vStar.back() < INFshift ) &&
     ( NrmZFctr < INFshift ) && ( NrmZ + f_z_err <= NrmZFctr * NZEps ) &&
     accurate_level_aggregate ) {
  const auto lb = UpFiLmb.back() + std::min( { vStar.back() ,
                                               - DST - Sigma - SigmaErr ,
                                               VarValue( 0 ) } );
  if( ( f_cutoff_LB <= -INFshift ) || ( lb - max_error() > f_cutoff_LB ) ) {
   f_global_LB = lb;
   refresh_level_after_master();
   }
 }

 // the bound of box_lower_bound() needs no test on z*, hence it is valid
 // whatever dblNZEps is, and the stop of IsOptimal() on it is a "solid" one;
 // not with the gap of the primal proximal master, which leaves z* a
 // subgradient of the model at y* only within f_z_err
 f_box_LB = f_z_err > 0 ? -INFshift : box_lower_bound();
 if( ( f_box_LB > f_global_LB ) &&
     ( ( f_cutoff_LB <= -INFshift ) ||
       ( f_box_LB - max_error() > f_cutoff_LB ) ) ) {
  f_global_LB = f_box_LB;
  BLOG( 1 , " ~ box LB = " << def << f_box_LB << std::endl );
  refresh_level_after_master();
  }

 if( initial_level_probe && MasterPB ) {
  if( doubly_level_probe && ( reliable_level_LB() > -INFshift ) )
   refresh_level_after_master();  // the probe itself may certify a bound
  else if( std::isfinite( UpFiLmb.back() ) &&
           std::isfinite( vStar.back() ) ) {
   f_level_Delta = std::max( - vStar.back() , VarValue( 0 ) );
   // A tiny t can make the proximal prediction arbitrarily small. Since
   // doubly stabilized SS do not increase t when the level is inactive,
   // retain the exogenous gap as a floor to avoid locking in tiny steps.
   if( doubly_level_probe || f_level_Delta <= 0 )
    f_level_Delta = std::max( f_level_Delta ,
     LStabDlt * std::max( std::abs( UpFiLmb.back() ) , VarValue( 1 ) ) );
   f_level_LB = -INFshift;
   f_level_reliable_LB = false;
   f_level_value = UpFiLmb.back() - f_level_Delta;
   f_level_initialized = true;
   }
  else
   refresh_level_after_master();
  BLOG( 2 , " ~ initial level probe: predicted decrease = " << def
            << - vStar.back() << ", Delta = " << f_level_Delta
            << std::endl );
  }

 }  // end( BundleSolver::FormD )

/*--------------------------------------------------------------------------*/

int BundleSolver::continuous_trial_point( double & tot_time ,
                                          long & tot_NrEvls , Index & cnt )
{
 f_pool_ns = false;  // set again by pool_separation(), if it decides

 // check if the master problem has to be solved more accurately - - - - - -
 //- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 // this comes before anything that the error of the master may disturb, and
 // before the oracles, whose answer would be wasted: once it is passed, a
 // step that cannot be decided is so because of the oracles, which is what
 // noise reduction is for

 f_MP_fault = master_inexact();
 if( f_MP_fault && ( ParIter < MaxIter ) && tighten_master() ) {
  BLOG( 1 , " ~ inexact MP: error " << shrt << f_mp_viol << " + " << f_mp_gap
            << " > " << f_MP_tol << ", solved again" << std::endl );
  return( eLoopNext );
  }

 // check if "ex-ante" Noise Reduction is needed - - - - - - - - - - - - - -
 //- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 // ensure that the Sigma* is "not too negative", if it is increase t (if
 // possible) and re-solve the MP; note that this kind of NR only happens if
 // the oracle is "unfaithful", i.e., it pretends to provide information with
 // the required accuracy but in fact it does not
 //
 // however, avoid doing any of this if the linearization errors are not
 // computed w.r.t. the "true" value of UpFiLmb but w.r.t. a "random"
 // reference value, since then the fact that linearization errors are
 // negative is not meaningful
 //
 // in the primal proximal master Sigma* comes out of the answer of the
 // Solver, and with exact oracles it may be as low as
 // - max{ || z* || sqrt( 2 t eps ) , eps + D*_t( z* ) }, eps being the gap
 // plus the excess of the model over the value given [see SigmaErr in
 // FormD_once()]: that part of it is a fault of the master, not of the
 // oracles, and with max{ 2 , 1 / m3 } eps added to Sigma* the test below
 // cannot hold because of it alone (with m3 <= 0 no multiple of eps
 // suffices, and the test is not made while eps > 0). Elsewhere no such
 // bound is proved, and Sigma* is used as it is
 VarValue SigmaNR = Sigma;
 if( MasterPB && MasterPB->is_primal() &&
     ( master_stabilization() == MasterProblemBlock::kProximal ) &&
     ( f_mp_gap + f_mp_viol > 0 ) )
  SigmaNR = m3 > 0 ? Sigma + std::max( 2.0 , 1 / m3 ) *
                             ( f_mp_gap + f_mp_viol )
                   : VarValue( INFshift );
 if( ( ! UsesPureLevelStabilization() ) &&
     RifeqFi && ( vStar.back() < INFshift ) &&
     ( SigmaNR < - max_error( UpRifFi.back() , RelAcc ) ) &&
     ( SigmaNR <= - m3 * DST ) ) {
  if( ! noise_reduction() ) {
   BLOG( 1 , " ~ stop: NR required but t maximum" << std::endl );
   Result = kLowPrecision;
   return( eLoopStop );
   }

  BLOG( 2 , " ~ NR: t increased to " << shrt << t << std::endl );
  return( eLoopNext );
  }

 // update out-of-base counters- - - - - - - - - - - - - - - - - - - - - - -

 UpdtCntrs();

 // Hard Long-Term t-strategy for quadratic stabilization- - - - - - - - - -
 //- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 // the hard long-term t-strategy requires t to increase if the step is too
 // small, and therefore has to be checked before the others
 // however, it is only viable under a quadratic stabilization
 //
 // however, avoid doing any of this if the linearization errors are not
 // computed w.r.t. the "true" value of UpFiLmb (the GBS master is always
 // a quadratically stabilized MasterProblemBlock, so the test is
 // unconditional)
 //
 // the sign of tStar only chooses the stopping criterion, hence the largest
 // t that is set here is its absolute value

 if( ( ! UsesPureLevelStabilization() ) &&
     ( tStar != 0 ) && ( ( tSPar1 & tSP1Msk ) == kHLTTS ) && RifeqFi ) {

  double AFL = std::abs( UpFiLmb.back() );
  if( AFL < 1 )
   AFL = 1;

  if( abs( vStar.back() ) <= tSPar2 * EpsU * AFL ) {
   BLOG( 1 , "small v => increase t" << std::endl << "           " );

   // the t for which - v( t ) == vt is known exactly if it is before the end
   // tM of the interval where the solution is known as a function of t. After
   // that there is the bound v( t ) >= v( tM ) - ( t - tM ) * q, which gives
   // a t that surely does not go beyond vt. But this is short of it all the
   // more as t grows, and the next t would creep towards the one that is
   // needed: hence t is at least 2 * tM, even if - v( t ) may exceed vt

   const double atS = std::abs( tStar );
   double tt = atS;  // if v( t ) is constant the CP model is bounded
   if( MasterPB ) {
    using Sens = MasterProblemBlock::Sensitivity;
    Sens S;
    // the Solver of the master may know more than the solution says
    const auto & slvs = MasterPB->get_registered_solvers();
    auto sslv = slvs.empty() ? nullptr :
     dynamic_cast< MasterProblemSensitivitySolver * >( slvs.front() );
    if( sslv )
     sslv->sensitivity_analysis( S , Sens::kV | Sens::kT );
    else
     MasterPB->sensitivity_analysis( S , Sens::kV | Sens::kT );

    if( S.what == ( Sens::kV | Sens::kT ) ) {
     const double vt = tSPar2 * EpsU * AFL * Nearly;
     const double tM = S.tMax;
     const double vM = tM < INFshift ? - S.v0 - tM * S.v1 : INFshift;
     if( vM >= vt ) {  // before tM
      if( S.v1 < 0 )
       tt = ( vt + S.v0 ) / ( - S.v1 );
      }
     else {
      const double q = S.v2 / ( tM * tM ) - S.v1;
      if( q > 0 )
       tt = std::max( tM + ( vt - vM ) / q , 2 * tM );
      }
     tt = std::min( tt , atS );
     }
    }

   if( ( tHasChgd = ( tt != t ) ) ) {
    t = tt;
    return( eLoopNext );         // loop only if t changes
    }
   }
  }  // end if( Hard t-strategy )  - - - - - - - - - - - - - - - - - - - - -
     //- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

 // compute Lambda1- - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 //- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

 FormLambda1( t );

 // update the number of items to be fetched from the oracle - - - - - - - -
 //- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

 UpdtaBP3();

 // eliminate outdated info- - - - - - - - - - - - - - - - - - - - - - - - -
 //- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 // This is done *after* the call to Master->SensitAnals() in the Hard
 // Long-Term t-strategy and to FormLambda1(), because elimination of items
 // from the bundle may make the current solution of the master problem
 // invalid, and therefore all solution information may be lost. In theory
 // this should not happen, since only items "out of base" are eliminated,
 // and therefore the solution remains optimal; however, not all MPSolvers
 // may behave in this respect.

 SimpleBStrat();

 // run the inner loop - - - - - - - - - - - - - - - - - - - - - - - - - - -
 //- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

 // first some initializations - - - - - - - - - - - - - - - - - - - - - - -
 // all stuff that must be computed/changed inside InnerLoop()

 Alfa1 = 0;
 // < g , d > of the new subgradient g and the step d = Lambda1 - Lambda
 // starts from the linear part of the 0-th component, and each hard
 // component adds its own when it is evaluated
 ScPr1 = 0;
 if( NeedsScPr1() && MasterPB ) {
  const auto & b = MasterPB->get_linear_part();
  for( Index i = 0 ; i < std::min( Index( b.size() ) , NumVar ) ; ++i )
   ScPr1 += b[ i ] * ( Lambda1[ i ] - Lambda[ i ] );
  }
 if( NeedsG1() ) {
  G1Norm = INFshift;
  G1.assign( NumVar , double( 0 ) );
  }

 CurrNrEvls.assign( NrFi , Index( 0 ) );
 MPchgs = 0;  // != 0 if the MP is guaranteed to change enough after the
              // insertion of new information to ensure convergence
 f_insrtd = f_pool_insrtd;

 auto start = std::chrono::system_clock::now();

 // the global pools may decide the step without any oracle
 cnt = pool_separation() ? 0 : InnerLoop();
 f_pool_insrtd = false;

 auto end = std::chrono::system_clock::now();
 std::chrono::duration< double > elapsed = end - start;

 tot_time += elapsed.count();
 tot_NrEvls += std::accumulate( CurrNrEvls.begin() , CurrNrEvls.end() , 0 );

 CmptdinL = false;

 return( eLoopGoOn );

 }  // end( BundleSolver::continuous_trial_point )

/*--------------------------------------------------------------------------*/

int BundleSolver::continuous_step( Index cnt , bool doubly_stabilized ,
                                   double ds_level_multiplier , double ds_mu )
{
 // with the trust region t is a radius, and the heuristic t, which comes
 // from a quadratic model of the function along -z*, has no meaning, nor
 // has t with no stabilization, whose radius is infinite
 const bool trust_region = ( trust_region_radius() > 0 );
 const VarValue radius = trust_region_radius();

 // avoid the t-changing phase if a vertical linearization has been found- -
 //- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 // this is because the vertical linearization making Lambda1 unfeasible,
 // surely "change enough the master problem already"
 // yet, one possible t-strategy would be to set t to the largest value
 // that would have produced a feasible point: t := Alfa1 / ( - ScPr1 )
 // (with Alfa1 and ScPr1 of that particular constraint, though, not the
 // "global" ones)

 if( MPchgs > 1 ) {
  if( ParIter >= MaxIter ) {  // if we have done too many iterations
   BLOG( 1 , " ~ stop due to max iter" << std::endl );
   Result = kStopIter;        // stop already
   return( eLoopStop );
   }
  else                        // otherwise
   return( eLoopNext );                  // go to the next one
  }

 // avoid the t-changing phase if the linearization errors are not reliable-
 //- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 // this is because we have firmly established one feasible (finite) upper
 // estimate in Lambda1, which ends the "phase 0" in which the linearization
 // errors were computed against an arbitrary value and starts the "phase 1"
 // in which the real optimization takes place

 if( ( ! RifeqFi ) && ( UpFiLmb1.back() < INFshift ) ) {
  // if we are still in "phase 0", and we just found a point where the
  // function value is finite, end the "phase 0" by immediately jumping
  // there. note that one may expect the thing on the function value to be
  // redundant since any component evaluating to +INF should generate a
  // vertical linearization and therefore set MPchgs = 2, which is acted
  // upon right above, but this may not happen. which is a problem if
  // MPchgs == 0 (but this is acted upon right below) but not otherwise,
  // since a "normal" NS will be done which is the right thing to do
  BLOG( 1 , "            Fi1 defined ==> SS " << std::endl );
  GotoLambda1();              // go to the feasible point
  CmptdinL = ( cnt == NrFi - NrEasy );  // the centre is the point just
                                        // evaluated [see intFrcLstSS]
  if( ParIter >= MaxIter ) {  // if this was the last possible iteration
   BLOG( 1 , " ~ stop due to max iter" << std::endl );
   Result = kStopIter;
   return( eLoopStop );                     // main loop ends here
   }
  else
   return( eLoopNext );   // go start the actual minimization of Fi()
  }

 // check if noise reduction has to be done- - - - - - - - - - - - - - - - -
 //- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

 // with the trust region a step that does not reach its side is the
 // optimum of the model, which a larger t would not change: if the
 // function does as well there as the target asks, the step is serious
 const bool model_optimum = trust_region &&
                            ( NrmDInf < radius * ( 1 - 1e-6 ) ) &&
                            ( UpFiLmb1.back() < UpTrgt );

 if( ( ! MPchgs ) &&
     ( ( ! UsesPureLevelStabilization() ) || LevelIsProximal() ) &&
     ( ! model_optimum ) ) {
  if( ! noise_reduction() ) {
   BLOG( 1 , "            stop: NR required but t maximum" << std::endl );
   Result = kLowPrecision;
   return( eLoopStop );
   }
  BLOG( 1 , "            NR: t increased to " << shrt << t << std::endl );
  return( eLoopNext );
  }

 // Check if we exceeded the maximum noise reduction steps for the level
 if( UsesPureLevelStabilization() && LevelNRCntr >= MaxLevelNR ) {
  BLOG( 1 , "            stop: NR required but maximum number of "
             "level NR has been reached" << std::endl );
  Result = kLowPrecision;
  return( eLoopStop );
 }

 // the NS / SS decision - - - - - - - - - - - - - - - - - - - - - - - - - -
 //- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 // note again the "<" in the SS condition below (which means this is ever
 // so slightly stronger than it should), which is there to avoid the
 // condition to fire when UpFiLmb1.back() == INF == UpTrgt

 SSDone = ( UpFiLmb1.back() < UpTrgt ) ? true : false;

 VarValue tt = t , tm = t , tp = t;  // setup for the heuristic t

 if( SSDone ) {  // SS - - - - - - - - - - - - - - - - - - - - - - - - - - -

  f_t_ss_max = std::max( f_t_ss_max , double( t ) );

  BLOG( 1 , std::endl << " SS[" << CSSCntr << "]: DFi = " << shrt );
  if( f_convex ) {
   BLOG( 1 , DeltaFi << def << " ~ Up1(" << UpFiLmb1.back()
             << ") <= UpTrgt(" << UpTrgt << ")" );
   }
  else
   BLOG( 1 , - DeltaFi << def << " ~ Lw1(" << - UpFiLmb1.back()
             << ") >= LwTrgt(" << - UpTrgt << ")" );

  if( ( ! UsesPureLevelStabilization() ) && ( ! doubly_stabilized ) &&
      ( ! trust_region ) && ( tSPar1 & 1 ) ) {
   tt = Heuristic( tSPar1 >> 6 );
   BLOG( 1 , " ~ Ht = " << shrt << tt );
   }

  if( ( ! UsesPureLevelStabilization() ) && ( ! doubly_stabilized ) &&
      tSPar3 ) {
   tp *= std::abs( tSPar3 );
   if( tSPar3 > 0 )
    tm /= tSPar3;
   }

  const bool gated_level_update = CSSCntr + 1 > MnSSC;
  // a step that has not reached the side of the trust region would not
  // have been changed by a larger one, hence it says nothing about t
  const bool inside_region = trust_region &&
                             ( NrmDInf < radius * ( 1 - 1e-6 ) );
  if( inside_region )
   BLOG( 1 , " ~ inside the trust region" );
  // Keep the counter/reset policy used by level-target management. For
  // doubly stabilized SS, the t interval computed here is overridden below.
  if( ( ! inside_region ) && ( ++CSSCntr > MnSSC ) &&
      ( ! UsesPureLevelStabilization() ) ) {
   // due to the fact that the counter has just been increased
   if( ( ( tSPar1 & tSP1Msk ) == kBLTTS )  &&
       ( DSTS <= tSPar2 * Sigma ) && ( CSSCntr < 10 ) ) {  //!! 10!
    // if the "balancing" long-term t-strategy is active and D*_t( 1 )
    // is small already, inhibit t increases (but not small heuristic
    // decreases, if active) unless "too many SS happened"
    BLOG( 1 , " ~ small D*_t( 1 )" );
    tp = t;
    }
   else {
    tm = t * mnIncr;  // minimum significant increase
    tp = t * mxIncr;  // maximum significant increase
    CSSCntr = 0;      // a significant increase happened, reset counter
    }
   }

  BLOG( 1 , std::endl );

  // the level test reads the model value at d*, i.e., the value of the
  // center the step starts from plus v*, which GotoLambda1() moves
  const auto old_ref = UpRifFi.back();
  GotoLambda1();
  update_level_after_step( true , gated_level_update , old_ref );
  CNSCntr = 0;
  LastNS = false;
  CmptdinL = ( cnt == NrFi - NrEasy );
  }
 else {        // NS - - - - - - - - - - - - - - - - - - - - - - - - - - - -
  LastNS = true;
  BLOG( 1 , std::endl << " NS[" << CNSCntr << "]: " );
  BLOG2( 1 , DeltaFi < INFshift , "DFi = " << shrt << rs( DeltaFi )
             <<  " ~ " << def );
  if( f_convex ) {
   BLOG( 1 , "Lw1(" << def << LwFiLmb1.back() << ") >= LwTrgt(" << LwTrgt
             << ")" );
   }
  else
   BLOG( 1 , "Up1(" << - LwFiLmb1.back() << ") <= UpTrgt(" << - LwTrgt
             << ")" );

  // a null step decided by the pools has no new linearization at the
  // trial point for the heuristic to use
  BLOG2( 1 , f_pool_ns , " ~ from the pools" );

  // Kiwiel's proximity control replaces the heuristic at a NS
  const bool kiwiel = ( ! UsesPureLevelStabilization() ) &&
                      ( ! trust_region ) && ( tSPar1 & kKwlTS );

  if( ( ! UsesPureLevelStabilization() ) && ( ! trust_region ) &&
      ( tSPar1 & 2 ) && ( ! kiwiel ) && ( ! f_pool_ns ) ) {
   tt = Heuristic( tSPar1 >> 8 );
   BLOG( 1 , " ~ Ht = " << shrt << tt );
   }

  if( ( ! UsesPureLevelStabilization() ) && tSPar3 ) {
   tm /= std::abs( tSPar3 );
   if( tSPar3 > 0 )
    tp *= tSPar3;
   }

  const bool gated_level_update = CNSCntr + 1 > MnNSC;
  if( ( ++CNSCntr > MnNSC ) &&
      ( ! UsesPureLevelStabilization() ) ) {
   // due to the fact that the counter has just been increased
   if( ( ( ( tSPar1 & tSP1Msk ) == kSLTTS ) ||
         ( ( tSPar1 & tSP1Msk ) == kHLTTS ) ) &&
       ( abs( vStar.back() ) <= tSPar2 * EpsU * max_error() ) ) {
    // if either the "hard" or the "soft" long-term t-strategy is active
    // and v* is small already, inhibit t decreases (but not small
    // heuristic increases, if active)
    BLOG( 1 , " small v" );
    tm = t;
    }
   else
    if( ( ( tSPar1 & tSP1Msk ) == kBLTTS ) &&
        ( tSPar2 * DSTS >= abs( Sigma ) ) ) {
     // if the "balancing" long-term t-strategy is active and D*_t( 1 )
     // is large already, inhibit t decreases (but not small heuristic
     // increases, if active); note that one may add the clause "unless
     // too many NS happened", i.e., "&& ( CNSCntr < 20 )": this version
     // avoids problems which may occur with ill-set tStar or tSPar2, but
     // it may give worse performances with "difficult" problems
     // also note the "abs( Sigma )": Sigma should be positive, but in
     // case it is not the control would always be true irrespectively of
     // the magnitude of tSPar2 and tStar just because of the sign
     BLOG( 1 , " ~ large D*_t( 1 )" );
     tm = t;
     }
    else
     if( kiwiel ) {
      // t decreases only if the new linearizations have error in the
      // stability center larger than tSPar5 times the predicted decrease;
      // a closed gate keeps the counter, so that the next NS tries again;
      // a null step decided by the pools has no new linearization, and
      // keeps the gate closed
      BLOG( 1 , " ~ alpha = " << shrt << Alfa1 << " ~ -v* = "
                << - vStar.back() );
      if( ( ! f_pool_ns ) && ( vStar.back() < INFshift ) &&
          ( Alfa1 > - tSPar5 * vStar.back() ) ) {
       tt = KiwielT();
       BLOG( 1 , " ~ Kt = " << shrt << tt );
       tm = t * mxDecr;  // maximum significant decrease
       tp = t;           // never an increase
       CNSCntr = 0;      // a decrease happened, reset counter
       }
      else
       tp = tm = t;
      }
     else {
      tm = t * mxDecr;  // maximum significant decrease
      tp = t * mnDecr;  // minimum significant decrease
      CNSCntr = 0;      // a significant decrease happened, reset counter
      }
   }


  BLOG( 1 , std::endl );
  // Combine our consecutive-NS gate with de Oliveira--Solodov's
  // level-iterate test (mu > 1). Use the saved solve multiplier, since
  // the oracle/bundle updates may already have invalidated the solution.
  const bool relax_level = gated_level_update &&
   ( ! doubly_stabilized || ds_level_multiplier > kLevelMultiplierTol );
  const auto old_level_delta = f_level_Delta;
  update_level_after_step( false , relax_level );
  if( doubly_stabilized )
   BLOG( 2 , " ~ DS null step: gate = " << gated_level_update
             << ", level_multiplier = " << def << ds_level_multiplier
             << ", relax = " << relax_level
             << ", Delta = " << old_level_delta
             << ", Delta_new = " << f_level_Delta << std::endl );
  CSSCntr = 0;

  }   // end else( NS )- - - - - - - - - - - - - - - - - - - - - - - - - - -

 // actually update t- - - - - - - - - - - - - - - - - - - - - - - - - - - -
 //- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

 // De Oliveira--Solodov, Algorithm 1, Step 5.1: every doubly
 // stabilized serious step uses t_new = t * mu. Keep the configured
 // absolute bounds, but bypass the heuristic, consecutive-SS and endgame
 // rules: in particular, an inactive level (mu = 1) leaves t unchanged.
 if( SSDone && doubly_stabilized ) {
  tt = std::max( tMinor , std::min( tMaior , t * ds_mu ) );
  BLOG( 1 , " ~ DS serious step: t = " << def << t
            << ", mu = " << ds_mu << ", t_new = " << tt << std::endl );
  }
 // if the endgame t-strategy fires (note the "/ 10"!!), the regular
 // t-updating mechanism is superseeded
 else if( ( ! UsesPureLevelStabilization() ) &&
     ( tSPar1 & kEGTTS ) &&
     ( UpFiLmb.back() < INFshift ) &&
     ( DSTS < max_error() / 10 ) ) {
   tt = std::max( t * ( mxDecr + mnDecr ) / 2 , tMinor );
   BLOG( 1 , " ~ endgame, t = " << shrt << tt );
   //!! the reverse should also be done: if sigma is small and D*( t* ) is
   //!! large, t should be increased --> but this would happen surely at
   //!! the beginning, it should be done only near the end
   }
 else             // regular update mechanism
  if( tm != tp )  {  // if t can change, select it in [ tm , tp ]
   /*!!
   tt = std::min( std::min( tMaior , tp ) ,
 		   std::max( std::max( tMinor , tm ) , tt ) );
     !!*/
   tt = std::max( std::min( tp , tt ) , tm );
   tt = std::max( std::min( tMaior , tt ) , tMinor );
   }
  else            // else
   tt = t;        // keep it as it is

 // the discovery of t: the values t * mu the doubly stabilized iterations
 // have implicitly used are recorded, and after TDisc of them the level row
 // is switched off and t is their geometric mean over the last 5
 if( doubly_stabilized && ( TDisc > 0 ) ) {
  v_tdisc.push_back( t * ds_mu );
  if( ParIter >= Index( TDisc ) ) {
   const Index n = std::min( Index( 5 ) , Index( v_tdisc.size() ) );
   double lg = 0;
   for( Index i = v_tdisc.size() - n ; i < v_tdisc.size() ; ++i )
    lg += std::log( v_tdisc[ i ] );
   tt = std::max( tMinor , std::min( tMaior , std::exp( lg / n ) ) );
   f_tdisc_done = true;
   reset_level_stabilization();
   MasterPB->set_f_lev( INFshift );
   BLOG( 1 , " ~ discovery of t over: t = " << def << tt << std::endl );
   }
  }

 if( ( tHasChgd = ( t != tt ) ) )
  t = tt;

 return( eLoopGoOn );

 }  // end( BundleSolver::continuous_step )

/*--------------------------------------------------------------------------*/

Solver * BundleSolver::master_solver( void ) const
{
 return( ( ! MasterPB ) || MasterPB->get_registered_solvers().empty()
         ? nullptr : MasterPB->get_registered_solvers().front() );
 }

/*--------------------------------------------------------------------------*/

double BundleSolver::own_time_limit( ThinComputeInterface & f )
{
 const auto it = f_own_time.find( & f );
 if( it != f_own_time.end() )
  return( it->second );

 return( f_own_time[ & f ] = f.get_dbl_par( dblMaxTime ) );
 }

/*--------------------------------------------------------------------------*/

void BundleSolver::limit_time( ThinComputeInterface & f , double left )
{
 f.set_par( dblMaxTime , std::min( left , own_time_limit( f ) ) );
 }

/*--------------------------------------------------------------------------*/

void BundleSolver::restore_time_limits( void )
{
 if( f_own_time.empty() )
  return;

 // the pointers in f_own_time are only looked up, never dereferenced: what
 // is given back is what is there now
 auto restore = [ this ]( ThinComputeInterface * f ) {
  const auto it = f_own_time.find( f );
  if( it != f_own_time.end() )
   f->set_par( dblMaxTime , it->second );
  };

 for( auto f : v_c05f )
  if( f )
   restore( f );
 if( const auto slv = master_solver() )
  restore( slv );

 f_own_time.clear();
 }

/*--------------------------------------------------------------------------*/

void BundleSolver::set_master_accuracy( void )
{
 const auto slv = master_solver();
 if( ! slv )
  return;

 // what is not as it was left here has been given by someone else
 const double abs = slv->get_dbl_par( Solver::dblAbsAcc );
 const double fea = slv->get_dbl_par( Solver::dblFAccSol );
 if( ( slv != f_MPS ) || ( abs != f_MPS_abs ) )
  f_MPS_abs_given = abs;
 if( ( slv != f_MPS ) || ( fea != f_MPS_fea ) )
  f_MPS_fea_given = fea;
 f_MPS = slv;

 // the error allowed on the value of the master; that of the pure level one
 // is a squared distance and not a value of the function. What is given can
 // only be tightened, 0 being no value
 double val = f_MPS_abs_given;
 const double eps = max_error();
 const bool pure_level = MasterPB->uses_pure_level_aggregation() &&
                         ( ! LevelIsProximal() );
 if( ( MPAcc > 0 ) && ( eps > 0 ) && ( eps < INFshift ) &&
     ( ! pure_level ) ) {
  const double least = eps_fi( UpFiLmb.back() , kMinMPAcc );
  // what the last master was allowed is asked to this one, even if it is
  // more than the share of eps, provided that the stop is safe with it
  double acc = mp_share() * eps;
  if( ( f_MP_abs < acc ) || ( ( f_MP_abs < INFshift ) && stop_has_gap() ) )
   acc = f_MP_abs;
  acc = std::max( acc , least );
  val = val > 0 ? std::min( val , acc ) : acc;
  }
 if( val != abs )
  slv->set_par( Solver::dblAbsAcc , val );

 // the feasibility tolerance as tightened so far
 val = f_MPS_fea_given;
 if( ( f_MP_feas < 1 ) && ( val > kMinMPAcc ) )
  val = std::max( val * f_MP_feas , kMinMPAcc );
 if( val != fea )
  slv->set_par( Solver::dblFAccSol , val );

 // the Solver may have moved them within the ranges it accepts
 f_MPS_abs = slv->get_dbl_par( Solver::dblAbsAcc );
 f_MPS_fea = slv->get_dbl_par( Solver::dblFAccSol );

 }  // end( BundleSolver::set_master_accuracy )

/*--------------------------------------------------------------------------*/

int BundleSolver::solve_master_problem( double cutoff )
{
 const auto slv = master_solver();
 if( ! slv )
  throw( std::logic_error( "BundleSolver: the Master Problem has no Solver"
                           ) );
 set_master_accuracy();

 // a cutoff is that of one solve only
 if( ( cutoff > - INFshift ) || f_MPS_cut ) {
  slv->set_par( Solver::dblLwCutOff , cutoff );
  f_MPS_cut = ( cutoff > - INFshift );
  }

 const auto rc = slv->compute();
 if( ( rc != Solver::kOK ) && ( rc != Solver::kLowPrecision ) &&
     ( rc != Solver::kCutOff ) )
  return( rc );

 // a solution with kLowPrecision may exist but be infeasible: neither a
 // missing nor an infeasible one can be a step. The point at which a lower
 // cutoff has stopped the Solver is a solution as well, while with
 // dblUpCutOff there may be none
 if( ! ( slv->has_var_solution() && slv->is_var_feasible() ) )
  return( rc == Solver::kCutOff ? rc : int( Solver::kError ) );

 // a Solver that cannot hand over the solution it says it has is a failed
 // Master Problem, which the caller knows how to deal with, and not a reason
 // to terminate the whole run
 try {
  slv->get_var_solution( nullptr );

  // a master with integer Variable has no dual solution
  const bool duals = NrEasy && ( DoEasy & 2 );
  if( MasterPB->needs_dual_solution() || ( duals && f_int_var.empty() ) )
   if( const auto cda = dynamic_cast< CDASolver * >( slv ) )
    cda->get_dual_solution( nullptr );

  // the inner Block of the easy components are Block of the model, which
  // others may write into before the solution is asked for
  auto save = [ this ]( auto & sol , bool yn , int what ) {
   if( ! yn )
    sol.reset();
   else {
    if( ! sol )
     sol = std::make_unique< MasterProblemBlockSolution >( what );
    sol->read( MasterPB );
    }
   };
  // the one of the point evaluated last is kept for the handlers that run
  // after this master problem, if any, by swapping it out, no copy made
  const bool keep = ( NrEasy > 0 ) &&
                    ( ! ( v_events[ eEverykIteration ].empty() &&
                          v_events[ eBeforeTermination ].empty() ) );
  if( ! keep ) {
   f_easy_eval_primal.reset();
   f_easy_eval_dual.reset();
   }
  else
   if( f_easy_primal && f_easy_at_eval &&
       ( f_easy_at_eval == f_easy_nsol ) ) {
    std::swap( f_easy_primal , f_easy_eval_primal );
    std::swap( f_easy_dual , f_easy_eval_dual );
    f_easy_eval_nsol = f_easy_nsol;
    }
  save( f_easy_primal , NrEasy > 0 ,
        MasterProblemBlockSolution::kEasyPrimal |
        MasterProblemBlockSolution::kEasyUnit );
  save( f_easy_dual , duals , MasterProblemBlockSolution::kEasyDual );

  // and the combinations of the hard components, likewise
  const bool hkeep = NrEasy < NrFi &&
                     ( ! ( v_events[ eEverykIteration ].empty() &&
                           v_events[ eBeforeTermination ].empty() ) );
  if( ! hkeep ) {
   f_hard_last.reset();
   f_hard_eval.reset();
   }
  else {
   if( f_hard_last && f_hard_at_eval &&
       ( f_hard_at_eval == f_easy_nsol ) ) {
    std::swap( f_hard_last , f_hard_eval );
    f_hard_eval_nsol = f_easy_nsol;
    }
   if( ! f_hard_last )
    f_hard_last = std::make_unique< HardComb >();
   save_hard_combinations( *f_hard_last );
   }
  ++f_easy_nsol;
  }
 catch( const std::runtime_error & ) {
  return( Solver::kError );
  }

 return( rc );

 }  // end( BundleSolver::solve_master_problem )

/*--------------------------------------------------------------------------*/

bool BundleSolver::master_inexact( void )
{
 // nothing can be said without a value of the model and of the centre
 f_MP_tol = 0;
 if( ( ! ( MPAcc > 0 ) ) || ( ! MasterPB ) || ( ! f_MPS ) || ( ! RifeqFi ) ||
     ( ! ( vStar.back() < INFshift ) ) )
  return( false );

 const double frac = mp_share();
 const double least = eps_fi( UpFiLmb.back() , kMinMPAcc );

 // the pure level master has to give the decrease that the level asks for;
 // the gap is that of a squared distance, and says nothing
 if( MasterPB->uses_pure_level_aggregation() && ( ! LevelIsProximal() ) ) {
  f_mp_gap = 0;
  const double dlt = UpRifFi.back() - std::max( f_level_value , f_cutoff_LB );
  f_MP_tol = std::max( frac * dlt , least );
  if( vStar.back() + dlt > f_MP_tol ) {
   f_mp_viol = std::max( f_mp_viol , double( vStar.back() + dlt ) );
   return( true );
   }
  }

 // the error has to be a fraction of Delta* at most, or of what Delta* is
 // when the stopping test holds if it is larger than that
 f_MP_tol = std::max( { frac * ( DST + Sigma ) ,
                        frac * max_error() * t_ratio() , least } );
 if( f_mp_viol + f_mp_gap > f_MP_tol )
  return( true );

 // Delta* changes little from an iteration to the next: what is good for
 // this master is asked to the next one
 f_MP_abs = f_MP_tol;
 f_MP_prev = INFshift;
 return( false );

 }  // end( BundleSolver::master_inexact )

/*--------------------------------------------------------------------------*/

bool BundleSolver::tighten_master( void )
{
 if( ( ! ( MPAcc > 0 ) ) || ( ! f_MPS ) )
  return( false );

 // if the last tightening has not been worth it this is as far as the Solver
 // goes, and it is not asked for more until compute() ends
 const double err = f_mp_viol + f_mp_gap;
 if( err > f_MP_prev / 2 )
  f_MP_least = std::max( f_MP_least , err );
 f_MP_prev = err;
 if( f_MP_tol <= f_MP_least ) {
  f_MP_prev = INFshift;
  return( false );
  }

 const double old_fea = f_MPS_fea , old_abs = f_MPS_abs;
 const double feas = f_MP_feas , abs = f_MP_abs;
 if( f_mp_viol > f_MP_tol / 2 )
  f_MP_feas /= 10;
 if( f_mp_gap > f_MP_tol / 2 )
  f_MP_abs = std::min( f_MP_tol / 2 ,
                       ( old_abs > 0 ? old_abs : f_mp_gap ) / 10 );
 set_master_accuracy();
 if( ( f_MPS_fea < old_fea ) || ( f_MPS_abs < old_abs ) )
  return( true );

 f_MP_feas = feas;  // they are as tight as they can be
 f_MP_abs = abs;
 f_MP_prev = INFshift;
 return( false );

 }  // end( BundleSolver::tighten_master )

/*--------------------------------------------------------------------------*/

int BundleSolver::integer_master( double tm )
{
 // with the trust region its radius is written in the box below, one per
 // coordinate, and the master has none of its own, as it has none with no
 // stabilization
 const bool tr = ( MPStbl == MasterProblemBlock::kTrustRegion ) ||
                 ( MPStbl == MasterProblemBlock::kNone );
 MasterPB->set_t( tr ? Inf< double >() : tm );

 // the local branching on the binary Variable has its own radius, and the
 // cutting-plane master has none
 if( f_int_lbranch )
  MasterPB->set_local_branching( tm < Inf< double >() ? integer_kappa()
                                                      : Inf< double >() );

 // ensure the master Solver will not take too much time
 if( MaxTime < INFshift )
  if( const auto slv = master_solver() )
   limit_time( *slv , std::max( MaxTime - get_elapsed_time() , 0.0 ) );

 std::vector< double > Lbox( NumVar ) , Ubox( NumVar );
 for( Index i = 0 ; i < NumVar ; ++i ) {
  const auto & bounds = box_of( i );
  Lbox[ i ] = bounds.first;
  Ubox[ i ] = bounds.second;

  // the trust region around the centre: the fraction of the region of the
  // width of the box, or t if the box is not finite, and at least 1 if the
  // Variable is integer [see dblIntRad]; the binary Variable have the
  // local branching in its place
  if( tr && ( tm < Inf< double >() ) &&
      ( ( i >= f_int_bin.size() ) || ( ! f_int_bin[ i ] ) ) ) {
   const double w = bounds.second - bounds.first;
   double r = std::isfinite( w ) ? f_int_frac * w : t;
   if( ( i < f_int_var.size() ) && f_int_var[ i ] )
    r = std::max( r , 1.0 );
   Lbox[ i ] = std::max( Lbox[ i ] , Lambda[ i ] - r );
   Ubox[ i ] = std::min( Ubox[ i ] , Lambda[ i ] + r );
   }
  }
 MasterPB->set_box( Lbox , Ubox );

 // the stabilized master is only asked for a point that the model says is
 // better than the centre, and may stop at the first one it finds, while
 // the cutting-plane one gives a bound, and has to be solved to optimality.
 // The Objective at the point of the master is its value at the centre, with
 // the model equal to the function there, plus v* and the stabilization,
 // which is nonnegative; the cutoff is kIntCutFrac eps below the former
 // rather than eps, so that a point where the Solver stops has v* < - eps,
 // and none is set without a positive eps. The level master is not of this
 // kind, and that of no stabilization gives a bound
 const double e = kIntCutFrac * max_error();
 const auto stbl = MasterPB->get_stabilization();
 const bool cut = ( tm < Inf< double >() ) && f_int_centre && ( e > 0 ) &&
                  ( ( stbl == MasterProblemBlock::kProximal ) ||
                    ( stbl == MasterProblemBlock::kTrustRegion ) );

 // a kCutOff at a point that reaches the improvement cutoff is a point
 // better than the centre, a step; one at the bound, or at a point, of a
 // dblUpCutOff of the Solver of the master is returned as it is, with or
 // without a point [see solve_master_problem()]
 auto rc = solve_master_problem( cut ? UpRifFi.back() - f_int_c0 +
                                       MasterPB->get_objective_shift() -
                                       e : - INFshift );
 if( rc == Solver::kCutOff ) {
  const auto slv = master_solver();
  if( slv->has_var_solution() &&
      ( slv->get_ub() <= slv->get_dbl_par( Solver::dblLwCutOff ) ) )
   rc = Solver::kOK;
  }

 if( ( rc == Solver::kOK ) || ( rc == Solver::kLowPrecision ) ) {
  std::vector< double > v;
  master_model( v );
  f_mp_viol = std::max( v.back() - MasterPB->get_FiBLambda() , 0.0 );
  if( ! std::isfinite( f_mp_viol ) )
   f_mp_viol = 0;
  read_vStar( v );
  f_vstar_fresh = false;
  }

 // the values are those of the model at the point even if the master is a
 // MILP, solved up to its gap and with no multipliers
 f_lw1_model = ( rc == Solver::kOK ) || ( rc == Solver::kLowPrecision );

 return( rc );

 }  // end( BundleSolver::integer_master )

/*--------------------------------------------------------------------------*/

bool BundleSolver::integer_region_full( void ) const
{
 if( MPStbl == MasterProblemBlock::kNone )
  return( true );

 if( MPStbl == MasterProblemBlock::kTrustRegion )
  return( ( f_int_frac >= 1 - 1e-12 ) && ( ! f_int_nofull ) );

 return( t >= f_int_tfull );
 }

/*--------------------------------------------------------------------------*/

double BundleSolver::integer_kappa( void ) const
{
 return( std::max( 1.0 , std::ceil( f_int_frac * double( f_int_nb ) ) ) );
 }

/*--------------------------------------------------------------------------*/

bool BundleSolver::integer_evaluate( double & tot_time , long & tot_NrEvls ,
                                    bool all )
{
 CurrNrEvls.assign( NrFi , Index( 0 ) );
 MPchgs = 0;

 const auto start = std::chrono::system_clock::now();
 InnerLoop( false , all );
 const std::chrono::duration< double > elapsed =
                                  std::chrono::system_clock::now() - start;
 tot_time += elapsed.count();
 tot_NrEvls += std::accumulate( CurrNrEvls.begin() , CurrNrEvls.end() , 0 );

 // a component that is -INF somewhere is -INF everywhere [see InnerLoop()]
 if( ( Result != kError ) && ( Result != kStopTime ) &&
     ( UpFiLmb1.back() == -INFshift ) )
  Result = kUnbounded;

 return( ( Result != kError ) && ( Result != kStopTime ) &&
         ( Result != kUnbounded ) );

 }  // end( BundleSolver::integer_evaluate )

/*--------------------------------------------------------------------------*/

bool BundleSolver::integer_start( double & tot_time , long & tot_NrEvls )
{
 // the master leaves out the constant of the 0-th component
 f_int_c0 = zeroth_component() ?
            rs( zeroth_component()->get_constant_term() ) : 0;

 // a stability centre needs a finite value of F there
 f_int_centre = RifeqFi && ( UpFiLmb.back() < INFshift );
 f_int_global = false;

 // the level starts from the cutting-plane master [see integer_direction()]
 f_int_level = ( MPStbl == MasterProblemBlock::kLevel );
 f_int_vlev = INFshift;
 f_int_vup_lev = INFshift;
 f_int_lev_empty = false;
 if( f_int_level ) {
  MasterPB->restore_initial_level_objective();
  MasterPB->set_f_lev( INFshift );
  }

 // with the proximal term the stabilization cuts nothing from t = tMaior
 // on; with the trust region the region is a fraction of the whole one,
 // which grows by dblIntRad at each enlargement until it is the whole one
 f_int_tfull = tMaior;
 f_int_nofull = false;
 f_int_lbranch = false;
 f_int_frac = IntRad;
 f_int_nenl = 0;
 f_int_nb = f_int_nnb = 0;
 f_int_bin.assign( NumVar , false );
 if( MPStbl == MasterProblemBlock::kTrustRegion ) {
  // the binary Variable get the local branching in place of the trust
  // region [see MasterProblemBlock::set_local_branching()]
  for( Index i = 0 ; i < NumVar ; ++i ) {
   const auto & bounds = box_of( i );
   if( ( i < f_int_var.size() ) && f_int_var[ i ] &&
       ( bounds.first == 0 ) && ( bounds.second == 1 ) ) {
    f_int_bin[ i ] = true;
    ++f_int_nb;
    }
   else
    ++f_int_nnb;
   }
  f_int_lbranch = ( f_int_nb > 0 );
  }

 if( ! f_int_centre ) {  // start from the current point, made integer
  Lambda1 = Lambda;
  vStar.assign( NrFi + 1 , INFshift );
  PrepareLambda1( false );  // rounded, it may not satisfy the rows
  if( ! integer_evaluate( tot_time , tot_NrEvls , true ) )
   return( false );

  if( UpFiLmb1.back() < INFshift ) {
   GotoLambda1();
   f_int_centre = true;
   }
  }

 CmptdinL = f_int_centre;
 return( true );

 }  // end( BundleSolver::integer_start )

/*--------------------------------------------------------------------------*/

int BundleSolver::integer_direction( void )
{
 // the lower bounds of the components bound the master, as they do in
 // the continuous method [see FormD_once()], which is what keeps the
 // cutting-plane master bounded before a component has any diagonal
 // linearization, e.g., when the first point only has vertical ones
 component_lower_bounds();

 if( f_int_level && f_int_centre && ( f_global_LB > -INFshift ) )
  return( integer_level_direction() );

 // the proximal master, if there is a centre, otherwise or if it sees
 // nothing better than the centre the cutting-plane one
 int rc = Solver::kOK;
 // with the level, the cutting-plane master gives the first lower bound
 f_int_cp = f_int_level || ( ! f_int_centre ) || f_int_global ||
            integer_region_full();
 if( ! f_int_cp ) {
  rc = integer_master( t );

  // the stabilized master can be empty only because the reverse local
  // branching constraints have excluded all its region, which has then
  // been explored already
  const bool explored = ( rc == Solver::kInfeasible ) &&
                       ( MasterPB->get_num_reverse_local_branching() > 0 );

  if( explored ||
      ( ( ( rc == Solver::kOK ) || ( rc == Solver::kLowPrecision ) ) &&
        ( vStar.back() - f_mp_viol >= - max_error() ) ) ) {
   // the centre is optimal in the region the stabilization allows, which
   // the reverse local branching constraint excludes from now on, provided
   // there are no Variable that are not binary, which the trust region
   // would have restricted; the value to look at is the one that the Solver
   // sees, on which it may have stopped [see integer_master()], and not that
   // of the model, which may be above it
   if( f_int_lbranch && ( ! explored ) && ( f_int_nnb == 0 ) ) {
    MasterPB->add_reverse_local_branching();
    BLOG( 2 , " ~ region of radius " << MasterPB->get_local_branching()
              << " excluded" << std::endl );
    }

   // the region is enlarged by degrees, and the master is solved without
   // the stabilization only when the region cannot grow any more
   rc = Solver::kOK;
   const auto ot = t;
   const auto ofrac = f_int_frac;
   const auto onenl = f_int_nenl;
   if( MPStbl == MasterProblemBlock::kTrustRegion ) {
    // the fraction grows by dblIntRad, and t, the radius of the Variable
    // with no finite box, by dblmxIncr within [ dbltMinor , dbltMaior ];
    // the enlargements are counted, since a sum of dblIntRad need not
    // reach 1 when the product does
    ++f_int_nenl;
    f_int_frac = std::min( 1.0 , double( f_int_nenl + 1 ) * IntRad );
    t = std::max( tMinor , std::min( t * mxIncr , tMaior ) );
    }
   else
    if( t < f_int_tfull )
     t *= mxIncr;
   if( ! integer_region_full() ) {
    if( ( t == ot ) && ( f_int_frac == ofrac ) ) {
     // the region cannot grow any more, and the stabilization cannot be
     // removed either, X not being bounded
     BLOG( 1 , " ~ stop: the region cannot be enlarged" << std::endl );
     Result = kLowPrecision;
     return( eIntStop );
     }
    BLOG( 2 , " ~ centre optimal in the region, fraction = " << f_int_frac
              << ", t = " << t );
    BLOG2( 2 , f_int_lbranch , ", kappa = " << integer_kappa() );
    BLOG( 2 , std::endl );
    return( eIntRetry );
    }
   t = ot;
   f_int_frac = ofrac;
   f_int_nenl = onenl;
   f_int_cp = true;
   }
  }

 if( ( ( rc == Solver::kOK ) || ( rc == Solver::kLowPrecision ) ) &&
     f_int_cp ) {
  rc = integer_master( Inf< double >() );

  if( rc == Solver::kUnbounded ) {  // X is not bounded
   if( MPStbl == MasterProblemBlock::kNone ) {
    BLOG( 1 , " ~ unbounded cutting-plane master with no stabilization"
              << std::endl );
    Result = kError;
    return( eIntStop );
    }
   if( ! f_int_centre ) {
    BLOG( 1 , " ~ unbounded cutting-plane master with no centre"
              << std::endl );
    Result = kError;
    return( eIntStop );
    }
   // the stabilization can no longer be dropped, however large t is
   t *= 10;
   f_int_tfull = Inf< double >();
   f_int_nofull = true;
   BLOG( 2 , " ~ unbounded cutting-plane master, t = " << t << std::endl );
   return( eIntRetry );
   }

  // the regions the reverse local branching constraints exclude have been
  // explored, and nothing there is better than the centre by more than the
  // cutoff of the stabilized master, kIntCutFrac times the accuracy [see
  // integer_master()]: if they are all that is left, the centre is optimal
  // up to that
  if( ( rc == Solver::kInfeasible ) && f_int_centre &&
      ( MasterPB->get_num_reverse_local_branching() > 0 ) ) {
   f_global_LB = std::max( f_global_LB ,
                           UpRifFi.back() - kIntCutFrac * max_error() );
   return( eIntOptimal );
   }

  if( ( rc == Solver::kOK ) || ( rc == Solver::kLowPrecision ) ) {
   // without the stabilization the master value is a global lower bound
   // outside of the regions the reverse local branching constraints
   // exclude, where nothing is better than the centre by more than
   // kIntCutFrac times the accuracy; the test is written so that this bound
   // passes it exactly
   const VarValue cl = UpRifFi.back() - kIntCutFrac * max_error();
   VarValue lb = f_int_c0 + master_solver()->get_lb();
   if( f_int_centre && ( MasterPB->get_num_reverse_local_branching() > 0 ) )
    lb = std::min( lb , cl );
   if( lb > f_global_LB )
    f_global_LB = lb;

   if( f_int_centre && ( cl <= f_global_LB ) )
    return( eIntOptimal );
   }
  }

 if( rc == Solver::kInfeasible ) {  // no integer point is feasible
  Result = kInfeasible;
  return( eIntStop );
  }

 if( rc == Solver::kStopTime ) {
  Result = kStopTime;
  return( eIntStop );
  }

 if( ( rc != Solver::kOK ) && ( rc != Solver::kLowPrecision ) ) {
  Result = kError;
  return( eIntStop );
  }

 // with no centre the model values have nothing to be translated against
 if( ! f_int_centre )
  vStar.assign( NrFi + 1 , INFshift );

 // the model value at the point of the cutting-plane master
 f_int_model = ( f_int_cp && f_int_centre ) ?
               UpRifFi.back() + vStar.back() : VarValue( INFshift );

 return( eIntGoOn );

 }  // end( BundleSolver::integer_direction )

/*--------------------------------------------------------------------------*/

int BundleSolver::integer_level_direction( void )
{
 // from now on the master is the level one
 if( MasterPB->has_initial_level_objective() )
  MasterPB->remove_initial_level_objective();

 const VarValue vup = UpRifFi.back();
 const VarValue gap = vup - f_global_LB;
 if( gap <= max_error() )
  return( eIntOptimal );

 // the level is moved only if the upper bound has decreased significantly
 // or the last level set was empty, (19) of the paper, and also if it is no
 // longer below the value at the centre: a trial point whose value is the
 // level moves the centre there with a decrease of max_error() exactly,
 // and the level set of a level that the centre reaches proves nothing
 if( ( f_int_vlev >= INFshift ) || f_int_lev_empty ||
     ( vup <= f_int_vup_lev - max_error() ) || ( f_int_vlev >= vup ) ) {
  // the level at the fraction m_l of the gap above the lower bound, as in
  // the continuous method
  f_int_vlev = vup - std::max( max_error() , ( 1 - LStabM ) * gap );
  f_int_vup_lev = vup;
  }
 f_int_lev_empty = false;

 // the master leaves out the constant of the 0-th component
 MasterPB->set_f_lev( f_int_vlev - f_int_c0 );
 const int rc = integer_master( t );

 if( rc == Solver::kInfeasible ) {  // the level set is empty
  f_int_lev_empty = true;
  if( f_int_vlev > f_global_LB )
   f_global_LB = f_int_vlev;
  BLOG( 2 , " ~ level " << f_int_vlev << " empty" << std::endl );
  if( UpRifFi.back() - f_global_LB <= max_error() )
   return( eIntOptimal );

  // an empty level only proves that the optimal value is above it, and
  // the gap would shrink by a factor at each one: the cutting-plane master,
  // whose bound is exact, is solved then, which is the hybrid variant of
  // the level method of the paper
  MasterPB->restore_initial_level_objective();
  MasterPB->set_f_lev( INFshift );
  const int crc = integer_master( Inf< double >() );
  if( ( crc == Solver::kOK ) || ( crc == Solver::kLowPrecision ) ) {
   const VarValue lb = f_int_c0 + master_solver()->get_lb();
   if( lb > f_global_LB )
    f_global_LB = lb;
   BLOG( 2 , " ~ cutting-plane bound " << lb << std::endl );
   if( UpRifFi.back() - f_global_LB <= max_error() )
    return( eIntOptimal );
   }
  else
   if( crc == Solver::kStopTime ) {
    Result = kStopTime;
    return( eIntStop );
    }
  return( eIntRetry );
  }

 if( rc == Solver::kStopTime ) {
  Result = kStopTime;
  return( eIntStop );
  }

 if( ( rc != Solver::kOK ) && ( rc != Solver::kLowPrecision ) ) {
  Result = kError;
  return( eIntStop );
  }

 // the point of the level master is the next trial point, and the master
 // says nothing on the model value there
 f_int_cp = false;
 f_int_model = INFshift;
 return( eIntGoOn );

 }  // end( BundleSolver::integer_level_direction )

/*--------------------------------------------------------------------------*/

bool BundleSolver::integer_trial_point( double & tot_time , long & tot_NrEvls )
{
 // the point the master has found, made integer and evaluated
 const auto d = MasterPB->get_d_vector();
 const auto & x_bar = MasterPB->get_x_bar();
 for( Index i = 0 ; i < NumVar ; ++i )
  Lambda1[ i ] = ( i < d.size() ? d[ i ] : 0.0 ) +
                 ( i < x_bar.size() ? x_bar[ i ] : 0.0 );
 PrepareLambda1();

 // with a centre, the NS is sure as soon as a linearization is above the
 // value the master gives its component at the point, LwFiLmb1 before the
 // evaluation; the threshold is such that F is within max_error() of the
 // model when no component exceeds it
 f_int_partial = f_int_centre && ( vStar.back() < INFshift );
 if( f_int_partial ) {
  UpTrgt = LwTrgt = UpRifFi.back();
  f_int_mdl.assign( LwFiLmb1.begin() , --(LwFiLmb1.end()) );
  f_int_cuteps = max_error() / std::max( NrFi - NrEasy , Index( 1 ) );
  }

 const bool ok = integer_evaluate( tot_time , tot_NrEvls , ! f_int_partial );
 f_int_partial = false;
 return( ok );

 }  // end( BundleSolver::integer_trial_point )

/*--------------------------------------------------------------------------*/

bool BundleSolver::integer_step( void )
{
 const bool better = UpFiLmb1.back() <
                     ( f_int_centre ? UpRifFi.back() : VarValue( INFshift ) );

 if( f_log && ( LogVerb > 1 ) ) {
  *f_log << std::endl << def << ParIter
         << ( f_int_cp ? " cp" : " st" ) << " ~ F = ";
  pval( *f_log , rs( UpFiLmb1.back() ) );
  *f_log << " ~ Fbar = ";
  pval( *f_log , f_int_centre ? rs( UpRifFi.back() ) : VarValue( INFshift ) );
  *f_log << " ~ LB = ";
  pval( *f_log , rs( f_global_LB ) );
  *f_log << ( better ? " ~ SS" : " ~ NS" ) << std::endl;
  }

 if( better ) {  // the new best point is the new centre
  GotoLambda1();
  f_int_centre = true;
  CmptdinL = true;
  f_int_global = false;
  return( true );
  }

 f_int_global = f_int_cp;
 // the model is exact at the minimum of the cutting-plane master, which is
 // then no better than the centre: the gap left can only be that of the
 // master Solver, which has to be tighter than RelAcc; a point where some
 // component is +INF (say, a subproblem of a Benders decomposition that is
 // infeasible there) has only given the vertical linearizations that cut it
 // away, and the master is solved again
 if( f_int_cp && ( UpFiLmb1.back() < INFshift ) &&
     ( UpFiLmb1.back() <= f_int_model + max_error() ) ) {
  BLOG( 1 , " ~ stop due to the gap of the master" << std::endl );
  Result = kLowPrecision;
  return( false );
  }

 return( true );

 }  // end( BundleSolver::integer_step )

/*--------------------------------------------------------------------------*/

void BundleSolver::UpdtCntrs( void )
{
 // increase all the OOBase[] counters but those == +/-Inf< SIndex >() - - - -
 // - items whose OOBase[] becomes 0 (e.g. the newly entered items, which have
 // OOBase[] == -1) are set to +1, in such a way that only the items in the
 // optimal base have OOBase[] == 0; note that the converse is not true, as
 // items in the optimal base may have OOBase[] < 0 instead

 for( auto OOit = OOBase.begin() ;
      OOit != OOBase.begin() + get_max_name() ; ++OOit )
  if( ( *OOit < Inf< SIndex >() ) && ( *OOit > -Inf< SIndex >() ) ) {
   ++(*OOit);
   if( ! *OOit )
    ++(*OOit);
   }

 // set to 0 the OOBase[] counter for items in base (if not < 0)
 // checking if the multiplier is strictly positive should be redundant
 // if one is trusting the inner Solver
 constexpr double eps = 1e-12;

 if( MasterPB ) {
  // walk every global name; OOBase[i] > 0 means "out of base, removable";
  // a positive theta means "in base", so reset OOBase[i] to 0 (in base)
  const double mass = MasterPB->uses_pure_level_aggregation()
                      ? MasterPB->get_level_multiplier() : 1.0;
  for( Index i = 0 ; i < Index( ItemVcblr.size() ) ; ++i )
   if( ( OOBase[ i ] > 0 ) && mass > 0.0 &&
       ( read_theta_global( i ) / mass >= eps ) )
    OOBase[ i ] = 0;
  }

 /*!!
 // note that there is a case in which a component wFi has Z[ wFi ] "for free"
 // in the bundle: this is when wFi only has *one* subgradient in base (or, in
 // practice, a subgradient with multiplier very close to one). This is
 // checked here (it is basically for free), and in case whisZ[] is properly
 // set so as to avoid pointless aggregations and OOBase[] is set to -1,
 // because under no circumstances such a subgradient can ever be removed
 // from the bundle
 //
 // it now seems to me that this is stupid, since if there is only one
 // subgradient in base no aggregation is ever performed; the only issue
 // is if the base is all (but one) taken by constraints, but then even
 // aggregating does not help

 if( MBse ) {
  for( Index i ; ( i = *(MBse++) ) < InINF ; Mlt++ )
   if( *Mlt >= 1e-15 ) {
    if( ( *Mlt >= 1 - RMPAccSol ) && is_subgradient_global( i ) ) {
     // will never happen twice for the same wFi
     whisZ[ wcomponent_global( i ) - 1 ] = i;
     OOBase[ i ] = std::min( SIndex( -1 ) , OOBase[ i ] );
     }
    else
     if( OOBase[ i ] > 0 )
      OOBase[ i ] = 0;
    }
  }
 else
  for( Index i = 0 ; i < MBDim ; i++ , Mlt++ )
   if( *Mlt >= 1e-15 ) {
    if( ( *Mlt >= 1 - RAccSol ) && is_subgradient_global( i ) ) {
     // will never happen twice for the same wFi
     whisZ[ wcomponent_global( i ) - 1 ] = i;
     OOBase[ i ] = std::min( SIndex( -1 ) , OOBase[ i ] );
     }
    else
     if( OOBase[ i ] > 0 )
      OOBase[ i ] = 0;
    }
    !!*/

 // count the iterations since the value of the model has last risen by more
 // than the accuracy required to the function value [see SimpleBStrat()];
 // the reference is only updated then, so that smaller rises add up

 const auto mv = ( vStar.back() < INFshift ) &&
                 ( UpRifFi.back() < INFshift )
                 ? UpRifFi.back() + vStar.back() : -INFshift;
 if( ( mv > -INFshift ) &&
     ( ( f_model_top <= -INFshift ) ||
       ( mv > f_model_top + max_error( f_model_top , RelAcc ) ) ) ) {
  f_model_top = mv;
  f_model_flat = 0;
  }
 else
  ++f_model_flat;

 }  // end( UpdtCntrs ) - - - - - - - - - - - - - - - - - - - - - - - - - - -

/*--------------------------------------------------------------------------*/

void BundleSolver::FormLambda1( double Tau )
{
 // Lambda1 = Lambda + ( Tau / t_master ) * d_master, with
 //   d_master = MasterPB->get_d_vector() : the *displacement* already
 //              scaled by the master's current t (i.e. d_master = t * d_true
 //              for the primal MP, and d_master = -t * z* for the dual MP)
 //   t_master = MasterPB->get_t() : the proximal parameter t that the
 //              master used when computing d_master
 // the ( Tau / t ) normalization supports t-strategies that pass a
 // Tau != t_master; in the common case Tau == t_master the scale is 1
 // and Lambda1 = Lambda + d_master, i.e. the master-prescribed step
 if( MasterPB ) {
  const auto d = MasterPB->get_d_vector();
  const double t_master = MasterPB->get_t();
  // the step of the trust region is not proportional to t, nor is an
  // infinite t one to scale
  const double scale = ( ( trust_region_radius() > 0 ) ||
                         ( t_master == 0.0 ) || ( Tau == t_master ) ||
                         ( ! std::isfinite( t_master ) ) )
                       ? 1.0 : ( Tau / t_master );
  // a point within the rounding of Lambda[ i ] + step, i.e., not farther
  // than 4 eps ( |Lambda[ i ]| + |step| ) from a finite bound, is the point
  // of the master on that bound, and it is put exactly there
  const double eps4 = 4 * std::numeric_limits< double >::epsilon();
  for( Index i = 0 ; i < NumVar ; ++i ) {
   const double step = scale * ( i < d.size() ? d[ i ] : 0.0 );
   Lambda1[ i ] = Lambda[ i ] + step;
   const double tol = eps4 * ( std::abs( Lambda[ i ] ) + std::abs( step ) );
   const auto & bounds = box_of( i );
   if( std::abs( Lambda1[ i ] - bounds.first ) <= tol )
    Lambda1[ i ] = bounds.first;
   else
    if( std::abs( Lambda1[ i ] - bounds.second ) <= tol )
     Lambda1[ i ] = bounds.second;
   }

  // vStar is the model at Lambda + d, which is Lambda1 only for scale 1
  f_lmb1_scaled = ( scale != 1.0 );
  if( f_lmb1_scaled )
   f_lw1_model = false;
  }

 PrepareLambda1();
 f_lmb1_scaled = false;

 }  // end( BundleSolver::FormLambda1 )

/*--------------------------------------------------------------------------*/

void BundleSolver::PrepareLambda1( bool from_master )
{
 // the point that the master has given, if it is one, before it is moved
 // [see SetupFiEstimate()]
 bool moved = ! from_master;

 // walk LamVcblr to clamp Lambda1[ i ] into the effective [ lb , ub ]:
 // ColVariable bounds combined with any supported active bound constraint
 if( MasterPB )
  for( Index i = 0 ; i < NumVar ; ++i ) {
   const auto & bounds = box_of( i );
   if( Lambda1[ i ] < bounds.first ) {
    Lambda1[ i ] = bounds.first;
    moved = true;
    }
   if( Lambda1[ i ] > bounds.second ) {
    Lambda1[ i ] = bounds.second;
    moved = true;
    }
   }

 // the integer Variable [see intIntVars] get the integer value the master
 // gives them up to its tolerance
 for( Index i = 0 ; i < f_int_var.size() ; ++i )
  if( f_int_var[ i ] ) {
   const auto & bounds = box_of( i );
   const auto li = Lambda1[ i ];
   Lambda1[ i ] = std::round( Lambda1[ i ] );
   if( Lambda1[ i ] < bounds.first )
    Lambda1[ i ] = std::ceil( bounds.first );
   if( Lambda1[ i ] > bounds.second )
    Lambda1[ i ] = std::floor( bounds.second );
   if( Lambda1[ i ] != li )
    moved = true;
   }

 // the value of the model at its point is not one at another point, where
 // it is computed anew
 if( moved )
  f_lw1_model = false;
 bool anew = false;
 if( from_master && ( ! f_lw1_model ) && MasterPB &&
     ( vStar.back() < INFshift ) ) {
  std::vector< double > v , d( NumVar );
  for( Index i = 0 ; i < NumVar ; ++i )
   d[ i ] = Lambda1[ i ] - Lambda[ i ];
  MasterPB->get_model_values( v , d );
  read_vStar( v );
  f_lw1_model = anew = true;
  }

 // the easy components have their exact value at the point of the master,
 // up to its tolerance, which is also the one that PrepareLambda1() has
 // put into the box and made integer; not at a point along a step scaled
 // by FormLambda1(), whose distance from the point of the master counts
 double easy_dist = 0;
 if( NrEasy && from_master && MasterPB && f_lmb1_scaled ) {
  const auto dstar = MasterPB->get_d_vector();
  for( Index i = 0 ; i < NumVar ; ++i ) {
   const double gap = Lambda1[ i ] - Lambda[ i ] -
                      ( i < dstar.size() ? dstar[ i ] : 0.0 );
   easy_dist += gap * gap;
   }
  easy_dist = std::sqrt( easy_dist );
  }

 // the master has the Constraint, any other point is checked
 f_lc_lmb1_ok = from_master || in_X( Lambda1 );

 // the solution of the easy components in the master is optimal at its
 // point, not at one moved from it [see easy_now()]
 f_lmb1_master = from_master && ( ! moved ) && ( ! f_lmb1_scaled );
 f_lmb1_from_master = from_master;

 // Lambda1 is not evaluated yet, and a handler may come before it is, if
 // the global pools decide the step [see f_eval_at]
 if( f_eval_at == 1 )
  f_eval_at = 0;

 // move the value from Lambda1 to the ColVariable - - - - - - - - - - - - - -
 //- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

 FiStatus.assign( NrFi , kUnEval );
 whisG1.assign( NrFi , InINF );

 for( Index i = 0 ; i < NumVar ; i++ )
  LamVcblr[ i ]->set_value( Lambda1[ i ] );

 // compute the upper and lower model at the tentative point - - - - - - - - -
 //- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

 UpFiLmb1def = LwFiLmb1def = 0;
 for( Index k = 0 ; k < NrFi ; ++k )
  if( NrEasy && IsEasy[ k ] ) {  // k is an easy component
   if( easy_dist == 0 ) {        // at the point of the master
    UpFiLmb1[ k ] = LwFiLmb1[ k ] = vStar[ k ];  // the exact value, thus
    ++UpFiLmb1def;                               // both UpFi1 and LwFi1
    ++LwFiLmb1def;                               // are known (and equal)
    continue;
    }

   // elsewhere vStar[ k ], computed there, is the value at Lambda1 of the
   // solution of the master, feasible, hence below the component [see
   // MasterProblemBlock::get_model_values()], and the value at the point
   // of the master plus the Lipschitz constant times the distance is
   // above it
   if( anew && ( vStar[ k ] < INFshift ) ) {
    LwFiLmb1[ k ] = vStar[ k ];
    ++LwFiLmb1def;
    }
   else
    LwFiLmb1[ k ] = -INFshift;

   UpFiLmb1[ k ] = INFshift;
   const double Lk = cw( k ) * v_c05f[ k ]->get_Lipschitz_constant();
   const double Fk = MasterPB->get_FiBLambda( int( k ) );
   if( ( Lk < INFshift ) && ( Fk < INFshift ) ) {
    UpFiLmb1[ k ] = Fk + Lk * easy_dist;
    ++UpFiLmb1def;
    }
   }
  else {                         // k is a hard component
   // compute upper and lower bound for k (possibly +/- INF)

   UpFiLmb1[ k ] = INFshift;

   // computing the upper bound requires the Lipschitz constant and is
   // only done if bit 4 of TrgtMng == 1
   if( ( TrgtMng & 16 ) && ( UpFiLmb[ k ] < INFshift ) ) {
    c_VarValue Lk = cw( k ) * v_c05f[ k ]->get_Lipschitz_constant();
    if( Lk < INFshift ) {
     UpFiLmb1[ k ] = UpFiLmb[ k ] + Lk * NrmD;
     ++UpFiLmb1def;
     }
    }

   if( vStar[ k ] < INFshift ) {
    LwFiLmb1[ k ] = std::max( UpRifFi[ k ] + vStar[ k ] , LowerBound[ k ] );
    ++LwFiLmb1def;
    }
   else
    LwFiLmb1[ k ] = -INFshift;
   }

 // now compute total upper and lower bound (possibly +/- INF)
 // this requires the value of the linear function, so ensure it is computed
 if( auto z0 = zeroth_component() ) {
  z0->compute( true );
  Fi0Lmb1 = rs( z0->get_upper_estimate() );
  }
 else
  Fi0Lmb1 = 0;

 if( UpFiLmb1def == NrFi ) {
  ++UpFiLmb1def;  // all components + the sum computed
  // can now compute the total value:
  UpFiLmb1.back() = std::accumulate( UpFiLmb1.begin() , --(UpFiLmb1.end()) ,
                                     Fi0_Lmb1() );
  // note that this is the point where the lower bound (if any) is taken
  // into account when computing the total upper function estimate
  if( TrueLB && ( UpFiLmb1.back() < LowerBound.back() ) )
   UpFiLmb1.back() = LowerBound.back();
  }
 else
  UpFiLmb1.back() = INFshift;

 // note that this computation does not make explicit use of the global
 // lower bound; this is not necessary since if it is a "true" lower bound
 // then it is inserted in the master problem, and therefore it determines
 // the values of the vStar[ k ] in such a way that their sum (with all the
 // required corrections) is never < than the global bound
 if( LwFiLmb1def == NrFi ) {
  ++LwFiLmb1def;  // all components + the sum computed
  LwFiLmb1.back() = std::accumulate( LwFiLmb1.begin() , --(LwFiLmb1.end()) ,
                                     Fi0_Lmb1() );
  }
 else
  LwFiLmb1.back() = -INFshift;

 // the beta_k of the cutoffs [see bits 5- of intTrgtMng]
 compute_BetaK_den();

 // update the upper and lower targets - - - - - - - - - - - - - - - - - - - -
 //- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 // note that vStar.back() == INFshift if the bundle of any of the hard
 // components is empty, in which case there is no model to set the targets
 // with: if the value at the stability centre is not known either, any
 // "finite" information is better than what we currently have, but if it
 // is known (the bundle having been emptied by the recovery from failures
 // of the master problem [see FormD()]) a serious step has to improve on it

 if( vStar.back() < INFshift ) {
  UpTrgt = UpRifFi.back() +
           ( 1.0 - m2 ) * std::min( vStar.back() , VarValue( 0 ) );

  if( m1 > 0 )
   LwTrgt = UpRifFi.back() + vStar.back() + m1 * ( DST + Sigma );
  else
   LwTrgt = UpRifFi.back() + ( 1.0 + m1 ) * vStar.back();
  }
 else {
  UpTrgt = UpFiLmb.back();
  LwTrgt = -INFshift;
  }

 // print the new information - - - - - - - - - - - - - - - - - - - - - - - - -
 //- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

 if( f_log && ( LogVerb > 4 ) ) {
  *f_log << std::endl << "    Lambda1 = [ ";
  for( auto el : Lambda1 )
   *f_log << el << " ";
  *f_log << "]";

  if( LogVerb > 5 )
   for( Index k = 0 ; k < NrFi ; ++k ) {
    *f_log << std::endl << "    UB[ " << k << " ] = " << def;
    if( f_convex )
     pval( *f_log , UpFiLmb1[ k ] );
    else
     pval( *f_log , - LwFiLmb1[ k ] );
    *f_log << ", LB[ " << k << " ] = ";
    if( f_convex )
     pval( *f_log , LwFiLmb1[ k ] );
    else
     pval( *f_log , - UpFiLmb1[ k ] );
    }
  }
 }  // end( BundleSolver::PrepareLambda1 )

/*--------------------------------------------------------------------------*/

void BundleSolver::read_linear_constraints( void )
{
 v_lc_A.clear();
 v_lc_l.clear();
 v_lc_u.clear();
 f_lc_fun.clear();

 // the master that hosts the Block has its Constraint as they are
 if( f_host )
  return;

 // the position in LamVcblr of each ColVariable, built at the first
 // FRowConstraint (Lambda2Idx is not there with the dense Lambda)
 std::unordered_map< const Variable * , Index > lam_pos;

 auto read_row = [ & ]( FRowConstraint & cns ) {
  if( cns.is_relaxed() )
   return;

  auto lf = memo_cast< LinearFunction * >( cns.get_function() );
  if( ! lf )
   throw( std::logic_error( "BundleSolver::read_linear_constraints: the "
                            "Function of a FRowConstraint is not a "
                            "LinearFunction" ) );

  if( lam_pos.empty() )
   for( Index i = 0 ; i < NumVar ; ++i )
    lam_pos.emplace( LamVcblr[ i ] , i );

  MasterProblemBlock::LinearRow row;
  row.reserve( lf->get_num_active_var() );
  for( Index h = 0 ; h < lf->get_num_active_var() ; ++h ) {
   const auto it = lam_pos.find( lf->get_active_var( h ) );
   if( it == lam_pos.end() )
    throw( std::logic_error( "BundleSolver::read_linear_constraints: a "
                             "FRowConstraint has a ColVariable that no "
                             "component has" ) );
   row.emplace_back( it->second , lf->get_coefficient( h ) );
   }

  // the constant term of the LinearFunction goes to the sides
  const VarValue c0 = lf->get_constant_term();
  f_lc_fun.insert( lf );
  v_lc_A.push_back( std::move( row ) );
  v_lc_l.push_back( cns.get_lhs() > -INFshift ? cns.get_lhs() - c0
                                              : -INFshift );
  v_lc_u.push_back( cns.get_rhs() < INFshift ? cns.get_rhs() - c0
                                             : INFshift );
  };

 for( auto groups : { & f_Block->get_static_constraint_groups() ,
		      & f_Block->get_dynamic_constraint_groups() } )
  for( const auto & group : *groups ) {
   if( ! group )
    continue;
   // the type of the elements is asked of the group, which answers once for
   // all of them
   if( group->elements_are< BoxConstraint >() ||
       group->elements_are< LB0Constraint >() ||
       group->elements_are< NNConstraint >() )
    continue;

   if( group->elements_are< FRowConstraint >() ) {
    group->for_each_as< FRowConstraint >( read_row );
    continue;
    }

   throw( std::logic_error(
		 std::string( "BundleSolver::"
			      "read_linear_constraints: unsupported "
			      "type of " ) +
		 ( group->is_dynamic() ? "dynamic" : "static" ) +
		 " Constraint" ) );
   }

 }  // end( BundleSolver::read_linear_constraints )

/*--------------------------------------------------------------------------*/

bool BundleSolver::lc_feasible( const Vec_VarValue & x ) const
{
 for( Index i = 0 ; i < v_lc_A.size() ; ++i ) {
  VarValue ax = 0;
  for( const auto & [ j , a ] : v_lc_A[ i ] )
   ax += a * x[ j ];

  if( ( v_lc_l[ i ] > -INFshift ) &&
      ( v_lc_l[ i ] - ax >
        1e-9 * std::max( VarValue( 1 ) , std::abs( v_lc_l[ i ] ) ) ) )
   return( false );

  if( ( v_lc_u[ i ] < INFshift ) &&
      ( ax - v_lc_u[ i ] >
        1e-9 * std::max( VarValue( 1 ) , std::abs( v_lc_u[ i ] ) ) ) )
   return( false );
  }

 return( true );

 }  // end( BundleSolver::lc_feasible )

/*--------------------------------------------------------------------------*/

bool BundleSolver::host_Block( void ) const
{
 // only the primal master can host the Block [see InitMPB()]
 if( ( ! IsMPPrimal ) || ( DoEasy && ( NrEasy > 0 ) ) )
  return( false );

 // the coordinates have to be Variable of the Block itself, the sub-Block
 // being the components, which the Solver of the master ignores
 for( Index i = 0 ; i < NumVar ; ++i )
  if( LamVcblr[ i ]->get_Block() != f_Block )
   return( false );

 // and there has to be something other than the box
 for( auto groups : { & f_Block->get_static_constraint_groups() ,
		      & f_Block->get_dynamic_constraint_groups() } )
  for( const auto & group : *groups )
   if( group && group->get_num_elements() &&
       ( ! group->elements_are< BoxConstraint >() ) &&
       ( ! group->elements_are< LB0Constraint >() ) &&
       ( ! group->elements_are< NNConstraint >() ) )
    return( true );

 return( false );

 }  // end( BundleSolver::host_Block )

/*--------------------------------------------------------------------------*/

bool BundleSolver::in_X( const Vec_VarValue & x )
{
 if( ! f_host )
  return( lc_feasible( x ) );

 // the Constraint are checked on the Variable, hence x goes there; the
 // other Variable of the Block have what the master has last given them,
 // so that a point found feasible is so, and one that is not may still be
 for( Index i = 0 ; i < NumVar ; ++i )
  LamVcblr[ i ]->set_value( x[ i ] );

 bool ok = true;
 const auto check = [ & ok ]( RowConstraint & cns ) {
  if( ok && ( ! RowConstraint::is_feasible( cns , 1e-9 ) ) )
   ok = false;
  };

 for( auto groups : { & f_Block->get_static_constraint_groups() ,
		      & f_Block->get_dynamic_constraint_groups() } )
  for( const auto & group : *groups ) {
   if( ( ! group ) || ( ! group->get_num_elements() ) ||
       group->elements_are< BoxConstraint >() ||
       group->elements_are< LB0Constraint >() ||
       group->elements_are< NNConstraint >() )
    continue;
   // a Constraint that is not a row cannot be checked here, and the point
   // is taken to be out of the set, the master writing one that is not
   if( ! group->for_each_as< RowConstraint >( check ) )
    return( false );
   if( ! ok )
    return( false );
   }

 return( true );

 }  // end( BundleSolver::in_X )

/*--------------------------------------------------------------------------*/

void BundleSolver::unbind_host( void )
{
 if( f_host && MasterPB && ( ! v_host_x.empty() ) ) {
  v_host_x.clear();
  MasterPB->set_hosted_Block( f_Block , {} );
  }
 }

/*--------------------------------------------------------------------------*/

void BundleSolver::rebind_host( void )
{
 if( ! ( f_host && MasterPB ) )
  return;

 if( ( v_host_x.size() == NumVar ) &&
     std::equal( v_host_x.begin() , v_host_x.end() , LamVcblr.begin() ) )
  return;

 for( Index i = 0 ; i < NumVar ; ++i )
  if( LamVcblr[ i ]->get_Block() != f_Block )
   throw( std::logic_error( "BundleSolver::rebind_host: a ColVariable is "
                            "not of the Block, which the master hosts" ) );

 v_host_x.assign( LamVcblr.begin() , LamVcblr.begin() + NumVar );
 MasterPB->set_hosted_Block( f_Block , v_host_x );

 }  // end( BundleSolver::rebind_host )

/*--------------------------------------------------------------------------*/

bool BundleSolver::root_row_function( const Function * f ) const
{
 if( ! f )
  return( false );
 auto cns = memo_cast< const Constraint * >( f->get_Observer() );
 return( cns && ( cns->get_Block() == f_Block ) );
 }

/*--------------------------------------------------------------------------*/

BundleSolver::Index BundleSolver::InnerLoop( bool extrastep , bool all )
{
 // the solution of the easy components at the point evaluated now, if
 // that of the last master problem is [see easy_now()]
 f_easy_at_eval = ( ( ! extrastep ) && f_lmb1_master ) ? f_easy_nsol : 0;

 // and that of the hard components, at any point the master has given
 f_hard_at_eval = ( ( ! extrastep ) && f_lmb1_from_master ) ? f_easy_nsol
                                                              : 0;

 // the point evaluated now, and its value once it is [see f_eval_at]
 f_eval_at = extrastep ? 2 : 1;
 OnExit evaluated( [ this ]() { f_eval_value = UpFiLmb1.back(); } );

 // the order and the deferral of the null steps [see intIncrOrder and
 // dblIncrPred] only concern the trial point
 if( ! extrastep )
  incr_start();
 const bool ordered = IncrOrder && ( ! extrastep );

 // compute the minimum number of components to evaluate
 Index minceval = ( MinNrEvls >= 0 ? Index( MinNrEvls )
                                   : ( NrFi - NrEasy ) * ( - MinNrEvls ) );
 Index ceval = 0;  // how many components have been evaluated so far

 for( f_insrtd = f_pool_insrtd ; ; ) {
  // round-robin-like loop between the different components
  if( ! ( ordered ? FindNextOrdered() : FindNext() ) ) {
   // finding none is an error only if there was something to find: when
   // every component is easy the master problem has already produced the
   // exact value of each of them, and there is nothing to evaluate
   if( ( ! ceval ) && ( NrEasy < NrFi ) )
    Result = kError;
   break;               // anyway, nothing else to do but stop
   }

  const auto lw0 = LwFiLmb1[ f_wFi ];
  const auto ev0 = std::chrono::steady_clock::now();
  const bool got = FiAndGi( f_wFi , ! extrastep );
  if( got )
   f_insrtd = true;
  const double evdt = std::chrono::duration< double >(
                            std::chrono::steady_clock::now() - ev0 ).count();
  f_ev_ema = ( f_ev_ema < 0 ) ? evdt : 0.9 * f_ev_ema + 0.1 * evdt;

  // return if an unrecoverable error happens; kLowPrecision is not one: it
  // comes after kError among the codes, but it only says that the component
  // could not reach the required accuracy, and what it returned is used as
  // the inexact information it is
  if( ( FiStatus[ f_wFi ] <= kUnEval ) ||
      ( ( FiStatus[ f_wFi ] >= kError ) &&
	( FiStatus[ f_wFi ] != kLowPrecision ) ) ) {
   Result = kError;
   break;
   }

  // if any component evaluates to -INF, then the whole problem evaluates to
  // -INF and it is therefore unbounded below; due to convexity, it is "very
  // seriously unbounded" in that a convex function being -INF anywhere is
  // -INF everywhere, hence if this ever happens it will do it "very soon"
  // (the very first time the offending component is evaluated)
  if( UpFiLmb1[ f_wFi ] == -INFshift )  {
   UpFiLmb1.back() = -INFshift;
   break;
   }

  if( ! CurrNrEvls[ f_wFi ] ) {  // not evaluated before
   ++ceval;                      // one more evaluated
   if( ! extrastep )
    incr_record( f_wFi , LwFiLmb1[ f_wFi ] - lw0 , evdt );
   }
  ++CurrNrEvls[ f_wFi ];       // evaluated once more

  if( ( ! MPchgs ) && MP_changes( f_wFi , got ) )
   MPchgs = 1;

  if( ( MaxTime < INFshift ) && ( get_elapsed_time() > MaxTime ) ) {
   Result = kStopTime;     // time has ran up
   break;                  // nothing else to do but stop
   }

  if( ( ceval < minceval ) || extrastep || all )  // too few components
   continue;               // compute()-d: do not stop regardless of MPchgs

  if( MPchgs ) {           // the MP is guaranteed to change
   // under the pure level stabilization a null step shown on part of the
   // components does not end the evaluation while the serious step is
   // still possible, i.e., the lower estimate of f is below the upper
   // target: the serious step is preferred when both tests hold, and each
   // null step raises the level [see update_level_after_step()], which a
   // null step that does not exclude the serious one would take, null step
   // after null step, below the accuracy of the master
   if( UsesPureLevelStabilization() && ( UpFiLmb1.back() >= UpTrgt ) &&
       ( LwFiLmb1.back() < UpTrgt ) )
    continue;
   // a null step shown on part of the components is deferred if the ones
   // not yet evaluated cost little with respect to a master problem, since
   // the whole evaluation might make it a serious step [see dblIncrCost]
   if( ( IncrCost > 0 ) && ( UpFiLmb1.back() >= UpTrgt ) &&
       ( f_ev_ema >= 0 ) && ( f_mp_ema >= 0 ) ) {
    const Index left = ( NrFi - NrEasy ) - ceval;
    if( ( left > 0 ) && ( left * f_ev_ema <= IncrCost * f_mp_ema ) )
     continue;
    }
   // and also if f predicted at the trial point is that of a serious step
   // [see dblIncrPred]
   if( incr_continue() )
    continue;
   break;                  // happily stop
   }

  }  // end( for( functions evaluation loop ) )

 return( ceval );

 }  // end( BundleSolver::InnerLoop )

/*--------------------------------------------------------------------------*/

bool BundleSolver::MP_changes( Index wFi , bool got ) const
{
 // a SS can be performed: note the "<" in the SS condition below (which
 // means it is ever so slightly stronger than it should), which is there
 // to avoid the condition to work when UpFiLmb1.back() == INF == UpTrgt
 if( UpFiLmb1.back() < UpTrgt )
  return( true );

 if( f_insrtd && RifeqFi && ( LwFiLmb1.back() > LwTrgt ) &&
     ( ( ! f_int_var.empty() ) || ( vStar.back() >= INFshift ) ||
       ( LwTrgt >= UpRifFi.back() + vStar.back() ) ) )
   // doing a NS without possibly evaluating all the components is inhibited
   // if the linearization errors are not computed w.r.t. the "true" value
   // of (every component of); this corresponds to the assumption in the
   // theory that a finite upper bound is known for every component. this
   // implies that eventually all components will be evaluated, which will
   // typically yield a SS
   //
   // for a NS to be performed, LwFiLmb1 must be > than the lower target;
   // again, note the ">" instead of the ">=" (which means this is ever so
   // slightly stronger than it should), which is there to avoid the
   // condition to work when LwFiLmb1.back() == -INF == LwTrgt
   //
   // however, for a NS to guarantee no cycling, at least something must
   // have been inserted (on top of all the other conditions), and the
   // lower target must not be below the model at Lambda1, so that what
   // crosses it is what the components have returned: with an inexact
   // oracle a negative Sigma within the accuracy may give v* > 0, a model
   // above the target that would "prove" the NS before any evaluation,
   // and the same master solution would come back at every iteration;
   // with v* = 0 (e.g., the master is the stability centre itself after
   // the recovery from its failures) the target is the model, and crossing
   // it still takes a linearization above the model
  return( true );

 // with integer Variable the linearization of wFi above the value the
 // master gives wFi at its point cuts that point away, and the master
 // changes whatever the components not evaluated yet [see
 // integer_trial_point()]
 return( f_int_partial && got &&
         ( LwFiLmb1[ wFi ] > f_int_mdl[ wFi ] + f_int_cuteps ) );

 }  // end( BundleSolver::MP_changes )

/*--------------------------------------------------------------------------*/

void BundleSolver::active_values( C05Function * f , std::vector< double > & x )
{
 const Index n = f->get_num_active_var();
 x.resize( n );
 for( Index j = 0 ; j < n ; ++j )
  x[ j ] = static_cast< ColVariable * >( f->get_active_var( j ) )->get_value();
 }

/*--------------------------------------------------------------------------*/

double BundleSolver::pool_row_value( C05Function * f , Index name ,
                                     const std::vector< double > & x )
{
 f_pool_g.resize( x.size() );
 f->get_linearization_coefficients( f_pool_g.data() , Range( 0 , x.size() ) ,
                                    name );
 double v = f->get_linearization_constant( name );
 for( Index j = 0 ; j < x.size() ; ++j )
  v += f_pool_g[ j ] * x[ j ];
 return( rs( v ) );
 }

/*--------------------------------------------------------------------------*/

bool BundleSolver::pool_separation( void )
{
 f_pool_insrtd = false;
 f_pool_ns = false;

 const Index H = NrFi - NrEasy;
 if( ( ! PoolSep ) || ( ! H ) )
  return( false );

 // the distance mu of the lower estimate from the null-step target, and
 // the violation a row has to exceed to enter: the rows left out sum to at
 // most dblPoolSepTol * mu
 VarValue mu = INFshift;
 if( ( LwFiLmb1def > NrFi ) && ( LwTrgt > -INFshift ) )
  mu = std::max( LwTrgt - LwFiLmb1.back() , VarValue( 0 ) );
 const VarValue thr = ( mu < INFshift ) ? PoolSepTol * mu / H : 0;

 // a row of the pool enters the bundle as a new item of component k
 auto recover = [ this ]( Index k , Index i ) {
  add_to_bundle( k , i );
  const auto wh = InvItemVcblr[ k ][ i ];
  // with intVrtMng 2 a vertical item is never removed, freed nor aggregated
  OOBase[ wh ] = ( ( VrtMng == 2 ) && ( ! is_subgradient_global( wh ) ) )
                 ? - Inf< SIndex >() : -1;
  Xtra[ wh ] = 0;
  ++f_pool_rows;
  f_pool_insrtd = true;
  BLOG( 2 , std::endl << "            Pool row " << i << " of Fi[ " << k
            << " ] stored in " << wh );
  };

 bool vertical = false;
 std::vector< double > x;
 std::vector< double > xh;
 std::vector< Index > pick;

 for( Index k = 0 ; k < NrFi ; ++k ) {
  if( NrEasy && IsEasy[ k ] )
   continue;

  const auto f = v_c05f[ k ];
  const auto w = cw( k );
  active_values( f , x );

  // the rows in the pool and not in the bundle: the largest diagonal one
  // and the most violated vertical one
  Index bd = InINF;
  Index bv = InINF;
  VarValue vd = -INFshift;
  VarValue vv = 0;
  for( Index i = 0 ; i < MaxItem[ k ] ; ++i ) {
   if( ( InvItemVcblr[ k ][ i ] != vBPar2.back() ) ||
       ( ! f->is_linearization_there( i ) ) )
    continue;
   const VarValue v = w * pool_row_value( f , i , x );
   if( f->is_linearization_vertical( i ) ) {
    const VarValue tol = RelAcc *
     std::max( VarValue( 1 ) ,
               std::abs( w * f->get_linearization_constant( i ) ) );
    if( ( v > tol ) && ( v > vv ) ) {
     vv = v;
     bv = i;
     }
    }
   else
    if( v > vd ) {
     vd = v;
     bd = i;
     }
   }

  if( bv < InINF ) {  // the trial point is out of the domain of k
   recover( k , bv );
   vertical = true;
   }

  // with bit 2, a group is valued by the pools of its members: the sum of
  // the largest linearization (or bound) of each member is a linearization
  // of the group, and it is at least as large as each row of the group
  bool combo = false;
  const auto grp = ( PoolSep & 4 ) ? dynamic_cast< C05SumFunction * >( f )
                                   : nullptr;
  if( grp ) {
   const auto & mem = grp->get_members();
   pick.assign( mem.size() , InINF );
   VarValue sum = 0;
   for( Index h = 0 ; h < mem.size() ; ++h ) {
    const auto m = mem[ h ];
    active_values( m , xh );
    VarValue best = rs( f_convex ? m->get_global_lower_bound()
                                 : m->get_global_upper_bound() );
    for( Index n = 0 ; n < vBPar2[ k ] ; ++n )
     if( m->is_linearization_there( n ) &&
         ( ! m->is_linearization_vertical( n ) ) ) {
      const VarValue v = pool_row_value( m , n , xh );
      if( v > best ) {
       best = v;
       pick[ h ] = n;
       }
      }
    if( best == -INFshift ) {
     sum = -INFshift;
     break;
     }
    sum += best;
    }
   if( ( sum > -INFshift ) && ( w * sum > vd ) ) {
    combo = true;
    vd = w * sum;
    }
   }

  // the largest one enters if its violation is significant
  const VarValue e = vd - LwFiLmb1[ k ];
  const VarValue eps = RelAcc * std::max( VarValue( 1 ) , std::abs( vd ) );
  if( ( vd == -INFshift ) || ( e <= std::max( thr , eps ) ) )
   continue;

  if( combo ) {
   const auto gpp = find_place_in_global_pool( k );
   if( ( gpp < InINF ) && grp->set_current_combination( pick ) ) {
    inhibit_Modification( true );
    grp->store_linearization( gpp );
    inhibit_Modification( false );
    pool_changed( k , gpp );
    recover( k , gpp );
    update_LwFiLambd1( k , vd );
    }
   continue;
   }

  if( bd < InINF ) {
   recover( k , bd );
   update_LwFiLambd1( k , vd );
   }
  }  // end( for( k ) )

 if( vertical )      // the master changes as with a vertical row
  MPchgs = 2;

 // with bit 1, no oracle is called if InnerLoop() would stop at its first
 // evidence and the master is bound to change: a vertical row has entered,
 // or the rows that have entered prove the null step
 if( ! ( PoolSep & 2 ) )
  return( false );

 const Index minceval = ( MinNrEvls >= 0 ? Index( MinNrEvls )
                                         : H * ( - MinNrEvls ) );
 if( minceval )
  return( false );

 if( ( IncrCost > 0 ) && ( f_ev_ema >= 0 ) && ( f_mp_ema >= 0 ) &&
     ( H * f_ev_ema <= IncrCost * f_mp_ema ) )
  return( false );

 if( vertical ) {
  ++f_pool_nss;
  return( true );
  }

 if( f_pool_insrtd && RifeqFi && ( vStar.back() < INFshift ) &&
     ( LwFiLmb1def > NrFi ) && ( LwFiLmb1.back() > LwTrgt ) ) {
  MPchgs = 1;
  f_pool_ns = true;
  ++f_pool_nss;
  return( true );
  }

 return( false );

 }  // end( BundleSolver::pool_separation )

/*--------------------------------------------------------------------------*/

bool BundleSolver::FiAndGi( Index wFi , bool getgi )
{
 // compute and set upper and lower cutoffs and the accuracy - - - - - - - - -
 //- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

 if( f_log && ( LogVerb > 3 ) )
  *f_log << std::endl << "            Fi[ " << wFi;

 if( getgi )
  SetupFiLambda1( wFi );
 else
  SetupFiLambda( wFi );

 // compute the C05Function and retrieve upper and lower estimates - - - - - -
 //- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

 auto fwFi = v_c05f[ wFi ];

 auto start = std::chrono::system_clock::now();

 FiStatus[ wFi ] = fwFi->compute( ( FiStatus[ wFi ] == kUnEval ) );

 auto end = std::chrono::system_clock::now();
 std::chrono::duration< double > elapsed = end - start;

 // kLowPrecision is not an error [see InnerLoop()]
 if( ( FiStatus[ wFi ] <= kUnEval ) ||
     ( ( FiStatus[ wFi ] >= kError ) &&
       ( FiStatus[ wFi ] != kLowPrecision ) ) ) {
  if( f_log && ( LogVerb > 3 ) )
   *f_log << " ] = Error #" <<  FiStatus[ wFi ] << ", stop";
  return( false );
  }

 if( f_log && ( LogVerb > 3 ) && ( FiStatus[ wFi ] == kLowPrecision ) )
  *f_log << " ~ low precision";

 auto ue = cw( wFi ) * fwFi->get_upper_estimate();
 auto le = cw( wFi ) * fwFi->get_lower_estimate();

 if( f_log && ( LogVerb > 3 ) ) {
  *f_log << " ]: UB = "<< def;
  pval( *f_log , ue );
  *f_log << ", LB = ";
  pval( *f_log , le );
  *f_log << " [" << fixd << elapsed.count() << "] " << def;
  }

 if( ! update_Fi_estimates( wFi , getgi , ue , le ) )
  return( false );

 // get new linearizations - - - - - - - - - - - - - - - - - - - - - - - - - -
 //- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

 return( GetGi( wFi ) );

 }  // end( BundleSolver::FiAndGi )

/*--------------------------------------------------------------------------*/

bool BundleSolver::update_Fi_estimates( Index wFi , bool getgi ,
					c_VarValue ue , c_VarValue le )
{
 auto fwFi = v_c05f[ wFi ];

 // very special case: the sub-problem is unbounded (value == -INF in convex
 // convention, or +INF in concave). Do *not* short-circuit here: even though
 // no finite subgradient exists, the oracle may have produced a feasibility
 // ray (vertical linearization) that the master needs in order to remain
 // bounded at the next iteration. We still propagate the unbounded marker
 // into UpFiLmb1[ wFi ] so GetGi() picks the prefer_vertical branch
 const bool unbounded = f_convex ? ( ue == -INFshift )
                                 : ( le ==  INFshift );

 // if getgi == false the method is actually being called on Lambda, hence
 // it is Lambda's estimates that need be updated, not Lambda1's
 if( ! getgi ) {
  update_UpFiLambd( wFi , f_convex ? ue : - le );
  update_LwFiLambd( wFi , f_convex ? le : - ue );

  // furthermore one immediately returns before getting any linearization
  return( false );
  }

 // update UpFiLambd1[ wFi ] (and possibly UpFiLambd1[ NrFi ])
 update_UpFiLambd1( wFi , f_convex ? ue : - le );

 if( unbounded )
  // skip the remaining accounting (Lipschitz upper-bound refresh and
  // LwFiLambd1 update both rely on a finite value) and let the caller go
  // straight to fetching a vertical certificate; GetGi() sees
  // UpFiLmb1[ wFi ] = -INF (resp. +INF in concave) and asks for a ray first
  return( true );

  // if bit 4 of TrgtMng == 1, then compute the upper bound in Lambda
  // provided by the upper bound in Lambda1 and try to update UpFiLmb[ wFi ]
  // (and possibly UpFiLambd1[ NrFi ])
  // note that, even if this suceeds and therefore decreases UpFiLmb[ wFi ]
  // (and possibly UpFiLambd[ NrFi ], which would be a "rather big" decrease
  // from +INF to something finite), as the theory requires the upper target
  // is *not* changed
  if( ( TrgtMng & 16 ) && ( UpFiLmb1[ wFi ] < INFshift ) ) {
   c_VarValue LwFi = cw( wFi ) * fwFi->get_Lipschitz_constant();
   if( LwFi < INFshift )
    update_UpFiLambd( wFi , UpFiLmb1[ wFi ] + LwFi * NrmD );
   }

 // update LwFiLambd1[ wFi ] (and possibly LwFiLambd1[ NrFi ])
 update_LwFiLambd1( wFi , f_convex ? le : - ue );

 return( true );

 }  // end( BundleSolver::update_Fi_estimates )

/*--------------------------------------------------------------------------*/

void BundleSolver::SetupFiStrPar( Index wFi )
{
 // set the component-specific string parameters

 if( v_C05_EI_SPAR_Names.empty() )  // ... if any
  return;

 if( v_C05_EI_SPAR_Names.size() > v_C05_EI_SPAR_Vals.size() )
  throw( std::logic_error(
             "BundleSolver::SetupFiStrPar: "
            "vstr_C05_SPAR_EI_Names.size() > vstr_C05_SPAR_EI_Vals.size()"
            ) );

 ComputeConfig CwFi;
 CwFi.set_diff( true );
 CwFi.set_relax( true );
 auto Vit = v_C05_EI_SPAR_Vals.begin();
 for( const auto & name : v_C05_EI_SPAR_Names ) {
  auto par = ps_insert( *(Vit++) ,
                        "_" + std::to_string( wFi ) +
                        "_" + std::to_string( get_elapsed_calls() ) +
                        "_" + std::to_string( get_elapsed_iterations() ) );
  if( ( name.size() > 4 ) && ( name.substr( 0 , 4 ) == "vstr" ) )
   CwFi.set_par( std::string( name ) ,
                 std::vector< std::string >( { par } ) );
  else
   CwFi.set_par( std::string( name ) , std::move( par ) );
  }

 v_c05f[ wFi ]->set_ComputeConfig( & CwFi );

 }  // end( BundleSolver::SetupFiStrPar )

/*--------------------------------------------------------------------------*/

void BundleSolver::SetupFiEstimate( Index wFi )
{
 /* LwFiLmb1[ wFi ] is below the component at the point, and it is its lower
  * estimate, an upper one for a concave component, when all of the
  * following hold:
  *
  * - no Modification is waiting to be processed: the model is that of the
  *   function as it was at the start of compute(), and a change since then
  *   may have moved the component below it;
  *
  * - it is the model at the point, i.e., f_lw1_model: vStar is computed
  *   there out of the linearizations [see master_model()], whatever the
  *   accuracy of the master, at the point of the latter or at the one that
  *   PrepareLambda1() has moved it to; at the centre [see FrcLstSS], it is
  *   the value that the point had when it became the centre;
  *
  * - LwFiLmb1[ wFi ] is finite, which it is not when vStar[ wFi ] is not,
  *   i.e., when the component has no linearization in the bundle, only the
  *   fictitious lower bound [see read_vStar()]: an empty bundle has no
  *   model.
  *
  * Each linearization in the bundle is below the component, an inexact
  * evaluation [see kLowPrecision] included, which gives one that is not
  * tight at its point but still below the component [see dblRAccLin in
  * C05Function], save for the accuracy of the oracle; the aggregated ones
  * are convex combinations of them. Removing some from the bundle after the
  * master, or from the global pool, leaves vStar the value of a larger
  * model, still made of linearizations below the component; those that
  * come from the global pool or from the evaluations of this iteration only
  * raise the model, which vStar does not see. The value is in the reference
  * frame of the master whatever RifeqFi is, UpRifFi being the reference that
  * set_reference() gives the master, moved with it by the shifts of the
  * Modification [see FModChg()]; the 0-th component, its constant and its
  * quadratic part have no row in the model of the others; the weight of
  * the component, and the sign of a concave one, are taken away. What is
  * left is the accuracy of the linearizations, the edge
  * that the Solver of the component has to absorb, say by solving again
  * without the estimate, as MILPSolver does. */

 const auto lw = LwFiLmb1[ wFi ];
 if( ( ! f_lw1_model ) || ( ! ( lw > -INFshift ) ) ||
     ( ! ( cw( wFi ) > 0 ) ) || mod_outstanding() )
  return;

 if( f_convex )
  v_c05f[ wFi ]->set_value_estimate( lw / cw( wFi ) , Inf< double >() );
 else
  v_c05f[ wFi ]->set_value_estimate( - Inf< double >() , - lw / cw( wFi ) );

 }  // end( BundleSolver::SetupFiEstimate )

/*--------------------------------------------------------------------------*/

void BundleSolver::SetupFiLambda1( Index wFi )
{
 auto fwFi = v_c05f[ wFi ];

 // start by setting a "time cutoff" with the remaining total time - - - - - -
 //- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 // (never negative: a Solver may refuse it and keep its previous limit)
 if( MaxTime < INFshift )
  limit_time( *fwFi , std::max( MaxTime - get_elapsed_time() , 0.0 ) );

 // set the component-specific string parameters, if any - - - - - - - - - - -
 //- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 SetupFiStrPar( wFi );

 // give the estimate of the value, if any - - - - - - - - - - - - - - - - - -
 //- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 SetupFiEstimate( wFi );

 if( ! ( TrgtMng & 15 ) )  // if target management is not active
  return;                  // all done

 // compute upper and lower cutoffs and the accuracy - - - - - - - - - - - - -
 //- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 auto UpCutOff = INFshift;
 auto LwCutOff = -INFshift;

 // the share of component wFi of the error that the step tolerates for each
 // unit of decrease, the rest being for the master [see dblMPAcc]
 const auto bk = BetaK( wFi );
 const double share = bk * oracle_share();

 if( ( TrgtMng & 7 ) && ( vStar[ wFi ] < INFshift ) &&
     ( UpFiLmb1.back() > UpTrgt ) &&
     ( ( LwFiLmb1.back() < LwTrgt ) || ( ! f_insrtd ) ) ) {
  // finite upper and lower cutoffs can (and make sense to) be set only if the
  // upper and lower targets are finite (they either both are or none of them
  // are), which depends on the fact that v* = vStar.back() (and its "cousin"
  // Delta* = D_t( z* ) + Sigma*) is finite, which means that *all* non-easy
  // components have diagonal linearizations in their bundle
  //
  // note that this implies that vStar[ wFi ] (for this particular component)
  // must also be well-defined (< INF)
  //
  // if some component does not have any linearization yet, any "finite"
  // information about them is better than what we currently have, and hence
  // the cutoffs should be "as weak as they can be"
  //
  // also, the upper cutoff only makes sense to be set if the SS condition
  //
  //  \bar{f}_{tot}( x ) <= \bar{tau}  \equiv  UpFiLmb1.back() <= UpTrgt
  //
  // it is not satisfied already, i.e., if \bar{f}_{tot}( x ) > \bar{tau}
  // (note that this can never hold if \bar{tau} = +INF, due to the ">",
  // which ensures that the upper target is finite when the if() is entered).
  // indeed, the second part of the UpCutOff computation corresponds to the
  // following argument: we want the SS condition
  //
  //  \bar{f}_{tot}( x ) = \sum_i \bar{f}_i( x ) <= \bar{tau}
  //
  // to hold, which means
  //
  //  \bar{f}_k( x ) <= \bar{tau} - \sum_{i \neq k} i \bar{f}_i( x )
  //
  // but
  //
  //  \sum_{i \neq k} i \bar{f}_i( x ) = \bar{f}_{tot}( x ) - \bar{f}_k( x )
  //
  // and hence we will be content if
  //
  //  \bar{f}_k( x ) <= \bar{tau} - ( \bar{f}_{tot}( x ) - \bar{f}_k( x ) )
  //
  // this is of course conditional to the fact that the function value is
  // available, i.e., \bar{f}_{tot}( x ) < INF ==> \bar{f}_k( x ) < INF, but
  // it is also conditional to the fact that the SS condition does not hold
  // already. in fact, in the above condition \bar{f}_k( x ) on the left means
  // "after having computed the function value at x", whereas \bar{f}_k( x )
  // on the right means "the current value it has". if the SS condition
  //
  //  \bar{f}_{tot}( x ) <= \bar{tau}
  //
  // holds already when the method is called, then
  //
  //  \bar{f}_k( x ) <= \bar{tau} - ( \bar{f}_{tot}( x ) - \bar{f}_k( x ) )
  //
  // also holds with \bar{f}_k( x ) meaning "the current value it has" in
  // both places, and therefore *a fortiori* after that the function is
  // computed. thus, if the SS condition holds already, then there is no
  // reason to put a finite upper cutoff, since any value would do.
  //
  // of course the symmetric argument holds for the lower cutoff and the
  // NS condition
  //
  //  \underline{f}_{tot}( x ) >= \underline{tau}
  //
  // and note that if either one of the two conditions holds already, then
  // no cutoff (be it upper or lower) need be set, and neither does the
  // accuracy, because the fate of the step is already sealed whatever the
  // information that the oracle provides; but the NS also needs that
  // something is inserted in the bundle [see MP_changes()]: as long as
  // nothing is, its condition seals nothing

  const auto LwFiK = UpRifFi[ wFi ] + vStar[ wFi ];

  UpCutOff = LwFiK - m2 * bk * vStar.back();
  LwCutOff = LwFiK - std::abs( m1 ) * bk *
                     ( m1 > 0 ? VarValue( - DST - Sigma ) : vStar.back() );

  if( UpCutOff < LwCutOff )  // this should never happen, but account for
   LwCutOff = UpCutOff;      // numerical issues

  // note that here UpCutOff >= LwCutOff and the next step can only increase
  // UpCutOff and decrease LwCutOff, so the relationship will keep holding

  // note that UpFiLmb1.back() < INFshift ==> UpFiLmb1[ wFi ] < INFshift
  if( UpFiLmb1.back() < INFshift )
   UpCutOff = std::max( UpTrgt - ( UpFiLmb1.back() - UpFiLmb1[ wFi ] ) ,
                        UpCutOff );

  // note that LwFiLmb1.back() > -INFshift ==> LwFiLmb1[ wFi ] > -INFshift
  if( ( LwFiLmb1.back() > -INFshift ) && ( LwFiLmb1.back() < LwTrgt ) )
   LwCutOff = std::min( LwTrgt - ( LwFiLmb1.back() - LwFiLmb1[ wFi ] ) ,
                        LwCutOff );
  }

 // assign the cutoff values to the C05Function - - - - - - - - - - - - - - -
 // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

 if( ( ( TrgtMng & 1 ) && f_convex ) ||
     ( ( TrgtMng & 2 ) && ( ! f_convex ) ) ) {
  auto lt = f_convex ? LwCutOff : - UpCutOff;
  if( f_log && ( LogVerb > 3 ) )
   *f_log << " ~ lt = " << def << lt;
  fwFi->set_par( dblLwCutOff , lt / cw( wFi ) );
  }

 if( ( ( TrgtMng & 2 ) && f_convex ) ||
     ( ( TrgtMng & 1 ) && ( ! f_convex ) ) ) {
  auto ut = f_convex ? UpCutOff : - LwCutOff;
  if( f_log && ( LogVerb > 3 ) )
   *f_log << " ~ ut = " << def << ut;
  fwFi->set_par( dblUpCutOff , ut / cw( wFi ) );
  }

 if( TrgtMng & 12 ) {
  double EpsCurr = 100;  // 1e+2 relative error is "a finite INF"

 // set EpsCurr to the difference between upper and lower cutoffs if they
 // are finite, and leave it to "INF" == "anything goes" otherwise
  if( ( TrgtMng & 4 ) &&
      ( UpCutOff < INFshift ) && ( LwCutOff > -INFshift ) )
   EpsCurr = ( UpCutOff - LwCutOff ) /
                           std::max( 1.0 , std::abs( UpRifFi[ wFi ] ) );

  // set EpsCurr to the share of the error that the current achieved accuracy
  // Delta*, as computed via tStar, tolerates if this is larger than the one
  // before (or no value has been set before); it is scaled to t, which is
  // that of the step
  const double scl = share * t_ratio() /
                     std::max( 1.0 , std::abs( UpRifFi[ wFi ] ) );
  if( TrgtMng & 8 ) {
   // with no value at the centre there is no accuracy to speak of
   const double epsU = UpFiLmb.back() < INFshift ?
                       std::min( scl * ( DSTS + Sigma ) , 100.0 ) : 1.0;
   if( ( EpsCurr < epsU ) || ( EpsCurr == 100 ) )
    EpsCurr = epsU;
   }

  // EpsCurr never needs be smaller than what it is when Delta* is the
  // required accuracy for the overall computation
  if( const double err = max_error() ; err < INFshift )
   EpsCurr = std::max( EpsCurr , scl * err );
  EpsCurr = std::max( EpsCurr , kMinMPAcc );

  if( f_log && ( LogVerb > 3 ) )
   *f_log << " ~ eps = " << shrt << EpsCurr;
  fwFi->set_par( dblRelAcc , EpsCurr );
  }

 }  // end( BundleSolver::SetupFiLambda1 )

/*--------------------------------------------------------------------------*/

void BundleSolver::SetupFiLambda( Index wFi )
{
 auto fwFi = v_c05f[ wFi ];

 // start by setting a "time cutoff" with the remaining total time - - - - - -
 //- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 // (never negative: a Solver may refuse it and keep its previous limit)
 if( MaxTime < INFshift )
  limit_time( *fwFi , std::max( MaxTime - get_elapsed_time() , 0.0 ) );

 // set the component-specific string parameters, if any - - - - - - - - - - -
 //- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 SetupFiStrPar( wFi );

 // give the estimate of the value, if any - - - - - - - - - - - - - - - - - -
 //- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 SetupFiEstimate( wFi );

 if( ! ( TrgtMng & 15 ) )  // if target management is not active
  return;                  // all done

 // a component whose value at the centre is not known, computed there by
 // bit 2 of intFrcLstSS, has the accuracy of the method and no cutoff:
 // its target accuracy is infinite, and with bit 3 of intRstAlg its lower
 // estimate may still be finite [see reevaluate_centre()]
 if( f_reeval && ( UpFiLmb[ wFi ] == INFshift ) ) {
  if( TrgtMng & 3 ) {
   fwFi->set_par( dblLwCutOff , -INFshift );
   fwFi->set_par( dblUpCutOff , INFshift );
   }
  if( TrgtMng & 12 )
   fwFi->set_par( dblRelAcc , RelAcc );
  return;
  }

 // compute upper and lower cutoffs and the accuracy- - - - - - - - - - - - -
 // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 // this is just to recompute an already computed value, hence getting back
 // what one already had is OK

 double UpCutOff = UpFiLmb1[ wFi ];
 double LwCutOff = LwFiLmb1[ wFi ];

 double EpsCurr = ( UpCutOff - LwCutOff ) /
                                std::max( 1.0 , std::abs( UpRifFi[ wFi ] ) );

 // assign the cutoff values to the C05Function - - - - - - - - - - - - - - -
 // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

 if( f_convex ) {
  if( TrgtMng & 1 )
   fwFi->set_par( dblLwCutOff , LwCutOff / cw( wFi ) );

  if( TrgtMng & 2 )
   fwFi->set_par( dblUpCutOff , UpCutOff / cw( wFi ) );
  }
 else {
  if( TrgtMng & 1 )
   fwFi->set_par( dblUpCutOff , - LwCutOff / cw( wFi ) );

  if( TrgtMng & 2 )
   fwFi->set_par( dblLwCutOff , - UpCutOff / cw( wFi ) );
  }

 if( TrgtMng & 12 )
  fwFi->set_par( dblRelAcc , EpsCurr );

 }  // end( BundleSolver::SetupFiLambda )

/*--------------------------------------------------------------------------*/

bool BundleSolver::GetGi( Index wFi )
{
 bool insrtd = false;  // keep track if anything new at all was inserted
 auto fwFi = v_c05f[ wFi ];

 // with intXtrOnNS, more than BPar4 items only after a null step
 const Index nFtch = ( XtrOnNS && ( ! LastNS ) ) ? BPar4 : aBP3;

 for( Index Ftchd = 0 ; Ftchd < nFtch ; ++Ftchd ) {
  bool diagonal = true;
  bool HasLinearization;

  // when Fi at Lambda1 is *not* finite the sub-problem either is unbounded
  // (its solver has produced a recession direction rather than a primal
  // solution, signaled by UpFiLmb1 == -INFshift in convex-min convention
  // or +INFshift in the not-yet-computed flavour) or has not been touched
  // yet; in both cases we look for a vertical (feasibility) linearization
  // first and only fall back to a diagonal one if no ray is available
  const bool prefer_vertical = ( UpFiLmb1[ wFi ] == INFshift ) ||
                               ( UpFiLmb1[ wFi ] == -INFshift );
  if( ! Ftchd ) {  // first look for a constraint then for a sub-gradient
   if( prefer_vertical ) {
    HasLinearization = fwFi->has_linearization( diagonal = false );
    if( ! HasLinearization )
     HasLinearization = fwFi->has_linearization( diagonal = true );
    }
   else
    HasLinearization = fwFi->has_linearization( diagonal );
   }
  else {
   if( prefer_vertical ) {
    HasLinearization = fwFi->compute_new_linearization( diagonal = false );
    if( ! HasLinearization )
     HasLinearization = fwFi->compute_new_linearization( diagonal = true );
    }
   else
    HasLinearization = fwFi->compute_new_linearization( diagonal );
   }

  if( ! HasLinearization )  // no new linearization of either type available
   break;                   // nothing else to do

  /* A vertical linearization does change the Master Problem, but only if it
   * ends up in it: when the oracle hands back one that is already in the
   * bundle and is no stronger than the copy, nothing changes, and claiming
   * otherwise disables the noise-reduction test below, so the same point is
   * proposed, answered with the same cut and proposed again forever. The
   * flag is therefore set where the row is actually inserted or replaced. */

  // check if aggregation has to be performed - - - - - - - - - - - - - - - -
  // doing this now could occasionally result in useless aggregations, but it
  // is necessary due to limitations in the MPSolver interface (there can be
  // only one "un-named item being inserted", so inserting Z[ wFi ] while
  // inserting the new item is complicated

  auto wh = BStrategy( wFi );

  // local buffer for the new linearization coefficients
  //
  // in sparse Lambda mode v_c05f[ wFi ] writes only its own loc_NV
  // active-var coefficients into G1k[ 0 .. loc_NV - 1 ]; the master will
  // read them through the v_local2global[ wFi ] map. In dense mode loc_NV
  // == NumVar and the map is empty.

  const Index loc_NV = f_sparse_lambda ? fwFi->get_num_active_var() : NumVar;
  std::vector< double > G1k_buf( loc_NV , 0.0 );
  double * G1k = G1k_buf.data();

  // fetch the item from the Oracle - - - - - - - - - - - - - - - - - - - - -

  lin_coeffs( wFi , G1k );
  if( ! f_convex )
   chgsign( G1k , loc_NV );

  auto Alfa1k = rs( cw( wFi ) * fwFi->get_linearization_constant() );

  // The master receives the raw cut constant (no promotion to a Lambda-
  // dependent linearization error): each cut is shipped as ( g , alpha_raw )
  // and the master keeps that form. The translation to the linearization-
  // error form needed by the bundle stop test is done internally by
  // MasterProblemBlock::get_aggregated_alpha using the cached F_k( x_bar )
  // installed via set_reference. Alfa1k_for_master is therefore the
  // un-promoted alpha_raw (already in convex-min sign via rs()), while the
  // local Alfa1k is overwritten further below as the linearization error
  // in Lambda1, a separate form used by the heuristic accumulators Alfa1,
  // eps, ScPr1
  auto Alfa1k_for_master = Alfa1k;

  // eps is only meaningful in the diagonal branch below, where it gets
  // set to the linearization error in Lambda1 of the new subgradient.
  // The vertical-constraint branch does not touch it, and the only
  // downstream reader (the LogVerb > 2 log block) gates the access
  // behind the same diagonal flag, so eps would be safe even
  // uninitialised; default-initialise it to 0 to silence the static
  // analyser warning and keep the variable harmless if a future change
  // ever lifts the diagonal gate.
  double eps = 0;

  // the linearization error in Lambda of the new subgradient, which Alfa1
  // sums over the representative ones
  double AlfaRep = 0;

  // compute ScPr1k and Alfa1k- - - - - - - - - - - - - - - - - - - - - - - -

  Index cp = InINF;
  double ScPr1k;
  bool is_rep = diagonal && ( ! Ftchd ) && ( ! CurrNrEvls[ wFi ] );
  // if it is the first subgradient of the first call to GetGi() for this
  // component, it may be the "representative subgradient"

  if( diagonal ) {  // it is a subgradient
   // compute the lower bound in Lambda provided by the subgradient
   double FikLmb;
   if( f_sparse_lambda ) {
    FikLmb = Alfa1k;
    const auto & m = v_local2global[ wFi ];
    for( Index li = 0 ; li < loc_NV ; ++li )
     FikLmb += Lambda[ m[ li ] ] * G1k[ li ];
    }
   else
    FikLmb = Alfa1k + std::inner_product( Lambda.begin() , Lambda.end() ,
                                          G1k , double( 0 ) );

   // try to update LwFiLmb[ wFi ] (and possibly LwFiLambd.back())
   // note that, even if this suceeds and therefore increases LwFiLmb[ wFi ]
   // (and possibly LwFiLambd.back(), which would be a "rather big" increase
   // from -INF to something finite), as the theory requires the lower target
   // is *not* changed
   update_LwFiLambd( wFi , FikLmb );
   AlfaRep = UpRifFi[ wFi ] - FikLmb;

   // compute the linearization error in Lambda1
   if( f_sparse_lambda ) {
    double ip = 0;
    const auto & m = v_local2global[ wFi ];
    for( Index li = 0 ; li < loc_NV ; ++li )
     ip += Lambda1[ m[ li ] ] * G1k[ li ];
    Alfa1k = UpFiLmb1[ wFi ] - Alfa1k - ip;
    }
   else
    Alfa1k = UpFiLmb1[ wFi ] - Alfa1k -
     std::inner_product( Lambda1.begin() , Lambda1.end() , G1k ,
                         double( 0 ) );

   // this is the eps so that G1 is an eps-subgradient in Lambda1
   eps = Alfa1k;

   // (g, alpha) is built locally and pushed directly into
   // MasterPB->add_cut, so no in-place rewrite is needed; duplicate
   // detection is delegated to MasterPB further below
   if( f_sparse_lambda ) {
    ScPr1k = 0;
    const auto & m = v_local2global[ wFi ];
    for( Index li = 0 ; li < loc_NV ; ++li )
     ScPr1k += ( Lambda1[ m[ li ] ] - Lambda[ m[ li ] ] ) * G1k[ li ];
    }
   else {
    ScPr1k = 0;
    for( Index i = 0 ; i < NumVar ; ++i )
     ScPr1k += ( Lambda1[ i ] - Lambda[ i ] ) * G1k[ i ];
    }

   #if CHECK_BAD_F & 2
    // if so required, check for "very negative Alfa1" and print a warning on
    // std::cerr if it is found; however, avoid the check if the true function
    // value of component wFi in Lambda has not been ever computed yet (or has
    // became invalid), as testified by the fact that UpRifFi[ wFi ] (which is
    // always finite) is different from UpFiLmb[ wFi ] (which is set to +INF
    // when unknown), since in this case a negative Alfa1 does not signify
    // that anything untowards has been done by the oracle
    if( UpRifFi[ wFi ] == UpFiLmb[ wFi ] ) {
     auto rel_error = ( Alfa1k / std::max( std::abs( UpFiLmb1[ wFi ] ) , 1.0 )
                        );
     if( rel_error < - CHECK_BAD_F_EPS )
      std::cerr << std::endl << "Warning[ " << SCalls << ", " << ParIter
                << ", " << wFi << " ]: Alfa1 = " << rel_error << std::endl;
     }
   #endif
   }
  else {             // it is a (vertical) constraint
   // the standard form of constraints in the master problem is
   //
   //       [ v / 0 ] >= g d - \alpha
   //
   // while the diagonal linearizations are
   //
   //       ( 1 , - g ) ( v , x ) >= \alpha
   //
   // The master receives the physical row pair (g, alpha) for both diagonal
   // and vertical linearizations; MasterProblemBlock converts it to the
   // active primal/dual storage convention. Keep the local sign used by the
   // old heuristic accumulators, but do not pre-convert the master copy.
   Alfa1k = - Alfa1k;
   Alfa1k_for_master = rs( cw( wFi ) * fwFi->get_linearization_constant() );
   if( f_sparse_lambda ) {
    ScPr1k = 0;
    const auto & m = v_local2global[ wFi ];
    for( Index li = 0 ; li < loc_NV ; ++li )
     ScPr1k += ( Lambda1[ m[ li ] ] - Lambda[ m[ li ] ] ) * G1k[ li ];
    }
   else {
    ScPr1k = 0;
    for( Index i = 0 ; i < NumVar ; ++i )
     ScPr1k += ( Lambda1[ i ] - Lambda[ i ] ) * G1k[ i ];
    }
   }

  // helper: a physical copy of G1k as the master takes it [see master_cut()].
  // MasterProblemBlock owns the conversion from this physical cut convention
  // to the active primal/dual storage convention.
  auto make_master_g1 = [ & ]() -> std::vector< double > {
   return( master_cut( wFi , G1k , loc_NV ) );
   };

  // helper: accumulate G1k into the representative-subgradient sum G1,
  // scattering through v_local2global[ wFi ] when in sparse mode.
  auto accumulate_G1 = [ & ]() {
   if( f_sparse_lambda ) {
    const auto & m = v_local2global[ wFi ];
    for( Index li = 0 ; li < loc_NV ; ++li )
     G1[ m[ li ] ] += G1k[ li ];
    }
   else
    vect_sum( G1 , G1k );
   };

  auto master_g = make_master_g1();
  if( MasterPB ) {
   const int identical =
    MasterPB->find_identical_cut( hard_k( wFi ) , master_g , ! diagonal );
   if( identical >= 0 )
    cp = Index( identical );
   }

  Index gpp = InINF;  // position in the global pool where to put it

  if( f_log && ( LogVerb > 2 ) ) {
   *f_log << std::endl << "            New " << shrt;
   if( diagonal ) {
    if( eps >= std::max( std::abs( UpRifFi[ wFi ] ) , double( 1 ) )
               * RelAcc / 10 )
     *f_log << "eps-subgradient with eps = " << eps;
    else
     *f_log << "subgradient";
    *f_log << " for Fi[ " << wFi << " ] ~ Alfa1 = " << Alfa1k_for_master
           << " ~ gd = " << rs( ScPr1k );
    }
   else
    // note: we don't print wh here because it has not been finalized yet
    // (BStrategy() may have returned InINF, the actual slot is decided
    // later by FindAPlace()); the "stored in <wh> (<gpp>)" log line below
    // shows the real slot
    *f_log << "constraint for Fi[ " << wFi << " ] ~ rhs = " << Alfa1k;
   }

  bool to_insert = true;  // if it has to be inserted

  if( cp < InINF ) {  // the item is a copy - - - - - - - - - - - - - - - - -
   BLOG( 2 , " is copy of " << cp << " (" << ItemVcblr[ cp ].second << ")" );

   wh = cp;  // we have it already

   const auto OldA1k = read_alpha_global( cp );
   const auto NewA1k =
    MasterPB->get_stored_constant( hard_k( wFi ) , master_g ,
                                   Alfa1k_for_master , ! diagonal );

   assert( ( ItemVcblr[ cp ].first == wFi ) &&
           ( ItemVcblr[ cp ].second < vBPar2[ wFi ] ) &&
           ( InvItemVcblr[ wFi ][ ItemVcblr[ cp ].second ] == cp ) );

   const auto AlfaTol = std::max( std::abs( NewA1k ) , double( 1 ) )
                        * RelAcc / 10;
   if( MasterPB->is_stronger_constant( hard_k( wFi ) , OldA1k , NewA1k ,
                                       AlfaTol ) ) {
    // replace the original when the copy is substantially stronger; the
    // direction of the comparison depends on the PolyhedralFunction sense

    BLOG( 2 , " with stronger Alfa" );

    gpp = ItemVcblr[ cp ].second;
    if( pool_mode() < 3 ) {
     // BundleSolver does not immediately replace the copy unless necessary,
     // but clearly if one linearization in the global pool has to be
     // sacrificed, it'll be the copy
     auto ngpp = find_place_in_global_pool( wFi );
     if( ngpp < InINF ) {       // a free place has been found
      // although the old linearization is kept, it is removed from the
      // bundle: the position cp is now associated with ngpp, which
      // means that position gpp is now free
      remove_from_global_pool( wFi , gpp , false );
      gpp = ngpp;                      // store the copy there
      BLOG( 2 , " (" << gpp << ")" );  // print the chosen place
      }
     }

    // if it is the "representative subgradient", add its contribution to
    // the required ones of Alfa1, ScPr1 and G1 (if any); do this before
    // the call to modify_cut() because the state of the G1k memory after
    // the call is unclear
    if( is_rep ) {
     whisG1[ wFi ] = cp;
     if( NeedsAlfa1() )
      Alfa1 += AlfaRep;
     if( NeedsScPr1() )
      ScPr1 += ScPr1k;
     if( NeedsG1() )
      accumulate_G1();
     }

    if( MasterPB ) {
     // replace the cut at global bundle slot cp of HardCmps[ wFi ]
     // with the new ( G1k , Alfa1k ) pair
     MasterPB->modify_cut( hard_k( wFi ) , int( cp ) ,
                           std::move( master_g ) , Alfa1k_for_master );
     }

    if( ! diagonal )   // a vertical row of the master has changed
     MPchgs = 2;
    // note that the number of items of component wFi in the master problem
    // is unchanged
    }
   else                 // the item is a copy, not better than the original
    to_insert = false;  // do nothing
   }
  else {           // the item is not a copy- - - - - - - - - - - - - - - - -
   // insert the item, if there is space

   // the bundle of the component is full [see get_vertical_stats()]
   if( NrItems[ wFi ] >= vBPar2[ wFi ] ) {
    ++f_vrt.full;
    if( ( wFi < f_vrt_full.size() ) && ( ! f_vrt_full[ wFi ] ) ) {
     f_vrt_full[ wFi ] = 1;
     ++f_vrt.full_cmps;
     }
    }

   // the hash of a new vertical item, which may be one that has gone
   const std::size_t vhash = ( ( ! diagonal ) && f_log && ( LogVerb >= 1 ) )
                             ? vertical_hash( wFi , G1k , loc_NV ) : 0;

   if( wh == InINF ) {  // the position has not been selected in BStrategy()
    if( NrItems[ wFi ] >= vBPar2[ wFi ] ) {
     // BStrategy() found nothing to remove although component wFi has
     // used up its share of the bundle, i.e., no item of it can be removed
     // nor aggregated this round: a free spot elsewhere in the bundle would
     // take the component beyond its global pool. This is an error only
     // for the first item, the others being taken only if there is room
     if( ! Ftchd ) {
      BLOG( 1 , std::endl << " ERROR: no space in the bundle for Fi[ "
	    << wFi << " ]" << std::endl );
      Result = kError;  // signal an error to end the outer Fi-cycle
      }
     else
      BLOG( 1 , std::endl << " WARNING: no space in the bundle for Fi[ "
	    << wFi << " ]" << std::endl );
     break;             // the cycle ends
     }

    wh = FindAPlace( wFi );  // find a free spot in the bundle
    }

   if( wh == InINF ) {  // no space found ...
    if( ! Ftchd ) {     // ... and this was the first item
     BLOG( 1 , std::endl << " ERROR: No space in the bundle" << std::endl );
     Result = kError;   // signal an error to end the outer Fi-cycle
     }
    else
     BLOG( 1 , std::endl << " WARNING: No space in the bundle" << std::endl );
    break;              // the cycle ends
    }

   if( ItemVcblr[ wh ].second < vBPar2[ wFi ] ) {
    // the place is occupied already: this happens if the bundle was full
    // (and, possibly aggregation has been performed for safety)
    vertical_gone( wh , eVrtFreed );
    remove_cut_global( wh );  // the old item has to be removed first
    if( whisZ[ wFi ] == wh ) {  // it was the aggregate: it is no longer
     whisZ[ wFi ] = InINF;
     Zvalid[ wFi ] = false;
     }
    }
   else {                   // the place is unoccupied
    ++NrItems[ wFi ];       // one more item in the bundle (otherwise the
    ++NrItems[ NrFi ];      // number remains the same as one is replaced)
    }

   // if it is the "representative subgradient", add its contribution to
   // the required ones of Alfa1, ScPr1 and G1 (if any); do this before
   // the call to add_cut() because the state of the G1k memory after
   // the call is unclear
   if( is_rep ) {
    whisG1[ wFi ] = wh;
    if( NeedsAlfa1() )
     Alfa1 += AlfaRep;
    if( NeedsScPr1() )
     ScPr1 += ScPr1k;
    if( NeedsG1() )
     accumulate_G1();
    }

   // ( G1k , Alfa1k_for_master ) is the cut at slot wh of HardCmps[ wFi ]
   if( MasterPB )
    MasterPB->add_cut( hard_k( wFi ) , int( wh ) , std::move( master_g ) ,
                       Alfa1k_for_master , ! diagonal );

   // now find a position in the global pool of component wFi where to store
   // the new linearization
   gpp = find_place_in_global_pool( wFi );

   if( gpp == InINF ) {     // there is none
    // this means that not only the global pool is full, but also the bundle
    // is full: one can therefore put it in the very place of the item it
    // replaces, which must be an item of the same component because
    // BStrategy() ensures this
    assert( ItemVcblr[ wh ].first == wFi );
    gpp = ItemVcblr[ wh ].second;
    assert( gpp < vBPar2.back() );
    }

   BLOG( 2 , " stored in " << wh << " (" << gpp << ")"  );

   // a new item [see get_vertical_stats()]
   ++f_vrt.rows;
   ++f_vrt_it_rows;
   if( ! diagonal ) {
    ++f_vrt.generated;
    ++f_vrt_it_vert;
    // each item gone is matched by one new item at most
    if( const auto it = f_vrt_gone.find( vhash ) ;
        vhash && ( it != f_vrt_gone.end() ) && ( it->second > 0 ) ) {
     --it->second;
     ++f_vrt.regenerated;
     }
    }
   if( f_log && ( LogVerb >= 1 ) ) {
    if( f_vrt_hash.size() <= wh )
     f_vrt_hash.resize( wh + 1 , 0 );
    f_vrt_hash[ wh ] = vhash;
    }
   }

  // if something was inserted, bookkeeping is needed - - - - - - - - - - - -

  if( to_insert ) {
   inhibit_Modification( true );
   v_c05f[ wFi ]->store_linearization( gpp );
   inhibit_Modification( false );
   pool_changed( wFi , gpp );

   insrtd = true;
   add_to_global_pool( wFi , gpp , wh );

   // by default a vertical is dealt with as a diagonal: it is not touched
   // again this round, it is removed once it has been out of base for long
   // enough and, when there is no room left, it may be freed: in base, its
   // multiplier enters the aggregate only if no diagonal item of its
   // component is in base, and is lost otherwise [see BStrategy()]. With
   // intVrtMng 2 it is kept forever, which does not guarantee termination
   // anyway, the feasible region needing not be a polyhedron, and with a
   // finite bundle may leave no room at all
   OOBase[ wh ] = ( ( ! diagonal ) && ( VrtMng == 2 ) ) ? - Inf< SIndex >()
                                                        : -1;
   Xtra[ wh ] = ( Ftchd > 0 );
   if( ! diagonal )     // a new vertical row: the MP is bound to change
    MPchgs = 2;
   }

  #if CHECK_DS & 1
   CheckBundle();
  #endif

  }  // end( items-collecting loop )- - - - - - - - - - - - - - - - - - - - -

 // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

 return( insrtd );  // returns true if at least one item was inserted

 }  // end( BundleSolver::GetGi )

/*--------------------------------------------------------------------------*/

bool BundleSolver::noise_reduction( void )
{
 // with the "global memory", within a sequence of null steps the values of t
 // set by noise reduction grow geometrically, whatever decreases of t happen
 // in between, so only finitely many noise reductions can happen before the
 // maximum is reached: this is rule (4.ii) of the generalized bundle theory
 // (finitely many increases of t in a sequence of null steps), which a plain
 // t *= mxIncr would not ensure when decreases interleave with it
 if( std::max( t , NRtMax ) >= tMaior )
  return( false );

 t = std::min( std::max( t , NRtMax ) * mxIncr , tMaior );
 NRtMax = t;
 tHasChgd = true;
 return( true );

 }  // end( BundleSolver::noise_reduction )

/*--------------------------------------------------------------------------*/

void BundleSolver::GotoLambda1( void )
{
 f_level_recoveries = 0;
 f_mp_fail_its = 0;  // a serious step: the master failures start over
 f_mp_null_its = 0;  // and so do the null steps after them
 f_vrt_moved = true;  // and so does the run of iterations without a move
 f_vrt_run = f_vrt_run_rows = f_vrt_run_vert = 0;

 // do the move - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 // Lambda = Lambda1 and all associated data structures

 Lambda.swap( Lambda1 );
 UpFiLmb.swap( UpFiLmb1 );
 if( f_eval_at )  // the point evaluated last changes vector with them
  f_eval_at = 3 - f_eval_at;
 NRtMax = 0;  // the memory of the noise reduction spans a sequence of NS
 LwFiLmb.swap( LwFiLmb1 );
 f_lw_model = f_lw1_model;
 UpRifFi = UpFiLmb;
 RifeqFi = true;
 UpFiLmbdef = UpFiLmb1def;
 LwFiLmbdef = LwFiLmb1def;
 Fi0Lmb = Fi0Lmb1;
 f_lc_lmb_ok = f_lc_lmb1_ok;

 // the master problem gets the new stability centre, and the values there,
 // together with t right before it is solved again [see FormD_once()]; the
 // method for integer Variable changes the master by itself, hence at once
 f_ref_due = true;
 if( ! f_int_var.empty() )
  set_master_reference();

 }  // end( BundleSolver::GotoLambda1 )

/*--------------------------------------------------------------------------*/

void BundleSolver::GotoLambda( void )
{
 UpRifFi = UpFiLmb;        // set UpFiLmb as the reference values
 RifeqFi = true;

 // the master gets them as at a serious step [see GotoLambda1()]
 f_ref_due = true;
 if( ! f_int_var.empty() )
  set_master_reference();

 }  // end( BundleSolver::GotoLambda )

/*--------------------------------------------------------------------------*/

void BundleSolver::set_master_reference( bool with_t )
{
 f_ref_due = false;
 if( ! MasterPB )
  return;

 // set_reference() moves x_bar and shifts the stored constant of every row
 // to the new reference, i.e., by F_k( x_bar_new ) - F_k( x_bar_old ) and,
 // in the displacement form, by g_i ( x_bar_new - x_bar_old ) [see
 // MasterProblemBlock::set_reference()]
 std::vector< double > F_hard;
 F_hard.reserve( NrFi );
 for( Index k = 0 ; k < NrFi ; ++k )
  if( ! ( NrEasy && IsEasy[ k ] ) )
   F_hard.push_back( UpRifFi[ k ] );

 if( with_t && tHasChgd ) {
  MasterPB->set_reference( Lambda , F_hard , t );
  tHasChgd = false;
  }
 else
  MasterPB->set_reference( Lambda , F_hard );

 #if CHECK_DS & 4
  CheckAlpha();
 #endif
 #if CHECK_DS & 8
  CheckLBs();
 #endif

 }  // end( BundleSolver::set_master_reference )

/*--------------------------------------------------------------------------*/

void BundleSolver::ResetAlfa( Index k )
{
 // size the Alfa buffer to the global upper bound on names; the
 // slot-indexed MasterPB does not expose a per-cmp MaxName separately
 std::vector< VarValue > Alfa( Index( vBPar2.back() ) );
 if( k == NrFi ) {  // all components need be reset
  for( Index i = 0 ; i < get_max_name() ; ++i )
   if( is_bundle_item( i ) ) {
    auto kk = ItemVcblr[ i ].first;
    auto nm = ItemVcblr[ i ].second;
    auto Ai = rs( cw( kk ) * v_c05f[ kk ]->get_linearization_constant( nm ) );
    #ifndef NDEBUG
     if( std::isnan( Ai ) )  // linearization no longer valid
      throw( std::logic_error(
                 "BundleSolver::ResetAlfa: "
                 "inconsistent ItemVcblr" ) );
    #endif

    // MasterPB owns the raw -> linearization-error translation ( b = F_k -
    // alpha + g . x_bar, using the cut's stored g ), so feed it the RAW
    // constant, not the pre-translated lin-error: passing the lin-error here
    // would make modify_alpha translate a second time. This holds for a
    // vertical cut as well: the sense of the master, which is what orients
    // its constant, is applied by get_stored_constant() and by it alone,
    // so pre-flipping the sign here would apply it twice.
    Alfa[ i ] = Ai;
    }
  }
 else {             // only that specific component need be reset
  for( Index i = 0 ; i < MaxItem[ k ] ; ++i )
   if( InvItemVcblr[ k ][ i ] < vBPar2.back() ) {
    auto Ai = rs( cw( k ) * v_c05f[ k ]->get_linearization_constant( i ) );

    #ifndef NDEBUG
     if( std::isnan( Ai ) )  // linearization no longer valid
      throw( std::logic_error(
                 "BundleSolver::ResetAlfa: "
                 "inconsistent ItemVcblr" ) );
    #endif

    // feed MasterPB the RAW constant, vertical cuts included: it owns the
    // raw -> lin-error translation and the sense of the master [see above]
    Alfa[ InvItemVcblr[ k ][ i ] ] = Ai;
   }
  }

 if( MasterPB ) {
  if( k == NrFi ) {
   // global reset: every hard component
   for( Index kk = 0 ; kk < NrFi ; ++kk )
    if( ! ( NrEasy && IsEasy[ kk ] ) )
     MasterPB->set_alphas_bulk( hard_k( kk ) , Alfa );
   }
  else
   MasterPB->set_alphas_bulk( hard_k( k ) , Alfa );
  }

 }  // end( BundleSolver::ResetAlfa )

/*--------------------------------------------------------------------------*/

void BundleSolver::SimpleBStrat( void )
{
 // with the trust region the MP picks a vertex of the box the vertical
 // linearizations leave rather than the point closest to the centre: those
 // out of base may well be the ones that bring it there again, and deleting
 // them may make it cycle without ever reaching the domain (as long as no
 // point of it is known the bundle has nothing else), hence they are kept,
 // as with no stabilization, where the MP picks such a vertex as well, and
 // with any stabilization if intVrtMng says so
 const bool keep_vertical = keeps_vertical();

 // with no stabilization, nor a finite trust region, nothing but the new
 // linearizations changes the MP, whose value may well not rise for many
 // iterations, say because it is that of a lower bound: it has many optimal
 // solutions, and those out of base are what prevents it from giving again
 // the ones already cut away. Hence, what has left the base since the value
 // last rose is kept: as it never decreases, that happens finitely many
 // times, and if the linearizations are finitely many so are the iterations
 // in between
 const Index flat = trust_region_radius() < INFshift ? 0 : f_model_flat;

 auto deletable = [ this , keep_vertical , flat ]( Index i ) {
  const Index life = ( XtrLife > 0 ) && Xtra[ i ] ? XtrLife : BPar1;
  return( ( OOBase[ i ] < Inf< SIndex >() ) &&
          ( OOBase[ i ] > SIndex( std::max( life , flat ) ) ) &&
          ( ( ! keep_vertical ) || is_subgradient_global( i ) ) );
  };

 // the cuts leave the master all at once, after the loop
 f_defer_cuts = ( MasterPB != nullptr );
 if( pool_mode() == 3 ) {  // "eager" deletion
  std::vector< Subset > tbdltd( NrFi );
  for( Index i = 0 ; i < get_max_name() ; ++i )
   if( deletable( i ) ) {
    tbdltd[ ItemVcblr[ i ].first ].push_back( ItemVcblr[ i ].second );
    Delete( i );
    }
  if( f_defer_cuts )
   remove_deferred_cuts();

  inhibit_Modification( true );
  for( Index k = 0 ; k < NrFi ; ++k )
   if( ! tbdltd[ k ].empty() ) {
    for( auto i : tbdltd[ k ] )
     pool_changed( k , i );
    v_c05f[ k ]->delete_linearizations( std::move( tbdltd[ k ] ) , false );
    }
  inhibit_Modification( false );
  }
 else {  // "lazy" deletion
  for( Index i = 0 ; i < get_max_name() ; ++i )
   if( deletable( i ) )
    Delete( i );
  if( f_defer_cuts )
   remove_deferred_cuts();
  }

 #if CHECK_DS & 1
  CheckBundle();
 #endif

 }  // end( BundleSolver::SimpleBStrat )

/*--------------------------------------------------------------------------*/

std::size_t BundleSolver::vertical_hash( Index k , const VarValue * g ,
                                         Index n ) const
{
 // FNV-1a on the bytes of the coefficients, with - 0 taken as 0 so that
 // the items equal element-wise have the same hash; byte by byte, as the
 // product only carries a bit upwards, and on whole words the sign of a
 // coefficient would reach the top bit of the hash alone
 std::uint64_t h = 14695981039346656037ULL ^ std::uint64_t( k );
 for( Index j = 0 ; j < n ; ++j ) {
  const double v = ( g[ j ] == 0 ) ? 0.0 : double( g[ j ] );
  unsigned char b[ sizeof( v ) ];
  std::memcpy( b , & v , sizeof( v ) );
  for( const auto c : b )
   h = ( h ^ c ) * 1099511628211ULL;
  }
 return( std::size_t( h ) );
 }

/*--------------------------------------------------------------------------*/

std::size_t BundleSolver::vertical_hash( Index k , Index i )
{
 // the coefficients as GetGi() reads those of a new item
 const Index n = f_sparse_lambda ? v_c05f[ k ]->get_num_active_var()
                                 : NumVar;
 std::vector< VarValue > g( n );
 lin_coeffs( k , g.data() , Range( 0 , n ) , i );
 if( ! f_convex )
  chgsign( g.data() , n );
 return( vertical_hash( k , g.data() , n ) );
 }

/*--------------------------------------------------------------------------*/

void BundleSolver::vertical_gone( Index i , vertical_exit how )
{
 if( ( ! MasterPB ) || ( i >= ItemVcblr.size() ) ||
     ( ItemVcblr[ i ].second == InINF ) || is_subgradient_global( i ) )
  return;

 switch( how ) {
  case( eVrtRemoved ): ++f_vrt.removed; break;
  case( eVrtFreed ):   ++f_vrt.freed;   break;
  case( eVrtDeleted ): ++f_vrt.deleted; break;
  case( eVrtFolded ):  break;  // counted with its aggregate
  }

 // the hash recorded when i has entered the bundle, as the linearization
 // may be no longer in the global pool
 if( i < f_vrt_hash.size() ) {
  if( f_log && ( LogVerb >= 1 ) && f_vrt_hash[ i ] )
   ++f_vrt_gone[ f_vrt_hash[ i ] ];
  f_vrt_hash[ i ] = 0;
  }
 }

/*--------------------------------------------------------------------------*/

void BundleSolver::close_vertical_iteration( void )
{
 if( ParIter == f_vrt_iter ) {  // no iteration since the last time
  f_vrt_moved = false;
  return;
  }
 f_vrt_iter = ParIter;

 if( ! f_vrt_moved ) {  // one more iteration without a move
  ++f_vrt_run;
  f_vrt_run_rows += f_vrt_it_rows;
  f_vrt_run_vert += f_vrt_it_vert;
  if( f_vrt_run > f_vrt.ns_run ) {
   f_vrt.ns_run = f_vrt_run;
   f_vrt.ns_run_rows = f_vrt_run_rows;
   f_vrt.ns_run_vert = f_vrt_run_vert;
   }
  }
 f_vrt_moved = false;
 f_vrt_it_rows = f_vrt_it_vert = 0;

 if( MasterPB && ( ! vBPar2.empty() ) && ( vBPar2.back() > 0 ) )
  f_vrt.max_share = std::max( f_vrt.max_share ,
                              double( MasterPB->get_vertical_count() ) /
                              double( vBPar2.back() ) );
 }

/*--------------------------------------------------------------------------*/

double BundleSolver::BetaK( Index wFi )
{
 if( f_beta_den <= 0 )
  return( 1.0 / double( NrFi - NrEasy ) );

 // the gamma_k of compute_BetaK_den()
 double g = std::abs( vStar[ wFi ] ) / ( std::abs( UpRifFi[ wFi ] ) + 1 );
 if( ( TrgtMng >> 5 ) == 2 )
  g *= incr_cost( wFi );
 return( g / f_beta_den );
 }

/*--------------------------------------------------------------------------*/

void BundleSolver::compute_BetaK_den( void )
{
 f_beta_den = 0;
 const auto frm = TrgtMng >> 5;
 if( ( frm != 1 ) && ( frm != 2 ) )
  return;

 // \gamma_k = | v_k^* | / ( | \bar{f}_k( \bar{x} ) | + 1 ), times c_k
 // with formula 2; a component with no model makes the formula uniform
 double den = 0;
 for( Index k = 0 ; k < NrFi ; ++k ) {
  if( NrEasy && IsEasy[ k ] )
   continue;
  if( std::abs( vStar[ k ] ) >= INFshift )
   return;
  double g = std::abs( vStar[ k ] ) / ( std::abs( UpRifFi[ k ] ) + 1 );
  if( frm == 2 )
   g *= incr_cost( k );
  den += g;
  }

 if( std::isfinite( den ) )
  f_beta_den = den;
 }

/*--------------------------------------------------------------------------*/

double BundleSolver::incr_cost( Index k ) const
{
 constexpr double eps = 1e-9;  // a clock that measured nothing
 if( ( k < v_incr_cost.size() ) && ( v_incr_cost[ k ] >= 0 ) )
  return( std::max( v_incr_cost[ k ] , eps ) );
 return( ( f_incr_cmean >= 0 ) ? std::max( f_incr_cmean , eps ) : 1 );
 }

/*--------------------------------------------------------------------------*/

void BundleSolver::incr_start( void )
{
 if( v_incr_err.size() != NrFi ) {  // the components have changed
  v_incr_err.assign( NrFi , -1 );
  v_incr_cost.assign( NrFi , -1 );
  v_incr_last.assign( NrFi , 0 );
  }

 ++f_incr_loop;
 f_incr_rem = f_incr_lsum = 0;
 f_incr_unk = f_incr_ln = 0;

 double sum = 0 , csum = 0;
 Index n = 0 , cn = 0;
 for( Index k = 0 ; k < NrFi ; ++k ) {
  if( NrEasy && IsEasy[ k ] )
   continue;
  if( v_incr_err[ k ] >= 0 ) {
   sum += v_incr_err[ k ];
   ++n;
   }
  else
   ++f_incr_unk;
  if( v_incr_cost[ k ] >= 0 ) {
   csum += v_incr_cost[ k ];
   ++cn;
   }
  }

 f_incr_rem = sum;
 f_incr_mean = n ? sum / double( n ) : -1;
 f_incr_cmean = cn ? csum / double( cn ) : -1;
 }

/*--------------------------------------------------------------------------*/

void BundleSolver::incr_record( Index k , double dlw , double sec )
{
 if( k >= v_incr_err.size() )
  return;

 // k is no longer among the components not evaluated
 auto & r = v_incr_err[ k ];
 if( r >= 0 )
  f_incr_rem = std::max( f_incr_rem - r , double( 0 ) );
 else
  if( f_incr_unk )
   --f_incr_unk;

 v_incr_last[ k ] = f_incr_loop;

 if( sec >= 0 )
  v_incr_cost[ k ] = ( v_incr_cost[ k ] < 0 ) ? sec
                                               : 0.9 * v_incr_cost[ k ]
                                                 + 0.1 * sec;

 // the relative model error, if both its terms are finite: a vertical
 // linearization or a component with no model give none
 const double v = - vStar.back();
 if( ( ! std::isfinite( dlw ) ) || ( std::abs( dlw ) >= INFshift ) ||
     ( ! ( v > 0 ) ) || ( v >= INFshift ) )
  return;

 const double rho = std::max( dlw , double( 0 ) ) / v;
 r = ( r < 0 ) ? rho : ( r + rho ) / 2;
 f_incr_lsum += rho;
 ++f_incr_ln;
 }

/*--------------------------------------------------------------------------*/

bool BundleSolver::incr_continue( void ) const
{
 if( IncrPred <= 0 )
  return( false );

 // the step is serious, or proven null whatever the other components give
 if( ( UpFiLmb1.back() < UpTrgt ) || ( LwFiLmb1.back() <= -INFshift ) ||
     ( LwFiLmb1.back() > UpTrgt ) )
  return( false );

 const double v = - vStar.back();
 if( ( ! ( v > 0 ) ) || ( v >= INFshift ) )
  return( false );

 // a component with no r_k takes the mean of the others at the start of
 // the loop, or of the ratios measured in it if there was none
 const double mu = ( f_incr_mean >= 0 ) ? f_incr_mean :
                   ( f_incr_ln ? f_incr_lsum / double( f_incr_ln ) : 0 );

 return( LwFiLmb1.back() + IncrPred * v *
         ( f_incr_rem + double( f_incr_unk ) * mu ) <= UpTrgt );
 }

/*--------------------------------------------------------------------------*/

void BundleSolver::Log1( void )
{
 if( ( ! f_log ) || ( LogVerb <= 1 ) )
  return;

 *f_log << std::endl << "{" << SCalls << "-" << ParIter << "-"
        << NrItems.back() << "-" << fixd << get_elapsed_time() << "} ";

 if( UsesPureLevelStabilization() )
  *f_log << "Lvl = " << shrt << f_level_value;
 else
  *f_log << "t = " << shrt << t;

 if( ( tStar > 0 ) || ( NrmZFctr == INFshift ) )
  *f_log << " ~ D*_1( z* ) = " << read_DStart( 1 );
 else
  *f_log << " ~ || z* || = " << NrmZ / NrmZFctr;

 *f_log << " ~ Sigma = " << Sigma << std::endl << "           ";

 if( UpFiLmb.back() == INFshift )
  *f_log << " Fi undefined";
 else
  *f_log << " Fi = " << def << rs( UpFiLmb.back() ) << " ~ eU = "
         << shrt << EpsU;

 if( BPar6 )
  *f_log << " ~ BP3 = " << aBP3;

 }  // end( BundleSolver::Log1 )

/*--------------------------------------------------------------------------*/

void BundleSolver::Log2( double ft )
{
 if( ( ! f_log ) || ( LogVerb <= 1 ) )
  return;

 *f_log << std::endl << "            [" << fixd << ft << "] " << def;

 if( LowerBound.back() > -INFshift ) {
  if( f_convex )
   *f_log << "LB = " << LowerBound.back() << " ~ ";
  else
   *f_log << "UB = " << - LowerBound.back() << " ~ ";
  }

 *f_log << "Fi1 = ";

 if( f_convex ) {
  if( UpFiLmb1.back() == -INFshift ) {
   *f_log << "-INF => STOP." << std::endl;
   return;
   }
  else
   if( UpFiLmb1.back() == INFshift ) {
    *f_log << "+INF" << std::endl;
    return;
    }
   else
    *f_log << UpFiLmb1.back() << shrt;
  }
 else
  if( UpFiLmb1.back() == -INFshift ) {
   *f_log << "+INF => STOP." << std::endl;
   return;
   }
  else
   if( UpFiLmb1.back() == INFshift ) {
    *f_log << "-INF" << std::endl;
    return;
    }
   else
    *f_log << - UpFiLmb1.back() << shrt;

 if( NeedsAlfa1() )
  *f_log << " ~ Alfa1 = " << Alfa1;

 if( NeedsScPr1() )
  *f_log << " ~ Gi1xd = " << ScPr1;

 *f_log << std::endl;

 }  // end( BundleSolver::Log2 )

/*--------------------------------------------------------------------------*/

void BundleSolver::compute_NrmZFctr( void )
{
 auto wf = ( WZNorm >> 2 );
 // if we need to sum but some component has no linearization, return:
 // NrmZFctr remains undefined
 // note that if ! f_convex one should change the sign, but the norm is
 // invariant w.r.t. the sign
 std::vector< VarValue > tg;
 if( ! full_subgradient( tg , wf > 1 , false ) )
  return;

 if( ( wf <= 1 ) && ( ! f_lf ) && ( ! f_qf ) ) {
  // there is no 0-th component and we just wanted its subgradient
  NrmZFctr = 1;  // ... which is all-0, so use 1
  return;
  }

 NrmZFctr = ::norm( tg , WZNorm & 3 );

 }  // end( compute_NrmZFctr )

/*--------------------------------------------------------------------------*/

bool BundleSolver::full_subgradient( std::vector< VarValue > & tg ,
                                     bool rows , bool diag )
{
 if( rows )
  for( Index k = 0 ; k < NrFi ; ++k )
   if( ( ( ! NrEasy ) || ( ! IsEasy[ k ] ) ) && ( NrItems[ k ] == 0 ) )
    return( false );

 tg.assign( NumVar , 0 );
 if( f_lf ) {      // the linear 0-th component is there
  auto & cf = f_lf->get_v_var();
  for( Index i = 0 ; i < NumVar ; ++i )
   tg[ i ] = cf[ i ].second;
  }
 else
  if( f_qf ) {     // the quadratic one is, whose gradient is b + 2 q lambda
   // as the linearizations, the gradient is that of f, whose 2 q is rho
   // for a convex f and - rho for a concave one [see f_rho0]
   auto & tr = f_qf->get_v_var();
   for( Index i = 0 ; i < tr.size() ; ++i )
    tg[ v_qf2global[ i ] ] = std::get< 1 >( tr[ i ] ) +
                  rs( f_rho0[ i ] ) * std::get< 0 >( tr[ i ] )->get_value();
   }

 if( ! rows )
  return( true );

 std::vector< VarValue > tg1( NumVar );
 for( Index k = 0 ; k < NrFi ; ++k ) {
  if( NrEasy && IsEasy[ k ] )
   continue;

  // the name of the linearization in the global pool of k
  Index i = 0;
  if( diag ) {
   // the diagonal item in the bundle with the smallest error, among those
   // the global pool of k still has; if none, the last linearization of k
   i = InINF;
   VarValue ba = INFshift;
   for( Index j = 0 ; j < InvItemVcblr[ k ].size() ; ++j ) {
    const auto p = InvItemVcblr[ k ][ j ];
    if( ( p >= vBPar2.back() ) || ( ! is_subgradient_global( p ) ) ||
        ( ! v_c05f[ k ]->is_linearization_there( j ) ) )
     continue;
    if( const auto a = read_alpha_global( p ) ; ( i == InINF ) || ( a < ba ) )
     { ba = a; i = j; }
    }
   }
  else
   while( InvItemVcblr[ k ][ i ] == InINF )
    ++i;

  if( f_sparse_lambda ) {  // local coefficients, scattered to global
   const Index loc_NV = v_c05f[ k ]->get_num_active_var();
   lin_coeffs( k , tg1.data() , Range( 0 , loc_NV ) , i );
   const auto & m = v_local2global[ k ];
   for( Index li = 0 ; li < loc_NV ; ++li )
    tg[ m[ li ] ] += tg1[ li ];
   }
  else {
   lin_coeffs( k , tg1.data() , Range( 0 , NumVar ) , i );
   std::transform( tg.begin() , tg.end() , tg1.begin() , tg.begin() ,
                   std::plus< VarValue >() );
   }
  }

 return( true );

 }  // end( full_subgradient )

/*--------------------------------------------------------------------------*/

void BundleSolver::read_zeroth_quadratic( void )
{
 /* The master minimizes, hence with a concave f it gets - f, whose quadratic
  * part has the coefficients - q. A DQuadFunction is the sum of
  * q_i x_i^2 + l_i x_i, so the coefficient read here is q = rho / 2: what
  * the master wants is rho, the term being ( rho / 2 ) x^2 [see
  * full_subgradient() for the gradient]. */
 const auto & tr = f_qf->get_v_var();
 f_rho0.assign( tr.size() , 0 );
 for( decltype( tr.size() ) i = 0 ; i < tr.size() ; ++i ) {
  const double qi = rs( std::get< 2 >( tr[ i ] ) );
  if( qi < 0 )
   throw( std::logic_error(
              "BundleSolver::read_zeroth_quadratic: the quadratic 0-th "
              "component must be convex (concave) when the sub-Block are, "
              "i.e., its coefficients nonnegative (nonpositive)" ) );
  f_rho0[ i ] = 2.0 * qi;
  }

 }  // end( read_zeroth_quadratic )

/*--------------------------------------------------------------------------*/

void BundleSolver::map_zeroth_quadratic( void )
{
 // Lambda2Idx is only there with the sparse Lambda
 std::unordered_map< ColVariable * , Index > dense;
 if( ! f_sparse_lambda ) {
  dense.reserve( LamVcblr.size() );
  for( Index i = 0 ; i < LamVcblr.size() ; ++i )
   dense.emplace( LamVcblr[ i ] , i );
  }
 const auto & where = f_sparse_lambda ? Lambda2Idx : dense;

 const auto & tr = f_qf->get_v_var();
 v_qf2global.resize( tr.size() );
 for( Index i = 0 ; i < tr.size() ; ++i ) {
  const auto it = where.find( std::get< 0 >( tr[ i ] ) );
  if( ( it == where.end() ) || ( it->second >= NumVar ) )
   throw( std::logic_error( "BundleSolver::map_zeroth_quadratic: a "
                            "Variable of the quadratic 0-th component is "
                            "not in Lambda" ) );
  v_qf2global[ i ] = it->second;
  }

 }  // end( map_zeroth_quadratic )

/*--------------------------------------------------------------------------*/

void BundleSolver::apply_t_scale( void )
{
 const double s = ( TScale & 1 ) ? f_t_ref : 1;
 tInit = f_t_par[ 0 ] * s;
 tMinor = f_t_par[ 1 ] * s;
 tMaior = f_t_par[ 2 ] * s;
 // 0 and the negative values of dbltEmpty are not values of t
 tEmpty = f_t_par[ 3 ] > 0 ? f_t_par[ 3 ] * s : f_t_par[ 3 ];
 tStar = f_t_par[ 4 ] * s;

 }  // end( apply_t_scale )

/*--------------------------------------------------------------------------*/

void BundleSolver::update_t_ref( void )
{
 f_t_ref_due = false;
 if( ! ( TScale & 1 ) )
  return;

 // the linearization errors have to be those at the stability centre
 if( f_ref_due )
  set_master_reference();

 std::vector< VarValue > tg;
 if( ! full_subgradient( tg , true , true ) ) {
  f_t_ref_due = true;  // not yet: some component has no diagonal item
  return;
  }

 const double ng2 = std::inner_product( tg.begin() , tg.end() , tg.begin() ,
                                        double( 0 ) );
 if( ( ! ( ng2 > 0 ) ) || ( ! std::isfinite( ng2 ) ) )
  return;  // no scale to take: t_ref stays as it is

 const double fx = UpFiLmb.back();
 double tr = 0;
 if( TScale & 2 ) {  // the step of Polyak, with a valid lower bound
  const auto lb = reliable_level_LB();
  if( ( lb > -INFshift ) && ( fx > lb ) )
   tr = ( fx - lb ) / ng2;
  }
 if( ( ! ( tr > 0 ) ) && ( ! ( TScale & 4 ) ) ) {  // the size of the point
  const double nx = std::sqrt( std::inner_product( Lambda.begin() ,
                                                   Lambda.end() ,
                                                   Lambda.begin() ,
                                                   double( 0 ) ) );
  tr = nx / std::sqrt( ng2 );
  }
 if( ! ( tr > 0 ) )  // the step of Polyak with 0 as the bound
  tr = ( fx != 0 ? std::abs( fx ) : 1 ) / ng2;
 // with the trust region t is a radius, i.e., a length: that of the step
 // that t_ref gives along the full subgradient
 if( master_stabilization() == MasterProblemBlock::kTrustRegion )
  tr *= std::sqrt( ng2 );
 if( ! std::isfinite( tr ) )
  return;

 const double r = tr / f_t_ref;
 f_t_ref = tr;
 apply_t_scale();

 if( f_t_abs ) {  // t is absolute: within the new bounds
  f_t_abs = false;
  const auto clip = [ this ]( double v ) {
   return( std::max( tMinor , std::min( tMaior , v ) ) );
   };
  if( const auto tc = clip( t ) ; t != tc ) {
   t = tc;
   tHasChgd = true;
   }
  if( ! std::isnan( Prevt ) )
   Prevt = clip( Prevt );
  }
 else
  if( r != 1 ) {  // t, and what has been taken from it, keep their scale
   t *= r;
   tHasChgd = true;
   if( ! std::isnan( Prevt ) )
    Prevt *= r;
   if( f_tr_t0 > 0 )
    f_tr_t0 *= r;
   NRtMax *= r;
   f_t_ss_max *= r;
   for( auto & v : v_tdisc )
    v *= r;
   }

 BLOG( 1 , " ~ t_ref = " << f_t_ref << ", t = " << t << std::endl );

 }  // end( update_t_ref )

/*--------------------------------------------------------------------------*/

bool BundleSolver::eligible( Index k ) const
{
 if( NrEasy && IsEasy[ k ] )  // skip easy components
  return( false );
 // A fictitious lower bound only keeps the master well-defined while a
 // hard component has no cuts; it is not a substitute for its model.
 // Force that component to be evaluated again so a real linearization can
 // refill the bundle.
 if( ( NrItems[ k ] == 0 ) && ( CurrNrEvls[ k ] < MaxNrEvls ) )
  return( true );
 return( ( FiStatus[ k ] == kUnEval ) ||
         ( ( FiStatus[ k ] < kError ) && ( FiStatus[ k ] > kOK ) &&
           ( CurrNrEvls[ k ] < MaxNrEvls ) ) );
 }

/*--------------------------------------------------------------------------*/

bool BundleSolver::FindNext( void )
{
 Index InitwFi = f_wFi;
 do {
  f_wFi = ( f_wFi + 1 ) % NrFi;    // next patient, please
  if( eligible( f_wFi ) )
   return( true );
  } while( f_wFi != InitwFi );

 return( false );

 }  // end( BundleSolver::FindNext )

/*--------------------------------------------------------------------------*/

bool BundleSolver::FindNextOrdered( void )
{
 // the largest r_k / c_k, first in round-robin order from the one after
 // f_wFi among equals; a component with no r_k, or not evaluated in the
 // last NrFi - NrEasy inner loops, has an infinite priority
 const Index nh = NrFi - NrEasy;
 Index best = InINF;
 double bp = -1;
 for( Index i = 1 ; i <= NrFi ; ++i ) {
  const Index k = ( f_wFi + i ) % NrFi;
  if( ! eligible( k ) )
   continue;
  double p = std::numeric_limits< double >::infinity();
  if( ( k < v_incr_err.size() ) && ( v_incr_err[ k ] >= 0 ) &&
      ( f_incr_loop - v_incr_last[ k ] < nh ) )
   p = v_incr_err[ k ] / incr_cost( k );
  if( p > bp ) {
   bp = p;
   best = k;
   }
  }

 if( best == InINF )
  return( false );
 f_wFi = best;
 return( true );

 }  // end( BundleSolver::FindNextOrdered )

/*--------------------------------------------------------------------------*/
/* Front-end for four different heuristics for short-term t management.
 *
 * Three of the heuristics (1, 2, and 3) are based on three slightly different
 * variants of the same idea: considering the objective f( x ) from the
 * current stability center \bar{x} along direction d* seen as a function of
 * t, assuming that d* = - t z* (which is, strictly speaking, only true in
 * the pure quadratic proximal case and therefore does not cleanly generalise
 * to the generalised one; yet these are heuristics).
 *
 * That is, we consider the translated function along z*
 *
 *    q( v ) = f( \bar{x} - v z* ) - f( \bar{x} )
 *
 * Assuming (only for notational simplicity) differentiability, we thus have
 *
 *    q'( v ) = < - z* , f'( \bar{x} - v z* ) >
 *
 * After that f( \bar{x} + d* ) = f( \bar{x} - t z* ) = q( t ) has been
 * computed, we know:
 *
 * - the aggregated subgradient z*, which is a Sigma*-subgradient in \bar{x}
 *
 * - the newly obtained subgradient g, which is an Alfa1-subgradient in 0 and
 *   eps-subgradient in t, where
 *
 *     eps = DeltaFi - ( Alfa1 + < g , d* > )
 *
 * We thus assume:
 *
 * - q( 0 ) = 0
 *
 * - q'( 0 ) = < - z* , z* > = - NrmZ2^2
 *
 * Note, however, that z* is a Sigma*-subgradient in \bar{x}, and therefore
 * the value of the linearization there is rather -Sigma*; thus, we could
 * alternatively assume q( 0 ) = - Sigma*.
 *
 * - q( t ) = f( \bar{x} - t z* ) - f( \bar{x} ) = DeltaFi
 *
 * - q'( t ) = < - z* , g >; since we have ScPr1 = < d* , g > =
 *   < - t z* , g > (note again that this only holds in the quadratic case),
 *   we conclude q'( t ) = ScPr1 / t
 *
 * Note, however, that g* is a Alfa1-subgradient of \bar{x}, and therefore we
 * could alternatively take the value in t as that of the corresponding
 * linearization, i.e., q( t ) = ScPr1 - Alfa1.
 *
 * We can then consider the quadratic function
 *
 *    m( v ) = a v^2 + b v + c
 *
 * and construct different forms of it corresponding to different choices of
 * three of the four information we have, then use its minimum
 *
 *   v* = - b / ( 2 a )
 *
 * as the suggested new value for t. Since v* only makes sense if a > 0,
 * when a <= 0 we use the best possible convex approximation of a concave
 * function by setting a = 0, in which case the minimum is the extreme of
 * the interval [ tMinor , tMaior ] dictated by the sign of b.
 *
 * The fourth heuristic is based on an entirely different idea related to the
 * Moreau-Yoshida regularization, called "reversal form of the poorman's
 * quasi-Newton update". */

double BundleSolver::Heuristic( Index whch )
{
 if( tSPar1 & 1024 )
  return( Heuristic5() );

 switch( whch & 3 ) {
  case( 0 ): return( Heuristic1() );
  case( 1 ): return( Heuristic2() );
  case( 2 ): return( Heuristic3() );
  }

 return( Heuristic4() );
 }

/*--------------------------------------------------------------------------*/
/* With the notation above, in the first case we impose
 *
 *    m( 0 )  = c = - Sigma*
 *    m( t )  = a t^2 + b t + c = DeltaFi
 *    m'( 0 ) = [ 2 a 0 ] + b = - NrmZ2^2
 *
 * which yields c = - Sigma*, b = - NrmZ2^2,
 * a = ( DeltaFi + NrmZ2^2 t + Sigma*  ) / t^2.
 * Note that z* is a Sigma*-subgradient in \bar{x}, and therefore
 *
 *    f( \bar{x} + d* ) >= f( \bar{x} ) + < d* , z* > - Sigma*
 *                       = f( \bar{x} ) - t < z* , z* > - Sigma*
 *    ==> DeltaFi = f( \bar{x} + d* ) - f( \bar{x} ) >= - NrmZ2^2 t - Sigma*
 *    ==> a = DeltaFi + NrmZ2^2 t + Sigma* >= 0
 *
 * which guarantees that m() is convex and therefore the minimum of m() is
 *
 *   v* = - ( - NrmZ2^2 ) / ( 2 ( DeltaFi + NrmZ2^2 t + Sigma* ) / t^2 )
 *      =   NrmZ2^2 / ( 2 ( DeltaFi + NrmZ2^2 t + Sigma* ) / t^2 )
 *      =   t^2 NrmZ2^2 / ( 2 ( DeltaFi + NrmZ2^2 t + Sigma* ) )
 *
 * Note that, conveniently, v* >= 0 always holds. This corresponds to the
 * fact that m'( 0 ) = b < 0, i.e., m() is surely decreasing in 0.
 *
 * However, this formula has a serious issue: we need to know DeltaFi,
 * which may well not be defined when a NS is performed and multiple
 * components are present since the incremental approach may stop the
 * inner loop before having computed them all. The obvious solution is
 * to replace DeltaFi with
 *
 *    \underline{f}( \bar{x} + d* ) - \bar{f}( \bar{x} ) =
 *    LwFiLmb1.back() - UpRifFi.back()
 *
 * which is always well-defined since a finite lower bound is always
 * available (unless some component evaluates to -INF, in which case
 * the algorithm stops and this method is not invoked). */

double BundleSolver::Heuristic1( void )
{
 auto DF = DeltaFi < INFshift ? DeltaFi : LwFiLmb1.back() - UpRifFi.back();
 auto NZ2 = NrmZ2 * NrmZ2;
 // a > 0 up to the rounding of the sum of its terms
 const auto a = DF + NZ2 * t + Sigma;
 if( a > std::numeric_limits< double >::epsilon() *
         ( std::abs( DF ) + NZ2 * t + std::abs( Sigma ) ) )
  return( t * t * NZ2 / ( 2 * a ) );
 else                 // a == 0, all depends on the sign of b
  /* there is no "if" here, NrmZ2 >= 0 by definition, a fortiori NZ2
  if( - NZ2 <= 0 )    // b < 0  */
   return( tMaior );  // ==> tMaior
  /* there is no "else" here, - NZ2 > 0 cannot happen
  else                // b > 0
   return( tMinor );  // ==> tMinor */
 }

/*--------------------------------------------------------------------------*/
/* With the notation above, in the second case we rather impose
 *
 *    m( 0 )  = c = 0
 *    m( t )  = a t^2 + b t [ + 0 ] = ScPr1 - Alfa1
 *    m'( t ) = 2 a t + b = ScPr1 / t
 *
 * which yields c = 0, a = Alfa1 / t^2, b = ( ScPr1 - 2 Alfa1 ) / t
 *
 * Since Alfa1 >= 0, a >= 0 which implies that m() is surely convex and the
 * minimum is
 *
 *   v* = - [ ( ScPr1 - 2 Alfa1 ) / t ] / [ 2 Alfa1 / t^2 ]
 *      = t ( 2 Alfa1 - ScPr1 ) / ( 2 Alfa1 )
 *
 * Note that, unlike in the first case, there is no guarantee that v* >= 0,
 * because we fix the derivative in t and therefore m'( 0 ) = b may turn up
 * to be positive (m() in increasing in 0).
 *
 * Since this formula does not really use DeltaFi, it being undefined is not
 * an issue here. However, this formula has a somewhat similar issue with NS
 * (and SS alike) in that not all components may have been evaluated, and
 * therefore only a "partial" g may be available. ScPr1 is computed for all
 * non-"easy" components using the "representative subgradients" out of the
 * previous iterations, *provided they have not by chance been deleted*
 * (which should not happen unless the bundle is very very small), while
 * Alfa1 is the sum of the linearization errors in \bar{x} of the
 * representative subgradients of the components evaluated in the current
 * iteration, since that of an older one would need its scalar product with
 * \bar{x}. "Easy" components are left out. There may be some way out of
 * this, e.g. by using z*_i in place of g_i for the "easy" components, but
 * this is nontrivial and therefore avoided for now. */

double BundleSolver::Heuristic2( void )
{
 // it is always >= 0, but it may be == up to the rounding of ScPr1
 if( Alfa1 > std::numeric_limits< double >::epsilon() * std::abs( ScPr1 ) )
  return( t * ( 2 * Alfa1 - ScPr1 ) / ( 2 * Alfa1 ) );
 else                           // a == 0,  all depends on the sign of b
  if( ScPr1 - 2 * Alfa1 <= 0 )  // b < 0
   return( tMaior );            // ==> tMaior
  else                          // b > 0
   return( tMinor );            // ==> tMinor
 }

/*--------------------------------------------------------------------------*/
/* With the notation above, in the third case we rather impose
 *
 *    m'( 0 ) = [ 2 a 0 ] + b = - NrmZ2^2
 *    m( t )  = a t^2 + b t + c = < something >
 *    m'( t ) = 2 a t + b = ScPr1 / t
 *
 * which yields b = - NrmZ2^2, a  = ( ScPr1 / t + NrmZ2^2 ) / ( 2 t ), and c
 * ... something depending on which value we choose for m( t ), but we
 * don't care about because c does not appear in the computation of v*.
 * If m() is convex, i.e.
 *
 *    ScPr1 / t + NrmZ2^2 > 0
 *
 * yields
 *
 *   v* = - [ - NrmZ2^2 ] / [ 2 ( ScPr1 / t + NrmZ2^2 ) / ( 2 t ) ]
 *      = t NrmZ2^2 / ( ScPr1 / t + NrmZ2^2 )
 *
 * Note that, if m() is convex, then v* >= 0 holds because, as usual, we have
 * fixed m'( 0 ) = b < 0 and therefore m() is decreasing in 0.
 *
 * See above for the "issue" about ScPr1 having been computed with a
 * "partial" g; however, since this formula does not really use DeltaFi,
 * it being undefined is not an issue here.
 *
 * Note also that the possible fourth case
 *
 *    m( 0 )  = c = 0 [ or - Sigma* ]
 *    m'( 0 ) = [ 2 a 0 ] + b = - NrmZ2^2
 *    m'( t ) = 2 a t + b = ScPr1 / t
 *
 * only changes c w.r.t. the current one, hence it does not change v*, and
 * therefore need not be separately considered. */

double BundleSolver::Heuristic3( void )
{
 auto NZ2 = NrmZ2 * NrmZ2;
 // a > 0 up to the rounding of the sum of its terms
 if( ScPr1 / t + NZ2 > std::numeric_limits< double >::epsilon() *
                       ( std::abs( ScPr1 ) / t + NZ2 ) )
  return( t * NZ2 / ( ScPr1 / t + NZ2 ) );
 else                 // a == 0, all depends on the sign of b
  /* there is no "if" here, NrmZ2 >= 0 by definition, a fortiori NZ2
  if( - NZ2 <= 0 )    // b < 0  */
   return( tMaior );  // ==> tMaior
  /* there is no "else" here, - NZ2 > 0 cannot happen
  else                // b > 0
   return( tMinor );  // ==> tMinor */
 }

/*--------------------------------------------------------------------------*/
/* This heuristic is instead based on a completely different approach. It is
 * called "reversal form of the poorman's quasi-Newton update" and its
 * nontrivial rationale is described in details in
 *
 *  C. Lemarechal and C. Sagastizabal. Variable metric bundle methods: from
 *  conceptual to implementable forms. Mathematical Programming,
 *  76(3):393-410, 1997
 *
 * A more refined version of the same is proposed in
 *
 *  P.A. Rey and C. Sagastizabal. Dynamical adjustment of the prox-parameter
 *  in bundle methods. Optimization, 51(2):423-447, 2002
 *
 * It should be noted that this heuristic is explicitly developed for being
 * used at SS only.
 *
 * The proposed new value is
 *
 *   t = < v , u > / || v ||^2
 *
 * where
 *
 *   v = g - z*
 *
 *   u = ( \bar{x} - v z* ) - \bar{x} + t v = d* + t v
 *
 * although v would in general be g_{i+1} - g_i, hence the choice of z* as
 * g_i is somewhat arbitrary; but in general z* is considered to be "the best
 * (approximate) subgradient we have at \bar{x}".
 *
 * Hence
 *
 *   v = < v , d* + t v > / || v ||^2
 *     = [ < v , d* > + t < v , v > ] / || v ||^2
 *     = < g - z* , d* > / || g - z* ||^2 + t
 *     = t + [ < g , d* > + t || z* ||^2 ] /
 *           [ || g ||^2  - 2 < g , z* > + || z* ||^2 ]
 *     = t + [ < g , d* > + t || z* ||^2 ] /
 *           [ || g ||^2  + 2 < g , d* > / t + || z* ||^2 ]
 *
 * The issue with this formula is the || g || term. This is the same issue as
 * with ScPr1 = < g , d* >, i.e., what to do with the easy components which
 * do not explicitly compute a subgradient. For the scalar product we could
 * use < z*_i , d* > that should be available "for free" out of the Master
 * Problem but it currently isn't; in theory z*_i is also available, and we
 * could use it to compute < z*_i , d* >, but reading per-component z*
 * from MasterPB is not yet exposed as a cheap query. */

double BundleSolver::Heuristic4( void )
{
 auto NZ2 = NrmZ2 * NrmZ2;
 if( G1Norm == INFshift )
  G1Norm = norm( G1 , 2 );
 // G1Norm is || g ||, the formula has || g ||^2
 return( t + ( ScPr1 + t * NZ2 ) /
             ( G1Norm * G1Norm + 2 * ScPr1 / t + NZ2 ) );
 }

/*--------------------------------------------------------------------------*/
/* The fifth heuristic only looks at the sign of the directional derivative
 * of f along the step: by convexity f( \bar{x} + d ) - f( \bar{x} ) <=
 * < g , d >, with g the new subgradient in the trial point and d the step
 * from the stability center, and along the path d( t ) of the proximal
 * master the derivative of f( \bar{x} + d( t ) ) is ~ < g , d > / t.
 * Hence, < g , d > < 0 says that a larger t would have done better, and
 * < g , d > > 0 that a smaller one would; t is moved accordingly by the
 * factor exp( - tSPar4 c ), with c = < g , d > / ( || g || || d || ) the
 * cosine of the angle, so that t changes at most by exp( tSPar4 ). */

double BundleSolver::Heuristic5( void )
{
 if( G1Norm == INFshift )
  G1Norm = norm( G1 , 2 );

 double gd = 0;
 double nd = 0;
 for( Index i = 0 ; i < NumVar ; ++i ) {
  const double di = Lambda1[ i ] - Lambda[ i ];
  gd += G1[ i ] * di;
  nd += di * di;
  }
 nd = std::sqrt( nd );

 if( ( G1Norm <= 0 ) || ( nd <= 0 ) || ( ! std::isfinite( gd ) ) )
  return( t );

 const double c = std::min( std::max( gd / ( G1Norm * nd ) , -1.0 ) , 1.0 );
 return( t * std::exp( - tSPar4 * c ) );
 }

/*--------------------------------------------------------------------------*/
/* Kiwiel's interpolation: along the step, q( 0 ) = 0, q'( 0 ) = v* and
 * q( 1 ) = DeltaFi (in the scale tau = v / t of the step) give the
 * quadratic whose minimizer is tau* = - v* / ( 2 ( DeltaFi - v* ) ), and
 * the proposed t is t tau*. At a NS DeltaFi > m v* with m < 1 / 2, hence
 * tau* < 1; in the proximal case - v* = t || z* ||^2 + Sigma*, so that
 * the formula differs from that of Heuristic1 by Sigma* in the numerator.
 * DeltaFi is replaced by its lower estimate when it is not defined, as in
 * Heuristic1. */

double BundleSolver::KiwielT( void )
{
 const auto v = vStar.back();
 if( ( v >= 0 ) || ( v <= - INFshift ) || ( v >= INFshift ) )
  return( t );

 auto DF = DeltaFi < INFshift ? DeltaFi : LwFiLmb1.back() - UpRifFi.back();
 const auto den = DF - v;
 if( den <= std::numeric_limits< double >::epsilon() *
            ( std::abs( DF ) + std::abs( v ) ) )
  return( t );

 return( t * ( - v ) / ( 2 * den ) );
 }

/*--------------------------------------------------------------------------*/
/*-------------------------- PRIVATE METHODS -------------------------------*/
/*--------------------------------------------------------------------------*/

void BundleSolver::CreateMPB( void )
{
 /* Each Block has a MasterProblemBlock of its own, and with it a Solver of
  * its own [see DeleteMPB()]. */
 MasterPB = new MasterProblemBlock();

 f_easy_first_MP = true;  // no master solved yet [see easy_says_it()]
 f_cutoff_LB = -INFshift;   // nor any global lower bound set in it
 f_LB_row = -INFshift;

 }  // end( BundleSolver::CreateMPB )

/*--------------------------------------------------------------------------*/

void BundleSolver::DeleteMPB( void )
{
 /* The master problem is not kept for the next Block: a master that was
  * cleared and built again would keep the Solver registered on it, whose
  * state is that of the previous Block, and a BundleSolver attached again
  * to the same Block would then not start as it did the first time. The
  * Solver go first, the destructor of the master giving the easy
  * components back to their Function Block. */
 if( ! MasterPB )
  return;

 MasterPB->unregister_Solvers();
 delete MasterPB;
 MasterPB = nullptr;

 }  // end( BundleSolver::DeleteMPB )

/*--------------------------------------------------------------------------*/

std::vector< double > BundleSolver::master_cut( Index k , const double * gk ,
                                              Index loc_NV ) const
{
 if( ! f_sparse_lambda )
  return( std::vector< double >( gk , gk + NumVar ) );

 const auto & m = v_local2global[ k ];
 if( MasterPB && MasterPB->has_hard_supports() ) {
  const auto & l2m = local2master( k );
  std::vector< double > g(
                MasterPB->get_hard_support( hard_k( k ) ).size() , 0.0 );
  for( Index li = 0 ; li < std::min( loc_NV , Index( l2m.size() ) ) ; ++li )
   if( l2m[ li ] < g.size() )
    g[ l2m[ li ] ] = gk[ li ];
  return( g );
  }

 std::vector< double > g( NumVar , 0.0 );
 for( Index li = 0 ; li < loc_NV ; ++li )
  if( m[ li ] < NumVar )
   g[ m[ li ] ] = gk[ li ];
 return( g );
 }


/*--------------------------------------------------------------------------*/

const std::vector< BundleSolver::Index > &
                          BundleSolver::local2master( Index k ) const
{
 if( v_l2m_ok.size() != NrFi ) {
  v_l2m_ok.assign( NrFi , false );
  v_local2master.resize( NrFi );
  }
 auto & l2m = v_local2master[ k ];
 if( v_l2m_ok[ k ] )
  return( l2m );

 // the support sorted by global index, with the positions, searched for
 // each global index of the local Variable
 const auto & S = MasterPB->get_hard_support( hard_k( k ) );
 std::vector< std::pair< Index , Index > > srt( S.size() );
 for( Index p = 0 ; p < S.size() ; ++p )
  srt[ p ] = { S[ p ] , p };
 std::sort( srt.begin() , srt.end() );

 const auto & m = v_local2global[ k ];
 l2m.assign( m.size() , Inf< Index >() );
 for( Index li = 0 ; li < m.size() ; ++li ) {
  const auto it = std::lower_bound( srt.begin() , srt.end() ,
                                    std::make_pair( m[ li ] , Index( 0 ) ) );
  if( ( it != srt.end() ) && ( it->first == m[ li ] ) )
   l2m[ li ] = it->second;
  }
 v_l2m_ok[ k ] = true;
 return( l2m );
 }

/*--------------------------------------------------------------------------*/

void BundleSolver::InitMPB( void )
{
 // configure() constructs the primal variables and Objective, so select the
 // storage frame before calling it. In primal raw mode the optimization
 // variable is the absolute point x rather than the displacement d.
 MasterPB->set_v2_form( MPV2Form );
 MasterPB->set_fixed_curvature( MPFixQuad );

 // pick primal vs dual: easy components force the dual form
 const bool want_primal = IsMPPrimal && ! ( DoEasy && ( NrEasy > 0 ) );
 if( IsMPPrimal && ! want_primal )
  BLOG( 1 , std::endl << "Warning: intMPPrimal is set to 1 but DoEasy is "
        "non-zero and NrEasy = " << NrEasy << "; the dual MP will be "
        "used anyway." );

 // one-shot MasterProblemBlock configuration: sizes, primal/dual form,
 // hard-component count and easy components are handed over in a single
 // call. configure() dispatches on the concrete type of each easy
 // C05Function and grafts the resulting sub-Block under MasterPB, so no
 // separate per-component wiring is needed.
 //
 // Any exclusion list installed on *this* via Solver::set_excluded_blocks()
 // is propagated to MasterPB so its inner Solver skips the same subtrees.
 //
 // build the easy_components vector by walking v_c05f and keeping only
 // the components flagged as easy (IsEasy is sized only when DoEasy != 0,
 // so the trivial "all hard" case yields an empty vector). Here we also
 // store the local2global map for easy components, as this may be needed
 // by MPB to build the coupling constraints.
 std::vector< C05Function * > easy_cmps;
 std::vector< std::vector< Index > > easy_local2global;
 if( IsEasy.size() == NrFi )
  for( Index k = 0 ; k < NrFi ; ++k )
   if( IsEasy[ k ] ){
    easy_cmps.push_back( v_c05f[ k ] );

    if( f_sparse_lambda )
     easy_local2global.push_back( v_local2global[ k ] );
   }

 // with the sparse Lambda, the cuts of each hard component may be stored on
 // the Variable it depends on only [see MasterProblemBlock::configure()]
 std::vector< std::vector< Index > > hard_local2global;
 if( f_sparse_lambda && MPSupports )
  for( Index k = 0 ; k < NrFi ; ++k )
   if( ( IsEasy.size() != NrFi ) || ( ! IsEasy[ k ] ) ) {
    hard_local2global.emplace_back();
    for( auto g : v_local2global[ k ] )
     if( g < NumVar )
      hard_local2global.back().push_back( g );
    }

 const int n_hard = int( NrFi ) - int( easy_cmps.size() );

 // The MasterPB MP sense is dictated by the easy sub-Block grafted by
 // configure(), whose Objective sense is the OPPOSITE of f_convex
 // (LagBFunction::IsConvex is set to inner_sense == eMax, i.e. the inner
 // primal of a convex LBF is eMax and of a concave LBF is eMin). To
 // match, MasterPB receives !f_convex.
 //
 // MaxBSize passed to MasterPB is the *global* pool size, not the
 // per-component cap BPar2. BundleSolver picks slot names through
 // FindAPlace() from a single global pool (with size vBPar2.back() =
 // sum_k vBPar2[ k ]), so add_cut() sees slot indices that can reach
 // up to that total even though each component never owns more than
 // vBPar2[ k ] = BPar2 of them simultaneously. Routing BPar2 (or even
 // max_k vBPar2[ k ]) to MasterPB would under-allocate its slots
 // and trip "slot out of range" the first time a slot >= BPar2 is
 // legitimately allocated by FindAPlace
 const int max_bsize = vBPar2.empty()
                       ? int( BPar2 )
                       : int( vBPar2.back() );
 // whether the easy components are scaled by a size Variable is decided
 // when the dual master is built [see intDoEasy]
 MasterPB->use_easy_size_variables( ! ( DoEasy & 8 ) );
 MasterPB->use_easy_mirrors( DoEasy & 16 );

 MasterPB->configure( want_primal ,
                      std::max( int( BPar2 ) , max_bsize ) ,
                      int( NumVar ) ,
                      n_hard ,
                      easy_cmps ,
                      get_excluded_blocks() ,
                      master_stabilization() ,
                      ! f_convex ,
                      IsEasy ,
                      MPHScaling ,
                      easy_local2global ,
                      hard_local2global );
 supports_changed();

 // what was saved is of the old easy components
 f_easy_primal.reset();
 f_easy_eval_primal.reset();
 f_easy_eval_dual.reset();
 f_easy_at_eval = 0;
 f_hard_last.reset();
 f_hard_eval.reset();
 f_hard_at_eval = 0;
 f_easy_dual.reset();

 // The storage frame has already been selected before configure(): 0 is the
 // translated/displacement form, 1 the raw/iterate form, and the former may
 // have its reference lag behind the centre [see dblMPXRefTol]
 MasterPB->set_xref_tol( MPXRefTol );
 MasterPB->set_alpha_refresh( MPAlphaRef );

 /* configure() has just built the structure of the master, and a
  * :MILPSolver registered on it reads it through its abstract
  * representation, which is generated here, before the Solver is. The
  * three calls are idempotent, each returning at once when its part is
  * there. */
 MasterPB->generate_abstract_variables();
 MasterPB->generate_abstract_constraints();
 MasterPB->generate_objective();

 tHasChgd = true;
 f_ref_due = false;  // whoever calls this gives the centre to the new master

 }  // end( BundleSolver::InitMPB )

/*--------------------------------------------------------------------------*/

Index BundleSolver::BStrategy( Index wFi )
{
 // this method implements the B-strategies of the code, i.e., which "old"
 // items are discarded if the bundle is full and a new item belonging to
 // component wFi has to be inserted
 //
 // this is called *before* that we know if the place will actually be
 // required, so it has a "loose attitude"; in particular, it will return
 // InINF under two opposite set of conditions:
 //
 // - there is plenty of space left in the bundle, so that no B-strategy (no
 //   removal or aggregation) is required;
 //
 // - there is no way in which space can be found, i.e., the bundle (for this
 //   component) is full, and removal/aggregation are not successful (a very
 //   strange occurrence due to an extremely small bundle or it being chock
 //   full of constraints)
 //
 // Picking a specific spot in the free space is the task of FindAPlace(),
 // which however is not called right away because the place may end up not
 // being needed. If BStrategy() return InINF because there is plenty of
 // space then FindAPlace() will suceed, if BStrategy() return InINF because
 // there is no way space can be found then FindAPlace() will fail and it
 // will be clear that disaster looms
 //
 // important note: if the returned wFi is not InINF, *and* it is the name
 // of an item still in the bundle, then:
 //
 // - the item belongs to the component wFi, so as to keep the number of
 //   items of that component constant
 //
 // - the item is *not* deleted, since it is not 100% sure this will need
 //   to be done, so deletion will be responsibility of the caller

 // there are "free" items in the global pool: there is "plenty of space"
 if( FrFItem[ wFi ] < vBPar2[ wFi ] )
  return( InINF );

 // there is not plenty of space, take 1- - - - - - - - - - - - - - - - - - -
 // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 // there are no "free" items in the gloal pool, but there are items in the
 // global pool that are not in the bundle; these will go first

 if( NrItems[ wFi ] < vBPar2[ wFi ] )
  return( InINF );

 // there is not plenty of space, take 2- - - - - - - - - - - - - - - - - - -
 // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 // the bundle for component wFi is full, which implies that the global pool
 // is also full: among the removable items of component wFi, those out of
 // base for the longest time (largest OOBase[]) go first, a diagonal one
 // before a vertical one; if they are all in base, the kind of the item
 // freed depends on the diagonal items there [see below]. Items of the same
 // kind are compared by their error, alpha for a diagonal one and
 // alpha / || g || for a vertical one, i.e., the distance of the stability
 // centre from its boundary, which unlike alpha does not change with the
 // scale of the ray; items of different kinds are never compared
 // note: the Z[ wFi ] in the bundle (if any) is not removable and
 //       therefore cannot be selected, which in particular happens if
 //       wFi has only *one* subgradient in base

 if( InvItemVcblr[ wFi ].empty() )  // nothing to pick, signal the caller
  return( InINF );

 SIndex OOmax = -Inf< SIndex >();
 for( auto i : InvItemVcblr[ wFi ] ) {
  assert( i < vBPar2.back() );
  OOmax = std::max( OOmax , OOBase[ i ] );
  }

 if( OOmax < 0 )           // all items are non-removable: nothing else to
  return( InINF );         // do (except maybe complaining very loudly)

 const Index nv = f_sparse_lambda ? v_c05f[ wFi ]->get_num_active_var()
                                  : NumVar;
 std::vector< VarValue > gv( nv );
 // alpha / || g || of a vertical item, + INF for a null g (a trivial row)
 auto v_dist = [ & ]( Index i ) {
  lin_coeffs( wFi , gv.data() , Range( 0 , nv ) , ItemVcblr[ i ].second );
  const double ng = std::sqrt( std::inner_product( gv.begin() , gv.end() ,
                                                   gv.begin() , 0.0 ) );
  return( ng > 0 ? read_alpha_global( i ) / ng : Inf< double >() );
  };

 // an aggregate of the component, diagonal or vertical, is already formed
 const bool z_formed = Zvalid[ wFi ] || Zformed[ wFi ];

 Index ndg = 0;
 Index wd = InINF;
 Index wv = InINF;
 double Adg = -Inf< double >();
 double Dv = -Inf< double >();
 for( auto i : InvItemVcblr[ wFi ] ) {
  if( OOBase[ i ] != OOmax )
   continue;
  if( is_subgradient_global( i ) ) {
   ++ndg;
   const auto ai = read_alpha_global( i );
   if( ai > Adg ) {
    wd = i;
    Adg = ai;
    }
   }
  else {
   const double di = v_dist( i );  // a null g goes first
   if( ( wv == InINF ) || ( di > Dv ) ) {
    wv = i;
    Dv = di;
    }
   }
  }

 // out of base the multiplier is zero and a diagonal item goes first. In
 // base, a vertical item is not freed when a diagonal one can be: the
 // aggregate given back to the component is made of the diagonal items
 // alone, so the multiplier of a freed vertical item would be lost from the
 // dual solution, which the aggregation must keep. This needs two diagonal
 // items in base, one to be freed and one to receive the aggregate, or one
 // if the aggregate of the iteration is already in the bundle, which holds
 // the multipliers of all of them; otherwise a vertical item is freed
 Index wh;
 if( OOmax > 0 )
  wh = ( wd < InINF ) ? wd : wv;
 else
  wh = ( ( ndg >= 2 ) || ( z_formed && ndg ) || ( wv == InINF ) )
       ? wd : wv;

 // with the trust region, with no stabilization, or if intVrtMng says so,
 // the vertical items out of base are kept by SimpleBStrat(): one of them
 // is freed only if no diagonal item out of base can be
 if( ( OOBase[ wh ] > 0 ) && ( ! is_subgradient_global( wh ) ) &&
     keeps_vertical() ) {
  Index whd = InINF;
  SIndex OOd = 0;
  double Ad = -Inf< double >();
  for( auto i : InvItemVcblr[ wFi ] )
   if( is_subgradient_global( i ) && ( OOBase[ i ] > 0 ) ) {
    const auto ai = read_alpha_global( i );
    if( ( OOBase[ i ] > OOd ) || ( ( OOBase[ i ] == OOd ) && ( ai > Ad ) ) ) {
     whd = i;
     OOd = OOBase[ i ];
     Ad = ai;
     }
    }
  if( whd < InINF )
   wh = whd;
  }

 if( OOBase[ wh ] < 0 )    // all items are non-removable: nothing else to
  return( InINF );         // do (except maybe complaining very loudly)
 else
  if( OOBase[ wh ] > 0 )   // a place is found
   return( wh );           // there are no problems, all done

 // wh is a basic item- - - - - - - - - - - - - - - - - - - - - - - - - - - -
 // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 // this means that *all* items of component wFi are either in base or not
 // removable, for otherwise we would have selected an item with OOBase > 0;
 // we cannot discard anything before having performed aggregation, but in
 // order to do so we also need to free some space for the Z[ wFi ]
 //
 // note: there is an easy case where z is "naturally" in the base without
 //       any aggregation: there is only one subgradient in base (for the
 //       component wFi), and therefore, its Mlt[] is == 1. however this
 //       can never happen here because it would mean vBPar2[ wFi ] == 1
 //       which is not permitted. the other case in which this could happen
 //       is that all the items in the bundle for component wF are
 //       constraints, but then aggregation would not be useful (in fact
 //       this is checked and reported as a failure)
 //
 // note: this also means that wh is the item in base with largest Alpha
 //
 // note: that since *all* items of this component are either in base or
 //       not removable, we can scan MBse[] for the items to be removed,
 //       possibly ignoring items with Mlt[] == 0 -- but in fact not doing
 //       it because there is not any

 if( z_formed )  // the aggregate of the iteration is in the bundle: it is
  return( wh );   // safe to replace wh with anything the oracle provides

 // a valid Z[ wFi ] is not already in: aggregation has to be performed,
 // with the combination of the items in base that the master gives [see
 // MasterProblemBlock::get_aggregate_combination()]: the diagonal items
 // with their multipliers divided by their sum, the diagonal mass
 // lambda - gamma_k, the individual lower bound of the component, which
 // takes gamma_k, contributing nothing. A vertical item is stronger than a
 // diagonal one, and an aggregate of vertical items is vertical, hence it
 // is only built when there is no diagonal item in the base at all, which
 // is the last resort

 if( ! MasterPB )
  return( wh );  // no master to query: fall back to the slot picked above

 const double lambda = MasterPB->get_lambda();
 if( ! std::isfinite( lambda ) )
  return( InINF );
 const double eps = aggregate_eps();

 // the master names a cut by the global bundle name it was add_cut()-ed
 // with, a C05Function a linearization by its position in the global pool
 std::vector< std::pair< int , double > > comb;
 bool vertical_aggregate =
  MasterPB->get_aggregate_combination( hard_k( wFi ) , comb , eps , true );

 // with lambda = 0, as with all the mass on the global lower bound, the
 // multipliers of the diagonal items are errors: the aggregate is vertical
 if( ( ! vertical_aggregate ) && ( lambda <= eps ) ) {
  double vert_theta = 0;
  for( auto & p : comb ) {
   p.second = 0;
   if( ! is_subgradient_global( Index( p.first ) ) ) {
    p.second = MasterPB->get_theta( hard_k( wFi ) , p.first );
    vert_theta += p.second;
    }
   }
  if( ! ( vert_theta > eps ) )
   comb.clear();
  for( auto & p : comb )
   p.second /= vert_theta;
  vertical_aggregate = true;
  }

 LinearCombination coeff;   // by position in the global pool
 LinearCombination zvert;   // the vertical items next to a diagonal one
 for( const auto & p : comb ) {
  if( p.second == 0 )
   continue;
  const auto name = Index( p.first );
  if( vertical_aggregate || is_subgradient_global( name ) )
   coeff.emplace_back( ItemVcblr[ name ].second , p.second );
  else
   zvert.emplace_back( name , p.second );
  }
 std::sort( coeff.begin() , coeff.end() );

 if( coeff.empty() )
  // all the mass is on the lower bounds: the items in base have zero
  // multiplier, so wh can be replaced without any aggregation
  return( wh );

 // a single item in the combination is its own aggregate: it is kept as it
 // is, as the aggregate of the iteration, and if it is wh another item in
 // base is freed in its place, a diagonal one first, items of the same kind
 // compared as above; its multiplier (that of a vertical item next to a
 // diagonal aggregate, or a null one) is lost
 if( coeff.size() == 1 ) {
  const auto zi = InvItemVcblr[ wFi ][ coeff.front().first ];
  OOBase[ zi ] = std::min( OOBase[ zi ] , SIndex( -1 ) );
  Zformed[ wFi ] = true;
  if( zi != wh )
   return( wh );
  Index wod = InINF;
  Index wov = InINF;
  double Aod = -Inf< double >();
  double Dov = -Inf< double >();
  for( auto i : InvItemVcblr[ wFi ] ) {
   if( ( i == wh ) || ( OOBase[ i ] != 0 ) )
    continue;
   if( is_subgradient_global( i ) ) {
    const auto ai = read_alpha_global( i );
    if( ( wod == InINF ) || ( ai > Aod ) ) {
     wod = i;
     Aod = ai;
     }
    }
   else {
    const double di = v_dist( i );
    if( ( wov == InINF ) || ( di > Dov ) ) {
     wov = i;
     Dov = di;
     }
    }
   }
  return( wod < InINF ? wod : wov );  // InINF if there is none
  }

 Index whZ = InINF;  // the position where Z[ wFi ] has to go
 if( ( ! vertical_aggregate ) && ( whisZ[ wFi ] < InINF ) &&
     ( whisZ[ wFi ] != wh ) && ( OOBase[ whisZ[ wFi ] ] >= 0 ) &&
     is_subgradient_global( whisZ[ wFi ] ) )
  whZ = whisZ[ wFi ];  // the last position of a diagonal one, unless it is
                       // the one freed or not removable
 else
  // the first item of the combination different from wh
  for( const auto & p : coeff )
   if( p.first != ItemVcblr[ wh ].second &&
       OOBase[ InvItemVcblr[ wFi ][ p.first ] ] >= 0 ) {
    whZ = InvItemVcblr[ wFi ][ p.first ];
    break;
    }

 if( whZ == InINF )  // there is no removable item apart from wh
  return( InINF );   // nothing else to do except complaining very loudly

 // the C05Function combines the linearizations into the one in the global
 // pool position of whZ, and the master gets it back from there as it gets
 // a new one [see add_to_bundle()], so that the row of the master is the
 // one in the pool
 const auto gpp = ItemVcblr[ whZ ].second;
 vertical_gone( whZ , eVrtFolded );
 inhibit_Modification( true );
 v_c05f[ wFi ]->store_combination_of_linearizations( coeff , gpp );
 inhibit_Modification( false );
 pool_changed( wFi , gpp );
 add_to_bundle( wFi , gpp );

 OOBase[ whZ ] = -1;  // it won't be removed in this iteration

 if( vertical_aggregate ) {
  Zformed[ wFi ] = true;  // the aggregate of the iteration is formed
  MPchgs = 2;              // a vertical row of the master has changed
  ++f_vrt.aggregates;
  f_vrt.aggregated += long( coeff.size() );

  BLOG( 2 , std::endl << "Vertical aggregation performed into " << whZ );

  return( wh );
  }

 whisZ[ wFi ] = whZ;      // Z[ wFi ] is in the bundle in position whZ
 Zvalid[ wFi ] = true;    // ... and it is valid
 Xtra[ whZ ] = 0;         // ... and it is no extra item
 ZVert[ wFi ] = std::move( zvert );  // the vertical items of the base

 BLOG( 2 , std::endl << "Aggregation performed into " << whZ );

 // at this point, Z[ wFi ] is in the bundle, hence it is safe to replace wh
 // with anything the oracle provides us

 return( wh );

 }  // end( BundleSolver::BStrategy )

/*--------------------------------------------------------------------------*/

Index BundleSolver::FindAPlace( Index wFi )
{
 // this method is used to return the index of an available position in the
 // bundle where to store a new item belonging to "component" wFi; if there
 // are no possible positions left, then InINF is returned
 //
 // note that positions in the bundle are not "reserved to components", so
 // the task of FindAPlace() is easy. it is the business of other parts of
 // the code to ensure that a component does not use more than its fair
 // share of positions in the bundle

 Index wh = InINF;

 if( ! FreList.empty() ) {       // there are deleted items
  wh = FreList.top();            // pick the one with smaller name
  if( wh >= get_max_name() )  // FreList has all items with "large" names
   FreList = {};                 // clear FreList
  else {                         // wh is a "small" name
   FreList.pop();                // take it away
   return( wh );                 // all done
   }
  }

 // if there are no deleted items (with suitably small names)
 if( get_max_name() < vBPar2.back() )  // ... but there is still space
  wh = get_max_name();                 // next name

 return( wh );

 }  // end( BundleSolver::FindAPlace )

/*--------------------------------------------------------------------------*/

bool BundleSolver::NeedsAlfa1( void )
{
 // Alfa1 is only used in Heuristic2 and in Kiwiel's control at a NS
 return( ( ( ( tSPar1 & 1 ) && ( ( tSPar1 & tSPHMsk1 ) == 64 ) ) ) ||
         ( ( ( tSPar1 & 2 ) && ( ( tSPar1 & tSPHMsk2 ) == 256 ) ) ) ||
         ( tSPar1 & kKwlTS ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

bool BundleSolver::NeedsScPr1( void )
{
 // ScPr1 is used by everyone save for Heuristic1
 return( ( ( ( tSPar1 & 1 ) && ( tSPar1 & tSPHMsk1 ) ) ) ||
         ( ( ( tSPar1 & 2 ) && ( tSPar1 & tSPHMsk2 ) ) ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

bool BundleSolver::NeedsG1( void )
{
 // G1 is only used in Heuristic4 and Heuristic5
 return( ( ( ( tSPar1 & 1 ) && ( ( tSPar1 & tSPHMsk1 ) == 192 ) ) ) ||
         ( ( ( tSPar1 & 2 ) && ( ( tSPar1 & tSPHMsk2 ) == 768 ) ) ) ||
         ( ( tSPar1 & 3 ) && ( tSPar1 & 1024 ) ) );
 }

/*--------------------------------------------------------------------------*/

void BundleSolver::UpdateHeuristicInfo( void )
{
 // if required, update the "aggregated" ScPr1, that is used in the t
 // heuristics, using the "representatives" of all components that have not
 // been compute()-d in the latest InnerLoop(); Alfa1 is left with the
 // components that have, as the error in Lambda of an older linearization
 // is not known without its scalar product with Lambda

 if( NeedsG1() )
  for( Index k = 0 ; k < NrFi ; ++k )
   if( ( ! CurrNrEvls[ k ] ) && ( whisG1[ k ] < InINF ) )
    ScPr1 += read_Gid_global( whisG1[ k ] );

 }  // end( UpdateHeuristicInfo )

/*--------------------------------------------------------------------------*/

void BundleSolver::guts_of_destructor( void )
{
 whisG1.clear();
 vStar.clear();

 LowerBound.clear();
 LwFiLmb.clear();
 UpFiLmb.clear();
 LwFiLmb1.clear();
 UpFiLmb1.clear();
 UpRifFi.clear();

 FiStatus.clear();

 CurrNrEvls.clear();

 Zvalid.clear();
 ZVert.clear();
 Zformed.clear();
 whisZ.clear();
 FreList = {};

 MaxItem.clear();
 FrFItem.clear();
 NrItems.clear();

 ItemVcblr.clear();

 OOBase.clear();
 Xtra.clear();

 LmbdBst.clear();
 Lambda1.clear();
 Lambda.clear();

 InvItemVcblr.clear();
 vBPar2.clear();
 f_max_name = 0;

 if( NrEasy ) {
  // the easy-component sub-Blocks remain owned by their Function Blocks;
  // MasterPB only keeps non-owning registrations while it is configured
  IsEasy.clear();
  NrEasy = 0;
  }

 LamVcblr.clear();

 v_local2global.clear();
 v_local2global.shrink_to_fit();
 Lambda2Idx.clear();
 v_ref_count.clear();
 v_ref_count.shrink_to_fit();
 f_sparse_lambda = false;

 v_c05f.clear();
 v_c05w.clear();

 f_member2cmp.clear();
 v_groups.clear();  // the members are not owned, the groups are

 // the master problem of the next Block has not got its linear part yet
 f_linear_part_set = false;

 }  // end( BundleSolver:guts_of_destructor )

/*--------------------------------------------------------------------------*/

void BundleSolver::aggregate_components( void )
{
 std::vector< Index > hard;
 hard.reserve( NrFi );
 for( Index k = 0 ; k < NrFi ; ++k )
  if( ! ( NrEasy && IsEasy[ k ] ) )
   hard.push_back( k );

 const Index nh = hard.size();
 const Index ng = std::clamp( Index( std::lround( 1 / CmpAggr ) ) ,
                              Index( 1 ) , nh );

 // the absolute accuracies that a group is given [see below]
 static constexpr std::array< idx_type , 3 > abs_acc_par = {
  C05Function::dblAbsAcc , C05Function::dblAAccLin ,
  C05Function::dblAAccMlt };
 if( ng >= nh )  // every group would be a single component
  return;

 // the position of each Variable in LamVcblr, which orders those of a group
 std::unordered_map< const ColVariable * , Index > pos;
 pos.reserve( LamVcblr.size() );
 for( Index i = 0 ; i < LamVcblr.size() ; ++i )
  pos.emplace( LamVcblr[ i ] , i );

 auto positions_of = [ & ]( C05Function * f ) {
  std::vector< Index > p( f->get_num_active_var() );
  for( Index i = 0 ; i < p.size() ; ++i )
   p[ i ] = pos.at( static_cast< ColVariable * >( f->get_active_var( i ) ) );
  return( p );
  };

 // the order of the components, which consecutive ones go together unless
 // they are dealt in turn; the random one is repeatable with the same seed
 switch( CmpAggrRule & 3 ) {
  case( 1 ): {  // by the norm of the linearization at the current point
   std::vector< double > nrm( NrFi , 0 );
   for( auto k : hard ) {
    auto f = v_c05f[ k ];
    const auto st = f->compute( true );
    if( ( st < Function::kOK ) || ( st >= Function::kError ) ||
        ( ! f->has_linearization( true ) ) )
     continue;  // no linearization: it goes first, with norm 0
    std::vector< Function::FunctionValue > g( f->get_num_active_var() );
    lin_coeffs( k , g.data() );
    double n2 = 0;
    for( auto gi : g )
     n2 += gi * gi;
    nrm[ k ] = std::sqrt( n2 );
    }
   std::stable_sort( hard.begin() , hard.end() ,
                     [ & ]( Index a , Index b ) {
                      return( nrm[ a ] < nrm[ b ] ); } );
   break;
   }
  case( 2 ):
  case( 3 ): {  // by the ordered set of the active Variable
   std::vector< std::vector< Index > > sup( NrFi );
   for( auto k : hard ) {
    sup[ k ] = positions_of( v_c05f[ k ] );
    std::sort( sup[ k ].begin() , sup[ k ].end() );
    }
   std::stable_sort( hard.begin() , hard.end() ,
                     [ & ]( Index a , Index b ) {
                      return( sup[ a ] < sup[ b ] ); } );
   break;
   }
  default: {
   std::mt19937 rg( CmpAggrSeed );
   std::shuffle( hard.begin() , hard.end() , rg );
   }
  }

 // dealing in turn is the same as taking consecutive ones in this order
 if( ( CmpAggrRule & 3 ) == 3 ) {
  // each group has the size it has below, and the next component goes to
  // the next group in turn that still has room
  std::vector< std::vector< Index > > grp( ng );
  std::vector< Index > room( ng );
  for( Index g = 0 ; g < ng ; ++g )
   room[ g ] = ( ( g + 1 ) * nh ) / ng - ( g * nh ) / ng;
  Index g = 0;
  for( auto k : hard ) {
   while( grp[ g ].size() == room[ g ] )
    g = ( g + 1 ) % ng;
   grp[ g ].push_back( k );
   g = ( g + 1 ) % ng;
   }
  hard.clear();
  for( auto & gr : grp )
   hard.insert( hard.end() , gr.begin() , gr.end() );
  }

 std::vector< C05Function * > n_c05f;
 std::vector< bool > n_IsEasy;
 std::vector< Index > n_vBPar2;
 std::vector< std::vector< Index > > n_map;
 n_c05f.reserve( ng + NrEasy );
 n_vBPar2.reserve( ng + NrEasy + 1 );
 n_map.reserve( ng + NrEasy );

 std::vector< Index > refs( LamVcblr.size() , 0 );
 if( auto z0 = zeroth_component() )
  for( auto p : positions_of( z0 ) )
   ++refs[ p ];

 // the groups, as equal in size as possible- - - - - - - - - - - - - - - - -
 for( Index g = 0 ; g < ng ; ++g ) {
  const Index first = ( g * nh ) / ng;
  const Index last = ( ( g + 1 ) * nh ) / ng;

  std::vector< C05Function * > members;
  std::vector< Index > vpos;
  Index gps = Inf< Index >();
  // the absolute accuracies of the group, the tightest of its members'
  std::array< double , 3 > acc;
  acc.fill( Inf< double >() );
  for( Index j = first ; j < last ; ++j ) {
   const auto k = hard[ j ];
   members.push_back( v_c05f[ k ] );
   const auto p = positions_of( v_c05f[ k ] );
   vpos.insert( vpos.end() , p.begin() , p.end() );
   gps = std::min( gps , vBPar2[ k ] );
   for( Index a = 0 ; a < 3 ; ++a )
    acc[ a ] = std::min( acc[ a ] ,
                         v_c05f[ k ]->get_dbl_par( abs_acc_par[ a ] ) );
   }

  // the union of the Variable of the members, in LamVcblr order
  std::sort( vpos.begin() , vpos.end() );
  vpos.erase( std::unique( vpos.begin() , vpos.end() ) , vpos.end() );

  std::vector< ColVariable * > vars( vpos.size() );
  for( Index i = 0 ; i < vpos.size() ; ++i ) {
   vars[ i ] = LamVcblr[ vpos[ i ] ];
   ++refs[ vpos[ i ] ];
   }

  for( auto m : members )
   f_member2cmp.emplace( m , n_c05f.size() );

  v_groups.push_back( std::make_unique< C05SumFunction >(
                            std::move( members ) , std::move( vars ) ) );
  // the group draws the combinations of linearizations it hands out from a
  // generator of its own: the seed is the one of the grouping, told apart by
  // the position of the group, so that two groups of the same size do not
  // draw the same sequence
  v_groups.back()->set_seed( unsigned( CmpAggrSeed ) +
                             unsigned( v_groups.size() ) );
  v_groups.back()->register_Observer( & f_grp_obs );

  // the errors of the members add up in the group: it gets the absolute
  // accuracies, which it shares out among them at each compute(), in
  // proportion to what they are worth or, with bit 2 of intCmpAggrRule, in
  // equal parts, and the bound on that of the multipliers that set_Block()
  // gives to every component holds for the group as well
  acc[ 2 ] = std::min( acc[ 2 ] , MltEps );
  for( Index a = 0 ; a < 3 ; ++a )
   if( acc[ a ] < Inf< double >() )
    v_groups.back()->set_par( abs_acc_par[ a ] , acc[ a ] );
  v_groups.back()->set_equal_shares( CmpAggrRule & 4 );

  n_c05f.push_back( v_groups.back().get() );
  n_IsEasy.push_back( false );
  n_vBPar2.push_back( gps );
  n_map.push_back( std::move( vpos ) );
  }

 // the easy components, in their order - - - - - - - - - - - - - - - - - - -
 for( Index k = 0 ; NrEasy && ( k < NrFi ) ; ++k )
  if( IsEasy[ k ] ) {
   n_c05f.push_back( v_c05f[ k ] );
   n_IsEasy.push_back( true );
   n_vBPar2.push_back( vBPar2[ k ] );
   auto p = positions_of( v_c05f[ k ] );
   for( auto i : p )
    ++refs[ i ];
   n_map.push_back( std::move( p ) );
   }

 // what set_Block() had computed per component- - - - - - - - - - - - - - -
 v_c05f = std::move( n_c05f );
 NrFi = v_c05f.size();
 if( NrEasy )
  IsEasy = std::move( n_IsEasy );

 Index total = 0;
 for( auto s : n_vBPar2 )
  total += s;
 n_vBPar2.push_back( total );
 vBPar2 = std::move( n_vBPar2 );

 InvItemVcblr.assign( NrFi , {} );
 for( Index k = 0 ; k < NrFi ; ++k )
  InvItemVcblr[ k ].resize( vBPar2[ k ] , InINF );

 // a component is dense only if it has every Variable in LamVcblr order
 f_sparse_lambda = ( f_lf && ( f_lf->get_num_active_var() != NumVar ) );
 for( Index k = 0 ; ( ! f_sparse_lambda ) && ( k < NrFi ) ; ++k ) {
  const auto & m = n_map[ k ];
  if( m.size() != NumVar )
   f_sparse_lambda = true;
  else
   for( Index i = 0 ; i < NumVar ; ++i )
    if( m[ i ] != i ) {
     f_sparse_lambda = true;
     break;
     }
  }

 if( f_sparse_lambda ) {
  if( f_qf )
   throw( std::logic_error(
       "BundleSolver::aggregate_components: the quadratic 0-th component "
       "is only supported with the dense Lambda, every Variable being "
       "active in each group in the same order" ) );

  v_local2global = std::move( n_map );
  for( auto & m : v_local2global )
   m.push_back( Inf< Index >() );

  Lambda2Idx.clear();
  for( Index i = 0 ; i < LamVcblr.size() ; ++i )
   Lambda2Idx.emplace( LamVcblr[ i ] , i );

  if( f_lf )
   for( auto & r : refs )
    ++r;
  v_ref_count = std::move( refs );
  }
 else {
  v_local2global.clear();
  Lambda2Idx.clear();
  v_ref_count.clear();
  }

 BLOG( 1 , std::endl << "BundleSolver: " << nh << " non-easy components "
           "aggregated into " << ng << std::endl );

 }  // end( BundleSolver::aggregate_components )

/*--------------------------------------------------------------------------*/

void BundleSolver::ReSetAlg( unsigned char RstLvl )
{
 if( ! ( RstLvl & RstAlg ) ) {  // reset algorithmic parameters - - - - - - -
  ParIter = 0;             // reset iterations count
  CSSCntr = CNSCntr = 0;   // ... comprised consecutive NS/SS count
  LastNS = false;          // the first evaluation follows no null step

  if( t != tInit ) {       // reset t
   t = tInit;
   tHasChgd = true;
   }
  f_t_ref_due = true;      // and its reference value [see intTScale]
  f_t_abs = false;

  // reset the dynamic number of fetched items
  if( BPar6 && ( BPar5 > 0 ) )
   aBP3 = BPar4;
  else
   aBP3 = BPar3;
  }

 // reset function values in Lambda, since they are changing
 std::fill( UpFiLmb.begin() , UpFiLmb.end() ,  INFshift );  // upper
 std::fill( LwFiLmb.begin() , LwFiLmb.end() , -INFshift );  // lower
 UpFiLmbdef = LwFiLmbdef = 0;             // ... at the current point
 f_global_LB = -INFshift;         // algorithmic global LB
 f_box_LB = -INFshift;            // and the one of box_lower_bound()
 f_encl_g.clear();                // and the minorant of the enclosure

 if( RstLvl & RstCrr ) {  // get an initial point - - - - - - - - - - - - - -
  // note that the thusly constructed Master Problem assumes the stability
  // centre to be all-0, in particular when constructing the Lagrangian costs
  // of the easy components, so if that's not happening the right value has
  // to be explicitly passed

  for( Index i = 0 ; i < NumVar ; ++i )
   Lambda[ i ] = LamVcblr[ i ]->get_value();

  bool nonzero = false;
  for( Index i = 0 ; i < NumVar ; ++i )
   if( Lambda[ i ] ) { nonzero = true; break; }

  if( nonzero ) {
   // shift the stability centre to Lambda: oldLambda == 0 by
   // construction. UpRifFi is still all-0 at this point (no function
   // has been evaluated yet), so the per-component F_k( x_bar ) cache
   // installed inside MasterPB starts at 0; subsequent set_reference()
   // calls after the first SS will refresh both x_bar and F_k( x_bar )
   // atomically
   set_master_reference();
   Fi0Lmb = INFshift;  // the value of the linear part must be computed
   }
  else  // Lambda was all-0 anyway
   Fi0Lmb = 0;  // then the value of the linear part is quite obvious ...
  }
 else {                   // reset the current point to all-0 - - - - - - - -
  // note that the thusly constructed Master Problem precisely assumes
  // the stability centre to be all-0, in particular when constructing the
  // Lagrangian costs of the easy components, so that's fine as it is
  Lambda.assign( NumVar , 0 );
  // "tell" this to the ColVariable of the C05Function(s)
  for( Index i = 0 ; i < NumVar ; ++i )
   LamVcblr[ i ]->set_value( 0 );
  Fi0Lmb = 0;  // then the value of the linear part is quite obvious ...

  // Seed / refresh the master reference cache. Lambda has just been
  // reset to 0 so x_bar moves to 0 too; the per-component F_k( x_bar )
  // values, on the other hand, are *not* known at this point (Fi(.)
  // has not been re-evaluated since the previous compute()). To keep
  // the cuts still living in the bundle (from a previous compute())
  // consistent with the new x_bar, we re-use whatever F values
  // MasterPB has cached: this yields a pure x_bar shift (delta =
  // A . ( x_new - x_old )) on every stored b[ i ], with no spurious
  // dF jolt that would otherwise corrupt their lin-error meaning.
  // The "true" F_k( 0 ) will be installed at the next SS / NS via
  // GotoLambda1 / GotoLambda's set_reference call once Fi(.) has been
  // evaluated. At the very first ever compute() call the bundle is
  // empty and the cached values default to 0, so the same code path
  // also serves as initial seeding
  if( MasterPB ) {
   std::vector< double > F_hard;
   F_hard.reserve( NrFi );
   int hard_idx = 0;
   for( Index k = 0 ; k < NrFi ; ++k ) {
    if( NrEasy && IsEasy[ k ] )
     continue;
    F_hard.push_back( MasterPB->get_F_at_x_bar( hard_idx++ ) );
    }
   MasterPB->set_reference( Lambda , F_hard );
   }
  }

 // the starting point is not written by the master, which is why it may
 // be out of the feasible set of the Constraint
 f_lc_lmb_ok = in_X( Lambda );

 }  // end( BundleSolver::ReSetAlg )

/*--------------------------------------------------------------------------*/

void BundleSolver::Delete( Index i , bool ModDelete )
{
 // deletes from the bundle the item in position i
 //
 // ModDelete == true means that this is called in response of a Modification
 // where the linearization has been removed from the global pool
 //
 // whatever BPar7 says, no linearization is physically deleted here inside,
 // this has to be done by the caller (if needed)

 vertical_gone( i , ModDelete ? eVrtDeleted : eVrtRemoved );

 Index k = ItemVcblr[ i ].first;

 // check if this item was the "representative" for its component - - - - - -

 if( whisG1[ k ] == i )  // it is the representative of k
  whisG1[ k ] = InINF;   // a new representative is needed

 // check if this item was the z* for its component - - - - - - - - - - - - -

 if( whisZ[ k ] == i ) {  // it is the aggregate subgradient of k
  whisZ[ k ] = InINF;     // no aggregate subgradient is in the bundle
  Zvalid[ k ] = false;    // a fortiori, no valid one
  }

 // delete the item from the MP - - - - - - - - - - - - - - - - - - - - - - -

 remove_cut_global( i );

 BLOG( 2 , std::endl << "Item " << i << " removed" );

 // bookkeeping of internal data structures - - - - - - - - - - - - - - - - -
 // note that any item whose name is >= get_max_name() is surely not in
 // the bundle (master problem), and therefore it need not be in FreList

 Index MxNm = get_max_name();
 if( i < MxNm )
  FreList.push( i );

 OOBase[ i ] = Inf< SIndex >();
 --NrItems[ k ];
 --NrItems[ NrFi ];

 // FormD() may delete an item as part of its emergency recovery and solve
 // the master again at once: if this was the last cut of a component, it
 // may need its fictitious bound now, unless the removal of the cut from
 // the master waits [see remove_deferred_cuts()]
 if( ! f_defer_cuts )
  sync_fictitious_LB();

 // remove from the global pool: the removal is "hard" if either BPar7 says
 // so, or the linearization had been deleted anyway

 remove_from_global_pool( k , ItemVcblr[ i ].second ,
                          ( pool_mode() == 3 ) || ModDelete );
 ItemVcblr[ i ].second = InINF;

 // check if compacting FreList is appropriate- - - - - - - - - - - - - - - -
 // the issue with having indices of "free" position in the bundle stored in
 // a priority_queue is the following: if the bundle gets "full", but then is
 // "emptied", FreList may end up containing "many" elements, and in
 // particular elements that are >= get_max_name(), which therefore are
 // useless since they are obviously not in the bundle. the check above tries
 // to avoid that, but it may clearly fail (say, if small items are deleted
 // before large ones). checking if there are items with name >=
 // get_max_name() in FreList and deleting them is not cheap. the only
 // easy-to-check case is the one where FreList.size() > get_max_name():
 // if this happens, FreList is cleared and re-initialized

 if( FreList.size() > MxNm ) {
  FreList = {};
  for( Index h = 0 ; h < MxNm ; ++h )
   if( ItemVcblr[ h ].second == InINF )
    FreList.push( h );
  }
 }  // end( BundleSolver::Delete )

/*--------------------------------------------------------------------------*/

void BundleSolver::UpdtaBP3( void )
{
 if( BPar5 == 0 )
  return;

 // the new value is computed as a signed one and only then clipped to
 // [ intBPar4 , intBPar3 ], since with dblBPar5 < 0 it may be negative
 double nBP3 = double( aBP3 );
 const double base = BPar5 > 0 ? double( BPar4 ) : double( BPar3 );
 const bool finite_up = ( UpFiLmb[ NrFi ] < INFshift );

 switch( BPar6 ) {
  case( 4 ):
   if( finite_up )
    nBP3 = base + std::trunc( BPar5 / std::log10( EpsU / RelAcc ) );
   break;
  case( 3 ):
   if( finite_up )
    nBP3 = base + std::trunc( BPar5 / std::sqrt( EpsU / RelAcc ) );
   break;
  case( 2 ):
   if( finite_up )
    nBP3 = base + std::trunc( BPar5 * ( RelAcc / EpsU ) );
   break;
  case( 1 ):  // every max{ | dblBPar5 | , 1 } iterations
   if( ! ( ParIter % std::max( Index( std::abs( BPar5 ) ) , Index( 1 ) ) ) )
    nBP3 += ( BPar5 > 0 ? 1 : -1 );
  }

 if( std::isnan( nBP3 ) )
  return;

 if( nBP3 > double( BPar3 ) )
  aBP3 = BPar3;
 else
  if( nBP3 < double( BPar4 ) )
   aBP3 = BPar4;
  else
   aBP3 = Index( nBP3 );

 }  // end( BundleSolver::UpdtaBP3 )

/*--------------------------------------------------------------------------*/

bool BundleSolver::IsOptimal( double eps ) const
{
 if( ! RifeqFi )    // the linearization errors are not "properly computed"
  return( false );  // no way one can detect optimality

 if( eps <= 0 )
  eps = RelAcc;

 // a true global lower bound [see set_valid_lower_bound() in Block.h]
 // within the accuracy of the value at the centre proves it optimal, with
 // no need of z* nor of the bundle
 if( TrueLB && ( UpFiLmb.back() < INFshift ) ) {
  c_VarValue lerr = max_error( eps );
  if( ( lerr < INFshift ) && ( UpFiLmb.back() - LowerBound.back() <= lerr ) )
   return( true );
  }

 // the global lower bound that the call has found when it started, kept
 // through the changes [see intRstAlg], is that of the stop of a previous
 // call, whence within the accuracy of the value at the centre the centre
 // is optimal as much as it was there; below it by more than the accuracy
 // the value disproves it, and it says nothing
 if( ( f_kept_LB > -INFshift ) && ( UpFiLmb.back() < INFshift ) ) {
  c_VarValue lerr = max_error( eps );
  if( ( lerr < INFshift ) &&
      ( std::abs( UpFiLmb.back() - f_kept_LB ) <= lerr ) )
   return( true );
  }

 if( vStar.back() >= INFshift )  // some components have no subgradients
  return( false );               // no way one can detect optimality

 // while the bundle is empty t is temporarily set by dbltEmpty [see
 // FormD()], and Prevt holds the value to be restored as soon as every
 // hard component has a subgradient. With tMinor the step is null, hence z*
 // and Sigma are zero because of the stabilization and not because the
 // point is optimal: reading them as optimality certifies whatever point the
 // algorithm happens to be at, which is how an unbounded problem got
 // declared solved once a previous call had emptied the bundle. The same
 // holds when t was at tMinor already, so that Prevt has not been set
 // (e.g., the radius of the trust region after a sequence of null steps)
 if( ( ! std::isnan( Prevt ) ) ||
     ( ( NrEasy < NrFi ) && MasterPB && MasterPB->is_bundle_empty() ) )
  return( false );

 c_VarValue err = max_error( eps );
 if( err >= INFshift )
  return( false );

 // A significantly negative aggregate linearization error is inconsistent
 // with a valid cutting-plane model and must not trigger optimality. Let the
 // noise-reduction logic in compute() increase t and re-solve the master.
 // In the primal proximal master Sigma* is negative also because of the gap
 // that its Solver has left, which says nothing about the model: what has
 // not to be negative is then D*_t( z^o ) + Sigma^o of the optimal
 // multipliers, which is at most DST + Sigma* + gap [see f_z_err]
 if( ( f_z_err > 0 ? DST + Sigma + f_mp_gap : Sigma ) < - err )
  return( false );

 // A norm tolerance alone is not an objective-accuracy certificate. Also
 // exclude a zero synthesized from an unavailable projection aggregate. The
 // pure level master with lambda fixed is a proximal one, whose aggregate
 // is that of the tests below [see LevelIsProximal()]; otherwise the pair
 // ( z* , Sigma ) of the level master, divided by the multiplier of the
 // level row, is an aggregate as well, valid on the whole space, and the
 // test with t* certifies the centre as that of the proximal master does;
 // not at the initial probe, whose stop has to come with the lower bound
 // it declares [see level_gap_closed()], which the next call starts from
 if( master_stabilization() == MasterProblemBlock::kLevel ) {
  if( level_gap_closed() )
   return( true );
  if( ! LevelIsProximal() )
   return( f_aggregate_valid && MasterPB &&
           ( ! MasterPB->has_initial_level_objective() ) &&
           ( tStar > 0 ) && ( DSTS + Sigma <= err ) );
  }

 // the bound of box_lower_bound() is a true one: within err of the value
 // at the centre, the centre is optimal whatever z* is
 if( ( f_box_LB > -INFshift ) && ( UpFiLmb.back() < INFshift ) &&
     ( UpFiLmb.back() - f_box_LB <= err ) )
  return( true );

 // with the gap of the primal proximal master the tests are on the
 // aggregate z^o of its optimal solution [see f_z_err], whose norm is
 // within s of that of z*: D_{t*}( z^o ) + Sigma^o is at most
 // DST + Sigma* + gap + ( t* - t ) || z^o ||^2 / 2, with the largest norm
 // if t* > t and the smallest otherwise, and Sigma^o is at most
 // DST + Sigma* + gap - t || z^o ||^2 / 2 with the smallest; with no gap
 // these are DSTS + Sigma* and Sigma*
 if( f_z_err > 0 ) {
  const double ts = f_t_step;
  const double s = std::sqrt( 2 * t * f_mp_gap ) / ts;
  const double nz = NrmZ2;
  const double lo = std::max( nz - s , 0.0 );
  const double B = DST + Sigma + f_mp_gap;
  const double ats = std::abs( tStar );
  if( tStar > 0 ) {
   const double q = ats >= ts ? B + ( ats - ts ) * ( nz + s ) * ( nz + s ) / 2
                              : B - ( ts - ats ) * lo * lo / 2;
   if( q <= err )
    return( true );
   }
  return( ( B - ts * lo * lo / 2 <= err ) && ( NrmZFctr < INFshift ) &&
          ( NrmZ + f_z_err <= NrmZFctr * NZEps ) );
  }

 if( ( tStar > 0 ) && ( DSTS + Sigma <= err ) )
  return( true );

 return( ( Sigma <= err ) &&
         ( NrmZFctr < INFshift ) && ( NrmZ <= NrmZFctr * NZEps ) );

 }  // end( BundleSolver::IsOptimal )

/*--------------------------------------------------------------------------*/

BundleSolver::VarValue BundleSolver::box_lower_bound( void )
{
 // the model at the trial point y* = Lambda + d* is M = UpFiLmb + v*, and
 // the master gives a subgradient z* of the model plus the indicator of the
 // box at y*; hence, for each Lambda in the box
 //
 //   f( Lambda ) >= M + < z* , Lambda - y* >
 //               >= M - sum_i | z*_i | max | Lambda_i - y*_i |
 //
 // with the max over the bounds of Lambda_i, which is finite if every i
 // with z*_i != 0 has finite bounds (Hölder with the 1-norm and the
 // INF-norm). z* is - d* / t in the proximal master (the mass of the rows
 // dividing it in the dual one) and the part of the multipliers of the box
 // that belongs to the trust region under kTrustRegion [see
 // get_z_vector()]. With BoxLB > 0 the normals of the box are taken out of
 // z*, which leaves the aggregate c of the rows: M + < c , Lambda - y* > is
 // below f everywhere, above the former on the box, and its minimum on the
 // box is taken coordinate by coordinate [see intBoxLB]. The level, doubly
 // stabilized and integer masters have their own bounds, and are not
 // covered
 if( ( ! MasterPB ) || ( ! RifeqFi ) || ( ! f_int_var.empty() ) )
  return( -INFshift );
 if( ( UpFiLmb.back() >= INFshift ) || ( vStar.back() >= INFshift ) )
  return( -INFshift );
 if( Sigma < - max_error() )  // the model is not below f
  return( -INFshift );

 const bool trust_region = ( trust_region_radius() > 0 );
 if( ( ! trust_region ) &&
     ( ( master_stabilization() != MasterProblemBlock::kProximal ) ||
       UsesPureLevelStabilization() ) )
  return( -INFshift );

 const auto d = MasterPB->get_d_vector();
 if( d.size() != NumVar )
  return( -INFshift );

 std::vector< double > s;
 if( trust_region )
  s = MasterPB->get_z_vector();
 else {
  // d* = - t~ z* [see MasterProblemBlock::get_step_scale()]
  const double scale = MasterPB->get_step_scale();
  if( ! ( ( scale > 0 ) && std::isfinite( scale ) ) )
   return( -INFshift );
  s.resize( NumVar );
  for( Index i = 0 ; i < NumVar ; ++i )
   s[ i ] = - d[ i ] / scale;
  }
 if( s.size() != NumVar )
  return( -INFshift );

 // M is the value at y* of the aggregated linearization, which is that of
 // the model only if the master is solved exactly
 const VarValue M = UpFiLmb.back() +
  std::min( vStar.back() - f_mp_viol - f_mp_gap , VarValue( 0 ) );

 if( BoxLB == 0 ) {
  VarValue holder = 0;
  for( Index i = 0 ; i < NumVar ; ++i ) {
   if( s[ i ] == 0 )
    continue;
   const auto & bounds = box_of( i );
   const double y = Lambda[ i ] + d[ i ];
   const double w = std::max( std::abs( bounds.second - y ) ,
                              std::abs( y - bounds.first ) );
   if( ! std::isfinite( w ) )
    return( -INFshift );
   holder += std::abs( s[ i ] ) * w;
   }
  return( M - holder );
  }

 // c = z* + lo - up, the aggregate of the rows; if the master does not give
 // the normals of the box, c = z* and the bound by sign is still valid
 {
  std::vector< double > lo , up;
  if( MasterPB->get_box_multipliers( lo , up ) &&
      ( lo.size() == NumVar ) && ( up.size() == NumVar ) )
   for( Index i = 0 ; i < NumVar ; ++i )
    s[ i ] += lo[ i ] - up[ i ];
  }
 const auto & c = s;

 // min over [ L_i , U_i ] of g x_i, - INF if g points to an infinite side
 const auto min_lin = [ this ]( Index i , double g ) -> double {
  if( g == 0 )
   return( 0 );
  const auto & bounds = box_of( i );
  const double b = ( g > 0 ) ? bounds.first : bounds.second;
  return( std::isfinite( b ) ? g * b : - Inf< double >() );
  };

 // the coordinates with exactly one infinite side, where an enclosure may
 // bound the minima: +1 if the finite side is L_i, -1 if U_i, 0 otherwise;
 // a free coordinate gives 2
 const auto one_side = [ this ]( Index i ) -> int {
  const auto & bounds = box_of( i );
  const bool fl = std::isfinite( bounds.first );
  const bool fu = std::isfinite( bounds.second );
  if( fl && fu )
   return( 0 );
  if( fl )
   return( 1 );
  if( fu )
   return( -1 );
  return( 2 );
  };

 // the radius R / min_J | g_j | of the enclosure of the minorant
 // a + < g , Lambda > [see intBoxLB], + INF if it gives none
 const auto enclosure = [ & ]( const std::vector< double > & g , VarValue a ,
                               VarValue & R ) -> double {
  R = UpFiLmb.back() - a;
  double gmin = Inf< double >();
  for( Index i = 0 ; i < NumVar ; ++i ) {
   const int side = one_side( i );
   if( ( side == 2 ) && ( g[ i ] != 0 ) )
    return( Inf< double >() );
   if( ( side == 1 ) || ( side == -1 ) ) {
    if( side * g[ i ] < 0 )
     return( Inf< double >() );
    if( g[ i ] != 0 ) {  // in J
     const auto & bounds = box_of( i );
     R -= g[ i ] * ( side == 1 ? bounds.first : bounds.second );
     gmin = std::min( gmin , std::abs( g[ i ] ) );
     continue;
     }
    }
   const double m = min_lin( i , g[ i ] );
   if( ! std::isfinite( m ) )
    return( Inf< double >() );
   R -= m;
   }
  if( ( ! ( R >= 0 ) ) || ( gmin >= Inf< double >() ) )
   return( Inf< double >() );
  return( R / gmin );
  };

 if( BoxLB == 2 ) {
  // the current aggregate is the minorant M + < c , Lambda - y* >: keep it
  // if it gives a tighter enclosure than the one kept
  VarValue a = M;
  for( Index i = 0 ; i < NumVar ; ++i )
   a -= c[ i ] * ( Lambda[ i ] + d[ i ] );
  VarValue Rn , Ro;
  const double qn = enclosure( c , a , Rn );
  if( qn < Inf< double >() ) {
   double qo = Inf< double >();
   if( f_encl_g.size() == NumVar )
    qo = enclosure( f_encl_g , f_encl_a , Ro );
   if( qn < qo ) {
    f_encl_g = c;
    f_encl_a = a;
    }
   }
  }

 VarValue bound = M;
 VarValue R = 0;
 if( ( BoxLB == 2 ) && ( f_encl_g.size() == NumVar ) &&
     ( enclosure( f_encl_g , f_encl_a , R ) < Inf< double >() ) ) {
  // over { Lambda in the box : sum_J | g_j | | Lambda_j - B_j | <= R }
  double ratio = 0;
  for( Index i = 0 ; i < NumVar ; ++i ) {
   const double y = Lambda[ i ] + d[ i ];
   const int side = one_side( i );
   if( ( ( side == 1 ) || ( side == -1 ) ) && ( f_encl_g[ i ] != 0 ) ) {
    const auto & bounds = box_of( i );
    bound += c[ i ] * ( ( side == 1 ? bounds.first : bounds.second ) - y );
    ratio = std::min( ratio , side * c[ i ] / std::abs( f_encl_g[ i ] ) );
    continue;
    }
   const double m = min_lin( i , c[ i ] );
   if( ! std::isfinite( m ) )
    return( -INFshift );
   bound += m - c[ i ] * y;
   }
  return( bound + R * ratio );
  }

 for( Index i = 0 ; i < NumVar ; ++i ) {
  const double m = min_lin( i , c[ i ] );
  if( ! std::isfinite( m ) )
   return( -INFshift );
  bound += m - c[ i ] * ( Lambda[ i ] + d[ i ] );
  }
 return( bound );

 }  // end( BundleSolver::box_lower_bound )

/*--------------------------------------------------------------------------*/

void BundleSolver::FModChg( VarValue shift , Index wFi )
{
 if( ( ! std::isnan( shift ) ) && ( ! f_convex ) )
  shift = - shift;

 // the values of the component are those of its Function times its weight
 if( std::isfinite( shift ) )
  shift *= cw( wFi );

 if( shift == INFshift ) {      // function changed monotonically up
  if( UpFiLmb[ wFi ] < INFshift ) {
   UpFiLmb[ wFi ] = INFshift;   // reset upper function value for component
   --UpFiLmbdef;                // one less known
   }
  if( UpFiLmb.back() < INFshift ) {
   UpFiLmb.back() = INFshift;   // reset total upper function value
   --UpFiLmbdef;                // one less known
   }
  UpFiBest = INFshift;          // comprised best one
  reset_level_stabilization();  // the level target is an absolute function
  return;                       // value, so it means nothing any more
  }

 if( shift == -INFshift ) {     // function changed monotonically dn
  if( LwFiLmb[ wFi ] > -INFshift ) {
   LwFiLmb[ wFi ] = -INFshift;  // reset lower function value for component
   --LwFiLmbdef;                // one less known
   }
  if( LwFiLmb.back() > -INFshift ) {
   LwFiLmb.back() = -INFshift;  // reset total lower function value
   --LwFiLmbdef;                // one less known
   }
  f_global_LB = -INFshift;      // global LB no longer valid
  f_box_LB = -INFshift;
  f_encl_g.clear();
  reset_level_stabilization();  // and so is the level target
  return;
  }

 if( std::isnan( shift ) ) {    // function changed unpredictably
  if( UpFiLmb[ wFi ] < INFshift ) {
   UpFiLmb[ wFi ] = INFshift;   // reset upper function value for component
   --UpFiLmbdef;                // one less known
   }
  if( UpFiLmb.back() < INFshift ) {
   UpFiLmb.back() = INFshift;   // reset total upper function value
   --UpFiLmbdef;                // one less known
   }
  UpFiBest = INFshift;          // and of course best one
  if( LwFiLmb[ wFi ] > -INFshift ) {
   LwFiLmb[ wFi ] = -INFshift;  // reset lower function value for component
   --LwFiLmbdef;                // one less known
   }
  if( LwFiLmb.back() > -INFshift ) {
   LwFiLmb.back() = -INFshift;  // reset total lower function value
   --LwFiLmbdef;                // one less known
   }
  f_global_LB = -INFshift;      // global LB no longer valid
  f_box_LB = -INFshift;
  f_encl_g.clear();
  reset_level_stabilization();  // and so is the level target
  return;
  }

 // function changed by shift: just update everything

 if( UpFiLmb[ wFi ] < INFshift )
  UpFiLmb[ wFi ] += shift;

 if( UpFiLmb.back() < INFshift )
  UpFiLmb.back() += shift;

 if( UpRifFi[ wFi ] < INFshift )
  UpRifFi[ wFi ] += shift;

 if( UpRifFi.back() < INFshift )
  UpRifFi.back() += shift;

 if( UpFiBest < INFshift )
  UpFiBest += shift;

 if( LwFiLmb[ wFi ] > -INFshift )
  LwFiLmb[ wFi ] += shift;

 if( LwFiLmb.back() > -INFshift )
  LwFiLmb.back() += shift;

 f_global_LB += shift;
 if( f_box_LB > -INFshift )
  f_box_LB += shift;
 f_encl_a += shift;

 /* The level target and the lower bound it rests on are absolute function
  * values, so a known shift moves them along with everything else: leaving
  * them where they were would keep the master aiming at a value the
  * function no longer takes. */

 if( f_level_value < INFshift )
  f_level_value += shift;
 if( f_level_LB > -INFshift )
  f_level_LB += shift;
 install_level_stabilization();

 }  // end( BundleSolver::FModChg )

/*--------------------------------------------------------------------------*/

void BundleSolver::FModChg( VarValue lo , VarValue hi , Index wFi )
{
 // the cases that a single shift says [see FModChg( shift , wFi )]
 if( ( lo == hi ) && std::isfinite( lo ) ) {
  FModChg( lo , wFi );
  return;
  }
 if( ( lo <= -INFshift ) && ( hi >= INFshift ) ) {
  FModChg( NaNshift , wFi );
  return;
  }
 if( ( lo == 0 ) && ( hi >= INFshift ) ) {
  FModChg( INFshift , wFi );
  return;
  }
 if( ( lo <= -INFshift ) && ( hi == 0 ) ) {
  FModChg( -INFshift , wFi );
  return;
  }

 if( ! f_convex ) {  // the function minimized is - f
  const auto t = lo;
  lo = - hi;
  hi = - t;
  }

 // the values of the component are those of its Function times its weight,
 // which is not negative
 if( lo > -INFshift )
  lo *= cw( wFi );
 if( hi < INFshift )
  hi *= cw( wFi );

 // the upper estimates move by hi if it is finite, and the reference values
 // with them, so that the linearization errors are still computed w.r.t. the
 // upper estimate at the stability centre
 if( hi < INFshift ) {
  if( UpFiLmb[ wFi ] < INFshift )
   UpFiLmb[ wFi ] += hi;
  if( UpFiLmb.back() < INFshift )
   UpFiLmb.back() += hi;
  if( UpRifFi[ wFi ] < INFshift )
   UpRifFi[ wFi ] += hi;
  if( UpRifFi.back() < INFshift )
   UpRifFi.back() += hi;
  if( UpFiBest < INFshift )
   UpFiBest += hi;
  }
 else
  UpFiBest = INFshift;

 // they are no longer known if hi is not finite, and are dropped also if the
 // component is anyway computed at the stability centre by the next call
 // [see reevaluate_centre()], as its value there is then known exactly
 if( ( hi >= INFshift ) ||
     ( reevaluates_centre( SCalls ) &&
       ( ! ( NrEasy && IsEasy[ wFi ] ) ) ) ) {
  if( UpFiLmb[ wFi ] < INFshift ) {
   UpFiLmb[ wFi ] = INFshift;
   --UpFiLmbdef;
   }
  if( UpFiLmb.back() < INFshift ) {
   UpFiLmb.back() = INFshift;
   --UpFiLmbdef;
   }
  }

 // the lower estimates, at a point and global, move by lo if it is finite
 if( lo > -INFshift ) {
  if( LwFiLmb[ wFi ] > -INFshift )
   LwFiLmb[ wFi ] += lo;
  if( LwFiLmb.back() > -INFshift )
   LwFiLmb.back() += lo;
  if( f_global_LB > -INFshift )
   f_global_LB += lo;
  if( f_box_LB > -INFshift )
   f_box_LB += lo;
  f_encl_a += lo;
  }
 else {
  if( LwFiLmb[ wFi ] > -INFshift ) {
   LwFiLmb[ wFi ] = -INFshift;
   --LwFiLmbdef;
   }
  if( LwFiLmb.back() > -INFshift ) {
   LwFiLmb.back() = -INFshift;
   --LwFiLmbdef;
   }
  f_global_LB = -INFshift;
  f_box_LB = -INFshift;
  f_encl_g.clear();
  }

 // the level target is an absolute value that the function may no longer
 // take: it is set anew, from the lower bound kept if any
 reset_level_stabilization();

 }  // end( BundleSolver::FModChg( lo , hi ) )

/*--------------------------------------------------------------------------*/

void BundleSolver::remove_from_global_pool( Index k , Index i , bool hard )
{
 // update InvItemVcblr and all the associated fields to the fact that the
 // linearization currently in position i of the global pool of component k
 // is removed; actually, there may as well not be any linearization in
 // position i already
 //
 // the removal is "hard" (meaning the linearization is actually deleted) if
 // hard == true, and "soft" (the linearization is kept in the global pool
 // but deleted from the bundle) otherwise
 //
 // the actual removal from the global pool is not handled here

 InvItemVcblr[ k ][ i ] = hard ? InINF : vBPar2.back();
 while( MaxItem[ k ] && ( InvItemVcblr[ k ][ MaxItem[ k ] - 1 ] == InINF ) )
  --MaxItem[ k ];
 if( i < FrFItem[ k ] )   // creating a new "hole" before the FrFItem
  FrFItem[ k ] = i;       // this is the new FrFItem
 else                     // deleting something that may be FrFItem
  while( FrFItem[ k ] &&
         ( InvItemVcblr[ k ][ FrFItem[ k ] - 1 ] >=
                                ( pool_mode() ? vBPar2.back() : InINF ) ) )
   --FrFItem[ k ];

 }  // end( BundleSolver::remove_from_global_pool )

/*--------------------------------------------------------------------------*/

Index BundleSolver::find_place_in_global_pool( Index k )
{
 // returns a suitable position in the global pool of component k, or InINF
 // if there is no free space

 if( FrFItem[ k ] < vBPar2[ k ] )  // there are free positions
  return( FrFItem[ k ] );          // return the first of them

 // if there are no free positions but there are less items in the bundle
 // (for component k) than the size of the global pool, there must be a
 // some linearization in the global pool that is not in the bundle: find
 // and return the first one (smallest position)
 Index gpp = InINF;
 if( NrItems[ k ] < vBPar2[ k ] )
  for( Index i = 0 ; i < MaxItem[ k ] ; ++i )
   if( InvItemVcblr[ k ][ i ] >= vBPar2.back() ) {
    gpp = i;
    break;
    }

 return( gpp );

 }  // end( BundleSolver::find_place_in_global_pool )

/*--------------------------------------------------------------------------*/

void BundleSolver::add_to_global_pool( Index k , Index i , Index wh )
{
 // update ItemVcblr, InvItemVcblr and all the associated fields the to fact
 // that the linearization in position i in the global global_pool of
 // component k will be kept in the bundle at position wh; if wh == InINF,
 // this means the linearization is in the global pool but not in the bundle
 //
 // the actual addition to the global pool is not handled here

 if( wh < InINF ) {
  ItemVcblr[ wh ].first = k;
  ItemVcblr[ wh ].second = i;
  InvItemVcblr[ k ][ i ] = wh;
  if( wh + 1 > f_max_name )
   f_max_name = wh + 1;
  }
 else
  InvItemVcblr[ k ][ i ] = vBPar2.back();

 if( i >= MaxItem[ k ] )
  MaxItem[ k ] = i + 1;

 while( ( FrFItem[ k ] < MaxItem[ k ] ) &&
        ( InvItemVcblr[ k ][ FrFItem[ k ] ] <
                                ( pool_mode() ? vBPar2.back() : InINF ) ) )
  ++FrFItem[ k ];

 }  // end( BundleSolver::add_to_global_pool( k , i , wh ) )

/*--------------------------------------------------------------------------*/

void BundleSolver::reload_component_bundle( Index k )
{
 for( Index i = 0 ; i < MaxItem[ k ] ; ++i )
  if( InvItemVcblr[ k ][ i ] < vBPar2.back() )
   add_to_bundle( k , i );
}

/*--------------------------------------------------------------------------*/

void BundleSolver::add_to_bundle( Index k , Index i )
{
 // add to the bundle (master problem) the item corresponding to the
 // linearization to be found at position i in the global pool of component
 // k; this assumes that the linearization is already there in the global
 // pool. if InvItemVcblr[ k ][ i ] < vBPar2.back(), i.e., the item is
 // already in the bundle, then it is replaced, otherwise it is added
 //
 // note that CheckSubG() or CheckCnst() need be called, but even if the
 // item is identical to some in the bundle already this information is
 // ignored and the item is inserted anyway; hence, if the check is active,
 // it is temporarily deactivated (and then re-activated)

 auto wh = InvItemVcblr[ k ][ i ];
 if( wh >= vBPar2.back() ) {  // the item is not there already
  wh = FindAPlace( k );       // find a "free" spot in the bundle
  if( wh == InINF )           // one must be there
   throw( std::logic_error(
              "BundleSolver::add_to_bundle: "
              "no space found in the bundle" ) );

  ++NrItems[ k ];              // keep count
  ++NrItems[ NrFi ];
  add_to_global_pool( k , i , wh );  // update dictionaries
  }
 else                          // the item is there already
  remove_cut_global( wh );       // remove it so that it can be replaced

 // the linearization in the global Variable: in sparse mode the C05Function
 // gives its coefficients in its own Variable, which are scattered to their
 // global slots through v_local2global[ k ]
 // New global coordinates are deliberately appended to the master only
 // after all pending cut additions/replacements: their coefficients are
 // installed by append_pending_variables() as PFB columns, hence they are
 // left out here [see master_cut()]
 std::vector< double > G1;
 if( f_sparse_lambda ) {
  const Index loc_NV = v_c05f[ k ]->get_num_active_var();
  std::vector< double > Gk( loc_NV );
  lin_coeffs( k , Gk.data() ,
                                               Range( 0 , loc_NV ) , i );
  G1 = master_cut( k , Gk.data() , loc_NV );
  }
 else {
  G1.resize( NumVar );
  lin_coeffs( k , G1.data() ,
                                               Range( 0 , NumVar ) , i );
  }
 if( ! f_convex )
  chgsign( G1.data() , Index( G1.size() ) );

 // recover the physical raw constant. MasterPB owns the raw -> stored-b
 // translation/sign conversion for both diagonal and vertical cuts.
 auto Ai = rs( cw( k ) * v_c05f[ k ]->get_linearization_constant( i ) );

 // append the physical ( G1 , Ai ) cut at slot wh of HardCmps[ k ];
 // MasterProblemBlock stores it in the requested primal/dual representation.
 if( MasterPB ) {
  MasterPB->add_cut( hard_k( k ) , int( wh ) , std::move( G1 ) , Ai ,
                     v_c05f[ k ]->is_linearization_vertical( i ) );
  }

 // the hash of a vertical item, for when it leaves [see vertical_gone()]
 if( f_log && ( LogVerb >= 1 ) ) {
  if( f_vrt_hash.size() <= wh )
   f_vrt_hash.resize( wh + 1 , 0 );
  f_vrt_hash[ wh ] = v_c05f[ k ]->is_linearization_vertical( i )
                     ? vertical_hash( k , i ) : 0;
  }

 }  // end( BundleSolver::add_to_bundle )

/*--------------------------------------------------------------------------*/

void BundleSolver::reset_bundle( void )
{
 // completely resets the bundle, because a (bunch of) Modification(s) saying
 // so has(ve) been received. this only affects the BundleSolver data
 // structures and the MasterProblemBlock, not the C05Function(s)

 // the cuts go from the master first, while ItemVcblr still says where
 for( Index name = 0 ; name < f_max_name ; ++name ) {
  vertical_gone( name , eVrtDeleted );
  remove_cut_global( name );
  }

 OOBase.assign( vBPar2.back() , Inf< SIndex >() );
 Xtra.assign( vBPar2.back() , 0 );

 ItemVcblr.assign( vBPar2.back() , std::make_pair( InINF , InINF ) );

 for( Index k = 0 ; k < NrFi ; ++k )
  InvItemVcblr[ k ].assign( vBPar2[ k ] , InINF );

 NrItems.assign( NrFi + 1 , 0 );
 FrFItem.assign( NrFi , 0 );
 MaxItem.assign( NrFi , 0 );

 f_max_name = 0;

 FreList = {};
 whisZ.assign( NrFi , InINF );
 Zvalid.assign( NrFi , false );
 Zformed.assign( NrFi , false );

 whisG1.assign( NrFi , InINF );

 if( MasterPB )
  for( Index k = 0 ; k < NrFi ; ++k )
   if( ! ( NrEasy && IsEasy[ k ] ) )
    MasterPB->invalidate_subgradients( hard_k( k ) );

 // reset the proximal parameter to its initial value: after a full reset the
 // bundle re-converges from an empty model, which takes a long run of null
 // steps; with t decreased on every null step ( e.g. intMnNSC == 1 ) t would
 // otherwise collapse ( observed ~1e-6 ) and, never reset, carry the collapsed
 // value across successive resets, so the trial point d* = -t z* stops moving
 // and every cut becomes a duplicate -> the bundle stalls in an endless
 // null-step loop. Starting each re-convergence from tInit avoids that
 t = tInit;
 Prevt = NaNshift;
 if( MasterPB )
  MasterPB->set_t( t );
 f_t_ref_due = true;  // and its reference value [see intTScale]
 f_t_abs = false;

 }  // end( BundleSolver::reset_bundle )

/*--------------------------------------------------------------------------*/

Lst_sp_Mod::size_type BundleSolver::num_outstanding_Modification( void )
{
 FlagLock lck( f_mod_lock );
 return( v_mod.size() );
 }

/*--------------------------------------------------------------------------*/

bool BundleSolver::mod_outstanding( void )
{
 FlagLock lck( f_mod_lock );
 return( ! v_mod.empty() );
 }

/*--------------------------------------------------------------------------*/

bool BundleSolver::is_special_GroupMod( GroupModification & gmod )
{
 // recognise "special" GroupModification for changing the set of "active"
 // Variable of all the Objective at the same time; note that these
 // contain FunctionModVars* not necessarily C05FunctionModVars* because
 // the Modification may not be strongly quasi-additive
 //
 // one Modification can stand for all of them only as long as all the
 // Function have the same "active" Variable, in the same order: otherwise
 // the names in each Modification are those of its own Function, and each
 // has to be processed by itself, as it has when they are not identical

 if( f_sparse_lambda )
  return( false );

 if( gmod.sub_Modifications().size() !=
     NrFi + ( zeroth_component() ? 1 : 0 ) )
  return( false );

 auto smi = gmod.sub_Modifications().begin();
 auto sm0 = *(smi++);
 const auto & mod0 = *sm0;
 for( ; smi !=  gmod.sub_Modifications().end() ; ++smi ) {
  const auto & mod = **smi;
  if( typeid( mod0 ) != typeid( mod ) )
   return( false );
  }

 smi = gmod.sub_Modifications().begin();
 ++smi;

 // check FunctionModVarsAddd
 if( const auto mod0 =
     memo_pointer_cast< FunctionModVarsAddd >( sm0 ) ) {
  for( ; smi != gmod.sub_Modifications().end() ; ++smi ) {
   auto modi = std::static_pointer_cast< FunctionModVarsAddd >( *smi );
   if( ( mod0->first() != modi->first() ) ||
       ( mod0->vars() != modi->vars() ) )
    return( false );
   }

  return( true );
  }

 // check FunctionModVarsRngd
 if( const auto mod0 =
     memo_pointer_cast< FunctionModVarsRngd >( sm0 ) ) {
  for( ; smi != gmod.sub_Modifications().end() ; ++smi ) {
   auto modi = std::static_pointer_cast< FunctionModVarsRngd >( *smi );
   if( mod0->range() != modi->range() )
    return( false );
   }

  return( true );
  }

 // check FunctionModVarsSbst
 if( const auto mod0 =
     memo_pointer_cast< FunctionModVarsSbst >( sm0 ) ) {
  for( ; smi != gmod.sub_Modifications().end() ; ++smi ) {
   auto modi = std::static_pointer_cast< FunctionModVarsSbst >( *smi );
   if( mod0->subset() != modi->subset() )
    return( false );
   }

  return( true );
  }

 return( false );

 }  // end( BundleSolver::is_special_GroupMod )

/*--------------------------------------------------------------------------*/

void BundleSolver::flatten_Modification_list( Lst_sp_Mod & vmt , sp_Mod mod )
{
 const auto tmod = memo_pointer_cast< GroupModification >( mod );
 if( tmod && ( ! is_special_GroupMod( *tmod ) ) )
  for( auto submod : tmod->sub_Modifications() )
   flatten_Modification_list( vmt , submod );
 else
  vmt.push_back( mod );
 }

/*--------------------------------------------------------------------------*/

void BundleSolver::process_outstanding_Modification( void )
{
 // the box may change, also while the Modification are processed, hence
 // it is copied again at the first call of box_of() after this one
 f_box_ok = false;
 struct BoxGuard
 {
  bool & ok;
  ~BoxGuard() { ok = false; }
  } box_guard{ f_box_ok };

 // multiple-loop version, where several passes are done in order to gather
 // which kind of Modification have occurred and avoid doing costly work
 // more than once

 // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 // 0-th loop: "atomically flatten" v_mod into a temporary list to better
 // handle it, then clear it

 Lst_sp_Mod v_mod_tmp;

 {
  FlagLock lck( f_mod_lock );  // also if flatten_Modification_list() throws

  for( auto mod : v_mod )
   flatten_Modification_list( v_mod_tmp , mod );

  v_mod.clear();
  }

 /* What happens to a member of an aggregated component arrives here twice:
  * once from the member itself, which speaks to the Observer it had and
  * therefore to its Block, and once from the sum that observes it, already
  * said of the component this solver knows. The one of the member is dropped,
  * the sum having reported for it, and with it the bookkeeping of the global
  * pool, which is now the sum's. */

 if( ! f_member2cmp.empty() )
  v_mod_tmp.remove_if( [ this ]( const sp_Mod & mod ) {
   const auto fmod = memo_pointer_cast< FunctionMod >( mod );
   return( fmod && ( f_member2cmp.count( fmod->function() ) > 0 ) );
   } );

  #ifndef NDEBUG
  // high-verbosity diagnostic (LogVerb >= 7): account for every time the
  // Modification queue is drained, and how many Modification are in flight
  BLOG( 6 , std::endl << "process_outstanding_Modification: "
                      << v_mod_tmp.size() << " Modification(s)" );
 #endif


 // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 // the 1st loop is made in reverse, from the latest Modification to the
 // earlies, and does the following:
 // - reset/change the upper/lower bounds that need to (check all shift() of
 //   all *FunctionMod*)
 // - check if some global pool has been "hard" reset, i.e., all the
 //   linearization in there have been deleted; this is brought about by
 //   a C05FunctionMod with type() == GlobalPoolRemoved and which().empty()
 //   or by any FunctionMod that does *not* imply strong quasi-additivity
 //   (i.e., that it is not a *C05*FunctionMod*)
 // - if a *FunctionMod* changing linearizations happens before a reset of the
 //   global pool (meaning it is found afterwards in the reverse order) it
 //   is deleted since it is useless (after having checked if it also impacts
 //   the upper/lower bounds)
 // - if there is more than one component, check that no "naked"
 //   *FunctionModVars* is there
 // - check that no ConstraintMod or VariableMod are there, since they are
 //   not handled (yet)
 //
 // Future optimization: during the 1st loop one could collect the set of
 // components that have been modified in any way and use it to skip the
 // allocation of NrFi-sized scratch vectors (such as reset[] below);
 // this would pay off when NrFi is very large and only a handful of
 // components actually change between successive compute()s

 std::vector< bool > reset( NrFi , false );

 // how many non-easy components are reset (easy never are)
 Index cntreset = 0;

 // true if all the constants of the linearizations of component k change
 std::vector< bool > AlphaC( NrFi , false );

 bool Fi0Chgd = false;  // true if the 0-th component changes

 bool lc_chgd = false;  // true if the linear Constraint change
 bool qf_vars = false;  // true if the Variable of f_qf change

 // the easy components that have got a Variable already in the master, or
 // whose Lagrangian term of it has changed; their terms go in its coupling
 // row after the 4th loop, with the local index the Variable has in the
 // component at that point, since a later Modification of the same batch may
 // have removed it again or moved it
 std::vector< std::pair< Index , ColVariable * > > easy_gains;

 // the same for the hard components, if the master has their supports
 // [see intMPSupports]: the Variable enters the support of the component
 // after the 4th loop [see hard_gains below]
 std::vector< std::pair< Index , ColVariable * > > hard_gains;
 const bool supports = MasterPB && MasterPB->has_hard_supports();

 // the minimum may now be below the global lower bounds, and below the level
 // target, which are then no longer valid
 const auto forget_global_LB = [ & ]( void ) {
  f_global_LB = -INFshift;
  f_box_LB = -INFshift;
  f_encl_g.clear();
  reset_level_stabilization();
  };

 // the 0-th component has changed in a way that is not a shift: its value,
 // the best value and the global lower bounds are no longer known; this is
 // a change of its coefficients, but also the addition of a Variable, after
 // which the minimum may be lower, and the removal of one, after which the
 // value of a point where it is not 0 changes
 const auto reset_zeroth = [ & ]( void ) {
  Fi0Chgd = true;
  Fi0Lmb = INFshift;
  if( UpFiLmbdef == NrFi + 1 ) {  // the total upper bound was known
   UpFiLmb.back() = INFshift;     // it is no longer so
   UpFiLmbdef = NrFi;             // it will have to be recomputed
   }
  if( LwFiLmbdef == NrFi + 1 ) {  // the total lower bound was known
   LwFiLmb.back() = -INFshift;    // it is no longer so
   LwFiLmbdef = NrFi;             // it will have to be recomputed
   }
  UpFiBest = INFshift;            // and the best value as well
  forget_global_LB();             // the minimum may now be anywhere
  };

 bool to_delete;  // should have been defined inside, but there is not
                  // visible by the lambda

 for( auto rimod = v_mod_tmp.rbegin() ; rimod != v_mod_tmp.rend() ;
      // note the iterator_expression of the for() obtained by defining
      // a lambda and then immediately applying it to rimod
      [ & to_delete , & v_mod_tmp ]( decltype( rimod ) & ri ) {
       if( to_delete )
        ri = std::reverse_iterator( v_mod_tmp.erase( std::next( ri ).base()
                                                     ) );
       else
        ++ri;
       }( rimod ) ) {
  to_delete = false;
  auto mod = *rimod;

  // patiently sift through the possible Modification types to find what mod
  // exactly is and react accordingly

  // first check if it is any kind of FunctionMod, since this gives immediate
  // access to the component, and any FunctionMod pertaining to an already
  // reset component can be almost immediately deleted
  if( const auto tmod = memo_pointer_cast< FunctionMod >( mod ) ) {
   if( tmod->function() == zeroth_component() ) {
    const auto shift = tmod->shift();
    // special immediate treatment of the 0-th component, which is simple
    if( std::isnan( shift ) ) {  // is a C05FunctionModLin*
     reset_zeroth();
     // the quadratic ones may have changed: the master gets them anew
     // together with the linear part, Fi0Lmb saying it is out of date
     if( f_qf )
      read_zeroth_quadratic();
     }
    else {                       // a FunctionMod changing the constant
     #ifndef NDEBUG
      if( ( shift == INFshift ) || ( shift == -INFshift ) )
       throw( std::logic_error(
                  "BundleSolver::process_outstanding_Modification: "
                  "unexpected *FunctionMod* from LinearFunction" ) );
     #endif
     if( Fi0Lmb < INFshift )
      Fi0Lmb += shift;
     if( UpFiLmb.back() < INFshift )
      UpFiLmb.back() += shift;
     if( UpRifFi.back() < INFshift )
      UpRifFi.back() += shift;
     if( UpFiBest < INFshift )
      UpFiBest += shift;
     if( LwFiLmb.back() > -INFshift )
      LwFiLmb.back() += shift;
     f_global_LB += shift;
     if( f_box_LB > -INFshift )
      f_box_LB += shift;
     f_encl_a += shift;
     }

    to_delete = true;  // in either case, all that had to be done
    continue;          // has been done
    }

   auto wFi = get_index_of_component( tmod->function() );

   // adjust or reset upper/lower values as needed
   // note that the list is scanned in reverse, hence these changes are
   // applied in reverse order. however, if the upper/lower values are reset
   // at any point in the list they stay reset forever. indeed, even if a
   // function has a finite shift after a reset, this says nothing because
   // there are no known values to shift. if, rather, the values are only
   // shifted by finite amounts, the total shift is the sum of the shift,
   // and the order of additions does not change the result
   if( wFi < NrFi ) {
    if( RstAlgPrm & RstShf )
     FModChg( tmod->shift_lower() , tmod->shift_upper() , wFi );
    else
     FModChg( tmod->shift() , wFi );
    }
   else {
    // the Constraint of the Block are all read again at the end
    if( root_row_function( tmod->function() ) )
     lc_chgd = true;

    // this is a FunctionMod coming from some unknown Function, not any
    // business of BundleSolver
    to_delete = true;
    continue;
    }

   if( NrEasy && IsEasy[ wFi ] ) {  // coming from an easy component
    // the easy component has changed, and with it what the next master can
    // say of it [see easy_says_it()]
    f_easy_first_MP = true;
    // The easy component is represented exactly by its inner Block, registered
    // below MPBlock. The original physical Modification therefore reaches the
    // Solver attached to MPBlock independently and updates the master model.
    // The FunctionMod produced by the retained owner only tells BundleSolver
    // that its cached function values may be stale; FModChg() above has
    // already handled that. Easy components have no bundle/global-pool
    // bookkeeping. The Lagrangian terms are not in the inner Block, though:
    // the master has copies of their coefficients, to be written again.
    if( const auto ttmod = memo_pointer_cast< C05FunctionModRngd >( tmod ) )
     for( auto p : ttmod->vars() )
      easy_gains.emplace_back( wFi , static_cast< ColVariable * >( p ) );
    to_delete = true;
    continue;
    }
   else {                           // coming from a non-easy component
    // a change of the value or of the linearizations of the component
    // leaves the information of its last evaluation out of date
    // [see intFrcLstSS]
    const auto c05mod = memo_pointer_cast< C05FunctionMod >( tmod );
    if( ( tmod->shift() != 0 ) || ( ! c05mod ) ||
        ( ( c05mod->type() != C05FunctionMod::NothingChanged ) &&
          ( c05mod->type() != C05FunctionMod::GlobalPoolAdded ) &&
          ( c05mod->type() != C05FunctionMod::GlobalPoolRemoved ) ) )
     CmptdinL = false;
    }

   if( reset[ wFi ] ) {
     // any FunctionMod after (before) one that completely resets the
     // component is useless, delete it and move forward (backward)
     to_delete = true;
     continue;
     }

   // if the component is not reset (yet), one must look in details what
   // exact type the *FunctionMod* is and react accordingly

   // a C05FunctionModRngd only changes existing linearizations, and
   // therefore is never a "hard" reset
   if( const auto ttmod =
       memo_pointer_cast< C05FunctionModRngd >( tmod ) ) {
    switch( ttmod->type() ) {
     case( C05FunctionMod::AllLinearizationChanged ):
     case( C05FunctionMod::AllEntriesChanged ):
      continue;
     default:
      throw( std::invalid_argument(
                 "BundleSolver::process_outstanding_Modification: "
                 "wrong type in C05FunctionModRngd" ) );
     }  // end( switch( ttmod->f_type ) )
    }  // end( if( ttmod == C05FunctionModRngd ) )

   // a C05FunctionModSbst only changes existing linearizations, and
   // therefore is never a "hard" reset; the only easy case is
   // NothingChanged, which by definition does nothing save for the
   // shift(), that has been dealt with already
   if( const auto ttmod =
       memo_pointer_cast< C05FunctionModSbst >( tmod ) ) {
    switch( ttmod->type() ) {
     case( C05FunctionMod::AllLinearizationChanged ):
     case( C05FunctionMod::AllEntriesChanged ):
      continue;
     default:
      throw( std::invalid_argument(
                 "BundleSolver::process_outstanding_Modification: "
                 "wrong type in C05FunctionModSbst" ) );
     }  // end( switch( ttmod->f_type ) )
    }  // end( if( ttmod == C05FunctionModSbst ) )

   // a C05FunctionMod of type GlobalPoolRemoved with which.empty() resets
   // all the component; with a nonempty which() only the linearizations
   // there leave the bundle (in the 3rd loop), whatever the shift(), which
   // only says how the value of the function has changed (and has been
   // dealt with already): those left in the global pool are still valid,
   // and if the value at the stability centre is no longer known the
   // master looks for the next point close to it [see FormD_once()].
   // NothingChanged by definition does nothing (save for the
   // shift(), that has been dealt with already) ... except possibly doing a
   // lot, i.e., signalling the switch from convex to concave, or vice-versa,
   // which is not allowed; all other cases will have to be dealt with later
   if( const auto ttmod =
       memo_pointer_cast< C05FunctionMod >( tmod ) ) {
    switch( ttmod->type() ) {
     case( C05FunctionMod::GlobalPoolRemoved ):
      if( ttmod->which().empty() ) {
       reset[ wFi ] = true;
       ++cntreset;
       to_delete = true;
       }
      continue;
     case( C05FunctionMod::NothingChanged ):
      if( v_c05f[ wFi ]->is_convex() != f_convex )
       throw( std::logic_error(
                  "BundleSolver::process_outstanding_Modification: "
                  "convex/concave switch not allowed" ) );
      // a finite shift moves the constants of all the linearizations
      if( std::isfinite( tmod->shift() ) && ( tmod->shift() != 0 ) )
       AlphaC[ wFi ] = true;
      to_delete = true;
     case( C05FunctionMod::AllLinearizationChanged ):
     case( C05FunctionMod::AllEntriesChanged ):
     case( C05FunctionMod::AlphaChanged ):
     case( C05FunctionMod::GlobalPoolAdded ):
      continue;
     default:
      throw( std::invalid_argument(
                 "BundleSolver::process_outstanding_Modification: "
                 "wrong type in C05FunctionMod" ) );
     }  // end( switch( ttmod->f_type ) )
    }  // end( if( ttmod == C05FunctionMod ) )

   // a C05FunctionModLin* only changes existing linearizations, and
   // therefore is never a "hard" reset
   if( memo_pointer_cast< C05FunctionModLinRngd >( tmod ) )
    continue;

   // if control reaches this point, mod is (indistinguishable from) a base
   // FunctionMod, and in particular it is not a C05FunctionMod*. hence the
   // change in the Function is not quasi-additive, and therefore a fortiori
   // not strongly quasi-additive. as a result, this is a "hard" reset

   reset[ wFi ] = to_delete = true;
   ++cntreset;

   }  // end( if( tmod == FunctionMod ) )

  // a "naked" FunctionModVars (a variable change of one component, not
  // wrapped in a lockstep GroupModification) is processed per component:
  // the sparse Lambda path, and the dense -> sparse promotion in the 4th
  // loop below, handle a variable change of a single Function. it is of no
  // consequence here, except for the possible effect on the function
  // values: if it is a C05FunctionModVars*, meaning that it represents a
  // strongly quasi-additive variable change, the bounds of that component
  // are refreshed; if not, the variable change also implies a "hard" reset
  // of that component. in no case the Modification is removed from the
  // list, the 4th loop doing the actual addition and removal of variables
  if( const auto tmod = memo_pointer_cast< FunctionModVars >( mod ) ) {
   auto wFi = get_index_of_component( tmod->function() );

   /* A variable change of a Function that is not a component says nothing
    * about the value of any of them: it comes from the linear part, or from
    * a Function this Solver has no business with [see the FunctionMod case
    * above, which asks the same question]. The Modification stays in the
    * list all the same, the 4th loop reading the "active" Variable whatever
    * Function they come from. The linear part now has coefficients on
    * coordinates the master does not have yet, and compute() hands them
    * over only when Fi0Lmb says that the linear part is out of date. */
   if( wFi >= NrFi ) {
    if( tmod->function() == zeroth_component() )
     reset_zeroth();
    // as above, a Constraint of the Block
    if( root_row_function( tmod->function() ) )
     lc_chgd = true;
    continue;
    }

   FModChg( tmod->shift() , wFi );  // change/reset upper/lower values

   // even if the value at the known points has not changed, the minimum may
   // be lower: a new Variable enlarges the space, and one that leaves a
   // component no longer counts in it, while the others may still have it
   forget_global_LB();

   if( ( tmod->shift() != 0 ) && ( ! ( NrEasy && IsEasy[ wFi ] ) ) )
    CmptdinL = false;  // as for a FunctionMod above

   if( memo_pointer_cast< C05FunctionModVarsAddd >( tmod ) )
    continue;

   if( memo_pointer_cast< C05FunctionModVarsRngd >( tmod ) )
    continue;

   if( memo_pointer_cast< C05FunctionModVarsSbst >( tmod ) )
    continue;

   // if control reaches here, this is a FunctionModVars* that is not a
   // C05FunctionModVars*, i.e., a non strongly quasi-additive variable
   // change, which implies a "hard" reset for the component
   reset[ wFi ] = true;
   ++cntreset;
   continue;

   }  // end( if( tmod == FunctionModVars ) )

  // a GroupModification here can only be a bunch of identical
  // *FunctionModVar*: pick the first one and act on it
  if( const auto tmod =
      memo_pointer_cast< GroupModification >( mod ) ) {
   auto fmod = tmod->sub_Modifications().front();
   forget_global_LB();  // as above

   if( memo_pointer_cast< C05FunctionModVarsAddd >( fmod ) )
    continue;

   if( memo_pointer_cast< C05FunctionModVarsRngd >( fmod ) )
    continue;

   if( memo_pointer_cast< C05FunctionModVarsSbst >( fmod ) )
    continue;

   // if control reaches here, this is a FunctionModVars* that is not a
   // C05FunctionModVars*, i.e., a non strongly quasi-additive variable
   // change, which implies a "hard" reset for *all* components
   if( NrEasy ) {
    for( Index k = 0 ; k < NrFi ; ++k )
     if( ! IsEasy[ k ] )
      reset[ k ] = true;
    }
   else
    reset.assign( NrFi , true );
   cntreset = NrFi - NrEasy;
   continue;

   }  // end( if( tmod == GroupModification ) )

  if( const auto cmod = memo_pointer_cast< ConstraintMod >( mod ) ) {
   // a Constraint of the Block whose sides change, or that is relaxed or
   // enforced: they are all read again at the end; with the Block hosted
   // this holds for any Constraint but the box, which is not a row
   const auto cns = cmod->constraint();
   if( cns && ( cns->get_Block() == f_Block ) &&
       ( memo_cast< FRowConstraint * >( cns ) ||
         ( f_host && ( ! memo_cast< BoxConstraint * >( cns ) ) &&
           ( ! memo_cast< LB0Constraint * >( cns ) ) &&
           ( ! memo_cast< NNConstraint * >( cns ) ) ) ) ) {
    lc_chgd = true;
    to_delete = true;
    continue;
    }
   throw( std::invalid_argument(
              "BundleSolver::process_outstanding_Modification: "
              "ConstraintMod not handled (yet)" ) );
   }

  if( memo_pointer_cast< VariableMod >( mod ) )
   throw( std::invalid_argument(
              "BundleSolver::process_outstanding_Modification: "
              "VariableMod not handled (yet)" ) );

  if( memo_pointer_cast< BlockMod >( mod ) )
   throw( std::invalid_argument(
              "BundleSolver::process_outstanding_Modification: "
              "BlockMod not handled (yet)" ) );

  if( memo_pointer_cast< BlockModAD >( mod ) ) {
   // a linear Constraint that comes or goes: they are all read again at
   // the end
   if( ( memo_pointer_cast< BlockModAdd< FRowConstraint > >( mod ) ||
         memo_pointer_cast< BlockModRmv< FRowConstraint > >( mod ) ) &&
       ( mod->get_Block() == f_Block ) )
    lc_chgd = true;

   /* This is the physical notification that a dynamic Variable/Constraint
    * was added to, or removed from, the observed Block. Any effect on a
    * component function reaches BundleSolver separately as a
    * FunctionMod[Vars] and is handled by the passes below, which grow or
    * shrink the master problem [see MasterProblemBlock::add_vars() and
    * MasterProblemBlock::remove_vars()]; treating the physical notification
    * again would duplicate that work. */
   to_delete = true;
   continue;
   }

  // if control reaches here, the Modification is "unknown", probably a
  // "physical" Modification that BundleSolver does not care about

  to_delete = true;

  }  // end( 1st loop, in reverse )

 //- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 // if any global pool has been reset/all of them have reset, then delete all
 // items in the corresponding bundle/reset all the bundle

 if( cntreset == NrFi - NrEasy )  // all (non-easy) components have been reset
  reset_bundle();
 else
  if( cntreset ) {           // at least a (non-easy) component has been reset
   for( Index k = 0 ; k < NrFi ; ++k )
    if( reset[ k ] ) {       // reset[ k ] ==> ! IsEasy[ k ]
     // if BundleSolver "plays nice" with other Solvers, it keeps track of
     // linearizations in the global pool even if they are not in the bundle
     // to avoid overriding them; but nothing in the global pool is tracked
     // any longer, so reset any such information; do this first because
     // MaxItem[ k ] is zeroed during the next loop
     if( pool_mode() < 3 )
      std::fill( std::next( InvItemVcblr[ k ].begin() , MaxItem[ k ] ) ,
                 InvItemVcblr[ k ].end() , InINF );

     // delete all linearizations in the bundle for this component (in
     // the sense of updating the BundleSolver data structures, since they
     // have been deleted already from the global pool)
     for( Index i = 0 ; i < MaxItem[ k ] ; ++i )
      if( InvItemVcblr[ k ][ i ] < vBPar2.back() )
       Delete( InvItemVcblr[ k ][ i ] , true );
     }
   }

 // After this point, all the Modification adding, deleting or modifying
 // linearizations are significant: they either pertain to components that
 // have never been reset, or are the remaining ones after the (last) one
 // resetting the component

 /* The linear Constraint are read again once the Variable have changed,
  * at the end; until then the master has none, so that a coordinate that
  * leaves is in no row of it [see MasterProblemBlock::remove_vars()]. Their
  * Modification have nothing to do with the components: once they are read
  * again the only thing that changes is the indicator of the set they
  * define in the value at the stability centre and at the trial point. */

 const auto read_lc_again = [ this ]() {
  read_linear_constraints();
  // the master that hosts the Block has the Constraint already
  if( MasterPB && ( ! f_host ) )
   MasterPB->set_linear_constraints( v_lc_A , v_lc_l , v_lc_u );
  f_lc_lmb1_ok = ( Lambda1.size() == NumVar ) && in_X( Lambda1 );
  f_lc_lmb_ok = in_X( Lambda );
  if( UpFiLmbdef == NrFi + 1 ) {  // the total upper bound was known
   UpFiLmb.back() = INFshift;     // it may be no longer so
   UpFiLmbdef = NrFi;             // it will have to be recomputed
   }
  if( LwFiLmbdef == NrFi + 1 ) {  // the total lower bound was known
   LwFiLmb.back() = -INFshift;    // it may be no longer so
   LwFiLmbdef = NrFi;             // it will have to be recomputed
   }
  UpFiBest = INFshift;            // the best point may be out of the set
  // a larger set may have a lower minimum, below the global lower bound
  // and the level one
  f_global_LB = -INFshift;
  f_box_LB = -INFshift;
  f_encl_g.clear();
  if( UsesLevelStabilization() )
   reset_level_stabilization();
  };

 if( lc_chgd && MasterPB && ( ! v_lc_A.empty() ) ) {
  v_lc_A.clear();
  v_lc_l.clear();
  v_lc_u.clear();
  MasterPB->set_linear_constraints( {} , {} , {} );
  }

 // the reference values that have moved with the values of the components
 // [see FModChg()] are no longer those of the master
 bool ref_moved = false;
 if( MasterPB )
  for( Index k = 0 ; ( k < NrFi ) && ( ! ref_moved ) ; ++k )
   ref_moved = ( ! ( NrEasy && IsEasy[ k ] ) ) &&
               ( UpRifFi[ k ] != MasterPB->get_F_at_x_bar( hard_k( k ) ) );

 // no more Modification to process, nor terms of easy components, reference
 // values or constants to write
 if( v_mod_tmp.empty() && easy_gains.empty() && ( ! ref_moved ) &&
     ( std::find( AlphaC.begin() , AlphaC.end() , true ) == AlphaC.end() )
     ) {
  rebind_host();
  if( lc_chgd )
   read_lc_again();

  // ordinarily, changes in the 0-th component would be dealt with at the
  // end, but if this is the only thing that happened the end is now, so
  // they have to be dealt with immediately
  if( Fi0Chgd ) {
   // the "0-th component" is the linear part, which has no
   // PolyhedralFunctionBlock counterpart -- it lives in the master
   // Objective itself (set_b()). No invalidation is needed; the
   // linear term changes are picked up by the next compute() through
   // the usual LinearFunctionMod issued by set_b().
   }

  return;                   // all done
  }

 //- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 // 2nd loop, again in reverse: check for "soft" reset of components, i.e.,
 // when all existing linearization changes. any Modification that changes
 // the linearizations happening before a "soft" reset of the global pool
 // (meaning it is found afterwards in the reverse order) is deleted since it
 // is useless.
 //
 // note that the linearization error of a linearization depends on both the
 // initial constant (\alpha), the linearization itself (g) and the current
 // stability centre (Lambda); thus, if any of those changes, the
 // linearization error need be recomputed. hence reset[ k ] == true
 // implies AlphaC[ k ] == true; the reverse implication does not hold, i.e.,
 // AlphaC[ k ] == true with reset[ k ] == false is possible and it means
 // that only the constants need be changed, but not all the rest. in this
 // loop we consider changes of \alpha and g, while in the 4th loop we will
 // consider changes of Lambda due to the removal of variables; additions
 // never create problems since new variables are always initialized to 0, and
 // therefore they never change the existing linearization error. in fact, not
  // all changes of g necessarily change the linearization error: if a
 // component g_i changes such that Lambda_i == 0, this has no impact. however,
 // in this reverse loop the map between the Lambda[] vector and the indices
 // in the Modification is nontrivial (if additions/removals happened), which
 // makes checking this too complicated. note that the master holds the raw
 // constant \alpha and rebuilds the linearization error out of it at every
 // set_reference(), so that what is conservative here is the re-reading of
 // the linearizations and not the constants
 //
 // note that Modification changing the linearizations happening *after* a
 // "soft" reset of the global pool (meaning it is found *before* in the
 // reverse order) is also useless, since a reset forces the re-reading of all
 // linearizations, which by definition happens at their current (final)
 // state. yet, this is not done immediately
 //
 // note that we make no serious attempt at keeping track of the combined
 // effect of all changes, in order to detect if a large set of small
 // changes actually implies a reset. this is complicated for "horizontal"
 // changes (for all linearizations, a range/subset of entries) because the
 // names of the changed Variable may not be current (additions/deletions may
 // happen in the meantime), and keeping track is too burdensome. similarly
 // for "vertical" changes (a set of specific linearizations). some steps
 // in this direction will perhaps be done in later stages of development

 if( cntreset ) {                // if there was any hard reset
  reset.assign( NrFi , false );  // reset reset (couldn't resist)
  cntreset = 0;
  }

 for( auto rimod = v_mod_tmp.rbegin() ; rimod != v_mod_tmp.rend() ;
      // note the iterator_expression of the for() obtained by defining
      // a lambda and then immediately applying it to rimod
      [ & to_delete , & v_mod_tmp ]( decltype( rimod ) & ri ) {
       if( to_delete )
        ri = std::reverse_iterator( v_mod_tmp.erase( std::next( ri ).base()
                                                     ) );
       else
        ++ri;
       }( rimod ) ) {
  to_delete = false;
  auto mod = *rimod;

  // patiently sift through the possible Modification types to find what mod
  // exactly is and react accordingly

  // a C05FunctionModRngd only changes a range of the linearizations,
  // and therefore is not considered a "soft" reset even if which().empty()
  // in fact the range could be so large as to be (almost) all the
  // variables, which would count as a reset, but so far we don't attempt
  // at detecting this. the only easy case would be NothingChanged, but
  // any such C05FunctionModRngd has been deleted already. however, if the
  // component is "soft" reset already, it can be deleted
  //
  // AllEntriesChanged and AllLinearizationChanged are equivalent, since
  // even if only g changes, also the linearization error does (unless it
  // only changes in places where Lambda == 0, but this cannot be checked
  // efficiently)
  if( const auto tmod =
      memo_pointer_cast< C05FunctionModRngd >( mod ) ) {
   auto wFi = get_index_of_component( tmod->function() );
   switch( tmod->type() ) {
    case( C05FunctionMod::AllEntriesChanged ):
    case( C05FunctionMod::AllLinearizationChanged ):
     if( tmod->which().empty() ) {  // reset of the constants
      if( reset[ wFi ] )            // component reset already
       to_delete = true;            // nothing else to do
      else                          // component not reset
       AlphaC[ wFi ] = true;        // reset the constants
      }
     continue;
    default:  // this must not happen
     throw( std::invalid_argument(
                "BundleSolver::process_outstanding_Modification: "
                "wrong type() in C05FunctionModRngd" ) );
    }
   }  // end( if( tmod == C05FunctionModRngd ) )

  // a C05FunctionModSbst only changes a subset of the linearizations,
  // and therefore is not considered a "soft" reset even if which().empty()
  // in fact the subset could be so large as to be (almost) all the
  // variables, which would count as a reset, but so far we don't attempt
  // at detecting this. the only easy case would be NothingChanged, but
  // any such C05FunctionModSbst has been deleted already. however, if the
  // component is "soft" reset already, it can be deleted
  //
  // AllEntriesChanged and AllLinearizationChanged are equivalent, since
  // even if only g changes, also the linearization error does (unless it
  // only changes in places where Lambda == 0, but this cannot be checked
  // efficiently)
  if( const auto tmod =
      memo_pointer_cast< C05FunctionModSbst >( mod ) ) {
   auto wFi = get_index_of_component( tmod->function() );
   switch( tmod->type() ) {
    case( C05FunctionMod::AllEntriesChanged ):
    case( C05FunctionMod::AllLinearizationChanged ):
     if( tmod->which().empty() ) {  // reset of the constants
      if( reset[ wFi ] )            // component reset already
       to_delete = true;            // nothing else to do
      else                          // component not reset
       AlphaC[ wFi ] = true;        // reset the constants
      }
     continue;
    default:  // this must not happen
     throw( std::invalid_argument(
                "BundleSolver::process_outstanding_Modification: "
                "wrong type() in C05FunctionModSbst" ) );
    }
   }  // end( if( tmod == C05FunctionModSbst ) )

  // a C05FunctionMod of type AllLinearizationChanged or AllEntriesChanged
  // with which.empty() "soft" resets all the component and Alpha;
  // AlphaChanged only changes the constants (obviously)
  if( const auto tmod =
      memo_pointer_cast< C05FunctionMod >( mod ) ) {
   if( ! tmod->which().empty() )   // we only react to which().empty()
    continue;

   auto wFi = get_index_of_component( tmod->function() );

   switch( tmod->type() ) {
    case( C05FunctionMod::AlphaChanged ):
     AlphaC[ wFi ] = true;
     break;
    case( C05FunctionMod::AllEntriesChanged ):
    case( C05FunctionMod::AllLinearizationChanged ):
     if( ! reset[ wFi ] )
      ++cntreset;
     reset[ wFi ] = AlphaC[ wFi ] = true;
     break;
    default:  // this must not happen, as GlobalPoolRemoved with
              // which.empty() has been dealt with and deleted before
     throw( std::invalid_argument(
                "BundleSolver::process_outstanding_Modification: "
                "wrong type in C05FunctionMod with empty which()" ) );
    }

   to_delete = true;
   continue;

   }  // end( if( tmod == C05FunctionMod ) )

  // a C05FunctionModLinRngd implies that a specific range in all the
  // linearizations must be changed by adding; this is never considered a
  // "soft" reset even if in fact the range could be so large as to be
  // (almost) all the variables, which would count as a reset, but so far
  // we don't attempt at detecting this. however, if the component is "soft"
  // reset already, it can be deleted
  //
  // again, on the grounds that changing the linearization (presumably)
  // changes the linearization errors as well, this also resets all the
  // Alpha
  if( const auto tmod =
      memo_pointer_cast< C05FunctionModLinRngd >( mod ) ) {
   auto wFi = get_index_of_component( tmod->function() );
   if( reset[ wFi ] )            // component reset already
    to_delete = true;            // nothing else to do
   else                          // component not reset
    AlphaC[ wFi ] = true;        // reset the constants

   continue;

   }  // end( if( tmod == C05FunctionModLinRngd ) )

  // a C05FunctionModLinSbst implies that a specific subset in all the
  // linearizations must be changed by adding; this is never considered a
  // "soft" reset even if in fact the subset could be so large as to be
  // (almost) all the variables, which would count as a reset, but so far
  // we don't attempt at detecting this. however, if the component is "soft"
  // reset already, it can be deleted
  //
  // again, on the grounds that changing the linearization (presumably)
  // changes the linearization errors as well, this also resets all the
  // Alpha
  if( const auto tmod =
      memo_pointer_cast< C05FunctionModLinSbst >( mod ) ) {
   auto wFi = get_index_of_component( tmod->function() );
   if( reset[ wFi ] )            // component reset already
    to_delete = true;            // nothing else to do
   else                          // component not reset
    AlphaC[ wFi ] = true;        // reset the constants

   continue;

   }  // end( if( tmod == C05FunctionModLinSbst ) )

  // a C05FunctionModLin implies that *all* the linearizations must be
  // changed by adding them \delta; this may in principle be handled in
  // a specialised way by BundleSolver, but is currently not, and
  // therefore it is a "full" reset
  if( const auto tmod =
      memo_pointer_cast< C05FunctionModLin >( mod ) ) {
   auto wFi = get_index_of_component( tmod->function() );

   /* The linear part of the component has changed by delta, which moves
    * every linearization of it by that same delta and leaves the constant
    * of each of them where it is: there is nothing to ask the component,
    * and the rows the master holds need not be thrown away. The delta is
    * accumulated here, in the space of the master, and given to
    * MasterProblemBlock::shift_cuts() right after this loop, together with
    * the reference f_k( x_bar ), which moves by delta . x_bar. A component
    * that is being reset anyway, an easy one, or a delta that speaks of a
    * Variable this solver does not know, all fall back to the reset. */
   if( ( ! reset[ wFi ] ) && MasterPB &&
       ( ! ( NrEasy && IsEasy[ wFi ] ) ) ) {
    const auto & mvars = tmod->vars();
    const auto & mdelta = tmod->delta();
    std::vector< double > sh( NumVar , 0 );
    bool known = true;
    for( Index i = 0 ; i < Index( mvars.size() ) ; ++i ) {
     auto it = Lambda2Idx.find( static_cast< ColVariable * >( mvars[ i ] ) );
     if( ( it == Lambda2Idx.end() ) || ( it->second >= NumVar ) ) {
      known = false;
      break;
      }
     sh[ it->second ] += mdelta[ i ];
     }

    if( known ) {
     auto & acc = v_lin_shift[ wFi ];
     if( acc.empty() )
      acc.assign( NumVar , 0 );
     for( Index j = 0 ; j < NumVar ; ++j )
      acc[ j ] += sh[ j ];
     to_delete = true;
     continue;
     }
    }

   if( ! reset[ wFi ] )
    ++cntreset;
   AlphaC[ wFi ] = reset[ wFi ] = to_delete = true;

   }  // end( if( tmod == C05FunctionModLin ) )
  }  // end( 2nd loop, again in reverse )

 // give the master the shifts of the linear parts- - - - - - - - - - - - - -
 //- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 // the rows of each component that has one move by its delta, and so does the
 // reference f_k( x_bar ) of that component, by delta . x_bar; a component
 // that ended up reset all the same has its rows going anyway, so its shift
 // is dropped

 {
  for( Index k = 0 ; k < NrFi ; ++k ) {
   if( v_lin_shift[ k ].empty() )
    continue;
   if( reset[ k ] ) {
    v_lin_shift[ k ].clear();
    continue;
    }

   std::vector< int > slots;
   slots.reserve( InvItemVcblr[ k ].size() );
   for( auto nm : InvItemVcblr[ k ] )
    if( nm < InINF )
     slots.push_back( int( nm ) );

   if( ! slots.empty() )
    MasterPB->shift_cuts( int( hard_k( k ) ) , slots , v_lin_shift[ k ] );

   if( UpRifFi[ k ] < INFshift ) {
    double dx = 0;
    for( Index j = 0 ; j < NumVar ; ++j )
     dx += v_lin_shift[ k ][ j ] * Lambda[ j ];
    UpRifFi[ k ] += dx;
    ref_moved = true;
    }

   v_lin_shift[ k ].clear();
   }

  if( ref_moved )     // the references the master holds are no longer those
   set_master_reference();
  }

 // note that even if there were no more Modification to process we could not
 // stop because this means that reset[ k ] == true and/or AlphaC[ k ] == true
 // for some k. in fact v_mod_tmp was not empty(), and elements can be removed
 // from it only if some component is "soft" reset.

 //- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 // 3rd loop, forward: prepare for addition/removal/changes of individual
 // linearization for each component by computing the four sets
 // - linearizations that need be removed
 // - linearizations that need be added
 // - linearizations that need be changed
 // - constants that need be changed
  // Note that:
 // - a change of a linearization is pushed to the master as the pair (g,
 //   constant), the master taking one for the other; therefore, Cchg[]
 //   contains changes in the constants only and nothing else, which means
 //   that has empty intersection with all other three sets
 // - if a linearization that is added/changed is later removed, it is no
 //   longer added/changed
 // - if a linearization that is removed/changed is later added it is no
 //   longer removed/changed (adding over an existing linearization changes
 //   it anyway, no reason to remove it)
 // - thus, Addd[], Rmvd[], Chgd[] and Cchg[] all have empty intersection
 // - linearization changes to a reset component can be ignored
 // - constant changes when all constants change can be ignored
  // - "horizontal" changes (of a given range/subset of entries) to a subset
 //   of linearizations are not dealt with as such: the master rewrites a
 //   linearization whole, so they must be either mapped in "horizontal"
 //   changes to *all* linearizations (of a given component), or to
 //   "vertical" changes of all components to a subset of linearization.
 //   somewhat arbitrarily, the second option is chosen here. as a
 //   consequence, C05FunctionModRngd and C05FunctionModSbst are considered
 //   C05FunctionMod. note that
 //   C05FunctionMod* with which().empty() still remain untreated, as well
 //   as C05FunctionModLinRngd and C05FunctionModLinSbst (that by definition
 //   always concern all the linearizations), while C05FunctionModLin have
 //   been dealt with already

 std::vector< Subset > Addd( NrFi );  // added linearizations
 std::vector< Subset > Rmvd( NrFi );  // removed linearizations
 std::vector< Subset > Chgd( NrFi );  // changed linearizations
 std::vector< Subset > Cchg( NrFi );  // changed constants

 for( auto imod = v_mod_tmp.begin() ; imod != v_mod_tmp.end() ;
      // note the iterator_expression of the for() obtained by defining
      // a lambda and then immediately applying it to imod
      [ & to_delete , & v_mod_tmp ]( decltype( imod ) & it ) {
       if( to_delete )
        it =  v_mod_tmp.erase( it );
       else
        ++it;
       }( imod ) ) {
  to_delete = false;
  auto mod = *imod;

  // patiently sift through the possible Modification types to find what mod
  // exactly is and react accordingly
  //
  // actually, only C05FunctionMod need be treated here. we do not need to
  // distinguish between the base and the derived classes because we take
  // the change of a range/subset of the entries for a change of the whole
  // linearization. however, we do in fact distinguish them because we
  // ignore the Modification if ttmod->which().empty() and type() ==
  // AllEntriesChanged or == AllLinearizationChanged. any such C05FunctionMod
  // has been deleted (at worst) in the 2nd loop, and therefore here it must
  // be a C05FunctionModRngd or C05FunctionModSbst
  //
  // also, note that NothingChanged and AlphaChanged cannot happen, since
  // again these cases have been dealt with already

  if( const auto tmod = memo_pointer_cast< C05FunctionMod >( mod ) ) {
   auto wFi = get_index_of_component( tmod->function() );

   switch( tmod->type() ) {
    case( C05FunctionMod::AlphaChanged ):
     assert( ! tmod->which().empty() );
     // this cannot happen, the case has been dealt with and deleted
     if( AlphaC[ wFi ] )  // constants are reset already
      break;              // nothing else to do

     // note that reset[ wFi ] ==> AlphaC[ wFi ], hence surely reset[ wFi ]
     // is false here
     // add to Cchg[ wFi ] the names in tmod->which(), save those that are
     // in either Addd[ wFi ], or Rmvd[ wFi ], or Chgd[ wFi ]
     if( Addd[ wFi ].empty() && Rmvd[ wFi ].empty() && Chgd[ wFi ].empty() )
      set_union_in_place( Cchg[ wFi ] , tmod->which() );
     else {
      // only those constants corresponding to linearizations that are not
      // added or removed or changed need be changed
      Subset tmp( tmod->which() );

      if( ! Addd[ wFi ].empty() )
       set_difference_in_place( tmp , Addd[ wFi ] );

      if( ( ! Rmvd[ wFi ].empty() ) && ( ! tmp.empty() ) )
       set_difference_in_place( tmp , Rmvd[ wFi ] );

      if( ( ! Chgd[ wFi ].empty() ) && ( ! tmp.empty() ) )
       set_difference_in_place( tmp , Chgd[ wFi ] );

      set_union_in_place( Cchg[ wFi ] , std::move( tmp ) );
      }
     break;
    case( C05FunctionMod::AllLinearizationChanged ):
    case( C05FunctionMod::AllEntriesChanged ):
     // AllEntriesChanged is completely equivalent to AllLinearizationChanged
     // since the change in the linearization implies that of the constant
     // if tmod->which().empty(), this must actually be either a
     // C05FunctionModRngd or a C05FunctionModSbst: save it, for it
     // will be dealt with in the next loop
     if( tmod->which().empty() )
      continue;

     if( reset[ wFi ] )  // changes in reset components
      break;             // are ignored

     // add to Chgd[ wFi ] the names in tmod->which(), save those that are
     // in either Addd[ wFi ] or Rmvd[ wFi ]
     if( Addd[ wFi ].empty() && Rmvd[ wFi ].empty() )
      set_union_in_place( Chgd[ wFi ] , tmod->which() );
     else {
      // only those items that are not added and/or removed need be changed
      Subset tmp( tmod->which() );

      if( ! Addd[ wFi ].empty() )
       set_difference_in_place( tmp , Addd[ wFi ] );

      if( ( ! Rmvd[ wFi ].empty() ) && ( ! tmp.empty() ) )
       set_difference_in_place( tmp , Rmvd[ wFi ] );

      set_union_in_place( Chgd[ wFi ] , std::move( tmp ) );
      }

     // changed linearizations imply changed constants
     if( ! AlphaC[ wFi ] )
      set_difference_in_place( Cchg[ wFi ] , Chgd[ wFi ] );

     break;

    case( C05FunctionMod::GlobalPoolAdded ):
     // add to Addd[ wFi ] the names in tmod->which(), and remove them
     // from Rmvd[ wFi ], and from Chgd[ wFi ] if the component is not
     // reset, and from Cchg[ wFi ] is constants are not reset

     set_union_in_place( Addd[ wFi ] , tmod->which() );

     set_difference_in_place( Rmvd[ wFi ] , tmod->which() );

     if( ! reset[ wFi ] )
      set_difference_in_place( Chgd[ wFi ] , tmod->which() );

     if( ! AlphaC[ wFi ] )
      set_difference_in_place( Cchg[ wFi ] , tmod->which() );

     break;

    case( C05FunctionMod::GlobalPoolRemoved ):
     // add to Rmvd[ wFi ] the names in tmod->which(), and remove them
     // from Addd[ wFi ], and from Chgd[ wFi ] if the component is not
     // reset, and from Cchg[ wFi ] is constants are not reset

     set_union_in_place( Rmvd[ wFi ] , tmod->which() );

     set_difference_in_place( Addd[ wFi ] , tmod->which() );

     if( ! reset[ wFi ] )
      set_difference_in_place( Chgd[ wFi ] , tmod->which() );

     if( ! AlphaC[ wFi ] )
      set_difference_in_place( Cchg[ wFi ] , tmod->which() );

    }  // end( switch( tmod->type() ) )

   to_delete = true;   // delete it

   }  // end( if( tmod == C05FunctionMod ) )
  }  // end( 3rd loop, forward )

 //- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 // now delete all linearization that need to, if any

 if( std::find_if( Rmvd.begin() , Rmvd.end() ,
                   []( Subset & Rk ) { return( ! Rk.empty() ); }
                   ) != Rmvd.end() ) {
  // at least a component has had linearizations removed, but note that not
  // all linearizations need be in the bundle; if they are not they are
  // just removed from the global pool (if they are there)

  for( Index k = 0 ; k < NrFi ; ++k )
   for( auto i : Rmvd[ k ] ) {
    auto h = InvItemVcblr[ k ][ i ];
    if( h < vBPar2.back() ) {
     Delete( h , true );
     f_items_lost = true;
     }
    else
     remove_from_global_pool( k , i , true );
    }
  }

 //- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 // 4th loop: handle exclusively Variable addition and removal, in forward
 // order. all removals of existing Variable are immediately performed,
 // diminishing NumVar. additions of Variable are "cached", and only performed
 // once (if ever) after the end of the cycle. removals of Variable that have
 // not been added yet just decreases the number of new Variable to be added
 // at the end. all corresponding Modification are removed from the list
 //
 // this loop may also force some linearization errors to be reset since they
 // depend not only on the initial constant (\alpha), but also from the
 // linearization itself (g) and the current stability centre (Lambda); if
 // any of those changes, the linearization error need be recomputed. in this
 // loop we consider changes of Lambda due to the removal of variables, while
 // additions never create this problem since new variables are always
 // initialized to 0, and therefore they never change the existing
 // linearization error per-se (recall that changes in \alpha and g were
 // already handled by the 2nd loop). note, however, that not all changes of
 // Lambda necessarily change the linearization error: if a Lambda_i == 0 is
 // removed, this has no impact. because this loop (unlike the 2nd one) is
 // forward and does deletions immediately, Lambda is always "in synch" with
 // the indices of the Modification and therefore the check can be easily
 // done. this is all the more important since variables are removed in
 // parallel for all components, hence if a variable with Lambda_i != 0 is
 // removed then all the linearization errors must be reset
  Index to_add = 0;
 bool rmvd_vars = false;  // if any Variable has ever been removed
 bool gnd_vars = false;   // if a component has got a Variable already there

 // Sparse mode bookkeeping: list of LamVcblr global indices whose
 // v_ref_count reached 0 during this Modification batch (FunctionMod
 // VarsRngd / VarsSbst handlers append here). After the 4th loop, we
 // compact LamVcblr / Lambda* / each v_c05f's global-index map /
 // Lambda2Idx. Only the old part of this set has rows in MasterPB.
 std::vector< Index > globally_to_remove;

 // the Variable, by their global index, that the hard components have lost
 // while the master has them
 std::vector< std::pair< Index , Index > > lost_vars;

 // what a component that stops depending on some of its Variable implies:
 // its linearizations in the master still carry the coefficients of the
 // global Variable it no longer has. This is dealt with when all the
 // changes are known, since if the others lose the Variable too the master
 // just drops it [see lost_vars below]; and if any of those Variable is not
 // 0 in the stability centre the linearization errors change, and the value
 // of the component there is no longer known, the new function being the old
 // one with those Variable at 0 [see FunctionModVars::shift()]
 //
 // an easy component has no linearizations but is in the master as its
 // inner Block plus its Lagrangian terms in the coupling rows of the global
 // Variable, from which the terms of the ones it no longer has are dropped
 const auto drop_local_vars = [ & ]( Index h , bool nonzero ,
                                     const std::vector< Index > & globals ) {
  if( NrEasy && IsEasy[ h ] ) {
   if( MasterPB ) {
    Index easy_id = 0;  // the position of h among the easy components
    for( Index k = 0 ; k < h ; ++k )
     if( IsEasy[ k ] )
      ++easy_id;
    for( auto g : globals )
     if( g < NumVar )  // a pending one has no coupling row in the master yet
      MasterPB->drop_easy_coupling( easy_id , g );
    }
   }
  else {
   for( auto g : globals )
    if( g < NumVar )  // the master never had a pending one
     lost_vars.emplace_back( h , g );
   if( nonzero )
    AlphaC[ h ] = true;
   }
  if( nonzero )
   FModChg( FunctionMod::NaNshift , h );
  };

 // what a component that starts depending on a global Variable already in the
 // master implies: the reverse of drop_local_vars(); its linearizations in
 // the master have a 0 coefficient for that Variable, which those it gives
 // now do not, so they are reloaded from its global pool through the new
 // local-to-global map, or, if the master has the supports of the
 // components, the Variable enters that of the component with its
 // coefficients, which is done at the end of the batch [see hard_gains]; an
 // easy component gets its terms in the coupling row of the Variable, also
 // at the end of the batch [see easy_gains]; and if the Variable is not 0
 // in the stability centre the value of the component there is no longer
 // known

 const auto gain_local_var = [ & ]( Index h , Index g , ColVariable * p ) {
  if( NrEasy && IsEasy[ h ] )
   easy_gains.emplace_back( h , p );
  else
   if( supports ) {
    hard_gains.emplace_back( h , p );
    AlphaC[ h ] = true;
    }
   else {
    if( ! reset[ h ] )
     ++cntreset;
    reset[ h ] = AlphaC[ h ] = true;
    }
  if( std::abs( Lambda[ g ] ) > 1e-12 )
   FModChg( FunctionMod::NaNshift , h );
  };

 // the linear part has no local-to-global map: the global coordinate of each
 // Variable it loses is found through Lambda2Idx, and it is queued for the
 // global removal when no Function refers to it any longer; its value is
 // recomputed anyway, Fi0Lmb having been reset in the 1st loop
 const auto drop_zeroth_vars = [ & ]( const auto & vars ) {
  for( auto v : vars ) {
   const auto it = Lambda2Idx.find( static_cast< ColVariable * >( v ) );
   if( ( it != Lambda2Idx.end() ) && ( --v_ref_count[ it->second ] == 0 ) )
    globally_to_remove.push_back( it->second );
   }
  };

 for( auto imod = v_mod_tmp.begin() ; imod != v_mod_tmp.end() ;
      // note the iterator_expression of the for() obtained by defining
      // a lambda and then immediately applying it to imod
      [ & to_delete , & v_mod_tmp ]( decltype( imod ) & it ) {
       if( to_delete )
        it =  v_mod_tmp.erase( it );
       else
        ++it;
       }( imod ) ) {
  to_delete = false;
  auto mod = *imod;

  // patiently sift through the possible Modification types to find what mod
  // exactly is and react accordingly

  // not that we do not distinguish C05FunctionModVars* from "plain"
  // FunctionModVars*, since the only difference is whether or not the
  // operation is strongly quasi-additive, i.e., it implies or not a "hard"
  // reset, but this has already been acted upon

  {
   // a "naked" FunctionModVars
   auto tmod = memo_pointer_cast< FunctionModVars >( mod );
   if( ! tmod ) {
    // if it is not a "naked" FunctionModVars, it can still be a group of
    // identical *FunctionModVars* "dressed" into a GroupModification
    if( const auto gmod =
        memo_pointer_cast< GroupModification >( mod ) ) {
     // a previous Modification has ended the dense mode: each one has to be
     // processed by itself, right after this one [see is_special_GroupMod()]
     if( f_sparse_lambda ) {
      v_mod_tmp.insert( std::next( imod ) ,
                        gmod->sub_Modifications().begin() ,
                        gmod->sub_Modifications().end() );
      to_delete = true;
      continue;
      }
     // if so, pick the first one and act on it
     tmod = std::static_pointer_cast< FunctionModVars >(
                                         gmod->sub_Modifications().front() );
     }
    }

   if( tmod ) {
    // if we have a *FunctionModVars*, we have to distinguish its exact type
    // and add/delete Variable accordingly; in all cases, however, the
    // Modification is processed and can be deleted
    to_delete = true;

    // whatever Function it comes from, Lambda changes, and with it the
    // place of the Variable of the quadratic 0-th component
    if( f_qf )
     qf_vars = true;

    // auto-promote dense → sparse on the first per-Function (i.e. NOT
    // arriving as a lockstep GroupModification) FunctionModVars*. The
    // dense path assumes a lockstep change across all components, so
    // applying a single-component Mod to it would corrupt the global
    // Lambda. Promotion materialises the identity local-to-global map
    // for every v_c05f[ h ] (and rebuilds Lambda2Idx + v_ref_count from
    // the current dense invariant) before letting the (sparse) handlers
    // below process the Mod. A naked FunctionModVars in the 4th loop
    // can come from either a single-Mod (per-Function by construction)
    // or a non-special GroupMod already flattened by
    // flatten_Modification_list — both signal divergence.
    if( ( ! f_sparse_lambda ) &&
        ( ! memo_pointer_cast< GroupModification >( mod ) ) ) {
     f_sparse_lambda = true;
     Lambda2Idx.clear();
     Lambda2Idx.reserve( LamVcblr.size() );
     for( Index i = 0 ; i < LamVcblr.size() ; ++i )
      Lambda2Idx.emplace( LamVcblr[ i ] , i );
     // in dense mode every v_c05f[ h ] (and f_lf, if any) sees the
     // full LamVcblr in identity order, so each global slot is
     // referenced by every component; f_qf only by those it has
     v_ref_count.assign( LamVcblr.size() ,
                         v_c05f.size() + ( f_lf ? 1 : 0 ) );
     if( f_qf )
      for( auto g : v_qf2global )
       ++v_ref_count[ g ];
     // identity map of size NumVar + 1 with trailing Inf< Index >()
     const Index lN = LamVcblr.size();
     v_local2global.assign( v_c05f.size() , {} );
     for( Index h = 0 ; h < v_c05f.size() ; ++h ) {
      auto & id_map = v_local2global[ h ];
      id_map.reserve( lN + 1 );
      for( Index i = 0 ; i < lN ; ++i )
       id_map.push_back( i );
      id_map.push_back( Inf< Index >() );
      }
     }

        if( const auto ttmod =
        memo_pointer_cast< FunctionModVarsAddd >( tmod ) ) {
     if( f_sparse_lambda ) {
      // Sparse Lambda Addd: ttmod->first() is local (= loc_NV[ h ] at
      // the time the Mod was issued) and ttmod->vars() is the subset
      // of new globals that v_c05f[ h ] actually couples to. We
      // translate each ColVariable * to its global LamVcblr index —
      // appending it to the global Lambda only the first time we
      // encounter it across all sparse Mods — and extend
      // v_local2global[ h ] accordingly.

      const auto h = get_index_of_component( ttmod->function() );

      // the Variable can also come from a Function that is not a
      // component, the linear part being one: they enter the global
      // vocabulary like all the others, but there is no local-to-global
      // map of a component to extend
      auto * mp = ( h < NrFi ) ? & v_local2global[ h ] : nullptr;

      // strip the Inf< Index >() terminator before appending; we will
      // re-append it once we're done with this h's add Mod
      if( mp && ( ! mp->empty() ) && ( mp->back() == Inf< Index >() ) )
       mp->pop_back();

      for( auto v : ttmod->vars() ) {
       const auto p = static_cast< ColVariable * >( v );
       auto [ it , inserted ] =
                              Lambda2Idx.try_emplace( p , LamVcblr.size() );
       if( inserted ) {
        LamVcblr.push_back( p );
        v_ref_count.push_back( 1 );
        ++to_add;  // a genuinely new global variable was added
        }
       else {
        // v_c05f[ h ] picks up an already-existing global; the global
        // slot is now referenced by one more component, which the
        // Rngd / Sbst handlers will decrement back on removal
        const Index g = it->second;
        ++v_ref_count[ g ];
        if( mp && ( g < NumVar ) )
         gain_local_var( h , g , p );
        gnd_vars = true;
        }
       if( mp )
        mp->push_back( it->second );
       }

      // re-append the terminator; the global slot for the new vars is
      // at the end of LamVcblr / v_local2global[ h ], so monotonicity
      // is preserved by construction
      if( mp )
       mp->push_back( Inf< Index >() );
      continue;
      }

     // Dense mode: a lockstep group is represented here by its first
     // FunctionModVarsAddd. The new active Variables are also the new global
     // Lambda coordinates, in exactly this order.
     if( ttmod->first() != NumVar + to_add )
      throw( std::logic_error(
                 "BundleSolver::process_outstanding_Modification: "
                 "wrong Variable names in FunctionModVars" ) );
     for( auto * var : ttmod->vars() )
      LamVcblr.push_back( static_cast< ColVariable * >( var ) );
     to_add += ttmod->vars().size();
     continue;

     } // end( if( tmod == FunctionModVarsAddd ) )

    if( const auto ttmod =
        memo_pointer_cast< FunctionModVarsRngd >( tmod ) ) {
     if( f_sparse_lambda ) {
      // Sparse Lambda Rngd: range is in v_c05f[ h ]'s LOCAL index
      // space. Drop the affected local slots from v_local2global[ h ]
      // and decrement the global refcount for each. Any slot whose
      // refcount reaches 0 is queued for global removal (LamVcblr /
      // Lambda* / MasterPB->remove_vars), to be applied in one shot
      // after the 4th loop. Also invalidate linearization errors on
      // any nonzero Lambda removed.
      const auto h = get_index_of_component( ttmod->function() );
      if( h >= NrFi ) {  // the linear part, which is not a component
       drop_zeroth_vars( ttmod->vars() );
       rmvd_vars = true;
       continue;
       }
      auto & m = v_local2global[ h ];
      // m has size loc_NV + 1 with trailing Inf< Index >(); the valid
      // range is [ 0 , loc_NV ).
      const Index loc_NV = m.size() - 1;
      const Index r0 = std::min( ttmod->range().first , loc_NV );
      const Index r1 = std::min( ttmod->range().second , loc_NV );
      bool nonzero = false;
      std::vector< Index > globals;
      for( Index l = r0 ; l < r1 ; ++l ) {
       const Index g = m[ l ];
       globals.push_back( g );
       if( g < NumVar && std::abs( Lambda[ g ] ) > 1e-12 )
        nonzero = true;
       if( --v_ref_count[ g ] == 0 )
        globally_to_remove.push_back( g );
       }
      m.erase( m.begin() + r0 , m.begin() + r1 );
      if( r1 > r0 )
       drop_local_vars( h , nonzero , globals );
      rmvd_vars = true;
      continue;
      }

     rmvd_vars = true;
     Range rng = ttmod->range();

     // if any of the deleted Variable is nonzero, the linearization errors
     // will have to be recomputed for all components, and the value of each
     // of them at the stability center is no longer known: the function
     // after the removal is the one before with that Variable at zero, the
     // shift of 0 the components report holding only where it is so [see
     // drop_local_vars() for the sparse path, which does the same]
     for( Index i = std::min( rng.first , NumVar ) ;
          i < std::min( rng.second , NumVar ) ; ++i )
      if( std::abs( Lambda[ i ] ) > 1e-12 ) {
       std::fill( AlphaC.begin() , AlphaC.end() , true );
       for( Index k = 0 ; k < NrFi ; ++k )
        FModChg( FunctionMod::NaNshift , k );
       break;
       }

     if( ( rng.first == 0 ) && ( rng.second >= NumVar ) ) {
      for( auto & el : Lambda )
       if( std::abs( el ) > 1e-12 ) {
        for( Index k = 0 ; k < NrFi ; ++k )
         FModChg( FunctionMod::NaNshift , k );
        break;
        }
      // the vocabulary loses the existing Variable, not the pending ones
      LamVcblr.erase( LamVcblr.begin() ,
                      LamVcblr.begin() + std::min( Index( LamVcblr.size() ) ,
                                                   NumVar ) );
      NumVar = 0;                      // deleting *all* Variable
      Lambda.clear();
      Lambda1.clear();
      LmbdBst.clear();
      unbind_host();
      if( MasterPB )
       MasterPB->remove_vars( nullptr , 0 );  // remove from MP
      continue;                        // nothing else to do
      }

     // in the dense path the position in LamVcblr is the global one, the
     // pending Variable included, and the range names them all
     LamVcblr.erase( LamVcblr.begin() +
                      std::min( Index( LamVcblr.size() ) , rng.first ) ,
                     LamVcblr.begin() +
                      std::min( Index( LamVcblr.size() ) , rng.second ) );

     if( rng.first >= NumVar ) {  // all the Variable are deleted already
      auto nr = rng.second - rng.first;
      if( nr > to_add )
       throw( std::logic_error(
                  "BundleSolver::process_outstanding_Modification: "
                  "removing non-existing Variable" ) );
      to_add -= nr;               // "virtually" remove them
      continue;                   // nothing else to do
      }
     if( rng.second >= NumVar ) {  // some of the Variable deleted already
      auto nr = rng.second - NumVar;
      if( nr > to_add )
       throw( std::logic_error(
                  "BundleSolver::process_outstanding_Modification: "
                  "removing non-existing Variable" ) );
      to_add -= nr;               // "virtually" remove them
      rng.second = NumVar;
      }
     if( rng.second < NumVar ) {
      // if deleting the last range of Variable nothing has to be done,
      // but deleting Variable "in the middle" rather requires moving
      // down the remaining range of values in Lambda
      std::copy( Lambda.begin() + rng.second , Lambda.end() ,
                 Lambda.begin() + rng.first );
      }
     Subset tdlt( rng.second - rng.first );
     NumVar -= tdlt.size();
     Lambda.resize( NumVar );  // adjust Lambda
     Lambda1.resize( NumVar );
     if( MaxSol > 1 )
      LmbdBst.resize( NumVar );
     std::iota( tdlt.begin() , tdlt.end() , rng.first );
     unbind_host();
     if( MasterPB )
      MasterPB->remove_vars( reinterpret_cast< const int * >( tdlt.data() ) ,
                             int( tdlt.size() ) );  // remove from MP
     continue;

     }  // end( if( ttmod == FunctionModVarsRngd ) )

    if( const auto ttmod =
        memo_pointer_cast< FunctionModVarsSbst >( tmod ) ) {
     if( f_sparse_lambda ) {
      // Sparse Lambda Sbst: subset() lists LOCAL indices in v_c05f[ h ];
      // mirror the Rngd path — drop them from v_local2global[ h ],
      // decrement refcounts, queue globally-dead slots for compaction.
      const auto h = get_index_of_component( ttmod->function() );
      if( h >= NrFi ) {  // the linear part [see the Rngd case]
       drop_zeroth_vars( ttmod->vars() );
       rmvd_vars = true;
       continue;
       }
      auto & m = v_local2global[ h ];
      const Index loc_NV = m.size() - 1;  // exclude trailing Inf< Index >()
      const auto & sbst = ttmod->subset();

      if( sbst.empty() ) {
       // deleting *all* of v_c05f[ h ]'s local Lambda
       bool nonzero = false;
       std::vector< Index > globals;
       for( Index l = 0 ; l < loc_NV ; ++l ) {
        const Index g = m[ l ];
        globals.push_back( g );
        if( g < NumVar && std::abs( Lambda[ g ] ) > 1e-12 )
         nonzero = true;
        if( --v_ref_count[ g ] == 0 )
         globally_to_remove.push_back( g );
        }
       m.assign( { Inf< Index >() } );  // keep only the terminator
       if( loc_NV )
        drop_local_vars( h , nonzero , globals );
       rmvd_vars = true;
       continue;
       }

      // bounded subset removal: drop subset() ∩ [ 0 , loc_NV ) from m
      Subset effective;
      effective.reserve( sbst.size() );
      for( auto l : sbst )
       if( l < loc_NV )
        effective.push_back( l );
      if( effective.empty() ) {
       rmvd_vars = true;
       continue;
       }
      bool nonzero = false;
      std::vector< Index > globals;
      for( auto l : effective ) {
       const Index g = m[ l ];
       globals.push_back( g );
       if( g < NumVar && std::abs( Lambda[ g ] ) > 1e-12 )
        nonzero = true;
       if( --v_ref_count[ g ] == 0 )
        globally_to_remove.push_back( g );
       }
      drop_local_vars( h , nonzero , globals );
      // erase effective[] from m in descending order so earlier erases
      // don't invalidate later positions (effective is ordered ascending
      // per the FunctionModVarsSbst contract).
      for( auto it = effective.rbegin() ; it != effective.rend() ; ++it )
       m.erase( m.begin() + *it );
      rmvd_vars = true;
      continue;
      }

     rmvd_vars = true;

     if( ttmod->subset().empty() ) {  // deleting *all* Variable
      // if any Variable is nonzero, the linearization errors
      // will have to be recomputed for all components
      for( auto & el : Lambda )
       if( std::abs( el ) > 1e-12 ) {
        std::fill( AlphaC.begin() , AlphaC.end() , true );
        for( Index k = 0 ; k < NrFi ; ++k )
         FModChg( FunctionMod::NaNshift , k );
        break;
        }

      // the vocabulary loses the existing Variable, not the pending ones
      LamVcblr.erase( LamVcblr.begin() ,
                      LamVcblr.begin() + std::min( Index( LamVcblr.size() ) ,
                                                   NumVar ) );
      NumVar = 0;
      Lambda.clear();
      Lambda1.clear();
      LmbdBst.clear();
      unbind_host();
      if( MasterPB )
       MasterPB->remove_vars( nullptr , 0 );  // remove from MP
      continue;                        // nothing else to do
      }

     // as in the Rngd case, the subset names positions of LamVcblr, the
     // pending Variable included; it is ordered, hence erased backwards
     for( auto it = ttmod->subset().rbegin() ; it != ttmod->subset().rend() ;
          ++it )
      if( *it < LamVcblr.size() )
       LamVcblr.erase( LamVcblr.begin() + *it );

     if( ttmod->subset().front() >= NumVar ) {
      // all the Variable are deleted already
      if( ttmod->subset().size() > to_add )
       throw( std::logic_error(
                  "BundleSolver::process_outstanding_Modification: "
                  "removing non-existing Variable" ) );
      to_add -= ttmod->subset().size();  // "virtually" remove them
      continue;                          // nothing else to do
      }

     // if any of the deleted Variable is nonzero, the linearization errors
     // will have to be recomputed for all components, and the values at the
     // stability center are no longer known [see the Rngd case above]
     for( auto el : ttmod->subset() ) {
      if( el >= NumVar )
       break;

      if( std::abs( Lambda[ el ] ) > 1e-12 ) {
       std::fill( AlphaC.begin() , AlphaC.end() , true );
       for( Index k = 0 ; k < NrFi ; ++k )
        FModChg( FunctionMod::NaNshift , k );
       break;
       }
      }

     Subset tsbst;
     c_Subset * sbst = & tsbst;
     if( ttmod->subset().back() < NumVar )  // no Variable deleted already
      sbst = & ttmod->subset();             // delete them all
     else {                                 // construct the subset to delete
      // walk back from the end until the first index that already
      // refers to an existing Variable (< NumVar)
      auto sbstit = ttmod->subset().end();
      while( *(--sbstit) >= NumVar ) { }
      tsbst = Subset( ttmod->subset().begin() , ++sbstit );
      auto nr = ttmod->subset().size() - tsbst.size();
      if( nr > to_add )
       throw( std::logic_error(
                  "BundleSolver::process_outstanding_Modification: "
                  "removing non-existing Variable" ) );
      to_add -= nr;               // "virtually" remove them
      }

     Compact( Lambda , *sbst );  // adjust Lambda
     NumVar -= sbst->size();
     Lambda.resize( NumVar );
     Lambda1.resize( NumVar );
     if( MaxSol > 1 )
      LmbdBst.resize( NumVar );
     unbind_host();
     if( MasterPB )
      MasterPB->remove_vars( reinterpret_cast< const int * >( sbst->data() ) ,
                             int( sbst->size() ) );  // remove from MP
     continue;

     }  // end( if( ttmod == FunctionModVarsSbst ) )

    // if control reaches here, this is an unknown *FunctionModVars* (??)
    throw( std::logic_error(
               "BundleSolver::process_outstanding_Modification: "
               "unknown FunctionModVars" ) );

    }  // end( if( tmod == FunctionModVars ) )
   }  // end FunctionModVars
  }  // end( 4th loop, forward )

 // the local-to-global maps may have changed [see local2master()]
 supports_changed();

 // a Variable that no Function has any longer leaves the master, whose
 // linearizations just lose its coefficient and remain what they are. If
 // instead some other Function still has it, so does the master, where the
 // linearizations of the components that have lost it must no longer have a
 // coefficient for it: they are reloaded from the global pool through the new
 // local-to-global map (a reset, which also recomputes their constants), or,
 // if the master has the supports of the components, the Variable leaves
 // that of the component, the rows staying where they are [see
 // MasterProblemBlock::remove_from_support()]. The Variable may have come
 // back to the component afterwards, and then it enters again below
 if( supports ) {
  std::sort( lost_vars.begin() , lost_vars.end() );
  lost_vars.erase( std::unique( lost_vars.begin() , lost_vars.end() ) ,
                   lost_vars.end() );
  for( auto it = lost_vars.begin() ; it != lost_vars.end() ; ) {
   const Index h = it->first;
   const auto & S = MasterPB->get_hard_support( hard_k( h ) );
   std::vector< Index > gone;
   for( ; ( it != lost_vars.end() ) && ( it->first == h ) ; ++it )
    if( ( v_ref_count[ it->second ] > 0 ) &&
        ( std::find( S.begin() , S.end() , it->second ) != S.end() ) )
     gone.push_back( it->second );
   if( ! gone.empty() )
    MasterPB->remove_from_support( hard_k( h ) , gone );
   }
  }
 else
  for( const auto & [ h , g ] : lost_vars )
   if( v_ref_count[ g ] > 0 ) {
    if( ! reset[ h ] )
     ++cntreset;
    reset[ h ] = AlphaC[ h ] = true;
    }

 // a hard component that has got Variable already in the master, and still
 // has them, gets them in its support, with the coefficients of its
 // linearizations in the bundle, in the order of its local Variable [see
 // MasterProblemBlock::add_to_support()]
 if( supports && ( ! hard_gains.empty() ) ) {
  std::sort( hard_gains.begin() , hard_gains.end() );
  hard_gains.erase( std::unique( hard_gains.begin() , hard_gains.end() ) ,
                    hard_gains.end() );
  const Index max_name = get_max_name();
  for( auto it = hard_gains.begin() ; it != hard_gains.end() ; ) {
   const Index h = it->first;
   const auto & S = MasterPB->get_hard_support( hard_k( h ) );
   const auto nloc = v_c05f[ h ]->get_num_active_var();
   Subset lis;
   for( ; ( it != hard_gains.end() ) && ( it->first == h ) ; ++it ) {
    const auto li = v_c05f[ h ]->is_active( it->second );
    if( li >= nloc )
     continue;
    const Index g = v_local2global[ h ][ li ];
    if( ( g < NumVar ) &&
        ( std::find( S.begin() , S.end() , g ) == S.end() ) )
     lis.push_back( li );
    }
   if( lis.empty() )
    continue;
   std::sort( lis.begin() , lis.end() );
   std::vector< Index > vars( lis.size() );
   for( Index i = 0 ; i < lis.size() ; ++i )
    vars[ i ] = v_local2global[ h ][ lis[ i ] ];

   std::vector< std::vector< double > > coefficients( max_name );
   for( Index slot = 0 ; slot < max_name ; ++slot ) {
    if( ( ! is_bundle_item( slot ) ) || ( ItemVcblr[ slot ].first != h ) )
     continue;
    auto & values = coefficients[ slot ];
    values.resize( lis.size() );
    lin_coeffs( h , values.data() , lis , true , ItemVcblr[ slot ].second );
    if( ! f_convex )
     chgsign( values.data() , Index( values.size() ) );
    }
   MasterPB->add_to_support( hard_k( h ) , vars , std::move( coefficients ) );
   }
  }

 if( supports )
  supports_changed();

 // Sparse-mode compaction: old slots are removed from both BundleSolver and
 // the master; pending additions were never installed in either one and are
 // only discarded from LamVcblr and the local-to-global maps.
 if( f_sparse_lambda && ( ! globally_to_remove.empty() ) ) {
  // sort + dedup (defensive — a slot can in principle be queued multiple
  // times if two h's removed their last reference)
  std::sort( globally_to_remove.begin() , globally_to_remove.end() );
  globally_to_remove.erase( std::unique( globally_to_remove.begin() ,
                                          globally_to_remove.end() ) ,
                            globally_to_remove.end() );
  for( auto g : globally_to_remove )
   if( g >= v_ref_count.size() )
    throw( std::logic_error(
               "BundleSolver::process_outstanding_Modification: "
               "invalid global Variable removal index" ) );

  // a Variable removed and then added back in the same batch is referenced
  // again by the component that took it back, and it stays
  globally_to_remove.erase( std::remove_if( globally_to_remove.begin() ,
                                            globally_to_remove.end() ,
                                            [ & ]( Index g ) {
                                             return( v_ref_count[ g ] > 0 );
                                             } ) ,
                            globally_to_remove.end() );

  // a Variable added and removed in the same batch is past NumVar: it
  // leaves LamVcblr below like the others, but the master never had it, and
  // it is no longer one of those still to be added
  const Index nold = Index( std::lower_bound( globally_to_remove.begin() ,
                                              globally_to_remove.end() ,
                                              NumVar ) -
                            globally_to_remove.begin() );
  const Index npend = Index( globally_to_remove.size() ) - nold;
  if( npend > to_add )
   throw( std::logic_error(
              "BundleSolver::process_outstanding_Modification: "
              "removing non-existing Variable" ) );
  to_add -= npend;

  // compact LamVcblr / v_ref_count in place; LamVcblr may have been
  // extended past NumVar by sparse FunctionModVarsAddd, those extra
  // entries (new vars, with positive refcount) survive and shift down
  Index w = 0;
  Index g_pos = 0;
  for( Index i = 0 ; i < LamVcblr.size() ; ++i ) {
   if( ( g_pos < globally_to_remove.size() ) &&
       ( globally_to_remove[ g_pos ] == i ) ) {
    ++g_pos;
    continue;
    }
   if( w != i ) {
    LamVcblr[ w ]    = LamVcblr[ i ];
    v_ref_count[ w ] = v_ref_count[ i ];
    }
   ++w;
   }
  LamVcblr.resize( w );
  v_ref_count.resize( w );

  // compact Lambda / Lambda1 / LmbdBst (sized to old NumVar pre-Adds;
  // only positions [ 0 , NumVar ) are affected — the new vars from
  // sparse Adds aren't in Lambda yet, they'll be appended by the
  // post-loop add_vars). Only the first nold entries of
  // globally_to_remove are in [ 0 , NumVar ), the others being pending.
  Index lw = 0;
  Index lg = 0;
  for( Index i = 0 ; i < NumVar ; ++i ) {
   if( ( lg < globally_to_remove.size() ) &&
       ( globally_to_remove[ lg ] == i ) ) {
    ++lg;
    continue;
    }
   if( lw != i ) {
    Lambda[ lw ]   = Lambda[ i ];
    Lambda1[ lw ]  = Lambda1[ i ];
    if( MaxSol > 1 )
     LmbdBst[ lw ] = LmbdBst[ i ];
    }
   ++lw;
   }
  NumVar = lw;
  Lambda.resize( NumVar );
  Lambda1.resize( NumVar );
  if( MaxSol > 1 )
   LmbdBst.resize( NumVar );

  // translate v_local2global[ h ] entries: every surviving global g
  // shifts down by the number of removed entries strictly below it
  for( auto & vmap : v_local2global )
   for( auto & e : vmap ) {
    if( e == Inf< Index >() )
     continue;
    const auto cnt = std::distance(
                       globally_to_remove.begin() ,
                       std::lower_bound( globally_to_remove.begin() ,
                                          globally_to_remove.end() , e ) );
    e -= cnt;
    }

  // rebuild Lambda2Idx with the new compacted indices
  Lambda2Idx.clear();
  for( Index i = 0 ; i < LamVcblr.size() ; ++i )
   Lambda2Idx.emplace( LamVcblr[ i ] , i );

  // tell the Master to drop the old global names (the Master still sees
  // the pre-compaction index space), the pending ones excluded
  unbind_host();
  if( MasterPB && nold )
   MasterPB->remove_vars(
              reinterpret_cast< const int * >( globally_to_remove.data() ) ,
              int( nold ) );
  supports_changed();

  globally_to_remove.clear();
  }

 // The Master reads the local-to-global maps of the easy components. Publish
 // them before adding coupling rows, since both removals and additions may
 // have changed the sparse maps.
 if( f_sparse_lambda && NrEasy && MasterPB &&
     ( rmvd_vars || gnd_vars || to_add ) ) {
  std::vector< std::vector< Index > > easy_local2global;
  for( Index k = 0 ; k < NrFi ; ++k )
   if( IsEasy[ k ] )
    easy_local2global.push_back( v_local2global[ k ] );
  MasterPB->set_easy_local2global( easy_local2global );
  }

 // the easy components that have got a Variable already in the master, or
 // whose term of it has changed, and still have it, get their terms in its
 // coupling row [see easy_gains]
 if( MasterPB && ( ! easy_gains.empty() ) ) {
  std::sort( easy_gains.begin() , easy_gains.end() );
  easy_gains.erase( std::unique( easy_gains.begin() , easy_gains.end() ) ,
                    easy_gains.end() );
  for( const auto & [ h , p ] : easy_gains ) {
   const auto li = v_c05f[ h ]->is_active( p );
   if( li >= v_c05f[ h ]->get_num_active_var() )
    continue;
   const Index g = f_sparse_lambda ? v_local2global[ h ][ li ] : li;
   if( g >= NumVar )
    continue;
   Index easy_id = 0;  // the position of h among the easy components
   for( Index k = 0 ; k < h ; ++k )
    if( IsEasy[ k ] )
     ++easy_id;
   MasterPB->add_easy_coupling( easy_id , g , li );
   }
  }

 // Build the coefficients of every cut currently stored in the master on a
 // tail of new global coordinates, then grow BundleSolver and MasterPB in one
 // operation. MasterPB owns the slot-to-local-row translation; this side owns
 // the component-local-to-global translation and the global-pool names.
 const auto append_pending_variables = [ & ]( Index nadd ) {
  if( nadd == 0 )
   return;

  const Index first = NumVar;
  if( LamVcblr.size() != first + nadd )
   throw( std::logic_error(
              "BundleSolver::process_outstanding_Modification: "
              "pending global Variable count is inconsistent" ) );
  MasterProblemBlock::AddedCutCoefficients coefficients;
  // the new Variable entering the support of each hard component, if the
  // master stores its cuts on it [see MasterProblemBlock::add_vars()]
  std::vector< std::vector< Index > > new_support;
  if( MasterPB ) {
   coefficients.resize( NrFi - NrEasy );

   std::vector< Subset > local_indices;
   std::vector< std::vector< Index > > global_offsets;

   if( f_sparse_lambda ) {
    local_indices.resize( NrFi );
    global_offsets.resize( NrFi );
    for( Index k = 0 ; k < NrFi ; ++k ) {
     if( NrEasy && IsEasy[ k ] )
      continue;
     const Index loc_n = v_c05f[ k ]->get_num_active_var();
     const auto & map = v_local2global[ k ];
     if( map.size() < loc_n )
      throw( std::logic_error(
                 "BundleSolver::process_outstanding_Modification: "
                 "inconsistent local-to-global map" ) );
     std::vector< bool > seen( nadd , false );
     for( Index li = 0 ; li < loc_n ; ++li ) {
      const Index global = map[ li ];
      if( global < first || global >= first + nadd )
       continue;
      const Index offset = global - first;
      if( seen[ offset ] )
       throw( std::logic_error(
                  "BundleSolver::process_outstanding_Modification: "
                  "duplicate global Variable in a component" ) );
      seen[ offset ] = true;
      local_indices[ k ].push_back( li );
      global_offsets[ k ].push_back( offset );
      }
     }
    if( MasterPB->has_hard_supports() ) {
     new_support.resize( NrFi - NrEasy );
     for( Index k = 0 ; k < NrFi ; ++k )
      if( ! ( NrEasy && IsEasy[ k ] ) )
       for( auto o : global_offsets[ k ] )
        new_support[ hard_k( k ) ].push_back( first + o );
     }
    }

   const Index max_name = get_max_name();
   for( Index slot = 0 ; slot < max_name ; ++slot ) {
    if( ! is_bundle_item( slot ) )
     continue;
    const auto [ k , pool_name ] = ItemVcblr[ slot ];
    if( NrEasy && IsEasy[ k ] )
     throw( std::logic_error(
                "BundleSolver::process_outstanding_Modification: "
                "an easy component owns a bundle item" ) );

    const int hk = hard_k( k );
    if( hk < 0 || hk >= int( coefficients.size() ) )
     throw( std::logic_error(
                "BundleSolver::process_outstanding_Modification: "
                "invalid hard-component index" ) );
    auto & by_slot = coefficients[ hk ];
    if( by_slot.size() < max_name )
     by_slot.resize( max_name );
    auto & values = by_slot[ slot ];
    values.assign( nadd , 0.0 );

    if( f_sparse_lambda ) {
     const auto & subset = local_indices[ k ];
     if( ! subset.empty() ) {
      std::vector< double > local( subset.size() );
      lin_coeffs( k ,
                       local.data() , subset , true , pool_name );
      for( Index h = 0 ; h < subset.size() ; ++h )
       values[ global_offsets[ k ][ h ] ] = local[ h ];
      }
     }
    else {
     if( v_c05f[ k ]->get_num_active_var() < first + nadd )
      throw( std::logic_error(
                 "BundleSolver::process_outstanding_Modification: "
                 "dense component has too few active Variables" ) );
     lin_coeffs( k ,
                 values.data() , Range( first , first + nadd ) , pool_name );
     }

    if( ! f_convex )
     chgsign( values.data() , nadd );
    }
   }

  NumVar += nadd;
  Lambda.resize( NumVar , 0 );
  Lambda1.resize( NumVar , 0 );
  if( MaxSol > 1 )
   LmbdBst.resize( NumVar , 0 );
  if( MasterPB )
   MasterPB->add_vars( int( nadd ) , std::move( coefficients ) ,
                       new_support );
  supports_changed();
  };

 // at this point, the set of Variable in the BundleSolver/Master Problem
 // coincides with the set of Variable in the C05Function(s), save for the
 // Variable to be added: in other words, the positions from 0 no NumVar - 1
 // in the linearizations corresponds to what BundleSolver expects

 //- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 // 5th loop: handle "horizontal" changes, i.e., changes of a given range
  // (subset) of entries in all the linearizations, i.e., C05FunctionMod* and
 // C05FunctionModLin* with which().empty(). the component is reloaded from
 // its global pool whatever entries have changed, the master holding copies
 // of the linearizations that a subset would not refresh. if
 // Variable have been removed the original indices in the Modification need
 // be translated, and in fact if Variable in the range have been removed
 // the range can be shrank, up to disappearing altogether. the mapping is
 // more difficult if Variable have also been added. however we can exploit
 // the property that if a Variable ever has a name that is larger than its
 // index in the Modification, this can only mean that the Variable has been
 // removed and then re-added after that the Modification has been issued.
 // these Variable can therefore be ignored, since (unless they have been
 // re-removed) they will be added in the end
 //
 // this is the final loop, so the list must be empty at the end

 for( ; ! v_mod_tmp.empty() ; v_mod_tmp.pop_front() ) {
  auto mod = v_mod_tmp.front();  // pick the first Modification

    Index wFi;                     // the affected component
  c_Vec_p_Var * vars;            // the affected Variable

  // patiently sift through the possible Modification types to find what mod
  // exactly is and react accordingly

  // a C05FunctionModRngd, that at this point can only have which().empty()
  if( const auto tmod =
      memo_pointer_cast< C05FunctionModRngd >( mod ) ) {
   if( ! tmod->which().empty() )
    throw( std::logic_error(
               "BundleSolver::process_outstanding_Modification: "
               "unexpected nonempty C05FunctionModRngd" ) );

      wFi = get_index_of_component( tmod->function() );
   vars = & tmod->vars();
   goto done;
   }

  // a C05FunctionModSbst, that at this point can only have which().empty()
  if( const auto tmod =
      memo_pointer_cast< C05FunctionModSbst >( mod ) ) {
   if( ! tmod->which().empty() )
    throw( std::logic_error(
               "BundleSolver::process_outstanding_Modification: "
               "unexpected nonempty C05FunctionModSbst" ) );

      wFi = get_index_of_component( tmod->function() );
   vars = & tmod->vars();
   goto done;
   }

  // a C05FunctionModLinRngd implies that a specific range in all the
  // linearizations must be changed (by adding something)
  if( const auto tmod =
      memo_pointer_cast< C05FunctionModLinRngd >( mod ) ) {
   wFi = get_index_of_component( tmod->function() );
   vars = & tmod->vars();
   goto done;
   }

  // a C05FunctionModLinSbst implies that a specific subset in all the
  // linearizations must be changed (by adding something)
  if( const auto tmod =
           memo_pointer_cast< C05FunctionModLinSbst >( mod ) ) {
   wFi = get_index_of_component( tmod->function() );
   vars = & tmod->vars();
   goto done;
   }

  // it is neither of the above: this should not happen
  throw( std::logic_error(
             "BundleSolver::process_outstanding_Modification: "
             "unexpected Modification slipped in" ) );

  /* The component and the Variable the Modification speaks of have been
   * identified. The only thing done with them is the reset of the component
   * below, the master holding copies of the linearizations that have to be
   * reloaded whatever entries of them have changed; hence the names need
   * not be actualised against the additions and the removals, and the one
   * question left is whether any of those Variable is still "active" in
   * that component, since if none is there is nothing to reload. The
   * question is asked of the component the Modification comes from, each of
   * them having its own "active" Variable when the Lambda is sparse. */

  done:if( rmvd_vars ) {
   auto cf = v_c05f[ wFi ];
   auto vit = std::find_if( vars->begin() , vars->end() ,
                            [ cf ]( auto v ) {
                             return( cf->is_active( v ) <
                                     cf->get_num_active_var() );
                             } );
   if( vit == vars->end() )  // no Variable of the Modification is "active"
    continue;                // any more: there is nothing to reload
   }

  // now actually do it: the master holds copies of the linearizations, so
  // telling its Solver to read them again would give back the stale ones;
  // the linearizations of the component are rather reloaded from its global
  // pool as they are now, which is a reset (an easy component has none, and
  // is in the master through its inner Block)
  if( ! ( NrEasy && IsEasy[ wFi ] ) ) {
   if( ! reset[ wFi ] )
    ++cntreset;
   reset[ wFi ] = AlphaC[ wFi ] = true;
   }

  }  // end( 5th loop, forward )

 //- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 // if there are Variable to add, do it now in one blow.
 // There is a trade-off here: doing this now causes the master AddVars
 // pass to (indirectly) call get_linearization_coefficients() on a
 // smaller set of linearizations if additions are done, but on the
 // other hand increases NumVar and therefore the work done in later
 // stages. Hence, this is done here only if no additions are done.

 bool toadd = std::find_if( Addd.begin() , Addd.end() ,
                            []( Subset & Ak ) { return( ! Ak.empty() ); }
                            ) != Addd.end();
 if( to_add && ( ! toadd ) ) {
  append_pending_variables( to_add );
  to_add = 0;  // done already
  }

 //- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 // if there are linearization to add/change, do it now in one blow
 //
  // note that changing a linearization is identical to adding one, even if
 // the change was limited to a range/subset of the entries: the master takes
 // a linearization whole, and modify_cut() rewrites the pair (g, constant)
 //
 // yet, handling of additions and changes differs depending on BPar7.
 // in particular, if ( BPar7 & 4 ), then additions to the global pool
 // imply additions to the bundle, otherwise just marking that the
 // linearization exists
 //
 // note that if ( BPar7 & 3 ) == 3 (2 being handled as 1), BundleSolver
 // will happily delete from the global pool any linearization it deletes
 // from the bundle; if also
 // ! ( BPar7 & 4 ), one could therefore think it appropriate to delete
 // from the global pool any linearization that is added. however, we do not
 // do that, just refraining to add them to the bundle. these will likely be
 // overwritten during the optimization, and if memory is a problem then the
 // global pools should just be sized accordingly

 if( toadd ||
     ( std::find_if( Chgd.begin() , Chgd.end() ,
                     []( Subset & Ck ) { return( ! Ck.empty() ); }
                     ) != Chgd.end() ) ) {
  // at least a component has had linearizations added or changed

  for( Index k = 0 ; k < NrFi ; ++k ) {
   if( Addd[ k ].empty() && Chgd[ k ].empty() )  // nothing to see here
    continue;                                    // move on

   if( Addd[ k ].empty() && ( Chgd[ k ].size() >= NrItems[ k ] ) ) {
    // all existing items change and no new one is added
    if( ! reset[ k ] )
     ++cntreset;
    reset[ k ] = AlphaC[ k ] = true;             // this is a reset
    continue;
    }

   // first, cleanup Chgd[ k ] from linearizations not in the bundle
   if( ! Chgd[ k ].empty() ) {
    Subset tmp;
    for( auto i : Chgd[ k ] )
     if( InvItemVcblr[ k ][ i ] >= vBPar2.back() )
      tmp.push_back( i );

    if( ! tmp.empty() ) {
     if( tmp.size() >= Chgd[ k ].size() ) {
      Chgd[ k ].clear();
      if( Addd[ k ].empty() )  // nothing more to see here
       continue;               // move off
      }
     else
      set_difference_in_place( Chgd[ k ] , tmp );
     }
    }

   // now, if ! ( BPar7 & 4 ), also cleanup Addd[ k ] from linearizations
   // not in the bundle, but in doing so mark them into InvItemVcblr unless
   // ( BPar7 & 3 ) == 3, in which case BundleSolver does not care if there
   // are existing linearizations because it anyway freely overwrites them
   // note that for linearizations in the bundle, being in Addd[ k ] is the
   // same as being in Chgd[ k ]: the linearization has changed, and the
   // master problem must be changed to reflect this
   if( ( ! ( BPar7 & 4 ) ) && ( ! Addd[ k ].empty() ) ) {
    Subset tmp;
    for( auto i : Addd[ k ] )
     if( InvItemVcblr[ k ][ i ] >= vBPar2.back() ) {
      InvItemVcblr[ k ][ i ] = pool_mode() == 3 ? InINF : vBPar2.back();
      tmp.push_back( i );
      }

    if( ! tmp.empty() ) {
     if( tmp.size() >= Addd[ k ].size() ) {
      Addd[ k ].clear();
      if( Chgd[ k ].empty() )  // nothing more to see here
       continue;               // move off
      }
     else
      set_difference_in_place( Addd[ k ] , tmp );
     }
    }

   // compute the union between Addd[ k ] and Chgd[ k ] into Addd[ k ]
   set_union_in_place( Addd[ k ] , std::move( Chgd[ k ] ) );

   // finally, add the resulting stuff to the bundle
   for( auto i : Addd[ k ] )
    add_to_bundle( k , i );
   }
  }  // end( if( additions or changes ) )

 //- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 // if some component need be reset, reset the linearizations: since
 // reset[ k ] ==> AlphaC[ k ], later on also the constants will be reset

 // MasterPB owns copies of the bundle rows, so merely invalidating its Solver
 // would reload the same stale rows. Always copy reset linearizations back
 // from the component global pools, also when every hard component is reset.
 if( cntreset )
  for( Index k = 0 ; k < NrFi ; ++k )
   if( reset[ k ] )  // reset[ k ] ==> ! IsEasy[ k ]
    reload_component_bundle( k );

 //- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 // if there are constants to change entirely, do it now in one blow
  // note: in case of a full reset, get_linearization_coefficients() is
 //       called twice, once in ChgSubG() (via GetGi()) and once in the
 //       loop below; this has the potential to be horribly inefficient
 //       whenever a component is expensive to ask for its coefficients

 if( std::find( AlphaC.begin() , AlphaC.end() , false ) == AlphaC.end() ) {
  for( auto & cchk : Cchg )  // all components have been reset
   cchk.clear();             // no need to change them individually

  ResetAlfa( NrFi );
  }
 else
  for( Index k = 0 ; k < NrFi ; ++k )
   if( AlphaC[ k ] ) {  // all the constants of this component are reset
    Cchg[ k ].clear();  // no need to change them individually

    ResetAlfa( k );
    }

 //- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 // if there subsets of Alphas to change, do it now

 if( std::find_if( Cchg.begin() , Cchg.end() ,
                   []( Subset & Ck ) { return( ! Ck.empty() ); }
                   ) != Cchg.end() ) {
  for( Index k = 0 ; k < NrFi ; ++k ) {
   const Index loc_NV = f_sparse_lambda ? v_c05f[ k ]->get_num_active_var()
                                        : NumVar;
   std::vector< VarValue > Gi( loc_NV );
   for( auto i : Cchg[ k ] )
    if( InvItemVcblr[ k ][ i ] < vBPar2.back() ) {
     auto Ai = rs( cw( k ) * v_c05f[ k ]->get_linearization_constant( i ) );

     #ifndef NDEBUG
      if( std::isnan( Ai ) )  // linearization no longer valid
       throw( std::logic_error(
                  "BundleSolver::CheckBundle: "
                  "inexistent linearization" ) );
     #endif

     // recover the (possibly changed) subgradient of linearization i: an
     // AllEntriesChanged / AllLinearizationChanged oracle Modification is
     // routed here as a constant change, but it may also have moved g (the
     // PolyhedralFunction component case: a "modify rows" alters the active
     // piece). Re-installing only the constant via modify_alpha would leave
     // the master carrying a stale g and hence a cut that no longer
     // under-estimates the new function: the dual master would then pick a
     // direction along which the true Fi worsens. So push both g and the
     // constant through modify_cut. chgsign matches the convex-min space of
     // get_linearization_coefficients for concave problems
     lin_coeffs( k , Gi.data() ,
                                                  Range( 0 , loc_NV ) , i );
     if( ! f_convex )
      chgsign( Gi.data() , loc_NV );

     if( MasterPB ) {
      // the physical subgradient as the master takes it [see master_cut()];
      // MPB converts it to the active primal/dual storage convention
      auto g_master = master_cut( k , Gi.data() , loc_NV );
      MasterPB->modify_cut( hard_k( k ) , int( InvItemVcblr[ k ][ i ] ) ,
                            std::move( g_master ) , Ai );
      }
    }
   }
  }

 //- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 // if there are (still) Variable to add, do it now in one blow


 if( to_add ) {
  append_pending_variables( to_add );
  }

 rebind_host();
 if( lc_chgd )
  read_lc_again();

 // the Variable of the quadratic 0-th component are now where the 4th loop
 // has put them in Lambda: its map and its rho are read anew, and compute()
 // gives the latter to the master, Fi0Lmb saying that it is out of date
 if( qf_vars && f_qf ) {
  map_zeroth_quadratic();
  read_zeroth_quadratic();
  Fi0Lmb = INFshift;
  }

 //- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 // and this, finally, is all! (save possibly some checks)

 //!! PrintBundle();
 #if CHECK_DS & 1
  CheckBundle();
 #endif
 #if CHECK_DS & 4
  CheckAlpha();
 #endif

 }  // end( BundleSolver::process_outstanding_Modification )

/*--------------------------------------------------------------------------*/

#ifndef NDEBUG

void BundleSolver::CheckBundle( void )
{
 std::ostream * wlog = ( ( ! f_log ) || ( LogVerb <= 1 ) ) ? & std::cerr
                                                           : f_log;
 // check vBPar2
 for( Index k = 0 ; k < NrFi ; ++k )
  if( Index( v_c05f[ k ]->get_int_par( C05Function::intGPMaxSz ) )
      != vBPar2[ k ] )
   *wlog << "size of global pool " << k << " does not match" << std::endl;

 // check ItemVcblr against InvItemVcblr and Master
 Subset tmp( NrFi , 0 );
 for( Index i = 0 ; i < get_max_name() ; ++i )
  if( is_bundle_item( i ) ) {
   ++tmp[ ItemVcblr[ i ].first ];
   if( wcomponent_global( i ) != ItemVcblr[ i ].first + 1 ) {
    *wlog << "position " << i << " in the bundle should be of component "
          << ItemVcblr[ i ].first << " but Master says ";
    if( wcomponent_global( i ) == InINF )
     *wlog << "empty" << std::endl;
    else
     *wlog << wcomponent_global( i ) - 1 << std::endl;
    }

   if( InvItemVcblr[ ItemVcblr[ i ].first ][ ItemVcblr[ i ].second ] != i )
    *wlog << "position " << i << " in the bundle shoud be linearization "
          << ItemVcblr[ i ].second << " of component "
          << ItemVcblr[ i ].first << " but InvItemVcblr disagrees"
          << std::endl;
   }
  else
   if( wcomponent_global( i ) < InINF )
    *wlog << "position " << i
          << " in the bundle should be empty but Master says "
          << wcomponent_global( i ) << std::endl;

 // check NrItems
 if( int diff = ( NrItems.back() - std::accumulate( NrItems.begin() ,
                                                    NrItems.begin() + NrFi ,
                                                    Index( 0 ) ) ) != 0 )
  *wlog << " NrItems[ NrFi ] = " << NrItems.back() << " but the sum is "
        <<  NrItems.back() + diff  << std::endl;

 for( Index k = 0 ; k < NrFi ; ++k )
  if( tmp[ k ] != NrItems[ k ] )
   *wlog << "counted " << tmp[ k ] << " items in the bundle for component "
         << k << " but NrItems says " << NrItems[ k ] << std::endl;

 // check InvItemVcblr against ItemVcblr and C05Function
 for( Index k = 0 ; k < NrFi ; ++k )
  for( Index i = 0 ; i < vBPar2[ k ] ; ++i ) {
   if( ( InvItemVcblr[ k ][ i ] < InINF ) &&
       ( ! v_c05f[ k ]->is_linearization_there( i ) ) )
    *wlog << "linearization " << i << " in pool " << k
          << " does not exist" << std::endl;

   if( ( InvItemVcblr[ k ][ i ] == InINF ) &&
       v_c05f[ k ]->is_linearization_there( i ) )
    *wlog << "linearization " << i << " in pool " << k
          << " unaccounted for" << std::endl;

   if( ( InvItemVcblr[ k ][ i ] < vBPar2.back() ) &&
       ( ( ItemVcblr[ InvItemVcblr[ k ][ i ] ].first != k ) ||
         ( ItemVcblr[ InvItemVcblr[ k ][ i ] ].second != i ) ) )
    *wlog << "linearization " << i << " in pool " << k
          << " should be in bundle in position "
          << InvItemVcblr[ k ][ i ] << " but ItemVcblr disagrees"
          << std::endl;

   if( ( InvItemVcblr[ k ][ i ] < ( pool_mode() ? vBPar2.back() : InINF ) )
       && ( i >= MaxItem[ k ] ) )
    *wlog << "item in position " << i << " of pool " << k
          << " but MaxItem says " << MaxItem[ k ] << std::endl;

   if( ( InvItemVcblr[ k ][ i ] >= ( pool_mode() ? vBPar2.back() : InINF ) )
       && ( i < FrFItem[ k ] ) )
     *wlog << "free item in position " << i << " of pool " << k
           << " but FrFItem says " << FrFItem[ k ] << std::endl;

   }  // end( for( i ) )

 // check FreList (if there is anything to check)
 if( ! FreList.empty() ) {
  // copy FreList to a vector to check it (this only works since the
  // underlying container is a std::vector< Index >) and the topmost
  // element in a heap is the first element of the vector
  tmp.resize( FreList.size() );
  std::copy( &( FreList.top() ) , &( FreList.top() ) + FreList.size() ,
             tmp.begin() );
  std::sort( tmp.begin() , tmp.end() );

  for( auto i : tmp )
   if( is_bundle_item( i ) )
    *wlog << "item " << i << " in FreList is not free" << std::endl;

  for( Index i = 0 ; i < get_max_name() ; ++i )
   if( ! is_bundle_item( i ) ) {
    auto it = std::lower_bound( tmp.begin() , tmp.end() , i );
    if( ( it == tmp.end() ) || ( *it != i ) )
     *wlog << "free item " << i << " not in FreList" << std::endl;
    }
  }
 }  // end( BundleSolver::CheckBundle )

/*--------------------------------------------------------------------------*/

void BundleSolver::CheckAlpha( void )
{
 std::ostream * wlog = ( ( ! f_log ) || ( LogVerb <= 1 ) ) ? & std::cerr
                                                           : f_log;
 *wlog << def;
 std::vector< VarValue > G( NumVar );
 const double eps = 1e-8;

 for( Index i = 0 ; i < get_max_name() ; ++i )
  if( is_bundle_item( i ) ) {
   lin_coeffs( ItemVcblr[ i ].first , G.data() ,
                                                        Range( 0 , NumVar ) ,
                                                     ItemVcblr[ i ].second );
   if( ! f_convex )
    chgsign( G.data() , NumVar );
   double lin_cst = rs( v_c05f[ ItemVcblr[ i ].first
                           ]->get_linearization_constant(
                                                   ItemVcblr[ i ].second ) );
   double dotLG = std::inner_product( Lambda.begin() , Lambda.end() ,
                                     G.begin() , double( 0 ) );
   double ref = UpRifFi[ ItemVcblr[ i ].first ];
   double tAi = ref - lin_cst - dotLG;

   if( std::abs( tAi - read_alpha_global( i ) ) >= eps *
       std::max( std::max( std::abs( tAi ) ,
                           std::abs( UpRifFi[ ItemVcblr[ i ].first ] ) ) ,
                 double( 1 ) ) )
    *wlog << std::endl << "Alfa[ " << i << " ]: F = " << tAi << " ~ M = "
          << read_alpha_global( i ) << " (F-M = " << shrt4
          << ( tAi - read_alpha_global( i ) ) << def << ")"
          << " | k=" << ItemVcblr[ i ].first
          << " UpRifFi=" << shrt4 << ref
          << " lin_const=" << lin_cst << " <L,G>=" << dotLG << def;
    }

 }  // end( BundleSolver::CheckAlpha )

/*--------------------------------------------------------------------------*/

void BundleSolver::CheckLBs( void )
{
 // diagnostic cross-check between the global lower bounds stored in
 // LowerBound / inside the C05Functions and those used by MasterPB.
 // Currently only the global bound is checked; per-component bounds
 // need a MasterPB-side getter that does not yet exist.
 std::ostream * wlog = ( ( ! f_log ) || ( LogVerb <= 1 ) ) ? & std::cerr
                                                           : f_log;
 *wlog << def;

 auto GLB = f_convex ?   f_Block->get_valid_lower_bound( false )
                     : - f_Block->get_valid_upper_bound( false );

 if( TrueLB ) {  // a finite global lower bound is set
  if( LowerBound.back() == -INFshift ) {
   *wlog << std::endl << "TrueLB but no stored global bound";
   if( GLB > -INFshift )
    *wlog << std::endl << "finite global bound " << rs( GLB )
          << " available but not set";
   }
  }
 else {
  if( GLB > -INFshift )
   *wlog << std::endl << "finite global bound " << rs( GLB )
         << " available but not set";

  GLB =  f_convex ?   f_Block->get_valid_lower_bound( true )
                  : - f_Block->get_valid_upper_bound( true );
  if( GLB != LowerBound.back() )
   *wlog << std::endl << "conditional global bound = " << rs( GLB )
         << " != from stored = " << rs( LowerBound.back() );
  }

 }  // end( BundleSolver::CheckLBs )

/*--------------------------------------------------------------------------*/

void BundleSolver::PrintBundle( void )
{
 std::ostream * wlog = ( ( ! f_log ) || ( LogVerb <= 1 ) ) ? & std::cerr
                                                           : f_log;
 *wlog << def << std::endl << "Lambda = [ ";
 for( Index h = 0 ; h < NumVar - 1 ; ++h )
  *wlog << Lambda[ h ] << ", ";
 *wlog << Lambda.back() << " ]";

  std::vector< VarValue > G( NumVar );

 *wlog << std::endl;
 for( Index i = 0 ; i < get_max_name() ; ++i ) {
  *wlog << i << "\t";
  if( ! is_bundle_item( i ) ) {
   *wlog << "[empty]" << std::endl;
   continue;
   }

  auto wFi = ItemVcblr[ i ].first;
  auto j = ItemVcblr[ i ].second;
  *wlog << wFi << "\t" << j << "\t[ ";

  lin_coeffs( wFi , G.data() ,
                                                 Range( 0 , NumVar ) , j );
  if( ! f_convex )
   chgsign( G.data() , NumVar );

  for( Index h = 0 ; h < NumVar - 1 ; ++h )
   *wlog << G[ h ] << ", ";

  *wlog << G.back() << " ]\t"
         << rs( cw( wFi ) * v_c05f[ wFi ]->get_linearization_constant( j ) )
         << "\t" << read_alpha_global( i ) << std::endl;
  }
 }

#endif

/*--------------------------------------------------------------------------*/
/*------------------ CLASS BundleSolverState -------------------------------*/
/*--------------------------------------------------------------------------*/
/*----------------------- PUBLIC PART OF THE CLASS -------------------------*/
/*--------------------------------------------------------------------------*/

void BundleSolverState::deserialize( const netCDF::NcGroup & group )
{
 auto nv = group.getDim( "BundleSolver_NumVar" );
 if( nv.isNull() )
  throw( std::logic_error(
                      "BundleSolverState::deserialize: missing NumVar" ) );

 NumVar = nv.getSize();

 auto l = group.getVar( "BundleSolver_Lambda" );
 if( l.isNull() )
  throw( std::logic_error(
                      "BundleSolverState::deserialize: missing Lambda" ) );

 Lambda.resize( nv.getSize() );
 l.getVar( Lambda.data() );

 auto tt = group.getVar( "BundleSolver_t" );
 if( tt.isNull() )
  throw( std::logic_error( "BundleSolverState::deserialize: missing t" ) );

 tt.getVar( &t );

 auto nf = group.getDim( "BundleSolver_NrFi" );
 if( nf.isNull() )
  throw( std::logic_error(
                      "BundleSolverState::deserialize: missing NrFi" ) );

 NrFi = nf.getSize();
 --NrFi;

 auto nup = group.getDim( "BundleSolver_UpFiLmbdef" );
 if( nup.isNull() ) {
  UpFiLmbdef = 0;
  UpFiLmb.clear();
  }
 else {
  UpFiLmbdef = nup.getSize();
  auto vup = group.getVar( "BundleSolver_UpFiLmb" );
  if( vup.isNull() )
   throw( std::logic_error(
                      "BundleSolverState::deserialize: missing UpFiLmb" ) );

  UpFiLmb.resize( NrFi + 1 );
  vup.getVar( UpFiLmb.data() );
  }

 auto nlw = group.getDim( "BundleSolver_LwFiLmbdef" );
 if( nlw.isNull() ) {
  LwFiLmbdef = 0;
  LwFiLmb.clear();
  }
 else {
  LwFiLmbdef = nlw.getSize();
  auto vup = group.getVar( "BundleSolver_LwFiLmb" );
  if( vup.isNull() )
   throw( std::logic_error(
                      "BundleSolverState::deserialize: missing LwFiLmb" ) );

  LwFiLmb.resize( NrFi + 1 );
  vup.getVar( LwFiLmb.data() );
  }

 auto f0 = group.getVar( "BundleSolver_Fi0Lmb" );
 if( f0.isNull() )
  Fi0Lmb = 0;
 else
  f0.getVar( &Fi0Lmb );

 auto lb = group.getVar( "BundleSolver_global_LB" );
 if( lb.isNull() )
  global_LB = -BundleSolver::INFshift;
 else
  lb.getVar( &global_LB );

 v_comp_State.resize( nf.getSize() , nullptr );

 for( BundleSolver::Index i = 0 ; i < v_comp_State.size() ; ++i ) {
  auto gi = group.getGroup( "Component_State_" + std::to_string( i ) );
  if( ! gi.isNull() )
    v_comp_State[ i ] = State::new_State( gi );
  }
 }  // end( BundleSolverState::deserialize )

/*--------------------------------------------------------------------------*/

void BundleSolverState::serialize( netCDF::NcGroup & group ) const
{
 // always call the method of the base class first
 State::serialize( group );

 auto nv = group.addDim( "BundleSolver_NumVar" , NumVar );

 ( group.addVar( "BundleSolver_Lambda" , netCDF::NcDouble() , nv ) ).putVar(
                                       { 0 } , { NumVar } , Lambda.data() );

 ( group.addVar( "BundleSolver_t" , netCDF::NcDouble() ) ).putVar( &t );

 auto nfi = group.addDim( "BundleSolver_NrFi" , NrFi + 1 );

 if( UpFiLmbdef ) {
  group.addDim( "BundleSolver_UpFiLmbdef" , UpFiLmbdef );
  ( group.addVar( "BundleSolver_UpFiLmb" , netCDF::NcDouble() , nfi )
    ).putVar( { 0 } , { NrFi + 1 } , UpFiLmb.data() );
  }

 if( LwFiLmbdef ) {
  group.addDim( "BundleSolver_LwFiLmbdef" , LwFiLmbdef );
  ( group.addVar( "BundleSolver_LwFiLmb" , netCDF::NcDouble() , nfi )
    ).putVar( { 0 } , { NrFi + 1 } , LwFiLmb.data() );
  }

 if( Fi0Lmb != 0 )
  ( group.addVar( "BundleSolver_Fi0Lmb" , netCDF::NcDouble() )
    ).putVar( & Fi0Lmb );

 if( global_LB > - BundleSolver::INFshift )
  ( group.addVar( "BundleSolver_global_LB" , netCDF::NcDouble() )
    ).putVar( & global_LB );

 for( Index i = 0 ; i < NrFi ; ++i ) {
  if( ! v_comp_State[ i ] )
   continue;

  auto gi = group.addGroup( "Component_State_" + std::to_string( i ) );
  v_comp_State[ i ]->serialize( gi );
  }
 }  // end( BundleSolverState::serialize )

/*--------------------------------------------------------------------------*/
/*----------------------- End File BundleSolver.cpp ------------------------*/
/*--------------------------------------------------------------------------*/
