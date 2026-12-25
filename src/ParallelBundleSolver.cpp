/*--------------------------------------------------------------------------*/
/*-------------------- File ParallelBundleSolver.cpp -----------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Implementation of the ParallelBundleSolver class.
 *
 * \author Antonio Frangioni \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \author Donato Meoli \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \copyright &copy; by Antonio Frangioni, Donato Meoli
 */
/*--------------------------------------------------------------------------*/
/*---------------------------- IMPLEMENTATION ------------------------------*/
/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include "ParallelBundleSolver.h"

#include <deque>

#include <iomanip>

#include <system_error>

/*--------------------------------------------------------------------------*/
/*-------------------------------- MACROS ----------------------------------*/
/*--------------------------------------------------------------------------*/

#define VERBOSE_LOG 1

#if VERBOSE_LOG
 #define BLOG( l , x ) if( f_log && ( LogVerb > l ) ) *f_log << x

 #define BLOG2( l , c , x ) if( f_log && ( LogVerb > l ) && c ) *f_log << x
#else
 #define BLOG( l , x )

 #define BLOG2( l , c , x )
#endif

/*--------------------------------------------------------------------------*/
/*------------------------- NAMESPACE AND USING ----------------------------*/
/*--------------------------------------------------------------------------*/

using namespace SMSpp_di_unipi_it;
using std::ios;
using std::setprecision;

/*--------------------------------------------------------------------------*/
/*-------------------------------- CONSTANTS -------------------------------*/
/*--------------------------------------------------------------------------*/

static constexpr auto InINF = SMSpp_di_unipi_it::Inf< Block::Index >();

/*--------------------------------------------------------------------------*/
/*-------------------------------- FUNCTIONS -------------------------------*/
/*--------------------------------------------------------------------------*/
// set precision for long floats (10 digits)

static inline std::ostream & def( std::ostream & os ) {
 os.setf( ios::scientific, ios::floatfield );
 os << setprecision( 10 );
 return( os );
 }

/*--------------------------------------------------------------------------*/
// set precision for short floats (2 digits)

static inline std::ostream & shrt( std::ostream & os ) {
 os.setf( ios::scientific, ios::floatfield );
 os << setprecision( 2 );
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
/*----------------------------- STATIC MEMBERS -----------------------------*/
/*--------------------------------------------------------------------------*/

// register ParallelBundleSolver to the Solver factory
SMSpp_insert_in_factory_cpp_0( ParallelBundleSolver );

/*--------------------------------------------------------------------------*/
/*------------------ METHODS OF ParallelBundleSolver -----------------------*/
/*--------------------------------------------------------------------------*/

/*--------------------------------------------------------------------------*/
/*-------------------------- OTHER INITIALIZATIONS -------------------------*/
/*--------------------------------------------------------------------------*/

/*--------------------------------------------------------------------------*/
/*------------------- METHODS FOR HANDLING THE PARAMETERS ------------------*/
/*--------------------------------------------------------------------------*/

/*--------------------------------------------------------------------------*/
/*----------------------- OTHER PROTECTED METHODS --------------------------*/
/*--------------------------------------------------------------------------*/

BundleSolver::Index ParallelBundleSolver::InnerLoop( bool extrastep ,
                                                     bool all )
{
 /* The inner loop is divided in three phases:
  *
  * - in the ramp-up phase, min( MaxThread , NrFi - NrEasy ) tasks are
  *   started, each one compute()-ing a different component;
  *
  * - in the cruise phase, the main thread waits for any task to end; the
  *   one that has ended is processed by extracting all the relevant
  *   information, and it is then substituted by another for a different
  *   component;
  *
  * - in the ramp-down phases, the main thread waits for the tasks not
  *   "consumed" already to end, processing each one as it does, but no
  *   other task takes its place, so that eventually the process ends.
  *
  * Note that gathering function values and linearizations from the evaluated
  * components is done in the main thread, and therefore it is a part of the
  * sequential bottleneck; however, this is required since the master problem
  * and all the other BundleSolver data structures are not protected from
  * concurrent access. The thread that has ended is given its next component
  * before the linearizations of the one it has evaluated are gathered, so
  * that it does not wait for them. */
 
 /* The threads this solver does not spend on evaluating the components at
  * once are given to the groups, which spend them on their members: with
  * fewer components than threads the outer loop leaves some of them idle,
  * and a group of many members is exactly what can use them. A group is
  * told once per inner loop, the number depending on how many components
  * there are to evaluate together; the single component is the extreme
  * case, where the outer loop has nothing to spend the threads on and they
  * are all the group's, which is why this comes before the check below. */

 // the threads to run on: MaxThread, or those the process can create if
 // fewer [see get_pool()], none (the sequential loop) if it creates none.
 // The pool is sized for the components evaluated at once, and for all
 // MaxThread when the groups have some to spend on their members
 const Index hard = NrFi - NrEasy;
 Index nthr = 0;
 if( MaxThread ) {
  Index want = std::min( MaxThread , hard );
  if( ( ! v_groups.empty() ) &&
      ( MaxThread / std::max( want , Index( 1 ) ) > 1 ) )
   want = MaxThread;
  if( want && ( ( want > 1 ) || ( hard > 1 ) ) )
   if( const auto pool = get_pool( want ) )
    nthr = std::min( pool->size() , MaxThread );
  }

 if( MaxThread && ( ! v_groups.empty() ) ) {
  const Index at_once = std::max( std::min( nthr , hard ) , Index( 1 ) );
  const int each = int( nthr / at_once );

  /* The two levels run on the same threads. The pool is sized for both,
   * i.e. for the components evaluated at once times the members each of
   * them may evaluate at once, which is nthr by construction; a group
   * runs one of its members in the thread that is waiting for them anyway,
   * so that no thread of the pool is ever held doing nothing and the
   * members cannot be starved by the components. With no thread at all,
   * the members are evaluated one at a time. */

  const bool pooled = ( each > 1 );

  for( auto & group : v_groups ) {
   group->set_members_at_once( pooled ? each : 1 );
   if( pooled )
    group->set_member_runner( [ this ]( ThinComputeInterface * f ,
                                       bool cv ) {
                               return( f_pool->submit( f , cv , InINF ) );
                               } );
   else
    group->set_member_runner();
   }
  }

 // if there is nothing to parallelize here, call the base class version - - -
 // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 // with at most one "hard" component (none at all if every one is "easy",
 // when no evaluation would ever end) the base version is the one to run
 // as it is when the process cannot create any thread
 if( ( hard <= 1 ) || ( nthr == 0 ) )
  return( BundleSolver::InnerLoop( extrastep , all ) );

 // every component in the order of the sequential version [see the header]
 if( all )
  return( InnerLoopOrdered( extrastep , false , true ) );

 // if a deterministic formulation is selected, dispatch to it - - - - - - - -
 // bit 0 of ParFrm picks fixed-order consumption; bits 1/2 select the
 // discard (faithful) and batch sub-behaviours
 if( ParFrm & 1 )
  return( InnerLoopOrdered( extrastep , ParFrm & 2 , ParFrm & 4 ) );

 // compute the minimum number of components to evaluate
 Index minceval = ( MinNrEvls >= 0 ? Index( MinNrEvls )
		                   : ( NrFi - NrEasy ) * ( - MinNrEvls ) );
 Index ceval = 0;  // how many components have been evaluated so far

 // the state of the deferral of the null steps [see dblIncrPred]
 if( ! extrastep )
  incr_start();

 // define the vector of std::future
 using EvalEl = std::pair< Index , std::future< int > >;

 std::vector< EvalEl > EvalV( std::min( nthr , hard ) );

 // the threads, and the end of each evaluation is announced by the index of
 // its position in EvalV
 auto & pool = *get_pool( EvalV.size() );

 // FindNext() does not know which components are being evaluated right now:
 // one of them must not be handed out again, or two compute() would run on
 // the same C05Function at once
 std::vector< char > inflight( NrFi , 0 );
 auto find_next = [ & ]( void ) {
  for( Index i = 0 ; i < NrFi ; ++i ) {
   if( ! FindNext() )
    return( false );
   if( ! inflight[ f_wFi ] )
    return( true );
   }
  return( false );
  };

 // find_next() before GetGi( w ): w must not be computed while GetGi( w )
 // reads it, and GetGi( w ) may change whether w is eligible, hence if the
 // round-robin gets to w the pointer is put back and false is returned
 auto find_next_before = [ & ]( Index w ) {
  const Index start = f_wFi;
  Index walked = 0;
  const Index tow = ( w + NrFi - start ) % NrFi;
  for( Index i = 0 ; i < NrFi ; ++i ) {
   const Index prev = f_wFi;
   if( ! FindNext() )
    break;
   const Index step = ( f_wFi + NrFi - prev ) % NrFi;
   walked += step ? step : NrFi;
   if( walked >= ( tow ? tow : NrFi ) )
    break;
   if( ! inflight[ f_wFi ] )
    return( true );
   }
  f_wFi = start;
  return( false );
  };

 // ramp-up phase - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 // fill-in the vector of std::future
 // note: each time we start the evaluation of a component it is marked in
 // flight, and FiStatus is provisionally set to kOK; when the computation is
 // over, its FiStatus may become, say, kStopTime or kStopIter and the
 // component may be again eligible to be re-evaluated

 for( auto & el : EvalV ) {
  if( ! find_next() )
   throw( std::logic_error( "no component to evaluate in ramp-up phase" ) );

  BLOG( 6 , std::endl << "ramp-up: component " << f_wFi << " in position "
	    << ( & el - & EvalV.front() ) );

  el.first = f_wFi;
  if( extrastep )
   SetupFiLambda( f_wFi );
  else
   SetupFiLambda1( f_wFi );
  el.second = pool.submit( v_c05f[ f_wFi ] ,
                           ( FiStatus[ f_wFi ] == kUnEval ) ,
                           Index( & el - & EvalV.front() ) );
  FiStatus[ f_wFi ] = kOK;
  inflight[ f_wFi ] = 1;
  }

 // cruise phase- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

 // this is defined outside so that we can see what the last one was
 std::vector< EvalEl >::iterator it;

 // the one consumed last has been given a new component already
 bool refilled = false;

 bool insrtd = f_pool_insrtd;  // rows recovered from the pools
 for( ; ; ) {
  // wait for any future to be ready, and read it- - - - - - - - - - - - - -
  it = EvalV.begin() + pool.wait_any();
  refilled = false;

  Index wFi = it->first;
  const bool first = ! CurrNrEvls[ wFi ];
  if( first )                // not evaluated before
   ++ceval;                  // one more evaluated
  ++CurrNrEvls[ wFi ];       // evaluated once more

  FiStatus[ wFi ] = it->second.get();  // get() the status of compute()
  inflight[ wFi ] = 0;

  BLOG( 6 , std::endl << "cruise: component " << wFi << " in position "
	    << it - EvalV.begin() << " has status " << FiStatus[ wFi ] );

  // if an unrecoverable error happens, immediately start the ramp-down - - -
  // kLowPrecision is not one of them [see BundleSolver::InnerLoop()]
  if( ( FiStatus[ wFi ] <= kUnEval ) ||
      ( ( FiStatus[ wFi ] >= kError ) &&
	( FiStatus[ wFi ] != kLowPrecision ) ) ) {
   if( f_log && ( LogVerb > 0 ) )
    *f_log << std::endl << "            Component " << wFi
	   << " evaluated: Error, status " << FiStatus[ wFi ];
   Result = kError;
   break;
   }

  // collect function values (upper and lower bound)- - - - - - - - - - - - -
  auto fwFi = v_c05f[ wFi ];
  auto ue = cw( wFi ) * fwFi->get_upper_estimate();
  auto le = cw( wFi ) * fwFi->get_lower_estimate();

  #if VERBOSE_LOG
   if( f_log && ( LogVerb > 3 ) ) {
    *f_log << std::endl << "            Component " << wFi
	   << " evaluated: UB = "<< def;
    pval( *f_log , ue );
    *f_log << ", LB = ";
    pval( *f_log , le );
    }
  #endif

  // if any component evaluates to -INF, then the whole problem evaluates to
  // -INF and it is therefore unbounded below; due to convexity, it is "very
  // seriously unbounded" in that a convex function being -INF anywhere is
  // -INF everywhere, hence if this ever happens it will do it "very soon"
  // (the very first time the offending component is evaluated); immediately
  // start the ramp-down- - - - - - - - - - - - - - - - - - - - - - - - - - -
  if( ( f_convex && ( ue == -INFshift ) ) ||
      ( ( ! f_convex ) && ( le == INFshift ) ) ) {
   UpFiLmb1[ wFi ] = UpFiLmb1.back() = -INFshift;
   break;
   }

  if( extrastep ) {
   // if extrastep == true the method is actually being called on Lambda,
   // hence it is Lambda's estimates that need be updated, not Lambda1's
   update_Fi_estimates( wFi , false , ue , le );

   // furthermore one immediately goes to put in the new task
   goto PutInNewTask;
   }
  
  {
   const auto lw0 = LwFiLmb1[ wFi ];
   update_Fi_estimates( wFi , true , ue , le );
   if( first )
    incr_record( wFi , LwFiLmb1[ wFi ] - lw0 , -1 );
   }

  // the thread that has ended is given the next component now, rather than
  // after the linearizations of wFi have been gathered, unless the
  // round-robin gets to wFi [see find_next_before()]; if the loop then
  // stops, that component is consumed in the ramp-down with the others
  if( find_next_before( wFi ) ) {
   it->first = f_wFi;
   SetupFiLambda1( f_wFi );
   it->second = pool.submit( v_c05f[ f_wFi ] ,
                             ( FiStatus[ f_wFi ] == kUnEval ) ,
                             Index( it - EvalV.begin() ) );
   FiStatus[ f_wFi ] = kOK;
   inflight[ f_wFi ] = 1;
   refilled = true;
   BLOG( 6 , std::endl << "cruise: in component " << f_wFi );
   }

  // get new linearizations - - - - - - - - - - - - - - - - - - - - - - - - -
  // (no initializer, the goto above jumps over the declaration)
  bool got;
  got = GetGi( wFi );
  if( got )
   insrtd = true;

  // check if the accrued information changes the MP [see MP_changes()] - - -
  if( ( ! MPchgs ) && MP_changes( wFi , insrtd , got ) )
   MPchgs = 1;

  // check if we can/must wind down - - - - - - - - - - - - - - - - - - - - -
  if( ( MaxTime < INFshift ) && ( get_elapsed_time() > MaxTime ) ) {
   Result = kStopTime;     // time has ran up
   break;                  // start ramp-down
   }

  // the MP is guaranteed to change and enough components evaluated, unless
  // f predicted at the trial point is that of a serious step [see
  // dblIncrPred]
  if( MPchgs && ( ceval >= minceval ) && ( ! incr_continue() ) )
   break;                  // start ramp-down

  // run a new task in the same position- - - - - - - - - - - - - - - - - - -
  PutInNewTask:

  if( refilled )           // done already
   continue;

  if( ! find_next() )      // find next component
   break;                  // if none, start ramp-down

  it->first = f_wFi;
  if( extrastep )
   SetupFiLambda( f_wFi );
  else
   SetupFiLambda1( f_wFi );
  it->second = pool.submit( v_c05f[ f_wFi ] ,
                           ( FiStatus[ f_wFi ] == kUnEval ) ,
                           Index( it - EvalV.begin() ) );
  FiStatus[ f_wFi ] = kOK;
  inflight[ f_wFi ] = 1;

  BLOG( 6 , std::endl << "cruise: in component " << f_wFi );

  }  // end( for( cruise phase loop ) )

 BLOG( 6 , std::endl << "end of cruise" );

 if( ! refilled )
  it->first = InINF;  // mark the entry as invalid
 
 // ramp-down phase - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

 for( Index cnt = EvalV.size() - ( refilled ? 0 : 1 ) ; cnt ; ) {
  // wait for any of the still running futures to be ready, and read it - -
  // note that the one consumed last in the cruise phase is not running,
  // unless it has been given a new component, and if not it cannot be
  // announced
  it = EvalV.begin() + pool.wait_any();

  Index wFi = it->first;
  it->first = InINF;
  if( ! CurrNrEvls[ wFi ] )  // not evaluated before
   ++ceval;                  // one more evaluated
  ++CurrNrEvls[ wFi ];       // evaluated once more
  --cnt;                     // one std::future less to wait for

  FiStatus[ wFi ] = it->second.get();  // get() the status of compute()
  inflight[ wFi ] = 0;

  BLOG( 6 , std::endl << "ramp-down: component " << wFi << " in position "
 	    << it - EvalV.begin() << " has status " << FiStatus[ wFi ] );

  // if an unrecoverable error happens, do nothing else - - - - - - - - - - -
  // kLowPrecision is not one of them [see BundleSolver::InnerLoop()]
  if( ( FiStatus[ wFi ] <= kUnEval ) ||
      ( ( FiStatus[ wFi ] >= kError ) &&
	( FiStatus[ wFi ] != kLowPrecision ) ) ) {
   if( f_log && ( LogVerb > 0 ) )
    *f_log << std::endl << "            Component " << wFi
	   << " evaluated: Error, status " << FiStatus[ wFi ];
   Result = kError;
   continue;
   }

  // collect function values (upper and lower bound)- - - - - - - - - - - - -
  auto fwFi = v_c05f[ wFi ];
  auto ue = cw( wFi ) * fwFi->get_upper_estimate();
  auto le = cw( wFi ) * fwFi->get_lower_estimate();

  #if VERBOSE_LOG
   if( f_log && ( LogVerb > 3 ) ) {
    *f_log << std::endl << "            Component " << wFi
	   << " evaluated: UB = "<< def;
    pval( *f_log , ue );
    *f_log << ", LB = ";
    pval( *f_log , le );
    }
  #endif

  // if any component evaluates to -INF, then the whole problem evaluates to
  // -INF and it is therefore unbounded below; due to convexity, it is "very
  // seriously unbounded" in that a convex function being -INF anywhere is
  // -INF everywhere, hence if this ever happens it will do it "very soon"
  // (the very first time the offending component is evaluated); immediately
  // start the ramp-down- - - - - - - - - - - - - - - - - - - - - - - - - - -
  if( ( f_convex && ( ue == -INFshift ) ) ||
      ( ( ! f_convex ) && ( le == INFshift ) ) ) {
   UpFiLmb1[ wFi ] = UpFiLmb1.back() = -INFshift;
   continue;
   }

  if( extrastep ) {
   // if extrastep == true the method is actually being called on Lambda,
   // hence it is Lambda's estimates that need be updated, not Lambda1's
   update_Fi_estimates( wFi , false , ue , le );

   continue;  // amd there is nothing left to do
   }
 
  update_Fi_estimates( wFi , true , ue , le );

  // if an unrecoverable error had happened previously, or the problem had
  // already been found unbounded below, do nothing else
  if( ( Result == kError ) || ( UpFiLmb1.back() == -INFshift ) )
   continue;
  
  // get new linearizations - - - - - - - - - - - - - - - - - - - - - - - - -
  const bool got = GetGi( wFi );
  if( got )
   insrtd = true;

  // check if the accrued information changes the MP [see MP_changes()] - - -
  if( ( ! MPchgs ) && MP_changes( wFi , insrtd , got ) )
   MPchgs = 1;

  }  // end( for( ramp-down phase loop ) )

 return( ceval );

 }  // end( ParallelBundleSolver::InnerLoop )

/*--------------------------------------------------------------------------*/

BundleSolver::Index ParallelBundleSolver::InnerLoopOrdered( bool extrastep ,
							   bool discard ,
							   bool batch )
{
 /* Deterministic parallel inner loop. Up to MaxThread components are kept
  * in flight (each compute()-d by a thread of the pool), but, unlike the
  * completion-order formulation, their results are *consumed in the fixed
  * round-robin order in which they were launched*: the main thread always
  * blocks on the head of the in-flight queue, even if a later task finished
  * first. This removes
  * any dependence on thread timing, so both the set and the order of the
  * processed components are reproducible.
  *
  * The two flags select the remaining behaviour:
  *
  * - discard: when the master problem is guaranteed to change, the still
  *   in-flight tasks are dropped without being used (their provisional
  *   FiStatus is restored), so that exactly the components the sequential
  *   BundleSolver would process, and no more, are processed; if false the
  *   in-flight tasks are consumed instead (work-conserving);
  *
  * - batch: every ( NrFi - NrEasy ) component is evaluated, with no early
  *   stop on MPchgs (non-incremental). */

 // with at most one "hard" component there is nothing to parallelize: defer
 // to the base version, which also has the right edge-case semantics
 if( NrFi - NrEasy <= 1 )
  return( BundleSolver::InnerLoop( extrastep , batch ) );

 // minimum number of components to evaluate; batch forces them all
 Index minceval = ( MinNrEvls >= 0 ? Index( MinNrEvls )
		                   : ( NrFi - NrEasy ) * ( - MinNrEvls ) );
 if( batch )
  minceval = NrFi - NrEasy;

 Index ceval = 0;  // how many distinct components have been evaluated

 // the state of the deferral of the null steps [see dblIncrPred]
 if( ! extrastep )
  incr_start();

 // an in-flight task: the component, its FiStatus before the (provisional)
 // overwrite (needed to restore it on discard), and the std::future
 struct Task { Index wFi; int prev; std::future< int > fut; };
 std::deque< Task > queue;

 // launch the evaluation of component w and push it at the back of the queue
 // note: w is marked in flight so that it is not produced again until it is
 // consumed, and FiStatus is provisionally set to kOK (see InnerLoop())
 // the pool has been made by InnerLoop(), with nthr threads
 auto & pool = *get_pool( std::min( MaxThread , NrFi - NrEasy ) );
 const Index nthr = std::min( pool.size() , MaxThread );

 // FindNext() does not know which components are in flight: one of them
 // must not be launched again [see InnerLoop()]
 std::vector< char > inflight( NrFi , 0 );
 auto find_next = [ & ]( void ) {
  for( Index i = 0 ; i < NrFi ; ++i ) {
   if( ! FindNext() )
    return( false );
   if( ! inflight[ f_wFi ] )
    return( true );
   }
  return( false );
  };

 // find_next() before GetGi( w ) [see InnerLoop()]
 auto find_next_before = [ & ]( Index w ) {
  const Index start = f_wFi;
  Index walked = 0;
  const Index tow = ( w + NrFi - start ) % NrFi;
  for( Index i = 0 ; i < NrFi ; ++i ) {
   const Index prev = f_wFi;
   if( ! FindNext() )
    break;
   const Index step = ( f_wFi + NrFi - prev ) % NrFi;
   walked += step ? step : NrFi;
   if( walked >= ( tow ? tow : NrFi ) )
    break;
   if( ! inflight[ f_wFi ] )
    return( true );
   }
  f_wFi = start;
  return( false );
  };

 auto launch = [ & ]( Index w ) {
  if( extrastep )
   SetupFiLambda( w );
  else
   SetupFiLambda1( w );
  Task t { w , int( FiStatus[ w ] ) ,
           pool.submit( v_c05f[ w ] , ( FiStatus[ w ] == kUnEval ) ,
                        InINF ) };
  FiStatus[ w ] = kOK;
  inflight[ w ] = 1;
  queue.push_back( std::move( t ) );
  };

 // drain the still in-flight tasks without using their results, restoring
 // the FiStatus they had before being launched (so they are re-evaluated as
 // if never touched this round)
 auto drain = [ & ]( void ) {
  for( auto & t : queue ) {
   t.fut.get();
   FiStatus[ t.wFi ] = t.prev;
   inflight[ t.wFi ] = 0;
   }
  queue.clear();
  };

 // ramp-up: launch up to nthr components in round-robin order - - - - - - -
 for( Index i = std::min( nthr , NrFi - NrEasy ) ; i ; --i ) {
  if( ! find_next() )
   break;
  launch( f_wFi );
  }

 bool insrtd = f_pool_insrtd;  // rows recovered from the pools
 bool stoplaunch = false;  // once true no new task is started
 Index lastproc = f_wFi;   // last processed component, to restore round-robin

 // consume the queue in launch order - - - - - - - - - - - - - - - - - - - -
 while( ! queue.empty() ) {
  // block on the head (fixed order), even if a later task is ready first
  Task t = std::move( queue.front() );
  queue.pop_front();
  Index wFi = t.wFi;
  bool refilled = false;  // the next component launched already

  FiStatus[ wFi ] = t.fut.get();  // get() the status of compute()
  inflight[ wFi ] = 0;

  const bool first = ! CurrNrEvls[ wFi ];
  if( first )                // not evaluated before
   ++ceval;                  // one more evaluated
  ++CurrNrEvls[ wFi ];       // evaluated once more
  lastproc = wFi;

  BLOG( 6 , std::endl << "ordered: component " << wFi << " has status "
	    << FiStatus[ wFi ] );

  // unrecoverable error: stop, the whole compute() aborts- - - - - - - - - -
  // kLowPrecision is not one of them [see BundleSolver::InnerLoop()]
  if( ( FiStatus[ wFi ] <= kUnEval ) ||
      ( ( FiStatus[ wFi ] >= kError ) &&
	( FiStatus[ wFi ] != kLowPrecision ) ) ) {
   if( f_log && ( LogVerb > 0 ) )
    *f_log << std::endl << "            Component " << wFi
	   << " evaluated: Error, status " << FiStatus[ wFi ];
   Result = kError;
   drain();
   break;
   }

  // collect function values (upper and lower bound)- - - - - - - - - - - - -
  auto fwFi = v_c05f[ wFi ];
  auto ue = cw( wFi ) * fwFi->get_upper_estimate();
  auto le = cw( wFi ) * fwFi->get_lower_estimate();

  #if VERBOSE_LOG
   if( f_log && ( LogVerb > 3 ) ) {
    *f_log << std::endl << "            Component " << wFi
	   << " evaluated: UB = " << def;
    pval( *f_log , ue );
    *f_log << ", LB = ";
    pval( *f_log , le );
    }
  #endif

  // a component evaluating to -INF makes the whole problem unbounded below;
  // by convexity this shows up immediately, so just stop- - - - - - - - - - -
  if( ( f_convex && ( ue == -INFshift ) ) ||
      ( ( ! f_convex ) && ( le == INFshift ) ) ) {
   UpFiLmb1[ wFi ] = UpFiLmb1.back() = -INFshift;
   drain();
   break;
   }

  if( extrastep ) {
   // the method is actually being called on Lambda: update Lambda's
   // estimates and move on to the next component (no early stop)
   update_Fi_estimates( wFi , false , ue , le );
   }
  else {
   const auto lw0 = LwFiLmb1[ wFi ];
   update_Fi_estimates( wFi , true , ue , le );
   if( first )
    incr_record( wFi , LwFiLmb1[ wFi ] - lw0 , -1 );

   // the next component is launched now, rather than after the
   // linearizations of wFi have been gathered, if it is launched whatever
   // these give, i.e., in batch mode or if fewer than minceval components
   // have been evaluated, and it is the one that would be launched after
   // [see find_next_before()]: the components launched, and their order,
   // are those of launching it after
   if( ( ! stoplaunch ) && ( batch || ( ceval < minceval ) ) &&
       find_next_before( wFi ) ) {
    launch( f_wFi );
    refilled = true;
    }

   // get new linearizations
   const bool got = GetGi( wFi );
   if( got )
    insrtd = true;

   // check if the accrued information changes the MP [see MP_changes()]
   if( ( ! MPchgs ) && MP_changes( wFi , insrtd , got ) )
    MPchgs = 1;

   // wind-down tests (skipped in the extrastep path, as in the
   // completion-order one).
   // "earlystop" means the MP is already guaranteed to change (or time is
   // up): we must stop launching new tasks, and in faithful (discard) mode
   // we also drop the still in-flight tasks so that exactly the components
   // the sequential run would process, and no more, are processed. This is
   // *different* from simply running out of components to launch (FindNext()
   // below returning false): in that case the in-flight tasks are the last
   // components and must still be consumed, never dropped.
   bool earlystop = false;
   if( ( MaxTime < INFshift ) && ( get_elapsed_time() > MaxTime ) ) {
    Result = kStopTime;
    earlystop = true;
    }

   if( ( ! batch ) && MPchgs && ( ceval >= minceval ) &&
       ( ! incr_continue() ) )
    earlystop = true;

   if( earlystop ) {
    if( discard ) {     // faithful: drop the in-flight tasks and stop
     drain();
     break;
     }
    stoplaunch = true;  // work-conserving: keep consuming the in-flight ones
    }
   }

  // refill: launch the next component unless we have stopped launching - - - -
  if( ( ! stoplaunch ) && ( ! refilled ) ) {
   if( ! find_next() )
    stoplaunch = true;  // no component left; just drain what is in flight
   else
    launch( f_wFi );
   }
  }  // end( while( consume queue ) )

 // restore the round-robin pointer to the last processed component, so that
 // the next InnerLoop() resumes exactly where a sequential run would
 f_wFi = lastproc;

 return( ceval );

 }  // end( ParallelBundleSolver::InnerLoopOrdered )

/*--------------------------------------------------------------------------*/
/*----------------------------- THE EvalPool -------------------------------*/
/*--------------------------------------------------------------------------*/

ParallelBundleSolver::EvalPool::EvalPool( Index n )
{
 v_thread.reserve( n );
 // a thread that cannot be created (std::system_error) leaves the pool with
 // those that have been; with none, or any other exception, these end before
 // the exception leaves: the destructor is not called on an object whose
 // constructor throws, and a joinable std::thread destroyed ends the process
 try {
  for( Index i = 0 ; i < n ; ++i )
   v_thread.emplace_back( [ this ]() {
    for( ; ; ) {
     Job job;
     {
      std::unique_lock< std::mutex > lock( f_mutex );
      f_job_cv.wait( lock , [ this ]() {
                               return( f_stop || ( ! q_job.empty() ) );
                               } );
      if( q_job.empty() )  // f_stop and nothing left to run
       return;
      job = std::move( q_job.front() );
      q_job.pop_front();
      }

     job.task();  // the outcome, exception included, goes in the future

     if( job.tag != InINF ) {
      {
       std::lock_guard< std::mutex > lock( f_mutex );
       q_done.push_back( job.tag );
       }
      f_done_cv.notify_one();
      }
     }
    } );
  }
 catch( const std::system_error & ) {
  if( v_thread.empty() )
   throw;
  }
 catch( ... ) {
  {
   std::lock_guard< std::mutex > lock( f_mutex );
   f_stop = true;
   }
  f_job_cv.notify_all();
  for( auto & t : v_thread )
   t.join();
  throw;
  }
 }

/*--------------------------------------------------------------------------*/

ParallelBundleSolver::EvalPool::~EvalPool()
{
 {
  std::lock_guard< std::mutex > lock( f_mutex );
  f_stop = true;
  }
 f_job_cv.notify_all();
 for( auto & t : v_thread )
  t.join();
 }

/*--------------------------------------------------------------------------*/

std::future< int > ParallelBundleSolver::EvalPool::submit(
                  ThinComputeInterface * f , bool changedvars , Index tag )
{
 std::packaged_task< int() > task( [ f , changedvars ]() {
                                    return( f->compute( changedvars ) );
                                    } );
 auto fut = task.get_future();
 {
  std::lock_guard< std::mutex > lock( f_mutex );
  q_job.push_back( Job{ std::move( task ) , tag } );
  }
 f_job_cv.notify_one();
 return( fut );
 }

/*--------------------------------------------------------------------------*/

BundleSolver::Index ParallelBundleSolver::EvalPool::wait_any( void )
{
 std::unique_lock< std::mutex > lock( f_mutex );
 f_done_cv.wait( lock , [ this ]() { return( ! q_done.empty() ); } );
 const auto tag = q_done.front();
 q_done.pop_front();
 return( tag );
 }

/*--------------------------------------------------------------------------*/

void ParallelBundleSolver::EvalPool::clear_finished( void )
{
 std::lock_guard< std::mutex > lock( f_mutex );
 q_done.clear();
 }

/*--------------------------------------------------------------------------*/

ParallelBundleSolver::EvalPool * ParallelBundleSolver::get_pool( Index n )
{
 n = std::min( n , ThreadCap );
 if( n == 0 )  // the process has not been able to create a single one
  return( nullptr );
 if( ( ! f_pool ) || ( f_pool->size() < n ) ) {
  f_pool.reset();  // the old threads end before the new ones start
  try {
   f_pool = std::make_unique< EvalPool >( n );
   }
  catch( const std::system_error & ) {
   ThreadCap = 0;  // not a single one: the sequential loop from now on
   return( nullptr );
   }
  if( f_pool->size() < n )  // fewer than asked: no more are asked for
   ThreadCap = f_pool->size();
  }

 f_pool->clear_finished();
 return( f_pool.get() );
 }

/*--------------------------------------------------------------------------*/
/*------------------- End File ParallelBundleSolver.cpp --------------------*/
/*--------------------------------------------------------------------------*/
