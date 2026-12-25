/*--------------------------------------------------------------------------*/
/*-------------------- File ParallelBundleSolver.h -------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for the ParallelBundleSolver class, which extends BundleSolver
 * to implement the computation of the C05Function in parallel, with a simple
 * master/slave scheme.
 *
 * Apart from that ParallelBundleSolver is completely equivalent to
 * BundleSolver, in particular regarding the class of :Block it can solve.
 * However, having ParallelBundleSolver solve a :Block with a single
 * C05Function hardly makes sense (although it also makes little difference,
 * in that for a single C05Function ParallelBundleSolver behaves exactly as
 * BundleSolver with an extremely limited overhead).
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
/*----------------------------- DEFINITIONS --------------------------------*/
/*--------------------------------------------------------------------------*/

#ifndef __ParallelBundleSolver
 #define __ParallelBundleSolver
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include "BundleSolver.h"

#include <condition_variable>
#include <deque>
#include <future>
#include <memory>
#include <mutex>
#include <thread>

/*--------------------------------------------------------------------------*/
/*-------------------------- NAMESPACE & USING -----------------------------*/
/*--------------------------------------------------------------------------*/

/// namespace for the Structured Modeling System++ (SMS++)
namespace SMSpp_di_unipi_it
{

/*--------------------------------------------------------------------------*/
/*---------------------- CLASS ParallelBundleSolver ------------------------*/
/*--------------------------------------------------------------------------*/
/*--------------------------- GENERAL NOTES --------------------------------*/
/*--------------------------------------------------------------------------*/
/// a BundleSolver where multiple C05Function computations are parallelized
/** The ParallelBundleSolver class extends BundleSolver to implement the
 * computation of the C05Function in parallel, with a basic master/slave
 * scheme.
 *
 * Apart from that ParallelBundleSolver is completely equivalent to
 * BundleSolver, in particular regarding the class of :Block it can solve.
 * However, having ParallelBundleSolver solve a :Block with a single
 * C05Function hardly makes sense (although it also makes little difference,
 * in that for a single C05Function ParallelBundleSolver behaves exactly as
 * BundleSolver with an extremely limited overhead). */

class ParallelBundleSolver : public BundleSolver {

/*--------------------------------------------------------------------------*/
/*----------------------- PUBLIC PART OF THE CLASS -------------------------*/
/*--------------------------------------------------------------------------*/

public:

/*--------------------------------------------------------------------------*/
/*---------------------------- PUBLIC TYPES --------------------------------*/
/*--------------------------------------------------------------------------*/
/** @name Public Types
 *
 *  @{ */

/*----------------------------- CONSTANTS ----------------------------------*/

/*--------------------------------------------------------------------------*/
 /// public enum for the int algorithmic parameters
 /** Public enum describing the different algorithmic parameters of int type
  * that ParallelBundleSolver has in addition to these of BundleSolver (and
  * CDASolver, Solver, ThinComputeInterface). The value intLastPBndSlvPar is
  * provided so that the list can be easily further extended by derived
  * classes.
  *
  * Besides intParFrm, ParallelBundleSolver reacts to the intMaxThread
  * parameter of ThinComputeInterface, which BundleSolver instead ignores
  * (since it's completely sequential implementation). */

 enum int_par_type_PBndSlv {

 intParFrm = intLastBndSlvPar ,
 ///< bit-wise selector of the parallel InnerLoop() formulation
 /**< Bit-wise encoded choice of how the parallel inner loop evaluates and
  * consumes the function components:
  *
  * - bit 0 (1): if 0, the "completion-order" formulation is used, whereby
  *   ready std::future are consumed in completion order; this is fast but
  *   the set and order of the evaluated components, hence the whole
  *   trajectory of the algorithm, depend on thread timing and are therefore
  *   not reproducible. If 1, futures are instead consumed in a fixed
  *   round-robin index order, which makes the run deterministic;
  *
  * - bit 1 (2): only relevant with bit 0 == 1 and bit 2 == 0. If 1, as soon
  *   as the master problem is guaranteed to change the still in-flight tasks
  *   are discarded rather than used, so that exactly the same components are
  *   processed, in the same order, as the sequential BundleSolver would
  *   (faithful to the sequential run, but not work-conserving);
  *
  * - bit 2 (4): only relevant with bit 0 == 1. If 1, all the ( NrFi - NrEasy
  *   ) components are always evaluated at each iteration (non-incremental
  *   "batch" mode), which maximises the available parallelism.
  *
  * The meaningful combinations are: 0 = completion-order, 1 =
  * work-conserving deterministic, 3 = faithful-to-sequential, 5 =
  * deterministic batch.
  *
  * The thread that ends the evaluation of a component is given the next
  * component before the linearizations of the former are gathered, so that
  * it does not wait for them. In the completion-order formulation this is
  * done whenever the round-robin order finds an eligible component before
  * getting back to the one just ended; if the inner loop then stops, the
  * component launched in this way is consumed together with the others
  * still in flight. In the deterministic formulations it is done only when
  * the components launched, and their order, are the same as if the next
  * one were launched after the gathering, i.e., in batch mode or while
  * fewer components than dblMinNrEvls requires have been evaluated. */

 intLastPBndSlvPar  ///< first allowed new int parameter for derived classes
 /**< Convenience value for easily allow derived classes
  * to extend the set of int algorithmic parameters. */

 };  // end( int_par_type_PBndSlv )

/*--------------------------------------------------------------------------*/
 /// public enum for the double algorithmic parameters
 /** Public enum describing the different algorithmic parameters of double
  * type that ParallelBundleSolver has in addition to these of BundleSolver
  * (and CDASolver, Solver, ThinComputeInterface). The value dblLastPBndSlvPar
  * is provided so that the list can be easily further extended by derived
  * classes. */

 enum dbl_par_type_PBndSlv {
  dblPoolingInt = dblLastBndSlvPar ,
  ///< frequency of pooling of results: accepted, and not used

  dblLastPBndSlvPar ///< first new double parameter for derived classes
                    /**< Convenience value for easily allow derived classes
		     * to extend the set of double algorithmic parameters. */

  };  // end( dbl_par_type_BndSlv )

/*@} -----------------------------------------------------------------------*/
/*------------- CONSTRUCTING AND DESTRUCTING ParallelBundleSolver ----------*/
/*--------------------------------------------------------------------------*/
/** @name Constructing and destructing ParallelBundleSolver
 *  @{ */

 /// constructor: ensure every field is initialized

 ParallelBundleSolver( void ) : BundleSolver() {
  // ensure all parameters are properly given their default value
  MaxThreadPar = 1;  // the default of intMaxThread: sequential
  MaxThread = 0;
  PoolingInt = 1e-4;
  ParFrm = 0;  // completion-order formulation
  }

/*--------------------------------------------------------------------------*/
 /// destructor: does nothing special (explicitly)

 virtual ~ParallelBundleSolver() {}

/*@} -----------------------------------------------------------------------*/
/*-------------------------- OTHER INITIALIZATIONS -------------------------*/
/*--------------------------------------------------------------------------*/
/** @name Other initializations
 *
 *  @{ */

 using BundleSolver::set_par;  // restore the hidden overloaded methods
 using BundleSolver::get_int_par;
 using BundleSolver::get_dbl_par;

 /// set the int parameters of ParallelBundleSolver
 /** Set the int parameters specific of ParallelBundleSolver, one of which
  * is a parameter of ThinComputeInterface that ParallelBundleSolver
  * "listens to" while BundleSolver does not, or calls the BundleSolver
  * version to deal with the rest:
  *
  * - intMaxThread [1]: maximum number of threads that compute() uses to
  *                     evaluate the components, 1 meaning that they are
  *   evaluated one after the other by the calling thread and 0 one thread
  *   per core [see ThinComputeInterface::max_thread()]. The threads are
  *   started the first time InnerLoop() needs them and live as long as the
  *   ParallelBundleSolver does, waiting between one evaluation and the
  *   next, so that no thread is created per evaluation; their number is
  *   that of intMaxThread, at most that of the hard components unless some
  *   of these are groups [see C05SumFunction], whose members are then
  *   evaluated on the same threads. When the process cannot create them
  *   all (std::system_error), the inner loop runs on those it could create,
  *   whose number is kept and never asked again until intMaxThread is set
  *   anew, and when it could create none InnerLoop() is the sequential one
  *   of BundleSolver and the members of the groups are evaluated one at a
  *   time;
  *
  * - intParFrm [0]: the formulation of the parallel InnerLoop(), see the
  *                  documentation of the enum value intParFrm. */

 void set_par( idx_type par , int value ) override {
  if( par == intMaxThread ) {
   MaxThreadPar = value;
   MaxThread = value == 1 ? 0 : Index( max_thread( value ) );
   ThreadCap = Inf< Index >();  // the process may create them now
   }
  else
   if( par == intParFrm )
    ParFrm = value;
   else
    BundleSolver::set_par( par , value );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// set the double parameters of ParallelBundleSolver
 /** Set the double parameters specific of ParallelBundleSolver, or calls the
  * BundleSolver version to deal with the rest:
  *
  * - dblPoolingInt [1e-4]: accepted for compatibility, and not used: the main
  *                         thread is woken up by the evaluation that ends,
  *   rather than checking for one at fixed intervals. */

 void set_par( idx_type par , double value ) override {
  if( par == dblPoolingInt ) {
   if( value < 0 )
    throw( std::invalid_argument( "PoolingInt must be >= 0" ) );
   PoolingInt = value;
   }
  else
   BundleSolver::set_par( par , value );
  }

/*--------------------------------------------------------------------------*/
/*------------------- METHODS FOR HANDLING THE PARAMETERS ------------------*/
/*--------------------------------------------------------------------------*/
/** @name Handling the parameters of the BundleSolver
 *
 *  @{ */

 idx_type get_num_int_par( void ) const override {
  return( idx_type( intLastPBndSlvPar ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 idx_type get_num_dbl_par( void ) const override {
  return( idx_type( dblLastPBndSlvPar ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 int get_dflt_int_par( idx_type par ) const override {
  if( par == intParFrm )
   return( 0 );
  else
   return( BundleSolver::get_dflt_int_par( par ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 double get_dflt_dbl_par( idx_type par ) const override {
  if( par == dblPoolingInt )
   return( 1e-4 );
  else
   return( BundleSolver::get_dflt_dbl_par( par ) );
  }

/*--------------------------------------------------------------------------*/
 
 int get_int_par( idx_type par ) const override {
  if( par == intMaxThread )
   return( MaxThreadPar );
  if( par == intParFrm )
   return( ParFrm );
  return( BundleSolver::get_int_par( par ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 
 double get_dbl_par( idx_type par ) const override {
  if( par == dblPoolingInt )
   return( PoolingInt );
  else
   return( BundleSolver::get_dbl_par( par ) );
  }

/*--------------------------------------------------------------------------*/

 idx_type int_par_str2idx( const std::string & name ) const override {
  if( name == "intParFrm" )
   return( intParFrm );

  return( BundleSolver::int_par_str2idx( name ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 idx_type dbl_par_str2idx( const std::string & name ) const override {
  if( name == "dblPoolingInt" )
   return( dblPoolingInt );
 
  return( BundleSolver::dbl_par_str2idx( name ) );
  }

/*--------------------------------------------------------------------------*/

 const std::string & int_par_idx2str( idx_type idx ) const override {
  static const std::string __pfname = "intParFrm";
  if( idx == intParFrm )
   return( __pfname );

  return( BundleSolver::int_par_idx2str( idx ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 const std::string & dbl_par_idx2str( idx_type idx ) const override {
  static const std::string __psname = "dblPoolingInt";
  if( idx == dblPoolingInt )
   return( __psname );

  return( BundleSolver::dbl_par_idx2str( idx ) );
  }

/*@} -----------------------------------------------------------------------*/
/*--------------------- PROTECTED PART OF THE CLASS ------------------------*/
/*--------------------------------------------------------------------------*/

 protected:

/*--------------------------------------------------------------------------*/
/*--------------------------- PROTECTED TYPES ------------------------------*/
/*--------------------------------------------------------------------------*/

/*--------------------------------------------------------------------------*/
/*-------------------------- PROTECTED METHODS -----------------------------*/
/*--------------------------------------------------------------------------*/
 /* Performs the parallel inner loop: keeps (at most) MaxThread evaluations
  * running, each one compute()-ing a different component, up until the
  * conditions to stop are satisfied or there no longer are available
  * components to evaluate. With all = true every component is evaluated
  * by InnerLoopOrdered() in batch mode, whatever intParFrm says: nothing is
  * to be gained by consuming the evaluations as they end when all of them
  * are waited for anyway, and in the order of the sequential version the
  * bundle follows the same path [see BundleSolver::InnerLoop()]. */

 Index InnerLoop( bool extrastep = false , bool all = false ) override;

/*--------------------------------------------------------------------------*/
 /* Deterministic variant of the parallel inner loop: ready std::future are
  * consumed in a fixed round-robin index order rather than in completion
  * order, which makes the whole run reproducible. Selected by bit 0 of
  * intParFrm. The two boolean arguments encode the remaining bits:
  *
  * - discard (bit 1): when the master problem is guaranteed to change, the
  *   still in-flight tasks are discarded instead of being used, so that the
  *   processed components match exactly those of the sequential BundleSolver;
  *
  * - batch (bit 2): all the ( NrFi - NrEasy ) components are evaluated at
  *   each iteration, with no early stop (non-incremental). */

 Index InnerLoopOrdered( bool extrastep , bool discard , bool batch );

/*--------------------------------------------------------------------------*/
/*---------------------------- PROTECTED FIELDS  ---------------------------*/
/*--------------------------------------------------------------------------*/

 // algorithmic parameters - - - - - - - - - - - - - - - - - - - - - - - - - -

 int MaxThreadPar;   ///< the value of intMaxThread
 Index MaxThread;    ///< threads (tasks) evaluating at once, 0 = sequential

 double PoolingInt;  ///< waiting time between each pooling round

 int ParFrm;         ///< bit-wise selector of the InnerLoop() formulation

 // generic fields- - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

/*--------------------------------------------------------------------------*/
/*--------------------- PRIVATE PART OF THE CLASS --------------------------*/
/*--------------------------------------------------------------------------*/

 private:

/*--------------------------------------------------------------------------*/
/*--------------------------- PRIVATE TYPES --------------------------------*/
/*--------------------------------------------------------------------------*/

 /// a fixed set of threads that compute() the components
 /** The threads wait for an evaluation to run and, once it has run, for the
  * next one. An evaluation submitted with a tag other than Inf< Index >()
  * puts it in the queue of the finished ones as soon as it ends, and
  * wait_any() blocks until that queue is not empty; the outcome itself
  * (the value returned by compute(), or the exception it has thrown) is in
  * the std::future that submit() returns. */

 class EvalPool {
 public:

  /// starts n threads, or as many as the process can create, at least 1
  /** When the process cannot create the i-th thread (std::system_error) the
   * pool keeps the i - 1 it has, and size() says how many; with none, the
   * exception leaves the constructor. */
  explicit EvalPool( Index n );

  ~EvalPool();

  Index size( void ) const { return( Index( v_thread.size() ) ); }

  /// runs f->compute( changedvars ) on one of the threads
  std::future< int > submit( ThinComputeInterface * f , bool changedvars ,
                             Index tag );

  /// blocks until a tagged evaluation has ended, and returns its tag
  Index wait_any( void );

  /// forgets the tags of the evaluations ended and not yet waited for
  void clear_finished( void );

 private:

  struct Job {
   std::packaged_task< int() > task;
   Index tag;
   };

  std::vector< std::thread > v_thread;
  std::deque< Job > q_job;
  std::deque< Index > q_done;
  std::mutex f_mutex;
  std::condition_variable f_job_cv;
  std::condition_variable f_done_cv;
  bool f_stop = false;
  };

/*--------------------------------------------------------------------------*/
/*-------------------------- PRIVATE METHODS -------------------------------*/
/*--------------------------------------------------------------------------*/


/*--------------------------------------------------------------------------*/
/*------------------------------ PRIVATE FIELDS  ---------------------------*/
/*--------------------------------------------------------------------------*/

 std::unique_ptr< EvalPool > f_pool;  ///< the threads, once they are needed

 /// the threads the process could create, Inf< Index >() if not known
 Index ThreadCap = Inf< Index >();

 /// returns f_pool, (re)started if it has fewer than n threads
 /** f_pool is (re)started with n threads, at most ThreadCap of them; when
  * the process cannot create them all, f_pool keeps those it has created
  * and ThreadCap becomes their number, so that the next calls ask for no
  * more. nullptr when it cannot create any. */
 EvalPool * get_pool( Index n );

/*--------------------------------------------------------------------------*/

 SMSpp_insert_in_factory_h;

/*--------------------------------------------------------------------------*/

 };  // end( class ParallelBundleSolver )

/*--------------------------------------------------------------------------*/
/*--------------------------------------------------------------------------*/

}  // end( namespace SMSpp_di_unipi_it )

/*--------------------------------------------------------------------------*/
/*--------------------------------------------------------------------------*/

#endif  /* ParallelBundleSolver.h included */

/*--------------------------------------------------------------------------*/
/*--------------------- End File ParallelBundleSolver.h --------------------*/
/*--------------------------------------------------------------------------*/
