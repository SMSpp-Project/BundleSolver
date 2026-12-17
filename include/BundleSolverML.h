/*--------------------------------------------------------------------------*/
/*--------------------- File BundleSolverML.h ------------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for the BundleSolverML class, which derives from BundleSolver
 * and replaces the classical rule-based step-size heuristics with a small
 * feedforward neural network (implemented with the Torch C++ API) that
 * predicts the proximal regularization parameter t out of a set of features
 * describing the current state of the algorithm.
 *
 * The approach is described in
 *
 *  F. Demelas, A. Frangioni, M. Lacroix, J. Le Roux, E. Traversi,
 *  R. Wolfler Calvo "Bundle Network: a Machine Learning-Based Bundle Method"
 *  arXiv:2509.24736, 2025
 *
 * available at
 *
 *  https://arxiv.org/abs/2509.24736
 *
 * BundleSolverML implements the step-size (proximal parameter) prediction
 * part of that approach. The convex multipliers that form the direction are
 * still computed by the classical Master problem of the base BundleSolver,
 * rather than by the attention-based recurrent network of the paper. By
 * default the network sees dimensionless features and learns t with an
 * objective-based, time-discounted loss differentiated through the search
 * direction; as options it learns t from the outcome of each step [see
 * intMLLoss], i.e., from the sign of the directional derivative of the
 * function at the trial point along the direction, and it sees features
 * divided by fixed scales [see intMLFeatures, Backward() and Heuristic()].
 *
 * The network can be trained online: after each compute() the caller can
 * invoke Backward(), which computes a loss out of the recorded iterations,
 * back-propagates it through the network and applies an Adam update to its
 * weights. A single network can be shared among multiple BundleSolverML
 * objects (one per instance of the problem) so that the gradient updates of
 * all of them accumulate into the same weights, which is the standard
 * pattern for multi-instance training. The weights can be saved to / loaded
 * from TorchScript archives that are cross-compatible with Python.
 *
 * \author Francesca Demelas \n
 *         Laboratoire d'Informatique de Paris Nord \n
 *         Universite' Sorbonne Paris Nord \n
 *
 * \author Antonio Frangioni \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \author Donato Meoli \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \copyright &copy; by Francesca Demelas, Antonio Frangioni, Donato Meoli
 */
/*--------------------------------------------------------------------------*/
/*----------------------------- DEFINITIONS --------------------------------*/
/*--------------------------------------------------------------------------*/

#ifndef __BundleSolverML
 #define __BundleSolverML
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include <iostream>
#include <memory>
#include <string>

#include <torch/torch.h>
#include <torch/optim.h>

#include "BundleSolver.h"
#include "BundleSolverMLNet.h"
#include <climits>
/*--------------------------------------------------------------------------*/
/*------------------------------- MACROS -----------------------------------*/
/*--------------------------------------------------------------------------*/
/* BML_LOG (so named to avoid clashing with Torch's c10 LOG( n ) macro)
 * prints debug output of BundleSolverML on std::cout; it is governed by the
 * VERBOSE macro, set to 1 to enable the output and to 0 to disable it. */

#ifndef VERBOSE
 #define VERBOSE 0
#endif

#if VERBOSE
 #define BML_LOG( x ) std::cout << x
#else
 #define BML_LOG( x )
#endif

/*--------------------------------------------------------------------------*/
/*-------------------------- NAMESPACE & USING -----------------------------*/
/*--------------------------------------------------------------------------*/

/// namespace for the Structured Modeling System++ (SMS++)
namespace SMSpp_di_unipi_it
{
/*--------------------------------------------------------------------------*/
/*------------------------------- CLASSES ----------------------------------*/
/*--------------------------------------------------------------------------*/
/*----------------------------- CLASS Net ----------------------------------*/
/*--------------------------------------------------------------------------*/
/// neural network predicting the step-size t
/** Net [see BundleSolverMLNet.h] is the neural network used by
 * BundleSolverML to predict the step-size t, whose architecture is decided
 * at construction time by NetOptions:
 *
 * - input: 20 features describing the current state of the bundle
 *   algorithm;
 *
 * - core: none (a feed-forward network) or a recurrent one, RNN, GRU or
 *   LSTM, whose state is carried across the iterations [see intMLModel and
 *   intMLHidden];
 *
 * - head: a hidden layer of 16 units with Softplus activation, then 1
 *   output unit with Softplus activation, clamped into [ t_min , t_max ],
 *   producing t > 0 (or, with intMLFeatures == 1, the factor tau > 0 of
 *   the new t = tau t [see Heuristic()]).
 *
 * The Softplus output ensures that the predicted step-size is always
 * strictly positive, as required for the convergence of the bundle method.
 *
 * A single Net object can be shared among multiple BundleSolverML objects
 * (one per instance of the problem) via BundleSolverML::set_shared_net() /
 * BundleSolverML::get_shared_net(). This is the recommended pattern for
 * training: all the solvers read from and write to the same parameter
 * tensors, so that every Backward() call accumulates gradients into the
 * shared weights.
 *
 * The weights are saved / loaded via BundleSolverML::SaveModel() and
 * BundleSolverML::LoadModel() in the TorchScript .pt format, which is
 * cross-compatible with Python's torch.load(). */

/*--------------------------------------------------------------------------*/
/*------------------------ CLASS BundleSolverML ----------------------------*/
/*--------------------------------------------------------------------------*/
/*--------------------------- GENERAL NOTES --------------------------------*/
/*--------------------------------------------------------------------------*/
/// BundleSolver with a machine-learning heuristic for the step-size t
/** BundleSolverML derives from BundleSolver and replaces the classical
 * rule-based step-size heuristics (Heuristic1() ... Heuristic4()) with a
 * neural network (Net) that predicts the proximal regularization parameter
 * t out of a 20-dimensional feature vector built from the current state of
 * the algorithm.
 *
 * By default each BundleSolverML owns a private Net, allocated at
 * construction time. For training across multiple instances the caller
 * should rather create a single shared Net and inject it into every solver:
 *
 *     auto shared_net = std::make_shared< Net >( NetOptions() );
 *
 *     // ... for each instance:
 *     auto bml = dynamic_cast< BundleSolverML * >( get_solver_for( i ) );
 *     bml->set_shared_net( shared_net );  // inject the shared weights
 *     bml->compute( false );
 *     bml->Backward();                    // update the shared weights
 *
 * After set_shared_net() all forward and backward passes operate on the
 * same parameter tensors, so the gradient updates of every instance
 * accumulate into the same network, which is exactly the online SGD
 * pattern needed for multi-instance training. To revert to the private
 * network call clear_shared_net(). The weights of whichever network is
 * currently active are saved / loaded with SaveModel() / LoadModel().
 *
 * Note that copy and move operations are deleted to protect the Torch
 * nn::Module internals, which manage reference-counted parameter tensors;
 * all the tensors needed by the loss are stored in per-iteration vectors
 * (phi_vecs, w_vecs, Gs, ..., or tU and csS) and consumed during
 * Backward(). */

class BundleSolverML : public BundleSolver
{
/*--------------------------------------------------------------------------*/
/*----------------------- PUBLIC PART OF THE CLASS -------------------------*/
/*--------------------------------------------------------------------------*/

 public:

/*--------------------------------------------------------------------------*/
/*---------------------------- PUBLIC TYPES --------------------------------*/
/*--------------------------------------------------------------------------*/

 using Index = Function::Index;

 typedef std::vector< double > VecMem;
 ///< a vector of floating-point values (e.g., a single iterate)

 using MemMultiVector = std::vector< VecMem >;
 ///< a collection of VecMem vectors (e.g., previous iterates)

/*--------------------------------------------------------------------------*/
/*------------------- CONSTRUCTING AND DESTRUCTING -------------------------*/
/*--------------------------------------------------------------------------*/

 /// constructor: allocates the private Net
 /** Constructor: it allocates the private network and makes nn point to
  * it; the feature vector is sized to the input dimension of Net. */

 BundleSolverML( void ) : BundleSolver() {
  reset_net();                    // point to the private network by default
  size_features = 20;
  features.resize( size_features );

  /* The BundleSolver constructor caches the parameter defaults before the
   * BundleSolverML overrides of get_dflt_*_par() are active, since virtual
   * dispatch does not reach the derived class during base construction;
   * hence, re-apply here the defaults that differ [see
   * get_dflt_int_par() / get_dflt_dbl_par()]. */
  set_par( intMnSSC , get_dflt_int_par( intMnSSC ) );
  set_par( intMnNSC , get_dflt_int_par( intMnNSC ) );
  set_par( inttSPar1 , get_dflt_int_par( inttSPar1 ) );
  set_par( dblmnIncr , get_dflt_dbl_par( dblmnIncr ) );
  set_par( dblmnDecr , get_dflt_dbl_par( dblmnDecr ) );
  }

/*--------------------------------------------------------------------------*/
 // copy and move constructor and assignment are deleted: copying or moving
 // would invalidate the parameter registry of the Torch nn::Module

 BundleSolverML( const BundleSolverML & ) = delete;

 BundleSolverML & operator=( const BundleSolverML & ) = delete;

 BundleSolverML( BundleSolverML && ) = delete;

 BundleSolverML & operator=( BundleSolverML && ) = delete;

/*--------------------------------------------------------------------------*/
 /// destructor: cleanly detaches the BundleSolverML from the Block
 /** Destructor. The shared_ptr to the shared network (if any) is released
  * here; the Net is destroyed only if no other BundleSolverML still holds
  * a reference to it. */

 virtual ~BundleSolverML() { set_Block( nullptr ); }

/*--------------------------------------------------------------------------*/
/*-------------------- SHARED NETWORK MANAGEMENT ---------------------------*/
/*--------------------------------------------------------------------------*/
 /// injects an externally-owned shared network into this solver
 /** Injects the externally-owned shared network \p net into this solver:
  * after this call all the forward passes (in Heuristic()) and backward
  * passes (in Backward()) operate on the parameters of \p net instead of
  * those of the private network allocated at construction time.
  *
  * Since multiple BundleSolverML objects can point to the same Net, the
  * gradient updates of all of them accumulate into the same tensors, which
  * enables true multi-instance online training without any weight-file I/O
  * between instances. The shared_ptr keeps the Net alive as long as at
  * least one solver holds a reference, regardless of the order in which
  * the solvers are destroyed.
  *
  * @param net  shared pointer to the network to be used, must not be
  *             nullptr (exception thrown otherwise) */

 void set_shared_net( std::shared_ptr< Net > net ) {
  if( ! net )
   throw( std::invalid_argument(
	     "BundleSolverML::set_shared_net: net must not be nullptr" ) );
  f_shared_net = std::move( net );
  nn = f_shared_net.get();    // redirect the raw pointer used internally
  }

/*--------------------------------------------------------------------------*/
 /// returns the currently active network as a shared_ptr
 /** Returns the currently active network: the shared one if
  * set_shared_net() has been called, the private one otherwise (still
  * usable as a shared_ptr, e.g., to pass it to another solver). The
  * returned pointer is never nullptr. */

 std::shared_ptr< Net > get_shared_net( void ) const {
  return( f_shared_net ? f_shared_net : f_owned_net );
  }

/*--------------------------------------------------------------------------*/
 /// reverts to the private network, releasing the shared reference
 /** Reverts to the private network: after this call nn points back to the
  * network allocated at construction time and the shared_ptr to the
  * external network is released (the Net is destroyed only if no other
  * solver holds a reference to it). */

 void clear_shared_net( void ) {
  f_shared_net.reset();
  nn = f_owned_net.get();
  }

/*--------------------------------------------------------------------------*/
/*-------------------- METHODS FOR HANDLING THE MODEL ----------------------*/
/*--------------------------------------------------------------------------*/
 /// saves the active network weights to a TorchScript archive (.pt)
 /** Saves the weights of the currently active network (shared or private)
  * to the TorchScript archive \p filepath, whose parent directory must
  * exist (the file is overwritten if present). The format is
  * cross-compatible with Python's torch.load(). An std::runtime_error is
  * thrown on any I/O or Torch error. */

 void SaveModel( const std::string & filepath );

/*--------------------------------------------------------------------------*/
 /// loads weights from a TorchScript archive into the active network
 /** Loads the weights found in the TorchScript archive \p filepath into
  * the currently active network (shared or private); the architecture
  * must match exactly (same layer names and tensor shapes). The network
  * is left in eval() mode; nn->train() is called automatically at the
  * next Heuristic() or Backward(). An std::runtime_error is thrown if
  * the file is missing or malformed, or the architecture mismatches. */

 void LoadModel( const std::string & filepath );

/*--------------------------------------------------------------------------*/
/*--------------------- METHODS FOR SOLVING THE Block ----------------------*/
/*--------------------------------------------------------------------------*/
 /// solve the problem, optionally training the network online
 /** Runs BundleSolver::compute() and, if intMLTrainOnline is nonzero,
  * trains the network online on the just-completed solve by calling
  * Backward() and then ClearBuffers(). This makes online training fully
  * transparent to the driver: configuring a BundleSolverML with
  * intMLTrainOnline == 1 is enough, no ML-specific calls are needed.
  *
  * @param changedvars  forwarded to BundleSolver::compute()
  *
  * @return the status returned by BundleSolver::compute() */

 int compute( bool changedvars = true ) override;

/*--------------------------------------------------------------------------*/
/*----------------------- ML-SPECIFIC METHODS ------------------------------*/
/*--------------------------------------------------------------------------*/
 /// step-size heuristic overriding the base class rule
 /** Method overriding the rule-based short-term t-strategies of the base
  * BundleSolver. It is called at each iteration where the corresponding
  * bits of inttSPar1 are set [see get_dflt_int_par()]: it builds the
  * feature vector out of the current state of the algorithm, runs a
  * forward pass through the active network (shared or private) and
  * returns the predicted step-size t > 0. With intMLFeatures == 0 the
  * features are divided by fixed scales and the network gives t; with
  * intMLFeatures == 1 they are dimensionless (values of the function
  * relative to the value at the center, norms by their ratios), and the
  * network gives tau, the factor by which t changes, so that the same
  * network applies to instances of different size and scale. It also
  * records what the loss of intMLLoss needs in the subsequent Backward()
  * call: the tensors (G, Q, alpha, w, ...) out of which the search
  * direction is differentiated, or the outcome of the step that has just
  * been done.
  *
  * @param whch  unused, kept for interface compatibility with BundleSolver
  *
  * @return the predicted step-size t > 0 */

 double Heuristic( Index whch ) override;

/*--------------------------------------------------------------------------*/
 /// computes the gradients and updates the active network parameters
 /** Iterates over all the recorded iterations, accumulates a scalar loss,
  * back-propagates it through the active network and applies an Adam
  * update to its parameters. With intMLLoss == 0 the loss is weighted by
  * the step type and discounted over time; with intMLLoss == 1 it pairs
  * each prediction of t with the outcome of the step it has produced, and
  * decreases t where the step went too far and increases it where it did
  * not go far enough. If a shared network is
  * active the update affects all the solvers sharing the same Net. This is
  * meant to be called once per solve, after compute() returns. */

 void Backward( void );

/*--------------------------------------------------------------------------*/
 /// clears all the per-solve tensor buffers
 /** Empties all the per-iteration tensor buffers recorded by Heuristic().
  * Call this between successive solves on the same BundleSolverML object
  * to free memory and avoid stale data; it is not needed when a fresh
  * BundleSolverML is created for each instance. */

 void ClearBuffers( void ) {
  phi_vecs.clear();
  w_vecs.clear();
  coeff_vecs.clear();
  Gs.clear();
  Es.clear();
  Gs_aggreg.clear();
  Qs.clear();
  alphaS.clear();
  tS.clear();
  sS.clear();
  FiS.clear();
  tU.clear();
  csS.clear();
  f_ML_iter = 0;
  }

/*--------------------------------------------------------------------------*/
 /// constructs the search direction tensor for iteration f with step t
 /** Wraps the custom autograd function computing the search direction so
  * that the computation is differentiable w.r.t. the output of the
  * network (used with intMLLoss == 0).
  *
  * @param f  iteration index into the recorded tensor vectors
  *
  * @param t  step-size value
  *
  * @return a scalar tensor representing sum( w ), connected to the
  *         autograd graph */

 torch::Tensor w( size_t f , double t );

/*--------------------------------------------------------------------------*/
/*---------------------- PARAMETERS OF THE SOLVER --------------------------*/
/*--------------------------------------------------------------------------*/
 /// public enum of the int parameters added by BundleSolverML
 /** Public enum of the additional int algorithmic parameters of
  * BundleSolverML, on top of those of BundleSolver:
  *
  * - intMLTrainOnline: if nonzero, at the end of each compute() the network
  *   is trained online, i.e. Backward() and then ClearBuffers() are called
  *   automatically. With the default 0 the solver only predicts t and the
  *   training, if any, is left to an external driver (as the standalone
  *   BundleSolverML tester does);
  *
  * - intMLSeed: if >= 0, torch::manual_seed() is called with this value and
  *   the (privately-owned) network is re-initialized, so that the initial
  *   weights, and hence the whole training trajectory, are reproducible;
  *   the default -1 leaves the global Torch RNG untouched;
  *
  * - intNTrainRounds: number of times the same instance should be (re-)solved
  *   for online training. It is not used by the solver itself (which cannot
  *   reload the Block), but it is a hint that the training driver can read to
  *   set its re-solve loop; the default is 1, i.e. a single solve;
  *
  * - intMLIterFirst, intMLIterLast: only the iterations of compute()
  *   numbered from intMLIterFirst to intMLIterLast (defaults 0 and
  *   Inf< int >(), i.e., all) are recorded for training;
  *
  * - intMLWindow: the recorded iterations are split in consecutive windows
  *   of intMLWindow iterations (default Inf< int >(), i.e., one window),
  *   each giving one Adam step of Backward(); a recurrent core keeps its
  *   state across the windows but the gradient does not cross them
  *   (truncated back-propagation through time);
  *
  * - intMLModel: the recurrent core of the network, 0 = none (a
  *   feed-forward network, the default), 1 = RNN, 2 = GRU, 3 = LSTM; the
  *   state of the core is cleared at the beginning of each compute(), and
  *   Backward() replays the recorded iterations in their order;
  *
  * - intMLHidden: the hidden size of the recurrent core (default 16),
  *   ignored when intMLModel is 0;
  *
  * - intMLLoss: the loss of Backward(), 0 (the default) = the
  *   objective-based one, differentiated through the search direction and
  *   discounted over time, 1 = the step one, \f$ \sum_f c_{f+1} \log t_f \f$
  *   with \f$ c_{f+1} \f$ the cosine between the new subgradient and the
  *   step produced by t_f [see Backward()];
  *
  * - intMLFeatures: the features of the network, 0 = divided by fixed
  *   scales, the network giving t, 1 (the default) = dimensionless, the
  *   network giving tau with the new t = tau t [see Heuristic()].
  *
  * Changing intMLModel, intMLHidden or intMLFeatures to a different value
  * rebuilds the (privately-owned) network with new initial weights, and
  * hence discards any weights loaded or learnt before; the new weights are
  * drawn right after seeding Torch with intMLSeed, if that is >= 0, so that
  * they depend on the values of the parameters and not on the order in
  * which they are set. With intMLFeatures == 1 the last layer starts null,
  * so that tau = 1 and t is left as it is until the network has learnt
  * otherwise [see reset_net()].
  *
  * Unlike BundleSolver, BundleSolverML also listens to intMaxThread of
  * ThinComputeInterface: at the beginning of each compute() the number of
  * threads Torch uses for its operations is set to that of intMaxThread
  * [see torch::set_num_threads() and ThinComputeInterface::max_thread()],
  * hence to one with the default 1, i.e., "only the thread calling
  * compute()", and to one per core with 0. With more than one the order of the
  * floating-point sums of the network, and hence the t it predicts and the
  * whole trajectory, may change from a run to the next. Note that the
  * setting is global to the process, and hence holds for every other user
  * of Torch in it until it is changed again. */

 enum int_par_type_BndSlvML {
  intMLTrainOnline = intLastBndSlvPar ,  ///< auto-train at end of compute()

  intMLSeed ,        ///< Torch manual seed (< 0 = leave RNG untouched)
  intNTrainRounds ,  ///< number of training re-solves (read by the driver)
  intMLIterFirst ,   ///< first iteration recorded for training [0]
  intMLIterLast ,    ///< last iteration recorded for training [INF]
  intMLWindow ,      ///< length of each backward window [INF]
  intMLModel ,       ///< 0 = MLP, 1 = RNN, 2 = GRU, 3 = LSTM [0]
  intMLHidden ,      ///< hidden size of the recurrent core [16]
  intMLLoss ,        ///< 0 = objective loss, 1 = step loss [0]
  intMLFeatures ,    ///< 0 = scaled features, 1 = dimensionless [1]
  intLastBndSlvMLPar ///< first allowed new int parameter for derived classes
  };

/*--------------------------------------------------------------------------*/
 /// public enum of the double parameters added by BundleSolverML
 /** Public enum of the additional double algorithmic parameters of
  * BundleSolverML, on top of those of BundleSolver:
  *
  * - dblMLTPenalty: the weight \f$ \lambda \geq 0 \f$ of the penalty
  *   \f$ \lambda t_f^2 / 2 \f$ that the loss of intMLLoss == 0 adds to
  *   each of its terms \f$ t_f f_f \f$, with \f$ f_f \f$ the best value
  *   of the function found so far; with \f$ f_f < 0 \f$ the term alone
  *   pushes t up without end, and with the penalty it has its minimum in
  *   \f$ t_f = |f_f| / \lambda \f$. The default 0 leaves the loss as it
  *   is [see Backward()]. It is ignored by the loss of intMLLoss == 1. */

 enum dbl_par_type_BndSlvML {
  dblMLTPenalty = dblLastBndSlvPar ,  ///< weight of the penalty on t^2 [0]
  dblLastBndSlvMLPar ///< first allowed new double parameter for derived
                     ///< classes
  };

/*--------------------------------------------------------------------------*/
 /// get the number of int parameters

 [[nodiscard]] idx_type get_num_int_par( void ) const override {
  return( idx_type( intLastBndSlvMLPar ) );
  }

/*--------------------------------------------------------------------------*/
 /// get the number of double parameters

 [[nodiscard]] idx_type get_num_dbl_par( void ) const override {
  return( idx_type( dblLastBndSlvMLPar ) );
  }

/*--------------------------------------------------------------------------*/
 /// get the double parameter par

 [[nodiscard]] double get_dbl_par( idx_type par ) const override {
  if( par == dblMLTPenalty )
   return( f_ML_tpen );
  return( BundleSolver::get_dbl_par( par ) );
  }

/*--------------------------------------------------------------------------*/
 /// set the double parameter par
 /** Sets the BundleSolverML-specific double parameters and delegates all
  * the others to BundleSolver. */

 void set_par( idx_type par , double value ) override {
  if( par == dblMLTPenalty ) {
   if( value < 0 )
    throw( std::invalid_argument(
		 "BundleSolverML::set_par: dblMLTPenalty must be >= 0" ) );
   f_ML_tpen = value;
   }
  else
   BundleSolver::set_par( par , value );
  }

/*--------------------------------------------------------------------------*/
 /// string-to-index map for the BundleSolverML double parameters

 [[nodiscard]] idx_type dbl_par_str2idx( const std::string & name )
  const override {
  if( name == "dblMLTPenalty" )
   return( dblMLTPenalty );
  return( BundleSolver::dbl_par_str2idx( name ) );
  }

/*--------------------------------------------------------------------------*/
 /// index-to-string map for the BundleSolverML double parameters

 [[nodiscard]] const std::string & dbl_par_idx2str( idx_type idx )
  const override {
  static const std::string dbl_par_str_ML = "dblMLTPenalty";
  if( idx == dblMLTPenalty )
   return( dbl_par_str_ML );
  return( BundleSolver::dbl_par_idx2str( idx ) );
  }

/*--------------------------------------------------------------------------*/
 /// get the int parameter par

 [[nodiscard]] int get_int_par( idx_type par ) const override {
  switch( par ) {
   case( intMLTrainOnline ): return( f_train_online );
   case( intMLSeed ):        return( f_ML_seed );
   case( intNTrainRounds ):  return( f_n_train_rounds );
   case( intMLIterFirst ):   return( f_ML_iter_first );
   case( intMLIterLast ):    return( f_ML_iter_last );
   case( intMLWindow ):      return( f_ML_window );
   case( intMaxThread ):     return( f_max_thread );
   case( intMLModel ):       return( f_ML_model );
   case( intMLHidden ):      return( f_ML_hidden );
   case( intMLLoss ):        return( f_ML_loss );
   case( intMLFeatures ):    return( f_ML_features );
   default:                  return( BundleSolver::get_int_par( par ) );
  }
}

/*--------------------------------------------------------------------------*/
 /// set the int parameter par
 /** Sets the BundleSolverML-specific int parameters and delegates all the
  * others to BundleSolver. Setting intMLSeed to a nonnegative value seeds
  * the global Torch RNG and re-initializes the privately-owned network. */

 using BundleSolver::set_par;  // keep the other set_par() overloads visible

 void set_par( idx_type par , int value ) override {
  switch( par ) {
   case( intMLTrainOnline ):
    f_train_online = value;
    break;
   case( intMLSeed ):
    f_ML_seed = value;
    if( value >= 0 )
     reset_net();  // re-init the owned net so the weights are reproducible
    break;
   case( intNTrainRounds ):
    if( value < 1 )
     throw( std::invalid_argument(
		   "BundleSolverML::set_par: intNTrainRounds must be >= 1" ) );
    f_n_train_rounds = value;
    break;
    case( intMLIterFirst ):
    f_ML_iter_first = value;
    return;
    case( intMLIterLast ):
    f_ML_iter_last = value;
    return;
    case( intMLWindow ):
    if( value < 1 )
     throw( std::invalid_argument(
       "BundleSolverML::set_par: intMLWindow must be >= 1" ) );
    f_ML_window = value;
    return;
    case( intMaxThread ):
    if( value < 0 )
     throw( std::invalid_argument(
                   "BundleSolverML::set_par: intMaxThread must be >= 0" ) );
    f_max_thread = value;
    return;
   case( intMLModel ):
    if( ( value < 0 ) || ( value > 3 ) )
     throw( std::invalid_argument(
      "BundleSolverML::set_par: intMLModel must be in [ 0 , 3 ]" ) );
    if( value != f_ML_model ) {
     f_ML_model = value;
     reset_net();
     }
    return;
   case( intMLHidden ):
    if( value < 1 )
     throw( std::invalid_argument(
      "BundleSolverML::set_par: intMLHidden must be >= 1" ) );
    if( value != f_ML_hidden ) {
     f_ML_hidden = value;
     reset_net();
     }
    return;
   case( intMLLoss ):
    if( ( value < 0 ) || ( value > 1 ) )
     throw( std::invalid_argument(
      "BundleSolverML::set_par: intMLLoss must be in [ 0 , 1 ]" ) );
    f_ML_loss = value;
    return;
   case( intMLFeatures ):
    if( ( value < 0 ) || ( value > 1 ) )
     throw( std::invalid_argument(
      "BundleSolverML::set_par: intMLFeatures must be in [ 0 , 1 ]" ) );
    if( value != f_ML_features ) {
     f_ML_features = value;
     reset_net();
     }
    return;
    default:
    BundleSolver::set_par( par , value );
   }

  }

/*--------------------------------------------------------------------------*/
 /// string-to-index map for the BundleSolverML int parameters

 [[nodiscard]] idx_type int_par_str2idx( const std::string & name )
  const override {
  if( name == "intMLTrainOnline" ) return( intMLTrainOnline );
  if( name == "intMLSeed" )        return( intMLSeed );
  if( name == "intNTrainRounds" )  return( intNTrainRounds );
  if( name == "intMLIterFirst" )   return( intMLIterFirst );
  if( name == "intMLIterLast" )    return( intMLIterLast );
  if( name == "intMLWindow" )      return( intMLWindow );
  if( name == "intMLModel" )       return( intMLModel );
  if( name == "intMLHidden" )      return( intMLHidden );
  if( name == "intMLLoss" )        return( intMLLoss );
  if( name == "intMLFeatures" )    return( intMLFeatures );

  return( BundleSolver::int_par_str2idx( name ) );
  }

/*--------------------------------------------------------------------------*/
 /// index-to-string map for the BundleSolverML int parameters

 [[nodiscard]] const std::string & int_par_idx2str( idx_type idx )
  const override {
  static const std::array< std::string , 10 > int_pars_str_ML = {
   "intMLTrainOnline" , "intMLSeed" , "intNTrainRounds" , "intMLIterFirst" ,
   "intMLIterLast" , "intMLWindow" , "intMLModel" , "intMLHidden" ,
   "intMLLoss" , "intMLFeatures" };

  if( ( idx >= intLastBndSlvPar ) && ( idx < intLastBndSlvMLPar ) )
   return( int_pars_str_ML[ idx - intLastBndSlvPar ] );

  return( BundleSolver::int_par_idx2str( idx ) );
  }

/*--------------------------------------------------------------------------*/
 /// get the default value of an int parameter
 /** Returns the default value of the int parameter \p par. The defaults
  * differ from the BundleSolver ones where needed to ensure that the
  * network actually drives the step-size:
  *
  * - inttSPar1 == 3: Heuristic() is called after every SS (bit 0) and
  *   after every NS (bit 1), with no long-term t-strategy interfering;
  *
  * - intMnSSC == intMnNSC == 0: t is allowed to change at every
  *   iteration, for otherwise the [ tm , tp ] window collapses onto
  *   { t } and the prediction of the network is computed but discarded. */

 [[nodiscard]] int get_dflt_int_par( idx_type par ) const override {
  /* The three parameters that decide whether the step-size heuristic is
   * called at all, and how often: bit 0 of inttSPar1 is what makes
   * BundleSolver ask Heuristic() for t, and the two counters are 0 so that
   * it is asked at every iteration rather than every few of them. Everything
   * else is what BundleSolver says it is. */
  if( par == inttSPar1 )
   return( 3 );
  if( ( par == intMnSSC ) || ( par == intMnNSC ) )
   return( 0 );

  static const std::array< int , 10 > dflt_int_par_ML = {
   0 ,    // intMLTrainOnline
   -1 ,   // intMLSeed
   1 ,    // intNTrainRounds
   0 ,    // intMLIterFirst
   INT_MAX ,  // intMLIterLast
   INT_MAX ,  // intMLWindow
   0 ,        // intMLModel
   16 ,       // intMLHidden
   0 ,        // intMLLoss
   1          // intMLFeatures
   };

  if( ( par >= intLastBndSlvPar ) && ( par < intLastBndSlvMLPar ) )
   return( dflt_int_par_ML[ par - intLastBndSlvPar ] );

  return( BundleSolver::get_dflt_int_par( par ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 /// the default value of the par-th double parameter
 /** The defaults are those of BundleSolver but for the two multipliers of
  * the rule-based t-strategy, which are left at (essentially) 1 so that they
  * do not pull against the step-size the network predicts [see Heuristic()].
  */

 [[nodiscard]] double get_dflt_dbl_par( idx_type par ) const override {
  if( par == dblmnIncr )
   return( 1.000001 );
  if( par == dblmnDecr )
   return( 1 );
  if( par == dblMLTPenalty )
   return( 0 );

  return( BundleSolver::get_dflt_dbl_par( par ) );
  }

/*--------------------------------------------------------------------------*/
/*---------------------------- PUBLIC FIELDS -------------------------------*/
/*--------------------------------------------------------------------------*/
 // the fields are public to allow direct access by training drivers

 Net * nn = nullptr;
 ///< raw pointer to the active network (shared or private), never nullptr
 /**< Raw pointer to the active network; use set_shared_net() /
  * clear_shared_net() to redirect it, do not reassign it directly. */

 VecMem features;     ///< feature vector fed to the network at each iteration

 int size_features;   ///< number of features (the input dimension of Net)

 Vec_VarValue Lambda0;  ///< starting point (initial stability center)

 MemMultiVector pw;     ///< history of previous iterates (currently unused)

 // per-iteration tensors recorded by Heuristic() for the backward pass

 std::vector< torch::Tensor > phi_vecs;    ///< feature tensors (net inputs)
 std::vector< double > tS;                 ///< predicted step-sizes
 std::vector< double > sS;                 ///< scales: t = s * output

 // those of intMLLoss == 0

 std::vector< torch::Tensor > w_vecs;      ///< search direction tensors w
 std::vector< torch::Tensor > coeff_vecs;  ///< step-type signs: +1 SS, -1 NS
 std::vector< torch::Tensor > Gs;          ///< subgradient matrices G
 std::vector< torch::Tensor > Es;          ///< convexity-constraint
                                           ///< indicators, one row per
                                           ///< component
 std::vector< torch::Tensor > Gs_aggreg;   ///< aggregated subgradient vectors
 std::vector< torch::Tensor > Qs;          ///< Gram matrices Q = G G^T
 std::vector< torch::Tensor > alphaS;      ///< linearization error vectors
 std::vector< double > FiS;                ///< best upper bounds on f*

 // those of intMLLoss == 1

 std::vector< double > tU;   ///< step-sizes of the trial points
 std::vector< double > csS;  ///< cosines of the angle between the new
                             ///< subgradient and the direction

/*--------------------------------------------------------------------------*/
/*----------------------- PRIVATE PART OF THE CLASS ------------------------*/
/*--------------------------------------------------------------------------*/

 private:

/*--------------------------------------------------------------------------*/
/*---------------------------- PRIVATE FIELDS ------------------------------*/
/*--------------------------------------------------------------------------*/

 std::shared_ptr< Net > f_owned_net;
 ///< private network allocated at construction time

 std::shared_ptr< Net > f_shared_net;
 ///< shared network injected by set_shared_net(), nullptr if none

 std::unique_ptr< torch::optim::Adam > f_optimizer;
 ///< Adam optimizer, lazily initialized at the first Backward() call;
 ///< kept as a field so that the moment estimates persist across calls

 int f_train_online = 0;     ///< value of intMLTrainOnline [0]

 int f_ML_seed = -1;         ///< value of intMLSeed [-1]

 int f_n_train_rounds = 1;   ///< value of intNTrainRounds [1]
 
 
 /* The network needs the subgradient norm, the scalar product and the
  * linearization error at every iteration, but the base class computes
  * them only when a classical heuristic that uses them is selected. */

 bool NeedsAlfa1( void ) override { return( true ); }

 bool NeedsScPr1( void ) override { return( true ); }

 bool NeedsG1( void ) override { return( true ); }

 /// the features of intMLFeatures == 0 [see Heuristic()]
 void scaled_features( void );

 /// the features of intMLFeatures == 1, with the cosine cs between the new
 /// subgradient and the step and the norm nd of the step [see Heuristic()]
 void dimensionless_features( double cs , double nd );

 /// the loss of intMLLoss == 0 on the window [ wstart , wend ), with the
 /// number of the iterations in it in n_used [see Backward()]
 torch::Tensor objective_loss( size_t wstart , size_t wend ,
			       size_t & n_used );

 /// the loss of intMLLoss == 1 on the window [ wstart , wend ), with the
 /// number of the iterations in it in n_used [see Backward()]
 torch::Tensor step_loss( size_t wstart , size_t wend , size_t & n_used );

 int f_ML_iter_first = 0;        ///< value of intMLIterFirst [0]
 int f_ML_iter_last = INT_MAX;   ///< value of intMLIterLast [INT_MAX]
 int f_ML_window = INT_MAX;      ///< value of intMLWindow [INT_MAX]
 int f_max_thread = 1;           ///< value of intMaxThread [1]
 int f_ML_model = 0;             ///< value of intMLModel [0]
 int f_ML_hidden = 16;           ///< value of intMLHidden [16]
 int f_ML_loss = 0;              ///< value of intMLLoss [0]
 int f_ML_features = 1;          ///< value of intMLFeatures [1]
 double f_ML_tpen = 0;           ///< value of dblMLTPenalty [0]
 int f_ML_iter = 0;              ///< iteration counter within a solve

/*--------------------------------------------------------------------------*/
/*-------------------------- PRIVATE METHODS -------------------------------*/
/*--------------------------------------------------------------------------*/

 /// re-initializes the privately-owned network
 /** Re-allocates the private network with the architecture given by
  * intMLModel and intMLHidden (and drops the stale Adam optimizer, which is
  * bound to the parameters of the old one); used by the constructor and by
  * set_par() when intMLSeed, intMLModel, intMLHidden or intMLFeatures
  * change. If intMLSeed is >= 0, Torch is seeded with it right before the
  * new initial weights are drawn, which makes them independent of what was
  * drawn before. With intMLFeatures == 1 the weights and the bias of the
  * last layer are then set to 0: the output is the Softplus of 0, i.e.,
  * log( 2 ), and tau = 1 [see Heuristic()], whereas random weights would
  * give a tau far from 1 on every input, and hence a t that decreases or
  * increases geometrically from the first iteration; the gradient of the
  * last layer is not null, so the training is not hindered. If a shared
  * network is active it is left untouched, since it is externally managed
  * and possibly shared with other solvers. */

 void reset_net( void ) {
  if( f_ML_seed >= 0 )
   torch::manual_seed( f_ML_seed );
  if( f_shared_net )  // shared net is externally managed: do not touch it
   return;
  NetOptions o;
  o.model_type  = f_ML_model;
  o.hidden_size = f_ML_hidden;
  f_owned_net = std::make_shared< Net >( o );
  if( f_ML_features ) {
   torch::NoGradGuard no_grad;
   auto & head = f_owned_net->head;
   auto last = head[ head->size() - 1 ]->as< torch::nn::Linear >();
   last->weight.zero_();
   last->bias.zero_();
   }
  nn = f_owned_net.get();
  f_optimizer.reset();
  }

/*--------------------------------------------------------------------------*/

 SMSpp_insert_in_factory_h;

/*--------------------------------------------------------------------------*/

 };  // end( class( BundleSolverML ) )

/*--------------------------------------------------------------------------*/

}  // end( namespace SMSpp_di_unipi_it )

/*--------------------------------------------------------------------------*/
/*--------------------------------------------------------------------------*/

#endif  /* BundleSolverML.h included */

/*--------------------------------------------------------------------------*/
/*--------------------- End File BundleSolverML.h --------------------------*/
/*--------------------------------------------------------------------------*/
