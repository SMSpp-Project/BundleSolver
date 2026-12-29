/*--------------------------------------------------------------------------*/
/*---------------------- File test_fmod_weight.cpp -------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Test of the shift of a component with a weight [see FModChg() and cw() in
 * BundleSolver.h]. The problem is
 * \f[
 *   \min_x \{ \, b^\top x + w \max_{i} \{ a_i^\top x + c_i \} \, : \,
 *            -1 \leq x \leq 1 \, \} \; ,
 * \f]
 * the component being the objective of a sub-Block with weight w = 3, and
 * its concave mirror, as in test_value_estimate.cpp. Each instance is solved
 * by each BundleSolver of BSPar-fmod.txt, which gives the optimal value
 * v*; then all the constants c_i of the component increase by the same
 * delta, so that the optimal value becomes v* + w delta, and the component
 * says so by a C05FunctionMod:
 *
 * - with the finite shift() delta;
 *
 * - with shift() NaN and an interval [ lo , hi ] that contains delta [see
 *   FunctionMod::set_shift_interval()].
 *
 * The second compute() has to give v* + w delta and a valid bound
 * (get_lb() for the minimization, get_ub() for the maximization). Then the
 * constants change unevenly, which moves the optimum, with the interval
 * [ - 8 , 2 ] in the minimization (its opposite in the maximization): one
 * piece active at the solution by - 8, all the others by - 8 / w. The value
 * there is v* - 8, the end of the interval not multiplied by the weight, and
 * the second compute() has to give the value of the changed instance
 * solved anew, and a valid bound.
 *
 * The same changes, in both directions, are then made after a first
 * compute() stopped after a few iterations, with the components whose value
 * at the stability centre is not known not computed there (intFrcLstSS 0):
 * no bound of the first call can stop the second one, which goes on from the
 * values and the linearizations of the first moved by the change, with an
 * interval the upper value at the centre moved by hi. The finite shift()
 * comes here also with NothingChanged, i.e., the constants of the
 * linearizations are those of before plus the shift.
 *
 *       ./fmod_weight_test [seed n m]
 *       seed: pseudo-random generator seed of the first instance [0]
 *       n:    number of variables [10]
 *       m:    number of pieces of the max [40]
 *
 * Two instances are solved, from seed on.
 *
 * \author Donato Meoli \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \copyright &copy; by Donato Meoli
 */
/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include <cmath>
#include <iomanip>
#include <iostream>
#include <iterator>
#include <random>
#include <string>
#include <vector>

#include "AbstractBlock.h"

#include "BlockSolverConfig.h"

#include "ColVariable.h"

#include "FRealObjective.h"

#include "LinearFunction.h"

#include "OneVarConstraint.h"

#include "PolyhedralFunction.h"

#include "BundleSolver.h"

/*--------------------------------------------------------------------------*/

using namespace std;
using namespace SMSpp_di_unipi_it;

using Index = Block::Index;
using MultiVector = PolyhedralFunction::MultiVector;
using RealVector = PolyhedralFunction::RealVector;

#define RED( x ) "\x1B[31m" #x "\033[0m"
#define GREEN( x ) "\x1B[32m" #x "\033[0m"

const double BND = 1e+6;  ///< bound of the polyhedral component
const double ACC = 1e-6;  ///< dblRelAcc of BSCfg-cut.txt
const double W = 3;       ///< weight of the component
const double DELTA = 5;   ///< |shift| of the component
const int FEW = 6;        ///< iterations of a first call stopped early

static const char * const STBL[] = { "proximal" ,     "level" ,
				     "doubly" ,       "primal proximal" ,
				     "primal level" , "primal doubly" };

static const char * const FN = "BSPar-fmod.txt";

static int failed = 0;

/*--------------------------------------------------------------------------*/

static void check( bool ok , const std::string & what )
{
 cout << ( ok ? GREEN( ok ) : RED( KO ) ) << "   " << what << endl;
 if( ! ok )
  ++failed;
 }

/*--------------------------------------------------------------------------*/

/// a PolyhedralFunction whose constants all move by the same amount

class ShiftPF : public PolyhedralFunction
{
 public:
 using PolyhedralFunction::PolyhedralFunction;

 /// the constant i increases by d[ i ]; the C05FunctionMod, of the given
 /// type, says it by shift() lo if lo = hi, otherwise by shift() NaN and
 /// [ lo , hi ]

 void shift_by( const RealVector & d , double lo , double hi , int type ) {
  RealVector nb( get_b() );
  for( Index i = 0 ; i < nb.size() ; ++i )
   nb[ i ] += d[ i ];
  modify_constants( nb , Range( 0 , nb.size() ) , eNoMod );
  auto mod = std::make_shared< C05FunctionMod >(
    this , type , Subset() ,
    lo == hi ? lo : C05FunctionMod::NaNshift );
  if( lo != hi )
   mod->set_shift_interval( lo , hi );
  f_Observer->add_Modification( mod );
  }
 };

/*--------------------------------------------------------------------------*/

/// an instance: n variables, m pieces, the minimization of the convex
/// function or the maximization of the opposite, concave, one; pf is its
/// component, whose sub-Block has weight W, and its constants increase by
/// d if it is not empty

static AbstractBlock * make_block( Index n , Index m , unsigned seed ,
				   bool concave , ShiftPF *& pf ,
				   const RealVector & d = {} )
{
 std::mt19937 rg( seed );
 std::uniform_real_distribution<> dis( -1.0 , 1.0 );

 const double sgn = concave ? -1 : 1;
 MultiVector A( m , RealVector( n ) );
 for( auto & Ai : A )
  for( auto & aij : Ai )
   aij = sgn * 10 * dis( rg );
 RealVector c( m );
 for( auto & ci : c )
  ci = sgn * 10 * dis( rg );
 std::vector< double > b( n );
 for( auto & bi : b )
  bi = sgn * dis( rg );
 for( Index i = 0 ; i < d.size() ; ++i )
  c[ i ] += d[ i ];

 auto root = new AbstractBlock();

 auto x = new std::vector< ColVariable >( n );
 root->add_static_variable( *x , "x" );

 auto box = new std::vector< BoxConstraint >( n );
 for( Index i = 0 ; i < n ; ++i ) {
  ( *box )[ i ].set_variable( &( *x )[ i ] );
  ( *box )[ i ].set_lhs( -1 );
  ( *box )[ i ].set_rhs( 1 );
  }
 root->add_static_constraint( *box , "box" );

 LinearFunction::v_coeff_pair pairs( n );
 for( Index i = 0 ; i < n ; ++i )
  pairs[ i ] = std::make_pair( &( *x )[ i ] , b[ i ] );
 auto obj0 =
   new FRealObjective( root , new LinearFunction( std::move( pairs ) ) );
 obj0->set_sense( concave ? Objective::eMax : Objective::eMin , eNoMod );
 root->set_objective( obj0 , eNoMod );

 auto sub = new AbstractBlock( root );
 PolyhedralFunction::VarVector vars( n );
 for( Index i = 0 ; i < n ; ++i )
  vars[ i ] = &( *x )[ i ];

 pf = new ShiftPF( std::move( vars ) , std::move( A ) , std::move( c ) ,
		   concave ? BND : -BND , ! concave );
 auto objs = new FRealObjective( sub , pf );
 objs->set_sense( concave ? Objective::eMax : Objective::eMin , eNoMod );
 sub->set_objective( objs , eNoMod );
 sub->set_objective_weight( W , eNoMod );
 root->add_nested_Block( sub );

 return( root );
 }

/*--------------------------------------------------------------------------*/

/// the j-th BundleSolver of BSPar-fmod.txt on a fresh instance: the
/// value and status of the first compute(), then, after the change of the
/// constants said by [ lo , hi ], those of the second and its bound; the
/// change is delta for all of them if uneven is false, otherwise e for one
/// piece active at the solution and e / W for all the others, e being the
/// larger in absolute value of lo and hi; d is the change. type is that of
/// the C05FunctionMod; with early the first compute() is stopped after FEW
/// iterations and nothing is computed at the stability centre by the second

struct Run
{
 int st0 , st1;   ///< the return values of the two compute()
 double v0 , v1;  ///< the values of the two solutions
 double bound;   ///< the bound after the second: get_lb() if min
 RealVector d;   ///< the change of the constants
 };

static void apply_config( AbstractBlock * root , BlockSolverConfig *& bsc )
{
 bsc = dynamic_cast< BlockSolverConfig * >( Configuration::deserialize( FN ) );
 if( ! bsc ) {
  cerr << "Error: " << FN << " does not hold a BlockSolverConfig" << endl;
  exit( 1 );
  }
 bsc->apply( root );
 }

static void clear_config( AbstractBlock * root , BlockSolverConfig * bsc )
{
 bsc->clear();
 bsc->apply( root );
 delete bsc;
 delete root;
 }

static Run solve( Index n , Index m , unsigned seed , bool concave , Index j ,
		  double delta , double lo , double hi , bool uneven ,
		  int type = C05FunctionMod::AllLinearizationChanged ,
		  bool early = false )
{
 ShiftPF * pf = nullptr;
 auto root = make_block( n , m , seed , concave , pf );
 BlockSolverConfig * bsc = nullptr;
 apply_config( root , bsc );

 auto slvr = dynamic_cast< BundleSolver * >(
   *std::next( root->get_registered_solvers().begin() , j ) );

 Run r;
 const int max_iter = slvr->get_int_par( Solver::intMaxIter );
 if( early ) {
  slvr->set_par( BundleSolver::intFrcLstSS , 0 );
  slvr->set_par( Solver::intMaxIter , FEW );
  }
 r.st0 = slvr->compute( false );
 slvr->set_par( Solver::intMaxIter , max_iter );
 r.v0 = slvr->get_var_value();
 const Index m_ = pf->get_A().size();
 r.d.assign( m_ , delta );
 if( uneven ) {
  // the piece of the largest value at the solution if convex, of the
  // smallest one if concave, is active there
  slvr->get_var_solution();
  pf->compute();
  const double fx = pf->get_value();
  const double e = std::abs( hi ) > std::abs( lo ) ? hi : lo;
  Index act = 0;
  double dist = Inf< double >();
  for( Index i = 0 ; i < m_ ; ++i ) {
   double ax = pf->get_b()[ i ];
   for( Index k = 0 ; k < n ; ++k )
    ax += pf->get_A()[ i ][ k ] *
	  static_cast< ColVariable * >( pf->get_active_var( k ) )->get_value();
   if( std::abs( ax - fx ) < dist ) {
    dist = std::abs( ax - fx );
    act = i;
    }
   }
  r.d.assign( m_ , e / W );
  r.d[ act ] = e;
  }
 pf->shift_by( r.d , lo , hi , type );
 r.st1 = slvr->compute( false );
 r.v1 = slvr->get_var_value();
 r.bound = concave ? slvr->get_ub() : slvr->get_lb();

 clear_config( root , bsc );
 return( r );
 }

/// the value of the instance whose constants increase by d, solved anew by
/// the j-th BundleSolver of BSPar-fmod.txt

static double solve_anew( Index n , Index m , unsigned seed , bool concave ,
			  Index j , const RealVector & d )
{
 ShiftPF * pf = nullptr;
 auto root = make_block( n , m , seed , concave , pf , d );
 BlockSolverConfig * bsc = nullptr;
 apply_config( root , bsc );
 auto slvr = dynamic_cast< BundleSolver * >(
   *std::next( root->get_registered_solvers().begin() , j ) );
 slvr->compute( false );
 const double v = slvr->get_var_value();
 clear_config( root , bsc );
 return( v );
 }

/*--------------------------------------------------------------------------*/

int main( int argc , char ** argv )
{
 // the master problems are Gurobi's [see MPBCfg.txt]
 if( ! Solver::has_Solver( "GRBMILPSolver" ) ) {
  std::cout << "GRBMILPSolver is not in this build: nothing to do"
	    << std::endl;
  return( 77 );
  }

 unsigned seed = 0;
 Index n = 10;
 Index m = 40;
 if( argc > 1 )
  seed = std::stoul( argv[ 1 ] );
 if( argc > 2 )
  n = std::stoul( argv[ 2 ] );
 if( argc > 3 )
  m = std::stoul( argv[ 3 ] );

 cout << std::setprecision( 10 );

 for( unsigned s = seed ; s < seed + 2 ; ++s )
  for( bool concave : { false , true } )
   for( Index j = 0 ; j < 6 ; ++j )
    for( int kind : { 0 , 1 , 2 } ) {
     // 0: a shift, 1: the same with an interval, 2: an uneven change with
     // the same interval; the shift goes the way that improves the optimum,
     // the interval is [ - 8 , 2 ] for the minimization and its opposite
     // for the maximization: an end not multiplied by W is not a valid bound
     static const char * const KIND[] = { ", shift" , ", interval" ,
					  ", uneven" };
     const double sgn = concave ? -1 : 1;
     const double delta = -sgn * DELTA;
     const double lo = kind ? std::min( -8 * sgn , 2 * sgn ) : delta;
     const double hi = kind ? std::max( -8 * sgn , 2 * sgn ) : delta;
     const std::string inst = "seed " + std::to_string( s ) +
			      ( concave ? " max " : " min " ) + STBL[ j ] +
			      KIND[ kind ];

     const auto r = solve( n , m , s , concave , j , delta , lo , hi ,
			   kind == 2 );
     const double v =
       kind == 2 ? solve_anew( n , m , s , concave , j ,
			       r.d ) : r.v0 + W * delta;
     const double tol = 10 * ACC * std::max( 1.0 , std::abs( v ) );
     cout << inst << ": v* = " << r.v0 << ", then " << r.v1 << " (expected "
	  << v << "), bound " << r.bound << ", status " << r.st1 << endl;
     check( r.st0 == Solver::kOK , inst + ": kOK before the shift" );
     // the primal level master may end the call after an interval with
     // kLowPrecision, its bound a few times the accuracy off the value,
     // whatever the weight: the value and the bound are checked all the same
     check( ( r.st1 == Solver::kOK ) || ( r.st1 == Solver::kLowPrecision ) ,
	    inst + ": kOK or kLowPrecision after the shift" );
     check( std::abs( r.v1 - v ) <= tol , inst + ": the new optimum" );
     check( sgn * ( r.bound - v ) <= tol , inst + ": valid bound" );
     }

 // the changes after a first call stopped early, the function going down
 // and up; 3 is the shift with NothingChanged

 for( unsigned s = seed ; s < seed + 2 ; ++s )
  for( bool concave : { false , true } )
   for( Index j = 0 ; j < 6 ; ++j )
    for( int up : { -1 , 1 } )
     for( int kind : { 0 , 1 , 2 , 3 } ) {
      static const char * const KIND[] = { ", shift" , ", interval" ,
					   ", uneven" , ", nothing changed" };
      const bool intrvl = ( kind == 1 ) || ( kind == 2 );
      const double delta = up * DELTA;
      const double lo = intrvl ? std::min( 8 * up , -2 * up ) : delta;
      const double hi = intrvl ? std::max( 8 * up , -2 * up ) : delta;
      const std::string inst = "seed " + std::to_string( s ) +
			       ( concave ? " max " : " min " ) + STBL[ j ] +
			       KIND[ kind ] + ( up > 0 ? " up" : " down" ) +
			       ", early";

      const auto r = solve( n , m , s , concave , j , delta , lo , hi ,
			    kind == 2 ,
			    kind == 3 ? C05FunctionMod::NothingChanged
				      : C05FunctionMod::AllLinearizationChanged ,
			    true );
      const double v = solve_anew( n , m , s , concave , j , r.d );
      const double tol = 10 * ACC * std::max( 1.0 , std::abs( v ) );
      cout << inst << ": " << r.v1 << " (expected " << v << "), bound "
	   << r.bound << ", status " << r.st1 << endl;
      check( r.st0 == Solver::kStopIter , inst + ": the first call stopped" );
      check( ( r.st1 == Solver::kOK ) || ( r.st1 == Solver::kLowPrecision ) ,
	     inst + ": kOK or kLowPrecision after the change" );
      check( std::abs( r.v1 - v ) <= tol , inst + ": the new optimum" );
      check( ( concave ? -1 : 1 ) * ( r.bound - v ) <= tol ,
	     inst + ": valid bound" );
      }

 if( failed )
  cout << RED( KO ) << "   " << failed << " checks failed" << endl;
 else
  cout << GREEN( ok ) << "   all checks passed" << endl;

 return( failed ? 1 : 0 );
 }

/*--------------------------------------------------------------------------*/
/*----------------------- End File test_fmod_weight.cpp --------------------*/
/*--------------------------------------------------------------------------*/
