/*--------------------------------------------------------------------------*/
/*--------------------- File test_value_estimate.cpp -----------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Test of the estimate of the value [see set_value_estimate() in
 * ThinComputeInterface.h] in BundleSolver, as the Solver that is given one
 * and as the one that gives one to its components [see SetupFiEstimate()].
 *
 * The problem is
 * \f[
 *   \min_x \{ \, b^\top x + \max_{i} \{ a_i^\top x + c_i \} \, : \,
 *            -1 \leq x \leq 1 \, \} \; ,
 * \f]
 * and its concave mirror, the maximum of the opposite function, whose value
 * is the opposite one, as in test_cutoff.cpp. Each instance is solved by
 * each BundleSolver of BSPar-estimate.txt, one for each stabilization of the
 * dual and of the primal master, on a fresh copy of the instance:
 *
 * - with no estimate, which gives the optimal value v*;
 *
 * - with a valid estimate, whose end below the function minimized (the
 *   lower one for the minimization, the upper one for the maximization) is
 *   v* less a gap: the result has to be kOK and v*, and the bound the solver
 *   reports (get_lb() for the minimization, get_ub() for the maximization)
 *   valid and at least as good as the estimate;
 *
 * - with a wrong estimate, whose end is v* plus a gap: the solver takes it
 *   as a global bound, as it does with that of the Block, so that it has to
 *   report it as its bound without failing, which shows that it uses it;
 *
 * - with a valid estimate within the accuracy of v*, which the solver may
 *   stop on.
 *
 * After each of these a second compute() with no estimate has to give kOK,
 * v* and a valid bound, i.e., what the estimate brought is gone and the
 * bounds proved with it hold: after the valid estimate a gap below v*, the
 * bound has to be at least that of the first call, the solver having
 * proved it; after the wrong estimate, a second call that still had it
 * would report it as its bound, so that the second call also shows that no
 * estimate is left pending after a compute().
 *
 * The same is done with the true global bound of the Block [see
 * set_valid_lower_bound() in AbstractBlock.h] in place of the estimate, the
 * bound being the only thing that changes between a compute() and the next
 * one, which no Modification tells: v* plus a gap, which the solver has to
 * report as its bound, then v* less a gap, with which it has to give v* and
 * a valid bound at least as good, then again the first and then none.
 *
 * The component is a PolyhedralFunction that records the estimates it is
 * given: at least one, each of them before a compute(), valid for the value
 * that compute() gives (the lower end at most that value for the convex
 * component, the upper end at least that for the concave one) and with the
 * other end infinite.
 *
 *       ./value_estimate_test [seed n m]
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

#define RED( x )   "\x1B[31m" #x "\033[0m"
#define GREEN( x ) "\x1B[32m" #x "\033[0m"

const double BND = 1e+6;     ///< bound of the polyhedral component
const double ACC = 1e-6;     ///< dblRelAcc of BSCfg-cut.txt
const double GAP = 1e-2;     ///< relative gap of the estimates off v*

static const char * const STBL[] = { "proximal" , "level" , "doubly" ,
                                     "primal proximal" , "primal level" ,
                                     "primal doubly" };

static const char * const FN = "BSPar-estimate.txt";

static int failed = 0;

/*--------------------------------------------------------------------------*/

static void check( bool ok , const std::string & what )
{
 cout << ( ok ? GREEN( ok ) : RED( KO ) ) << "   " << what << endl;
 if( ! ok )
  ++failed;
 }

/*--------------------------------------------------------------------------*/

/// a PolyhedralFunction that checks the estimates it is given

class EstimatePF : public PolyhedralFunction {
 public:
 using PolyhedralFunction::PolyhedralFunction;

 void set_value_estimate( double lo , double up ) override {
  f_lo = lo;
  f_up = up;
  f_pending = true;
  ++f_given;
  }

 int compute( bool changedvars = true ) override {
  const int st = PolyhedralFunction::compute( changedvars );
  if( f_pending ) {
   const double v = get_value();
   const double tol = 10 * ACC * std::max( 1.0 , std::abs( v ) );
   const bool ok = is_convex() ? ( ( f_lo <= v + tol ) &&
                                   ( f_up == Inf< double >() ) )
                               : ( ( f_up >= v - tol ) &&
                                   ( f_lo == - Inf< double >() ) );
   if( ! ok )
    ++f_wrong;
   f_pending = false;
   }
  return( st );
  }

 long f_given = 0;   ///< the estimates given
 long f_wrong = 0;   ///< those not valid for the value then computed

 private:
 double f_lo = - Inf< double >();
 double f_up = Inf< double >();
 bool f_pending = false;
 };

/*--------------------------------------------------------------------------*/

/// an instance: n variables, m pieces, the minimization of the convex
/// function or the maximization of the opposite, concave, one; pf is its
/// component

static AbstractBlock * make_block( Index n , Index m , unsigned seed ,
                                   bool concave , EstimatePF * & pf )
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

 auto root = new AbstractBlock();

 auto x = new std::vector< ColVariable >( n );
 root->add_static_variable( *x , "x" );

 auto box = new std::vector< BoxConstraint >( n );
 for( Index i = 0 ; i < n ; ++i ) {
  ( *box )[ i ].set_variable( &(*x)[ i ] );
  ( *box )[ i ].set_lhs( -1 );
  ( *box )[ i ].set_rhs( 1 );
  }
 root->add_static_constraint( *box , "box" );

 LinearFunction::v_coeff_pair pairs( n );
 for( Index i = 0 ; i < n ; ++i )
  pairs[ i ] = std::make_pair( &(*x)[ i ] , b[ i ] );
 auto obj0 = new FRealObjective( root ,
                                 new LinearFunction( std::move( pairs ) ) );
 obj0->set_sense( concave ? Objective::eMax : Objective::eMin , eNoMod );
 root->set_objective( obj0 , eNoMod );

 auto sub = new AbstractBlock( root );
 PolyhedralFunction::VarVector vars( n );
 for( Index i = 0 ; i < n ; ++i )
  vars[ i ] = &(*x)[ i ];

 pf = new EstimatePF( std::move( vars ) , std::move( A ) , std::move( c ) ,
                      concave ? BND : - BND , ! concave );
 auto objs = new FRealObjective( sub , pf );
 objs->set_sense( concave ? Objective::eMax : Objective::eMin , eNoMod );
 sub->set_objective( objs , eNoMod );
 root->add_nested_Block( sub );

 return( root );
 }

/*--------------------------------------------------------------------------*/

/// what a run gives

struct Run {
 int status;     ///< the return value of compute()
 double value;   ///< the value of the solution
 double bound;   ///< the bound: get_lb() if min, get_ub() if max
 long given;     ///< the estimates given to the component
 long wrong;     ///< those not valid
 };

/*--------------------------------------------------------------------------*/

/// the run of a BundleSolver

static Run run( BundleSolver * slvr , EstimatePF * pf , bool concave )
{
 const long given = pf->f_given;
 const long wrong = pf->f_wrong;
 Run r;
 r.status = slvr->compute( false );
 r.value = slvr->get_var_value();
 r.bound = concave ? slvr->get_ub() : slvr->get_lb();
 r.given = pf->f_given - given;
 r.wrong = pf->f_wrong - wrong;
 return( r );
 }

/*--------------------------------------------------------------------------*/

/// runs of the j-th BundleSolver of BSPar-estimate.txt on a fresh
/// instance, the first with the estimate whose end below the function
/// minimized is est (none if infinite), the second, if twice, with none;
/// or, if bnds is not empty, one run for each of its elements, which is the
/// true global bound of the Block (none if infinite)

static std::vector< Run > solve( Index n , Index m , unsigned seed ,
                                 bool concave , Index j , double est ,
                                 bool twice = false ,
                                 const std::vector< double > & bnds = {} )
{
 EstimatePF * pf = nullptr;
 auto root = make_block( n , m , seed , concave , pf );
 auto bsc = dynamic_cast< BlockSolverConfig * >(
                                          Configuration::deserialize( FN ) );
 if( ! bsc ) {
  cerr << "Error: " << FN << " does not hold a BlockSolverConfig" << endl;
  exit( 1 );
  }
 bsc->apply( root );

 auto slvr = dynamic_cast< BundleSolver * >(
             *std::next( root->get_registered_solvers().begin() , j ) );
 if( std::isfinite( est ) ) {
  if( concave )
   slvr->set_value_estimate( - Inf< double >() , est );
  else
   slvr->set_value_estimate( est , Inf< double >() );
  }

 std::vector< Run > r;
 if( bnds.empty() )
  for( int k = 0 ; k < ( twice ? 2 : 1 ) ; ++k )
   r.push_back( run( slvr , pf , concave ) );
 else
  for( const auto bnd : bnds ) {
   if( concave )
    root->set_valid_upper_bound( bnd );
   else
    root->set_valid_lower_bound( bnd );
   r.push_back( run( slvr , pf , concave ) );
   }

 bsc->clear();
 bsc->apply( root );
 delete bsc;
 delete root;
 return( r );
 }

/*--------------------------------------------------------------------------*/

static std::string status_name( int s )
{
 switch( s ) {
  case( Solver::kOK ):           return( "kOK" );
  case( Solver::kCutOff ):       return( "kCutOff" );
  case( Solver::kLowPrecision ): return( "kLowPrecision" );
  case( Solver::kStopIter ):     return( "kStopIter" );
  default:                       return( std::to_string( s ) );
  }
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
   for( Index j = 0 ; j < 6 ; ++j ) {
    // in the minimization the solver does, the end of the estimate below
    // the function is a lower bound: "valid" is below v*, "wrong" above
    const double sgn = concave ? -1 : 1;
    const std::string inst = "seed " + std::to_string( s ) +
                             ( concave ? " max " : " min " ) + STBL[ j ];

    const auto r0 = solve( n , m , s , concave , j , Inf< double >() )[ 0 ];
    const double v = r0.value;
    const double tol = 10 * ACC * std::max( 1.0 , std::abs( v ) );
    const double gap = GAP * std::max( 1.0 , std::abs( v ) );
    cout << inst << ": v* = " << v << ", " << status_name( r0.status )
         << ", " << r0.given << " estimates to the component" << endl;
    check( r0.status == Solver::kOK , inst + ": kOK with no estimate" );
    check( r0.given > 0 , inst + ": estimates to the component" );
    check( r0.wrong == 0 , inst + ": the estimates to the component are "
           "valid" );

    // a bound is valid if it is not beyond v* (by more than the accuracy)
    auto valid = [ & ]( const Run & r ) {
     return( sgn * ( r.bound - v ) <= tol );
     };

    // the second call, with no estimate: v* and a valid bound
    auto then = [ & ]( const Run & r , const std::string & what ) {
     cout << "  then none: " << status_name( r.status ) << ", value "
          << r.value << ", bound " << r.bound << endl;
     check( r.status == Solver::kOK , inst + ": kOK, none after " + what );
     check( std::abs( r.value - v ) <= tol ,
            inst + ": v*, none after " + what );
     check( valid( r ) , inst + ": valid bound, none after " + what );
     };

    // a valid estimate: the same answer, and a bound at least as good,
    // which the second call keeps
    const double lo = v - sgn * gap;
    const auto r1s = solve( n , m , s , concave , j , lo , true );
    const auto & r1 = r1s[ 0 ];
    cout << "  valid estimate: " << status_name( r1.status ) << ", value "
         << r1.value << ", bound " << r1.bound << endl;
    check( r1.status == Solver::kOK , inst + ": kOK, valid estimate" );
    check( std::abs( r1.value - v ) <= tol , inst + ": v*, valid estimate" );
    check( valid( r1 ) && ( sgn * ( r1.bound - lo ) >= - tol ) ,
           inst + ": valid bound, at least the estimate" );
    check( r1.wrong == 0 , inst + ": the estimates to the component are "
           "valid, valid estimate" );
    then( r1s[ 1 ] , "a valid estimate" );
    check( sgn * ( r1s[ 1 ].bound - r1.bound ) >= - tol ,
           inst + ": the bound proved is kept, none after a valid "
           "estimate" );

    // a wrong estimate is taken as the bound
    const double hi = v + sgn * gap;
    const auto r2s = solve( n , m , s , concave , j , hi , true );
    const auto & r2 = r2s[ 0 ];
    cout << "  wrong estimate: " << status_name( r2.status ) << ", value "
         << r2.value << ", bound " << r2.bound << endl;
    check( ( r2.status >= Solver::kOK ) && ( r2.status < Solver::kError ) ,
           inst + ": no error, wrong estimate" );
    check( sgn * ( r2.bound - hi ) >= - tol ,
           inst + ": the wrong estimate is the bound" );
    then( r2s[ 1 ] , "a wrong estimate" );

    // a valid estimate within the accuracy of v*
    const double at = v - sgn * ACC * std::max( 1.0 , std::abs( v ) ) / 10;
    const auto r3s = solve( n , m , s , concave , j , at , true );
    cout << "  estimate at v*: " << status_name( r3s[ 0 ].status )
         << ", value " << r3s[ 0 ].value << ", bound " << r3s[ 0 ].bound
         << endl;
    check( r3s[ 0 ].status == Solver::kOK , inst + ": kOK, estimate at v*" );
    check( std::abs( r3s[ 0 ].value - v ) <= tol ,
           inst + ": v*, estimate at v*" );
    then( r3s[ 1 ] , "an estimate at v*" );

    // the bound of the Block alone changes: too tight, valid, too tight
    // again, none
    const auto rb = solve( n , m , s , concave , j , Inf< double >() ,
                           false , { hi , lo , hi ,
                                     - sgn * Inf< double >() } );
    for( Index k = 0 ; k < 4 ; k += 2 ) {
     cout << "  wrong bound of the Block: " << status_name( rb[ k ].status )
          << ", bound " << rb[ k ].bound << endl;
     check( ( rb[ k ].status >= Solver::kOK ) &&
            ( rb[ k ].status < Solver::kError ) ,
            inst + ": no error, wrong bound of the Block" );
     check( sgn * ( rb[ k ].bound - hi ) >= - tol ,
            inst + ": the wrong bound of the Block is the bound" );
     }
    then( rb[ 1 ] , "a wrong bound of the Block, now valid" );
    check( sgn * ( rb[ 1 ].bound - lo ) >= - tol ,
           inst + ": bound at least that of the Block" );
    then( rb[ 3 ] , "a wrong bound of the Block" );
    }

 if( failed )
  cout << RED( KO ) << "   " << failed << " checks failed" << endl;
 else
  cout << GREEN( ok ) << "   all checks passed" << endl;

 return( failed ? 1 : 0 );
 }

/*--------------------------------------------------------------------------*/
/*---------------------- End File test_value_estimate.cpp ------------------*/
/*--------------------------------------------------------------------------*/
