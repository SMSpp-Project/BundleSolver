/*--------------------------------------------------------------------------*/
/*-------------------- File test_recovery_master.cpp -----------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Test of the recovery master of BundleSolver [see dblRecMPThr in
 * BundleSolver.h], the Master Problem solved once more without its lower
 * bound rows before compute() returns, whose multipliers give the dual
 * solution.
 *
 * The problem is
 * \f[
 *   \min_x \{ \, \sum_{k = 1}^K \max_{i} \{ a_{ki}^\top x + c_{ki} \} \, :
 *            \, -1 \leq x \leq 1 \, \} \; ,
 * \f]
 * with K components, solved first with no cutoff, which gives the optimal
 * value v*, and then with the cutoff dblLwCutOff a tenth of the accuracy
 * below v* (a valid global lower bound of the dual master, nearly tight as
 * that of a node of a branch-and-bound that is not fathomed) and above it
 * (one that only a point within the accuracy reaches). Each stabilization
 * of the dual master (proximal, level and doubly stabilized) has two
 * BundleSolver in BSPar-recmp.txt, the first with dblRecMPThr 1 (never)
 * and the second with 0 (whenever a bound row has a positive multiplier),
 * whose log says when the recovery master is solved. The two have to give
 * the same status, iterations and value, since the recovery master comes
 * after the last iteration, and the important linearization of each
 * component has to be a convex combination (its coefficients sum to one);
 * the first must never solve the recovery master, the second at least once
 * over all the runs, or the test has not tested anything. The norm of the
 * residual of the combination (its aggregate subgradient out of the normal
 * cone of the box at the solution) is printed for both. Then the cutoff is
 * removed, the constant of the first piece of each component is raised,
 * and compute() is called again: the reoptimization after the recovery
 * master has to give the status and the value (up to the accuracy) of the
 * one without it.
 *
 *       ./recovery_master_test [seed K n m]
 *       seed: pseudo-random generator seed of the first instance [0]
 *       K:    number of components [4]
 *       n:    number of variables [10]
 *       m:    number of pieces of each component [20]
 *
 * Three instances are solved, from seed on.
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
#include <sstream>
#include <string>
#include <vector>

#include "AbstractBlock.h"

#include "BlockSolverConfig.h"

#include "ColVariable.h"

#include "FRealObjective.h"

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

const double BND = 1e+6;     ///< bound of each polyhedral component
const double ACC = 1e-6;     ///< dblRelAcc of BSCfg-cut.txt
const double SUM = 1e-6;     ///< tolerance on the sum of the coefficients

static const char * const STBL[] = { "proximal" , "level" , "doubly" };

static int failed = 0;

/*--------------------------------------------------------------------------*/

static void check( bool ok , const std::string & what )
{
 cout << ( ok ? GREEN( ok ) : RED( KO ) ) << "   " << what << endl;
 if( ! ok )
  ++failed;
 }

/*--------------------------------------------------------------------------*/

/// an instance: K components of m pieces each on n variables

static AbstractBlock * make_block( Index K , Index n , Index m ,
                                   unsigned seed ,
                                   std::vector< PolyhedralFunction * > & h ,
                                   std::vector< ColVariable > * & x )
{
 std::mt19937 rg( seed );
 std::uniform_real_distribution<> dis( -1.0 , 1.0 );

 auto root = new AbstractBlock();

 x = new std::vector< ColVariable >( n );
 root->add_static_variable( *x , "x" );

 auto box = new std::vector< BoxConstraint >( n );
 for( Index i = 0 ; i < n ; ++i ) {
  ( *box )[ i ].set_variable( &(*x)[ i ] );
  ( *box )[ i ].set_lhs( -1 );
  ( *box )[ i ].set_rhs( 1 );
  }
 root->add_static_constraint( *box , "box" );

 h.clear();
 for( Index k = 0 ; k < K ; ++k ) {
  MultiVector A( m , RealVector( n ) );
  for( auto & Ai : A )
   for( auto & aij : Ai )
    aij = 10 * dis( rg );
  RealVector c( m );
  for( auto & ci : c )
   ci = 10 * dis( rg );

  PolyhedralFunction::VarVector vars( n );
  for( Index i = 0 ; i < n ; ++i )
   vars[ i ] = &(*x)[ i ];

  auto sub = new AbstractBlock( root );
  auto PF = new PolyhedralFunction( std::move( vars ) , std::move( A ) ,
                                    std::move( c ) , - BND , true );
  auto obj = new FRealObjective( sub , PF );
  obj->set_sense( Objective::eMin , eNoMod );
  sub->set_objective( obj , eNoMod );
  root->add_nested_Block( sub );
  h.push_back( PF );
  }

 return( root );
 }

/*--------------------------------------------------------------------------*/

/// what a run gives

struct Run {
 int status;        ///< the return value of compute()
 double value;      ///< the value of the solution
 long iters;        ///< the number of iterations
 double sum_min;    ///< smallest sum of the coefficients of a component
 double sum_max;    ///< largest sum of the coefficients of a component
 double residual;   ///< norm of the residual of the combination
 bool recovered;    ///< whether the log says the recovery master was solved
 int status2;       ///< the return value of compute() after the change
 double value2;     ///< the value of the solution after the change
 long iters2;       ///< the number of iterations after the change
 };

/*--------------------------------------------------------------------------*/

/// a run of the j-th BundleSolver of BSPar-recmp.txt on a fresh instance,
/// with dblLwCutOff set to cut

static Run solve( Index K , Index n , Index m , unsigned seed , Index j ,
                  double cut )
{
 std::vector< PolyhedralFunction * > h;
 std::vector< ColVariable > * x = nullptr;
 auto root = make_block( K , n , m , seed , h , x );
 auto bsc = dynamic_cast< BlockSolverConfig * >(
                           Configuration::deserialize( "BSPar-recmp.txt" ) );
 if( ! bsc ) {
  cerr << "Error: BSPar-recmp.txt does not hold a BlockSolverConfig" << endl;
  exit( 1 );
  }
 bsc->apply( root );

 auto slvr = dynamic_cast< BundleSolver * >(
             *std::next( root->get_registered_solvers().begin() , j ) );
 slvr->set_par( Solver::dblLwCutOff , cut );
 std::ostringstream log;
 slvr->set_log( & log );

 Run r;
 r.status = slvr->compute( false );
 r.value = slvr->get_var_value();
 r.iters = slvr->get_elapsed_iterations();
 r.sum_min = r.sum_max = std::nan( "" );
 r.residual = std::nan( "" );
 r.recovered = ( log.str().find( "Recovery master" ) != std::string::npos );

 if( slvr->has_dual_solution() ) {
  slvr->get_var_solution();
  slvr->get_dual_solution();

  // the aggregate subgradient w of the combinations, and their sums
  std::vector< double > w( n , 0 );
  std::vector< double > g( n );
  r.sum_min = Inf< double >();
  r.sum_max = - Inf< double >();
  for( auto PF : h ) {
   double sum = 0;
   for( const auto & [ name , coeff ] :
                          PF->get_important_linearization_coefficients() ) {
    PF->get_linearization_coefficients( g.data() ,
                                        Block::INFRange , name );
    for( Index i = 0 ; i < n ; ++i )
     w[ i ] += coeff * g[ i ];
    sum += coeff;
    }
   r.sum_min = std::min( r.sum_min , sum );
   r.sum_max = std::max( r.sum_max , sum );
   }

  // the part of w out of the normal cone of the box at the solution
  double nrm = 0;
  for( Index i = 0 ; i < n ; ++i ) {
   const double xi = ( *x )[ i ].get_value();
   double ri = w[ i ];
   if( xi <= -1 + 1e-9 )
    ri = std::min( ri , 0.0 );
   else
    if( xi >= 1 - 1e-9 )
     ri = std::max( ri , 0.0 );
   nrm += ri * ri;
   }
  r.residual = std::sqrt( nrm );
  }

 // the reoptimization: the cutoff away and the constant of the first piece
 // of each component up by 5, a change of the master told to the Solver by
 // a Modification, and compute() again
 slvr->set_par( Solver::dblLwCutOff , - Inf< double >() );
 for( auto PF : h )
  PF->modify_constant( 0 , PF->get_b()[ 0 ] + 5 );
 r.status2 = slvr->compute( false );
 r.value2 = slvr->get_var_value();
 r.iters2 = slvr->get_elapsed_iterations();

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
 Index K = 4;
 Index n = 10;
 Index m = 20;
 if( argc > 1 )
  seed = std::stoul( argv[ 1 ] );
 if( argc > 2 )
  K = std::stoul( argv[ 2 ] );
 if( argc > 3 )
  n = std::stoul( argv[ 3 ] );
 if( argc > 4 )
  m = std::stoul( argv[ 4 ] );

 cout << std::setprecision( 10 );

 bool exercised = false;

 for( unsigned s = seed ; s < seed + 3 ; ++s )
  for( Index j = 0 ; j < 3 ; ++j ) {
   const std::string inst = "seed " + std::to_string( s ) + " " + STBL[ j ];

   const auto r0 = solve( K , n , m , s , 2 * j , - Inf< double >() );
   const double v = r0.value;
   check( r0.status == Solver::kOK , inst + ": kOK with no cutoff" );

   // a tenth of the accuracy below v*, a valid bound, and above it, a
   // cutoff that only a point within the accuracy of v* reaches
   for( const double sgn : { -1.0 , 1.0 } ) {
    const double cut = v + sgn * ACC * std::max( 1.0 , std::abs( v ) ) / 10;
    const std::string ic = inst + ( sgn < 0 ? ", cutoff below v*"
                                            : ", cutoff above v*" );
    const auto r1 = solve( K , n , m , s , 2 * j , cut );
    const auto r2 = solve( K , n , m , s , 2 * j + 1 , cut );
    for( const auto & [ r , what ] :
              { std::make_pair( r1 , "never" ) , std::make_pair( r2 , "0" ) } )
     cout << ic << ", dblRecMPThr " << what << ": "
          << status_name( r.status ) << ", " << r.iters << " iterations, "
          << "value " << r.value << ", sums in [ " << r.sum_min << " , "
          << r.sum_max << " ], residual " << r.residual
          << ( r.recovered ? ", recovery master" : "" ) << "; changed: "
          << status_name( r.status2 ) << ", " << r.iters2
          << " iterations, value " << r.value2 << endl;

    check( ( r1.status == r2.status ) && ( r1.iters == r2.iters ) &&
           ( r1.value == r2.value ) ,
           ic + ": same run with and without the recovery master" );
    check( std::isnan( r2.sum_min ) ? std::isnan( r1.sum_min )
           : ( std::abs( r2.sum_min - 1 ) <= SUM ) &&
             ( std::abs( r2.sum_max - 1 ) <= SUM ) ,
           ic + ": convex combinations with the recovery master" );
    check( ( r1.status2 == r2.status2 ) &&
           ( std::abs( r1.value2 - r2.value2 ) <=
             ACC * std::max( 1.0 , std::abs( r1.value2 ) ) ) ,
           ic + ": same reoptimization with and without the recovery "
           "master" );
    check( ! r1.recovered , ic + ": no recovery master with 1" );
    if( r2.recovered )
     exercised = true;
    }
   }

 check( exercised , "the recovery master solved in a run" );

 if( failed )
  cout << RED( KO ) << "   " << failed << " checks failed" << endl;
 else
  cout << GREEN( ok ) << "   all checks passed" << endl;

 return( failed ? 1 : 0 );
 }

/*--------------------------------------------------------------------------*/
/*------------------ End File test_recovery_master.cpp ---------------------*/
/*--------------------------------------------------------------------------*/
