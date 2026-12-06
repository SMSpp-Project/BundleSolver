/*--------------------------------------------------------------------------*/
/*----------------------- File test_metric_e2e.cpp -------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * End-to-end test of the diagonal metric of the stabilizing term of the
 * bundle [see BundleSolver::set_metric()].
 *
 * The problem is
 * \f[
 *   \min_x \; f( x ) = \max_i \{ a_i^\top x + c_i \} \; ,
 * \f]
 * with random rows plus the rows \f$ \pm K e_j \f$, which make f coercive.
 * Each BundleSolver of the files given on the command line solves it twice:
 * with the metric w, i.e., the stabilizing term
 * \f$ ( 1 / 2t ) \sum_j d_j^2 / w_j \f$, and with the Euclidean term on
 * \f$ g( y ) = f( S y ) \f$, \f$ S = diag( \sqrt{ w } ) \f$, which is the
 * same method in the variables \f$ y = S^{-1} x \f$. The two have the same
 * minimum, and in exact arithmetic the same iterates; each value is
 * compared with the first one, and the number of iterations is printed.
 * The weights are drawn between 0.01 and 100 on a logarithmic scale, so
 * that the metric changes the method a lot; also, the metric is changed
 * between two calls of compute(), the bundle kept, and the second call,
 * which starts from where the first one stopped, has to keep the minimum.
 * A Solver whose metric is updated at the serious steps [see
 * BundleSolver::intMetricUpd] has to reach the same minimum.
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
#include <iostream>
#include <random>

#include "AbstractBlock.h"

#include "BlockSolverConfig.h"

#include "ColVariable.h"

#include "FRealObjective.h"

#include "LinearFunction.h"

#include "PolyhedralFunction.h"

#include "BundleSolver.h"

/*--------------------------------------------------------------------------*/
/*-------------------------------- USING -----------------------------------*/
/*--------------------------------------------------------------------------*/

using namespace std;
using namespace SMSpp_di_unipi_it;

using Index = Block::Index;
using MultiVector = PolyhedralFunction::MultiVector;
using RealVector = PolyhedralFunction::RealVector;

#define RED( x )   "\x1B[31m" #x "\033[0m"
#define GREEN( x ) "\x1B[32m" #x "\033[0m"

const double BND = 1e+6;   ///< global lower bound of the function
const double KCO = 100;    ///< the rows that make f coercive

static int failed = 0;

/*--------------------------------------------------------------------------*/

static void check_close( double got , double expected , double tol ,
                         const std::string & what )
{
 const bool ok = std::abs( got - expected ) <=
                 tol * std::max( 1.0 , std::abs( expected ) );
 cout << ( ok ? GREEN( ok ) : RED( KO ) ) << "   " << what
      << ": " << got << " against " << expected << endl;
 if( ! ok )
  ++failed;
 }

/*--------------------------------------------------------------------------*/
/// the instance: the rows a_i and the constants c_i, then the weights

static MultiVector A;
static RealVector c;
static std::vector< double > w;

static void make_instance( Index n , Index m , unsigned seed )
{
 std::mt19937 rg( seed );
 std::uniform_real_distribution<> dis( -1.0 , 1.0 );

 A.clear();
 c.clear();
 for( Index i = 0 ; i < m ; ++i ) {
  RealVector Ai( n );
  for( auto & aij : Ai )
   aij = 10 * dis( rg );
  A.push_back( std::move( Ai ) );
  c.push_back( 10 * dis( rg ) );
  }
 // the rows K x_j - K and - K x_j - K: f grows as K | x_j | far away
 for( Index j = 0 ; j < n ; ++j )
  for( const double sg : { 1.0 , -1.0 } ) {
   RealVector Ai( n , 0.0 );
   Ai[ j ] = sg * KCO;
   A.push_back( std::move( Ai ) );
   c.push_back( - KCO );
   }

 w.resize( n );
 for( auto & wj : w )
  wj = std::pow( 10.0 , 2 * dis( rg ) );
 }

/*--------------------------------------------------------------------------*/
/// the Objective of the root, of minimum and with no linear part, so that
/// get_var_value() of the Solver is the value of f at the solution

static void set_root_objective( AbstractBlock * root ,
                                std::vector< ColVariable > & x )
{
 LinearFunction::v_coeff_pair pairs( x.size() );
 for( Index i = 0 ; i < x.size() ; ++i )
  pairs[ i ] = std::make_pair( & x[ i ] , 0.0 );
 auto obj0 = new FRealObjective( root ,
                                 new LinearFunction( std::move( pairs ) ) );
 obj0->set_sense( Objective::eMin , eNoMod );
 root->set_objective( obj0 , eNoMod );
 }

/*--------------------------------------------------------------------------*/
/// solves the problem with each Solver of @p bsc_fn: with the metric w on
/// f if @p metric, with the Euclidean term on g( y ) = f( S y ) otherwise;
/// returns the values, and the iterations in @p iters

static std::vector< double > solve( Index n , bool metric ,
                                    const char * bsc_fn ,
                                    std::vector< long > & iters )
{
 auto root = new AbstractBlock();

 auto x = new std::vector< ColVariable >( n );
 for( auto & xi : *x )
  xi.is_unitary( false , eNoMod );
 root->add_static_variable( *x , "x" );
 set_root_objective( root , *x );

 // the rows times S on g, as they are on f
 MultiVector As( A );
 if( ! metric )
  for( auto & Ai : As )
   for( Index j = 0 ; j < n ; ++j )
    Ai[ j ] *= std::sqrt( w[ j ] );

 auto sub = new AbstractBlock( root );
 PolyhedralFunction::VarVector vars( n );
 for( Index i = 0 ; i < n ; ++i )
  vars[ i ] = &(*x)[ i ];
 auto PF = new PolyhedralFunction( std::move( vars ) , std::move( As ) ,
                                   RealVector( c ) , - BND );
 auto objs = new FRealObjective( sub , PF );
 objs->set_sense( Objective::eMin , eNoMod );
 sub->set_objective( objs , eNoMod );
 root->add_nested_Block( sub );

 auto bsc = dynamic_cast< BlockSolverConfig * >(
                                      Configuration::deserialize( bsc_fn ) );
 if( ! bsc ) {
  cerr << "Error: " << bsc_fn << " does not hold a BlockSolverConfig"
       << endl;
  exit( 1 );
  }
 bsc->apply( root );

 std::vector< double > values;
 iters.clear();
 for( auto slvr : root->get_registered_solvers() ) {
  auto bs = dynamic_cast< BundleSolver * >( slvr );
  if( metric && bs )
   bs->set_metric( w );
  slvr->compute( false );
  values.push_back( slvr->get_var_value() );
  iters.push_back( slvr->get_elapsed_iterations() );
  }

 bsc->clear();
 bsc->apply( root );
 delete bsc;
 delete root;
 return( values );
 }

/*--------------------------------------------------------------------------*/
/// solves f with the metric w, then gives the Solver the Euclidean term,
/// keeping the bundle, and calls compute() again, which starts from where
/// the first call stopped; returns the values of the second call, which
/// must be the minimum as well

static std::vector< double > solve_change( Index n , const char * bsc_fn )
{
 auto root = new AbstractBlock();

 auto x = new std::vector< ColVariable >( n );
 for( auto & xi : *x )
  xi.is_unitary( false , eNoMod );
 root->add_static_variable( *x , "x" );
 set_root_objective( root , *x );

 auto sub = new AbstractBlock( root );
 PolyhedralFunction::VarVector vars( n );
 for( Index i = 0 ; i < n ; ++i )
  vars[ i ] = &(*x)[ i ];
 auto PF = new PolyhedralFunction( std::move( vars ) , MultiVector( A ) ,
                                   RealVector( c ) , - BND );
 auto objs = new FRealObjective( sub , PF );
 objs->set_sense( Objective::eMin , eNoMod );
 sub->set_objective( objs , eNoMod );
 root->add_nested_Block( sub );

 auto bsc = dynamic_cast< BlockSolverConfig * >(
                                      Configuration::deserialize( bsc_fn ) );
 bsc->apply( root );

 std::vector< double > values;
 for( auto slvr : root->get_registered_solvers() ) {
  auto bs = dynamic_cast< BundleSolver * >( slvr );
  if( ! bs )
   continue;
  bs->set_metric( w );
  bs->compute( false );
  bs->set_metric( {} );  // the Euclidean term, the bundle kept
  bs->compute( false );
  values.push_back( bs->get_var_value() );
  }

 bsc->clear();
 bsc->apply( root );
 delete bsc;
 delete root;
 return( values );
 }

/*--------------------------------------------------------------------------*/
/*-------------------------------- main() ----------------------------------*/
/*--------------------------------------------------------------------------*/

int main( int argc , char ** argv )
{
 if( argc < 2 ) {
  cerr << "usage: " << argv[ 0 ] << " BSPar.txt [ BSPar.txt ... ]" << endl;
  return( 1 );
  }

 for( unsigned seed : { 1u , 2u , 3u } ) {
  const Index n = 6;
  const Index m = 12;
  make_instance( n , m , seed );
  cout << "seed " << seed << ", " << n << " variables, " << m + 2 * n
       << " pieces" << endl;

  double ref = std::nan( "" );
  for( int f = 1 ; f < argc ; ++f ) {
   std::vector< long > itw , ite;
   const auto vw = solve( n , true , argv[ f ] , itw );
   const auto ve = solve( n , false , argv[ f ] , ite );
   for( Index s = 0 ; s < vw.size() ; ++s ) {
    if( std::isnan( ref ) )
     ref = ve[ s ];
    const std::string who = std::string( argv[ f ] ) + ", Solver " +
                            std::to_string( s + 1 );
    check_close( vw[ s ] , ref , 1e-6 , who + ", metric w on f (" +
                 std::to_string( itw[ s ] ) + " iterations)" );
    check_close( ve[ s ] , ref , 1e-6 , who + ", Euclidean on f( S y ) (" +
                 std::to_string( ite[ s ] ) + " iterations)" );
    }

   // the metric changed between two calls, the bundle kept
   const auto vc = solve_change( n , argv[ f ] );
   for( Index s = 0 ; s < vc.size() ; ++s )
    check_close( vc[ s ] , ref , 1e-6 , std::string( argv[ f ] ) +
                 ", Solver " + std::to_string( s + 1 ) +
                 ", metric changed between two calls" );
   }
  }

 cout << ( failed ? RED( Shit happened!! ) : GREEN( All tests passed!! ) )
      << endl;

 return( failed ? 1 : 0 );

 }  // end( main )

/*--------------------------------------------------------------------------*/
/*--------------------- End File test_metric_e2e.cpp -----------------------*/
/*--------------------------------------------------------------------------*/
