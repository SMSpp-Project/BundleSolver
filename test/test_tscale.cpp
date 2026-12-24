/*--------------------------------------------------------------------------*/
/*------------------------ File test_tscale.cpp ----------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Test of the relative parameters of t of BundleSolver [see intTScale].
 *
 * The problem is
 * \f[
 *   \min_x \; a \, f( x / b ) \; , \quad
 *   f( y ) = \max_i \{ g_i y + c_i \} \; ,
 * \f]
 * with m random pieces in n free variables plus the pieces \f$\pm 10
 * e_j\f$, which make f bounded below, from the starting point \f$x = b
 * \mathbf{1}\f$, for a few values of the scale \f$a\f$ of the function and
 * \f$b\f$ of the variables. Each BundleSolver of BSPar-tscale.txt solves
 * every scaled instance: with absolute parameters of t the iterations
 * change with the scale, with relative ones the method is the same up to
 * the rounding, and it has to give the same iterations (within a few) and
 * the optimal value times a.
 *
 * The parameters are
 *
 *       seed: seed of the random generator [0]
 *       n:    number of variables [10]
 *       m:    number of random pieces of the max [40]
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

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <iterator>
#include <random>
#include <string>
#include <utility>
#include <vector>

#include "AbstractBlock.h"

#include "BlockSolverConfig.h"

#include "ColVariable.h"

#include "FRealObjective.h"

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

const double BND = 1e+6;     ///< lower bound of f, times a
const double ACC = 1e-5;     ///< relative error allowed on the value
const long DIT = 3;          ///< iterations by which the scales may differ

/// the solvers of BSPar-tscale.txt, and whether they are scale free
static const char * const ARM[] = { "absolute" , "relative" ,
                                    "relative, t* of the steps" };
static const bool FREE[] = { false , true , true };

/// the scales ( a , b ) of the function and of the variables
static const std::vector< std::pair< double , double > > SCALE = {
 { 1 , 1 } , { 1e-3 , 1 } , { 1e+3 , 1 } , { 1 , 1e-2 } , { 1 , 1e+2 } ,
 { 1e+3 , 1e-2 } };

static int failed = 0;

/*--------------------------------------------------------------------------*/

static void check( bool ok , const std::string & what )
{
 cout << ( ok ? GREEN( ok ) : RED( KO ) ) << "   " << what << endl;
 if( ! ok )
  ++failed;
 }

/*--------------------------------------------------------------------------*/

/// the instance of the scales a and b

static AbstractBlock * make_block( Index n , Index m , unsigned seed ,
                                   double a , double b )
{
 std::mt19937 rg( seed );
 std::uniform_real_distribution<> dis( -1.0 , 1.0 );

 MultiVector A( m + 2 * n , RealVector( n , 0 ) );
 RealVector c( m + 2 * n , 0 );
 for( Index i = 0 ; i < m ; ++i ) {
  for( auto & aij : A[ i ] )
   aij = dis( rg );
  c[ i ] = 1e+4 + 1e+3 * dis( rg );
  }
 for( Index j = 0 ; j < n ; ++j ) {
  A[ m + 2 * j ][ j ] = 10;
  A[ m + 2 * j + 1 ][ j ] = -10;
  c[ m + 2 * j ] = c[ m + 2 * j + 1 ] = 1e+4;
  }

 // a f( x / b )
 for( auto & Ai : A )
  for( auto & aij : Ai )
   aij *= a / b;
 for( auto & ci : c )
  ci *= a;

 auto root = new AbstractBlock();
 auto x = new std::vector< ColVariable >( n );
 for( auto & xi : *x ) {
  xi.is_positive( false , eNoMod );
  xi.is_unitary( false , eNoMod );
  xi.set_value( b );
  }
 root->add_static_variable( *x , "x" );

 auto sub = new AbstractBlock( root );
 PolyhedralFunction::VarVector vars( n );
 for( Index i = 0 ; i < n ; ++i )
  vars[ i ] = &(*x)[ i ];

 auto PF = new PolyhedralFunction( std::move( vars ) , std::move( A ) ,
                                   std::move( c ) , - a * BND , true );
 auto objs = new FRealObjective( sub , PF );
 objs->set_sense( Objective::eMin , eNoMod );
 sub->set_objective( objs , eNoMod );
 root->add_nested_Block( sub );

 return( root );
 }

/*--------------------------------------------------------------------------*/

/// what a run gives

struct Run {
 int status;     ///< the return value of compute()
 double value;   ///< the value at the stability center
 long iters;     ///< the number of iterations
 };

/*--------------------------------------------------------------------------*/

/// a run of the j-th BundleSolver of BSPar-tscale.txt on the instance of
/// the scales a and b

static Run solve( Index n , Index m , unsigned seed , Index j , double a ,
                  double b )
{
 auto root = make_block( n , m , seed , a , b );
 auto bsc = dynamic_cast< BlockSolverConfig * >(
                          Configuration::deserialize( "BSPar-tscale.txt" ) );
 if( ! bsc ) {
  cerr << "Error: BSPar-tscale.txt does not hold a BlockSolverConfig"
       << endl;
  exit( 1 );
  }
 bsc->apply( root );

 auto slvr = dynamic_cast< BundleSolver * >(
             *std::next( root->get_registered_solvers().begin() , j ) );

 Run r;
 r.status = slvr->compute( false );
 r.value = slvr->get_ub();
 r.iters = slvr->get_elapsed_iterations();

 bsc->clear();
 bsc->apply( root );
 delete bsc;
 delete root;
 return( r );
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

 for( Index j = 0 ; j < 3 ; ++j ) {
  double v0 = 0;
  long mn = -1 , mx = -1;
  for( const auto & [ a , b ] : SCALE ) {
   const auto r = solve( n , m , seed , j , a , b );
   const std::string inst = std::string( ARM[ j ] ) + ", a = " +
                            std::to_string( a ) + ", b = " +
                            std::to_string( b );
   cout << inst << ": v* / a = " << r.value / a << ", status " << r.status
        << ", " << r.iters << " iterations" << endl;
   if( mn < 0 ) {
    v0 = r.value / a;
    mn = mx = r.iters;
    }
   else {
    mn = std::min( mn , r.iters );
    mx = std::max( mx , r.iters );
    }
   if( FREE[ j ] ) {
    check( r.status == Solver::kOK , inst + ": kOK" );
    check( std::abs( r.value / a - v0 ) <= ACC * std::abs( v0 ) ,
           inst + ": the value of a = b = 1, times a" );
    }
   }
  cout << ARM[ j ] << ": from " << mn << " to " << mx << " iterations"
       << endl;
  if( FREE[ j ] )
   check( mx - mn <= DIT , std::string( ARM[ j ] ) +
                           ": the same iterations at every scale" );
  }

 if( failed )
  cout << failed << " checks failed" << endl;
 else
  cout << "All tests passed!!" << endl;
 return( failed ? 1 : 0 );
 }

/*--------------------------------------------------------------------------*/
/*---------------------- End File test_tscale.cpp --------------------------*/
/*--------------------------------------------------------------------------*/
