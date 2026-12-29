/*--------------------------------------------------------------------------*/
/*---------------------- File test_pool_removed.cpp ------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Test of a C05FunctionMod of type GlobalPoolRemoved with a nonempty
 * which() and each kind of shift(): the linearizations it names leave the
 * bundle, the others stay, and the shift only says how the value of the
 * function has changed.
 *
 * The problem is
 * \f[
 *   \min_x \; b^\top x + \max_{i} \{ a_i^\top x + c_i \}
 *   \quad \text{or} \quad
 *   \max_x \; b^\top x + \min_{i} \{ a_i^\top x + c_i \}
 * \f]
 * on the box -1 <= x <= 1, the polyhedral component being convex in the
 * first case and concave in the second. After a first compute() either
 *
 * - the linearizations of the global pool that are active at the solution
 *   are deleted from it, the function being the same: shift() == 0;
 *
 * - the rows active at the solution are deleted, and with them the
 *   linearizations of the global pool they give, which are no longer valid:
 *   the value decreases (convex) or increases (concave), and shift() is
 *   - INF or + INF, or NaN.
 *
 * In the second case a linearization that stayed in the bundle would cut
 * the new function at the old solution. The value of the second compute()
 * is compared with that of a BundleSolver attached to the changed problem
 * only.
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
#include <iostream>
#include <iterator>
#include <memory>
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
using Range = Block::Range;
using Subset = Block::Subset;
using MultiVector = PolyhedralFunction::MultiVector;
using RealVector = PolyhedralFunction::RealVector;

#define RED( x )   "\x1B[31m" #x "\033[0m"
#define GREEN( x ) "\x1B[32m" #x "\033[0m"

const double BND = 1e+6;  ///< bound of the polyhedral component
const double ACT = 1e-6;  ///< a piece within this of the value is active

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

static BlockSolverConfig * apply_bsc( Block * block , const std::string & fn )
{
 auto * bsc = dynamic_cast< BlockSolverConfig * >(
                                     Configuration::deserialize( fn ) );
 if( ! bsc ) {
  cerr << "Error: " << fn << " does not hold a BlockSolverConfig" << endl;
  exit( 1 );
  }
 bsc->apply( block );
 return( bsc );
 }

/*--------------------------------------------------------------------------*/

/// the data of an instance: the rows ( A , c ), the linear part b, and
/// whether the polyhedral component is convex (and minimized)

struct Data {
 MultiVector A;
 RealVector c;
 std::vector< double > b;
 bool convex;
 };

static Data make_data( Index n , Index m , unsigned seed , bool convex )
{
 std::mt19937 rg( seed );
 std::uniform_real_distribution<> dis( -1.0 , 1.0 );

 Data d;
 d.A.assign( m , RealVector( n ) );
 for( auto & Ai : d.A )
  for( auto & aij : Ai )
   aij = 10 * dis( rg );
 d.c.resize( m );
 for( auto & ci : d.c )
  ci = 10 * dis( rg );
 d.b.resize( n );
 for( auto & bi : d.b )
  bi = dis( rg );
 d.convex = convex;
 return( d );
 }

/*--------------------------------------------------------------------------*/

static AbstractBlock * make_block( const Data & d ,
                                   PolyhedralFunction * & PF )
{
 const Index n = d.b.size();
 const auto sense = d.convex ? Objective::eMin : Objective::eMax;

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
  pairs[ i ] = std::make_pair( &(*x)[ i ] , d.b[ i ] );
 auto obj0 = new FRealObjective( root ,
                                 new LinearFunction( std::move( pairs ) ) );
 obj0->set_sense( sense , eNoMod );
 root->set_objective( obj0 , eNoMod );

 auto sub = new AbstractBlock( root );
 PolyhedralFunction::VarVector vars( n );
 for( Index i = 0 ; i < n ; ++i )
  vars[ i ] = &(*x)[ i ];

 MultiVector A( d.A );
 RealVector c( d.c );
 PF = new PolyhedralFunction( std::move( vars ) , std::move( A ) ,
                              std::move( c ) , d.convex ? - BND : BND ,
                              d.convex );
 auto objs = new FRealObjective( sub , PF );
 objs->set_sense( sense , eNoMod );
 sub->set_objective( objs , eNoMod );
 root->add_nested_Block( sub );

 return( root );
 }

/*--------------------------------------------------------------------------*/

/// the value of a BundleSolver attached to the Block of d only

static double solve_fresh( const Data & d )
{
 PolyhedralFunction * PF;
 auto root = make_block( d , PF );
 auto bsc = apply_bsc( root , "BSPar-rho.txt" );
 auto slvr = root->get_registered_solvers().front();
 slvr->compute( false );
 const double value = slvr->get_var_value();

 bsc->clear();
 bsc->apply( root );
 delete bsc;
 delete root;
 return( value );
 }

/*--------------------------------------------------------------------------*/

/// the pieces of the polyhedral component active at x, i.e., within ACT of
/// its value there

static Subset active_rows( const Data & d , const std::vector< double > & x )
{
 std::vector< double > v( d.A.size() );
 for( Index i = 0 ; i < d.A.size() ; ++i ) {
  v[ i ] = d.c[ i ];
  for( Index j = 0 ; j < x.size() ; ++j )
   v[ i ] += d.A[ i ][ j ] * x[ j ];
  }
 const double f = d.convex ? *std::max_element( v.begin() , v.end() )
                           : *std::min_element( v.begin() , v.end() );
 Subset act;
 for( Index i = 0 ; i < v.size() ; ++i )
  if( std::abs( v[ i ] - f ) <= ACT * std::max( 1.0 , std::abs( f ) ) )
   act.push_back( i );
 return( act );
 }

/*--------------------------------------------------------------------------*/

/// the names of the global pool of PF that hold a linearization

static Subset pool_names( PolyhedralFunction * PF )
{
 Subset names;
 const Index sz = PF->get_int_par( C05Function::intGPMaxSz );
 for( Index h = 0 ; h < sz ; ++h )
  if( PF->is_linearization_there( h ) )
   names.push_back( h );
 return( names );
 }

/*--------------------------------------------------------------------------*/

/// one case: the Block of seed, a first compute(), the removal, a second
/// compute() against a fresh BundleSolver on the changed Block; rows says
/// whether the active rows are deleted (otherwise only the active
/// linearizations of the global pool are), shift is the shift() of the
/// GlobalPoolRemoved issued for the rows

static void run_case( unsigned seed , bool convex , bool rows ,
                      double shift , const std::string & what )
{
 const Index n = 5;
 const Index m = 8;

 Data d = make_data( n , m , seed , convex );
 PolyhedralFunction * PF;
 auto root = make_block( d , PF );
 auto bsc = apply_bsc( root , "BSPar-rho.txt" );
 auto slvr = root->get_registered_solvers().front();

 slvr->compute( false );
 slvr->get_var_solution();
 std::vector< double > x( n );
 for( Index i = 0 ; i < n ; ++i )
  x[ i ] = static_cast< ColVariable * >( PF->get_active_var( i ) )->
                                                                get_value();

 if( rows ) {
  // the active rows go, at least one staying, and with them the
  // linearizations they give; the Modification is issued here, with the
  // shift() of the case
  auto act = active_rows( d , x );
  if( act.size() == d.A.size() )
   act.pop_back();
  const auto before = pool_names( PF );
  Subset dr( act );
  PF->delete_rows( std::move( dr ) , true , eNoMod );
  const auto after = pool_names( PF );
  Subset gone;
  std::set_difference( before.begin() , before.end() ,
                       after.begin() , after.end() ,
                       std::back_inserter( gone ) );
  if( gone.empty() ) {
   cout << RED( KO ) << "   " << what
        << ": no linearization of the global pool is removed" << endl;
   ++failed;
   }
  else
   PF->get_Observer()->add_Modification(
     std::make_shared< C05FunctionMod >( PF ,
                                         C05FunctionMod::GlobalPoolRemoved ,
                                         std::move( gone ) , shift ) );

  for( auto i = act.rbegin() ; i != act.rend() ; ++i ) {
   d.A.erase( d.A.begin() + *i );
   d.c.erase( d.c.begin() + *i );
   }
  }
 else {
  // the linearizations of the global pool active at x go, the function
  // being the same; PolyhedralFunction issues the Modification itself,
  // with shift() == 0
  PF->compute();
  const double f = PF->get_value();
  std::vector< double > g( n );
  Subset act;
  for( auto h : pool_names( PF ) ) {
   PF->get_linearization_coefficients( g.data() , Range( 0 , n ) , h );
   double v = PF->get_linearization_constant( h );
   for( Index j = 0 ; j < n ; ++j )
    v += g[ j ] * x[ j ];
   if( std::abs( v - f ) <= ACT * std::max( 1.0 , std::abs( f ) ) )
    act.push_back( h );
   }
  if( act.empty() ) {
   cout << RED( KO ) << "   " << what
        << ": no linearization of the global pool is active" << endl;
   ++failed;
   }
  else
   PF->delete_linearizations( std::move( act ) , true );
  }

 slvr->compute( false );
 check_close( slvr->get_var_value() , solve_fresh( d ) , 1e-6 , what );

 bsc->clear();
 bsc->apply( root );
 delete bsc;
 delete root;
 }

/*--------------------------------------------------------------------------*/

int main( void )
{
 // the master problems are Gurobi's [see MPBCfg-rho.txt]
 if( ! Solver::has_Solver( "GRBMILPSolver" ) ) {
  std::cout << "GRBMILPSolver is not in this build: nothing to do"
            << std::endl;
  return( 77 );
  }

 const double INF = C05FunctionMod::INFshift;
 const double NaN = C05FunctionMod::NaNshift;

 for( unsigned seed = 1 ; seed <= 3 ; ++seed ) {
  const std::string s = " (seed " + std::to_string( seed ) + ")";
  run_case( seed , true , false , 0 ,
            "convex, active linearizations, shift 0" + s );
  run_case( seed , true , true , - INF ,
            "convex, active rows, shift - INF" + s );
  run_case( seed , true , true , NaN ,
            "convex, active rows, shift NaN" + s );
  run_case( seed , false , false , 0 ,
            "concave, active linearizations, shift 0" + s );
  run_case( seed , false , true , INF ,
            "concave, active rows, shift + INF" + s );
  run_case( seed , false , true , NaN ,
            "concave, active rows, shift NaN" + s );
  }

 cout << ( failed ? RED( Shit happened!! ) : GREEN( All tests passed!! ) )
      << endl;

 return( failed ? 1 : 0 );

 }  // end( main )

/*--------------------------------------------------------------------------*/
/*------------------- End File test_pool_removed.cpp -----------------------*/
/*--------------------------------------------------------------------------*/
