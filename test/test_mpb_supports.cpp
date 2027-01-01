/*--------------------------------------------------------------------------*/
/*---------------------- File test_mpb_supports.cpp ------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Test of the supports of the hard components of MasterProblemBlock [see
 * MasterProblemBlock::configure()]. When component k only depends on the
 * variables in \f$ S_k \subseteq \{ 0 , \ldots , n - 1 \} \f$, its cuts can
 * be stored as rows of \f$ |S_k| \f$ entries, since for each of them
 * \f[
 *   a_i \cdot x = \sum_{j \in S_k} a_{ij} x_j \; ,
 * \f]
 * hence the master is the same. The test builds two masters on the same
 * cuts, one with the rows on all the n variables and one with the supports,
 * in the primal and in the dual form, and checks that they give the same
 * displacement, multipliers, aggregate subgradients and linearization
 * errors at each step:
 *
 * - the first master, on four components: two with disjoint supports (one
 *   of which has a vertical cut too), one with the full support and one
 *   with the empty support, whose cuts are constants;
 *
 * - the search for a cut equal to a given one;
 *
 * - a move of the stability centre, which shifts the constants of all cuts;
 *
 * - the change and the removal of a cut;
 *
 * - two new variables, one entering two supports and the other one, with
 *   coefficients in the cuts that have them;
 *
 * - the removal of a variable in one support only and of a new one;
 *
 * - a variable that leaves the support of one component only, and two that
 *   enter that of another one, in an order that is not increasing [see
 *   MasterProblemBlock::remove_from_support() and
 *   MasterProblemBlock::add_to_support()].
 *
 * The supports need not be increasing: that of the second component is
 * not.
 *
 * It also checks that a cut with a nonzero coefficient out of the support of
 * its component is refused. The master is solved by the Solver of
 * MPBCfg.txt, read from the working directory.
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

#include "CDASolver.h"

#include "MasterProblemBlock.h"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

/*--------------------------------------------------------------------------*/
/*------------------------------- USING ------------------------------------*/
/*--------------------------------------------------------------------------*/

using namespace SMSpp_di_unipi_it;

using Index = MasterProblemBlock::Index;
using Vec = std::vector< double >;

/*--------------------------------------------------------------------------*/
/*------------------------------- DATA -------------------------------------*/
/*--------------------------------------------------------------------------*/

namespace {

constexpr int K = 4;          // the components
constexpr int NCUTS = 4;      // the cuts of each component
constexpr int MAXB = 8;       // the slots of each component
constexpr int POOL = K * MAXB; // the slots of all: a slot names one cut of
                               // one component in the whole pool
constexpr double BOX = 5;     // the box is [ -BOX , BOX ]
constexpr double TOL = 1e-6;  // the relative tolerance of the comparisons

int n = 10;                   // the variables, which change along the test

// the supports: two disjoint ones, the full one and the empty one
std::vector< std::vector< Index > > S = { { 0 , 1 , 2 , 3 } ,
                                          { 7 , 4 , 6 , 5 } ,
                                          { 0 , 1 , 2 , 3 , 4 , 5 , 6 , 7 ,
                                            8 , 9 } ,
                                          { } };

struct Cut {
 Vec g;           // dense, 0 out of the support
 double alpha;
 bool vert;
 };

// the cuts of each component, the i-th in slot slot( k , i ); an empty g is
// an empty slot
std::vector< std::vector< Cut > > cuts( K );

int slot( int k , int i ) { return( k * MAXB + i ); }

std::mt19937 rng( 20261015 );

double unif( double a , double b ) {
 return( std::uniform_real_distribution< double >( a , b )( rng ) );
 }

int failures = 0;

void check( bool ok , const std::string & what ) {
 if( ! ok ) {
  std::cout << "FAILED: " << what << std::endl;
  ++failures;
  }
 }

bool close( double a , double b ) {
 return( std::abs( a - b ) <= TOL * ( 1 + std::max( std::abs( a ) ,
                                                    std::abs( b ) ) ) );
 }

bool close( const Vec & a , const Vec & b ) {
 if( a.size() != b.size() )
  return( false );
 for( std::size_t i = 0 ; i < a.size() ; ++i )
  if( ! close( a[ i ] , b[ i ] ) )
   return( false );
 return( true );
 }

// a random cut of component k: entries on the support only
Cut random_cut( int k , bool vert = false ) {
 Cut c;
 c.g.assign( n , 0.0 );
 for( auto j : S[ k ] )
  c.g[ j ] = unif( -1 , 1 );
 // a vertical cut alpha + g . x <= 0 is satisfied by all of the box
 c.alpha = vert ? - BOX * double( S[ k ].size() ) - 1 : unif( -2 , 2 );
 c.vert = vert;
 return( c );
 }

double value( const Cut & c , const Vec & x ) {
 double v = c.alpha;
 for( std::size_t j = 0 ; j < c.g.size() ; ++j )
  v += c.g[ j ] * x[ j ];
 return( v );
 }

// a value of each component at x not smaller than its cuts there
Vec F_at( const Vec & x ) {
 Vec F( K , 0.0 );
 for( int k = 0 ; k < K ; ++k ) {
  double f = - 1e30;
  for( const auto & c : cuts[ k ] )
   if( ( ! c.g.empty() ) && ( ! c.vert ) )
    f = std::max( f , value( c , x ) );
  F[ k ] = f + 0.5;
  }
 return( F );
 }

// solves the master problem of m and has the solution written in it; the
// status is that of compute(), kError if there is no feasible solution

int solve( MasterProblemBlock * m ) {
 auto slv = m->get_registered_solvers().front();
 const int rc = slv->compute();
 if( ( rc != Solver::kOK ) && ( rc != Solver::kLowPrecision ) )
  return( -1 );
 if( ( ! slv->has_var_solution() ) || ( ! slv->is_var_feasible() ) )
  return( -1 );
 slv->get_var_solution( nullptr );
 if( m->needs_dual_solution() )
  if( auto cda = dynamic_cast< CDASolver * >( slv ) )
   cda->get_dual_solution( nullptr );
 return( rc );
 }

// the two masters of a form: [ 0 ] with dense rows, [ 1 ] with supports
struct Pair {
 MasterProblemBlock * m[ 2 ];
 bool primal;
 };

Pair make( bool primal ) {
 Pair p;
 p.primal = primal;
 for( int s = 0 ; s < 2 ; ++s ) {
  p.m[ s ] = new MasterProblemBlock();
  p.m[ s ]->configure( primal , POOL , n , K , {} , {} ,
                       MasterProblemBlock::kProximal , true , {} , 0 , {} ,
                       s ? S : std::vector< std::vector< Index > >() );
  p.m[ s ]->set_box( Vec( n , - BOX ) , Vec( n , BOX ) );
  p.m[ s ]->register_Solver( std::string( "MPBCfg.txt" ) );
  for( int k = 0 ; k < K ; ++k )
   for( int i = 0 ; i < int( cuts[ k ].size() ) ; ++i )
    if( ! cuts[ k ][ i ].g.empty() )
     p.m[ s ]->add_cut( k , slot( k , i ) , Vec( cuts[ k ][ i ].g ) ,
                        cuts[ k ][ i ].alpha , cuts[ k ][ i ].vert );
  }
 return( p );
 }

// solve both masters at x_bar and compare what they give
void solve_and_compare( Pair & p , const Vec & x_bar ,
                        const std::string & step ) {
 const std::string where = ( p.primal ? "primal, " : "dual, " ) + step;
 const auto F = F_at( x_bar );
 int rc[ 2 ];
 for( int s = 0 ; s < 2 ; ++s ) {
  p.m[ s ]->set_reference( x_bar , F );
  p.m[ s ]->set_t( 1.0 );
  rc[ s ] = solve( p.m[ s ] );
  }
 check( rc[ 0 ] == rc[ 1 ] , where + ": different status" );
 check( rc[ 0 ] >= 0 , where + ": master not solved" );
 if( ( rc[ 0 ] < 0 ) || ( rc[ 1 ] < 0 ) )
  return;

 check( close( p.m[ 0 ]->get_d_vector() , p.m[ 1 ]->get_d_vector() ) ,
        where + ": different displacement" );
 for( int k = 0 ; k < K ; ++k ) {
  const auto ks = std::to_string( k );
  check( close( p.m[ 0 ]->get_thetas( k ) , p.m[ 1 ]->get_thetas( k ) ) ,
         where + ": different multipliers of component " + ks );
  const auto z0 = p.m[ 0 ]->get_aggregated_subgradient( k );
  const auto z1 = p.m[ 1 ]->get_aggregated_subgradient( k );
  check( close( z0 , z1 ) , where + ": different aggregate subgradient of "
                            "component " + ks );
  check( z1.size() == std::size_t( n ) , where + ": aggregate subgradient "
                                         "of component " + ks + " not dense" );
  check( close( p.m[ 0 ]->get_aggregated_alpha( k ) ,
                p.m[ 1 ]->get_aggregated_alpha( k ) ) ,
         where + ": different linearization error of component " + ks );
  }
 }

void run( bool primal ) {
 n = 10;
 S = { { 0 , 1 , 2 , 3 } , { 7 , 4 , 6 , 5 } ,
       { 0 , 1 , 2 , 3 , 4 , 5 , 6 , 7 , 8 , 9 } , { } };
 cuts.assign( K , {} );
 for( int k = 0 ; k < K ; ++k )
  for( int i = 0 ; i < NCUTS ; ++i )
   cuts[ k ].push_back( random_cut( k ) );
 cuts[ 1 ].push_back( random_cut( 1 , true ) );

 auto p = make( primal );
 const std::string form = primal ? "primal, " : "dual, ";

 Vec x_bar( n );
 for( auto & xj : x_bar )
  xj = unif( -1 , 1 );
 solve_and_compare( p , x_bar , "first master" );

 // a cut equal to a given one is found in both, given dense
 for( int s = 0 ; s < 2 ; ++s )
  check( p.m[ s ]->find_identical_cut( 0 , cuts[ 0 ][ 2 ].g , false ) ==
         slot( 0 , 2 ) , form + "the third cut of component 0 not found" );

 // a cut with a nonzero coefficient out of its support is refused
 {
  auto bad = random_cut( 0 );
  bad.g[ 9 ] = 1;
  bool refused = false;
  try {
   p.m[ 1 ]->add_cut( 0 , slot( 0 , 6 ) , Vec( bad.g ) , bad.alpha );
   }
  catch( const std::invalid_argument & ) { refused = true; }
  check( refused , form + "a cut out of its support was not refused" );
  }

 // the centre moves
 for( auto & xj : x_bar )
  xj = unif( -1 , 1 );
 solve_and_compare( p , x_bar , "after a move of the centre" );

 // a cut changes, another one goes
 cuts[ 0 ][ 1 ] = random_cut( 0 );
 for( int s = 0 ; s < 2 ; ++s ) {
  p.m[ s ]->modify_cut( 0 , slot( 0 , 1 ) , Vec( cuts[ 0 ][ 1 ].g ) ,
                        cuts[ 0 ][ 1 ].alpha );
  p.m[ s ]->remove_cut( 2 , slot( 2 , 0 ) );
  }
 cuts[ 2 ][ 0 ].g.clear();
 solve_and_compare( p , x_bar , "after a change and a removal of cuts" );

 // two new variables: n enters the supports of 0 and 2, n + 1 that of 2
 const int first = n;
 MasterProblemBlock::AddedCutCoefficients coeff( K );
 std::vector< std::vector< Index > > in = { { Index( first ) } , { } ,
                                            { Index( first ) ,
                                              Index( first + 1 ) } , { } };
 for( int k = 0 ; k < K ; ++k ) {
  coeff[ k ].resize( POOL );
  for( int i = 0 ; i < int( cuts[ k ].size() ) ; ++i ) {
   auto & c = cuts[ k ][ i ];
   if( c.g.empty() )
    continue;
   Vec add( 2 , 0.0 );
   for( auto j : in[ k ] )
    add[ j - first ] = c.vert ? 0.0 : unif( -1 , 1 );
   coeff[ k ][ slot( k , i ) ] = add;
   c.g.insert( c.g.end() , add.begin() , add.end() );
   }
  for( auto j : in[ k ] )
   S[ k ].push_back( j );
  }
 n += 2;
 for( int s = 0 ; s < 2 ; ++s ) {
  auto cf = coeff;
  if( s )
   p.m[ s ]->add_vars( 2 , std::move( cf ) , in );
  else
   p.m[ s ]->add_vars( 2 , std::move( cf ) );
  p.m[ s ]->set_box( Vec( n , - BOX ) , Vec( n , BOX ) );
  }
 x_bar.resize( n , 0.0 );
 check( p.m[ 1 ]->get_hard_support( 0 ).size() == 5 ,
        form + "support of component 0 not grown" );
 check( p.m[ 1 ]->get_hard_support( 1 ).size() == 4 ,
        form + "support of component 1 grown" );
 solve_and_compare( p , x_bar , "after two new variables" );

 // variable 1, in the supports of 0 and 2, and the first new one go
 const std::vector< int > gone = { 1 , first };
 for( int s = 0 ; s < 2 ; ++s )
  p.m[ s ]->remove_vars( gone.data() , int( gone.size() ) );
 for( auto & ck : cuts )
  for( auto & c : ck )
   if( ! c.g.empty() ) {
    c.g.erase( c.g.begin() + first );
    c.g.erase( c.g.begin() + 1 );
    }
 x_bar.erase( x_bar.begin() + first );
 x_bar.erase( x_bar.begin() + 1 );
 n -= 2;
 for( auto & Sk : S ) {  // the supports renumbered as the master does
  std::vector< Index > left;
  for( auto j : Sk )
   if( ( j != 1 ) && ( j != Index( first ) ) )
    left.push_back( j - ( j > 1 ) - ( j > Index( first ) ) );
  Sk = std::move( left );
  }
 check( p.m[ 1 ]->get_hard_support( 1 ) ==
        std::vector< Index >( { 6 , 3 , 5 , 4 } ) ,
        form + "support of component 1 not renumbered" );
 check( p.m[ 1 ]->get_hard_support( 3 ).empty() ,
        form + "empty support of component 3 not empty" );
 solve_and_compare( p , x_bar , "after the removal of variables" );

 // variable 1 (the old 2) leaves the support of component 0 only, the
 // dense master having the same cuts with a 0 there, and the centre moves
 {
  const Index j = 1;
  for( int i = 0 ; i < int( cuts[ 0 ].size() ) ; ++i ) {
   auto & c = cuts[ 0 ][ i ];
   if( c.g.empty() )
    continue;
   c.g[ j ] = 0;
   p.m[ 0 ]->modify_cut( 0 , slot( 0 , i ) , Vec( c.g ) , c.alpha );
   }
  p.m[ 1 ]->remove_from_support( 0 , { j } );
  S[ 0 ].erase( std::find( S[ 0 ].begin() , S[ 0 ].end() , j ) );
  check( p.m[ 1 ]->get_hard_support( 0 ) == S[ 0 ] ,
         form + "variable 1 not out of the support of component 0" );
  }
 for( auto & xj : x_bar )
  xj = unif( -1 , 1 );
 solve_and_compare( p , x_bar , "after a variable out of one support" );

 // variables 0 and 7 enter the support of component 1, in this order, with
 // coefficients in its (diagonal) cuts
 {
  const std::vector< Index > in1 = { 0 , 7 };
  std::vector< Vec > add1( POOL );
  for( int i = 0 ; i < int( cuts[ 1 ].size() ) ; ++i ) {
   auto & c = cuts[ 1 ][ i ];
   if( c.g.empty() )
    continue;
   auto & a = add1[ slot( 1 , i ) ];
   for( auto j : in1 ) {
    a.push_back( c.vert ? 0.0 : unif( -1 , 1 ) );
    c.g[ j ] = a.back();
    }
   p.m[ 0 ]->modify_cut( 1 , slot( 1 , i ) , Vec( c.g ) , c.alpha );
   }
  p.m[ 1 ]->add_to_support( 1 , in1 , std::move( add1 ) );
  S[ 1 ].insert( S[ 1 ].end() , in1.begin() , in1.end() );
  check( p.m[ 1 ]->get_hard_support( 1 ) == S[ 1 ] ,
         form + "variables 0 and 7 not in the support of component 1" );
  }
 solve_and_compare( p , x_bar , "after two variables into one support" );
 for( auto & xj : x_bar )
  xj = unif( -1 , 1 );
 solve_and_compare( p , x_bar , "after a move of the centre, again" );

 // a cut given dense, out of the new order of the support, is found
 for( int i = 0 ; i < int( cuts[ 1 ].size() ) ; ++i )
  if( ( ! cuts[ 1 ][ i ].g.empty() ) && ( ! cuts[ 1 ][ i ].vert ) ) {
   for( int s = 0 ; s < 2 ; ++s )
    check( p.m[ s ]->find_identical_cut( 1 , cuts[ 1 ][ i ].g , false ) ==
           slot( 1 , i ) , form + "a cut of component 1 not found" );
   break;
   }

 for( int s = 0 ; s < 2 ; ++s ) {
  p.m[ s ]->unregister_Solvers();
  delete p.m[ s ];
  }
 }

}  // end( namespace )

/*--------------------------------------------------------------------------*/
/*-------------------------------- MAIN ------------------------------------*/
/*--------------------------------------------------------------------------*/

int main( void )
{
 try {
  run( true );
  run( false );
  }
 catch( const std::exception & e ) {
  std::cout << "FAILED with exception: " << e.what() << std::endl;
  return( 1 );
  }

 if( failures ) {
  std::cout << failures << " checks failed" << std::endl;
  return( 1 );
  }
 std::cout << "all checks passed" << std::endl;
 return( 0 );
 }

/*--------------------------------------------------------------------------*/
/*------------------- End File test_mpb_supports.cpp -----------------------*/
/*--------------------------------------------------------------------------*/
