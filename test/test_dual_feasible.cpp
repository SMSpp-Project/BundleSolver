/*--------------------------------------------------------------------------*/
/*---------------------- File test_dual_feasible.cpp -----------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Test of BundleSolver::is_dual_feasible(), i.e., that the dual solution is
 * declared feasible only if the combination of the linearizations that
 * get_dual_solution() gives has a zero subgradient, whatever weight the
 * lower bound rows had in the master problem.
 *
 * The problem is
 * \f[
 *   \min_x \{ \, \sum_{k = 1}^K \max_{i} \{ a_{ki}^\top x + c_{ki} \} \, \}
 * \f]
 * with free x, and its concave mirror. Each instance is solved by the
 * proximal, level and doubly stabilized BundleSolver of BSPar-recmp.txt,
 * with dblNZEps = EPS and the test with dbltStar not active, so that
 * "zero" only means a norm of at most EPS:
 *
 * - with no cutoff, which gives the optimal value v*;
 *
 * - with a cutoff at a few distances from v*, on both sides: the closer it
 *   is, the more of the mass of the master its row takes, and the more the
 *   residual of the rest is magnified;
 *
 * - with each component having its value at the optimum, less a gap, as its
 *   own lower bound, without and with a cutoff.
 *
 * After each run the residual is computed out of the important
 * linearizations, and is_dual_feasible() has to be true only if it is zero,
 * and to be true if it is and there is a finite bound. Both answers have to
 * be seen with a finite bound.
 *
 *       ./dual_feasible_test [seed K n m]
 *       seed: pseudo-random generator seed of the first instance [0]
 *       K:    number of components [4]
 *       n:    number of variables [5]
 *       m:    number of pieces of each component [30]
 *
 * Three instances are solved, from seed on. The test is skipped (exit
 * status 77) if GRBMILPSolver is not in the build.
 *
 * \author Antonio Frangioni \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \copyright &copy; by Antonio Frangioni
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

const double BND = 1e+6;     ///< bound of each component, far from its values
const double EPS = 1e-5;     ///< dblNZEps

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

/// g in the format of the output

static std::string str( double g )
{
 std::ostringstream o;
 o << g;
 return( o.str() );
 }

/*--------------------------------------------------------------------------*/

/// what a run gives

struct Run {
 int status;                  ///< the return value of compute()
 double value;                ///< the value of the solution
 bool finite;                 ///< whether the bound is finite
 bool has;                    ///< has_dual_solution()
 bool feasible;               ///< is_dual_feasible()
 double residual;             ///< norm of the residual of the combination
 std::vector< double > fk;    ///< the values of the components
 };

/*--------------------------------------------------------------------------*/

/// a run on a fresh instance of the j-th stabilization, with the given
/// cutoff and bounds of the components, all those of the minimization

static Run solve( Index K , Index n , Index m , unsigned seed , bool concave ,
                  Index j , double cut , const std::vector< double > & bnd )
{
 std::mt19937 rg( seed );
 std::uniform_real_distribution<> dis( -1.0 , 1.0 );
 const double sgn = concave ? -1 : 1;

 auto root = new AbstractBlock();
 auto x = new std::vector< ColVariable >( n );
 root->add_static_variable( *x , "x" );

 std::vector< PolyhedralFunction * > h;
 for( Index k = 0 ; k < K ; ++k ) {
  MultiVector A( m , RealVector( n ) );
  for( auto & Ai : A )
   for( auto & aij : Ai )
    aij = sgn * 10 * dis( rg );
  RealVector c( m );
  for( auto & ci : c )
   ci = sgn * 10 * dis( rg );

  PolyhedralFunction::VarVector vars( n );
  for( Index i = 0 ; i < n ; ++i )
   vars[ i ] = &(*x)[ i ];

  auto sub = new AbstractBlock( root );
  auto PF = new PolyhedralFunction( std::move( vars ) , std::move( A ) ,
                                    std::move( c ) , sgn * bnd[ k ] ,
                                    ! concave );
  auto obj = new FRealObjective( sub , PF );
  obj->set_sense( concave ? Objective::eMax : Objective::eMin , eNoMod );
  sub->set_objective( obj , eNoMod );
  root->add_nested_Block( sub );
  h.push_back( PF );
  }

 auto bsc = dynamic_cast< BlockSolverConfig * >(
                           Configuration::deserialize( "BSPar-recmp.txt" ) );
 if( ! bsc ) {
  cerr << "Error: BSPar-recmp.txt does not hold a BlockSolverConfig" << endl;
  exit( 1 );
  }
 bsc->apply( root );

 auto slvr = dynamic_cast< BundleSolver * >(
          *std::next( root->get_registered_solvers().begin() , 2 * j ) );
 slvr->set_par( BundleSolver::dblNZEps , EPS );
 slvr->set_par( BundleSolver::dbltStar , -1.0 );
 slvr->set_par( concave ? Solver::dblUpCutOff : Solver::dblLwCutOff ,
                sgn * cut );

 Run r;
 r.status = slvr->compute( false );
 r.value = sgn * slvr->get_var_value();
 r.finite = std::isfinite( concave ? slvr->get_ub() : slvr->get_lb() );
 r.has = slvr->has_dual_solution();
 r.feasible = r.has && slvr->is_dual_feasible();
 r.residual = Inf< double >();

 slvr->get_var_solution();
 for( auto PF : h ) {
  PF->compute();
  r.fk.push_back( sgn * PF->get_value() );
  }

 if( r.has ) {
  slvr->get_dual_solution();
  std::vector< double > w( n , 0 );
  std::vector< double > g( n );
  for( auto PF : h )
   for( const auto & [ name , coeff ] :
                          PF->get_important_linearization_coefficients() ) {
    PF->get_linearization_coefficients( g.data() , Block::INFRange , name );
    for( Index i = 0 ; i < n ; ++i )
     w[ i ] += coeff * g[ i ];
    }
  r.residual = 0;
  for( const auto wi : w )
   r.residual += wi * wi;
  r.residual = std::sqrt( r.residual );
  }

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
 Index K = 4;
 Index n = 5;
 Index m = 30;
 if( argc > 1 )
  seed = std::stoul( argv[ 1 ] );
 if( argc > 2 )
  K = std::stoul( argv[ 2 ] );
 if( argc > 3 )
  n = std::stoul( argv[ 3 ] );
 if( argc > 4 )
  m = std::stoul( argv[ 4 ] );

 cout << std::setprecision( 10 );

 const double INFd = Inf< double >();
 Index yes = 0;  // how many feasible dual solutions with a finite bound
 Index no = 0;   // how many unfeasible ones

 for( unsigned s = seed ; s < seed + 3 ; ++s )
  for( bool concave : { false , true } )
   for( Index j = 0 ; j < 3 ; ++j ) {
    const std::string inst = "seed " + std::to_string( s ) +
                             ( concave ? " max " : " min " ) + STBL[ j ];

    auto verify = [ & ]( const Run & r , const std::string & what ) {
     cout << inst << what << ": status " << r.status << ", value " << r.value
          << ", residual " << r.residual << ", feasible " << r.feasible
          << endl;
     // twice EPS and half of it, as the multipliers read out of the master
     // are not exactly those of the residual that BundleSolver computes
     check( ( ! r.feasible ) || ( r.residual <= 2 * EPS ) ,
            inst + what + ": feasible only if the residual is zero" );
     check( r.feasible || ( ! r.finite ) || ( r.residual >= EPS / 2 ) ,
            inst + what + ": feasible if the residual is zero" );
     if( r.finite && r.has )
      ++( r.feasible ? yes : no );
     };

    std::vector< double > bnd( K , - BND );
    const auto r0 = solve( K , n , m , s , concave , j , - INFd , bnd );
    check( r0.status == Solver::kOK , inst + ": kOK with no cutoff" );
    verify( r0 , ", no cutoff" );

    const double v = r0.value;
    const double sv = std::max( 1.0 , std::abs( v ) );
    for( const double gap : { -1e-1 , -1e-4 , -1e-7 , 1e-7 , 1e-4 , 1e-1 } )
     verify( solve( K , n , m , s , concave , j , v + gap * sv , bnd ) ,
             ", cutoff at v*, plus " + str( gap ) );

    for( const double gap : { 0.0 , 1e-3 , 1.0 } ) {
     for( Index k = 0 ; k < K ; ++k )
      bnd[ k ] = r0.fk[ k ] - gap;
     const std::string what = ", bounds of the components at "
                              + str( gap );
     verify( solve( K , n , m , s , concave , j , - INFd , bnd ) , what );
     verify( solve( K , n , m , s , concave , j , v + 1e-4 * sv , bnd ) ,
             what + " and cutoff" );
     }
    }

 cout << yes << " feasible and " << no << " unfeasible dual solutions with a "
      << "finite bound" << endl;
 check( ( yes > 0 ) && ( no > 0 ) , "both answers seen" );

 if( failed )
  cout << RED( KO ) << "   " << failed << " checks failed" << endl;
 else
  cout << GREEN( ok ) << "   all checks passed" << endl;

 return( failed ? 1 : 0 );
 }

/*--------------------------------------------------------------------------*/
/*------------------- End File test_dual_feasible.cpp ----------------------*/
/*--------------------------------------------------------------------------*/
