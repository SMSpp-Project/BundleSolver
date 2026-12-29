/*--------------------------------------------------------------------------*/
/*---------------------- File test_inexact_master.cpp ----------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Test of the stopping test of BundleSolver with the primal master problem
 * solved inexactly. The function is
 * \f[
 *   f( x ) = \max \{ \, - x \, , \, - 10 \, \} \; ,
 * \f]
 * whose minimum is -10, the starting point is x = 0 and t = 1. The first
 * master problem, min{ v + d^2 / 2 : v >= - d }, has the solution d* = 1
 * and the value - 1 / 2; it is given to InexactMPSolver, which answers it
 * with d* = 0 and v* = 0, and with the bounds - 1 / 2 and 0, as a Solver
 * that stops with that gap may do, and then has all the next ones answered
 * by HiGHS [see MPBCfg-inexact.txt]. With d* = 0 the aggregate z* = - d* / t
 * is 0, and with it Sigma*, which says nothing of f: the BundleSolver
 * [see BSPar-inexact.txt] must neither stop at x = 0 nor declare a lower
 * bound above - 10.
 *
 * The test is skipped (exit status 77) if HiGHSMILPSolver is not in the
 * build.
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
#include <iterator>
#include <string>
#include <vector>

#include "AbstractBlock.h"

#include "BlockSolverConfig.h"

#include "CDASolver.h"

#include "ColVariable.h"

#include "FRealObjective.h"

#include "MasterProblemBlock.h"

#include "PolyhedralFunction.h"

#include "BundleSolver.h"

/*--------------------------------------------------------------------------*/

using namespace std;
using namespace SMSpp_di_unipi_it;

using MultiVector = PolyhedralFunction::MultiVector;
using RealVector = PolyhedralFunction::RealVector;

#define RED( x )   "\x1B[31m" #x "\033[0m"
#define GREEN( x ) "\x1B[32m" #x "\033[0m"

static int failed = 0;

/*--------------------------------------------------------------------------*/
/*------------------------- CLASS InexactMPSolver --------------------------*/
/*--------------------------------------------------------------------------*/
/// the Solver of the master problem: the first call with a nonempty bundle
/// is answered with every Variable at 0 and the bounds - 1 / 2 and 0, the
/// others by the Solver registered after it [see MPBCfg-inexact.txt]

class InexactMPSolver : public CDASolver {
 public:
 InexactMPSolver( void ) : CDASolver() {}
 ~InexactMPSolver() override = default;

 int compute( bool changedvars = true ) override {
  auto mp = dynamic_cast< MasterProblemBlock * >( get_Block() );
  f_fake = mp && ( ! mp->is_bundle_empty() ) && ( ++f_calls == 1 );
  if( f_fake )
   return( kOK );
  return( real()->compute( changedvars ) );
  }

 bool has_var_solution( void ) override {
  return( f_fake || real()->has_var_solution() );
  }
 bool is_var_feasible( void ) override {
  return( f_fake || real()->is_var_feasible() );
  }
 void get_var_solution( Configuration * solc = nullptr ) override {
  if( f_fake )
   zero( f_Block );
  else
   real()->get_var_solution( solc );
  }
 bool has_dual_solution( void ) override {
  return( ( ! f_fake ) && real()->has_dual_solution() );
  }
 bool is_dual_feasible( void ) override {
  return( ( ! f_fake ) && real()->is_dual_feasible() );
  }
 void get_dual_solution( Configuration * solc = nullptr ) override {
  if( ! f_fake )
   real()->get_dual_solution( solc );
  }
 OFValue get_var_value( void ) override {
  return( f_fake ? 0.0 : real()->get_var_value() );
  }
 OFValue get_lb( void ) override {
  return( f_fake ? -0.5 : real()->get_lb() );
  }
 OFValue get_ub( void ) override {
  return( f_fake ? 0.0 : real()->get_ub() );
  }

 void add_Modification( sp_Mod & mod ) override {}

 SMSpp_insert_in_factory_h;

 private:

 CDASolver * real( void ) {
  return( static_cast< CDASolver * >(
	      *std::next( f_Block->get_registered_solvers().begin() ) ) );
  }

 /// every ColVariable of the Block and of its sub-Block that is not fixed
 /// is set to 0
 static void zero( Block * b ) {
  b->for_each_variable_group( []( const auto & group ) {
   group.for_each( []( Variable & v ) {
    if( auto cv = dynamic_cast< ColVariable * >( & v ) )
     if( ! cv->is_fixed() )
      cv->set_value( 0 );
    } );
   } );
  for( auto sb : b->get_nested_Blocks() )
   zero( sb );
  }

 long f_calls = 0;
 bool f_fake = false;
 };

SMSpp_insert_in_factory_cpp_0( InexactMPSolver );

/*--------------------------------------------------------------------------*/
/*------------------------------ FUNCTIONS ---------------------------------*/
/*--------------------------------------------------------------------------*/

static void check( bool ok , const std::string & what )
{
 cout << ( ok ? GREEN( ok ) : RED( KO ) ) << "   " << what << endl;
 if( ! ok )
  ++failed;
 }

/*--------------------------------------------------------------------------*/

int main( void )
{
 if( ! Solver::has_Solver( "HiGHSMILPSolver" ) ) {
  cout << "HiGHSMILPSolver is not in this build: nothing to do" << endl;
  return( 77 );
  }

 // f( x ) = max{ - x , - 10 }, convex, with the global lower bound - 10
 auto root = new AbstractBlock();
 auto x = new std::vector< ColVariable >( 1 );
 root->add_static_variable( *x , "x" );
 ( *x )[ 0 ].set_value( 0 );

 MultiVector A = { { -1.0 } , { 0.0 } };
 RealVector c = { 0.0 , -10.0 };
 PolyhedralFunction::VarVector vars = { & ( *x )[ 0 ] };
 auto PF = new PolyhedralFunction( std::move( vars ) , std::move( A ) ,
                                   std::move( c ) , -10.0 , true );
 auto obj = new FRealObjective( root , PF );
 obj->set_sense( Objective::eMin , eNoMod );
 root->set_objective( obj , eNoMod );

 auto bsc = dynamic_cast< BlockSolverConfig * >(
                       Configuration::deserialize( "BSPar-inexact.txt" ) );
 if( ! bsc ) {
  cerr << "Error: BSPar-inexact.txt does not hold a BlockSolverConfig"
       << endl;
  return( 1 );
  }
 bsc->apply( root );

 auto bs = dynamic_cast< BundleSolver * >(
                              root->get_registered_solvers().front() );
 const auto st = bs->compute( false );
 const double lb = bs->get_lb();
 const double ub = bs->get_ub();
 cout << "status " << st << ", x = " << ( *x )[ 0 ].get_value()
      << ", value " << ub << ", lower bound " << lb << endl;

 check( lb <= -10 + 1e-6 , "no lower bound above the minimum" );
 check( ( st != Solver::kOK ) || ( ub <= -10 + 1e-5 ) ,
	"no stop with kOK away from the minimum" );

 bsc->clear();
 bsc->apply( root );
 delete bsc;
 delete root;

 if( failed )
  cout << RED( KO ) << "   " << failed << " checks failed" << endl;
 else
  cout << GREEN( ok ) << "   all checks passed" << endl;

 return( failed ? 1 : 0 );
 }

/*--------------------------------------------------------------------------*/
/*---------------------- End File test_inexact_master.cpp ------------------*/
/*--------------------------------------------------------------------------*/
