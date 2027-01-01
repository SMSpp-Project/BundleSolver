/*--------------------------------------------------------------------------*/
/*---------------------- File test_support_change.cpp ----------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Test of the changes of the Variable of one component of a BundleSolver
 * whose master problem has the supports of the components [see
 * intMPSupports]: a component that gains a Variable that another one has,
 * or loses one that another one keeps, has its rows changed in place [see
 * MasterProblemBlock::add_to_support() and
 * MasterProblemBlock::remove_from_support()], and none of them leaves the
 * master, while without the supports they are reloaded from the global pool
 * of the component, i.e., removed and added again.
 *
 * The problem is \f$ \min \{ f_1( x ) + f_2( x ) \} \f$ (or its concave
 * mirror) with free x, as in var_change_test:
 *
 * - \f$ f_1 = \max \{ | x_0 - 1 | , -10 \} \f$, or
 *   \f$ \max \{ x_0 + x_1 - 1 , - x_0 + x_1 + 1 , -10 \} \f$;
 *
 * - \f$ f_2 = \max \{ x_1 , - x_1 / 2 , - 3 x_1 - 5 \} \f$, or
 *   \f$ \max \{ - 2 x_1 , - x_1 / 2 , x_1 - 3 \} \f$.
 *
 * The changes are:
 *
 * - \f$ f_1 \f$ gains \f$ x_1 \f$, which \f$ f_2 \f$ has already;
 *
 * - \f$ f_1 \f$ loses \f$ x_1 \f$, which \f$ f_2 \f$ keeps;
 *
 * - \f$ f_2 \f$ gains \f$ x_0 \f$, which \f$ f_1 \f$ has already, and which
 *   comes after \f$ x_1 \f$ in \f$ f_2 \f$, i.e., the support of
 *   \f$ f_2 \f$ is not increasing;
 *
 * - \f$ f_1 \f$ gains the new \f$ x_2 \f$ and then \f$ x_1 \f$, in one
 *   GroupModification: the local order of \f$ f_1 \f$ is
 *   \f$ x_0 , x_2 , x_1 \f$, while the master gets \f$ x_1 \f$ first;
 *
 * - \f$ f_1 \f$ loses \f$ x_1 \f$ and \f$ f_2 \f$ gains \f$ x_0 \f$, in one
 *   GroupModification.
 *
 * Each instance is solved before and after the change by four
 * BundleSolver [see BSPar-supports.txt]: with the dual and the primal
 * master, each with and without the supports. The optimal value after the
 * change must be the same with and without the supports (and the known
 * one for the first two changes); the Solver of the master [see
 * MPBCfg-supports.txt] counts the rows removed from the master between the
 * change and the first master problem after it, which must be none with
 * the supports and some without.
 *
 *       ./support_change_test
 *
 * The test is skipped (exit status 77) if GRBMILPSolver is not in the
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
#include <iomanip>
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

using Index = Block::Index;
using MultiVector = PolyhedralFunction::MultiVector;
using RealVector = PolyhedralFunction::RealVector;

#define RED( x )   "\x1B[31m" #x "\033[0m"
#define GREEN( x ) "\x1B[32m" #x "\033[0m"

const double BND = 1e+6;     ///< bound of each component, far from its values
const double TOL = 1e-5;     ///< tolerance on the optimal values

/// the BundleSolver of BSPar-supports.txt
static const char * const SLVR[] = { "dual, supports" , "dual" ,
                                     "primal, supports" , "primal" };

static const char * const CHNG[] = {
 "f_1 gains a Variable of f_2" , "f_1 loses a Variable of f_2" ,
 "f_2 gains a Variable of f_1 after its own" ,
 "f_1 gains a new Variable and one of f_2" ,
 "f_1 loses a Variable of f_2, f_2 gains one of f_1" };

/// the optimal value after each change, NaN if not known
static const double VAL[] = { -1 , -1 , NAN , NAN , NAN };

static int failed = 0;

/*--------------------------------------------------------------------------*/

static void check( bool ok , const std::string & what )
{
 cout << ( ok ? GREEN( ok ) : RED( KO ) ) << "   " << what << endl;
 if( ! ok )
  ++failed;
 }

/*--------------------------------------------------------------------------*/
/// the Solver the master problem is given to: it has it solved by the next
/// one, and it counts the rows removed from the master while Watch is true,
/// which the next compute() sets to false

class SupportProbe : public CDASolver {
 public:
 SupportProbe( void ) : CDASolver() {}
 ~SupportProbe() override = default;

 int compute( bool changedvars = true ) override {
  Watch = false;
  return( real()->compute( changedvars ) );
  }

 bool has_var_solution( void ) override {
  return( real()->has_var_solution() );
  }
 bool is_var_feasible( void ) override {
  return( real()->is_var_feasible() );
  }
 void get_var_solution( Configuration * solc = nullptr ) override {
  real()->get_var_solution( solc );
  }
 bool has_dual_solution( void ) override {
  return( real()->has_dual_solution() );
  }
 bool is_dual_feasible( void ) override {
  return( real()->is_dual_feasible() );
  }
 void get_dual_solution( Configuration * solc = nullptr ) override {
  real()->get_dual_solution( solc );
  }
 OFValue get_var_value( void ) override { return( real()->get_var_value() ); }
 OFValue get_lb( void ) override { return( real()->get_lb() ); }
 OFValue get_ub( void ) override { return( real()->get_ub() ); }

 using CDASolver::set_par;

 void set_par( idx_type par , int value ) override {
  CDASolver::set_par( par , value );
  real()->set_par( par , value );
  }

 void set_par( idx_type par , double value ) override {
  CDASolver::set_par( par , value );
  real()->set_par( par , value );
  }

 void add_Modification( sp_Mod & mod ) override {
  if( Watch )
   Removed += removals( mod.get() );
  }

 // the weights are handled by the Solver that solves the master problem
 bool handles_weight_change( void ) const override { return( true ); }
 bool handles_constraints_weight( void ) const override { return( true ); }

 /// whether the removals are counted
 static inline bool Watch = false;

 /// the Modification that remove rows while Watch is true
 static inline long Removed = 0;

 SMSpp_insert_in_factory_h;

 private:

 CDASolver * real( void ) {
  return( static_cast< CDASolver * >(
	      *std::next( f_Block->get_registered_solvers().begin() ) ) );
  }

 /// the Modification in mod that remove a Variable or a Constraint of the
 /// master: the rows of the dual master are Variable, those of the primal
 /// one Constraint
 static long removals( const Modification * mod ) {
  if( auto gm = dynamic_cast< const VariableGroupMod * >( mod ) )
   if( gm->type() == VariableGroupMod::VariableDeleted )
    return( 1 );
  if( auto gm = dynamic_cast< const GroupModification * >( mod ) ) {
   long n = 0;
   for( const auto & sm : gm->sub_Modifications() )
    n += removals( sm.get() );
   return( n );
   }
  if( auto ad = dynamic_cast< const BlockModAD * >( mod ) )
   return( ad->is_added() ? 0 : 1 );
  return( 0 );
  }
 };

SMSpp_insert_in_factory_cpp_0( SupportProbe );

/*--------------------------------------------------------------------------*/
/// solves one instance with the s-th BundleSolver, before and after the
/// change h, and returns the optimal value after it (NaN if not kOK)

static double run( bool concave , Index s , Index h )
{
 const double sgn = concave ? -1 : 1;
 const std::string inst = std::string( concave ? "max " : "min " )
                          + SLVR[ s ] + ", " + CHNG[ h ];

 auto root = new AbstractBlock();
 auto x = new std::vector< ColVariable >( 3 );
 root->add_static_variable( *x , "x" );

 auto add = [ & ]( PolyhedralFunction::VarVector && vars ,
                   MultiVector && A , RealVector && c ) {
  for( auto & Ai : A )
   for( auto & aij : Ai )
    aij *= sgn;
  for( auto & ci : c )
   ci *= sgn;
  auto sub = new AbstractBlock( root );
  auto PF = new PolyhedralFunction( std::move( vars ) , std::move( A ) ,
                                    std::move( c ) , - sgn * BND ,
                                    ! concave );
  auto obj = new FRealObjective( sub , PF );
  obj->set_sense( concave ? Objective::eMax : Objective::eMin , eNoMod );
  sub->set_objective( obj , eNoMod );
  root->add_nested_Block( sub );
  return( PF );
  };

 const RealVector col = { sgn , sgn , 0 };  // of the Variable that enters
 PolyhedralFunction * f1;
 PolyhedralFunction * f2;
 if( ( h == 1 ) || ( h == 4 ) ) {
  f1 = add( { &(*x)[ 0 ] , &(*x)[ 1 ] } ,
            { { 1 , 1 } , { -1 , 1 } , { 0 , 0 } } , { -1 , 1 , -10 } );
  f2 = add( { &(*x)[ 1 ] } , { { -2 } , { -0.5 } , { 1 } } , { 0 , 0 , -3 } );
  }
 else {
  f1 = add( { &(*x)[ 0 ] } , { { 1 } , { -1 } , { 0 } } , { -1 , 1 , -10 } );
  f2 = add( { &(*x)[ 1 ] } , { { 1 } , { -0.5 } , { -3 } } , { 0 , 0 , -5 } );
  }

 auto bsc = dynamic_cast< BlockSolverConfig * >(
                        Configuration::deserialize( "BSPar-supports.txt" ) );
 if( ! bsc ) {
  cerr << "Error: BSPar-supports.txt does not hold a BlockSolverConfig"
       << endl;
  exit( 1 );
  }
 bsc->apply( root );

 auto slvr = dynamic_cast< BundleSolver * >(
              *std::next( root->get_registered_solvers().begin() , s ) );

 double value = NAN;
 auto solve = [ & ]( const std::string & when ) {
  const auto status = slvr->compute();
  value = sgn * slvr->get_var_value();
  cout << inst << ", " << when << ": status " << status << ", value "
       << value << endl;
  check( status == Solver::kOK , inst + ", " + when + ": kOK" );
  if( status != Solver::kOK )
   value = NAN;
  };

 solve( "before" );
 check( std::abs( value ) <= TOL , inst + ", before: the optimal value" );

 SupportProbe::Removed = 0;
 SupportProbe::Watch = true;
 switch( h ) {
  case( 0 ): f1->add_variable( &(*x)[ 1 ] , col ); break;
  case( 1 ): f1->remove_variable( 1 ); break;
  case( 2 ): f2->add_variable( &(*x)[ 0 ] , col ); break;
  default: {
   const auto chnl = root->open_channel();
   const auto iAM = Observer::make_par( eModBlck , chnl );
   if( h == 3 ) {
    f1->add_variable( &(*x)[ 2 ] , col , iAM );
    f1->add_variable( &(*x)[ 1 ] , col , iAM );
    }
   else {
    f1->remove_variable( 1 , iAM );
    f2->add_variable( &(*x)[ 0 ] , col , iAM );
    }
   root->close_channel( chnl );
   }
  }

 solve( "after" );
 if( ! std::isnan( VAL[ h ] ) )
  check( std::abs( value - VAL[ h ] ) <=
         TOL * std::max( 1.0 , std::abs( VAL[ h ] ) ) ,
         inst + ", after: the optimal value" );

 // with the supports no row leaves the master before the first master
 // problem after the change, without them the changed component is
 // reloaded
 const bool supports = ( s % 2 == 0 );
 cout << inst << ": " << SupportProbe::Removed << " rows removed" << endl;
 check( supports ? ( SupportProbe::Removed == 0 )
                 : ( SupportProbe::Removed > 0 ) ,
        inst + ( supports ? ": no row removed" : ": rows reloaded" ) );

 bsc->clear();
 bsc->apply( root );
 delete bsc;
 delete root;
 return( value );
 }

/*--------------------------------------------------------------------------*/

int main( void )
{
 // the master problems are Gurobi's [see MPBCfg-supports.txt]
 if( ! Solver::has_Solver( "GRBMILPSolver" ) ) {
  std::cout << "GRBMILPSolver is not in this build: nothing to do"
            << std::endl;
  return( 77 );
  }

 cout << std::setprecision( 10 );

 for( bool concave : { false , true } )
  for( Index h = 0 ; h < 5 ; ++h )
   for( Index form = 0 ; form < 2 ; ++form ) {
    const double with = run( concave , 2 * form , h );
    const double without = run( concave , 2 * form + 1 , h );
    check( std::abs( with - without ) <=
           TOL * std::max( 1.0 , std::abs( without ) ) ,
           std::string( concave ? "max " : "min " ) + SLVR[ 2 * form ] +
           ", " + CHNG[ h ] + ": the same value as without supports" );
    }

 if( failed )
  cout << RED( KO ) << "   " << failed << " checks failed" << endl;
 else
  cout << GREEN( ok ) << "   all checks passed" << endl;

 return( failed ? 1 : 0 );
 }

/*--------------------------------------------------------------------------*/
/*-------------------- End File test_support_change.cpp --------------------*/
/*--------------------------------------------------------------------------*/
