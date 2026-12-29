/*--------------------------------------------------------------------------*/
/*------------------------ File test_trgt_mng.cpp --------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Test of what the parameter intTrgtMng of BundleSolver gives to a component
 * before it is computed, i.e., the two cutoffs and the accuracy, against the
 * formulae in its documentation, and of the value of the model that they
 * depend on [see MasterProblemBlock::get_model_values()], in all the forms
 * of the master problem, against that of its rows and of its bounds. The
 * state of the BundleSolver is written by the test, and nothing is solved:
 * the AccSolver of MPBCfg-accuracy.txt is there because the master problem
 * has to have a Solver.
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
#include <iostream>
#include <string>
#include <vector>

#include "AbstractBlock.h"
#include "BundleSolver.h"
#include "FRealObjective.h"
#include "PolyhedralFunction.h"

/*--------------------------------------------------------------------------*/

using namespace std;
using namespace SMSpp_di_unipi_it;

#define RED( x )   "\x1B[31m" #x "\033[0m"
#define GREEN( x ) "\x1B[32m" #x "\033[0m"

static constexpr double INF = Inf< double >();

static int failed = 0;

/*--------------------------------------------------------------------------*/

static void check( bool ok , const std::string & what )
{
 cout << ( ok ? GREEN( ok ) : RED( KO ) ) << "   " << what << endl;
 if( ! ok )
  ++failed;
 }

/*--------------------------------------------------------------------------*/

static bool same( double a , double b )
{
 return( ( a == b ) || ( std::abs( a - b ) <= 1e-12 *
                         std::max( 1.0 , std::abs( b ) ) ) );
 }

/*--------------------------------------------------------------------------*/

/// a Solver that solves nothing

class AccSolver : public CDASolver
{
 public:

 int compute( bool = true ) override { return( kError ); }

 void get_var_solution( Configuration * = nullptr ) override {}

 void get_dual_solution( Configuration * = nullptr ) override {}

 private:

 SMSpp_insert_in_factory_h;
 };

SMSpp_insert_in_factory_cpp_0( AccSolver );

/*--------------------------------------------------------------------------*/

/// a PolyhedralFunction that records what it is given

class RecFunction : public PolyhedralFunction
{
 public:

 using PolyhedralFunction::PolyhedralFunction;

 using PolyhedralFunction::set_par;

 void set_par( idx_type par , double value ) override {
  switch( par ) {
   case( dblLwCutOff ): lw = value;  break;
   case( dblUpCutOff ): up = value;  break;
   case( dblRelAcc ):   acc = value; break;
   }
  PolyhedralFunction::set_par( par , value );
  }

 double lw = 0;
 double up = 0;
 double acc = 0;
 };

/*--------------------------------------------------------------------------*/

/// a BundleSolver in the state of the test: two components of value 100 and
/// 1 at the centre, v* = -10 in equal parts, Delta* = 6 with t = 1, and
/// Delta* = 8 with t* = 2

class OpenBundleSolver : public BundleSolver
{
 public:

 /// what is given to component k when the total value at the trial point is
 /// between low and high, something having been inserted or not
 void give( Index k , double low , double high , bool insrtd ) {
  RifeqFi = true;
  UpRifFi = { 100 , 1 , 101 };
  UpFiLmb = UpRifFi;
  vStar = { -5 , -5 , -10 };
  DST = 4;
  Sigma = 2;
  DSTS = 6;
  tStar = 2;
  f_t_step = 1;
  UpTrgt = 101 - ( 1 - m2 ) * 10;
  LwTrgt = m1 > 0 ? 101 - 10 + m1 * 6 : 101 - ( 1 + m1 ) * 10;
  LwFiLmb1.assign( 3 , low / 2 );
  LwFiLmb1.back() = low;
  UpFiLmb1.assign( 3 , high / 2 );
  UpFiLmb1.back() = high;
  f_insrtd = insrtd;
  SetupFiLambda1( k );
  }
 };

/*--------------------------------------------------------------------------*/

static void test_targets( void )
{
 // two components, for the BundleSolver to be there
 auto root = new AbstractBlock();
 auto x = new std::vector< ColVariable >( 1 );
 root->add_static_variable( *x , "x" );
 std::vector< RecFunction * > f;
 for( int k = 0 ; k < 2 ; ++k ) {
  auto sub = new AbstractBlock( root );
  PolyhedralFunction::MultiVector A = { { 1 } , { -1 } };
  PolyhedralFunction::RealVector c = { 0 , 0 };
  f.push_back( new RecFunction( { &(*x)[ 0 ] } , std::move( A ) ,
                                std::move( c ) ) );
  auto obj = new FRealObjective( sub , f.back() );
  obj->set_sense( Objective::eMin , eNoMod );
  sub->set_objective( obj , eNoMod );
  root->add_nested_Block( sub );
  }

 OpenBundleSolver bs;
 bs.set_par( BundleSolver::strMPBSolverCfg ,
             std::string( "MPBCfg-accuracy.txt" ) );
 bs.set_par( Solver::dblRelAcc , 1e-2 );
 bs.set_par( BundleSolver::dblMPAcc , 0.5 );
 bs.set_par( BundleSolver::dblm1 , 0.1 );
 bs.set_par( BundleSolver::dblm2 , 0.9 );
 root->register_Solver( &bs );

 auto given = [ & ]( int k , double lw , double up , double acc ,
                     const std::string & what ) {
  const bool ok = same( f[ k ]->lw , lw ) && same( f[ k ]->up , up ) &&
                  same( f[ k ]->acc , acc );
  if( ! ok )
   cout << "cutoffs " << f[ k ]->lw << " , " << f[ k ]->up << " accuracy "
        << f[ k ]->acc << " instead of " << lw << " , " << up << " , "
        << acc << endl;
  check( ok , what );
  };

 // each component is worth 1/2: with v* = -5 its cutoffs are F_k - 5 plus
 // m2 * 10 / 2 = 4.5 and m1 * 6 / 2 = 0.3
 bs.set_par( BundleSolver::intTrgtMng , 7 );
 bs.give( 0 , -INF , INF , false );
 given( 0 , 95.3 , 99.5 , 0.042 , "the cutoffs of the first component" );
 bs.give( 1 , -INF , INF , false );
 given( 1 , -3.7 , 0.5 , 4.2 , "those of the second one" );

 // with m1 <= 0 the lower target is a fraction of v*
 bs.set_par( BundleSolver::dblm1 , -0.1 );
 bs.give( 0 , -INF , INF , false );
 given( 0 , 95.5 , 99.5 , 0.04 , "the lower cutoff with m1 < 0" );
 bs.set_par( BundleSolver::dblm1 , 0.1 );

 // the step is a null one, but not until something is inserted
 bs.give( 0 , 95 , INF , false );
 given( 0 , 95.3 , 99.5 , 0.042 , "the NS test alone decides nothing" );
 bs.give( 0 , 95 , INF , true );
 given( 0 , -INF , INF , 100 , "a null step: no cutoff" );
 bs.give( 0 , -INF , 99 , false );
 given( 0 , -INF , INF , 100 , "a serious step: no cutoff" );

 // the accuracy alone: half of the share ( 1 - 0.5 ) 0.9 - 0.1 = 0.35 of
 // the oracles, scaled by t / t* = 0.5 and by the value of the component,
 // for each unit of Delta*; with nothing left to the master the share is
 // the margin 0.8
 bs.set_par( BundleSolver::intTrgtMng , 8 );
 f[ 0 ]->lw = f[ 1 ]->lw = -INF;
 f[ 0 ]->up = f[ 1 ]->up = INF;
 bs.give( 0 , -INF , INF , false );
 given( 0 , -INF , INF , 7e-3 , "the accuracy of the first component" );
 bs.give( 1 , -INF , INF , false );
 given( 1 , -INF , INF , 0.7 , "that of the second one" );
 bs.set_par( BundleSolver::dblMPAcc , 0.0 );
 bs.give( 0 , -INF , INF , false );
 given( 0 , -INF , INF , 1.6e-2 , "nothing is left to the master" );
 bs.set_par( BundleSolver::dblMPAcc , 0.5 );

 // the accuracy required being 101, more than Delta*
 bs.set_par( Solver::dblRelAcc , 1.0 );
 bs.give( 0 , -INF , INF , false );
 given( 0 , -INF , INF , 0.088375 , "the least accuracy" );
 bs.give( 1 , -INF , INF , false );
 given( 1 , -INF , INF , 8.8375 , "that of the second component" );

 root->unregister_Solver( &bs );
 delete root;

 }  // end( test_targets )

/*--------------------------------------------------------------------------*/

/// max{ x_1 , x_2 + 1 } and max{ 3 - x_1 - x_2 , 2.5 }, the latter with 2.5
/// as lower bound, plus x_1 / 2 + x_2, whose values at ( 1 , 2 ) are said to
/// be 5 and 4: at ( 3 , 1 ) the model is 3 - 5 and 2.5 - 4

static void test_values( bool primal , bool convex , int form )
{
 MasterProblemBlock mpb;
 mpb.set_v2_form( form );
 mpb.configure( primal , 8 , 2 , 2 , {} , {} ,
                MasterProblemBlock::kProximal , convex );
 mpb.generate_abstract_variables();
 mpb.generate_abstract_constraints();
 mpb.set_linear_part( { 0.5 , 1 } );
 mpb.generate_objective();
 mpb.set_t( 1 );
 mpb.set_reference( { 1 , 2 } , { 5 , 4 } );
 const std::string name = std::string( primal ? "primal" : "dual" ) +
                          ( convex ? "" : ", other sense" ) +
                          ( form ? ", iterate form" : "" );
 const std::vector< double > d = { 2 , -1 };

 auto are = [ & ]( double v0 , double v1 , double tot ,
                   const std::string & what ) {
  std::vector< double > v;
  mpb.get_model_values( v , d );
  const bool ok = ( v.size() == 3 ) && same( v[ 0 ] , v0 ) &&
                  same( v[ 1 ] , v1 ) && same( v[ 2 ] , tot );
  if( ! ok )
   for( auto vk : v )
    cout << vk << " ";
  check( ok , name + ": " + what );
  };

 mpb.add_cut( 0 , 0 , { 1 , 0 } , 0 , false );
 are( -2 , -INF , -INF , "a component with no model" );
 mpb.add_cut( 0 , 1 , { 0 , 1 } , 1 , false );
 mpb.add_cut( 1 , 2 , { -1 , -1 } , 3 , false );
 are( -2 , -5 , -7 , "the rows" );
 mpb.set_LB( 1 , 2.5 );
 are( -2 , -1.5 , -3.5 , "the bound of a component" );
 // relative to the value at ( 1 , 2 ), which is 5 + 4 + 2.5, save in the
 // iterate form of the primal
 const double F = ( primal && form ) ? 11.5 : 0;
 mpb.set_global_LB( F - 5 );
 are( -2 , -1.5 , -3.5 , "a global bound below the model" );
 mpb.set_global_LB( F - 3 );
 are( -2 , -1.5 , -3 , "a global bound above the model" );
 }

/*--------------------------------------------------------------------------*/
/*-------------------------------- main() ----------------------------------*/
/*--------------------------------------------------------------------------*/

int main( void )
{
 test_targets();

 for( bool primal : { true , false } )
  for( bool convex : { true , false } )
   for( int form : { 0 , 1 } )
    test_values( primal , convex , form );

 cout << ( failed ? RED( Shit happened!! ) : GREEN( All tests passed!! ) )
      << endl;

 return( failed ? 1 : 0 );

 }  // end( main )

/*--------------------------------------------------------------------------*/
/*---------------------- End File test_trgt_mng.cpp ------------------------*/
/*--------------------------------------------------------------------------*/
