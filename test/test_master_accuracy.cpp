/*--------------------------------------------------------------------------*/
/*-------------------- File test_master_accuracy.cpp -----------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Test of the parameter dblMPAcc of BundleSolver, the error allowed on the
 * master problem as a fraction of the accuracy required to the BundleSolver:
 * its default, its name in both directions, the values it refuses, the
 * dblAbsAcc and dblFAccSol that the Solver of the master problem is given
 * while its dblRelAcc is left alone [see BundleSolver::set_master_accuracy()
 * and tighten_master()], and when the solution of the master problem is too
 * inexact for the step to be decided [see BundleSolver::master_inexact()].
 * That Solver, the AccSolver of MPBCfg-accuracy.txt, only records the
 * accuracies, and nothing is solved.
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

#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>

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

/// a Solver that solves nothing: it has its own dblRelAcc, dblAbsAcc and
/// dblFAccSol, and a tightest value for the latter

class AccSolver : public CDASolver
{
 public:

 static constexpr double kMinF = 1e-9;  ///< the tightest dblFAccSol

 int compute( bool = true ) override { return( kError ); }

 void get_var_solution( Configuration * = nullptr ) override {}

 void get_dual_solution( Configuration * = nullptr ) override {}

 [[nodiscard]] double get_dflt_dbl_par( idx_type par ) const override {
  switch( par ) {
   case( dblRelAcc ):  return( 1e-4 );
   case( dblAbsAcc ):  return( 1e-3 );
   case( dblFAccSol ): return( 1e-6 );
   }
  return( CDASolver::get_dflt_dbl_par( par ) );
  }

 using CDASolver::set_par;

 void set_par( idx_type par , double value ) override {
  switch( par ) {
   case( dblRelAcc ):  rel = value;                       return;
   case( dblAbsAcc ):  abs = value;                       return;
   case( dblFAccSol ): fea = std::max( value , kMinF );   return;
   }
  CDASolver::set_par( par , value );
  }

 [[nodiscard]] double get_dbl_par( idx_type par ) const override {
  switch( par ) {
   case( dblRelAcc ):  return( rel );
   case( dblAbsAcc ):  return( abs );
   case( dblFAccSol ): return( fea );
   }
  return( CDASolver::get_dbl_par( par ) );
  }

 double rel = 1e-4;
 double abs = 1e-3;
 double fea = 1e-6;

 private:

 SMSpp_insert_in_factory_h;
 };

SMSpp_insert_in_factory_cpp_0( AccSolver );

/*--------------------------------------------------------------------------*/

/// a BundleSolver whose master problem and state can be reached

class OpenBundleSolver : public BundleSolver
{
 public:

 MasterProblemBlock * master( void ) { return( MasterPB ); }

 /// what is done before each master problem, with the value of the function
 /// at the centre
 void set_accuracy( double fi ) {
  if( MasterPB )
   UpFiLmb.back() = fi;
  set_master_accuracy();
  }

 /// what is done when the error of the master problem, viol for the
 /// violation of the linearizations plus gap, is more than tol
 bool tighten( double viol , double gap = 0 , double tol = 1e-3 ) {
  f_mp_viol = viol;
  f_mp_gap = gap;
  f_MP_tol = tol;
  return( tighten_master() );
  }

 /// what is done at the beginning of compute()
 void restart( void ) {
  f_MP_feas = 1;
  f_MP_abs = f_MP_prev = INFshift;
  f_MP_least = 0;
  }

 /// whether the master is too inexact with Delta* == delta, t == ratio t*
 /// and the given errors
 bool inexact( double delta , double viol , double gap , double ratio = 1 ,
               double v = -1 ) {
  RifeqFi = true;
  UpRifFi.assign( 2 , 0 );
  vStar.assign( 2 , v );
  DST = Sigma = delta / 2;
  f_t_step = ratio * std::abs( tStar );
  f_mp_viol = viol;
  f_mp_gap = gap;
  return( master_inexact() );
  }

 /// whether the stopping test holds at a centre with value 0 for
 /// D*_t( z* ) == d, Sigma* == sigma, || z* || == z, t == t* and the gap of
 /// the master, sigma being what its value says
 bool optimal( double d , double sigma , double z , double gap ) {
  RifeqFi = true;
  UpFiLmb.back() = UpRifFi.back() = 0;
  vStar.assign( 2 , - 2 * d - sigma );
  Prevt = std::numeric_limits< double >::quiet_NaN();
  DST = DSTS = d;
  Sigma = sigma;
  NrmZ = NrmZ2 = z;
  NrmZFctr = 1;
  t = f_t_step = std::abs( tStar );
  f_mp_gap = gap;
  f_z_err = gap > 0 ? std::sqrt( 2 * t * gap ) / t : 0;
  return( IsOptimal() );
  }

 /// the error that inexact() allows
 [[nodiscard]] double allowed( void ) const { return( f_MP_tol ); }
 };

/*--------------------------------------------------------------------------*/

static bool refused( BundleSolver & bs , double value )
{
 try {
  bs.set_par( BundleSolver::dblMPAcc , value );
  }
 catch( const std::invalid_argument & ) {
  return( true );
  }
 return( false );
 }

/*--------------------------------------------------------------------------*/

/// checks the three accuracies that the Solver of the master has

static void check_acc( const AccSolver & slv ,
                       const std::array< double , 3 > & expected ,
                       const std::string & what )
{
 auto same = []( double a , double b ) {
  return( ( a == b ) || ( std::abs( a - b ) <= 1e-12 * std::abs( b ) ) );
  };
 const bool ok = same( slv.rel , expected[ 0 ] ) &&
                 same( slv.abs , expected[ 1 ] ) &&
                 same( slv.fea , expected[ 2 ] );
 if( ! ok )
  cout << "relative " << slv.rel << " absolute " << slv.abs
       << " feasibility " << slv.fea << endl;
 check( ok , what );
 }

/*--------------------------------------------------------------------------*/
/*-------------------------------- main() ----------------------------------*/
/*--------------------------------------------------------------------------*/

int main( void )
{
 OpenBundleSolver bs;
 const auto idx = BundleSolver::dblMPAcc;

 // the parameter
 check( bs.get_dflt_dbl_par( idx ) == 0.5 , "the default is 0.5" );
 check( bs.get_dbl_par( idx ) == 0.5 , "a new BundleSolver has the default" );
 check( bs.dbl_par_str2idx( "dblMPAcc" ) == idx , "name to index" );
 check( bs.dbl_par_idx2str( idx ) == "dblMPAcc" , "index to name" );
 check( idx < bs.get_num_dbl_par() , "the index is among the parameters" );
 check( refused( bs , -0.1 ) , "a negative value is refused" );
 check( refused( bs , INF ) , "an infinite value is refused" );
 check( refused( bs , std::numeric_limits< double >::quiet_NaN() ) ,
        "NaN is refused" );
 check( bs.get_dbl_par( idx ) == 0.5 , "a refused value changes nothing" );

 // min max{ x , - x }, for the master problem to be there
 auto root = new AbstractBlock();
 auto x = new std::vector< ColVariable >( 1 );
 root->add_static_variable( *x , "x" );
 auto sub = new AbstractBlock( root );
 PolyhedralFunction::MultiVector A = { { 1 } , { -1 } };
 PolyhedralFunction::RealVector c = { 0 , 0 };
 auto obj = new FRealObjective( sub ,
          new PolyhedralFunction( { &(*x)[ 0 ] } , std::move( A ) ,
                                  std::move( c ) ) );
 obj->set_sense( Objective::eMin , eNoMod );
 sub->set_objective( obj , eNoMod );
 root->add_nested_Block( sub );

 bs.set_par( BundleSolver::strMPBSolverCfg ,
             std::string( "MPBCfg-accuracy.txt" ) );
 bs.set_accuracy( 0 );   // no master problem yet: nothing to do
 root->register_Solver( &bs );
 auto & slv = *static_cast< AccSolver * >(
                       bs.master()->get_registered_solvers().front() );

 // the Solver has 1e-4, 1e-3 and 1e-6 - - - - - - - - - - - - - - - - - - -
 auto set = [ & ]( double rel , double abs , double factor ) {
  bs.set_par( Solver::dblRelAcc , rel );
  bs.set_par( Solver::dblAbsAcc , abs );
  bs.set_par( BundleSolver::dblMPAcc , factor );
  };

 set( 1e-6 , INF , 0.5 );
 bs.set_accuracy( INF );
 check_acc( slv , { 1e-4 , 1e-3 , 1e-6 } , "no value of the function yet" );
 bs.set_accuracy( -100 );
 check_acc( slv , { 1e-4 , 5e-5 , 1e-6 } , "half of the required accuracy" );
 bs.set_accuracy( 1e+5 );
 check_acc( slv , { 1e-4 , 1e-3 , 1e-6 } ,
            "what the Solver has is not made looser" );
 set( 1e-6 , 1e-5 , 0.5 );
 bs.set_accuracy( 1e+5 );
 check_acc( slv , { 1e-4 , 5e-6 , 1e-6 } , "the absolute accuracy rules" );
 set( 1e-6 , 1e-5 , 0.1 );
 bs.set_accuracy( 1e+5 );
 check_acc( slv , { 1e-4 , 1e-6 , 1e-6 } , "another factor" );
 set( 1e-14 , INF , 0.5 );
 bs.set_accuracy( 10 );
 check_acc( slv , { 1e-4 , 1e-11 , 1e-6 } , "not below 1e-12, relative" );
 set( 1e-6 , INF , 0 );
 bs.set_accuracy( 100 );
 check_acc( slv , { 1e-4 , 1e-3 , 1e-6 } ,
            "0 gives the Solver its own accuracies back" );
 check( ! bs.tighten( 1 ) , "0 leaves the feasibility tolerance alone" );

 // the feasibility tolerance- - - - - - - - - - - - - - - - - - - - - - - -
 set( 1e-6 , INF , 0.5 );
 bs.set_accuracy( 100 );
 check( bs.tighten( 1 ) , "the feasibility tolerance is tightened" );
 check_acc( slv , { 1e-4 , 5e-5 , 1e-7 } , "... by 10" );
 bs.set_accuracy( 100 );
 check_acc( slv , { 1e-4 , 5e-5 , 1e-7 } , "... and it stays so" );
 check( bs.tighten( 0.4 ) && bs.tighten( 0.1 ) , "... and again, twice" );
 check_acc( slv , { 1e-4 , 5e-5 , 1e-9 } , "... down to that of the Solver" );
 check( ! bs.tighten( 0.04 ) , "... which cannot be tightened" );
 bs.restart();
 bs.set_accuracy( 100 );
 check_acc( slv , { 1e-4 , 5e-5 , 1e-6 } , "the next call starts anew" );

 // the gap - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 check( bs.tighten( 0 , 1 ) , "the accuracy on the value is tightened" );
 check_acc( slv , { 1e-4 , 5e-6 , 1e-6 } , "... by 10, and only that" );
 check( bs.tighten( 0.2 , 0.2 ) , "both are" );
 check_acc( slv , { 1e-4 , 5e-7 , 1e-7 } , "... by 10" );
 check( ! bs.tighten( 0.15 , 0.15 ) , "not if it has not been worth it" );
 check_acc( slv , { 1e-4 , 5e-7 , 1e-7 } , "... and nothing changes" );
 check( ! bs.tighten( 0.01 , 0 , 0.2 ) , "... nor for the same error" );
 check( bs.tighten( 1 , 0 , 0.5 ) , "a larger one can still be asked for" );
 bs.restart();
 bs.set_accuracy( 100 );

 // the accuracies given to the Solver of the master by someone else - - - -
 slv.abs = 1e-6;
 slv.fea = 1e-3;
 bs.set_accuracy( 100 );
 check_acc( slv , { 1e-4 , 1e-6 , 1e-3 } , "a tighter value given is kept" );
 set( 1e-9 , INF , 0.5 );
 bs.set_accuracy( 100 );
 check_acc( slv , { 1e-4 , 5e-8 , 1e-3 } ,
            "the value given is not tight enough any more" );
 set( 1e-6 , INF , 0.5 );
 bs.set_accuracy( 100 );
 check_acc( slv , { 1e-4 , 1e-6 , 1e-3 } , "the value given is back" );

 // whether the master is too inexact, eps being 1e-4 and dblMPAcc 0.5 - - -
 bs.restart();
 bs.set_accuracy( 100 );
 check( ! bs.inexact( 1 , 0.4 , 0 ) , "an error of less than half Delta*" );
 check( bs.inexact( 1 , 0.6 , 0 ) , "an error of more than half Delta*" );
 check( bs.inexact( 1 , 0 , 0.6 ) , "... which is the gap" );
 check( bs.inexact( 1 , 0.3 , 0.3 ) , "the two together" );
 check( ! bs.inexact( 1e-6 , 4e-5 , 0 ) , "Delta* smaller than eps" );
 check( bs.inexact( 1e-6 , 6e-5 , 0 ) , "... and too large an error" );
 check( bs.inexact( 1e-6 , 4e-5 , 0 , 0.1 ) , "... with a small t" );
 check( std::abs( bs.allowed() - 5e-6 ) < 1e-12 , "... that scales eps" );
 check( ! bs.inexact( 1e-6 , 4e-5 , 0 , 10 ) , "... but not a large one" );
 check( bs.inexact( 1 , 2 , 0 , 1 , 1 ) , "a model that increases" );
 check( ! bs.inexact( 1 , 2 , 0 , 1 , INF ) , "no model yet" );
 bs.set_par( idx , 0.0 );
 check( ! bs.inexact( 1 , 2 , 0 ) , "0 checks nothing" );

 // what the last master was allowed is asked to the next one - - - - - - - -
 // eps is still 1e-4, dblMPAcc is 0.5, and the Solver has no accuracy of its
 // own; in the dual form, the default, never more than 5e-5
 auto asked = [ & ]( double delta ) {
  check( ! bs.inexact( delta , 0 , 0 ) , "an exact master" );
  bs.set_accuracy( 100 );
  return( slv.abs );
  };
 auto same = []( double a , double b ) {
  return( std::abs( a - b ) <= 1e-12 * std::abs( b ) );
  };
 bs.set_par( idx , 0.5 );
 slv.abs = INF;
 bs.restart();
 bs.set_accuracy( 100 );
 check( same( slv.abs , 5e-5 ) , "dual form: half of eps" );
 check( same( asked( 1e+3 ) , 5e-5 ) , "... also with a large Delta*" );

 root->unregister_Solver( &bs );
 bs.set_par( BundleSolver::intMPPrimal , 1 );
 root->register_Solver( &bs );
 auto & prm = *static_cast< AccSolver * >(
                       bs.master()->get_registered_solvers().front() );
 prm.abs = INF;
 bs.restart();
 bs.set_accuracy( 100 );
 check( same( prm.abs , 5e-5 ) , "primal form: half of eps at the start" );
 check( ! bs.inexact( 1e+3 , 0 , 0 ) , "an exact master" );
 bs.set_accuracy( 100 );
 check( same( prm.abs , 5e+2 ) , "... then half of the last Delta*" );
 check( bs.inexact( 1 , 0 , 10 ) && bs.tighten( 0 , 10 , bs.allowed() ) ,
        "... which may be too much for the next one" );
 check( same( prm.abs , 0.25 ) , "... that is solved again with less" );
 check( ! bs.inexact( 1e-6 , 0 , 0 ) , "an exact master" );
 bs.set_accuracy( 100 );
 check( same( prm.abs , 5e-5 ) , "... and at the end half of eps again" );

 // the stopping test, still with eps == 1e-4 - - - - - - - - - - - - - - -
 bs.set_par( Solver::dblRelAcc , 1e-4 );
 bs.set_par( BundleSolver::dblNZEps , 0.0 );
 check( ! bs.optimal( 0 , 0 , 0 , 0 ) , "no stop with an empty bundle" );
 bs.master()->add_cut( 0 , { 1 } , 0 );
 check( bs.optimal( 1e-5 , 1e-5 , 1e-8 , 0 ) , "an exact master that stops" );
 check( ! bs.optimal( 1e-5 , -1e-2 , 1e-8 , 0 ) ,
        "a negative Sigma* that the gap does not explain" );
 check( bs.optimal( 1e-5 , -1e-2 , 1e-8 , 1e-2 ) ,
        "... and the same that is all of it due to the gap" );
 check( ! bs.optimal( 1e-5 , -1e-2 , 1e-8 , 5e-3 ) ,
        "... or only a part of it" );
 check( ! bs.optimal( 0 , 0 , 0 , 1e-2 ) ,
        "d* = 0 with a large gap proves nothing" );

 root->unregister_Solver( &bs );
 delete root;

 cout << ( failed ? RED( Shit happened!! ) : GREEN( All tests passed!! ) )
      << endl;

 return( failed ? 1 : 0 );

 }  // end( main )

/*--------------------------------------------------------------------------*/
/*------------------ End File test_master_accuracy.cpp ---------------------*/
/*--------------------------------------------------------------------------*/
