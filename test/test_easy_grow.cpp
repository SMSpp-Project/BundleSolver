/*--------------------------------------------------------------------------*/
/*---------------------- File test_easy_grow.cpp ---------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Test of an easy component whose inner Block is a restriction of its
 * problem, grown along the way (bit 5 of intDoEasy), that a fixing empties
 * while the problem is not empty.
 *
 * The problem is the Lagrangian Dual of
 * \f[
 *   \min \{ - x_1 - x_2 \,:\, x_1 + x_2 \leq 1 \,,\; x \in X \} \; , \quad
 *   X = \{ ( 0 , 0 ) \, , \, ( 1 , 1 ) \, , \, ( 0 , 1 ) \} \; ,
 * \f]
 * with the row relaxed by \f$ y \geq 0 \f$: the easy component is the
 * LagBFunction of the term \f$ y ( x_1 + x_2 ) \f$, and \f$ - y \f$ is a hard
 * one, as LagrangianDualSolver writes the right-hand side of a relaxed row
 * (the Master Problem has no constant term for the coupling of an easy
 * component). The inner Block describes the convex hull of the points of X it
 * knows as the convex combinations of its columns, \f$ x = \sum_j s_j w_j \f$
 * with \f$ \sum_j w_j = 1 \f$ and \f$ w \geq 0 \f$, and it starts with the
 * columns (0, 0) and (1, 1); it gets a new column for each point of X written
 * in x [see ColumnBlock::generate_dynamic_variables()], and its inner Solver
 * gives the best point of X within the box of x. The cases are
 *
 * - x in [ 0 , 1 ]^2: the optimum is -1, at y = 1, and the oracle never
 *   gives the point (0, 1), which ties with the others there;
 *
 * - x fixed to (0, 1): the optimum is -1, while no column of the inner
 *   Block is (0, 1), which makes it empty and the Master Problem unbounded;
 *   BundleSolver has to grow it at the stability centre and find the
 *   optimum rather than return kUnbounded;
 *
 * - x fixed to (1, 0), not in X: the problem is infeasible, the inner
 *   Solver says so once the empty Master Problem has had the easy component
 *   grown, and BundleSolver has to return kUnbounded.
 *
 * The configuration of BundleSolver is read from BSPar-easy-grow.txt, that
 * of its master problem from MPBCfg.txt; the master problems are Gurobi's.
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
#include <list>
#include <set>
#include <sstream>
#include <string>
#include <vector>

#include "AbstractBlock.h"

#include "BlockSolverConfig.h"

#include "ColVariable.h"

#include "FRealObjective.h"

#include "FRowConstraint.h"

#include "LagBFunction.h"

#include "LinearFunction.h"

#include "OneVarConstraint.h"

#include "PolyhedralFunction.h"

#include "Solver.h"

#include "BundleSolver.h"

/*--------------------------------------------------------------------------*/

using namespace std;
using namespace SMSpp_di_unipi_it;

#define RED( x )   "\x1B[31m" #x "\033[0m"
#define GREEN( x ) "\x1B[32m" #x "\033[0m"

static int failed = 0;

/// the points of X, as 2 x_1 + x_2: (0, 0), (1, 1) and (0, 1)
static const std::vector< int > X = { 0 , 3 , 1 };

/// what the log says when the easy components grow [see BundleSolver]
static const std::string GROW = "the easy components grow";

/*--------------------------------------------------------------------------*/

static void check( bool ok , const std::string & what )
{
 cout << ( ok ? GREEN( ok ) : RED( KO ) ) << "   " << what << endl;
 if( ! ok )
  ++failed;
 }

/*--------------------------------------------------------------------------*/
/// tells the Block whose groups are groups that the container c of the
/// last of them is its own, which it then deletes [see
/// BaseGroup::set_storage_deleter()]

template< class C >
static void owned( const Vec_Group & groups , C * c )
{
 groups.back()->set_storage_deleter( [ c ]( void ) { delete c; } );
 }

/*--------------------------------------------------------------------------*/
/*--------------------------- CLASS ColumnBlock ----------------------------*/
/*--------------------------------------------------------------------------*/
/// the inner Block: x as a convex combination of the columns it knows

class ColumnBlock : public AbstractBlock {
 public:

 ColumnBlock( void ) : AbstractBlock() {
  x = new std::vector< ColVariable >( 2 );
  for( auto & xi : *x )
   xi.is_positive( false , eNoMod );
  add_static_variable( *x , "x" );
  owned( get_static_variable_groups() , x );

  box = new std::vector< BoxConstraint >( 2 );
  for( int i = 0 ; i < 2 ; ++i ) {
   ( *box )[ i ].set_variable( & ( *x )[ i ] , eNoMod );
   ( *box )[ i ].set_lhs( 0 , eNoMod );
   ( *box )[ i ].set_rhs( 1 , eNoMod );
   }
  add_static_constraint( *box , "box" );
  owned( get_static_constraint_groups() , box );

  // the convexity row and x_i - sum_j s_ji w_j = 0, with no column yet
  rows = new std::vector< FRowConstraint >( 3 );
  ( *rows )[ 0 ].set_function( new LinearFunction() , eNoMod );
  ( *rows )[ 0 ].set_both( 1 , eNoMod );
  for( int i = 0 ; i < 2 ; ++i ) {
   ( *rows )[ i + 1 ].set_function( new LinearFunction(
    LinearFunction::v_coeff_pair{ { & ( *x )[ i ] , 1 } } ) , eNoMod );
   ( *rows )[ i + 1 ].set_both( 0 , eNoMod );
   }
  add_static_constraint( *rows , "rows" );
  owned( get_static_constraint_groups() , rows );

  w = new std::list< ColVariable >;
  add_dynamic_variable( *w , "w" );
  owned( get_dynamic_variable_groups() , w );

  auto obj = new FRealObjective( this , new LinearFunction(
   LinearFunction::v_coeff_pair{ { & ( *x )[ 0 ] , -1 } ,
                                 { & ( *x )[ 1 ] , -1 } } ) );
  obj->set_sense( Objective::eMin , eNoMod );
  set_objective( obj , eNoMod );

  // with a Modification, which makes the rows active in the column [see
  // FRowConstraint], no Solver being there yet to see it
  add_column( 0 );
  add_column( 3 );
  }

 ~ColumnBlock() override {
  const auto obj = get_objective();
  reset_objective();
  delete obj;
  }

 /// a column for the point of X written in x, if it has none yet
 void generate_dynamic_variables( Configuration * dyvv = nullptr ) override {
  const auto x1 = ( *x )[ 0 ].get_value();
  const auto x2 = ( *x )[ 1 ].get_value();
  for( auto v : { x1 , x2 } )
   if( ( std::abs( v ) > 1e-9 ) && ( std::abs( v - 1 ) > 1e-9 ) )
    return;  // a convex combination, not a point
  add_column( 2 * int( std::round( x1 ) ) + int( std::round( x2 ) ) );
  }

 std::vector< ColVariable > * x = nullptr;     ///< the variables
 std::vector< BoxConstraint > * box = nullptr; ///< the box of x
 std::vector< FRowConstraint > * rows = nullptr;
 std::list< ColVariable > * w = nullptr;       ///< the columns
 std::set< int > cols;                         ///< the points of them

 private:

 void add_column( int p , ModParam issueMod = eModBlck ) {
  if( ! cols.insert( p ).second )
   return;
  std::list< ColVariable > nw( 1 );
  nw.back().is_positive( true , eNoMod );
  auto c = & nw.back();
  add_dynamic_variables( *w , nw , issueMod );
  static_cast< LinearFunction * >( ( *rows )[ 0 ].get_function() )->
   add_variable( c , 1 , issueMod );
  for( int i = 0 ; i < 2 ; ++i )
   if( ( p >> ( 1 - i ) ) & 1 )
    static_cast< LinearFunction * >( ( *rows )[ i + 1 ].get_function() )->
     add_variable( c , -1 , issueMod );
  }
 };

/*--------------------------------------------------------------------------*/
/*-------------------------- CLASS ColumnOracle ----------------------------*/
/*--------------------------------------------------------------------------*/
/// the inner Solver: the best point of X in the box of x, the first of X
/// among the ties

class ColumnOracle : public Solver {
 public:

 int compute( bool changedvars = true ) override {
  auto cb = static_cast< ColumnBlock * >( f_Block );
  auto lf = static_cast< LinearFunction * >(
   static_cast< FRealObjective * >( cb->get_objective() )->get_function() );
  double c[ 2 ] = { 0 , 0 };
  for( const auto & [ var , coeff ] : lf->get_v_var() )
   for( int i = 0 ; i < 2 ; ++i )
    if( var == & ( *cb->x )[ i ] )
     c[ i ] = coeff;

  f_val = Inf< double >();
  for( auto p : X ) {
   const double v[ 2 ] = { double( p >> 1 ) , double( p & 1 ) };
   bool in = true;
   for( int i = 0 ; i < 2 ; ++i )
    if( ( v[ i ] < ( *cb->box )[ i ].get_lhs() ) ||
        ( v[ i ] > ( *cb->box )[ i ].get_rhs() ) )
     in = false;
   if( ! in )
    continue;
   const double val = c[ 0 ] * v[ 0 ] + c[ 1 ] * v[ 1 ] +
                      lf->get_constant_term();
   if( val < f_val ) {
    f_val = val;
    f_best = p;
    }
   }
  return( f_val < Inf< double >() ? kOK : kInfeasible );
  }

 OFValue get_var_value( void ) override { return( f_val ); }
 OFValue get_lb( void ) override { return( f_val ); }
 OFValue get_ub( void ) override { return( f_val ); }
 bool has_var_solution( void ) override { return( f_val < Inf< double >() ); }

 void get_var_solution( Configuration * solc = nullptr ) override {
  auto cb = static_cast< ColumnBlock * >( f_Block );
  ( *cb->x )[ 0 ].set_value( f_best >> 1 );
  ( *cb->x )[ 1 ].set_value( f_best & 1 );
  }

 void add_Modification( sp_Mod & mod ) override {}

 SMSpp_insert_in_factory_h;

 private:

 double f_val = Inf< double >();
 int f_best = 0;
 };

SMSpp_insert_in_factory_cpp_0( ColumnOracle );

/*--------------------------------------------------------------------------*/

int main( int argc , char ** argv )
{
 if( ! Solver::has_Solver( "GRBMILPSolver" ) ) {
  std::cout << "GRBMILPSolver is not in this build: nothing to do"
            << std::endl;
  return( 77 );
  }

 const bool verbose = ( argc > 1 );

 auto root = new AbstractBlock();
 auto y = new ColVariable();
 y->is_positive( true , eNoMod );  // the multiplier of a <= row
 y->is_unitary( false , eNoMod );
 root->add_static_variable( *y , "y" );
 owned( root->get_static_variable_groups() , y );

 auto inner = new ColumnBlock();
 auto oracle = new ColumnOracle();
 inner->register_Solver( oracle );

 // the term y ( x_1 + x_2 ) of the relaxed row
 auto lbf = new LagBFunction( inner );
 LagBFunction::v_dual_pair dp;
 dp.emplace_back( y , new LinearFunction(
  LinearFunction::v_coeff_pair{ { & ( *inner->x )[ 0 ] , 1 } ,
                                { & ( *inner->x )[ 1 ] , 1 } } ) );
 lbf->set_dual_pairs( std::move( dp ) );

 auto easy = new AbstractBlock( root );
 auto eobj = new FRealObjective( easy , lbf );
 eobj->set_sense( Objective::eMax , eNoMod );
 easy->set_objective( eobj , eNoMod );
 root->add_nested_Block( easy );

 // the right-hand side of the relaxed row: the hard component - y
 auto hard = new AbstractBlock( root );
 auto PF = new PolyhedralFunction( PolyhedralFunction::VarVector{ y } ,
                                   PolyhedralFunction::MultiVector{ { -1 } } ,
                                   PolyhedralFunction::RealVector{ 0 } ,
                                   1e+6 , false );
 auto hobj = new FRealObjective( hard , PF );
 hobj->set_sense( Objective::eMax , eNoMod );
 hard->set_objective( hobj , eNoMod );
 root->add_nested_Block( hard );

 auto bsc = dynamic_cast< BlockSolverConfig * >(
                     Configuration::deserialize( "BSPar-easy-grow.txt" ) );
 if( ! bsc ) {
  cerr << "Error: BSPar-easy-grow.txt does not hold a BlockSolverConfig"
       << endl;
  return( 1 );
  }
 bsc->apply( root );
 auto slvr = root->get_registered_solvers().front();

 const auto solve = [ & ]( double & val , std::string & log ) {
  std::ostringstream os;
  slvr->set_log( &os );
  const int st = slvr->compute( false );
  val = slvr->get_var_value();
  log = os.str();
  if( verbose )
   cout << log << endl;
  return( st );
  };

 const auto fix = [ & ]( double x1 , double x2 ) {
  ( *inner->box )[ 0 ].set_both( x1 );
  ( *inner->box )[ 1 ].set_both( x2 );
  };

 double val;
 std::string log;

 int st = solve( val , log );
 check( ( st == Solver::kOK ) && ( std::abs( val + 1 ) <= 1e-6 ) ,
        "x in the box: status " + std::to_string( st ) + ", value " +
        std::to_string( val ) );
 check( ! inner->cols.count( 1 ) , "no column (0, 1) after the first solve" );

 fix( 0 , 1 );
 st = solve( val , log );
 check( ( st == Solver::kOK ) && ( std::abs( val + 1 ) <= 1e-6 ) ,
        "x fixed to (0, 1): status " + std::to_string( st ) + ", value " +
        std::to_string( val ) );
 check( log.find( GROW ) != std::string::npos ,
        "x fixed to (0, 1): the easy component grown at the centre" );
 check( inner->cols.count( 1 ) , "x fixed to (0, 1): column (0, 1) added" );

 fix( 1 , 0 );
 st = solve( val , log );
 check( st == Solver::kUnbounded ,
        "x fixed to (1, 0), not in X: status " + std::to_string( st ) );
 check( log.find( GROW ) != std::string::npos ,
        "x fixed to (1, 0): the easy component grown at the centre" );

 bsc->clear();
 bsc->apply( root );
 delete bsc;

 inner->unregister_Solver( oracle );
 delete oracle;

 // the LagBFunction owns its inner Block; the Objective of easy only
 // clear()s its Function when the Block goes, hence it is deleted here
 eobj->set_function( nullptr , eNoMod , true );
 delete root;

 if( failed )
  cout << failed << " check(s) failed" << endl;
 return( failed ? 1 : 0 );
 }

/*--------------------------------------------------------------------------*/
/*---------------------- End File test_easy_grow.cpp -----------------------*/
/*--------------------------------------------------------------------------*/
