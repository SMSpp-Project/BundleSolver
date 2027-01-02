/*--------------------------------------------------------------------------*/
/*--------------------- File test_easy_tminor.cpp --------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Test of the verdict of the easy components at the first master problem,
 * which BundleSolver solves with an empty bundle and t at dbltMinor.
 *
 * The problem is
 * \f[
 *   \max_y \; L( y ) + h( y ) \; , \quad
 *   L( y ) = \min \{ ( 1 + y ) x \,:\, x \in X \} \; , \quad
 *   h( y ) = \min \{ y - y^* \, , \, y^* - y \} \; ,
 * \f]
 * where L() is a LagBFunction whose inner Block is a linear program, hence
 * an easy component that the master problem carries whole, and h() is a
 * concave PolyhedralFunction, a hard component whose bundle is empty at the
 * first master. The cases are
 *
 * - \f$ X = [ 0 , +\infty ) \f$ and the centre \f$ y = 0 \f$: the first
 *   master has a solution at tMinor, and the optimum is 0 at
 *   \f$ y = y^* \f$;
 *
 * - the same with the centre \f$ y = -2 \f$, outside the domain
 *   \f$ y \geq -1 \f$ of L(): the dual master at tMinor is
 *   \f$ \min \{ -x + ( t / 2 ) x^2 \,:\, x \geq 0 \} \f$, whose minimiser
 *   \f$ 1 / t \f$ is enormous, and with dbltMinor 1e-16 Gurobi
 *   declares it unbounded, i.e., the primal master empty, while the master
 *   solved with the previous t has a solution; BundleSolver has to find the
 *   optimum 0 rather than report the problem infeasible;
 *
 * - X empty (\f$ x \geq 0 \f$ and \f$ x \leq -1 \f$), whence
 *   \f$ L( y ) = +\infty \f$ and the problem is unbounded, which the
 *   master says at the first master and once more after t is restored:
 *   BundleSolver has to return kUnbounded, after solving the master again.
 *
 * - \f$ X = [ 0 , +\infty ) \f$ and the centre \f$ y = 0 \f$, but with
 *   h() having no global upper bound, hence a hard component that the first
 *   master sees with no linearization and no bound of its own, and with a
 *   finite dblUpCutOff, which is the global lower bound of the master: the
 *   easy component cannot be scaled, so that the bound row of the dual
 *   master is idle and h() has to keep its fictitious bound, or the first
 *   master is unbounded with no evaluation at all; BundleSolver has to find
 *   the optimum 0 with a cutoff above it and stop with kCutOff at a point
 *   at least as good as one below it.
 *
 * - \f$ X = [ 0 , +\infty ) \f$, the centre \f$ y = -1 \f$, h() with no
 *   global upper bound and no stabilization, i.e., the cutting-plane
 *   master, where the linearization of h() at the centre is
 *   \f$ y + 1 / 2 \f$, unbounded above on the domain \f$ y \geq -1 \f$ of
 *   L() while the problem is not: the master is unbounded because of the
 *   model of h(), which proves nothing, and BundleSolver has to tell it
 *   from an answer of the easy component by solving it again in a bounded
 *   box, and stop with kError, as with a cutting-plane master unbounded
 *   without easy components, rather than with kUnbounded;
 *
 * - X empty with the cutting-plane master, which is unbounded in the box
 *   as well: BundleSolver has to return kUnbounded.
 *
 * Then the problem is L() alone, with \f$ X = [ -1 , 1 ] \f$ and a
 * constant 5 in the inner Objective, whence
 * \f$ L( y ) = 5 - | 1 + y | \f$ with the maximum 5 at \f$ y = -1 \f$:
 * with every component easy the master problem is the problem itself, and
 * each stabilization has to give the maximum and its point in 2 iterations
 * (the solve of the master problem and the stop), as well as kUnbounded
 * with X empty and kInfeasible with an inner variable that is free and has
 * a cost, whence \f$ L \equiv -\infty \f$.
 *
 * Then the problem is the Lagrangian Dual of
 * \f[
 *   \min \{ k x + 2 w \,:\, k x + a w \geq 4 \,,\; x \in [ 0 , 1 ] \,,\;
 *            w \in [ 0 , 10 ] \} \; ,
 * \f]
 * with k copies of a unit x, i.e., x in a sub-Block of weight k, and the
 * row relaxed by y >= 0: the component of x and w is easy, and 4 y is a
 * hard one. The term of x has the coefficient -k, i.e., that of the row
 * times the constraints weight, as LagrangianDualSolver writes it, and the
 * master problem must not apply the weight a second time. With the
 * proximal and the cutting-plane master, each with the inner Block as it
 * is and with a copy of it sized by lambda (bit 4 of intDoEasy), whose
 * sub-Block has the weight of the original, the bound has to be the
 * optimum 6 with k = 2 and a = 1, then 5 after k becomes 3 (set_weight()
 * and the coefficient of the term changed), then 7 after a becomes 1 / 2,
 * a change of the term of the easy component alone, which the master
 * problem has to see, and 5 again after the component has lost its term
 * and got it back with a = 1. The same is then asked to two BundleSolver
 * at once, for each ordered pair of the four configurations: their master
 * problems share the inner Block, whose father is the one registered last,
 * and both have to see the weight and each of the changes.
 *
 * Then the problem is
 * \f[
 *   \max_y \; L( y ) + h( y ) \; , \quad
 *   L( y ) = \sum_j \min \{ ( c_j + y ) x_j \,:\, x_j \in [ 0 , 1 ] \}
 *          = \sum_j \min \{ 0 \, , \, c_j + y \} \; ,
 * \f]
 * with \f$ c_j = j - 3.5 \f$ for \f$ j = 0 , \ldots , 7 \f$, hence with
 * a kink at each \f$ y = - c_j \f$, and h() as above with the maximiser
 * 0.2 and the slopes 6 and -6, starting from \f$ y = 10 \f$. A handler of
 * eEverykIteration, called at each iteration after the master problem that
 * gives the next point, asks for the solution of the easy component alone:
 * when it is given, it has to be the one of the master problem that gave
 * the point evaluated last, which is the value of y there, i.e., its value
 * there, \f$ \sum_j ( c_j + y ) x_j \f$, has to be L( y ), while the one
 * of the master problem just solved is at the next point, where x has the
 * kinks crossed in between wrong. It has to be given at some iterations at
 * least, and whenever has_dual_solution() says so. The same handler asks
 * for the reduced costs of x, i.e., the dual values of its bounds, which
 * have to be those of the same master problem: each has the sign of
 * \f$ c_j + y \f$ at the point evaluated last (up to one sign for all), or
 * is 0, and they have to be given whenever has_var_solution() says so.
 * Then the solution and its value have to be those of the current
 * iteration: get_var_solution() writes in y the point evaluated last, and
 * get_var_value() is L( y ) + h( y ) there, or less if the evaluation of
 * L() has given only a lower estimate, which it does at a point that is
 * not that of the master problem, or - INF if it is not known. Last, the
 * dual solution of h(), the combination of its linearizations with the
 * multipliers of the master problem, has to be that of the master problem
 * that gave the point evaluated last: each linearization in it is active
 * at the solution of that master problem, hence all have the same value
 * at that point, and it has to be given whenever has_dual_solution() says
 * so.
 *
 * In each case, once BundleSolver is gone with its master problem, the
 * Variable of the easy component has to be active in what it was active in
 * before, and in nothing of the master; and each master problem solved with
 * a diagonal row of h() has to give a finite predicted decrease of h(),
 * which is asked by its index among all the components, i.e., 1, while it
 * is the 0-th hard one [see MasterProblemBlock::get_FiBLambda()].
 *
 * The configuration of BundleSolver is read from BSPar-easy.txt, from
 * BSPar-easy-cp.txt for the cutting-plane master, from BSPar-easy-copy.txt
 * and BSPar-easy-cp-copy.txt for the two with a copy of the inner Block,
 * from BSPar-easy-stbl.txt, which has one BundleSolver per stabilization,
 * for L() alone, and from BSPar-easy-events.txt, which calls eEverykIteration
 * at each iteration and keeps the reduced costs of the easy components,
 * for the last problem; that of its master problem from
 * MPBCfg-easy.txt.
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
#include <sstream>
#include <string>
#include <vector>

#include "AbstractBlock.h"

#include "BlockSolverConfig.h"

#include "CDASolver.h"

#include "ColVariable.h"

#include "FRealObjective.h"

#include "LagBFunction.h"

#include "LinearFunction.h"

#include "MasterProblemBlock.h"

#include "OneVarConstraint.h"

#include "PolyhedralFunction.h"

#include "PolyhedralFunctionBlock.h"

#include "BundleSolver.h"

/*--------------------------------------------------------------------------*/

using namespace std;
using namespace SMSpp_di_unipi_it;

using Index = Block::Index;
using MultiVector = PolyhedralFunction::MultiVector;
using RealVector = PolyhedralFunction::RealVector;

#define RED( x )   "\x1B[31m" #x "\033[0m"
#define GREEN( x ) "\x1B[32m" #x "\033[0m"

const double BND = 1e+6;     ///< global upper bound of h()
const double YSTAR = -0.5;   ///< the maximiser of h()

static int failed = 0;

/*--------------------------------------------------------------------------*/

static void check( bool ok , const std::string & what )
{
 cout << ( ok ? GREEN( ok ) : RED( KO ) ) << "   " << what << endl;
 if( ! ok )
  ++failed;
 }

/*--------------------------------------------------------------------------*/
/// the Solver of the master problem: after each call, it checks the
/// predicted decrease of the hard component, the master being solved by the
/// Solver registered after it [see MPBCfg-easy.txt]

class EasyProbe : public CDASolver {
 public:
 EasyProbe( void ) : CDASolver() {}
 ~EasyProbe() override = default;

 int compute( bool changedvars = true ) override {
  const int rc = real()->compute( changedvars );
  if( rc == kOK )
   check_decrease();
  return( rc );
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

 void add_Modification( sp_Mod & mod ) override {}

 // the weights are handled by the Solver that solves the master problem
 bool handles_weight_change( void ) const override { return( true ); }
 bool handles_constraints_weight( void ) const override { return( true ); }

 /// the number of master problems with a diagonal row of h() checked
 static inline long Checked = 0;

 /// the number of them whose predicted decrease of h() is not finite
 static inline long Bad = 0;

 SMSpp_insert_in_factory_h;

 private:

 CDASolver * real( void ) {
  return( static_cast< CDASolver * >(
	      *std::next( f_Block->get_registered_solvers().begin() ) ) );
  }

 /// h() is the component 1, the 0-th hard one: with a diagonal row its
 /// predicted decrease is finite

 void check_decrease( void ) {
  auto mp = static_cast< MasterProblemBlock * >( f_Block );
  auto pfb = dynamic_cast< PolyhedralFunctionBlock * >(
						 mp->get_hard_component( 0 ) );
  if( ! pfb )
   return;
  auto & pf = pfb->get_PolyhedralFunction();
  bool diagonal = false;
  for( PolyhedralFunction::Index i = 0 ; i < pf.get_nrows() ; ++i )
   if( ! pf.is_row_vertical( i ) )
    diagonal = true;
  if( ! diagonal )
   return;
  ++Checked;
  if( ! std::isfinite( mp->get_FiBLambda( 1 ) ) )
   ++Bad;
  }
 };

SMSpp_insert_in_factory_cpp_0( EasyProbe );

/*--------------------------------------------------------------------------*/
/// solves the instance, returns the status and writes the value in val

static int solve( bool empty_X , double y0 , double & val ,
                  std::string & log , bool bounded = true ,
                  double cutoff = Inf< double >() ,
                  const std::string & cfg = "BSPar-easy.txt" )
{
 auto root = new AbstractBlock();
 auto y = new ColVariable();
 y->is_positive( false , eNoMod );
 y->is_unitary( false , eNoMod );
 root->add_static_variable( *y , "y" );

 // the easy component: L( y ) = min { ( 1 + y ) x : x in X }
 auto inner = new AbstractBlock();
 auto x = new ColVariable();
 x->is_positive( true , eNoMod );     // x >= 0
 inner->add_static_variable( *x , "x" );
 if( empty_X ) {
  auto ub = new BoxConstraint();
  ub->set_variable( x , eNoMod );
  ub->set_lhs( - Inf< double >() , eNoMod );
  ub->set_rhs( -1 , eNoMod );
  inner->add_static_constraint( *ub , "ub" );
  }
 auto iobj = new FRealObjective( inner , new LinearFunction(
                            LinearFunction::v_coeff_pair{ { x , 1 } } ) );
 iobj->set_sense( Objective::eMin , eNoMod );
 inner->set_objective( iobj , eNoMod );

 auto lbf = new LagBFunction( inner );
 LagBFunction::v_dual_pair dp;
 dp.emplace_back( y , new LinearFunction(
                            LinearFunction::v_coeff_pair{ { x , 1 } } ) );
 lbf->set_dual_pairs( std::move( dp ) );

 auto easy = new AbstractBlock( root );
 auto eobj = new FRealObjective( easy , lbf );
 eobj->set_sense( Objective::eMax , eNoMod );
 easy->set_objective( eobj , eNoMod );
 root->add_nested_Block( easy );

 // the hard component: h( y ) = min { y - y^* , y^* - y }
 auto hard = new AbstractBlock( root );
 auto PF = new PolyhedralFunction( PolyhedralFunction::VarVector{ y } ,
                                   MultiVector{ { 1 } , { -1 } } ,
                                   RealVector{ - YSTAR , YSTAR } ,
                                   bounded ? BND : Inf< double >() ,
                                   false );
 auto hobj = new FRealObjective( hard , PF );
 hobj->set_sense( Objective::eMax , eNoMod );
 hard->set_objective( hobj , eNoMod );
 root->add_nested_Block( hard );

 y->set_value( y0 );

 // what x is active in before the master problem writes on it
 const auto active = x->get_num_active();

 auto bsc = dynamic_cast< BlockSolverConfig * >(
                             Configuration::deserialize( cfg ) );
 if( ! bsc ) {
  cerr << "Error: " << cfg << " does not hold a BlockSolverConfig" << endl;
  exit( 1 );
  }
 bsc->apply( root );

 auto slvr = root->get_registered_solvers().front();
 // the cutoff is the value of an incumbent, which a caller gives at run time
 slvr->set_par( Solver::dblUpCutOff , cutoff );
 std::ostringstream os;
 slvr->set_log( &os );
 const int status = slvr->compute( false );
 val = slvr->get_var_value();
 log = os.str();

 bsc->clear();
 bsc->apply( root );
 delete bsc;

 check( x->get_num_active() == active ,
        "x active in " + std::to_string( x->get_num_active() ) +
        " after the master problem is gone, against " +
        std::to_string( active ) );

 // the LagBFunction owns its inner Block; the Objective of easy only
 // clear()s its Function when the Block goes, hence it is deleted here
 eobj->set_function( nullptr , eNoMod , true );
 delete root;
 return( status );
 }

/*--------------------------------------------------------------------------*/
/// solves L() alone, with X = [ -1 , 1 ] and the constant 5 (kind 0), X
/// empty (kind 1) or a free inner variable with cost 1 (kind 2), with the
/// h-th BundleSolver of BSPar-easy-stbl.txt; writes the status, the value,
/// y and the iterations; returns false if there is no h-th one

struct EasyRun { int st; double val; double y; long its; };

static bool solve_easy_only( int kind , std::size_t h , EasyRun & res )
{
 auto root = new AbstractBlock();
 auto y = new ColVariable();
 y->is_positive( false , eNoMod );
 y->is_unitary( false , eNoMod );
 root->add_static_variable( *y , "y" );

 // L( y ) = min { ( 1 + y ) x + 5 [ + z ] : x in X }
 auto inner = new AbstractBlock();
 auto x = new ColVariable();
 x->is_positive( false , eNoMod );
 inner->add_static_variable( *x , "x" );
 auto box = new BoxConstraint();
 box->set_variable( x , eNoMod );
 box->set_lhs( kind == 1 ? 1 : -1 , eNoMod );
 box->set_rhs( kind == 1 ? -1 : 1 , eNoMod );
 inner->add_static_constraint( *box , "box" );
 LinearFunction::v_coeff_pair cf{ { x , 1 } };
 if( kind == 2 ) {
  auto z = new ColVariable();
  z->is_positive( false , eNoMod );
  inner->add_static_variable( *z , "z" );
  cf.emplace_back( z , 1 );
  }
 auto iobj = new FRealObjective( inner , new LinearFunction( std::move( cf ) ,
                                                            5 ) );
 iobj->set_sense( Objective::eMin , eNoMod );
 inner->set_objective( iobj , eNoMod );

 auto lbf = new LagBFunction( inner );
 LagBFunction::v_dual_pair dp;
 dp.emplace_back( y , new LinearFunction(
                            LinearFunction::v_coeff_pair{ { x , 1 } } ) );
 lbf->set_dual_pairs( std::move( dp ) );

 auto easy = new AbstractBlock( root );
 auto eobj = new FRealObjective( easy , lbf );
 eobj->set_sense( Objective::eMax , eNoMod );
 easy->set_objective( eobj , eNoMod );
 root->add_nested_Block( easy );

 auto bsc = dynamic_cast< BlockSolverConfig * >(
                     Configuration::deserialize( "BSPar-easy-stbl.txt" ) );
 if( ! bsc ) {
  cerr << "Error: BSPar-easy-stbl.txt does not hold a BlockSolverConfig"
       << endl;
  exit( 1 );
  }
 bsc->apply( root );

 // only the h-th Solver is called, so that each runs on a Block of its own
 const auto & slvrs = root->get_registered_solvers();
 const bool there = ( h < slvrs.size() );
 if( there ) {
  auto s = *std::next( slvrs.begin() , h );
  res.st = s->compute( false );
  res.val = s->get_var_value();
  res.y = Inf< double >();
  if( res.st == Solver::kOK ) {
   s->get_var_solution();
   res.y = y->get_value();
   }
  res.its = static_cast< CDASolver * >( s )->get_elapsed_iterations();
  }

 bsc->clear();
 bsc->apply( root );
 delete bsc;

 eobj->set_function( nullptr , eNoMod , true );
 delete root;
 return( there );
 }

/*--------------------------------------------------------------------------*/
/// the BlockSolverConfig in the file \p cfg

static BlockSolverConfig * read_BSC( const std::string & cfg )
{
 auto bsc =
   dynamic_cast< BlockSolverConfig * >( Configuration::deserialize( cfg ) );
 if( ! bsc ) {
  cerr << "Error: " << cfg << " does not hold a BlockSolverConfig" << endl;
  exit( 1 );
  }
 return( bsc );
 }

/*--------------------------------------------------------------------------*/
/// solves the problem with copies with the BundleSolver of \p cfg, changes
/// it three times and solves it again each time; writes the four statuses
/// and values [see the description of the cases at the top]. If \p cfg2 is
/// not empty its BundleSolver is registered as well, and solves the problem
/// after the first each time: \p res2 has what it gives

struct CopyRun
{
 int st[ 4 ];
 double val[ 4 ];
 };

static void solve_easy_copies( const std::string & cfg , CopyRun & res ,
			       const std::string & cfg2 = "" ,
			       CopyRun * res2 = nullptr )
{
 auto root = new AbstractBlock();
 auto y = new ColVariable();
 y->is_positive( true , eNoMod );  // the multiplier of a >= row
 y->is_unitary( false , eNoMod );
 root->add_static_variable( *y , "y" );

 const auto box = []( AbstractBlock * b , ColVariable * v , double lo ,
		      double up ,
		      const char * name ) {
  auto bc = new BoxConstraint();
  bc->set_variable( v , eNoMod );
  bc->set_lhs( lo , eNoMod );
  bc->set_rhs( up , eNoMod );
  b->add_static_constraint( *bc , name );
  };

 // the units: the inner Block holds w and its sub-Block, of weight 2, x;
 // the Lagrangian term has the coefficients of the row times the
 // constraints weight, as LagrangianDualSolver writes them
 auto inner = new AbstractBlock();
 auto w = new ColVariable();
 w->is_positive( false , eNoMod );
 inner->add_static_variable( *w , "w" );
 box( inner , w , 0 , 10 , "wbox" );
 inner->set_objective(
   new FRealObjective(
     inner ,
     new LinearFunction( LinearFunction::v_coeff_pair{ { w , 2 } } ) ) ,
   eNoMod );
 inner->get_objective()->set_sense( Objective::eMin , eNoMod );

 auto unit = new AbstractBlock( inner );
 auto x = new ColVariable();
 x->is_positive( false , eNoMod );
 unit->add_static_variable( *x , "x" );
 box( unit , x , 0 , 1 , "xbox" );
 unit->set_objective(
   new FRealObjective(
     unit , new LinearFunction( LinearFunction::v_coeff_pair{ { x , 1 } } ) ) ,
   eNoMod );
 unit->get_objective()->set_sense( Objective::eMin , eNoMod );
 inner->add_nested_Block( unit );
 unit->set_weight( 2 , eNoMod );

 auto lbf = new LagBFunction( inner );
 auto lf =
   new LinearFunction( LinearFunction::v_coeff_pair{ { x , -2 } ,
						     { w , -1 } } );
 LagBFunction::v_dual_pair dp;
 dp.emplace_back( y , lf );
 lbf->set_dual_pairs( std::move( dp ) );

 auto easy = new AbstractBlock( root );
 auto eobj = new FRealObjective( easy , lbf );
 eobj->set_sense( Objective::eMax , eNoMod );
 easy->set_objective( eobj , eNoMod );
 root->add_nested_Block( easy );

 // the demand: the hard component h( y ) = 4 y
 auto hard = new AbstractBlock( root );
 auto PF =
   new PolyhedralFunction( PolyhedralFunction::VarVector{ y } ,
			   MultiVector{ { 4 } } , RealVector{ 0 } , BND ,
			   false );
 auto hobj = new FRealObjective( hard , PF );
 hobj->set_sense( Objective::eMax , eNoMod );
 hard->set_objective( hobj , eNoMod );
 root->add_nested_Block( hard );

 auto bsc = read_BSC( cfg );
 bsc->apply( root );
 auto s = root->get_registered_solvers().front();

 // the second BundleSolver, whose master problem registers the inner Block
 // after that of the first
 Solver * s2 = nullptr;
 if( ! cfg2.empty() ) {
  auto bsc2 = read_BSC( cfg2 );
  s2 = Solver::new_Solver( "BundleSolver" );
  s2->set_ComputeConfig( bsc2->get_SolverConfig( 0 ) );
  root->register_Solver( s2 );
  delete bsc2;
  }

 const auto solve_all = [ & ]( int k ) {
  res.st[ k ] = s->compute( false );
  res.val[ k ] = s->get_var_value();
  if( s2 ) {
   res2->st[ k ] = s2->compute( false );
   res2->val[ k ] = s2->get_var_value();
   }
  };

 solve_all( 0 );

 // 3 copies of x: the weight and the coefficient of the term change
 unit->set_weight( 3 );
 lf->modify_coefficient( 0 , -3 );
 solve_all( 1 );

 // w gives half: only the term of an easy component changes
 lf->modify_coefficient( 1 , -0.5 );
 solve_all( 2 );

 // the component does not depend on y any longer, then it does again
 lbf->remove_variables( Block::Range( 0 , 1 ) );
 LagBFunction::v_dual_pair back;
 back.emplace_back( y , new LinearFunction(
   LinearFunction::v_coeff_pair{ { x , -3 } , { w , -1 } } ) );
 lbf->add_dual_pairs( std::move( back ) );
 solve_all( 3 );

 bsc->clear();
 bsc->apply( root );
 delete bsc;

 eobj->set_function( nullptr , eNoMod , true );
 delete root;
 }

/*--------------------------------------------------------------------------*/
/// solves the problem with the kinks [see the description at the top] with
/// a handler of eEverykIteration that checks the solution of the easy
/// component; writes the status, the value, how many times the solution is
/// given and checked right, how many times it is wrong, and how many times
/// has_dual_solution() is true and the solution is not given, and the same
/// for the reduced costs and has_var_solution()

struct EventRun { int st; double val; long good; long bad; long lost;
                  long good_rc; long bad_rc; long lost_rc;
                  long good_x; long bad_x;
                  long good_h; long bad_h; long lost_h; };

static void solve_easy_events( EventRun & res )
{
 const Index n = 8;
 auto root = new AbstractBlock();
 auto y = new ColVariable();
 y->is_positive( false , eNoMod );
 y->is_unitary( false , eNoMod );
 root->add_static_variable( *y , "y" );

 // the easy component: L( y ) = sum_j min { ( c_j + y ) x_j : 0 <= x_j <= 1 }
 // x belongs to this function, and outlives the inner Block
 auto inner = new AbstractBlock();
 std::vector< ColVariable > x( n );
 std::vector< double > c( n );
 std::vector< BoxConstraint * > bx( n );
 LinearFunction::v_coeff_pair cf , tf;
 for( Index j = 0 ; j < n ; ++j ) {
  c[ j ] = double( j ) - 3.5;
  x[ j ].is_positive( false , eNoMod );
  cf.emplace_back( & x[ j ] , c[ j ] );
  tf.emplace_back( & x[ j ] , 1 );
  }
 inner->add_static_variable( x , "x" );
 for( Index j = 0 ; j < n ; ++j ) {
  auto bc = bx[ j ] = new BoxConstraint();
  bc->set_variable( & x[ j ] , eNoMod );
  bc->set_lhs( 0 , eNoMod );
  bc->set_rhs( 1 , eNoMod );
  inner->add_static_constraint( *bc );
  }
 auto iobj = new FRealObjective( inner ,
                                 new LinearFunction( std::move( cf ) ) );
 iobj->set_sense( Objective::eMin , eNoMod );
 inner->set_objective( iobj , eNoMod );

 auto lbf = new LagBFunction( inner );
 LagBFunction::v_dual_pair dp;
 dp.emplace_back( y , new LinearFunction( std::move( tf ) ) );
 lbf->set_dual_pairs( std::move( dp ) );

 auto easy = new AbstractBlock( root );
 auto eobj = new FRealObjective( easy , lbf );
 eobj->set_sense( Objective::eMax , eNoMod );
 easy->set_objective( eobj , eNoMod );
 root->add_nested_Block( easy );

 // the hard component: h( y ) = min { 6 ( y - 0.2 ) , 6 ( 0.2 - y ) }
 auto hard = new AbstractBlock( root );
 auto PF = new PolyhedralFunction( PolyhedralFunction::VarVector{ y } ,
                                   MultiVector{ { 6 } , { -6 } } ,
                                   RealVector{ -1.2 , 1.2 } , BND , false );
 auto hobj = new FRealObjective( hard , PF );
 hobj->set_sense( Objective::eMax , eNoMod );
 hard->set_objective( hobj , eNoMod );
 root->add_nested_Block( hard );

 y->set_value( 10 );

 auto bsc = read_BSC( "BSPar-easy-events.txt" );
 bsc->apply( root );
 auto s = static_cast< CDASolver * >( root->get_registered_solvers().front() );

 res.good = res.bad = res.lost = 0;
 res.good_rc = res.bad_rc = res.lost_rc = 0;
 res.good_x = res.bad_x = 0;
 res.good_h = res.bad_h = res.lost_h = 0;
 SimpleConfiguration< std::vector< int > > only_hard( { 1 } );
 SimpleConfiguration< std::vector< int > > only_easy( { 0 } );
 SimpleConfiguration< std::vector< std::pair< int , int > > >
                                                  easy_rc( { { 0 , 2 } } );
 const auto id = s->set_event_handler(
                   ThinComputeInterface::eEverykIteration , [ & ]() {
  // the point evaluated last, which get_var_solution() changes
  const double yi = y->get_value();

  // the reduced costs of x, of the same master problem as its solution
  const bool hasv = s->has_var_solution();
  for( auto bc : bx )
   bc->set_dual( Inf< double >() );
  y->set_value( Inf< double >() );
  s->get_var_solution( & easy_rc );
  const double yw = y->get_value();
  const double vw = s->get_var_value();
  y->set_value( yi );
  bool rc = true;
  for( auto bc : bx )
   if( ! std::isfinite( bc->get_dual() ) )
    rc = false;
  if( ! rc ) {
   if( hasv )
    ++res.lost_rc;
   }
  else {
   bool pos = false , neg = false , any = false;
   for( Index j = 0 ; j < n ; ++j ) {
    const double d = bx[ j ]->get_dual();
    const double sj = d * ( c[ j ] + yi );
    if( std::abs( d ) > 1e-7 )
     any = true;
    if( sj > 1e-7 )
     pos = true;
    if( sj < -1e-7 )
     neg = true;
    }
   if( any && ! ( pos && neg ) )
    ++res.good_rc;
   else
    ++res.bad_rc;
   }

  const bool has = s->has_dual_solution();

  // the combination of h(), whose linearizations are all active at the
  // point evaluated last
  PF->set_important_linearization( C05Function::LinearCombination() );
  s->get_dual_solution( & only_hard );
  const auto & hlc = PF->get_important_linearization_coefficients();
  if( hlc.empty() ) {
   if( has )
    ++res.lost_h;
   }
  else {
   double lo = Inf< double >() , up = - Inf< double >();
   for( const auto & p : hlc ) {
    double g;
    PF->get_linearization_coefficients( & g , Block::Range( 0 , 1 ) ,
                                        p.first );
    const double v = PF->get_linearization_constant( p.first ) + g * yi;
    lo = std::min( lo , v );
    up = std::max( up , v );
    }
   if( up - lo <= 1e-6 * std::max( 1.0 , std::abs( up ) ) )
    ++res.good_h;
   else
    ++res.bad_h;
   }

  for( auto & xj : x )
   xj.set_value( Inf< double >() );
  s->get_dual_solution( & only_easy );
  bool given = true;
  for( auto & xj : x )
   if( ! std::isfinite( xj.get_value() ) )
    given = false;
  // L() and h() at the point evaluated last
  double L = 0;
  for( Index j = 0 ; j < n ; ++j )
   L += std::min( 0.0 , c[ j ] + yi );
  const double Lh = L + std::min( 6 * ( yi - 0.2 ) , 6 * ( 0.2 - yi ) );
  const double tol = 1e-6 * std::max( 1.0 , std::abs( Lh ) );

  // the solution and its value, of the current iteration
  // (a value not known is - INF, as the Objective is maximized)
  if( hasv ) {
   if( yw != yi )
    ++res.bad_x;
   else
    if( vw > - Inf< double >() ) {
     if( ( vw <= Lh + tol ) && ( ( ! given ) || ( vw >= Lh - tol ) ) )
      ++res.good_x;
     else
      ++res.bad_x;
     }
   }

  if( ! given ) {
   if( has )
    ++res.lost;
   return( ThinComputeInterface::eContinue );
   }
  // its value at the point evaluated last against L() there
  double v = 0;
  for( Index j = 0 ; j < n ; ++j )
   v += ( c[ j ] + yi ) * x[ j ].get_value();
  if( std::abs( v - L ) <= 1e-6 * std::max( 1.0 , std::abs( L ) ) )
   ++res.good;
  else
   ++res.bad;
  return( ThinComputeInterface::eContinue );
  } );

 res.st = s->compute( false );
 res.val = s->get_var_value();
 s->reset_event_handler( ThinComputeInterface::eEverykIteration , id );

 bsc->clear();
 bsc->apply( root );
 delete bsc;

 eobj->set_function( nullptr , eNoMod , true );
 delete root;
 }

/*--------------------------------------------------------------------------*/

int main( int argc , char ** argv )
{
 // the master problems are Gurobi's [see MPBCfg-easy.txt]
 if( ! Solver::has_Solver( "GRBMILPSolver" ) ) {
  std::cout << "GRBMILPSolver is not in this build: nothing to do"
            << std::endl;
  return( 77 );
  }

 const bool verbose = ( argc > 1 );
 const std::string again = "solving again with t";

 double val;
 std::string log;

 // the central case: the first master has a solution at tMinor
 int st = solve( false , 0 , val , log );
 if( verbose ) cout << log << endl;
 check( ( st == Solver::kOK ) && ( std::abs( val ) <= 1e-6 ) ,
        "centre in the domain: status " + std::to_string( st ) +
        ", value " + std::to_string( val ) );

 // the centre outside the domain of the easy component
 st = solve( false , -2 , val , log );
 if( verbose ) cout << log << endl;
 check( ( st == Solver::kOK ) && ( std::abs( val ) <= 1e-6 ) ,
        "centre outside the domain: status " + std::to_string( st ) +
        ", value " + std::to_string( val ) +
        ( log.find( again ) != std::string::npos ?
          " (master solved again)" : "" ) );

 // the easy region empty: the verdict survives t being restored
 st = solve( true , 0 , val , log );
 if( verbose ) cout << log << endl;
 check( st == Solver::kUnbounded ,
        "easy region empty: status " + std::to_string( st ) );
 check( log.find( again ) != std::string::npos ,
        "easy region empty: master solved again with the previous t" );

 // no bound on the hard component, which the first master sees empty
 st = solve( false , 0 , val , log , false );
 if( verbose ) cout << log << endl;
 check( ( st == Solver::kOK ) && ( std::abs( val ) <= 1e-6 ) ,
        "unbounded hard component: status " + std::to_string( st ) +
        ", value " + std::to_string( val ) );

 // the same with a cutoff above the optimum, never reached
 st = solve( false , 0 , val , log , false , 1 );
 if( verbose ) cout << log << endl;
 check( ( st == Solver::kOK ) && ( std::abs( val ) <= 1e-6 ) ,
        "cutoff never reached: status " + std::to_string( st ) +
        ", value " + std::to_string( val ) );

 // and with one below it, which a point reaches
 st = solve( false , 0 , val , log , false , -1 );
 if( verbose ) cout << log << endl;
 check( ( st == Solver::kCutOff ) && ( val >= -1 - 1e-6 ) &&
        ( val <= 1e-6 ) ,
        "cutoff reached: status " + std::to_string( st ) +
        ", value " + std::to_string( val ) );

 // the cutting-plane master, whose model of h() at the centre y = -1 is
 // y + 1 / 2 , unbounded above on the domain y >= -1 of L()
 const std::string boxed = "again in a bounded box";
 st = solve( false , -1 , val , log , false , Inf< double >() ,
             "BSPar-easy-cp.txt" );
 if( verbose ) cout << log << endl;
 check( ( st == Solver::kError ) &&
        ( log.find( boxed ) != std::string::npos ) ,
        "cutting-plane master unbounded by the model of h(): status " +
        std::to_string( st ) );

 // and the one of the easy region empty, still unbounded in the box
 st = solve( true , 0 , val , log , false , Inf< double >() ,
             "BSPar-easy-cp.txt" );
 if( verbose ) cout << log << endl;
 check( st == Solver::kUnbounded ,
        "cutting-plane master, easy region empty: status " +
        std::to_string( st ) );

 // L() alone: the master problem is the problem, whatever the stabilization;
 // the first solve of the master gives the optimum, the second the stop
 EasyRun r;
 for( std::size_t i = 0 ; solve_easy_only( 0 , i , r ) ; ++i ) {
  check( ( r.st == Solver::kOK ) && ( std::abs( r.val - 5 ) <= 5e-12 ) &&
         ( std::abs( r.y + 1 ) <= 1e-9 ) && ( r.its <= 2 ) ,
         "every component easy, intMPStbl " + std::to_string( i ) +
         ": status " + std::to_string( r.st ) + ", value 5 + " +
         std::to_string( r.val - 5 ) + ", y " + std::to_string( r.y ) +
         ", " + std::to_string( r.its ) + " iterations" );
  solve_easy_only( 1 , i , r );
  check( r.st == Solver::kUnbounded ,
         "every component easy, X empty, intMPStbl " + std::to_string( i ) +
         ": status " + std::to_string( r.st ) );
  solve_easy_only( 2 , i , r );
  check( r.st == Solver::kInfeasible ,
         "every component easy, L = -inf, intMPStbl " + std::to_string( i ) +
         ": status " + std::to_string( r.st ) );
  }

 // the copies: 6, 5, 7 and 5 [see solve_easy_copies()], with the proximal
 // and the cutting-plane master, with the inner Block and with a copy, each
 // alone and then with each of them registered after it
 const double opt[ 4 ] = { 6 , 5 , 7 , 5 };
 const char * what[ 4 ] = { "2 copies" , "3 copies" , "half w" ,
			    "term lost and got back" };
 const auto check_copies = [ & ]( const CopyRun & c ,
				  const std::string & who ) {
  for( int k = 0 ; k < 4 ; ++k )
   check( ( c.st[ k ] == Solver::kOK ) &&
	    ( std::abs( c.val[ k ] - opt[ k ] ) <= 1e-6 ) ,
	  std::string( "easy component with copies, " ) + what[ k ] + ", " +
	    who + ": status " + std::to_string( c.st[ k ] ) + ", value " +
	    std::to_string( c.val[ k ] ) + " against " +
	    std::to_string( opt[ k ] ) );
  };

 const std::vector< std::string > cfgs =
      { "BSPar-easy.txt" , "BSPar-easy-cp.txt" , "BSPar-easy-copy.txt" ,
	"BSPar-easy-cp-copy.txt" };
 for( const auto & cfg : cfgs ) {
  CopyRun c;
  solve_easy_copies( cfg , c );
  check_copies( c , cfg );
  }

 for( const auto & cfg : cfgs )
  for( const auto & cfg2 : cfgs ) {
   CopyRun c , c2;
   try {
    solve_easy_copies( cfg , c , cfg2 , & c2 );
    check_copies( c , cfg + " before " + cfg2 );
    check_copies( c2 , cfg2 + " after " + cfg );
    }
   catch( const std::exception & e ) {
    check( false , "easy component with copies, " + cfg + " and " + cfg2 +
	   ": " + e.what() );
    }
   }

 // the solution of the easy component to a handler of eEverykIteration:
 // the optimum is L( 0.2 ) = -0.3 - 1.3 - 2.3 - 3.3 = -7.2 at y = 0.2
 EventRun ev;
 solve_easy_events( ev );
 check( ( ev.st == Solver::kOK ) && ( std::abs( ev.val + 7.2 ) <= 1e-6 ) ,
        "easy component to an event handler: status " +
        std::to_string( ev.st ) + ", value " + std::to_string( ev.val ) +
        " against -7.2" );
 check( ( ev.good > 0 ) && ( ev.bad == 0 ) && ( ev.lost == 0 ) ,
        "easy component to an event handler: solution at the point "
        "evaluated last " + std::to_string( ev.good ) + " times, elsewhere " +
        std::to_string( ev.bad ) + " times, not given with "
        "has_dual_solution() " + std::to_string( ev.lost ) + " times" );
 check( ( ev.good_rc > 0 ) && ( ev.bad_rc == 0 ) && ( ev.lost_rc == 0 ) ,
        "easy component to an event handler: reduced costs at the point "
        "evaluated last " + std::to_string( ev.good_rc ) + " times, "
        "elsewhere " + std::to_string( ev.bad_rc ) + " times, not given "
        "with has_var_solution() " + std::to_string( ev.lost_rc ) +
        " times" );
 check( ( ev.good_h > 0 ) && ( ev.bad_h == 0 ) && ( ev.lost_h == 0 ) ,
        "hard component to an event handler: combination of the master "
        "problem of the point evaluated last " + std::to_string( ev.good_h ) +
        " times, else " + std::to_string( ev.bad_h ) + " times, not given "
        "with has_dual_solution() " + std::to_string( ev.lost_h ) +
        " times" );
 check( ( ev.good_x > 0 ) && ( ev.bad_x == 0 ) ,
        "easy component to an event handler: point evaluated last and its "
        "value " + std::to_string( ev.good_x ) + " times, else " +
        std::to_string( ev.bad_x ) + " times" );

 check( ( EasyProbe::Checked > 0 ) && ( EasyProbe::Bad == 0 ) ,
        "finite predicted decrease of h() in " +
        std::to_string( EasyProbe::Checked - EasyProbe::Bad ) + " of " +
        std::to_string( EasyProbe::Checked ) + " master problems" );

 cout << ( failed ? RED( Shit happened!! ) : GREEN( All tests passed!! ) )
      << endl;

 return( failed ? 1 : 0 );

 }  // end( main )

/*--------------------------------------------------------------------------*/
/*--------------------- End File test_easy_tminor.cpp ----------------------*/
/*--------------------------------------------------------------------------*/
