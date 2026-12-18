/*--------------------------------------------------------------------------*/
/*----------------------- File test_aggregation.cpp ------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Test of the aggregation of BundleSolver [see BStrategy()]: when the bundle
 * of a component is full, the items in base are replaced by their aggregate
 * linearization, which has to be a valid one, i.e., below the function, in
 * every stabilization of the master, also when the rows of the component do
 * not have mass one, as with a level row next to the proximal term or a
 * global lower bound.
 *
 * The problem is
 * \f[
 *   \min_x \{ \, b^\top x + \sum_{k = 1}^{K} \max_{i} \{ a_{ki}^\top x +
 *            c_{ki} \} \, : \, -1 \leq x \leq 1 \, \} \; ,
 * \f]
 * with K = 2 polyhedral components, solved by each BundleSolver of
 * BSPar-agg.txt, whose bundle holds three items per component, i.e., it is
 * aggregated at almost each iteration, first with no
 * cutoff and then with the one that a point reaches (dblLwCutOff) a little
 * below the value v of the first run, which is the global lower bound of the
 * master. The master problems are given to AggregateProbe, which has them
 * solved by HiGHS [see MPBCfg-agg.txt] and checks that
 *
 * - before each master problem, every diagonal row of the master is below
 *   the function at the stability centre and at random points and vertices
 *   of the box;
 *
 * - after each master problem, the aggregated linearization error of each
 *   component is the error at the stability centre of its aggregated
 *   linearization, i.e.,
 *   \f[
 *     \Sigma^* = f( \bar{x} ) - z^* \bar{x} - \alpha^* \; ,
 *   \f]
 *   with \f$ z^* \f$ and \f$ \alpha^* \f$ the aggregate subgradient and
 *   constant, both divided by the mass of the rows (in the primal master,
 *   up to the error of the multiplier of the lower bound of the component
 *   times its distance from \f$ f( \bar{x} ) \f$), and, when the global
 *   lower bound and the level row have no mass, the predicted decrease of
 *   the master is the sum of those of the components and of
 *   \f$ b^\top d^* \f$ [see MasterProblemBlock::get_FiBLambda()].
 *
 * The status, the value and the bound of each run (a bundle of three items
 * converges slowly, and the runs stop at intMaxIter) and the largest
 * | lambda - 1 | of its master problems are printed, but not checked.
 *
 * The test is skipped (exit status 77) if HiGHSMILPSolver is not in the
 * build.
 *
 *       ./aggregation_test [seed n m]
 *       seed: pseudo-random generator seed of the first instance [0]
 *       n:    number of variables [10]
 *       m:    number of pieces of each component [40]
 *
 * Three instances are solved, from seed on.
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
#include <vector>

#include "AbstractBlock.h"

#include "BlockSolverConfig.h"

#include "CDASolver.h"

#include "ColVariable.h"

#include "FRealObjective.h"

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

const double BND = 1e+6;     ///< bound of the polyhedral component
const double GAP = 1e-2;     ///< relative gap of the cutoff below v
const double TOL = 1e-6;     ///< relative tolerance of the checks
const double ATOL = 1e-5;    ///< that of the aggregated error, which in the
                             ///< primal master comes from dual values
const int NPTS = 200;        ///< random points and vertices of the box

static const char * const NAME[] = { "dual proximal" , "dual level" ,
                                     "dual doubly" , "primal proximal" ,
                                     "primal level" , "primal doubly" };

static int failed = 0;

const Index K = 2;           ///< number of polyhedral components

static std::vector< MultiVector > FA;  ///< the pieces of each component
static std::vector< RealVector > Fc;   ///< and their constants

/*--------------------------------------------------------------------------*/

/// the value of the k-th polyhedral component at x

static double f_value( Index k , const std::vector< double > & x )
{
 double f = - BND;
 for( Index i = 0 ; i < FA[ k ].size() ; ++i ) {
  double v = Fc[ k ][ i ];
  for( Index j = 0 ; j < x.size() ; ++j )
   v += FA[ k ][ i ][ j ] * x[ j ];
  f = std::max( f , v );
  }
 return( f );
 }

/*--------------------------------------------------------------------------*/
/*------------------------- CLASS AggregateProbe ---------------------------*/
/*--------------------------------------------------------------------------*/
/// the Solver of the master problem: it checks the rows of the master before
/// each call and the aggregate after it, the master being solved by the
/// Solver registered after it [see MPBCfg-agg.txt]

class AggregateProbe : public CDASolver {
 public:
 AggregateProbe( void ) : CDASolver() {}
 ~AggregateProbe() override = default;

 int compute( bool changedvars = true ) override {
  check_rows();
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
  // the multipliers of the rows are the values of Variable in the dual
  // master, the dual values of the rows in the primal one
  if( ! mpb()->is_primal() )
   check_aggregate();
  }
 bool has_dual_solution( void ) override {
  return( real()->has_dual_solution() );
  }
 bool is_dual_feasible( void ) override {
  return( real()->is_dual_feasible() );
  }
 void get_dual_solution( Configuration * solc = nullptr ) override {
  real()->get_dual_solution( solc );
  if( mpb()->is_primal() )
   check_aggregate();
  }
 OFValue get_var_value( void ) override { return( real()->get_var_value() ); }
 OFValue get_lb( void ) override { return( real()->get_lb() ); }
 OFValue get_ub( void ) override { return( real()->get_ub() ); }

 using CDASolver::set_par;

 void set_par( idx_type par , double value ) override {
  CDASolver::set_par( par , value );
  real()->set_par( par , value );
  }

 void add_Modification( sp_Mod & mod ) override {}

 /// the largest violation of a diagonal row, relative to the function
 static inline double RowViol = 0;

 /// the largest error of the identity of the aggregate, relative
 static inline double AggErr = 0;

 /// the largest error of the sum of the predicted decreases, relative
 static inline double DecrErr = 0;

 /// the largest | lambda - 1 | of a master problem
 static inline double LambdaDev = 0;

 /// the number of rows checked
 static inline long Rows = 0;

 static void reset( void ) {
  RowViol = AggErr = DecrErr = LambdaDev = 0;
  Rows = 0;
  }

 SMSpp_insert_in_factory_h;

 private:

 CDASolver * real( void ) {
  return( static_cast< CDASolver * >(
	      *std::next( f_Block->get_registered_solvers().begin() ) ) );
  }

 MasterProblemBlock * mpb( void ) {
  return( static_cast< MasterProblemBlock * >( f_Block ) );
  }

 /// every diagonal row of the master, read back as the linearization
 /// ( g , alpha ) that add_cut() was given, against the function

 void check_rows( void ) {
  for( Index k = 0 ; k < K ; ++k )
   check_rows( k );
  }

 void check_rows( Index k ) {
  auto mp = mpb();
  auto pfb = dynamic_cast< PolyhedralFunctionBlock * >(
				     mp->get_hard_component( int( k ) ) );
  if( ! pfb )
   return;
  auto & pf = pfb->get_PolyhedralFunction();
  const auto & A = pf.get_A();
  const auto & b = pf.get_b();
  const auto & xb = mp->get_x_bar();
  const auto n = xb.size();
  if( ( n == 0 ) || ( FA.size() != K ) || ( FA[ k ][ 0 ].size() != n ) )
   return;

  std::mt19937 rg( 17 );
  std::uniform_real_distribution<> dis( -1.0 , 1.0 );
  std::vector< std::vector< double > > pts( 1 , xb );
  for( int p = 0 ; p < 2 * NPTS ; ++p ) {
   std::vector< double > x( n );
   for( auto & xj : x )
    xj = ( p < NPTS ) ? dis( rg ) : ( dis( rg ) < 0 ? -1.0 : 1.0 );
   pts.push_back( std::move( x ) );
   }

  for( PolyhedralFunction::Index i = 0 ; i < pf.get_nrows() ; ++i ) {
   if( pf.is_row_vertical( i ) )
    continue;
   // the dual master stores - g [see MasterProblemBlock::add_cut()]
   std::vector< double > g( A[ i ] );
   if( ! mp->is_primal() )
    for( auto & gj : g )
     gj = - gj;
   // the stored constant is affine in the raw one
   const double s0 = mp->get_stored_constant( int( k ) , g , 0.0 );
   const double s1 = mp->get_stored_constant( int( k ) , g , 1.0 );
   if( s1 == s0 )
    continue;
   const double alpha = ( b[ i ] - s0 ) / ( s1 - s0 );
   ++Rows;
   for( const auto & x : pts ) {
    double row = alpha;
    for( Index j = 0 ; j < n ; ++j )
     row += g[ j ] * x[ j ];
    const double f = f_value( k , x );
    const double viol = ( row - f ) /
                        std::max( { 1.0 , std::abs( f ) , std::abs( row ) } );
    RowViol = std::max( RowViol , viol );
    }
   }
  }

 /// the aggregated linearization error of the component against the error
 /// at the stability centre of its aggregated linearization

 void check_aggregate( void ) {
  auto mp = mpb();
  const double mass = mp->uses_pure_level_aggregation()
                      ? mp->get_level_multiplier() : mp->get_lambda();
  if( ! mp->uses_pure_level_aggregation() )
   LambdaDev = std::max( LambdaDev , std::abs( mp->get_lambda() - 1 ) );
  if( ! ( mass > 1e-6 ) )
   return;
  for( Index k = 0 ; k < K ; ++k )
   check_aggregate( int( k ) , mass );

  // with no mass on the global lower bound and on the level row the
  // predicted decrease is that of the 0-th component plus those of the
  // polyhedral ones, unless some component has no diagonal row yet, whose
  // decrease is then the one its lower bound gives [see
  // BundleSolver::no_model_vStar()]; with a level row the multipliers can
  // grow by orders of magnitude, and so do the errors of complementary
  // slackness on the box, which is in the total only
  if( mp->uses_pure_level_aggregation() || ( mp->get_r() > 1e-9 ) ||
      ( std::abs( mp->get_lambda() - 1 ) > 1e-9 ) )
   return;
  for( Index k = 0 ; k < K ; ++k ) {
   auto pfb = dynamic_cast< PolyhedralFunctionBlock * >(
				     mp->get_hard_component( int( k ) ) );
   if( ! pfb )
    return;
   auto & pf = pfb->get_PolyhedralFunction();
   bool diagonal = false;
   for( PolyhedralFunction::Index i = 0 ; i < pf.get_nrows() ; ++i )
    if( ! pf.is_row_vertical( i ) )
     diagonal = true;
   if( ! diagonal )
    return;
   }
  const auto d = mp->get_d_vector();
  const auto & b = mp->get_linear_part();
  double sum = 0;
  for( Index j = 0 ; j < std::min( b.size() , d.size() ) ; ++j )
   sum += b[ j ] * d[ j ];
  double scale = std::abs( sum );
  for( Index k = 0 ; k < K ; ++k ) {
   const double vk = mp->get_FiBLambda( int( k ) );
   sum += vk;
   scale = std::max( scale , std::abs( vk ) );
   }
  const double v = mp->get_FiBLambda();
  if( std::isfinite( sum ) && std::isfinite( v ) )
   DecrErr = std::max( DecrErr , std::abs( sum - v ) /
                       std::max( { 1.0 , std::abs( v ) , scale } ) );
  }

 void check_aggregate( int k , double mass ) {
  auto mp = mpb();
  const auto z = mp->get_aggregated_subgradient( k );
  const auto & xb = mp->get_x_bar();
  const double fxb = mp->get_F_at_x_bar( k );
  const double a = mp->get_raw_aggregated_alpha_with_LB( k ) / mass;
  double zx = 0;
  for( Index j = 0 ; j < std::min( z.size() , xb.size() ) ; ++j )
   zx += z[ j ] * xb[ j ];
  const double sigma = mp->get_aggregated_alpha( k );
  // in the primal master the multiplier gamma of the lower bound of the
  // component is the rest lambda - sum_i theta_i, whose error, times the
  // distance F( x_bar ) - LB, is in the aggregate constant but not in the
  // aggregated error, which complementary slackness gives
  double slack = 0;
  if( mp->is_primal() )
   slack = std::abs( mp->get_gamma( k ) * fxb -
                     ( mp->get_raw_aggregated_alpha_with_LB( k ) -
                       mp->get_raw_aggregated_alpha( k ) ) ) / mass;
  const double err = std::max( std::abs( sigma - ( fxb - zx - a ) ) - slack ,
                               0.0 ) /
                     std::max( { 1.0 , std::abs( fxb ) , std::abs( zx ) ,
                                 std::abs( a ) } );
  AggErr = std::max( AggErr , err );
  }
 };

SMSpp_insert_in_factory_cpp_0( AggregateProbe );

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

/// an instance: n variables, K components of m pieces each

static AbstractBlock * make_block( Index n , Index m , unsigned seed )
{
 std::mt19937 rg( seed );
 std::uniform_real_distribution<> dis( -1.0 , 1.0 );

 FA.assign( K , MultiVector( m , RealVector( n ) ) );
 Fc.assign( K , RealVector( m ) );
 std::vector< double > b( n );
 for( Index k = 0 ; k < K ; ++k ) {
  for( auto & Ai : FA[ k ] )
   for( auto & aij : Ai )
    aij = 10 * dis( rg );
  for( auto & ci : Fc[ k ] )
   ci = 10 * dis( rg );
  if( k == 0 )
   for( auto & bi : b )
    bi = dis( rg );
  }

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
  pairs[ i ] = std::make_pair( &(*x)[ i ] , b[ i ] );
 auto obj0 = new FRealObjective( root ,
                                 new LinearFunction( std::move( pairs ) ) );
 obj0->set_sense( Objective::eMin , eNoMod );
 root->set_objective( obj0 , eNoMod );

 for( Index k = 0 ; k < K ; ++k ) {
  auto sub = new AbstractBlock( root );
  PolyhedralFunction::VarVector vars( n );
  for( Index i = 0 ; i < n ; ++i )
   vars[ i ] = &(*x)[ i ];

  auto PF = new PolyhedralFunction( std::move( vars ) ,
                                    MultiVector( FA[ k ] ) ,
                                    RealVector( Fc[ k ] ) , - BND , true );
  auto objs = new FRealObjective( sub , PF );
  objs->set_sense( Objective::eMin , eNoMod );
  sub->set_objective( objs , eNoMod );
  root->add_nested_Block( sub );
  }

 return( root );
 }

/*--------------------------------------------------------------------------*/

/// what a run gives

struct Run {
 int status;     ///< the return value of compute()
 double value;   ///< the value of the solution
 double bound;   ///< the lower bound
 long iters;     ///< the number of iterations
 };

/*--------------------------------------------------------------------------*/

/// a run of the j-th BundleSolver of BSPar-agg.txt on a fresh instance, with
/// the cutoff that a point reaches set to cut

static Run solve( Index n , Index m , unsigned seed , Index j , double cut )
{
 auto root = make_block( n , m , seed );
 auto bsc = dynamic_cast< BlockSolverConfig * >(
                          Configuration::deserialize( "BSPar-agg.txt" ) );
 if( ! bsc ) {
  cerr << "Error: BSPar-agg.txt does not hold a BlockSolverConfig" << endl;
  exit( 1 );
  }
 bsc->apply( root );

 auto slvr = dynamic_cast< BundleSolver * >(
             *std::next( root->get_registered_solvers().begin() , j ) );
 slvr->set_par( Solver::dblLwCutOff , cut );

 AggregateProbe::reset();
 Run r;
 r.status = slvr->compute( false );
 r.value = slvr->get_var_value();
 r.bound = slvr->get_lb();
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
 unsigned seed = 0;
 Index n = 10;
 Index m = 40;
 if( argc > 1 )
  seed = std::stoul( argv[ 1 ] );
 if( argc > 2 )
  n = std::stoul( argv[ 2 ] );
 if( argc > 3 )
  m = std::stoul( argv[ 3 ] );

 // the master problems are HiGHS's [see MPBCfg-agg.txt]
 if( ! Solver::has_Solver( "HiGHSMILPSolver" ) ) {
  cout << "HiGHSMILPSolver is not in this build: nothing to do" << endl;
  return( 77 );
  }

 cout << std::setprecision( 10 );

 for( unsigned s = seed ; s < seed + 3 ; ++s ) {
  double v = Inf< double >();
  for( Index j = 0 ; j < std::size( NAME ) ; ++j )
   for( bool cutoff : { false , true } ) {
    const std::string inst = "seed " + std::to_string( s ) + " " +
                             NAME[ j ] + ( cutoff ? " cutoff" : "" );
    const double cut = cutoff ? v - GAP * std::max( 1.0 , std::abs( v ) )
                              : - Inf< double >();
    const auto r = solve( n , m , s , j , cut );
    if( j == 0 && ! cutoff )
     v = r.value;
    cout << inst << ": " << r.status << ", value " << r.value << ", bound "
	 << r.bound << ", " << r.iters << " iterations, "
	 << AggregateProbe::Rows << " rows, max |lambda - 1| "
	 << AggregateProbe::LambdaDev << endl;
    check( AggregateProbe::RowViol <= TOL ,
	   inst + ": the rows are below the function (" +
	   std::to_string( AggregateProbe::RowViol ) + ")" );
    check( AggregateProbe::AggErr <= ATOL ,
	   inst + ": the aggregated error is that of the aggregate (" +
	   std::to_string( AggregateProbe::AggErr ) + ")" );
    check( AggregateProbe::DecrErr <= TOL ,
	   inst + ": the predicted decrease is the sum of those of the "
	   "components (" + std::to_string( AggregateProbe::DecrErr ) + ")" );
    }
  }

 if( failed )
  cout << RED( KO ) << "   " << failed << " checks failed" << endl;
 else
  cout << GREEN( ok ) << "   all checks passed" << endl;

 return( failed ? 1 : 0 );
 }

/*--------------------------------------------------------------------------*/
/*------------------------ End File test_aggregation.cpp -------------------*/
/*--------------------------------------------------------------------------*/
