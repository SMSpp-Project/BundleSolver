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
 *   of the box, and a reference value +INF at the same centre (that of a
 *   centre whose value is not known yet) changes no stored constant [see
 *   MasterProblemBlock::set_reference()];
 *
 * - before each master problem, every row of the master, diagonal or
 *   vertical, is a linearization in the global pool of its component, the
 *   aggregates of a full bundle included, which are counted (they are the
 *   rows that are neither pieces nor vertical rows of the data);
 *
 * - before each master problem, the rows of the master that are pieces of a
 *   component give its value at the last point evaluated, i.e., the first
 *   new row of that point, the piece active there, is in the master, also
 *   in the last two BundleSolver, which take two new rows per component at
 *   each point (intBPar3), as the PolyhedralFunction give [see
 *   BCfg-agg.txt], so that a later row of the point may need the place of
 *   the aggregate, where the first one has gone;
 *
 * - after each master problem, the aggregated linearization error of each
 *   component is the error at the stability centre of its aggregated
 *   linearization, i.e.,
 *   \f[
 *     \Sigma^* = f( \bar{x} ) - z^* \bar{x} - \alpha^* \; ,
 *   \f]
 *   with \f$ z^* \f$ and \f$ \alpha^* \f$ the aggregate subgradient and
 *   constant, both divided by the mass of the rows of the component [see
 *   MasterProblemBlock::get_component_mass()], and, when the global
 *   lower bound and the level row have no mass, the predicted decrease of
 *   the master is the sum of those of the components and of
 *   \f$ b^\top d^* \f$ [see MasterProblemBlock::get_FiBLambda()];
 *
 * - after each master problem, the combination of the rows of each
 *   component that would replace them in a full bundle [see
 *   MasterProblemBlock::get_aggregate_combination()] has nonnegative
 *   coefficients summing to 1, of diagonal rows only or of vertical rows
 *   only, and with all the rows its diagonal part sums to 1.
 *
 * - after each master problem, the step and the total are those of the
 *   proximal master with the step scale \f$ \tilde{t} \f$ [see
 *   MasterProblemBlock::get_step_scale()], i.e.,
 *   \f[
 *     d^* = - \tilde{t} z^* \; , \quad
 *     - v^* = \Sigma^* + 2 D^*_{\tilde{t}}( z^* ) \; , \quad
 *     \Delta^* = \Sigma^* + D^*_{\tilde{t}}( z^* ) \leq - v^* \; ,
 *   \f]
 *   with \f$ z^* \f$ and \f$ \Sigma^* \f$ the normalized aggregate and
 *   error of the whole master, in both forms.
 *
 * The minimum of the problem is computed as that of a linear program, and
 * the bound of each run has to be below it and the value above it. The
 * status, the value and the bound of each run (a bundle of three items
 * converges slowly, and the runs stop at intMaxIter) and the largest
 * | lambda - 1 | of its master problems are printed, and the status is
 * checked not to be kInfeasible or kUnbounded, the problem being feasible
 * and bounded; kError is not checked against: the active set QP solver of
 * HiGHS may fail on a master problem, and then the run ends in kError, and
 * the checks that the bundle always has room and that the master has the
 * row of the last point are skipped.
 *
 * The test is skipped (exit status 77) if HiGHSMILPSolver is not in the
 * build.
 *
 *       ./aggregation_test [seed n m nv]
 *       seed: pseudo-random generator seed of the first instance [0]
 *       n:    number of variables [10]
 *       m:    number of pieces of each component [40]
 *       nv:   number of vertical rows of the first component [0]
 *
 * With nv > 0 the domain of the first component is cut by nv random
 * vertical rows, which share its bundle with the diagonal ones, and each
 * run is also checked not to end for lack of room in the bundle and to have
 * aggregates in its master problems.
 *
 * The 9th BundleSolver, the dual proximal one with intVrtMng 2, keeps every
 * vertical item: it is checked never to remove, free nor aggregate one, and
 * with nv > 0 it may end in kError for lack of room in the bundle, which is
 * what the parameter means, the other runs being checked to have aggregated
 * vertical items on the fixed instance below. The 10th BundleSolver sums the
 * two components into a single group (dblCmpAggr 1), which is checked to
 * share among them an accuracy of the multipliers that a component has
 * alone, at most 1e-7 [see C05SumFunction], on the instance of seed 0; it is
 * registered to the Block in every run, as the others are in its own, and
 * none of them sees the linearizations of the others.
 *
 * Three instances are solved, from seed on, and then a fixed one whose
 * starting point is out of the domain of the first component, which has no
 * lower bound of its own: with the cutoff as the global lower bound, its
 * bundle fills with vertical rows, all active, while the mass lambda of the
 * diagonal rows is zero (all of it is on the global lower bound), and the
 * first point in the domain needs their vertical aggregate to have room.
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
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "AbstractBlock.h"

#include "BlockSolverConfig.h"

#include "CDASolver.h"

#include "ColVariable.h"

#include "FRealObjective.h"

#include "FRowConstraint.h"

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
const double ATOL = 1e-4;    ///< that of the aggregated error, which in the
                             ///< primal master comes from dual values
const int NPTS = 200;        ///< random points and vertices of the box

static const char * const NAME[] = { "dual proximal" , "dual level" ,
                                     "dual doubly" , "primal proximal" ,
                                     "primal level" , "primal doubly" ,
                                     "dual proximal 2 rows" ,
                                     "primal proximal 2 rows" ,
                                     "dual proximal vertical kept" };

/// the BundleSolver of BSPar-agg.txt that keeps every vertical item
/// (intVrtMng 2), the last of NAME
const Index KEEP = std::size( NAME ) - 1;

/// the BundleSolver of BSPar-agg.txt that sums the components into a single
/// group, the one after those of NAME [see check_group()]
const Index GROUP = std::size( NAME );

static int failed = 0;

const Index K = 2;           ///< number of polyhedral components

static std::vector< MultiVector > FA;  ///< the pieces of each component
static std::vector< RealVector > Fc;   ///< and their constants
static MultiVector FH;                 ///< the vertical rows of the first
static RealVector Fe;                  ///< and their constants
static RealVector Fb;                  ///< the linear part
static std::vector< ColVariable > * FX = nullptr;  ///< the variables
static std::vector< PolyhedralFunction * > FP;     ///< the components

/*--------------------------------------------------------------------------*/

/// the value of the k-th polyhedral component at x

static double f_value( Index k , const std::vector< double > & x )
{
 if( k == 0 )  // + INF out of the domain
  for( Index i = 0 ; i < FH.size() ; ++i ) {
   double v = Fe[ i ];
   for( Index j = 0 ; j < x.size() ; ++j )
    v += FH[ i ][ j ] * x[ j ];
   if( v > 1e-9 )
    return( Inf< double >() );
   }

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
  check_reference();
  check_rows();
  check_model();
  const int rc = real()->compute( changedvars );
  if( rc == kError )
   ++MPErr;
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

 /// the largest distance of a row of the master from the global pool of its
 /// component, relative
 static inline double PoolErr = 0;

 /// the number of rows of the master that are neither pieces nor vertical
 /// rows of the data, i.e., aggregates
 static inline long AggRows = 0;

 /// the largest | sum - 1 | of the coefficients of an aggregate combination
 static inline double CombErr = 0;

 /// the number of coefficients of an aggregate combination that are
 /// negative or of a row of the wrong kind
 static inline long CombBad = 0;

 /// the number of master problems whose Solver returned kError
 static inline long MPErr = 0;

 /// the largest | lambda - 1 | of a master problem
 static inline double LambdaDev = 0;

 /// the largest error of d* = - t~ z*, - v* = Sigma* + 2 D*_{t~}( z* ) and
 /// Delta* <= - v*, relative
 static inline double StepErr = 0;

 /// the number of rows checked
 static inline long Rows = 0;

 /// the number of stored constants that a reference value +INF changes
 static inline long RefChg = 0;

 /// the largest gap between a component and its model at the last point
 /// evaluated, relative
 static inline double ModelGap = 0;

 static void reset( void ) {
  RowViol = AggErr = DecrErr = LambdaDev = ModelGap = PoolErr = CombErr = 0;
  StepErr = 0;
  Rows = RefChg = AggRows = CombBad = MPErr = 0;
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

 /// a reference value +INF at the same stability centre, as that of a
 /// centre whose value is not known yet, leaves every stored constant and
 /// reference value as it is [see MasterProblemBlock::set_reference()]

 void check_reference( void ) {
  auto mp = mpb();
  const auto xb = mp->get_x_bar();
  const auto F = mp->get_F_at_x_bar();
  if( xb.empty() || ( F.size() != K ) )
   return;
  std::vector< std::vector< double > > b( K );
  for( Index k = 0 ; k < K ; ++k )
   if( auto pfb = dynamic_cast< PolyhedralFunctionBlock * >(
				      mp->get_hard_component( int( k ) ) ) )
    b[ k ] = pfb->get_PolyhedralFunction().get_b();

  mp->set_reference( xb , std::vector< double >( K , Inf< double >() ) );

  for( Index k = 0 ; k < K ; ++k ) {
   if( ! ( mp->get_F_at_x_bar( int( k ) ) == F[ k ] ) )
    ++RefChg;
   auto pfb = dynamic_cast< PolyhedralFunctionBlock * >(
				      mp->get_hard_component( int( k ) ) );
   if( ! pfb )
    continue;
   const auto & bk = pfb->get_PolyhedralFunction().get_b();
   for( Index i = 0 ; i < std::min( bk.size() , b[ k ].size() ) ; ++i )
    if( ! ( std::abs( bk[ i ] - b[ k ][ i ] ) <=
	    1e-9 * std::max( 1.0 , std::abs( b[ k ][ i ] ) ) ) )
     ++RefChg;
   }
  }

 /// every row of the master, read back as the linearization ( g , alpha )
 /// that add_cut() was given, against the global pool of its component, and
 /// every diagonal one against the function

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
   const bool vert = pf.is_row_vertical( i );
   // the dual master stores - g [see MasterProblemBlock::add_cut()]
   std::vector< double > g( A[ i ] );
   if( ! mp->is_primal() )
    for( auto & gj : g )
     gj = - gj;
   // the stored constant is affine in the raw one
   const double s0 = mp->get_stored_constant( int( k ) , g , 0.0 , vert );
   const double s1 = mp->get_stored_constant( int( k ) , g , 1.0 , vert );
   if( s1 == s0 )
    continue;
   const double alpha = ( b[ i ] - s0 ) / ( s1 - s0 );
   check_pool( k , g , alpha , vert );
   if( vert )
    continue;
   ++Rows;
   for( const auto & x : pts ) {
    double row = alpha;
    for( Index j = 0 ; j < n ; ++j )
     row += g[ j ] * x[ j ];
    const double f = f_value( k , x );
    if( ! std::isfinite( f ) )
     continue;
    const double viol = ( row - f ) /
                        std::max( { 1.0 , std::abs( f ) , std::abs( row ) } );
    RowViol = std::max( RowViol , viol );
    }
   }
  }

 /// the distance of the row ( g , alpha ) of the master from the closest
 /// linearization of the same kind in the global pool of the k-th component,
 /// and whether it is an aggregate, i.e., neither a piece nor a vertical row
 /// of the data

 void check_pool( Index k , const std::vector< double > & g , double alpha ,
                  bool vert ) {
  if( FP.size() != K )
   return;
  auto pf = FP[ k ];
  const auto n = g.size();
  auto dist = [ & ]( const std::vector< double > & h , double c ) {
   double d = std::abs( alpha - c ) / std::max( 1.0 , std::abs( c ) );
   for( Index j = 0 ; j < n ; ++j )
    d = std::max( d , std::abs( g[ j ] - h[ j ] ) /
                      std::max( 1.0 , std::abs( h[ j ] ) ) );
   return( d );
   };

  double best = Inf< double >();
  const auto np = pf->get_int_par( C05Function::intGPMaxSz );
  std::vector< double > h( n );
  for( Index p = 0 ; p < Index( np ) ; ++p ) {
   if( ( ! pf->is_linearization_there( p ) ) ||
       ( pf->is_linearization_vertical( p ) != vert ) )
    continue;
   pf->get_linearization_coefficients( h.data() ,
                                      Function::Range( 0 , n ) , p );
   best = std::min( best , dist( h , pf->get_linearization_constant( p ) ) );
   }
  PoolErr = std::max( PoolErr , best );

  const auto & D = vert ? FH : FA[ k ];
  const auto & c = vert ? Fe : Fc[ k ];
  for( Index p = 0 ; p < ( ( vert && k ) ? 0 : D.size() ) ; ++p )
   if( ( D[ p ].size() == n ) && ( dist( D[ p ] , c[ p ] ) <= 1e-9 ) )
    return;
  ++AggRows;
  }

 /// the rows of the master that are pieces of the component give its value
 /// at the last point evaluated, i.e., the first new row of that point, the
 /// piece active there, is in the master; the point is that of the
 /// Variable, if the value of the component there is the last it computed

 void check_model( void ) {
  if( ! FX )
   return;
  auto mp = mpb();
  std::vector< double > x( FX->size() );
  for( Index j = 0 ; j < x.size() ; ++j )
   x[ j ] = ( *FX )[ j ].get_value();
  for( Index k = 0 ; k < K ; ++k ) {
   auto pfb = dynamic_cast< PolyhedralFunctionBlock * >(
				     mp->get_hard_component( int( k ) ) );
   if( ! pfb )
    continue;
   const double f = f_value( k , x );
   if( ( ! std::isfinite( f ) ) || ( FP.size() != K ) ||
       ( ! ( std::abs( FP[ k ]->get_value() - f ) <=
             1e-9 * std::max( 1.0 , std::abs( f ) ) ) ) )
    continue;
   auto & pf = pfb->get_PolyhedralFunction();
   const auto & A = pf.get_A();
   double mod = - BND;
   for( PolyhedralFunction::Index i = 0 ; i < pf.get_nrows() ; ++i ) {
    if( pf.is_row_vertical( i ) || ( A[ i ].size() != x.size() ) )
     continue;
    // the dual master stores - g [see MasterProblemBlock::add_cut()]
    const double sg = mp->is_primal() ? 1 : -1;
    for( Index p = 0 ; p < FA[ k ].size() ; ++p ) {
     bool same = true;
     for( Index j = 0 ; same && ( j < x.size() ) ; ++j )
      same = std::abs( sg * A[ i ][ j ] - FA[ k ][ p ][ j ] ) <=
             1e-9 * std::max( 1.0 , std::abs( FA[ k ][ p ][ j ] ) );
     if( ! same )
      continue;
     double v = Fc[ k ][ p ];
     for( Index j = 0 ; j < x.size() ; ++j )
      v += FA[ k ][ p ][ j ] * x[ j ];
     mod = std::max( mod , v );
     }
    }
   ModelGap = std::max( ModelGap , ( f - mod ) /
                                   std::max( 1.0 , std::abs( f ) ) );
   }
  }

 /// the aggregated linearization error of the component against the error
 /// at the stability centre of its aggregated linearization

 void check_aggregate( void ) {
  auto mp = mpb();
  check_step();
  const double mass = mp->get_lambda();
  if( ! mp->uses_pure_level_aggregation() )
   LambdaDev = std::max( LambdaDev , std::abs( mp->get_lambda() - 1 ) );
  for( Index k = 0 ; k < K ; ++k )
   check_combination( int( k ) , 1e-12 * std::max( 1.0 , std::abs( mass ) ) );
  if( ! ( mass > 1e-6 ) )
   return;
  for( Index k = 0 ; k < K ; ++k )
   check_aggregate( int( k ) );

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

 /// the combination of the rows of the k-th component that would replace
 /// them in a full bundle is a convex one of diagonal rows or of vertical
 /// rows, and with all the rows its diagonal part is convex

 void check_combination( int k , double eps ) {
  auto mp = mpb();
  for( bool all : { false , true } ) {
   std::vector< std::pair< int , double > > comb;
   const bool vertical = mp->get_aggregate_combination( k , comb , eps ,
                                                        all );
   if( comb.empty() )
    continue;
   double sum = 0;
   for( const auto & [ slot , c ] : comb ) {
    const bool diag = mp->is_subgradient( k , slot );
    if( ( c < 0 ) || ( ( ! all ) && ( diag == vertical ) ) ||
        ( all && vertical && diag ) )
     ++CombBad;
    if( diag != vertical )
     sum += c;
    }
   CombErr = std::max( CombErr , std::abs( sum - 1 ) );
   }
  }

 /// the step and the total of the master are those of the proximal master
 /// with the step scale t~ [see MasterProblemBlock::get_step_scale()]

 void check_step( void ) {
  auto mp = mpb();
  if( mp->uses_pure_level_aggregation() && ( ! mp->aggregate_is_valid() ) )
   return;
  const double v = mp->get_FiBLambda();
  const double ts = mp->get_step_scale();
  if( ( ! std::isfinite( v ) ) || ( ! ( ts > 0 ) ) ||
      ( ! std::isfinite( ts ) ) )
   return;
  const auto d = mp->get_d_vector();
  const auto z = mp->get_z_vector();
  double dz = 0;
  double dn = std::max( 1.0 , ts );
  for( Index j = 0 ; j < std::min( d.size() , z.size() ) ; ++j ) {
   dz = std::max( dz , std::abs( d[ j ] + ts * z[ j ] ) );
   dn = std::max( dn , std::abs( d[ j ] ) );
   }
  StepErr = std::max( StepErr , dz / dn );
  const double sigma = mp->get_aggregated_alpha();
  const double D = mp->get_conjugate_stabilization( ts );
  const double scale = std::max( { 1.0 , std::abs( v ) , std::abs( sigma ) ,
                                   D } );
  StepErr = std::max( StepErr , std::abs( v + sigma + 2 * D ) / scale );
  StepErr = std::max( StepErr , ( sigma + D + v ) / scale );
  }

 void check_aggregate( int k ) {
  auto mp = mpb();
  // the aggregate is a convex combination of the rows of the component
  // once divided by their mass [see MasterProblemBlock::get_component_mass()]
  const double mass = mp->get_component_mass( k );
  if( ! ( mass > 1e-6 ) )
   return;
  const auto z = mp->get_aggregated_subgradient( k );
  const auto & xb = mp->get_x_bar();
  const double fxb = mp->get_F_at_x_bar( k );
  const double a = mp->get_raw_aggregated_alpha_with_LB( k ) / mass;
  double zx = 0;
  for( Index j = 0 ; j < std::min( z.size() , xb.size() ) ; ++j )
   zx += z[ j ] * xb[ j ];
  const double sigma = mp->get_aggregated_alpha( k );
  const double err = std::abs( sigma - ( fxb - zx - a ) ) /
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

/// the instance of FA, Fc, FH, Fe and Fb, the first component with lower
/// bound lb0 and the second with - BND

static AbstractBlock * build_block( double lb0 );

/// an instance: n variables, K components of m pieces each, the first with
/// nv vertical rows h^T x + e <= 0, with e < 0 so that 0 is in its domain

static AbstractBlock * make_block( Index n , Index m , Index nv ,
                                   unsigned seed )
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
 Fb = b;
 FH.assign( nv , RealVector( n ) );
 Fe.assign( nv , 0 );
 for( Index i = 0 ; i < nv ; ++i ) {
  for( auto & hij : FH[ i ] )
   hij = 10 * dis( rg );
  Fe[ i ] = - 3 + 2 * dis( rg );
  }

 return( build_block( - BND ) );
 }

/*--------------------------------------------------------------------------*/

/// the data of phase 0: 3 variables, 2 pieces per component, and the
/// domain x_j <= - 0.5 - 0.1 j of the first component, which does not have
/// the starting point 0

static void phase0_data( void )
{
 FA = { { { 1 , 1 , 1 } , { -1 , 0 , 1 } } ,
        { { 0 , 1 , -1 } , { 1 , -1 , 0 } } };
 Fc = { { 0 , 0 } , { 0 , 1 } };
 Fb = { 0.1 , 0.2 , 0.3 };
 FH = { { 1 , 0 , 0 } , { 0 , 1 , 0 } , { 0 , 0 , 1 } };
 Fe = { 0.5 , 0.6 , 0.7 };
 }

/*--------------------------------------------------------------------------*/

/// the instance of phase 0, whose first component has no lower bound

static AbstractBlock * make_phase0( void )
{
 phase0_data();
 return( build_block( - Inf< double >() ) );
 }

/*--------------------------------------------------------------------------*/

static AbstractBlock * build_block( double lb0 )
{
 const Index n = Fb.size();
 const Index nv = FH.size();
 const auto & b = Fb;

 auto root = new AbstractBlock();
 FP.assign( K , nullptr );

 auto x = new std::vector< ColVariable >( n );
 root->add_static_variable( *x , "x" );
 FX = x;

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

  MultiVector A( FA[ k ] );
  RealVector c( Fc[ k ] );
  PolyhedralFunction::BoolVector vert;
  if( ( k == 0 ) && nv ) {
   A.insert( A.end() , FH.begin() , FH.end() );
   c.insert( c.end() , Fe.begin() , Fe.end() );
   vert.assign( A.size() , false );
   std::fill( vert.end() - nv , vert.end() , true );
   }
  auto PF = new PolyhedralFunction( std::move( vars ) , std::move( A ) ,
                                    std::move( c ) , k ? - BND : lb0 ,
                                    true ,
                                    nullptr , std::move( vert ) );
  FP[ k ] = PF;
  auto objs = new FRealObjective( sub , PF );
  objs->set_sense( Objective::eMin , eNoMod );
  sub->set_objective( objs , eNoMod );
  root->add_nested_Block( sub );
  }

 return( root );
 }

/*--------------------------------------------------------------------------*/

/// the minimum of the last instance of FA, Fc, FH, Fe and Fb, that of the
/// linear program min { b^T x + sum_k v_k : v_k >= a_{ki}^T x + c_{ki} ,
/// h_i^T x + e_i <= 0 , -1 <= x <= 1 } solved by the Solver of
/// BSPar-agg-lp.txt

static double lp_value( void )
{
 const Index n = Fb.size();
 auto lp = new AbstractBlock();

 auto x = new std::vector< ColVariable >( n );
 lp->add_static_variable( *x , "x" );
 auto v = new std::vector< ColVariable >( K );
 for( auto & vk : *v )
  vk.is_positive( false , eNoMod );
 lp->add_static_variable( *v , "v" );

 auto box = new std::vector< BoxConstraint >( n );
 for( Index i = 0 ; i < n ; ++i ) {
  ( *box )[ i ].set_variable( &(*x)[ i ] );
  ( *box )[ i ].set_lhs( -1 );
  ( *box )[ i ].set_rhs( 1 );
  }
 lp->add_static_constraint( *box , "box" );

 auto rows = new std::vector< FRowConstraint >( K * FA[ 0 ].size() );
 Index r = 0;
 for( Index k = 0 ; k < K ; ++k )
  for( Index i = 0 ; i < FA[ k ].size() ; ++i , ++r ) {
   LinearFunction::v_coeff_pair pairs( 1 , { &(*v)[ k ] , 1.0 } );
   for( Index j = 0 ; j < n ; ++j )
    pairs.emplace_back( &(*x)[ j ] , - FA[ k ][ i ][ j ] );
   ( *rows )[ r ].set_function( new LinearFunction( std::move( pairs ) ) ,
                                eNoMod );
   ( *rows )[ r ].set_lhs( Fc[ k ][ i ] , eNoMod );
   ( *rows )[ r ].set_rhs( Inf< double >() , eNoMod );
   }
 lp->add_static_constraint( *rows , "rows" );

 auto dom = new std::vector< FRowConstraint >( FH.size() );
 for( Index i = 0 ; i < FH.size() ; ++i ) {
  LinearFunction::v_coeff_pair pairs;
  for( Index j = 0 ; j < n ; ++j )
   pairs.emplace_back( &(*x)[ j ] , FH[ i ][ j ] );
  ( *dom )[ i ].set_function( new LinearFunction( std::move( pairs ) ) ,
                              eNoMod );
  ( *dom )[ i ].set_lhs( - Inf< double >() , eNoMod );
  ( *dom )[ i ].set_rhs( - Fe[ i ] , eNoMod );
  }
 lp->add_static_constraint( *dom , "dom" );

 LinearFunction::v_coeff_pair pairs;
 for( Index j = 0 ; j < n ; ++j )
  pairs.emplace_back( &(*x)[ j ] , Fb[ j ] );
 for( Index k = 0 ; k < K ; ++k )
  pairs.emplace_back( &(*v)[ k ] , 1.0 );
 auto obj = new FRealObjective( lp ,
                                new LinearFunction( std::move( pairs ) ) );
 obj->set_sense( Objective::eMin , eNoMod );
 lp->set_objective( obj , eNoMod );

 auto bsc = dynamic_cast< BlockSolverConfig * >(
                       Configuration::deserialize( "BSPar-agg-lp.txt" ) );
 if( ! bsc ) {
  cerr << "Error: BSPar-agg-lp.txt does not hold a BlockSolverConfig" << endl;
  exit( 1 );
  }
 bsc->apply( lp );
 auto slvr = lp->get_registered_solvers().front();
 const int st = slvr->compute( false );
 const double val = ( st == Solver::kOK ) ? slvr->get_var_value()
                                          : std::nan( "" );
 bsc->clear();
 bsc->apply( lp );
 delete bsc;
 delete lp;
 return( val );
 }

/*--------------------------------------------------------------------------*/

/// what a run gives

struct Run {
 int status;     ///< the return value of compute()
 double value;   ///< the value of the solution
 double bound;   ///< the lower bound
 long iters;     ///< the number of iterations
 bool mpfail;    ///< true if the Solver of a master problem has failed
 BundleSolver::VerticalStats vs;  ///< what happened to the vertical items
 double mlt;     ///< the sum of dblAAccMlt over the components
 double mltmax;  ///< the largest dblAAccMlt of a component
 };

/*--------------------------------------------------------------------------*/

/// a run of the j-th BundleSolver of BSPar-agg.txt on a fresh instance, that
/// of phase 0 if seed is the largest unsigned, with the cutoff that a point
/// reaches set to cut

static Run solve( Index n , Index m , Index nv , unsigned seed , Index j ,
                  double cut )
{
 auto root = ( seed == unsigned( -1 ) ) ? make_phase0()
                                        : make_block( n , m , nv , seed );
 auto bsc = dynamic_cast< BlockSolverConfig * >(
                          Configuration::deserialize( "BSPar-agg.txt" ) );
 if( ! bsc ) {
  cerr << "Error: BSPar-agg.txt does not hold a BlockSolverConfig" << endl;
  exit( 1 );
  }
 bsc->apply( root );

 // the Function of each component gives up to 3 rows at each point
 auto bc = dynamic_cast< BlockConfig * >(
                     Configuration::deserialize( "BCfg-agg.txt" ) );
 if( ! bc ) {
  cerr << "Error: BCfg-agg.txt does not hold a BlockConfig" << endl;
  exit( 1 );
  }
 bc->apply( root );
 delete bc;

 auto slvr = dynamic_cast< BundleSolver * >(
             *std::next( root->get_registered_solvers().begin() , j ) );
 slvr->set_par( Solver::dblLwCutOff , cut );

 AggregateProbe::reset();
 Run r;
 r.mpfail = false;
 // the active set QP solver of HiGHS may fail on a master, and then
 // HiGHSMILPSolver returns kError or throws: the run has no answer, which
 // is not what is checked here
 try {
  r.status = slvr->compute( false );
  }
 catch( std::runtime_error & e ) {
  cout << "the master Solver failed: " << e.what() << endl;
  r.status = Solver::kError;
  r.mpfail = true;
  }
 if( AggregateProbe::MPErr > 0 ) {
  cout << "the master Solver failed " << AggregateProbe::MPErr << " times"
       << endl;
  r.mpfail = true;
  }
 r.value = slvr->get_var_value();
 r.bound = slvr->get_lb();
 r.iters = slvr->get_elapsed_iterations();
 r.vs = slvr->get_vertical_stats();
 r.mlt = r.mltmax = 0;
 for( auto f : FP ) {
  const double a = f->get_dbl_par( C05Function::dblAAccMlt );
  r.mlt += a;
  r.mltmax = std::max( r.mltmax , a );
  }

 bsc->clear();
 bsc->apply( root );
 delete bsc;
 delete root;
 FX = nullptr;
 FP.clear();
 return( r );
 }

/*--------------------------------------------------------------------------*/

/// the BundleSolver that keeps every vertical item (intVrtMng 2) never
/// removes, frees nor aggregates one, whatever its status

static void check_kept( const std::string & inst , const Run & r )
{
 check( ( r.vs.removed == 0 ) && ( r.vs.freed == 0 ) &&
	( r.vs.aggregated == 0 ) ,
	inst + ": no vertical item is removed, freed nor aggregated (" +
	std::to_string( r.vs.removed ) + ", " +
	std::to_string( r.vs.freed ) + ", " +
	std::to_string( r.vs.aggregated ) + ")" );
 }

/*--------------------------------------------------------------------------*/

/// the BundleSolver that sums the components into a single group gives it
/// the accuracy of the multipliers that each component has when the
/// components are apart (in the first BundleSolver of BSPar-agg.txt), at
/// most 1e-7, which the group shares out among them: the errors of the
/// members add up, and their accuracies sum to that of the group, not to
/// that of a component times their number

static void check_group( void )
{
 const double apart = std::min( 1e-7 , solve( 10 , 40 , 0 , 0 , 0 ,
                                              - Inf< double >() ).mltmax );
 const auto r = solve( 10 , 40 , 0 , 0 , GROUP , - Inf< double >() );
 const double vlp = lp_value();
 const std::string inst = "seed 0 a single group";
 cout << inst << ": " << r.status << ", value " << r.value << ", bound "
      << r.bound << ", " << r.iters << " iterations, dblAAccMlt "
      << r.mlt << " in all" << endl;
 std::ostringstream mlt;
 mlt << r.mlt << " against " << apart;
 check( r.mlt <= apart * ( 1 + 1e-12 ) ,
	inst + ": the members share the accuracy of the multipliers of a "
	"component apart (" + mlt.str() + ")" );
 const double eps = TOL * std::max( 1.0 , std::abs( vlp ) );
 check( r.bound <= vlp + eps ,
	inst + ": the bound is below the minimum (" +
	std::to_string( r.bound - vlp ) + ")" );
 check( r.value >= vlp - eps ,
	inst + ": the value is above the minimum (" +
	std::to_string( r.value - vlp ) + ")" );
 }

/*--------------------------------------------------------------------------*/

int main( int argc , char ** argv )
{
 unsigned seed = 0;
 Index n = 10;
 Index m = 40;
 Index nv = 0;
 if( argc > 1 )
  seed = std::stoul( argv[ 1 ] );
 if( argc > 2 )
  n = std::stoul( argv[ 2 ] );
 if( argc > 3 )
  m = std::stoul( argv[ 3 ] );
 if( argc > 4 )
  nv = std::stoul( argv[ 4 ] );

 // the master problems are HiGHS's [see MPBCfg-agg.txt]
 if( ! Solver::has_Solver( "HiGHSMILPSolver" ) ) {
  cout << "HiGHSMILPSolver is not in this build: nothing to do" << endl;
  return( 77 );
  }

 cout << std::setprecision( 10 );

 for( unsigned s = seed ; s < seed + 3 ; ++s ) {
  double v = Inf< double >();
  double vlp = Inf< double >();
  for( Index j = 0 ; j < std::size( NAME ) ; ++j )
   for( bool cutoff : { false , true } ) {
    const std::string inst = "seed " + std::to_string( s ) + " " +
                             NAME[ j ] + ( cutoff ? " cutoff" : "" );
    const double cut = cutoff ? v - GAP * std::max( 1.0 , std::abs( v ) )
                              : - Inf< double >();
    const auto r = solve( n , m , nv , s , j , cut );
    if( j == 0 && ! cutoff ) {
     v = r.value;
     vlp = lp_value();
     cout << "seed " << s << ": minimum " << vlp << endl;
     }
    cout << inst << ": " << r.status << ", value " << r.value << ", bound "
	 << r.bound << ", " << r.iters << " iterations, "
	 << AggregateProbe::Rows << " rows, max |lambda - 1| "
	 << AggregateProbe::LambdaDev << endl;
    check( AggregateProbe::RowViol <= TOL ,
	   inst + ": the rows are below the function (" +
	   std::to_string( AggregateProbe::RowViol ) + ")" );
    check( AggregateProbe::RefChg == 0 ,
	   inst + ": a reference value +INF changes no stored constant (" +
	   std::to_string( AggregateProbe::RefChg ) + ")" );
    check( AggregateProbe::AggErr <= ATOL ,
	   inst + ": the aggregated error is that of the aggregate (" +
	   std::to_string( AggregateProbe::AggErr ) + ")" );
    const double eps = TOL * std::max( 1.0 , std::abs( vlp ) );
    check( r.bound <= vlp + eps ,
	   inst + ": the bound is below the minimum (" +
	   std::to_string( r.bound - vlp ) + ")" );
    check( r.value >= vlp - eps ,
	   inst + ": the value is above the minimum (" +
	   std::to_string( r.value - vlp ) + ")" );
    check( ( r.status != Solver::kInfeasible ) &&
	   ( r.status != Solver::kUnbounded ) ,
	   inst + ": the run is not infeasible nor unbounded (" +
	   std::to_string( r.status ) + ")" );
    check( AggregateProbe::PoolErr <= TOL ,
	   inst + ": the rows of the master are in the global pool (" +
	   std::to_string( AggregateProbe::PoolErr ) + ")" );
    if( nv && ( j != KEEP ) )
     check( AggregateProbe::AggRows > 0 ,
	    inst + ": the master has aggregates (" +
	    std::to_string( AggregateProbe::AggRows ) + ")" );
    check( ( AggregateProbe::CombBad == 0 ) &&
	   ( AggregateProbe::CombErr <= 1e-9 ) ,
	   inst + ": the aggregates are convex combinations (" +
	   std::to_string( AggregateProbe::CombBad ) + ", " +
	   std::to_string( AggregateProbe::CombErr ) + ")" );
    if( nv && ( j != KEEP ) )
     check( r.mpfail || ( r.status != Solver::kError ) ,
	    inst + ": the bundle always has room (" +
	    std::to_string( r.status ) + ")" );
    if( j == KEEP )
     check_kept( inst , r );
    if( ! r.mpfail )
     check( AggregateProbe::ModelGap <= TOL ,
	    inst + ": the master has the row of the last point (" +
	    std::to_string( AggregateProbe::ModelGap ) + ")" );
    check( AggregateProbe::StepErr <= ATOL ,
	   inst + ": the step is - t~ z* and - v* = Sigma* + 2 D*_{t~}( z* ) "
	   ">= Delta* (" + std::to_string( AggregateProbe::StepErr ) + ")" );
    check( AggregateProbe::DecrErr <= TOL ,
	   inst + ": the predicted decrease is the sum of those of the "
	   "components (" + std::to_string( AggregateProbe::DecrErr ) + ")" );
    }
  }

 // phase 0, with the cutoff below the minimum as the global lower bound
 phase0_data();
 const double vlp = lp_value();
 cout << "phase 0: minimum " << vlp << endl;
 for( Index j = 0 ; j < std::size( NAME ) ; ++j ) {
  const std::string inst = std::string( "phase 0 " ) + NAME[ j ];
  const auto r = solve( 0 , 0 , 0 , unsigned( -1 ) , j , vlp - 1 );
  cout << inst << ": " << r.status << ", value " << r.value << ", bound "
       << r.bound << ", " << r.iters << " iterations" << endl;
  if( j == KEEP )
   check_kept( inst , r );
  else {
   check( r.mpfail || ( r.status != Solver::kError ) ,
	  inst + ": the bundle always has room (" +
	  std::to_string( r.status ) + ")" );
   check( r.vs.aggregated > 0 ,
	  inst + ": vertical items are aggregated (" +
	  std::to_string( r.vs.aggregated ) + ")" );
   }
  check( ( r.status != Solver::kInfeasible ) &&
	 ( r.status != Solver::kUnbounded ) ,
	 inst + ": the run is not infeasible nor unbounded (" +
	 std::to_string( r.status ) + ")" );
  check( AggregateProbe::PoolErr <= TOL ,
	 inst + ": the rows of the master are in the global pool (" +
	 std::to_string( AggregateProbe::PoolErr ) + ")" );
  check( ( AggregateProbe::CombBad == 0 ) &&
	 ( AggregateProbe::CombErr <= 1e-9 ) ,
	 inst + ": the aggregates are convex combinations (" +
	 std::to_string( AggregateProbe::CombBad ) + ", " +
	 std::to_string( AggregateProbe::CombErr ) + ")" );
  const double eps = TOL * std::max( 1.0 , std::abs( vlp ) );
  check( r.bound <= vlp + eps ,
	 inst + ": the bound is below the minimum (" +
	 std::to_string( r.bound - vlp ) + ")" );
  check( r.value >= vlp - eps ,
	 inst + ": the value is above the minimum (" +
	 std::to_string( r.value - vlp ) + ")" );
  check( AggregateProbe::RowViol <= TOL ,
	 inst + ": the rows are below the function (" +
	 std::to_string( AggregateProbe::RowViol ) + ")" );
  }

 check_group();

 if( failed )
  cout << RED( KO ) << "   " << failed << " checks failed" << endl;
 else
  cout << GREEN( ok ) << "   all checks passed" << endl;

 return( failed ? 1 : 0 );
 }

/*--------------------------------------------------------------------------*/
/*------------------------ End File test_aggregation.cpp -------------------*/
/*--------------------------------------------------------------------------*/
