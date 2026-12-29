/*--------------------------------------------------------------------------*/
/*----------------- File test_zeroth_quadratic_e2e.cpp ---------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * End-to-end test of the quadratic "0-th" component of the bundle
 * [see MasterProblemBlock::set_zeroth_quadratic()].
 *
 * The problem is
 * \f[
 *   \min_x \; \frac{1}{2} \sum_j \rho_j x_j^2 + b^\top x +
 *             \max_{i} \{ a_i^\top x + c_i \} \; ,
 * \f]
 * i.e. a regularised risk, which is what the Benders master of a support
 * vector machine and any other strongly convex nonsmooth problem look like.
 * It is solved by each Solver of BSPar-rho.txt, i.e., by the bundle with
 * the proximal stabilization, with the trust region and with none, which
 * sees the quadratic term as the 0-th component of the sum-function and
 * hands it to its master, and as one monolithic quadratic program in
 * ( x , v ) with the epigraph constraints written out, which any
 * general-purpose solver handles. Every value has to agree with the
 * monolithic one.
 *
 * Each instance is also given negated, as the maximization of the concave
 * - f, whose 0-th component has the coefficients - rho / 2 and whose
 * polyhedral one is min_i { - a_i^\top x - c_i }: the bundle minimizes - f
 * again, and it has to give the optimum of f negated. Then the quadratic
 * coefficients are changed between two compute(), both of f and of - f,
 * and the second one has to give the optimum of the new instance.
 *
 * Then x is restricted to the box [ -1 , 1 ]^n and a constant is added to
 * the 0-th component, and each instance is solved with a valid lower bound
 * of the function without the quadratic part Q( x ), i.e., the minimum of
 * f - Q over the box minus delta for a few delta down to 0, which is the
 * bound that the master puts in the row of the value of its model [see
 * BundleSolver::global_LB_row()]; and with a cutoff at f* - Q( x* ) / 2,
 * x* the optimum, which is below f* and hence never reached, but above
 * ( f - Q )( x* ), so that the optimum is cut off if the cutoff is put in
 * that row, as it must not be.
 *
 * Last, a Variable y is added to the 0-th component, of f and of - f, with
 * the term ( r / 2 ) y^2 + b_y y, which lowers the optimum by
 * b_y^2 / ( 2 r ), and then removed, which gives the optimum back.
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
#include <random>

#include "AbstractBlock.h"

#include "BlockSolverConfig.h"

#include "ColVariable.h"

#include "DQuadFunction.h"

#include "FRealObjective.h"

#include "FRowConstraint.h"

#include "LinearFunction.h"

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

const double BND = 1e+6;   ///< global lower bound of the polyhedral component
const double BY = 0.5;     ///< linear coefficient of the Variable added
const double RY = 2;       ///< rho of the Variable added

static int failed = 0;

/*--------------------------------------------------------------------------*/

static void check_close( double got , double expected , double tol ,
                         const std::string & what )
{
 const bool ok = std::abs( got - expected ) <=
                 tol * std::max( 1.0 , std::abs( expected ) );
 cout << ( ok ? GREEN( ok ) : RED( KO ) ) << "   " << what
      << ": " << got << " against " << expected << endl;
 if( ! ok )
  ++failed;
 }

/*--------------------------------------------------------------------------*/

static BlockSolverConfig * apply_bsc( Block * block , const std::string & fn )
{
 auto * bsc = dynamic_cast< BlockSolverConfig * >(
                                     Configuration::deserialize( fn ) );
 if( ! bsc ) {
  cerr << "Error: " << fn << " does not hold a BlockSolverConfig" << endl;
  exit( 1 );
  }
 bsc->apply( block );
 return( bsc );
 }

/*--------------------------------------------------------------------------*/

/// the instance: rows a_i and constants c_i of the polyhedral component,
/// plus the linear part b of the 0-th one

static MultiVector A;
static RealVector c;
static std::vector< double > b_lin;

static void make_instance( Index n , Index m , unsigned seed )
{
 std::mt19937 rg( seed );
 std::uniform_real_distribution<> dis( -1.0 , 1.0 );

 A.resize( m );
 for( auto & Ai : A ) {
  Ai.resize( n );
  for( auto & aij : Ai )
   aij = 10 * dis( rg );
  }

 c.resize( m );
 for( auto & ci : c )
  ci = 10 * dis( rg );

 b_lin.resize( n );
 for( auto & bi : b_lin )
  bi = dis( rg );
 }

/*--------------------------------------------------------------------------*/

/// the problem as the bundle sees it: the quadratic 0-th component in the
/// Objective of the root, the polyhedral one in a sub-Block; with concave,
/// the maximization of - f; with rho2, each Solver solves it, the quadratic
/// coefficients are changed to those of rho2 and the values returned are
/// those of the second compute(); with box, x in [ -1 , 1 ]^n; c0 is the
/// constant of the 0-th component, lb a valid lower bound of the Block and
/// cut the cutoff, both of f and given only with concave false; with added,
/// the Variable y is added to the 0-th component after the first compute(),
/// the values of the second one are written in added and those returned are
/// of the third one, after y is removed again

static std::vector< double > solve_with_bundle(
                     Index n , const std::vector< double > & rho ,
                     const char * bsc_fn , bool concave = false ,
                     const std::vector< double > * rho2 = nullptr ,
                     bool box = false , double c0 = 0 ,
                     double lb = - Inf< double >() ,
                     double cut = - Inf< double >() ,
                     std::vector< double > * added = nullptr )
{
 const double sg = concave ? -1 : 1;
 const auto sense = concave ? Objective::eMax : Objective::eMin;

 auto root = new AbstractBlock();

 auto x = new std::vector< ColVariable >( n );
 for( auto & xi : *x )
  xi.is_unitary( box , eNoMod );
 root->add_static_variable( *x , "x" );

 // the Variable that is added to the 0-th component and removed from it
 auto y = added ? new ColVariable() : nullptr;
 if( y ) {
  y->is_positive( false , eNoMod );
  root->add_static_variable( *y , "y" );
  }

 // the 0-th component: ( 1 / 2 ) sum_j rho_j x_j^2 + b . x, i.e. a
 // DQuadFunction whose quadratic coefficient is rho_j / 2
 DQuadFunction::v_coeff_triple triples( n );
 for( Index i = 0 ; i < n ; ++i )
  triples[ i ] = std::make_tuple( &(*x)[ i ] , sg * b_lin[ i ] ,
                                  sg * rho[ i ] / 2.0 );

 auto f0 = new DQuadFunction( std::move( triples ) , sg * c0 );
 auto obj0 = new FRealObjective( root , f0 );
 obj0->set_sense( sense , eNoMod );
 root->set_objective( obj0 , eNoMod );

 // the hard component, in a sub-Block of its own
 auto sub = new AbstractBlock( root );
 PolyhedralFunction::VarVector vars( n );
 for( Index i = 0 ; i < n ; ++i )
  vars[ i ] = &(*x)[ i ];

 MultiVector As( A );
 RealVector cs( c );
 if( concave ) {
  for( auto & Ai : As )
   for( auto & aij : Ai )
    aij = - aij;
  for( auto & ci : cs )
   ci = - ci;
  }

 auto PF = new PolyhedralFunction( std::move( vars ) , std::move( As ) ,
                                   std::move( cs ) , - sg * BND ,
                                   ! concave );
 auto objs = new FRealObjective( sub , PF );
 objs->set_sense( sense , eNoMod );
 sub->set_objective( objs , eNoMod );
 root->add_nested_Block( sub );

 // a valid lower bound of the function without the quadratic part, if any
 if( lb > - Inf< double >() )
  root->set_valid_lower_bound( lb , false );

 // the cutoff, as a Branch-and-Bound gives it, depends on the instance
 auto bsc = apply_bsc( root , bsc_fn );
 std::vector< double > values;
 for( auto slvr : root->get_registered_solvers() ) {
  if( cut > - Inf< double >() )
   slvr->set_par( Solver::dblLwCutOff , cut );
  slvr->compute( false );
  values.push_back( slvr->get_var_value() );
  }

 if( rho2 ) {
  for( Index i = 0 ; i < n ; ++i )
   f0->modify_term( i , sg * b_lin[ i ] , sg * (*rho2)[ i ] / 2.0 );
  values.clear();
  for( auto slvr : root->get_registered_solvers() ) {
   slvr->compute( false );
   values.push_back( slvr->get_var_value() );
   }
  }

 if( added ) {
  f0->add_variable( y , sg * BY , sg * RY / 2.0 );
  added->clear();
  for( auto slvr : root->get_registered_solvers() ) {
   slvr->compute( false );
   added->push_back( slvr->get_var_value() );
   }
  f0->remove_variable( f0->get_num_active_var() - 1 );
  values.clear();
  for( auto slvr : root->get_registered_solvers() ) {
   slvr->compute( false );
   values.push_back( slvr->get_var_value() );
   }
  }

 bsc->clear();
 bsc->apply( root );
 delete bsc;
 delete root;
 return( values );
 }

/*--------------------------------------------------------------------------*/

/// the same problem written out as one quadratic program in ( x , v )

static double solve_monolithic( Index n , const std::vector< double > & rho ,
                                const char * bsc_fn , bool box = false ,
                                double c0 = 0 ,
                                std::vector< double > * xs = nullptr )
{
 const Index m = A.size();

 auto blk = new AbstractBlock();

 auto x = new std::vector< ColVariable >( n );
 for( auto & xi : *x )
  xi.is_unitary( box , eNoMod );
 auto v = new ColVariable();
 v->is_unitary( false , eNoMod );
 v->is_positive( false , eNoMod );
 blk->add_static_variable( *x , "x" );
 blk->add_static_variable( *v , "v" );

 // v >= a_i . x + c_i for every i
 auto cons = new std::vector< FRowConstraint >( m );
 for( Index i = 0 ; i < m ; ++i ) {
  LinearFunction::v_coeff_pair cf;
  cf.reserve( n + 1 );
  for( Index j = 0 ; j < n ; ++j )
   cf.emplace_back( &(*x)[ j ] , A[ i ][ j ] );
  cf.emplace_back( v , -1.0 );
  (*cons)[ i ].set_function( new LinearFunction( std::move( cf ) ) , eNoMod );
  (*cons)[ i ].set_rhs( - c[ i ] , eNoMod );
  (*cons)[ i ].set_lhs( - Inf< double >() , eNoMod );
  }
 blk->add_static_constraint( *cons , "epi" );

 // ( 1 / 2 ) sum_j rho_j x_j^2 + b . x + v
 DQuadFunction::v_coeff_triple triples;
 triples.reserve( n + 1 );
 for( Index j = 0 ; j < n ; ++j )
  triples.emplace_back( &(*x)[ j ] , b_lin[ j ] , rho[ j ] / 2.0 );
 triples.emplace_back( v , 1.0 , 0.0 );

 auto obj = new FRealObjective( blk , new DQuadFunction(
                                            std::move( triples ) , c0 ) );
 obj->set_sense( Objective::eMin , eNoMod );
 blk->set_objective( obj , eNoMod );

 auto bsc = apply_bsc( blk , bsc_fn );
 auto slvr = blk->get_registered_solvers().front();
 slvr->compute( false );
 const double value = slvr->get_var_value();
 if( xs ) {
  slvr->get_var_solution();
  xs->resize( n );
  for( Index j = 0 ; j < n ; ++j )
   ( *xs )[ j ] = (*x)[ j ].get_value();
  }

 bsc->clear();
 bsc->apply( blk );
 delete bsc;
 delete blk;
 return( value );
 }

/*--------------------------------------------------------------------------*/

int main( int argc , char ** argv )
{
 // the master problems and the quadratic program are Gurobi's [see
 // MPBCfg-rho.txt]
 if( ! Solver::has_Solver( "GRBMILPSolver" ) ) {
  std::cout << "GRBMILPSolver is not in this build: nothing to do"
            << std::endl;
  return( 77 );
  }

 const Index n = ( argc > 1 ) ? std::stoi( argv[ 1 ] ) : 5;
 const Index m = ( argc > 2 ) ? std::stoi( argv[ 2 ] ) : 8;
 const unsigned seed = ( argc > 3 ) ? std::stoi( argv[ 3 ] ) : 1;

 make_instance( n , m , seed );

 cout << n << " variables, " << m << " pieces" << endl;

 /* rho = 0 is the instance without the quadratic component, which here is
  * unbounded below: what is checked there is that both say so, the value
  * comparison being meaningless. */

 for( double rho : { 1.0 , 3.0 , 10.0 } ) {
  const std::vector< double > rhos( n , rho );
  const auto bundle = solve_with_bundle( n , rhos , "BSPar-rho.txt" );
  const double mono = solve_monolithic( n , rhos , "MPBCfg-rho.txt" );
  for( Index s = 0 ; s < bundle.size() ; ++s )
   check_close( bundle[ s ] , mono , 1e-6 , "rho = " + std::to_string( rho ) +
                ", Solver " + std::to_string( s + 1 ) );
  const auto neg = solve_with_bundle( n , rhos , "BSPar-rho.txt" , true );
  for( Index s = 0 ; s < neg.size() ; ++s )
   check_close( neg[ s ] , - mono , 1e-6 , "max - f, rho = " +
                std::to_string( rho ) + ", Solver " +
                std::to_string( s + 1 ) );
  }

 // the coefficients need not be all equal: a Benders master where only some
 // of the variables are regularised is the reason why

 { std::vector< double > rhos( n );
  for( Index j = 0 ; j < n ; ++j )
   rhos[ j ] = 1.0 + j;
  const auto bundle = solve_with_bundle( n , rhos , "BSPar-rho.txt" );
  const double mono = solve_monolithic( n , rhos , "MPBCfg-rho.txt" );
  for( Index s = 0 ; s < bundle.size() ; ++s )
   check_close( bundle[ s ] , mono , 1e-6 , "a rho per coordinate, Solver " +
                std::to_string( s + 1 ) );
  const auto neg = solve_with_bundle( n , rhos , "BSPar-rho.txt" , true );
  for( Index s = 0 ; s < neg.size() ; ++s )
   check_close( neg[ s ] , - mono , 1e-6 , "max - f, a rho per coordinate, "
                "Solver " + std::to_string( s + 1 ) );
  }

 // the quadratic coefficients changed between two compute(): from 1 to a
 // rho per coordinate, and from that to 10

 { std::vector< double > from( n , 1.0 ) , to( n );
  for( Index j = 0 ; j < n ; ++j )
   to[ j ] = 1.0 + j;
  for( int r = 0 ; r < 2 ; ++r ) {
   const double mono = solve_monolithic( n , to , "MPBCfg-rho.txt" );
   for( bool concave : { false , true } ) {
    const auto two = solve_with_bundle( n , from , "BSPar-rho.txt" , concave ,
                                        & to );
    for( Index s = 0 ; s < two.size() ; ++s )
     check_close( two[ s ] , concave ? - mono : mono , 1e-6 ,
                  std::string( concave ? "max - f, " : "" ) +
                  "rho changed " + std::to_string( r + 1 ) + ", Solver " +
                  std::to_string( s + 1 ) );
    }
   from = to;
   to.assign( n , 10.0 );
   }
  }

 /* In the box, with a constant in the 0-th component: a valid lower bound
  * of f - Q, the minimum of f - Q over the box (the problem with rho = 0)
  * minus delta, down to delta = 0, and a cutoff at f* - Q( x* ) / 2, which
  * the optimum of f - Q, ( f - Q )( x* ) = f* - Q( x* ), is below. */

 const double c0 = 5;
 const std::vector< double > zero( n , 0 );
 const double minN = solve_monolithic( n , zero , "MPBCfg-rho.txt" , true ,
                                       c0 );
 for( double rho : { 1.0 , 10.0 } ) {
  const std::vector< double > rhos( n , rho );
  std::vector< double > xs;
  const double mono = solve_monolithic( n , rhos , "MPBCfg-rho.txt" , true ,
                                        c0 , & xs );
  const std::string r = "box, rho = " + std::to_string( rho );

  for( double delta : { 1.0 , 1e-3 , 0.0 } ) {
   const auto bundle = solve_with_bundle( n , rhos , "BSPar-rho.txt" , false ,
                                          nullptr , true , c0 ,
                                          minN - delta );
   for( Index s = 0 ; s < bundle.size() ; ++s )
    check_close( bundle[ s ] , mono , 1e-6 , r + ", bound min( f - Q ) - " +
                 std::to_string( delta ) + ", Solver " +
                 std::to_string( s + 1 ) );
   }

  double Q = 0;
  for( Index j = 0 ; j < n ; ++j )
   Q += ( rhos[ j ] / 2 ) * xs[ j ] * xs[ j ];
  if( Q <= 1e-3 ) {  // the cutoff could cut off nothing: no case
   cout << "skip " << r << ": Q( x* ) = " << Q << endl;
   continue;
   }

  for( bool with_lb : { false , true } ) {
   const auto bundle = solve_with_bundle( n , rhos , "BSPar-rho.txt" , false ,
                                          nullptr , true , c0 ,
                                          with_lb ? minN
                                                  : - Inf< double >() ,
                                          mono - Q / 2 );
   for( Index s = 0 ; s < bundle.size() ; ++s )
    check_close( bundle[ s ] , mono , 1e-6 , r + ", cutoff f* - Q( x* ) / 2" +
                 ( with_lb ? " and bound min( f - Q )" : "" ) + ", Solver " +
                 std::to_string( s + 1 ) );
   }
  }

 // a Variable added to the quadratic 0-th component and then removed

 { const std::vector< double > rhos( n , 3.0 );
  const double mono = solve_monolithic( n , rhos , "MPBCfg-rho.txt" );
  const double low = mono - BY * BY / ( 2 * RY );
  for( bool concave : { false , true } ) {
   std::vector< double > added;
   const auto back = solve_with_bundle( n , rhos , "BSPar-rho.txt" ,
                                        concave , nullptr , false , 0 ,
                                        - Inf< double >() ,
                                        - Inf< double >() , & added );
   const std::string what = concave ? "max - f, " : "";
   for( Index s = 0 ; s < added.size() ; ++s )
    check_close( added[ s ] , concave ? - low : low , 1e-6 ,
                 what + "y added, Solver " + std::to_string( s + 1 ) );
   for( Index s = 0 ; s < back.size() ; ++s )
    check_close( back[ s ] , concave ? - mono : mono , 1e-6 ,
                 what + "y removed, Solver " + std::to_string( s + 1 ) );
   }
  }

 cout << ( failed ? RED( Shit happened!! ) : GREEN( All tests passed!! ) )
      << endl;

 return( failed ? 1 : 0 );

 }  // end( main )

/*--------------------------------------------------------------------------*/
/*--------------- End File test_zeroth_quadratic_e2e.cpp -------------------*/
/*--------------------------------------------------------------------------*/
