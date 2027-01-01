/*--------------------------------------------------------------------------*/
/*------------------------- File test_var_change.cpp -----------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Test of the changes of the Variable of the components of a BundleSolver
 * that leave the value of the components at the stability centre as it is
 * and yet lower the minimum: the global lower bound of the previous
 * compute() is no longer one, and it must not stop the next compute() at
 * the old point.
 *
 * The problem is \f$ \min \{ f_1( x ) + f_2( x ) \} \f$ (or its concave
 * mirror) with free x and
 *
 * - \f$ f_1 = \max \{ | x_0 - 1 | , -10 \} \f$, to which some of the
 *   changes add a Variable with coefficient 1 in the first two pieces and
 *   0 in the last one, and from which the third change removes it;
 *
 * - \f$ f_2 = \max \{ x_1 , - x_1 / 2 , - 3 x_1 - 5 \} \f$, or, for the
 *   third change, \f$ f_2 = \max \{ - 2 x_1 , - x_1 / 2 , x_1 - 3 \} \f$.
 *
 * The optimal value before the change is always 0. The changes are:
 *
 * - \f$ f_1 \f$ gains \f$ x_2 \f$, which no component has: the new value
 *   is -10;
 *
 * - \f$ f_1 \f$ gains \f$ x_1 \f$, which \f$ f_2 \f$ has already: the new
 *   value is -1, at \f$ x_1 = -2 \f$;
 *
 * - \f$ f_1 \f$ loses \f$ x_1 \f$, which \f$ f_2 \f$ keeps: the new value
 *   is -1, at \f$ x_1 = 2 \f$;
 *
 * - both components gain \f$ x_2 \f$ in one GroupModification, with null
 *   coefficients in \f$ f_2 \f$: the new value is -10.
 *
 * - \f$ f_1 \f$ has also \f$ x_1 \f$ with coefficient 1, \f$ f_2 \f$
 *   has it with coefficient -1, and \f$ x_2 \f$ in place of it, and both
 *   lose it in one GroupModification, although it is the second Variable of
 *   \f$ f_1 \f$ and the first of \f$ f_2 \f$: the value remains 0;
 *
 * - both components have \f$ x_0 \f$ and \f$ x_1 \f$, with null
 *   coefficients where they are not above, \f$ f_1 \f$ gains \f$ x_2 \f$
 *   and then both lose \f$ x_1 \f$ in one GroupModification: the new value
 *   is -10.
 *
 * Each one is solved by the proximal, level and doubly stabilized
 * BundleSolver of BSPar-varchg.txt, with the dual and the primal master,
 * before and after the change.
 *
 *       ./var_change_test
 *
 * The test is skipped (exit status 77) if GRBMILPSolver is not in the
 * build.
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
const double TOL = 1e-5;     ///< tolerance on the optimal values

static const char * const STBL[] = { "dual proximal" , "dual level" ,
                                     "dual doubly" , "primal proximal" ,
                                     "primal level" , "primal doubly" };

static const char * const CHNG[] = {
 "f_1 gains a new Variable" , "f_1 gains a Variable of f_2" ,
 "f_1 loses a Variable of f_2" , "f_1 and f_2 gain a new Variable" ,
 "f_1 and f_2 lose a Variable" ,
 "f_1 gains a new Variable, f_1 and f_2 lose another" };

/// the optimal value after each change
static const double VAL[] = { -10 , -1 , -1 , -10 , 0 , -10 };

static int failed = 0;

/*--------------------------------------------------------------------------*/

static void check( bool ok , const std::string & what )
{
 cout << ( ok ? GREEN( ok ) : RED( KO ) ) << "   " << what << endl;
 if( ! ok )
  ++failed;
 }

/*--------------------------------------------------------------------------*/

/// solves one instance with the j-th BundleSolver of BSPar-varchg.txt,
/// before and after the change h

static void run( bool concave , Index j , Index h )
{
 const double sgn = concave ? -1 : 1;
 const std::string inst = std::string( concave ? "max " : "min " )
                          + STBL[ j ] + ", " + CHNG[ h ];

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

 const RealVector col = { sgn , sgn , 0 };  // of the Variable f_1 changes
 PolyhedralFunction * f1;
 PolyhedralFunction * f2;
 if( h == 4 ) {
  f1 = add( { &(*x)[ 0 ] , &(*x)[ 1 ] } ,
            { { 1 , 1 } , { -1 , 1 } , { 0 , 0 } } , { -1 , 1 , -10 } );
  f2 = add( { &(*x)[ 1 ] , &(*x)[ 2 ] } ,
            { { -1 , 1 } , { -1 , -0.5 } , { -1 , -3 } } , { 0 , 0 , -5 } );
  }
 else if( h == 5 ) {
  f1 = add( { &(*x)[ 0 ] , &(*x)[ 1 ] } ,
            { { 1 , 0 } , { -1 , 0 } , { 0 , 0 } } , { -1 , 1 , -10 } );
  f2 = add( { &(*x)[ 0 ] , &(*x)[ 1 ] } ,
            { { 0 , 1 } , { 0 , -0.5 } , { 0 , -3 } } , { 0 , 0 , -5 } );
  }
 else if( h == 2 ) {
  f1 = add( { &(*x)[ 0 ] , &(*x)[ 1 ] } ,
            { { 1 , 1 } , { -1 , 1 } , { 0 , 0 } } , { -1 , 1 , -10 } );
  f2 = add( { &(*x)[ 1 ] } , { { -2 } , { -0.5 } , { 1 } } , { 0 , 0 , -3 } );
  }
 else {
  f1 = add( { &(*x)[ 0 ] } , { { 1 } , { -1 } , { 0 } } , { -1 , 1 , -10 } );
  f2 = add( { &(*x)[ 1 ] } , { { 1 } , { -0.5 } , { -3 } } , { 0 , 0 , -5 } );
  }

 auto bsc = dynamic_cast< BlockSolverConfig * >(
                          Configuration::deserialize( "BSPar-varchg.txt" ) );
 if( ! bsc ) {
  cerr << "Error: BSPar-varchg.txt does not hold a BlockSolverConfig"
       << endl;
  exit( 1 );
  }
 bsc->apply( root );

 auto slvr = dynamic_cast< BundleSolver * >(
              *std::next( root->get_registered_solvers().begin() , j ) );

 auto verify = [ & ]( double v , const std::string & when ) {
  const auto status = slvr->compute();
  const double value = sgn * slvr->get_var_value();
  const double lb = sgn * ( concave ? slvr->get_ub() : slvr->get_lb() );
  cout << inst << ", " << when << ": status " << status << ", value "
       << value << ", bound " << lb << endl;
  check( status == Solver::kOK , inst + ", " + when + ": kOK" );
  check( std::abs( value - v ) <= TOL * std::max( 1.0 , std::abs( v ) ) ,
         inst + ", " + when + ": the optimal value" );
  check( lb <= v + TOL * std::max( 1.0 , std::abs( v ) ) ,
         inst + ", " + when + ": a valid bound" );
  };

 verify( 0 , "before" );

 switch( h ) {
  case( 0 ): f1->add_variable( &(*x)[ 2 ] , col ); break;
  case( 1 ): f1->add_variable( &(*x)[ 1 ] , col ); break;
  case( 2 ): f1->remove_variable( 1 ); break;
  default: {
   if( h == 5 )
    f1->add_variable( &(*x)[ 2 ] , col );
   const auto chnl = root->open_channel();
   const auto iAM = Observer::make_par( eModBlck , chnl );
   if( h == 3 ) {
    f1->add_variable( &(*x)[ 2 ] , col , iAM );
    f2->add_variable( &(*x)[ 2 ] , RealVector( 3 , 0 ) , iAM );
    }
   else {
    f1->remove_variable( 1 , iAM );
    f2->remove_variable( h == 4 ? 0 : 1 , iAM );
    }
   root->close_channel( chnl );
   }
  }

 verify( VAL[ h ] , "after" );

 bsc->clear();
 bsc->apply( root );
 delete bsc;
 delete root;
 }

/*--------------------------------------------------------------------------*/

int main( void )
{
 // the master problems are Gurobi's [see MPBCfg.txt]
 if( ! Solver::has_Solver( "GRBMILPSolver" ) ) {
  std::cout << "GRBMILPSolver is not in this build: nothing to do"
            << std::endl;
  return( 77 );
  }

 cout << std::setprecision( 10 );

 for( bool concave : { false , true } )
  for( Index j = 0 ; j < 6 ; ++j )
   for( Index h = 0 ; h < 6 ; ++h )
    run( concave , j , h );

 if( failed )
  cout << RED( KO ) << "   " << failed << " checks failed" << endl;
 else
  cout << GREEN( ok ) << "   all checks passed" << endl;

 return( failed ? 1 : 0 );
 }

/*--------------------------------------------------------------------------*/
/*---------------------- End File test_var_change.cpp ----------------------*/
/*--------------------------------------------------------------------------*/
