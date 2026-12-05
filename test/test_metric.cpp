/*--------------------------------------------------------------------------*/
/*------------------------- File test_metric.cpp ---------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Self-contained internal test for the diagonal metric of the stabilizing
 * term of MasterProblemBlock [see MasterProblemBlock::set_metric()].
 *
 * The metric is not solved for here: what is checked is the arithmetic it
 * rests on, i.e., that with the metric w the proximal term
 * \f$ ( 1 / 2t ) \sum_j d_j^2 / w_j \f$ is written in the primal master as
 * the coefficient \f$ 1 / ( 2 t w_j ) \f$ of coordinate j, and the term
 * \f$ ( t / 2 ) \sum_j w_j z_j^2 \f$ in the dual one as the coefficient
 * \f$ t w_j / 2 \f$ (with the sign of the Objective), at the first build
 * and, in the dual master, which writes them at once, after a change of t
 * and of the metric in the master already built (the primal one writes them
 * at the next solve, which is exercised by a solve). Also, that the empty
 * metric changes nothing, that clear() forgets it, that it composes with
 * the quadratic 0-th component as
 * \f$ t'_j = t w_j / ( 1 + \rho_j t w_j ) \f$, and that what it does not
 * go with throws.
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

#include "DQuadFunction.h"

#include "FRealObjective.h"

#include "MasterProblemBlock.h"

/*--------------------------------------------------------------------------*/
/*-------------------------------- USING -----------------------------------*/
/*--------------------------------------------------------------------------*/

using namespace std;

using namespace SMSpp_di_unipi_it;

#define RED( x )   "\x1B[31m" #x "\033[0m"
#define GREEN( x ) "\x1B[32m" #x "\033[0m"

/*--------------------------------------------------------------------------*/
/*------------------------------ FUNCTIONS ---------------------------------*/
/*--------------------------------------------------------------------------*/

static int failed = 0;

static void check( bool ok , const std::string & what )
{
 if( ok )
  cout << GREEN( ok ) << "   " << what << endl;
 else {
  cout << RED( KO ) << "   " << what << endl;
  ++failed;
  }
 }

/*--------------------------------------------------------------------------*/

static void check_close( double got , double expected , double tol ,
                         const std::string & what )
{
 const bool ok = std::abs( got - expected ) <=
                 tol * std::max( 1.0 , std::abs( expected ) );
 if( ! ok )
  cout << "     got " << got << " , expected " << expected << endl;
 check( ok , what );
 }

/*--------------------------------------------------------------------------*/

/// the DQuadFunction of the Objective of @p mpb, which must be there

static DQuadFunction * objective_of( MasterProblemBlock * mpb )
{
 auto obj = dynamic_cast< FRealObjective * >( mpb->get_objective() );
 if( ! obj )
  return( nullptr );
 return( dynamic_cast< DQuadFunction * >( obj->get_function() ) );
 }

/*--------------------------------------------------------------------------*/

/// builds a proximal MasterProblemBlock of @p n variables, primal or dual,
/// with the metric @p w and the quadratic 0-th component @p rho, if any

static MasterProblemBlock * make_mpb( bool primal , int n , double t ,
                                      const std::vector< double > & w ,
                                      const std::vector< double > & rho = {} )
{
 auto mpb = new MasterProblemBlock();
 mpb->configure( primal , 10 , n , 1 , {} , {} ,
                 MasterProblemBlock::kProximal );
 if( ! w.empty() )
  mpb->set_metric( w );
 mpb->generate_abstract_variables();
 mpb->generate_abstract_constraints();
 mpb->set_t( t );
 mpb->set_linear_part( std::vector< double >( n , 1.0 ) );
 mpb->set_x_bar( std::vector< double >( n , 2.0 ) );
 if( ! rho.empty() )
  mpb->set_zeroth_quadratic( rho );
 mpb->generate_objective();
 return( mpb );
 }

/*--------------------------------------------------------------------------*/

/// the quadratic coefficient of coordinate @p j of the primal master as it
/// is built: a change of t or of the metric is only written by the refresh
/// that every solve does, hence a primal master is built anew for each

static double primal_quad( MasterProblemBlock * mpb , int j )
{
 return( objective_of( mpb )->get_quadratic_coefficient( j ) );
 }

/*--------------------------------------------------------------------------*/
/*-------------------------------- main() ----------------------------------*/
/*--------------------------------------------------------------------------*/

int main( void )
{
 const int n = 3;
 const double t = 0.5;
 const std::vector< double > w = { 4.0 , 1.0 , 0.25 };

 // the empty metric changes nothing - - - - - - - - - - - - - - - - - - - -

 { auto mpb = make_mpb( true , n , t , {} );
   check( mpb->get_metric().empty() , "the metric is empty by default" );
   for( int j = 0 ; j < n ; ++j )
    check_close( primal_quad( mpb , j ) , 1.0 / ( 2.0 * t ) , 1e-12 ,
                 "no metric, coordinate " + std::to_string( j ) +
                 " has 1 / ( 2 t )" );
   delete mpb;
   }

 // the primal master has 1 / ( 2 t w_j ), whatever t is - - - - - - - - -

 for( const double tt : { t , 3.0 } ) {
  auto mpb = make_mpb( true , n , tt , w );
  for( int j = 0 ; j < n ; ++j )
   check_close( primal_quad( mpb , j ) , 1.0 / ( 2.0 * tt * w[ j ] ) ,
                1e-12 , "primal, t = " + std::to_string( tt ) +
                ", coordinate " + std::to_string( j ) +
                " has 1 / ( 2 t w_j )" );
  delete mpb;
  }

 // the dual master has t w_j / 2, with the sign of the Objective - - - - - -

 { auto mpb = make_mpb( false , n , t , w );
   auto dqf = objective_of( mpb );
   check( dqf , "the dual objective is a DQuadFunction" );
   if( dqf ) {
    // the coordinates come first in the Objective of the dual master
    const double base = std::abs( dqf->get_quadratic_coefficient( 1 ) );
    check_close( base , t / 2.0 , 1e-12 ,
                 "dual, the coordinate of weight 1 has t / 2" );
    for( int j = 0 ; j < n ; ++j )
     check_close( std::abs( dqf->get_quadratic_coefficient( j ) ) ,
                  t * w[ j ] / 2.0 , 1e-12 ,
                  "dual, coordinate " + std::to_string( j ) +
                  " has t w_j / 2" );

    const double t2 = 3.0;
    mpb->set_t( t2 );
    for( int j = 0 ; j < n ; ++j )
     check_close( std::abs( dqf->get_quadratic_coefficient( j ) ) ,
                  t2 * w[ j ] / 2.0 , 1e-12 ,
                  "dual, a new t keeps the metric on coordinate " +
                  std::to_string( j ) );

    // a new metric in the master already built, as at a serious step
    const std::vector< double > w2 = { 1.0 , 9.0 , 2.0 };
    mpb->set_metric( w2 );
    for( int j = 0 ; j < n ; ++j )
     check_close( std::abs( dqf->get_quadratic_coefficient( j ) ) ,
                  t2 * w2[ j ] / 2.0 , 1e-12 ,
                  "dual, a new metric is taken on coordinate " +
                  std::to_string( j ) );

    // and back to the Euclidean term
    mpb->set_metric( {} );
    check_close( std::abs( dqf->get_quadratic_coefficient( 0 ) ) ,
                 t2 / 2.0 , 1e-12 ,
                 "dual, the empty metric gives back t / 2" );
    }
   delete mpb;
   }

 // with the quadratic 0-th component, t'_j = t w_j / ( 1 + rho_j t w_j ) - -

 { const std::vector< double > rho = { 2.0 , 0.0 , 1.0 };
   auto mpb = make_mpb( true , n , t , w , rho );
   for( int j = 0 ; j < n ; ++j ) {
    const double tj = t * w[ j ] / ( 1.0 + rho[ j ] * t * w[ j ] );
    check_close( primal_quad( mpb , j ) , 1.0 / ( 2.0 * tj ) , 1e-12 ,
                 "with rho, coordinate " + std::to_string( j ) +
                 " has 1 / ( 2 t'_j )" );
    }
   delete mpb;
   }

 // clear() forgets the metric - - - - - - - - - - - - - - - - - - - - - - -

 { auto mpb = make_mpb( true , n , t , w );
   mpb->clear();
   check( mpb->get_metric().empty() , "clear() forgets the metric" );
   delete mpb;
   }

 // what is not supported says so - - - - - - - - - - - - - - - - - - - - - -

 { auto mpb = make_mpb( true , n , t , {} );
   bool thrown = false;
   try { mpb->set_metric( std::vector< double >( n - 1 , 1.0 ) ); }
   catch( const std::invalid_argument & ) { thrown = true; }
   check( thrown , "a metric of the wrong size is refused" );

   thrown = false;
   try { mpb->set_metric( { 1.0 , 0.0 , 1.0 } ); }
   catch( const std::invalid_argument & ) { thrown = true; }
   check( thrown , "a metric with a zero weight is refused" );
   check( mpb->get_metric().empty() , "and the metric is left as it was" );
   delete mpb;
   }

 for( auto stbl : { MasterProblemBlock::kLevel ,
                    MasterProblemBlock::kDoublyStabilized ,
                    MasterProblemBlock::kTrustRegion } ) {
  auto mpb = new MasterProblemBlock();
  mpb->configure( true , 10 , n , 1 , {} , {} , stbl );
  bool thrown = false;
  try { mpb->set_metric( w ); }
  catch( const std::logic_error & ) { thrown = true; }
  check( thrown , "stabilization " + std::to_string( int( stbl ) ) +
                  " refuses the metric" );
  delete mpb;
  }

 cout << ( failed ? RED( Shit happened!! ) : GREEN( All tests passed!! ) )
      << endl;

 return( failed ? 1 : 0 );

 }  // end( main )

/*--------------------------------------------------------------------------*/
/*------------------------ End File test_metric.cpp ------------------------*/
/*--------------------------------------------------------------------------*/
