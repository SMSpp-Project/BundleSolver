/*--------------------------------------------------------------------------*/
/*------------------- File test_zeroth_quadratic.cpp -----------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Self-contained internal test for the quadratic "0-th" component
 * of MasterProblemBlock [see MasterProblemBlock::set_zeroth_quadratic()].
 *
 * The component is not solved for here: what is checked is the arithmetic it
 * rests on, i.e. that the primal master problem carries
 * ( rho / 2 ) || x ||^2 by shrinking its own proximal parameter and shifting
 * its linear part,
 * \f[
 *   \frac{\rho}{2} \| \bar{x} + d \|^2 + \frac{1}{2t} \| d \|^2 =
 *   \frac{1}{2t'} \| d \|^2 + \rho \, \bar{x}^\top d + const \; , \qquad
 *   t' = \frac{t}{1 + \rho t} \; ,
 * \f]
 * and that with rho = 0 nothing whatsoever changes, which is the condition
 * the feature was accepted under. The coefficients of the Objective are read
 * back and compared with the closed form, at the first build and after a
 * change of t, and under the trust region and the cutting plane, which have
 * no quadratic term of their own, with rho / 2. The linear part is not
 * here: it is installed into the Objective once it exists, so the
 * rho * x_bar that goes with it belongs to the refresh done before every
 * solve, and is exercised by a solve rather than by this test. Then a
 * master that is cleared and built again with as many variables has no
 * quadratic component left of the one it had [see MasterProblemBlock::
 * clear()]. Last, with a global lower bound above the model of the
 * components, the value of the model at a step d, and the value v* of a
 * solution written in the Variable of the master, have to be
 * max{ b d + phi( d ) , LB } + Q( x_bar + d ) - Q( x_bar ), phi the model
 * of the components and Q the quadratic part, since the row of the bound
 * does not carry Q [see MasterProblemBlock::set_global_LB()]; phi( d ) is
 * that of the same master without Q and without the bound.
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

#include "PolyhedralFunctionBlock.h"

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

/// builds a primal MasterProblemBlock of @p n variables, proximal unless
/// @p stbl says otherwise

static MasterProblemBlock * make_mpb( int n , double t ,
                                      const std::vector< double > & b ,
                                      const std::vector< double > & x_bar ,
                                      double rho ,
                                      MasterProblemBlock::stabilization_type
                                      stbl = MasterProblemBlock::kProximal )
{
 auto mpb = new MasterProblemBlock();
 mpb->configure( true ,    // primal MP
                 10 ,      // max bundle size
                 n ,       // number of variables
                 1 ,       // one hard component
                 {} ,      // no easy component
                 {} ,      // nothing ignored
                 stbl );
 mpb->generate_abstract_variables();
 mpb->generate_abstract_constraints();
 mpb->set_t( t );
 mpb->set_linear_part( b );
 mpb->set_x_bar( x_bar );
 if( rho )
  mpb->set_zeroth_quadratic( std::vector< double >( n , rho ) );
 mpb->generate_objective();
 return( mpb );
 }

/*--------------------------------------------------------------------------*/
/*-------------------------------- main() ----------------------------------*/
/*--------------------------------------------------------------------------*/

int main( void )
{
 const int n = 3;
 const double t = 0.5;
 const double rho = 4.0;
 const std::vector< double > b = { 1.0 , -2.0 , 0.5 };
 const std::vector< double > x_bar = { 2.0 , -1.0 , 3.0 };

 // with no quadratic 0-th component nothing changes - - - - - - - - - - - -

 { auto mpb = make_mpb( n , t , b , x_bar , 0.0 );

   auto dqf = objective_of( mpb );
   check( dqf , "the primal objective is a DQuadFunction" );
   if( dqf ) {
    check_close( dqf->get_quadratic_coefficient( 0 ) , 1.0 / ( 2.0 * t ) ,
                 1e-12 , "rho = 0 leaves the proximal coefficient alone" );
    }
   }

 // with it, the master shrinks t and shifts the linear part - - - - - - - -

 { auto mpb = make_mpb( n , t , b , x_bar , rho );

   auto dqf = objective_of( mpb );
   const double t_prime = t / ( 1.0 + rho * t );

   check_close( dqf->get_quadratic_coefficient( 0 ) ,
                1.0 / ( 2.0 * t_prime ) , 1e-12 ,
                "the proximal coefficient is 1 / ( 2 t' )" );


   // a change of t is followed - - - - - - - - - - - - - - - - - - - - - - -

   const double t2 = 0.1;
   auto mpb2 = make_mpb( n , t2 , b , x_bar , rho );
   const double t2_prime = t2 / ( 1.0 + rho * t2 );
   check_close( objective_of( mpb2 )->get_quadratic_coefficient( 0 ) ,
                1.0 / ( 2.0 * t2_prime ) , 1e-12 ,
                "a smaller t gives a smaller t'" );

   // and so is a change of the stability centre, on which the linear part
   // depends only because of the quadratic component


   // the effective t is bounded by 1 / rho, i.e. a strongly convex objective
   // cannot be destabilized: t' -> 1 / rho as t -> infinity

   auto mpb4 = make_mpb( n , 1e+10 , b , x_bar , rho );
   check_close( objective_of( mpb4 )->get_quadratic_coefficient( 0 ) ,
                rho / 2.0 , 1e-6 ,
                "the effective t is bounded by 1 / rho" );

   }

 // the coefficients need not be all equal, and a zero one, as an
 // unregularised bias has, leaves its coordinate untouched - - - - - - - - -

 { auto mpb = new MasterProblemBlock();
   mpb->configure( true , 10 , n , 1 , {} , {} ,
                   MasterProblemBlock::kProximal );
   mpb->generate_abstract_variables();
   mpb->generate_abstract_constraints();
   mpb->set_t( t );
   mpb->set_linear_part( b );
   mpb->set_x_bar( x_bar );
   const std::vector< double > rhos = { rho , 0.0 , 2.0 * rho };
   mpb->set_zeroth_quadratic( rhos );
   mpb->generate_objective();

   auto dqf = objective_of( mpb );
   for( int j = 0 ; j < n ; ++j ) {
    const double tj = t / ( 1.0 + rhos[ j ] * t );
    check_close( dqf->get_quadratic_coefficient( j ) , 1.0 / ( 2.0 * tj ) ,
                 1e-12 , "coordinate " + std::to_string( j ) +
                 " carries its own rho" );
    }
   }

 // the trust region and the cutting plane have no quadratic term of their
 // own, and the master carries ( rho / 2 ) x^2 as it is - - - - - - - - - -

 for( auto stbl : { MasterProblemBlock::kTrustRegion ,
                    MasterProblemBlock::kNone } ) {
  auto mpb = make_mpb( n , t , b , x_bar , rho , stbl );
  check_close( objective_of( mpb )->get_quadratic_coefficient( 0 ) ,
               rho / 2.0 , 1e-12 , "stabilization " +
               std::to_string( int( stbl ) ) + " carries rho / 2" );
  }

 // clear() forgets rho, also when the master is built again with as many
 // variables, so that rho does not fit it by chance - - - - - - - - - - - -

 { auto mpb = make_mpb( n , t , b , x_bar , rho );
   mpb->clear();
   check( mpb->get_zeroth_quadratic().empty() , "clear() forgets rho" );

   mpb->configure( true , 10 , n , 1 , {} , {} ,
                   MasterProblemBlock::kProximal );
   mpb->generate_abstract_variables();
   mpb->generate_abstract_constraints();
   mpb->set_t( t );
   mpb->set_linear_part( b );
   mpb->set_x_bar( x_bar );
   mpb->generate_objective();
   check( mpb->get_zeroth_quadratic().empty() ,
          "the master built again has no rho" );
   check_close( objective_of( mpb )->get_quadratic_coefficient( 0 ) ,
                1.0 / ( 2.0 * t ) , 1e-12 ,
                "the master built again has the plain proximal term" );

   // and setting the same rho again is not taken for no change
   mpb->set_zeroth_quadratic( std::vector< double >( n , rho ) );
   check( mpb->get_zeroth_quadratic().size() == std::size_t( n ) ,
          "rho can be given again" );
   }

 // what is not supported says so - - - - - - - - - - - - - - - - - - - - - -

 { auto mpb = new MasterProblemBlock();
   mpb->configure( true , 10 , n , 1 , {} , {} ,
                   MasterProblemBlock::kDoublyStabilized );
   bool thrown = false;
   try { mpb->set_zeroth_quadratic( std::vector< double >( n , rho ) ); }
   catch( const std::logic_error & ) { thrown = true; }
   check( thrown , "the level row cannot carry it, and it says so" );
   }

 // the global lower bound with the quadratic part - - - - - - - - - - - - -

 { const std::vector< double > xb = { 1 , 2 };
   const std::vector< double > b = { 0.5 , 1 };
   const std::vector< double > d = { 2 , -1 };
   const double r = 1;
   // Q( x_bar + d ) - Q( x_bar ) = rho ( x_bar d + || d ||^2 / 2 )
   const double Q = r * ( xb[ 0 ] * d[ 0 ] + xb[ 1 ] * d[ 1 ] +
                          ( d[ 0 ] * d[ 0 ] + d[ 1 ] * d[ 1 ] ) / 2 );

   auto build = [ & ]( bool quad ) {
    auto mpb = new MasterProblemBlock();
    mpb->configure( true , 8 , 2 , 1 , {} , {} ,
                    MasterProblemBlock::kProximal );
    mpb->generate_abstract_variables();
    mpb->generate_abstract_constraints();
    mpb->set_linear_part( b );
    if( quad )
     mpb->set_zeroth_quadratic( std::vector< double >( 2 , r ) );
    mpb->generate_objective();
    mpb->set_t( 1 );
    mpb->set_reference( xb , { 5 } );
    mpb->add_cut( 0 , 0 , { 1 , 0 } , 0 , false );
    mpb->add_cut( 0 , 1 , { 0 , 1 } , 1 , false );
    return( mpb );
    };

   // phi( d ) + b d, with neither Q nor the bound
   auto plain = build( false );
   std::vector< double > v;
   plain->get_model_values( v , d );
   const double phi = v.back();
   delete plain;

   // the bound, in the frame of the centre, 1 above b d + phi( d ): the
   // model is the bound there, and Q is added to it
   auto mpb = build( true );
   const double LB = phi + 1;
   mpb->set_global_LB( LB );
   mpb->get_model_values( v , d );
   check_close( v.back() , std::max( phi , LB ) + Q , 1e-12 ,
                "the model with the bound active is the bound plus Q" );

   // a solution with the value phi( d ) - b d of the component and the step
   // d written in the Variable of the master, as a Solver would leave them
   auto pfb = dynamic_cast< PolyhedralFunctionBlock * >(
                                         mpb->get_nested_Block( 0 ) );
   auto dv = mpb->get_dynamic_variable< ColVariable >( "MPB_d" );
   const double bd = b[ 0 ] * d[ 0 ] + b[ 1 ] * d[ 1 ];
   if( pfb && dv && ( dv->size() == 2 ) ) {
    pfb->get_v()->set_value( phi - bd );
    auto it = dv->begin();
    it->set_value( d[ 0 ] );
    ( ++it )->set_value( d[ 1 ] );
    check_close( mpb->get_FiBLambda() , std::max( phi , LB ) + Q , 1e-12 ,
                 "v* with the bound active is the bound plus Q" );
    mpb->set_global_LB( phi - 1 );
    check_close( mpb->get_FiBLambda() , phi + Q , 1e-12 ,
                 "v* with the bound inactive is b d + phi( d ) plus Q" );
    }
   else
    check( false , "the Variable of the master are where they should be" );
   delete mpb;
   }

 cout << ( failed ? RED( Shit happened!! ) : GREEN( All tests passed!! ) )
      << endl;

 return( failed ? 1 : 0 );

 }  // end( main )

/*--------------------------------------------------------------------------*/
/*------------------- End File test_zeroth_quadratic.cpp -------------------*/
/*--------------------------------------------------------------------------*/
