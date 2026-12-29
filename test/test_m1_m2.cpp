/*--------------------------------------------------------------------------*/
/*------------------------- File test_m1_m2.cpp ----------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Test of the parameters dblm1 and dblm2 of BundleSolver, whose condition
 * | m1 | <= m2 is checked by compute() rather than by set_par(), so that it
 * does not depend on the order in which they are set: dblm1 set after dblm2
 * above it makes compute() throw std::invalid_argument, while dblm2 set
 * below the current | m1 | before | m1 | is lowered is accepted. The
 * BundleSolver has no Block, so that compute() returns kBlockLocked when
 * the condition holds.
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

#include <iostream>
#include <stdexcept>
#include <string>

#include "BundleSolver.h"

/*--------------------------------------------------------------------------*/

using namespace std;
using namespace SMSpp_di_unipi_it;

#define RED( x )   "\x1B[31m" #x "\033[0m"
#define GREEN( x ) "\x1B[32m" #x "\033[0m"

static int failed = 0;

/*--------------------------------------------------------------------------*/

static void check( bool ok , const std::string & what )
{
 cout << ( ok ? GREEN( ok ) : RED( KO ) ) << "   " << what << endl;
 if( ! ok )
  ++failed;
 }

/*--------------------------------------------------------------------------*/

/// whether set_par( idx , value ) throws std::invalid_argument

static bool set_refused( BundleSolver & bs , BundleSolver::idx_type idx ,
                         double value )
{
 try {
  bs.set_par( idx , value );
  }
 catch( const std::invalid_argument & ) {
  return( true );
  }
 return( false );
 }

/*--------------------------------------------------------------------------*/

/// whether compute() throws std::invalid_argument

static bool compute_refused( BundleSolver & bs )
{
 try {
  bs.compute();
  }
 catch( const std::invalid_argument & ) {
  return( true );
  }
 return( false );
 }

/*--------------------------------------------------------------------------*/
/*-------------------------------- main() ----------------------------------*/
/*--------------------------------------------------------------------------*/

int main( void )
{
 BundleSolver bs;
 const auto m1 = BundleSolver::dblm1;
 const auto m2 = BundleSolver::dblm2;

 check( ! compute_refused( bs ) , "the defaults are accepted" );

 bs.set_par( m2 , 0.5 );
 bs.set_par( m1 , 0.9 );
 check( compute_refused( bs ) , "m1 set above m2 is refused by compute()" );

 bs.set_par( m1 , -0.9 );
 check( compute_refused( bs ) , "| m1 | above m2 is refused by compute()" );

 bs.set_par( m2 , 0.3 );
 bs.set_par( m1 , 0.2 );
 check( ! compute_refused( bs ) ,
        "m2 set below | m1 | before m1 is lowered is accepted" );
 check( bs.get_dbl_par( m2 ) == 0.3 , "m2 is read back" );

 check( bs.compute() == Solver::kBlockLocked ,
        "compute() goes on with no Block after the check" );

 check( set_refused( bs , m1 , 1.0 ) , "| m1 | >= 1 is refused" );
 check( set_refused( bs , m2 , -0.1 ) , "m2 < 0 is refused" );
 check( set_refused( bs , m2 , 1.0 ) , "m2 >= 1 is refused" );

 cout << ( failed ? RED( Shit happened!! ) : GREEN( All tests passed!! ) )
      << endl;

 return( failed ? 1 : 0 );

 }  // end( main )

/*--------------------------------------------------------------------------*/
/*------------------------ End File test_m1_m2.cpp -------------------------*/
/*--------------------------------------------------------------------------*/
