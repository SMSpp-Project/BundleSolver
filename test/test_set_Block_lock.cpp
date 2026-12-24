/*--------------------------------------------------------------------------*/
/*-------------------- File test_set_Block_lock.cpp ------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Test that BundleSolver::set_Block() gives the lock of the Block back when
 * it refuses the Block by an exception: a Block with no sub-Block and no
 * Objective is refused (its Objective is not a FRealObjective), after which
 * the Block can be lock()-ed again by another entity, while a Block that
 * the BundleSolver owned already (by an identity lent to it) is still owned
 * by that identity.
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

#include "AbstractBlock.h"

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

/// whether bs.set_Block( block ) throws std::invalid_argument

static bool set_Block_refused( BundleSolver & bs , Block * block )
{
 try {
  bs.set_Block( block );
  }
 catch( const std::invalid_argument & ) {
  return( true );
  }
 return( false );
 }

/*--------------------------------------------------------------------------*/

int main( void )
{
 const int other = 0;  // another entity, in this same thread
 int lent = 0;         // the identity lent to the BundleSolver

 // a Block not owned by the BundleSolver: the lock taken is given back
 {
  AbstractBlock block;
  BundleSolver bs;
  check( set_Block_refused( bs , & block ) ,
         "a Block with no Objective is refused" );
  const bool relocked = block.lock( & other );
  check( relocked , "another entity can lock it" );
  if( relocked )
   block.unlock( & other );
  bs.set_Block( nullptr );
  }

 // a Block owned already: it is not unlocked
 {
  AbstractBlock block;
  BundleSolver bs;
  bs.set_id( & lent );
  block.lock( & lent );
  check( set_Block_refused( bs , & block ) ,
         "a Block owned already with no Objective is refused" );
  check( block.is_owned_by( & lent ) , "the lending identity still owns it" );
  bs.set_Block( nullptr );
  bs.set_id();
  block.unlock( & lent );
  }

 cout << ( failed ? "FAILED" : "all OK" ) << endl;
 return( failed ? 1 : 0 );
 }

/*--------------------------------------------------------------------------*/
/*------------------- End File test_set_Block_lock.cpp ---------------------*/
/*--------------------------------------------------------------------------*/
