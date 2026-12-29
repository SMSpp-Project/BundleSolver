/*--------------------------------------------------------------------------*/
/*----------------------- File test_compute_lock.cpp -----------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Test of the mutex of BundleSolver when compute() throws before it starts
 * iterating: the call within itself, which throws std::logic_error, and
 * | m1 | > m2, which throws std::invalid_argument, both give the mutex back,
 * so that another thread can lock the BundleSolver after them. The call
 * within itself is staged by a BundleSolver whose result says it is still
 * running, as during a compute() of the same thread.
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
#include <thread>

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
/// a BundleSolver whose result can be set, to stage a call within itself

class StagedBundleSolver : public BundleSolver {
 public:
  void set_result( int result ) { Result = result; }
 };

/*--------------------------------------------------------------------------*/

/// whether another thread can lock the Solver, which it then gives back

static bool free_for_others( Solver & s )
{
 bool locked = false;
 std::thread t( [ & s , & locked ]() {
  locked = s.try_lock();
  if( locked )
   s.unlock();
  } );
 t.join();
 return( locked );
 }

/*--------------------------------------------------------------------------*/
/*-------------------------------- main() ----------------------------------*/
/*--------------------------------------------------------------------------*/

int main( void )
{
 StagedBundleSolver bs;

 bs.set_result( Solver::kStillRunning );
 bool thrown = false;
 try {
  bs.compute();
  }
 catch( const std::logic_error & ) {
  thrown = true;
  }
 check( thrown , "compute() within itself throws std::logic_error" );
 check( free_for_others( bs ) , "and gives the mutex back" );

 bs.set_result( Solver::kError );
 bs.set_par( BundleSolver::dblm2 , 0.5 );
 bs.set_par( BundleSolver::dblm1 , 0.9 );
 thrown = false;
 try {
  bs.compute();
  }
 catch( const std::invalid_argument & ) {
  thrown = true;
  }
 check( thrown , "| m1 | > m2 throws std::invalid_argument" );
 check( free_for_others( bs ) , "and gives the mutex back" );

 bs.set_par( BundleSolver::dblm1 , 0.1 );
 check( bs.compute() == Solver::kBlockLocked ,
        "compute() with no Block returns kBlockLocked" );
 check( free_for_others( bs ) , "and gives the mutex back" );

 cout << ( failed ? RED( Shit happened!! ) : GREEN( All tests passed!! ) )
      << endl;

 return( failed ? 1 : 0 );

 }  // end( main )

/*--------------------------------------------------------------------------*/
/*--------------------- End File test_compute_lock.cpp ---------------------*/
/*--------------------------------------------------------------------------*/
