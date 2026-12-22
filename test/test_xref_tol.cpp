/*--------------------------------------------------------------------------*/
/*----------------------- File test_xref_tol.cpp ---------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Test of the parameter dblMPXRefTol of BundleSolver, the tolerance of the
 * "lazy reference" of the displacement form of the master problem [see
 * MasterProblemBlock::set_xref_tol()]: its default 0, which is the plain
 * displacement form, its name in both directions, a value set and read
 * back, and the refusal of a negative value and of NaN; also, that the
 * name of each vector-of-string parameter gives back its index. That the
 * master problem is the same for any value is checked by the tester of
 * PolyhedralFunction, which has a BundleSolver with the lazy reference
 * among those it compares with the LP.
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
#include <limits>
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

static bool refused( BundleSolver & bs , double value )
{
 try {
  bs.set_par( BundleSolver::dblMPXRefTol , value );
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
 const auto idx = BundleSolver::dblMPXRefTol;

 check( bs.get_dflt_dbl_par( idx ) == 0 , "the default is 0" );
 check( bs.get_dbl_par( idx ) == 0 , "a new BundleSolver has the default" );
 check( bs.dbl_par_str2idx( "dblMPXRefTol" ) == idx , "name to index" );
 check( bs.dbl_par_idx2str( idx ) == "dblMPXRefTol" , "index to name" );
 check( idx < bs.get_num_dbl_par() , "the index is among the parameters" );

 bs.set_par( idx , 1e-3 );
 check( bs.get_dbl_par( idx ) == 1e-3 , "a value is read back" );

 bs.set_par( idx , 0.0 );
 check( bs.get_dbl_par( idx ) == 0 , "0 is accepted" );

 check( refused( bs , -1e-9 ) , "a negative value is refused" );
 check( refused( bs , std::numeric_limits< double >::quiet_NaN() ) ,
        "NaN is refused" );
 check( bs.get_dbl_par( idx ) == 0 , "a refused value changes nothing" );

 // the name of each vector-of-string parameter gives back its index
 for( Solver::idx_type i = 0 ; i < bs.get_num_vstr_par() ; ++i )
  check( bs.vstr_par_str2idx( bs.vstr_par_idx2str( i ) ) == i ,
	 "the name '" + bs.vstr_par_idx2str( i ) + "' of vector-of-string "
	 "parameter " + std::to_string( i ) + " gives back its index" );

 cout << ( failed ? RED( Shit happened!! ) : GREEN( All tests passed!! ) )
      << endl;

 return( failed ? 1 : 0 );

 }  // end( main )

/*--------------------------------------------------------------------------*/
/*---------------------- End File test_xref_tol.cpp ------------------------*/
/*--------------------------------------------------------------------------*/
