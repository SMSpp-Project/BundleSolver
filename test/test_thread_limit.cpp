/*--------------------------------------------------------------------------*/
/*----------------------- File test_thread_limit.cpp -----------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Test of the ParallelBundleSolver whose threads the process cannot all
 * create, as it happens to a process at its limit of address space or of
 * threads on a machine under heavy load. The problem is
 * \f[
 *   \min_x \; b^\top x + \sum_{k=1}^K \max_{i \in I_k}
 *   \{ a_i^\top x + c_i \} \; , \qquad x \in [ -R , R ]^n \; ,
 * \f]
 * the pieces being split among the K polyhedral components, each in a
 * sub-Block of its own, and it is solved by the Solver of BSPar-par.txt:
 * the BundleSolver first, with no limit, then the ParallelBundleSolver
 * with intParFrm 3, whose 4 threads are more than the process can create
 * under the limit on its address space (RLIMIT_AS) lowered to what it uses
 * plus a little less than two stacks of a thread, so that a single one can
 * be created; the solve has to give the value of the BundleSolver in as
 * many iterations, and the thread created has to be alive after it, kept
 * by the pool for the next iterations instead of being created anew and
 * joined at each of them [see ParallelBundleSolver::get_pool()]. Then the
 * ParallelBundleSolver with intParFrm 0 solves it under the limit on the
 * processes of the user (RLIMIT_NPROC, which counts the threads) lowered
 * to 1, so that no thread can be created and the inner loop is the
 * sequential one, and has to give the same value. Where a limit cannot be
 * set, or does not give the case above (say, RLIMIT_NPROC for root), the
 * solve is an ordinary one and the test says so. The test is skipped (exit
 * status 77) without HiGHS, which solves the master problems.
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
#include <filesystem>
#include <fstream>
#include <iostream>
#include <random>
#include <string>
#include <system_error>
#include <thread>
#include <vector>

#include <sys/resource.h>
#include <unistd.h>

#include "AbstractBlock.h"

#include "BlockSolverConfig.h"

#include "FRealObjective.h"

#include "LinearFunction.h"

#include "OneVarConstraint.h"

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

const double BND = 1e+6;  ///< global lower bound of the polyhedral component

const double R = 3;       ///< the box is [ -R , R ]^n

const Index K = 6;        ///< the number of polyhedral components

static int failed = 0;

/*--------------------------------------------------------------------------*/

static void check( bool ok , const std::string & what )
{
 cout << ( ok ? GREEN( ok ) : RED( KO ) ) << "   " << what << endl;
 if( ! ok )
  ++failed;
 }

/*--------------------------------------------------------------------------*/

static void check_close( double got , double expected ,
                         const std::string & what )
{
 check( std::abs( got - expected ) <=
        1e-6 * std::max( 1.0 , std::abs( expected ) ) ,
        what + ": " + std::to_string( got ) + " against " +
        std::to_string( expected ) );
 }

/*--------------------------------------------------------------------------*/

/// sets the soft limit on the resource r

static bool set_limit( int r , rlim_t soft )
{
 rlimit lim;
 if( getrlimit( r , & lim ) )
  return( false );
 lim.rlim_cur = soft;
 return( setrlimit( r , & lim ) == 0 );
 }

/*--------------------------------------------------------------------------*/

/// the bytes of the address space of the process, 0 if they are not known

static rlim_t address_space( void )
{
 std::ifstream statm( "/proc/self/statm" );
 rlim_t pages = 0;
 if( ! ( statm >> pages ) )
  return( 0 );
 return( pages * rlim_t( sysconf( _SC_PAGESIZE ) ) );
 }

/*--------------------------------------------------------------------------*/

/// the threads of the process, 0 if they are not known

static Index threads( void )
{
 std::error_code ec;
 Index n = 0;
 for( std::filesystem::directory_iterator it( "/proc/self/task" , ec ) , e ;
      ( ! ec ) && ( it != e ) ; it.increment( ec ) )
  ++n;
 return( ec ? 0 : n );
 }

/*--------------------------------------------------------------------------*/

/// how many threads can be alive at once, up to max

static Index creatable( Index max )
{
 std::vector< std::thread > v;
 try {
  while( v.size() < max )
   v.emplace_back( []() {} );
  }
 catch( const std::system_error & ) {}
 for( auto & t : v )
  t.join();
 return( v.size() );
 }

/*--------------------------------------------------------------------------*/

/// the problem of the file comment, its Solver attached by BSPar-par.txt

static AbstractBlock * make_block( Index n , Index m , unsigned seed ,
                                   BlockSolverConfig * & bsc )
{
 std::mt19937 rg( seed );
 std::uniform_real_distribution<> dis( -1.0 , 1.0 );

 auto root = new AbstractBlock();

 auto x = new std::vector< ColVariable >( n );
 for( auto & xj : *x )
  xj.is_positive( false , eNoMod );
 root->add_static_variable( *x , "x" );

 auto box = new std::vector< BoxConstraint >( n );
 for( Index j = 0 ; j < n ; ++j ) {
  (*box)[ j ].set_variable( &(*x)[ j ] , eNoMod );
  (*box)[ j ].set_lhs( - R , eNoMod );
  (*box)[ j ].set_rhs( R , eNoMod );
  }
 root->add_static_constraint( *box , "box" );

 LinearFunction::v_coeff_pair cf;
 for( Index j = 0 ; j < n ; ++j )
  cf.emplace_back( &(*x)[ j ] , dis( rg ) );
 auto obj0 = new FRealObjective( root ,
                                 new LinearFunction( std::move( cf ) ) );
 obj0->set_sense( Objective::eMin , eNoMod );
 root->set_objective( obj0 , eNoMod );

 for( Index k = 0 ; k < K ; ++k ) {
  auto sub = new AbstractBlock( root );
  PolyhedralFunction::VarVector vars( n );
  for( Index j = 0 ; j < n ; ++j )
   vars[ j ] = &(*x)[ j ];

  MultiVector Ak( m , RealVector( n ) );
  RealVector ck( m );
  for( Index i = 0 ; i < m ; ++i ) {
   for( auto & aij : Ak[ i ] )
    aij = 10 * dis( rg );
   ck[ i ] = 10 * dis( rg );
   }

  auto PF = new PolyhedralFunction( std::move( vars ) , std::move( Ak ) ,
                                    std::move( ck ) , - BND );
  auto objs = new FRealObjective( sub , PF );
  objs->set_sense( Objective::eMin , eNoMod );
  sub->set_objective( objs , eNoMod );
  root->add_nested_Block( sub );
  }

 bsc = dynamic_cast< BlockSolverConfig * >(
                             Configuration::deserialize( "BSPar-par.txt" ) );
 if( ! bsc ) {
  cerr << "Error: BSPar-par.txt does not hold a BlockSolverConfig" << endl;
  exit( 1 );
  }
 bsc->apply( root );

 return( root );
 }

/*--------------------------------------------------------------------------*/
/*-------------------------------- main() ----------------------------------*/
/*--------------------------------------------------------------------------*/

int main( void )
{
 // the master problems are HiGHS's [see BSCfg-par.txt]
 if( ! Solver::has_Solver( "HiGHSMILPSolver" ) ) {
  cout << "HiGHSMILPSolver is not in this build: nothing to do" << endl;
  return( 77 );
  }

 BlockSolverConfig * bsc;
 auto root = make_block( 6 , 4 , 1 , bsc );
 const auto & slvrs = root->get_registered_solvers();
 auto it = slvrs.begin();
 auto bs = static_cast< CDASolver * >( *it );
 auto par3 = static_cast< CDASolver * >( *(++it) );
 auto par0 = static_cast< CDASolver * >( *(++it) );

 // the BundleSolver, with no limit
 check( bs->compute( false ) == Solver::kOK , "BundleSolver" );
 const double value = bs->get_var_value();
 const auto iters = bs->get_elapsed_iterations();

 // the address space of the process plus a little less than two stacks,
 // which a single thread of the pool takes
 rlimit as0 , stk;
 getrlimit( RLIMIT_AS , & as0 );
 getrlimit( RLIMIT_STACK , & stk );
 const rlim_t used = address_space();
 bool limited = ( used > 0 ) && ( stk.rlim_cur != RLIM_INFINITY ) &&
                set_limit( RLIMIT_AS ,
                           used + 2 * stk.rlim_cur - ( rlim_t( 1 ) << 20 ) );
 const Index before = threads();
 limited = limited && ( creatable( 4 ) == 1 ) && ( before > 0 );
 if( ! limited )
  cout << "the limit on the address space does not leave a single thread: "
       << "the first ParallelBundleSolver runs as usual" << endl;

 check( par3->compute( false ) == Solver::kOK ,
        "ParallelBundleSolver, intParFrm 3" );
 check_close( par3->get_var_value() , value ,
              "ParallelBundleSolver, intParFrm 3, value" );
 check( par3->get_elapsed_iterations() == iters ,
        "ParallelBundleSolver, intParFrm 3, as many iterations ("
        + std::to_string( par3->get_elapsed_iterations() ) + ") as the "
        "BundleSolver (" + std::to_string( iters ) + ")" );
 if( limited ) {
  const Index after = threads();
  check( after == before + 1 , "the thread that could be created is kept "
         "by the pool (" + std::to_string( after - before ) + " more)" );
  }
 setrlimit( RLIMIT_AS , & as0 );

 // no thread at all
 rlimit np0;
 getrlimit( RLIMIT_NPROC , & np0 );
 const bool noproc = set_limit( RLIMIT_NPROC , 1 ) && ( creatable( 1 ) == 0 );
 if( ! noproc )
  cout << "the limit on the processes is not enforced: the second "
       << "ParallelBundleSolver runs as usual" << endl;

 check( par0->compute( false ) == Solver::kOK ,
        "ParallelBundleSolver, intParFrm 0" );
 check_close( par0->get_var_value() , value ,
              "ParallelBundleSolver, intParFrm 0, value" );
 setrlimit( RLIMIT_NPROC , & np0 );

 bsc->clear();
 bsc->apply( root );
 delete bsc;
 delete root;

 cout << ( failed ? RED( Shit happened!! ) : GREEN( All tests passed!! ) )
      << endl;

 return( failed ? 1 : 0 );

 }  // end( main )

/*--------------------------------------------------------------------------*/
/*--------------------- End File test_thread_limit.cpp ---------------------*/
/*--------------------------------------------------------------------------*/
