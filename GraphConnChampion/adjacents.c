/*
 * adjacents.c
 * 
 * By: Shahriar Pourazin
 * Date: Thursday 26 November 2026
 * To: This is the adjacency matrix for nodes labeled as '1' to NODECOUNT.
 *     The file contains NODECOUNT number of edge-weights in each line and
 *     has NODECOUNT number of lines in total representing W_i,j.
 *     When MAXWEIGHT is 1, it shows the connectivity of nodes only
 *     and when the MAXWEIGHT is (say) 10, each value in MAXNODESxMAXNODES
 *     matrix is the cost of hoping from a node to the another node.
 *     Please note that the created matrix is showing the edges of a 
 *     unidirectional NOT-weighted graph when:
 *       "MAXWEIGHT == 1" and  "UNIDIRECTIONAL == 1"
 *     and is showing the bidirectional weighted graph when:
 *       "MAXWEIGHT > 1" and  "UNIDIRECTIONAL == 0"
 *     Please refer to graphconf.h for more otheions.
 *     To create adjacents.txt do:
 *       cc -o adjacents adjacents.c; ./adjacents > adjacents.txt
 */


#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include "graphconf.h"


int main( void ) {
  unsigned int long i, j, w;

  srand( time( NULL ) );  // seed with current time

  for ( i = 0; i < NODECOUNT; i++ ) {
    for ( j = 0; j < NODECOUNT; j++ ) {

      if ( MAXWEIGHT > 1 ) {
	// When WAXWEIGHT > 1, the graph will be full mesh most of the time
	// So, we set connectivitiy first and if connected, we set the weight
        w = rand() % 2;         //  0 ... 1, 1 means connected
        if ( w > 0 )		// Set weight only when nodes are connected
          w = rand() % (MAXWEIGHT + 1); //  0 ..MAXWEIGHT, 0 -> disconnected
	}
      else w = rand() % (MAXWEIGHT + 1); //  0 ..MAXWEIGHT, 0 -> disconnected

      if ( UNIDIRECTIONAL )
        printf( "%3d ", w );
      else if ( j < i ) printf( "%3s ", " " );
      else if ( j == i ) printf( "%3s ", "X" );
      else printf( "%3d ", w );
      }
    printf( "\n" );
    }
} // main()

