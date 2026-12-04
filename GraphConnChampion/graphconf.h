/*
 * graphconf.h
 * 
 * By: Shahriar Pourazin
 * Date: Friday 27 November 2026
 * To: This file contains all the required configuration parameters
 *     to setup a graph. Please modify the values here. This file is
 *     included in both msglist.c and adjacency.c and the changes will
 *     affect both files.
 *     To create the graph and message list text files:
 *       make
 */

#  define MAXMSG 1000       // No. of lines in msglist.txt
#  define NODECOUNT 10      // No. of nodes in graph
#  define LOW 1             // The label/index of first node in graph
#  define HIGH NODECOUNT    // The label/index of last node in graph

#define WEIGHTED
//#undef WEIGHTED	    // (un)Comment this line to make it (un)WEIGHTED
#ifdef WEIGHTED
#  define MAXWEIGHT 99      // When >1 shows cost of hoping through
#else
#  define MAXWEIGHT 1       // When 1 shows connectivity
#endif

#define UNIDIR
#undef UNIDIR		    // Comment out to make it UNIDIRECTIONAL
#ifdef UNIDIR
#  define UNIDIRECTIONAL 1  // W_ij == W_ji, Print half of adjacency matrix.
#else
#  define UNIDIRECTIONAL 0  // W_ij != W_ji, Prinf full adjacency matrix
#endif


