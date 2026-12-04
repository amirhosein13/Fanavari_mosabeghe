/*
 * msglist.c
 * 
 * By: Shahriar Pourazin
 * Date: Thursday 26 November 2026
 * To: The goal is to create a text file with MAXMSG lines
 *     each line with "x y" in it where x and y are one of
 *     labels of nodex '1' to NODECOUNT. to setup things
 *     please edit graphconf.h as necessary.
 *     To create msglist.txt do:
 *       cc -o msglist msglist.c; ./msglist > msglist.txt
 */


#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include "graphconf.h"


int main( void ) {
  unsigned long int i;
  unsigned long int low, high, src, dst;

  low = LOW;
  high = HIGH;

  srand( time( NULL ) );  // seed with current time

  for ( i = 0; i < MAXMSG; i++ ) {
    src = ( rand() % NODECOUNT ) + low;  // '1' to NODECOUNT
    dst = ( rand() % NODECOUNT ) + low;  // '1' to NODECOUNT
    printf( "%3d %3d\n", src, dst );
    }
} // main()

