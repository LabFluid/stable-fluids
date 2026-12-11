/* macros */

#define IX(i,j) ((i)+(N+2)*(j))
#define SWAP(x0,x) {float * tmp=x0;x0=x;x=tmp;}
#define FOR_EACH_CELL for ( int j=1 ; j<=N ; j++ ) { for ( int i=1 ; i<=N ; i++ ) {
#define END_FOR }}
