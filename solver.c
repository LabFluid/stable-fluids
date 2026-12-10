#ifdef FIN
#include <stdio.h>
#include <stdlib.h>
#endif

#ifdef MAG
#include <math.h>
#endif

#define IX(i,j) ((i)+(N+2)*(j))
#define SWAP(x0,x) {float * tmp=x0;x0=x;x=tmp;}
#define FOR_EACH_CELL for ( j=1 ; j<=N ; j++ ) { for ( i=1 ; i<=N ; i++ ) {
#define END_FOR }}

#ifdef FIN
extern FILE *energy_plot;
#endif

//   add_source (     N,         u,        u0,       dt );
//   add_source (     N,         v,        v0,       dt );
void add_source ( int N, float * x, float * s, float dt )
{
	int i, size=(N+2)*(N+2);
	for ( i=0 ; i<size ; i++ ) x[i] += dt*s[i];
}

void set_bnd ( int N, int b, float * x )
{
	int i;

	for ( i=1 ; i<=N ; i++ ) {
		x[IX(0  ,i)] = b==1 ? -x[IX(1,i)] : x[IX(1,i)];
		x[IX(N+1,i)] = b==1 ? -x[IX(N,i)] : x[IX(N,i)];
		x[IX(i,0  )] = b==2 ? -x[IX(i,1)] : x[IX(i,1)];
		x[IX(i,N+1)] = b==2 ? -x[IX(i,N)] : x[IX(i,N)];
	}
	x[IX(0  ,0  )] = 0.5f*(x[IX(1,0  )]+x[IX(0  ,1)]);
	x[IX(0  ,N+1)] = 0.5f*(x[IX(1,N+1)]+x[IX(0  ,N)]);
	x[IX(N+1,0  )] = 0.5f*(x[IX(N,0  )]+x[IX(N+1,1)]);
	x[IX(N+1,N+1)] = 0.5f*(x[IX(N,N+1)]+x[IX(N+1,N)]);
}


void set_bnd_walls(int N, float* u, float* v, float* walls_norm_u, float* walls_norm_v, float* walls) {
	for (int i = 1; i <= N; ++i) {
		for (int j = 1; j <= N; ++j) {
			float norm_u = walls_norm_u[IX(i, j)];
			float norm_v = walls_norm_v[IX(i, j)];
			
			float dot = u[IX(i, j)] * norm_u + v[IX(i, j)] * norm_v;
			
			u[IX(i, j)] -= 2.0f * dot * norm_u;
			v[IX(i, j)] -= 2.0f * dot * norm_v;
			
			u[IX(i, j)] *= 1.0f - walls[IX(i, j)];
			v[IX(i, j)] *= 1.0f - walls[IX(i, j)];
		}
	}
}


//	 lin_solve (     N,     0,         p,        div,       1,       4 );
// 	 lin_solve (     N,     b,         x,         x0,       a,   1+4*a );
void lin_solve ( int N, int b, float * x, float * x0, float a, float c )
{
	int i, j, k;

	for ( k=0 ; k<20 ; k++ ) {
		FOR_EACH_CELL
			x[IX(i,j)] = (x0[IX(i,j)] + a*(x[IX(i-1,j)]+x[IX(i+1,j)]+x[IX(i,j-1)]+x[IX(i,j+1)]))/c;
		END_FOR
		set_bnd ( N, b, x );
	}
}

//	 diffuse (     N,     2,         u,         u0,       visc,       dt );
//	 diffuse (     N,     2,         v,         v0,       visc,       dt );
void diffuse ( int N, int b, float * x, float * x0, float diff, float dt )
{
	float a=dt*diff*N*N;
	lin_solve ( N, b, x, x0, a, 1+4*a );
}

//	 advect (     N,     1,         u,         u0,              u0,              v0,       dt );
//	 advect (     N,     2,         v,         v0,              u0,              v0,       dt );
void advect ( int N, int b, float * d, float * d0, const float * u, const float * v, float dt )
{
	int i, j, i0, j0, i1, j1;
	float x, y, s0, t0, s1, t1, dt0;

	dt0 = dt*N;
	FOR_EACH_CELL
		x = i-dt0*u[IX(i,j)]; y = j-dt0*v[IX(i,j)];

		if (x<0.5f) x=0.5f;
		if (x>N+0.5f) x=N+0.5f;
		i0=(int)x; i1=i0+1;

		if (y<0.5f) y=0.5f;
		if (y>N+0.5f) y=N+0.5f;
		j0=(int)y; j1=j0+1;

		s1 = x-i0; s0 = 1-s1; t1 = y-j0; t0 = 1-t1;
		d[IX(i,j)] = s0*(t0*d0[IX(i0,j0)]+t1*d0[IX(i0,j1)])+
					 s1*(t0*d0[IX(i1,j0)]+t1*d0[IX(i1,j1)]);
	END_FOR
	set_bnd ( N, b, d );
}

int frame_num = 0;
float energy;

//   project (     N,         u,         v,        u0,          v0,        walls_norm_u,        walls_norm_v,        walls );
void project ( int N, float * u, float * v, float * p, float * div, float* walls_norm_u, float* walls_norm_v, float* walls )
{
	int i, j;

	FOR_EACH_CELL
		div[IX(i,j)] = -0.5f*(u[IX(i+1,j)]-u[IX(i-1,j)]+v[IX(i,j+1)]-v[IX(i,j-1)])/N;
		p[IX(i,j)] = 0;
	END_FOR	
	set_bnd ( N, 0, div ); set_bnd ( N, 0, p );

	lin_solve ( N, 0, p, div, 1, 4 );

	energy = 0;
	FOR_EACH_CELL
		float sqr_vel = u[IX(i,j)]*u[IX(i,j)]+v[IX(i,j)]*v[IX(i,j)];
		energy += sqr_vel;
		u[IX(i,j)] -= 0.5f*N*(p[IX(i+1,j)]-p[IX(i-1,j)]);
		v[IX(i,j)] -= 0.5f*N*(p[IX(i,j+1)]-p[IX(i,j-1)]);
	END_FOR
	set_bnd ( N, 1, u ); set_bnd ( N, 2, v );
	set_bnd_walls(N, u, v, walls_norm_u, walls_norm_v, walls);
}

#ifdef MAG // Alternate project() that preserves the magnitude of the velocity prior to the projection
void projectMag ( int N, float * u, float * v, float * p, float * div, float* walls_norm_u, float* walls_norm_v, float* walls )
{
	int i, j;

	FOR_EACH_CELL
		div[IX(i,j)] = -0.5f*(u[IX(i+1,j)]-u[IX(i-1,j)]+v[IX(i,j+1)]-v[IX(i,j-1)])/N;
		p[IX(i,j)] = 0;
	END_FOR	
	set_bnd ( N, 0, div ); set_bnd ( N, 0, p );

	lin_solve ( N, 0, p, div, 1, 4 );

	energy = 0;
	FOR_EACH_CELL
		float sqr_vel = u[IX(i,j)]*u[IX(i,j)]+v[IX(i,j)]*v[IX(i,j)];
		energy += sqr_vel;

		float mag = sqrt(sqr_vel);
		u[IX(i,j)] -= 0.5f*N*(p[IX(i+1,j)]-p[IX(i-1,j)]);
		v[IX(i,j)] -= 0.5f*N*(p[IX(i,j+1)]-p[IX(i,j-1)]);
		
		float mag_new = sqrt(u[IX(i,j)]*u[IX(i,j)]+v[IX(i,j)]*v[IX(i,j)]);
		if(mag_new > 1.0e-14) {
			u[IX(i,j)] *= mag/mag_new;
			v[IX(i,j)] *= mag/mag_new;
		}
	END_FOR

	set_bnd ( N, 1, u ); set_bnd ( N, 2, v );
	set_bnd_walls(N, u, v, walls_norm_u, walls_norm_v, walls);
}
#endif

void dens_step ( int N, float * x, float * x0, const float * u, const float * v, float diff, float dt )
{
	add_source ( N, x, x0, dt );
	SWAP ( x0, x ); diffuse ( N, 0, x, x0, diff, dt );
	SWAP ( x0, x ); advect ( N, 0, x, x0, u, v, dt );
}

void vel_step ( int N, float * u, float * v, float * u0, float * v0, float visc, float dt, float* walls_norm_u, float* walls_norm_v, float* walls )
{
	add_source ( N, u, u0, dt ); add_source ( N, v, v0, dt );
	SWAP ( u0, u ); diffuse ( N, 1, u, u0, visc, dt );
	SWAP ( v0, v ); diffuse ( N, 2, v, v0, visc, dt );
	project ( N, u, v, u0, v0, walls_norm_u, walls_norm_v, walls );
	SWAP ( u0, u ); SWAP ( v0, v );
	advect ( N, 1, u, u0, u0, v0, dt ); advect ( N, 2, v, v0, u0, v0, dt );

	#ifdef MAG
	projectMag ( N, u, v, u0, v0, walls_norm_u, walls_norm_v, walls );
	#else
	project ( N, u, v, u0, v0, walls_norm_u, walls_norm_v, walls );
	#endif

	#ifdef FIN
	energy = (1*energy*1.0f/(N*N))/2; // K=mv²/2     Replace 1 with density of fluid and replace 1.0f/(N*N) with the area of each cell (1.0f is the total area in this case)
	fprintf(energy_plot,"%d %.10f\n", ++frame_num, energy);

	if(frame_num > 100) // Finite simultaion for testing
		exit(1);
	#endif
}
