#include <stdio.h>
#include <math.h>
#include <time.h>

#define N 4                      /* number of variables: r, r_dot, phi, phi_dot */

/* parameters (global constants) */
const double k  = 3.0;
const double g  = 1.0;
const double m  = 1.0;
const double l0 = 1.0;

/* derivative function: reads v, writes the result into z */
void f(double t, const double v[N], double z[N])
{
    (void)t;                     /* t is unused; this silences a compiler warning */
    z[0] = v[1];
    z[1] = v[0]*v[3]*v[3] + g*cos(v[2]) - (k/m)*(v[0] - l0);
    z[2] = v[3];
    z[3] = -2.0*v[1]*v[3]/v[0] - (g/v[0])*sin(v[2]);
}

/* advance y by one RK4 step of size h (y is modified in place) */
void rk4_step(double t, double y[N], double h)
{
    double k1[N], k2[N], k3[N], k4[N], tmp[N];
    int i;

    f(t, y, k1);

    for (i = 0; i < N; i++) tmp[i] = y[i] + 0.5*h*k1[i];
    f(t + 0.5*h, tmp, k2);

    for (i = 0; i < N; i++) tmp[i] = y[i] + 0.5*h*k2[i];
    f(t + 0.5*h, tmp, k3);

    for (i = 0; i < N; i++) tmp[i] = y[i] + h*k3[i];
    f(t + h, tmp, k4);

    for (i = 0; i < N; i++)
        y[i] += (h/6.0) * (k1[i] + 2.0*k2[i] + 2.0*k3[i] + k4[i]);
}

/* forward declaration for use by main */
void rk4_step(double t, double y[N], double h);

int main(void)
{
    const double pi = acos(-1.0);
    const double h  = 0.001;
    const double t0 = 0.0;
    const double t1 = 30.0*pi;

    double y[N] = {1.0, 0.0, pi/30.0, 0.0};   /* initial conditions */

    long nsteps = (long)round((t1 - t0)/h);
    long n;

    FILE *out = fopen("rk4.dat", "w");
    if (out == NULL) {
        printf("could not open output file\n");
        return 1;
    }

    fprintf(out, "%f %17.10e %17.10e %17.10e %17.10e\n",
            t0, y[0], y[1], y[2], y[3]);

    clock_t start = clock();               /* TIMER: start, just before the loop */

    for (n = 1; n <= nsteps; n++) {
        double t = t0 + (n - 1)*h;            /* time at the start of this step */
        rk4_step(t, y, h);
        fprintf(out, "%f %17.10e %17.10e %17.10e %17.10e\n",
                t0 + n*h, y[0], y[1], y[2], y[3]);
    }


    clock_t end = clock();                 /* TIMER: stop, just after the loop */
    double seconds = (double)(end - start) / CLOCKS_PER_SEC;   /* TIMER */

    fclose(out);
    printf("Total solving time: %.3f s\n", seconds);           /* TIMER: print result */
    return 0;
}

