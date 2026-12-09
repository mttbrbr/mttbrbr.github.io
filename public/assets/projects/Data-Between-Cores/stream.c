/* stream.c: memory bandwidth with 1, 2, 3, 4 cores (STREAM triad, a[i] = b[i] + s * c[i]).
 *
 * Each thread works on its own slice of three arrays of 32 M doubles (768 MB in total,
 * far beyond the 12 MB L3), so every byte comes from RAM.
 *
 *   gcc -O3 -march=native -fopenmp stream.c -o stream
 *   for t in 1 2 3 4; do OMP_NUM_THREADS=$t OMP_PROC_BIND=spread OMP_PLACES=cores ./stream; done > stream.csv
 *
 * Output: threads,GBps (best of REPS; triad moves 3 arrays: 2 reads + 1 write; write-allocate traffic not counted).
 */
#include <omp.h>
#include <stdio.h>
#include <stdlib.h>

#define N (32L << 20)
#define REPS 20

int main(void)
{
    double *a = malloc(N * sizeof *a), *b = malloc(N * sizeof *b), *c = malloc(N * sizeof *c);
    #pragma omp parallel for schedule(static)
    for (long i = 0; i < N; i++) a[i] = 0, b[i] = 1, c[i] = 2;   /* first touch: pages near their thread */

    double best = 1e30, s = 3.0;
    for (int r = 0; r < REPS; r++) {
        double t0 = omp_get_wtime();
        #pragma omp parallel for schedule(static)
        for (long i = 0; i < N; i++) a[i] = b[i] + s * c[i];
        double t = omp_get_wtime() - t0;
        if (t < best) best = t;
    }
    if (a[N / 2] != 7.0) { fprintf(stderr, "check failed\n"); return 1; }
    printf("%d,%.2f\n", omp_get_max_threads(), 3.0 * N * sizeof(double) / best / 1e9);
    return 0;
}
