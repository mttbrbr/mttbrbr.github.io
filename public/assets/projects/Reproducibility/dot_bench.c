#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <time.h>
double dot_serial(const double *, const double *, size_t);
double dot_fastmath(const double *, const double *, size_t);
double dot_fixed(const double *, const double *, size_t);
double dot_kahan(const double *, const double *, size_t);
static double now(void){struct timespec t;clock_gettime(CLOCK_MONOTONIC,&t);return t.tv_sec+t.tv_nsec*1e-9;}
static void run(const char *name, double (*f)(const double *, const double *, size_t), const double *a, double *b, size_t n, int reps) {
    double s = 0, t0 = now();
    for (int r = 0; r < reps; r++) { s += f(a, b, n); b[0] += 1e-12; }
    double el = now() - t0; printf("  %-10s %6.3f ns/elem   %.17g\n", name, el * 1e9 / ((double)n * reps), f(a, b, n));
    (void)s;
}
int main(int argc, char **argv) {
    size_t n = argc > 1 ? strtoul(argv[1], 0, 10) : 4096; int reps = argc > 2 ? atoi(argv[2]) : 100000;
    double *a = aligned_alloc(64, n * 8), *b = aligned_alloc(64, n * 8);
    for (size_t i = 0; i < n; i++) { a[i] = sin(0.001 * i) + 1e-3 * cos(7.0 * i); b[i] = cos(0.002 * i); }
    printf("n = %zu\n", n);
    run("serial", dot_serial, a, b, n, reps);
    run("fast-math", dot_fastmath, a, b, n, reps);
    run("kahan", dot_kahan, a, b, n, reps);
    run("fixed", dot_fixed, a, b, n, reps);
    return 0;
}
