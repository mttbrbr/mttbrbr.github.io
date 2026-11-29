/* The reduction inside every dot product of the CG solver and of mpi_dot.c,
 * isolated in its own file so that compiler flags only touch the sum:
 *   gcc -O3 -march=native -S dot_kernel.c -o dot_default.s
 *   gcc -O3 -march=native -ffast-math -S dot_kernel.c -o dot_fast.s
 * dot_main.c fills the arrays (always built the same way) and calls dot(). */
#include <stddef.h>
double dot(const double *restrict a, const double *restrict b, size_t n) {
    double s = 0;
    for (size_t i = 0; i < n; i++) s += a[i] * b[i];
    return s;
}
