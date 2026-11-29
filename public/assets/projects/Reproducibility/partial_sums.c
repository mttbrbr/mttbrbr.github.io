/* Rebuild by hand what the -ffast-math loop of dot_kernel.c does: 16 partial
 * sums accumulated with fma(), then the same tree of additions as the
 * compiler's epilogue. The result matches the -ffast-math build bit for bit.
 *   gcc -O1 -ffp-contract=off partial_sums.c -o partial_sums -lm
 */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
int main(void) {
    size_t n = 1000000; double *a = malloc(n * 8), *b = malloc(n * 8);
    for (size_t i = 0; i < n; i++) { a[i] = sin(0.001 * i) + 1e-3 * cos(7.0 * i); b[i] = cos(0.002 * i); }
    double acc[4][4] = {{0}};       /* acc[j][l]: vector register j, lane l */
    int reg[4] = {0, 2, 1, 3};      /* which register takes elements 0-3, 4-7, 8-11, 12-15 of each block */
    for (size_t k = 0; k < n; k += 16)
        for (int q = 0; q < 4; q++)
            for (int l = 0; l < 4; l++)
                acc[reg[q]][l] = fma(a[k + 4*q + l], b[k + 4*q + l], acc[reg[q]][l]);
    double c[4];
    for (int l = 0; l < 4; l++) c[l] = (acc[1][l] + acc[3][l]) + (acc[0][l] + acc[2][l]);
    double s = (c[0] + c[2]) + (c[1] + c[3]);
    printf("%.17g  %a\n", s, s);
    return 0;
}
