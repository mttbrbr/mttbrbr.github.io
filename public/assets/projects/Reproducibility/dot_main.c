#include <stdio.h>
#include <stdlib.h>
#include <math.h>
double dot(const double *a, const double *b, size_t n);
int main(void) {
    size_t n = 1000000; double *a = malloc(n * 8), *b = malloc(n * 8);
    for (size_t i = 0; i < n; i++) { a[i] = sin(0.001 * i) + 1e-3 * cos(7.0 * i); b[i] = cos(0.002 * i); }
    double s = dot(a, b, n);
    printf("%.17g  %a\n", s, s);
    return 0;
}
