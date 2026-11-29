/* Reproducible dot products: the order of the additions is part of the
 * algorithm, written in the source, not decided by the compiler.
 *
 *  dot_fixed : the array is cut in chunks of 256 numbers. Inside a chunk, 16
 *              "virtual lanes" (element k goes to lane k % 16) are summed and
 *              then combined with a fixed tree. The chunk values are added in
 *              chunk order. A process that owns whole chunks computes the same
 *              chunk values whatever the number of processes.
 *  dot_kahan : compensated (Kahan) summation, strict order.
 *
 * Build dot_fixed with -ffp-contract=off: otherwise the compiler may fuse the
 * multiply and the add (FMA) on some CPUs and not on others.
 */
#include <stddef.h>
#define CH 256
double chunk_dot(const double *restrict a, const double *restrict b) {
    double l[16] = {0};
    for (int k = 0; k < CH; k += 16)
        for (int j = 0; j < 16; j++) l[j] += a[k + j] * b[k + j];
    for (int h = 8; h >= 1; h /= 2)             /* fixed tree: l[j] += l[j + h] */
        for (int j = 0; j < h; j++) l[j] += l[j + h];
    return l[0];
}
double dot_fixed(const double *restrict a, const double *restrict b, size_t n) {
    double s = 0;
    for (size_t c = 0; c < n; c += CH) s += chunk_dot(a + c, b + c);
    return s;
}
double dot_kahan(const double *restrict a, const double *restrict b, size_t n) {
    double s = 0, comp = 0;
    for (size_t i = 0; i < n; i++) {
        double y = a[i] * b[i] - comp, t = s + y;
        comp = (t - s) - y; s = t;
    }
    return s;
}
