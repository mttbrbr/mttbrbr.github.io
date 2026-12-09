/* c2c.c: core-to-core latency.
 *
 * Two threads, pinned to two logical CPUs, bounce one integer in one cache line:
 * thread A writes n, waits for n+1 from B, writes n+2, ... Every hand-off forces the
 * cache line to move from the private cache of one core to the other (MESI: the writer
 * must own it in state M, so the reader's copy is invalidated and fetched back).
 * One-way latency = round-trip time / 2.
 *
 *   gcc -O2 -pthread c2c.c -o c2c && ./c2c > c2c.csv
 *
 * Output: cpu_a,cpu_b,ns (median of REPS runs), for every pair of logical CPUs.
 */
#define _GNU_SOURCE
#include <pthread.h>
#include <sched.h>
#include <stdatomic.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include <unistd.h>

#define ITERS 200000
#define REPS 7

static struct { _Alignas(64) atomic_int v; char pad[60]; } line;

static void pin(int cpu)
{
    cpu_set_t s;
    CPU_ZERO(&s);
    CPU_SET(cpu, &s);
    pthread_setaffinity_np(pthread_self(), sizeof s, &s);
}

static double now(void)
{
    struct timespec t;
    clock_gettime(CLOCK_MONOTONIC, &t);
    return t.tv_sec + 1e-9 * t.tv_nsec;
}

static void *pong(void *arg)
{
    pin(*(int *)arg);
    for (int n = 0; n < 2 * ITERS; n += 2) {
        while (atomic_load_explicit(&line.v, memory_order_acquire) != n + 1) ;
        atomic_store_explicit(&line.v, n + 2, memory_order_release);
    }
    return NULL;
}

static double run(int a, int b)
{
    pthread_t t;
    atomic_store(&line.v, -1);
    pthread_create(&t, NULL, pong, &b);
    pin(a);
    for (int w = 0; w < 1000000; w++) ;            /* let B start spinning */
    atomic_store(&line.v, 0);
    double t0 = now();
    for (int n = 0; n < 2 * ITERS; n += 2) {
        atomic_store_explicit(&line.v, n + 1, memory_order_release);
        while (atomic_load_explicit(&line.v, memory_order_acquire) != n + 2) ;
    }
    double t1 = now();
    pthread_join(t, NULL);
    return (t1 - t0) / ITERS / 2 * 1e9;            /* one-way, ns */
}

static int cmp(const void *x, const void *y)
{
    double a = *(const double *)x, b = *(const double *)y;
    return (a > b) - (a < b);
}

int main(void)
{
    int ncpu = sysconf(_SC_NPROCESSORS_ONLN);
    printf("cpu_a,cpu_b,ns\n");
    for (int a = 0; a < ncpu; a++)
        for (int b = 0; b < ncpu; b++) {
            if (a == b) continue;
            double r[REPS];
            for (int k = 0; k < REPS; k++) r[k] = run(a, b);
            qsort(r, REPS, sizeof r[0], cmp);
            printf("%d,%d,%.1f\n", a, b, r[REPS / 2]);
            fflush(stdout);
        }
    return 0;
}
