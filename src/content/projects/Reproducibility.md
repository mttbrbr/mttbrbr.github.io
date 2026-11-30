---
title: "Same Case, More Cores, Different Answer"
date: 2026-11-22
tech: ["C", "MPI", "CFD", "Turbulence"]
excerpt: "Run the same turbulent simulation on 1, 2, 4 and 8 processes and you get four different flows. Nothing is wrong: the last bit of a parallel sum changes, and chaos does the rest. A small 2D turbulence solver shows how fast, why it only happens in turbulent flows, and what can and cannot be compared."
---

## Technical Index
1. [**Addition is not associative**](#associative) — In floating point, order matters
2. [**The experiment**](#experiment) — 2D turbulence with a conjugate-gradient pressure solve
3. [**From the last bit to a different flow**](#divergence) — How the difference grows
4. [**What stays the same**](#statistics) — Statistics, not snapshots
5. [**The same thing inside one core**](#asm) — What the compiler does with a sum, and what a different build does to the flow
6. [**Making the sum reproducible**](#fixed) — Writing the order of the additions into the algorithm
7. [**What this means in practice**](#practice) — Comparing, debugging and validating

<a name="associative"></a>
## 1. Addition is not associative

In exact arithmetic $(a + b) + c = a + (b + c)$. In floating point it is not: every addition rounds the result to 53 significant bits, and different orders round differently. The difference is tiny, about one part in $10^{16}$, but it is real.

First, a word on how parallel codes work. A parallel CFD solver runs as several **processes**, usually one per core, and each one has its own memory and works on its own part of the mesh. They communicate through **MPI** (Message Passing Interface), the standard library for sending data between processes. One of its most used operations is **`MPI_Allreduce`**: every process provides one value, MPI combines all the values with an operation (here a sum) and gives the result back to *every* process. It is what a solver needs to compute a global quantity from local pieces: a residual norm, a total energy, the dot products of a linear solver. MPI does not prescribe the order in which the values are combined, because it assumes that sums and products are associative, and the previous paragraph shows that in floating point they are not.

Where does the number of processes enter? Each process owns a part of the numbers. A dot product in the conjugate gradient, or a residual norm, is a sum over all of them, and it is computed in two steps: every process adds up *its own* numbers into a partial sum, and then `MPI_Allreduce` adds the partial sums together. With 1 process there is one long sum from left to right. With 2 processes there are two shorter sums and one final addition. The numbers are the same, but they are **grouped differently**:

```text
numbers:     0.1   0.2   0.3   0.6
1 process:   ((0.1 + 0.2) + 0.3) + 0.6   =  1.2000000000000002
2 processes:  (0.1 + 0.2) + (0.3 + 0.6)  =  1.2
```

Change the number of processes and you change the grouping, so the places where the rounding happens. [mpi_dot.c](/assets/projects/Reproducibility/mpi_dot.c) computes the same dot product of a million numbers with 1 to 8 MPI processes:

| Processes | Result |
|---|---|
| 1 | 110.622246360**81555** |
| 2 | 110.622246360**80362** |
| 3 | 110.622246360**81555** |
| 4 | 110.622246360**79418** |
| 5 | 110.622246360**81794** |
| 6 | 110.622246360**77531** |
| 7 | 110.622246360**81328** |
| 8 | 110.622246360**80896** |

*The same sum, computed on 1 to 8 processes on one machine. Bold: the digits that change.*

Mathematically identical, numerically different from the 13th significant digit on (with 3 processes it happens to round exactly like with 1). In a laminar steady flow this does not matter at all. In a turbulent flow, it changes everything.

<a name="experiment"></a>
## 2. The experiment

[kolmogorov.c](/assets/projects/Reproducibility/kolmogorov.c) solves the 2D incompressible Navier–Stokes equations in vorticity–streamfunction form on a periodic box with 64 × 64 points, driven by a sinusoidal body force (*Kolmogorov flow*). At every stage of the time integration it solves a Poisson equation for the streamfunction with the conjugate gradient, exactly like a CFD code solves its pressure equation.

The same case is run five times, side by side, from the same initial condition:

- with the dot products of the conjugate gradient computed as **1, 2, 4 and 8 partial sums**, one per "process", added at the end like `MPI_Allreduce` does;
- once more with 1 process, but with **one single value** of the initial condition changed by 1 ulp (the smallest possible change of a double, about one part in $10^{16}$).

Everything else, the code, the compiler, the machine and the time step, is identical. Two flow regimes:

- **turbulent**: low viscosity, strong forcing, a chaotic flow of interacting vortices;
- **laminar**: high viscosity, weak forcing, a steady flow.

### How the code is organised
`kolmogorov.c` is a single file of about 170 lines. Reading it top to bottom:

**The grid.** `N = 64` points per side on a periodic box, stored row by row. The macro `I(i, j)` wraps the indices with a modulo, so every stencil can read `i+1` or `j-1` without special cases at the boundary.

**The operators.** `lap()` is the 5-point Laplacian. `jacobian()` is the Arakawa scheme for the convective term $J(\psi, \omega)$, a form that conserves energy and enstrophy by construction. `rhs()` assembles the right-hand side of the vorticity equation: it first solves for $\psi$, then adds convection, viscosity, drag and forcing.

**The Poisson solve.** `poisson()` is a conjugate gradient, warm-started from the previous $\psi$, that stops when the residual has dropped by $10^{-12}$. Every iteration calls `dot()` twice, and these are the only places where the number of "processes" enters.

**The dot product.** This is the heart of the experiment:

```c
static double dot(const double *a, const double *b) {
    double part[64] = {0};
    int rows = N / P;
    for (int p = 0; p < P; p++) {               /* each "process" sums its own block of rows */
        double s = 0;
        for (int k = p * rows * N; k < (p + 1) * rows * N; k++) s += a[k] * b[k];
        part[p] = s;
    }
    double s = 0; for (int p = 0; p < P; p++) s += part[p];   /* the reduction */
    return s;
}
```

`P` is a global set before each run. With `P = 1` this is a plain loop; with `P = 8` it sums eight blocks of 8 rows each and adds the eight partial sums, in order, at the end. It is what `MPI_Allreduce` does, without MPI.

**The time loop.** Five copies of the flow live in the same program, `w[0]` to `w[4]`, with `Ps = {1, 2, 4, 8, 1}`. Each step advances all five with the same three-stage SSP-RK3 scheme and $\Delta t = 0.01$, setting `P = Ps[r]` before touching run `r`. The initial condition is the same for all, a laminar profile plus a small deterministic perturbation, except for the fifth, where `nextafter()` changes one value of one cell by 1 ulp.

**The measurements.** Every 25 steps the program writes one CSV line with the relative L2 distance of each run from run 0, and the energy and enstrophy of each run. The diagnostics always solve for $\psi$ with `P = 1`, so that what is measured does not depend on the decomposition. At the end it prints the time averages over the second half of the run.

<a name="divergence"></a>
## 3. From the last bit to a different flow

The measure is the difference between each run and the 1-process run, as a relative norm of the vorticity field.

![Difference from the 1-process run vs time](/assets/projects/Reproducibility/divergence.svg)

| Time | 2 processes | 4 processes | 8 processes | 1 ulp changed | laminar, 8 processes |
|---|---|---|---|---|---|
| 5 | 2·10⁻¹³ | 5·10⁻¹³ | 4·10⁻¹³ | 4·10⁻¹³ | 1·10⁻¹⁵ |
| 20 | 2·10⁻⁸ | 4·10⁻⁸ | 2·10⁻⁸ | 4·10⁻⁸ | 2·10⁻¹⁵ |
| 40 | 5·10⁻⁵ | 3·10⁻⁴ | 3·10⁻⁴ | 2·10⁻⁴ | 2·10⁻¹⁴ |
| 50 | 0.010 | 0.033 | 0.042 | 0.028 | – |
| 60 | 0.96 | 1.30 | 1.37 | 1.22 | – |

*Relative L2 difference of the vorticity from the 1-process run.*

- **In the turbulent case the difference grows exponentially**: on average a factor of 10 every 4 time units, from about $10^{-13}$ at $t = 5$ to 100% at $t \approx 60$. After that, the runs are completely different flows, as different as two independent realizations can be.
- **It does not matter where the first difference comes from.** The runs with a different number of processes and the run with a single bit changed in the initial condition follow the same curve. The number of processes is just one of countless ways to perturb a chaotic system at the level of round-off.
- **In the laminar case nothing happens.** The difference stays at $10^{-15}$–$10^{-14}$ for the whole run. A stable flow damps perturbations; a chaotic one amplifies them. The parallel sum is the same in both; only the physics differs.

At the end, the three vorticity fields have nothing in common except their general appearance:

![Vorticity at t = 80 with 1 process, 8 processes and one bit changed](/assets/projects/Reproducibility/vorticity_t80.png)

*Vorticity at t = 80. Orange: counter-clockwise, blue: clockwise. Same code, same case, same machine.*

### How long until the runs part ways
The curves in the chart are almost straight lines on a logarithmic axis, and a straight line on a log axis means **exponential growth**: in every equal interval of time the difference is multiplied by the same factor. Fitting a line to the logarithm of the difference between $t = 5$ and $t = 45$ gives, for each of the four runs, a factor of **10 every 4.4 time units** (between 4.4 and 4.7 depending on the run). The growth is not perfect: it is faster at the start, a factor of 10 every 3.5 time units between $t = 5$ and $t = 20$, and slower afterwards, every 5 between $t = 20$ and $t = 40$.

This growth rate has a name. If the difference behaves as $\delta(t) \approx \delta_0\, e^{\lambda t}$, the number $\lambda$ is the **Lyapunov exponent** of the flow, and here $\lambda \approx 0.52$ per time unit ($\ln 10 / 4.4$). It is the standard measure of how chaotic a system is: $\lambda > 0$ means that two almost identical flows drift apart exponentially, as in the turbulent case; in the laminar case the difference does not grow, which is what $\lambda \le 0$ looks like. You do not need the formula, though, to see what the number says about reproducibility.

**The runs part ways when the difference has gained 15 orders of magnitude.** Even the run with a single bit changed, which starts at $2.5 \cdot 10^{-18}$, is already at $10^{-15}$ after a quarter of a time unit, because every time step of the solver injects fresh round-off differences: the initial difference is forgotten almost immediately. From $10^{-15}$ to order one there are 15 factors of 10, each taking 4.4 time units, so about $15 \times 4.4 \approx 66$ time units. The four runs actually reach a 50% difference between 55 and 58, so the estimate is 15% off, which is acceptable for a number built from a fit.

This also answers a natural question: would a more precise arithmetic fix the problem? Only a little. The time to part ways grows with the **number of zeros** of the starting difference, not with the difference itself:

- a starting difference 1000 times smaller is 3 more factors of 10, that is about 13 more time units;
- going from double to quadruple precision, from $10^{-16}$ to $10^{-34}$, is 18 more factors of 10, about 80 more time units.

More precise arithmetic makes a chaotic simulation less sensitive for a little longer, and it can never make it reproducible.

<a name="statistics"></a>
## 4. What stays the same

If the instantaneous flow is different, is the result useless? No: what a turbulent simulation can predict is its **statistics**, not its snapshots. The energy of the 1- and 8-process runs is identical until $t \approx 55$, then the two curves separate but keep fluctuating around the same level:

![Kinetic energy vs time, 1 and 8 processes](/assets/projects/Reproducibility/energy.svg)

| Run | Mean kinetic energy | Mean enstrophy |
|---|---|---|
| 1 process | 0.912 | 9.47 |
| 2 processes | 1.013 | 10.52 |
| 4 processes | 0.994 | 10.35 |
| 8 processes | 1.042 | 10.89 |
| 1 process, 1 ulp changed | 0.966 | 10.08 |
| **all five** | **0.985 ± 0.050** | **10.26 ± 0.53** |

*Time averages over $40 \le t \le 80$. Last row: mean and standard deviation of the five runs.*

The averages differ by about ±5%, and the run with one bit changed falls in the middle of the others. These differences are not caused by the number of processes: they are the **statistical uncertainty** of an average taken over 40 time units of a flow whose energy fluctuates slowly. With a single run you would see only one of these values and could easily mistake it for "the" answer. The runs are still practically identical until $t \approx 55$, so about a third of the window is shared by all of them: the true sampling uncertainty is, if anything, larger than this spread. A longer averaging window would shrink it; changing the number of processes does not shift the mean, it only produces another sample.

<a name="asm"></a>
## 5. The same thing inside one core

In the experiment the partial sums are an explicit loop over `P`. But a single core does the same thing without being asked. To see it I isolated the reduction, `s += a[i] * b[i]`, in [dot_kernel.c](/assets/projects/Reproducibility/dot_kernel.c), and compiled it twice on the same machine with GCC 16.2: with `-O3 -march=native`, and with the same flags plus `-ffast-math`. The arrays are filled by a separate file, always compiled the same way, so that only the sum changes. (If the file that generates the data were built with `-ffast-math` too, the `sin` and `cos` values would change as well, and the comparison would mean nothing.) `make asm` and `make compare` regenerate everything: [dot_default.s](/assets/projects/Reproducibility/dot_default.s), [dot_fast.s](/assets/projects/Reproducibility/dot_fast.s).

A few words on the flags, since they decide everything in this section and the next one:

- **`-O0`, `-O2`, `-O3`**: how hard the compiler optimizes. `-O3` also rewrites loops to use vector instructions, which process several numbers at once.
- **`-march=native`**: generate code for the CPU of the machine that compiles, using all its instructions: here wider vector registers (256 bits, 4 doubles) and FMA. **`-march=x86-64`** does the opposite: only the instructions that every 64-bit PC has, that is 128-bit vectors (2 doubles) and no FMA. The program runs everywhere, a bit slower.
- **FMA (fused multiply-add)**: a CPU instruction that computes `a*b + c` in one step. Normally the product is rounded and then the sum is rounded again; FMA rounds only once, at the end. It is faster and slightly more accurate, but the last bit of the result can differ from the two-step version.
- **`-ffp-contract=off`**: forbids the compiler from fusing a multiplication and an addition into an FMA. By default GCC allows it (unless you ask for strict ISO C with `-std=c11`).
- **`-ffast-math`**: allows the compiler to treat floating-point numbers as if they were exact real numbers: among other things, to add them in a different order. The code gets faster and the results change.

| Build | Dot product of $10^6$ numbers |
|---|---|
| `-O3 -march=native` | 110.62224636**081555** |
| `-O3 -march=native -ffast-math` | 110.62224636**081172** |
| `mpi_dot`, 1 process | 110.62224636**081555** |

The default build gives exactly the result of the 1-process MPI run, to the last bit: it adds the numbers in the same order as the serial loop. `-ffast-math` gives a different result in the last digits, as if the sum had been computed with a different number of processes. The assembly shows why.

### Default: the order of the C code is kept
Without `-ffast-math` the compiler is not allowed to change the order of the additions, because the result would change. It still uses vectors for the part that does not depend on the order, the multiplications:

```asm
.L4:
    vmovupd   (%rsi,%rax), %ymm1          # load 4 values of b
    vmulpd    (%rdi,%rax), %ymm1, %ymm1   # 4 products at once
    addq      $32, %rax
    vaddsd    %xmm1, %xmm0, %xmm0         # s += product 0
    vunpckhpd %xmm1, %xmm1, %xmm2         # bring product 1 down
    vaddsd    %xmm2, %xmm0, %xmm0         # s += product 1
    vextractf64x2 $1, %ymm1, %xmm2        # products 2 and 3
    valignq   $3, %ymm1, %ymm1, %ymm1     # isolate product 3
    vaddsd    %xmm2, %xmm0, %xmm0         # s += product 2
    vaddsd    %xmm1, %xmm0, %xmm0         # s += product 3
    cmpq      %rax, %rdx
    jne       .L4
```

Four multiplications in one instruction, then four scalar additions (`vaddsd`) into the **same** register, `%xmm0`, one after the other: $s_0 + p_0$, then $+\,p_1$, then $+\,p_2$, then $+\,p_3$. This is exactly the sum of the C code, one accumulator, left to right, and it is the same as the 1-process loop in `dot()`. Every addition has to wait for the previous one.

### `-ffast-math`: the order is free
With the flag, the compiler may add in any order, and it does:

```asm
.L4:
    vmovupd   (%rax), %ymm4               # elements  0-3 of the block
    vmovupd   32(%rax), %ymm5             # elements  4-7
    subq      $-128, %rax                 # a block is 16 elements = 128 bytes
    subq      $-128, %rcx
    vmovupd   -64(%rax), %ymm6            # elements  8-11
    vmovupd   -32(%rax), %ymm7            # elements 12-15
    vfmadd231pd -128(%rcx), %ymm4, %ymm0  # acc0 += a * b, 4 lanes
    vfmadd231pd -96(%rcx),  %ymm5, %ymm2  # acc2
    vfmadd231pd -64(%rcx),  %ymm6, %ymm1  # acc1
    vfmadd231pd -32(%rcx),  %ymm7, %ymm3  # acc3
    cmpq      %rsi, %rax
    jne       .L4
```

Four independent accumulators, `%ymm0` to `%ymm3`, each with 4 lanes: **16 partial sums** advancing at the same time, none waiting for the others. Each one also uses a fused multiply-add (`vfmadd231pd`), which rounds once instead of twice, another small difference from the default build. At the end the 16 partial sums are collapsed with a tree of additions, the equivalent of the `MPI_Allreduce`:

```asm
    vaddpd    %ymm2, %ymm0, %ymm0         # acc0 + acc2
    vaddpd    %ymm3, %ymm1, %ymm1         # acc1 + acc3
    vaddpd    %ymm0, %ymm1, %ymm1         # sum of the four registers, lane by lane
    vextractf64x2 $0x1, %ymm1, %xmm0      # upper two lanes ...
    vaddpd    %xmm1, %xmm0, %xmm0         # ... added to the lower two
    vunpckhpd %xmm0, %xmm0, %xmm1
    vaddpd    %xmm0, %xmm1, %xmm1         # last two values: the final sum
```

### It is a 16-process run
To check that this is the whole story, [partial_sums.c](/assets/projects/Reproducibility/partial_sums.c) rebuilds it by hand in C: 16 accumulators updated with `fma()`, then the same tree of additions. It prints **110.62224636081172**, `0x1.ba7d2e2666f72p+6`, the same bits as the `-ffast-math` build. So the vectorized loop is not a different algorithm, it is a parallel reduction with 16 "processes", executed by one core, and like any parallel reduction it rounds differently from the serial one.

The reason compilers do this is speed. On 4096 numbers, small enough to stay in cache, the default loop takes 1.44 ns per element and the `-ffast-math` one 0.17 ns, **almost 9 times less** (the full table is in section 6), because 16 additions are in flight at once instead of one at a time. The compiler is free to choose the order only if you let it, and the order it chooses is not the one you get from the serial loop. Section 6 shows that speed and a fixed order are not incompatible.

This is the mechanism of the whole article, seen at the lowest level. The number of MPI ranks, the number of OpenMP threads, the vector width, the compiler version and `-ffast-math` all change **how the partial sums are grouped**, and each grouping rounds differently. For a turbulent flow, any of them is enough to end up on a different flow.

### Does a different build change the flow?
Not always: it depends on whether the build changes the operations or their order. To see it on the real thing, I built the whole solver four ways, ran the turbulent case with 1 process in each, and saved the vorticity every 0.25 time units (`SNAP=file`; [compare_builds.py](/assets/projects/Reproducibility/compare_builds.py) then computes the distance from the default build). The four builds, with the flags explained above:

- **default**: `-O3 -march=native`. On this CPU the compiler fuses `a*b + c` into FMA wherever it can;
- **no FMA**: the same, with `-ffp-contract=off`, so every multiplication and every addition is rounded separately;
- **generic x86-64**: `-O2 -march=x86-64`, what a machine without AVX would run: 128-bit vectors, no FMA;
- **`-ffast-math`**: the default plus the permission to reorder the operations.

What comes out, compared with the default build:

- **no FMA gives a different flow.** Removing FMA changes the rounding of every `a*b + c` in the solver, not only in the sums, and in a chaotic flow that is enough.
- **generic x86-64 gives a different flow**, for the same reason.
- **`-ffast-math` gives a different flow**, because of the reordered sums and the other transformations it allows.
- **no FMA and generic x86-64 are bit-for-bit identical to each other**, at every output time, even though they differ in the optimization level (`-O3` against `-O2`) and in the width of the vectors (256 against 128 bits). The vector width and the optimization level do not change the results by themselves: what matters is that every operation is rounded in the same way and every sum is added in the same order.

![Difference from the default build vs time](/assets/projects/Reproducibility/builds_divergence.svg)

| Time | no FMA | generic x86-64 | `-ffast-math` |
|---|---|---|---|
| 0.25 | 1.0·10⁻¹⁵ | 1.0·10⁻¹⁵ | 1.1·10⁻¹⁵ |
| 5 | 5.6·10⁻¹³ | 5.6·10⁻¹³ | 6.5·10⁻¹³ |
| 20 | 3.2·10⁻⁸ | 3.2·10⁻⁸ | 5.7·10⁻⁸ |
| 40 | 1.8·10⁻⁴ | 1.8·10⁻⁴ | 3.9·10⁻⁴ |
| 60 | 1.2 | 1.2 | 1.5 |

*Relative L2 difference of the vorticity from the default build, 1 process.*

The first two columns are equal because those two builds are identical. In the chart they are a single curve, and the `-ffast-math` one is next to it. Both are the same as the curves for a different number of processes: the same exponential growth, the same time to reach order one.

The practical consequence is that recompiling with other flags, or running the same source on a CPU without FMA, is one more way to end up in a different flow, exactly like changing the number of processes. A result computed with `-march=native` on a laptop and the same code built generically for a cluster node are two different realizations of the flow, and only their statistics can be compared.

<a name="fixed"></a>
## 6. Making the sum reproducible

Everything so far comes from one fact: the order of the additions is chosen by someone else, by the number of processes or by the compiler. The solution is to write the order into the algorithm. [dot_fixed.c](/assets/projects/Reproducibility/dot_fixed.c) does it:

```c
#define CH 256
double chunk_dot(const double *restrict a, const double *restrict b) {
    double l[16] = {0};
    for (int k = 0; k < CH; k += 16)
        for (int j = 0; j < 16; j++) l[j] += a[k + j] * b[k + j];   /* element k goes to lane k % 16 */
    for (int h = 8; h >= 1; h /= 2)                                   /* fixed tree */
        for (int j = 0; j < h; j++) l[j] += l[j + h];
    return l[0];
}
double dot_fixed(const double *restrict a, const double *restrict b, size_t n) {
    double s = 0;
    for (size_t c = 0; c < n; c += CH) s += chunk_dot(a + c, b + c);  /* chunk values added in chunk order */
    return s;
}
```

The array is cut in chunks of 256 numbers. Inside a chunk, 16 "virtual lanes" are summed and combined with a fixed tree. The chunk values are added in chunk order. A process that owns whole chunks computes the same chunk values whatever the number of processes, so the reduction does not depend on `P`. In the solver, built with `-DFIXED_ORDER`, `dot()` has the same structure: each "process" fills its own chunk values and the final sum runs over all of them in the same order.

### The bits do not depend on the build
The claim to test is simple: the result of `dot_fixed` should depend only on the source code, not on the compiler, the optimization level or the CPU instructions. The test, in [dot_fixed_main.c](/assets/projects/Reproducibility/dot_fixed_main.c): a small program fills two arrays of $10^6$ numbers, always the same, calls `dot_fixed` and prints the result in full precision. Only the file `dot_fixed.c` is compiled in different ways (`make bits` runs them all), and then we look at whether the printed number changes.

| Build of `dot_fixed.c` | What is different | Result |
|---|---|---|
| `-O0` | no optimization | −186.34500788895883 |
| `-O2` | moderate optimization | −186.34500788895883 |
| `-O3 -march=x86-64` | 128-bit vectors, no FMA | −186.34500788895883 |
| `-O3 -march=native -ffp-contract=off` | wider vectors, FMA forbidden | −186.34500788895883 |
| the same, plus `-ffast-math` | reordering allowed | −186.34500788895883 |
| `clang`, `-march=native -ffp-contract=off` | another compiler | −186.34500788895883 |
| `-O3 -march=native` | wider vectors, **FMA allowed** | −186.345007888**96088** |
| `-O3 -march=native -ffast-math` | **FMA allowed**, reordering allowed | −186.345007888**96176** |

*Same source, same data, same machine. Bold: the digits that change.*

Six builds out of eight give **exactly the same bits**. They differ in everything that is not the order of the operations: the compiler, the optimization level, the width of the vectors, even the permission to reorder with `-ffast-math`. In this test that permission changes nothing, which is what we expect: the order is already written in the source, with 16 independent lanes and an explicit tree of additions, so the compiler has no reason to rearrange it.

The two builds that differ are the ones where the compiler may fuse a multiplication and an addition into an FMA (section 5), which rounds once instead of twice. That is the only thing in this test that the source did not control, and the reason why the reproducible version has to be built with `-ffp-contract=off`.

The compiler can still vectorize `dot_fixed`: lane `j` of the source can become a position in a vector register, and this changes nothing in the sequence of additions. That is why the fixed-order sum is almost as fast as the unrestricted one, as the cost table below shows.

### The solver, with the same experiment
With `-DFIXED_ORDER -ffp-contract=off` I repeated the five runs of section 3:

| Time | 2, 4, 8 processes | 1 ulp changed |
|---|---|---|
| 5 | 0 | 6.3·10⁻¹³ |
| 20 | 0 | 6.3·10⁻⁸ |
| 40 | 0 | 4.3·10⁻⁴ |
| 60 | 0 | 1.1 |

*Relative L2 difference from the 1-process run, fixed-order dot products.*

- **The runs with 2, 4 and 8 processes are exactly equal to the 1-process run, bit for bit**, at all 321 output times. Energy and enstrophy of the four are identical to the last printed digit: 0.988462 and 10.206073.
- **The same holds across builds.** The fixed-order solver compiled with `-O3 -march=native -ffp-contract=off` and with `-O2 -march=x86-64 -ffp-contract=off` (SSE2) produces bit-identical vorticity fields at every output time over the 80 time units.
- **The run with one bit changed in the initial condition still diverges**, with the same growth as before, and ends at a different average (0.9636, 9.85). This is correct and it is the point: fixing the order of the sums removes the dependence on the decomposition and on the build, but it does not make the flow insensitive. A different initial condition is a different flow.

### What it costs
Four ways of computing the reduction `s += a[i] * b[i]` are compared. The first two are the loops of section 5, the third is `dot_fixed`. The fourth is **Kahan summation**, the classic remedy for a different problem, the accuracy of a long sum. When a small number is added to a large running sum, its lowest digits are lost in the rounding, and over millions of terms the losses accumulate. Kahan keeps a second variable, the *compensation*, that records what each addition has lost and corrects the next term with it:

```c
double s = 0, comp = 0;
for (size_t i = 0; i < n; i++) {
    double y = a[i] * b[i] - comp;   /* the term, corrected by the error of the previous step */
    double t = s + y;                /* the new sum: the low digits of y can be lost here     */
    comp = (t - s) - y;              /* what was lost: what was really added minus what we meant to add */
    s = t;
}
```

The result is much more accurate, because the error no longer grows with the number of terms. The price is four operations per element in a strict chain, and the compiler must not simplify it: with `-ffast-math` the expression `(t - s) - y` is algebraically zero, and the compensation would be optimized away. It is in [dot_fixed.c](/assets/projects/Reproducibility/dot_fixed.c) as `dot_kahan`, built without that flag.

Times, in nanoseconds per element, on the same CPU (`make bench`):

| Variant | 4096 numbers (in cache) | 8 million numbers (128 MB, memory) |
|---|---|---|
| default, one accumulator | 1.44 | 1.49 |
| `-ffast-math`, 16 partial sums | 0.17 | 0.82 |
| **fixed order, 16 virtual lanes** | **0.22** | **0.75** |
| Kahan (compensated), strict order | 5.74 | 5.79 |

The fixed-order sum is 1.3 times slower than the free one in cache and as fast out of cache. Compared with the default loop it is **6.5 times faster in cache and 2 times faster out of cache**. The in-cache times are stable to a few percent from one run to the next, while the 8-million column depends on the state of the memory system and varied by up to 30% between my sessions, so read it as an order of magnitude. The default is slow because it is a single chain of dependent additions, and the 16 lanes written in the source give the parallelism back without leaving the order to the compiler. Kahan summation is 26 times slower than the fixed order in cache (8 times out of cache), and it improves the accuracy of each sum without fixing the grouping: with one partial sum per process, the grouping would still depend on `P`. It solves a different problem, so it can be used together with a fixed order but does not replace it.

The cost that remains is in the communication. A reduction with `MPI_Allreduce` combines one value per process, in an order that the implementation chooses. For a fixed order, each process has to send its chunk values (16 here instead of 1) and every process sums them in the same sequence, for example with an `MPI_Allgather`. I did not measure this part: the processes in my program are emulated in one executable. Libraries for reproducible BLAS, ReproBLAS for example, are built on the same idea. Note also what was and was not made reproducible: in this solver the dot products are the only reductions that depend on the decomposition, but a real code has others (residual norms, `MPI_Allreduce` of integral quantities) and every one of them needs the same treatment, as well as the same `libm` for `sin` and `cos` between machines.

<a name="practice"></a>
## 7. What this means in practice

- **Bitwise differences between runs on different core counts are normal**, for LES, DES, URANS of unsteady separated flows, and any chaotic case. Most MPI implementations and most CFD codes do not guarantee bitwise reproducibility across decompositions. Getting it means writing the order of the reductions into the algorithm (section 6): in my test the sum itself is much faster than the default loop and close to the free one, but every reduction needs more data and every one of them has to be treated.
- **Compare statistics, not snapshots.** For turbulent cases, compare time-averaged fields, spectra and integral quantities with their uncertainty, never instantaneous fields. Two runs that "look different" at the same instant may be in perfect agreement.
- **Estimate the sampling uncertainty.** The spread of the averages here is the error bar of a 40-time-unit average. In a real case, run long enough that the average stops changing, or split the run into blocks and look at the scatter of the block averages.
- **Steady and stable cases should reproduce closely.** For a converged RANS or laminar steady case, results on different core counts should agree to the solver tolerance. If they do not, that is a bug worth investigating (a decomposition-dependent boundary condition, an uninitialized value, a race condition), not chaos.
- **For debugging, fix the decomposition.** When you need bitwise-identical runs to track a problem, keep the number of processes, the decomposition, the compiler, its flags (`-ffast-math`, `-march` and FMA included) and the MPI library the same, or make the reductions order-independent as in section 6.

This closes the loop with the [article on moving data between cores](/projects/data-between-cores/): splitting a simulation across processes changes how fast it runs, and for chaotic flows it also changes which of the many possible flows you get. Both are fine, as long as you know it and compare the right things.

### Reproduce it
All the files are available: [kolmogorov.c](/assets/projects/Reproducibility/kolmogorov.c), [mpi_dot.c](/assets/projects/Reproducibility/mpi_dot.c), [dot_kernel.c](/assets/projects/Reproducibility/dot_kernel.c), [dot_main.c](/assets/projects/Reproducibility/dot_main.c), [partial_sums.c](/assets/projects/Reproducibility/partial_sums.c), [dot_fixed.c](/assets/projects/Reproducibility/dot_fixed.c), [dot_fixed_main.c](/assets/projects/Reproducibility/dot_fixed_main.c), [dot_bench.c](/assets/projects/Reproducibility/dot_bench.c), [compare_builds.py](/assets/projects/Reproducibility/compare_builds.py), [plot_builds.py](/assets/projects/Reproducibility/plot_builds.py), the [Makefile](/assets/projects/Reproducibility/Makefile), [plot_rp.py](/assets/projects/Reproducibility/plot_rp.py) with [svgchart.py](/assets/projects/Reproducibility/svgchart.py), and the data [divergence (turbulent)](/assets/projects/Reproducibility/divergence_nu0.002_F1.csv), [divergence (laminar)](/assets/projects/Reproducibility/divergence_nu0.05_F0.2.csv), [mpi_dot.csv](/assets/projects/Reproducibility/mpi_dot.csv), [builds_divergence.csv](/assets/projects/Reproducibility/builds_divergence.csv), [divergence_fixed_nu0.002_F1.csv](/assets/projects/Reproducibility/divergence_fixed_nu0.002_F1.csv).

```bash
gcc -O3 -march=native kolmogorov.c -o kolmogorov -lm
mkdir -p out
./kolmogorov out 0.002 80 1.0     # turbulent, ~8 min
./kolmogorov out 0.05 40 0.2      # laminar, ~4 min
make compare                      # the dot product, default vs -ffast-math
make partial_sums                 # the 16 partial sums rebuilt by hand
make bits                         # dot_fixed: same bits for every build
make bench                        # cost of the sums: serial, fast-math, fixed, Kahan
make asm                          # regenerates dot_default.s and dot_fast.s
mpicc -O2 mpi_dot.c -o mpi_dot -lm
for p in 1 2 3 4 5 6 7 8; do mpirun --oversubscribe -np $p ./mpi_dot; done
mkdir -p figures && python3 plot_rp.py out figures

# the other builds of the solver and the reproducible version
gcc -O3 -march=native -DFIXED_ORDER -ffp-contract=off kolmogorov.c -o kolmogorov_fixed -lm
SNAP=out/snap_default.bin ./kolmogorov out 0.002 80 1.0
gcc -O3 -march=native -ffast-math kolmogorov.c -o kolmogorov_fast -lm
SNAP=out/snap_fast.bin ./kolmogorov_fast out 0.002 80 1.0
python3 compare_builds.py out/snap_default.bin out/snap_fast.bin
```
