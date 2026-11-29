CC     ?= gcc
CFLAGS  = -O3 -march=native

# Compiler output of the isolated dot product, strict order vs reordered
asm: dot_kernel.c
	$(CC) $(CFLAGS) -S $< -o dot_default.s
	$(CC) $(CFLAGS) -ffast-math -S $< -o dot_fast.s

# Same data, same call, two builds of the sum: compare the printed bits
compare: dot_main.c dot_kernel.c
	$(CC) -O2 -c dot_main.c -o dot_main.o
	$(CC) $(CFLAGS) -c dot_kernel.c -o k_default.o
	$(CC) $(CFLAGS) -ffast-math -c dot_kernel.c -o k_fast.o
	$(CC) dot_main.o k_default.o -o dot_default -lm
	$(CC) dot_main.o k_fast.o -o dot_fast -lm
	./dot_default; ./dot_fast

partial_sums: partial_sums.c
	$(CC) -O1 -ffp-contract=off $< -o $@ -lm
	./partial_sums

# Cost of the reproducible dot product: serial (default), -ffast-math, Kahan, fixed order
bench: dot_kernel.c dot_fixed.c dot_bench.c
	$(CC) $(CFLAGS) -Ddot=dot_serial -c dot_kernel.c -o b_serial.o
	$(CC) $(CFLAGS) -ffast-math -Ddot=dot_fastmath -c dot_kernel.c -o b_fast.o
	$(CC) $(CFLAGS) -ffp-contract=off -c dot_fixed.c -o b_fixed.o
	$(CC) -O2 -c dot_bench.c -o b_bench.o
	$(CC) b_bench.o b_serial.o b_fast.o b_fixed.o -o dot_bench -lm
	./dot_bench 4096 100000       # 64 KB: stays in cache
	./dot_bench 8000000 30        # 128 MB: memory-bound

# dot_fixed gives the same bits for every compiler, ISA and optimization level,
# as long as the compiler is not allowed to fuse multiply and add (FMA)
bits: dot_fixed.c dot_fixed_main.c
	$(CC) -O2 -c dot_fixed_main.c -o f_main.o
	@for fl in "-O0" "-O2" "-O3 -march=x86-64" "-O3 -march=native -ffp-contract=off" \
	           "-O3 -march=native -ffast-math -ffp-contract=off" \
	           "-O3 -march=native" "-O3 -march=native -ffast-math"; do \
	  $(CC) $$fl -c dot_fixed.c -o f_k.o && $(CC) f_main.o f_k.o -o f_t -lm && printf "%-52s" "$$fl" && ./f_t; done
	@if command -v clang >/dev/null; then \
	  clang -O3 -march=native -ffp-contract=off -c dot_fixed.c -o f_k.o && $(CC) f_main.o f_k.o -o f_t -lm && \
	  printf "%-52s" "clang -O3 -march=native -ffp-contract=off" && ./f_t; fi

clean: ; rm -f *.o dot_default dot_fast partial_sums dot_bench f_t
.PHONY: asm compare partial_sums bench bits clean
