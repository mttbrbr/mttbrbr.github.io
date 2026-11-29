	.file	"dot_kernel.c"
	.text
	.p2align 4
	.globl	dot
	.type	dot, @function
dot:
.LFB0:
	.cfi_startproc
	movq	%rdi, %r8
	movq	%rsi, %r9
	testq	%rdx, %rdx
	je	.L7
	leaq	-1(%rdx), %rax
	vpxor	%xmm0, %xmm0, %xmm0
	cmpq	$14, %rax
	jbe	.L8
	movq	%rdx, %rdi
	movq	%rsi, %rcx
	vmovapd	%ymm0, %ymm3
	movq	%r8, %rax
	shrq	$4, %rdi
	vmovapd	%ymm0, %ymm1
	vmovapd	%ymm0, %ymm2
	movq	%rdi, %rsi
	salq	$7, %rsi
	addq	%r8, %rsi
	.p2align 6
	.p2align 4,,10
	.p2align 3
.L4:
	vmovupd	(%rax), %ymm4
	vmovupd	32(%rax), %ymm5
	subq	$-128, %rax
	subq	$-128, %rcx
	vmovupd	-64(%rax), %ymm6
	vmovupd	-32(%rax), %ymm7
	vfmadd231pd	-128(%rcx), %ymm4, %ymm0
	vfmadd231pd	-96(%rcx), %ymm5, %ymm2
	vfmadd231pd	-64(%rcx), %ymm6, %ymm1
	vfmadd231pd	-32(%rcx), %ymm7, %ymm3
	cmpq	%rsi, %rax
	jne	.L4
	vaddpd	%ymm2, %ymm0, %ymm0
	vaddpd	%ymm3, %ymm1, %ymm1
	movq	%rdi, %rax
	salq	$4, %rax
	vaddpd	%ymm0, %ymm1, %ymm1
	vextractf64x2	$0x1, %ymm1, %xmm0
	vaddpd	%xmm1, %xmm0, %xmm0
	vunpckhpd	%xmm0, %xmm0, %xmm1
	vaddpd	%xmm0, %xmm1, %xmm1
	cmpq	%rax, %rdx
	je	.L31
	vzeroupper
.L3:
	subq	%rax, %rdx
	cmpq	$1, %rdx
	je	.L5
	leaq	0(,%rax,8), %rsi
	movq	%rdx, %rcx
	leaq	(%r8,%rsi), %rdi
	shrq	%rcx
	addq	%r9, %rsi
	vmovupd	(%rdi), %xmm2
	vfmadd231pd	(%rsi), %xmm2, %xmm0
	cmpq	$1, %rcx
	je	.L6
	vmovupd	16(%rsi), %xmm3
	vfmadd231pd	16(%rdi), %xmm3, %xmm0
	cmpq	$2, %rcx
	je	.L6
	vmovupd	32(%rdi), %xmm2
	vfmadd231pd	32(%rsi), %xmm2, %xmm0
	cmpq	$3, %rcx
	je	.L6
	vmovupd	48(%rdi), %xmm3
	vfmadd231pd	48(%rsi), %xmm3, %xmm0
	cmpq	$4, %rcx
	je	.L6
	vmovupd	64(%rdi), %xmm2
	vfmadd231pd	64(%rsi), %xmm2, %xmm0
	cmpq	$5, %rcx
	je	.L6
	vmovupd	80(%rdi), %xmm3
	vfmadd231pd	80(%rsi), %xmm3, %xmm0
	cmpq	$6, %rcx
	je	.L6
	vmovupd	96(%rdi), %xmm2
	vfmadd231pd	96(%rsi), %xmm2, %xmm0
.L6:
	vunpckhpd	%xmm0, %xmm0, %xmm1
	addq	%rcx, %rcx
	vaddpd	%xmm0, %xmm1, %xmm1
	cmpq	%rcx, %rdx
	je	.L1
	addq	%rcx, %rax
.L5:
	vmovsd	(%r8,%rax,8), %xmm3
	vfmadd231sd	(%r9,%rax,8), %xmm3, %xmm1
.L1:
	vmovapd	%xmm1, %xmm0
	ret
	.p2align 4,,10
	.p2align 3
.L7:
	vxorpd	%xmm1, %xmm1, %xmm1
	vmovapd	%xmm1, %xmm0
	ret
.L8:
	xorl	%eax, %eax
	vxorpd	%xmm1, %xmm1, %xmm1
	jmp	.L3
.L31:
	vzeroupper
	jmp	.L1
	.cfi_endproc
.LFE0:
	.size	dot, .-dot
	.ident	"GCC: (GNU) 16.2.1 20261122"
	.section	.note.GNU-stack,"",@progbits
