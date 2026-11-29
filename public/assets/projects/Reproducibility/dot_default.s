	.file	"dot_kernel.c"
	.text
	.p2align 4
	.globl	dot
	.type	dot, @function
dot:
.LFB0:
	.cfi_startproc
	movq	%rdx, %rcx
	testq	%rdx, %rdx
	je	.L6
	leaq	-1(%rdx), %rax
	cmpq	$2, %rax
	jbe	.L7
	movq	%rdx, %r8
	xorl	%eax, %eax
	vxorpd	%xmm0, %xmm0, %xmm0
	shrq	$2, %r8
	movq	%r8, %rdx
	salq	$5, %rdx
	.p2align 6
	.p2align 4,,10
	.p2align 3
.L4:
	vmovupd	(%rsi,%rax), %ymm1
	vmulpd	(%rdi,%rax), %ymm1, %ymm1
	addq	$32, %rax
	vaddsd	%xmm1, %xmm0, %xmm0
	vunpckhpd	%xmm1, %xmm1, %xmm2
	vaddsd	%xmm2, %xmm0, %xmm0
	vextractf64x2	$1, %ymm1, %xmm2
	valignq	$3, %ymm1, %ymm1, %ymm1
	vaddsd	%xmm2, %xmm0, %xmm0
	vaddsd	%xmm1, %xmm0, %xmm0
	cmpq	%rax, %rdx
	jne	.L4
	leaq	0(,%r8,4), %rax
	cmpq	%rax, %rcx
	je	.L14
	vzeroupper
.L3:
	subq	%rax, %rcx
	cmpq	$1, %rcx
	je	.L5
	vmovupd	(%rsi,%rax,8), %xmm1
	movq	%rcx, %rdx
	andq	$-2, %rdx
	andl	$1, %ecx
	vmulpd	(%rdi,%rax,8), %xmm1, %xmm1
	vaddsd	%xmm1, %xmm0, %xmm0
	vunpckhpd	%xmm1, %xmm1, %xmm1
	vaddsd	%xmm0, %xmm1, %xmm0
	je	.L1
	addq	%rdx, %rax
.L5:
	vmovsd	(%rdi,%rax,8), %xmm4
	vfmadd231sd	(%rsi,%rax,8), %xmm4, %xmm0
	ret
	.p2align 4,,10
	.p2align 3
.L6:
	vxorpd	%xmm0, %xmm0, %xmm0
.L1:
	ret
	.p2align 4,,10
	.p2align 3
.L14:
	vzeroupper
	ret
.L7:
	xorl	%eax, %eax
	vxorpd	%xmm0, %xmm0, %xmm0
	jmp	.L3
	.cfi_endproc
.LFE0:
	.size	dot, .-dot
	.ident	"GCC: (GNU) 16.2.1 20261122"
	.section	.note.GNU-stack,"",@progbits
