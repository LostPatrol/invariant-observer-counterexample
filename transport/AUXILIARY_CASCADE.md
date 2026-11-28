# Fixed-gain velocity and gravity updates under irregular sampling

This note studies the fixed-gain auxiliary cascade in the Wang–Tayebi preprint. The sampled model, gain rule, and exact switching witness are given below.

## 1. Exact common-quadratic condition for the fixed-gain cascade

Consider equation (19) and the gain condition (26) in the public Wang–Tayebi CDC preprint. In its invariant frame each spatial component of the velocity and gravity errors flows via $\dot e_v=e_g,\ \dot e_g=0$. The fixed jump is $e_v^+=(1-k_v)e_v^-,\ e_g^+=e_g^--k_g e_v^-$. Scale the gravity coordinate by $1/k_g$ and use the error immediately before each packet. Over the next gap $h$ the jump and flow compose to

$$
B(x)=
\begin{pmatrix}1-k_v-x & x\\ -1 & 1\end{pmatrix},
\qquad x=k_g h.
\tag{A1}
$$

The magnetic auxiliary error has the independent multiplier $1-k_r$. Restricting a full quadratic form to any invariant velocity/gravity coordinate pair proves necessity of a common form for (A1). Conversely, the repeated form on the three pairs and an independent Euclidean form on the magnetic errors suffice whenever $0<k_r<2$. [Wang–Tayebi, Section IV-B and Appendix D](https://arxiv.org/pdf/2109.10872#page=5)

**Proposition.** Put $k=k_v$, $s=2(2-k)$, $x=k_g T_m$ and $y=k_g T_M$. For $0<T_m\le T_M$ and $k_g>0$, the strict common quadratic condition for (A1) holds precisely when

$$
0<k<2,\qquad 0<x\le y<s,\qquad
\sqrt{y(s-x)}-\sqrt{x(s-y)}<2k .
\tag{A2}
$$

The first two conditions follow from the second-order Jury inequalities for (A1) and also suffice for each frozen matrix to be Schur. For fixed $P\succ0$, the norm induced by $P$ is convex in $B$. Contraction at the two endpoints is therefore equivalent to contraction over the interval. When $x=y$ the last inequality holds and the usual discrete Lyapunov equation gives $P$.

For distinct endpoints, the Cayley maps $C(t)=(B(t)-I)(B(t)+I)^{-1}$ are Hurwitz. The identity $C=I-2(B+I)^{-1}$ makes the rank of their difference one. Also,

$$
C(t)^\top P+P C(t)
  =2(B(t)+I)^{-\top}(B(t)^\top P B(t)-P)(B(t)+I)^{-1}.
$$

The rank-one common quadratic Lyapunov theorem thus reduces the test to whether $C(x)C(y)$ has a negative real eigenvalue. Multiplying by positive denominators, the endpoint matrices become

$$
\widetilde C(t)=\begin{pmatrix}-2k-t&2t\\-2&t\end{pmatrix},\qquad
\det\widetilde C(t)=t(s-t)>0.
$$

For their product, the trace is $4k^2-s(x+y)+2xy$ and the determinant is $xy(s-x)(s-y)$. A real two-by-two matrix with positive determinant has no negative real eigenvalue precisely when its trace plus twice the square root of its determinant is positive. Here this sum is

$$
4k^2-\big(\sqrt{y(s-x)}-\sqrt{x(s-y)}\big)^2 .
$$

This proves (A2). In particular, strict common quadratic contraction can fail even when all the fixed-interval maps are Schur. Condition (A2) is an exact test for the common-quadratic premise. Schedules outside this test can require other stability analysis. [King–Nathanson proof of the Shorten–Narendra theorem](https://arxiv.org/abs/math/0403467)

### A rational switching counterexample within (26)

Take $k_v=1/20,\ k_g=1/4,\ k_r=1/2,\ T_m=1/200$ s and $T_M=1/10$ s. Then $k_gT_M=1/40<1-\sqrt{19/20}$ because $(39/40)^2>19/20$. All the printed inequalities (26) hold. Both endpoint matrices and all intermediate matrices are Schur. Form one period from 31 short and 11 long gaps, and denote its product by $M=B(k_gT_M)^{11}B(k_gT_m)^{31}$. Exact rational multiplication gives

$$
\operatorname{tr}M<-8/5,\qquad 0<\det M<3/25,\qquad
\det(-I-M)=1+\operatorname{tr}M+\det M<-12/25 .
$$

Thus $M$ has a real multiplier below $-1$. Approximations from the verified rational coefficients give $-1.533516053$. The spectral inequality persists under small perturbations of gains and sample gaps. The auxiliary equations are independent of the initial physical motion in the nominal model. For a direct realization, use stationary true attitude and velocity, healthy gravity and magnetic measurements, and an initial velocity and gravity error along the inertial vertical. The attitude innovation then vanishes while the auxiliary errors can grow. The example disproves the sufficient claim of Proposition 2 in the checked preprint and violates its claimed auxiliary convergence guarantee for those gains. The conditional Theorem 2 with an actual common quadratic certificate retains its stated premise. Equation (A2) supplies an exact replacement of the sufficient gain rule for that premise. [Preprint and Appendix D](https://arxiv.org/pdf/2109.10872#page=8) · [Rational verification](verify_irregular_sampling.py)
