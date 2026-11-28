# Rotating error orbits of the nominal invariant observer

Research proof notes, 2026-11-28. The original velocity-aided observer can have an attracting periodic error orbit with exact sensors and a nonvertical magnetic reference. The analysis classifies its rigid rotations in the zero-heading-gain limit, identifies a fold of periodic orbits, and follows the fold under the nominal magnetic correction. A second family proves sharpness of complete transport matching within a two-parameter interpolation. The matched velocity transport in [THEORY.md](THEORY.md) gives almost-global convergence at the same gains and preserves the linearization at the correct state.

## Error model

Use the physical error state $(Q,E)\in SO(3)\times\mathbb R^3$ of [the original certificate](../MATHEMATICS.md). Set $n=Qe_3=(p,z)$, $E=(e,Z)$, $J=\begin{bmatrix}0&-1\\1&0\end{bmatrix}$, $K=K^\top\succ0$, $d>0$ and $N=\operatorname{diag}(D,d)$. For a unit magnetic reference $B=(B_h,B_z)$, the original observer has

$$
\dot Q=[\Omega]_\times Q,\qquad
\dot E=\Omega\times E+e_3-Qe_3-NE,\qquad
\Omega=[JKe;c],\qquad c=-\lambda(JB_h)^\top(QB)_h .
\tag{1}
$$

For the published diagonal design, $K=\operatorname{diag}(k_1,k_2)$, $D=\operatorname{diag}(h_1,h_2)$, $k_1=2gM_{21}$ and $k_2=2gM_{12}$. The gain $\lambda$ here is twice the coefficient used in the original quaternion equation. The original local exponential convergence result applies at every positive diagonal choice and every $B_h\ne0$ with $\lambda>0$. Indeed the linearization at $(I,0)$ has the two tilt polynomials $s^2+h_i s+k_i$ and the scalars $-d,-\lambda\|B_h\|^2$. This is Theorem 6 of the paper, followed by the almost-global conjecture examined here. [Journal version, p. 2524, eq. (31)](https://cas.minesparis.psl.eu/~rouchon/publications/PR2008/IeeeTacInvariantObs.pdf) · [ArXiv v3, eq. (30)](https://arxiv.org/pdf/math/0612193v3#page=28)

Let $\tau\in[0,1]$ denote the fraction of the original horizontal velocity transport retained. The original observer has $\tau=1$. Removing a fraction $1-\tau$ of $[JKe;0]\times E$ in the velocity equation gives

$$
\dot p=zKe+cJp,\quad \dot z=-p^\top Ke,\quad
\dot e=(\tau ZK-D)e-p+cJe,\quad
\dot Z=1-z-dZ-\tau e^\top Ke .
\tag{2}
$$

At $\lambda=0$ this is an autonomous five-dimensional system on $S^2\times\mathbb R^3$. The projection $(Q,E)\mapsto(Qe_3,E)$ has a circle fiber in the full state. A **rigid rotation** means a full orbit with constant $(n,E)$ and nonzero angular rate. Every nonpolar equilibrium of (2) at $\lambda=0$ gives such an orbit. At a nonpolar equilibrium $e\ne0$ and $zKe=0$, hence $z=0$, $\|p\|=1$, and $Ke=qJp$ for a nonzero real $q$. The angular velocity in (1) is $-q(p,0)$, and the orbit is the full circle fiber with period $2\pi/|q|$ on $SO(3)$. The spectrum of its transverse return map is $e^{T\sigma(A)}$, where $A$ is the reduced Jacobian and $T=2\pi/|q|$. To see this, choose a local section transverse to the fiber and use $(n,E)$ as coordinates. At the reduced equilibrium the return-time derivative multiplies the zero reduced vector field. The section derivative is therefore $e^{TA}$.

When $\operatorname{Sym}D\succ0$, the physical velocity error is bounded for all forward time. The two velocity-transport terms are skew, and $\tfrac12 (\|E\|^2)'=E^\top(e_3-n)-E^\top NE$. With $\mu=\min\{d,\lambda_{\min}(\operatorname{Sym}D)\}$ one obtains $\|E(t)\|\le e^{-\mu t}\|E(0)\|+2(1-e^{-\mu t})/\mu$. All positive diagonal choices satisfy this condition.

## Scalar characterization for general horizontal gains

Suppose $\operatorname{Sym}(KD)\succ0$, equivalently $\operatorname{Sym}L\succ0$ for $L=DK^{-1}$. For $a=(\cos\theta,\sin\theta)$ define

$$
r(\theta)=a^\top La,\qquad m(\theta)=(Ja)^\top La,\qquad
\nu(\theta)=a^\top K^{-1}a.
$$

For $\tau>0$, the nonpolar equilibria of (2) with $\lambda=0$ correspond exactly to the roots of

$$
G_\tau(\theta)=\left(1-\frac d\tau r(\theta)\right)m(\theta)^2-\tau\nu(\theta)=0.
\tag{3}
$$

Each root has $m\ne0$ and gives $Z=r/\tau$, $Ke=a/|m|$, $p=-mJa/|m|$, and period $2\pi|m|$. Angles $\theta$ and $\theta+\pi$ give distinct antipodal equators. For the proof, write $Ke=\rho a$, $\rho>0$. Then $p=(\tau ZI-L)\rho a$ and $p^\top a=0$. The two components of the horizontal equation determine $\tau Z=r(\theta)$ and $\rho=1/|m(\theta)|$, and the vertical equation gives (3). Conversely those substitutions satisfy every equation in (2). In local coordinates $(\varphi,z,\rho,\theta,Z)$ with $p=\sqrt{1-z^2}(\cos\varphi,\sin\varphi)$, the first four equilibrium equations can be eliminated smoothly at each such root. The derivatives of $\dot\varphi$ in $z$ and of $\dot z$ in $\varphi$ are $q$ and $-q$. The two projected horizontal equations then have nonzero pivots $\tau\rho$ in $Z$ and $-m$ in $\rho$, after multiplying by $K^{-1}$ if the vector field is written in the coordinates of $Ke$. The scalar remaining is $G_\tau/m^2$.

Set $r_0=\lambda_{\min}(\operatorname{Sym}L)>0$. If $\tau\le d r_0$, rigid rotations are excluded at $\lambda=0$. This follows from (3) for $\tau>0$. At $\tau=0$, $p=-LKe$ contradicts $p^\top Ke=0$ for nonzero $e$.

For nonscalar $\operatorname{Sym}L$ there are at most six roots modulo $\pi$, hence at most twelve equatorial rigid rotations. In fact $r=\bar r+b\cos(2\theta-\eta)$ with $b>0$ and $m=a_0-b\sin(2\theta-\eta)$, where $a_0J$ is the skew part of $L$. The frequency-three coefficient of $G_\tau$ in $2\theta-\eta$ is $db^3/(4\tau)$ from $-db^3\cos(2\theta-\eta)\sin^2(2\theta-\eta)/\tau$. The trigonometric polynomial has degree three and is nonzero. Multiplying by the third power of $e^{i(2\theta-\eta)}$ converts it to an ordinary polynomial of degree six. If $\operatorname{Sym}L$ is scalar, $r,m$ are constant and only $\nu$ can vary, giving at most two roots modulo $\pi$ for anisotropic $K$. For isotropic $K$ both sides of (3) are constant, so there are either no roots or a circle of roots at the equality. The nonsymmetric matrix extension is a statement about (2). The positive diagonal gains below already produce failure in the published observer.

## A sharp diagonal threshold at zero heading gain

Set $r_i=h_i/k_i$. If $r_1=r_2$, (3) has no roots. Up to relabeling the axes assume $r_1>r_2$ and put $\Delta=r_1-r_2$. Write $W=\tau Z$, $u=r_1-W$ and $v=W-r_2$. The two components of $(WK-D)e=p$ require $p_1=q u p_2$, $p_2=q v p_1$. Both are nonzero, and $q^2uv=1$. Thus $W\in(r_2,r_1)$ and

$$
q=\pm\frac1{\sqrt{uv}},\quad p_1=\pm\sqrt{\frac u\Delta},\quad
p_2=qvp_1,\quad e=qK^{-1}Jp,\quad
\Xi(W)=e^\top Ke=\frac1\Delta\left(\frac1{k_1u}+\frac1{k_2v}\right).
$$

Each vertical level is therefore a root of

$$
F_\tau(W;d)=1-\frac d\tau W-\tau\Xi(W)=0,
\tag{4}
$$

and gives exactly four distinct rotations. Their reduced spectra coincide at $\lambda=0$ because simultaneous sign reflections in each horizontal component of $p,e$ conjugate (2).

The function in (4) tends to $-\infty$ at both ends and is strictly concave, since $\Xi''=(2/\Delta)(1/(k_1u^3)+1/(k_2v^3))>0$. Its maximum decreases strictly with $d$ because $W>r_2>0$, and

$$
\min_{r_2<W<r_1}\Xi(W)=\frac{(k_1^{-1/2}+k_2^{-1/2})^2}{\Delta^2} .
$$

The minimum follows from Cauchy–Schwarz, with $u:v=k_1^{-1/2}:k_2^{-1/2}$. Consequently no positive $d$ admits a rigid rotation if $\Delta\le\sqrt\tau\,(k_1^{-1/2}+k_2^{-1/2})$. If the strict reverse inequality holds, define

$$
d_0(\tau)=\tau\max_{r_2<W<r_1}\frac{1-\tau\Xi(W)}{W}\in(0,\tau/r_2).
$$

There are two vertical levels for $0<d<d_0(\tau)$, one tangency for $d=d_0(\tau)$ and none for $d>d_0(\tau)$. These counts classify the rigid rotations. Other recurrent dynamics would require separate analysis.

### Exact spectral test along the transport interpolation

At an equatorial solution use coordinates $(\varphi,z,e,W)$ with $\tau>0$. The normal Jacobian is

$$
A=\begin{bmatrix}
0&q&0&0\\
-q&0&-p^\top K&0\\
-Jp&0&\operatorname{diag}(-k_1u,k_2v)&qJp\\
0&-\tau&-2\tau^2q(Jp)^\top&-d
\end{bmatrix}.
$$

Its characteristic polynomial is

$$
\begin{split}
P_\tau(s)={}&(s^2+q^2)\left[(s+d)(s+k_1u)(s-k_2v)
                   +2\tau^2q^2\left(s+\frac{k_1u^2-k_2v^2}{\Delta}\right)\right]\\
 &\quad -\bigl((1+\tau)s+d\bigr)\left[k_1k_2+\frac{k_2-k_1}{\Delta}s\right] .
\end{split}
\tag{5}
$$

For example, regard $\varepsilon$ as the two-component velocity perturbation in the eigenvalue equations, and eliminate it via $\varepsilon=(sI-\operatorname{diag}(-k_1u,k_2v))^{-1} Jp(q\delta W-\delta\varphi)$. Eliminate $\delta z=s\delta\varphi/q$ from the first row. Expanding the remaining $2\times2$ determinant and using $qp_1p_2=1/\Delta$ gives (5). The identity holds at the isolated values of $s$ excluded in the elimination since both sides are polynomials. The five leading Hurwitz determinants of (5) provide a necessary and sufficient test for strict transverse exponential attraction. In particular,

$$
P_\tau(0)=2\tau k_1k_2\, \partial_W F_\tau(W;d) .
\tag{6}
$$

The upper $W$ branch has $\partial_W F_\tau<0$, hence a positive real normal eigenvalue by (6) and the monic leading coefficient. The lower branch has $\partial_W F_\tau>0$, with its full stability determined by (5). At the tangency $\partial_W F_\tau=0$, one zero normal eigenvalue is present. Whenever the remaining quartic $P_\tau(s)/s$ is Hurwitz, the zero eigenvalue is simple and the lower branch near the tangency is attracting. The upper branch near it has exactly one unstable normal eigenvalue.

### Closed-form stable folds and the role of full cancellation

For isotropic stiffness $K=kI$, rescale time by $\sqrt{k}$ and multiply $e,Z$ by $\sqrt{k}$ to obtain $K=I$. The damping coefficients and heading gain in these coordinates are their original values divided by $\sqrt{k}$. In the normalized coordinates, parameterize a fold by $t=|p_2/p_1|$, $X=q^2$ and $y=\tau X$. Then $u=1/(\sqrt X t)$, $v=t/\sqrt X$. With $S=u-v$, the equations $F_\tau=\partial_WF_\tau=0$ give $d=\tau^2 S X^2$ and $W=\tau(1-\tau X)/d$. Positive $d$ requires $0<t<1$, and positive damping on the second axis requires $W>v$, or $y<1/(2-t^2)$. The first-axis damping is positive automatically.

In this parameterization the complementary quartic at a physically admissible fold is Hurwitz exactly when

$$
\sqrt{\frac{2+\tau}{t^{-2}+t^2}} < y < \frac{1}{2-t^2},\qquad 0<t<1 .
$$

For the spectral calculation set $R=\tau^2$, $L=R X^2$, and $Y=R S^2 X^2$. The four coefficients of the monic quartic following the leading term are

$$
a_1=S(1+L),\quad a_2=Y+(1+2R)X-X^{-1},\quad a_3=SX(1+L+R),\quad
a_4=YX+2L-2-\tau .
$$

The second and third leading Hurwitz determinants are

$$
\begin{split}
H_2/S &= (1+L)Y + (2L^2-1)/X,\\
H_3/S^2 &= XR(1+L)Y + (2R+\tau)L^2+(1+2\tau)L+(1+\tau-R).
\end{split}
$$

$H_3$ is positive for $0<\tau\le1$. When $a_4>0$, substituting $Y>(2+\tau-2L)/X$ yields $H_2/S>(1+\tau+\tau L)/X$. The first determinant $a_1$ is positive and the last is $a_4H_3$, so $a_4>0$ is necessary and sufficient. Since $a_4=y^2(t^{-2}+t^2)-2-\tau$, this gives the claimed formula.

For every $0<\tau\le1$, the explicit range $0<t<1/4$ and $7/16<y<1/2$ is inside the stable-fold region. Its lower margin follows from $48/257<49/256$, and its upper margin from $2-t^2<2$. For example, $t=1/6$, $y=4/9$ gives a closed-form fold family

$$
(h_1,h_2,d)=\sqrt\tau\left(\frac{261}{28},\frac{1}{14},\frac{140}{81}\right).
$$

The continuation argument below gives nominal attracting periodic orbits for gains near these folds with small positive normalized heading gain. Thus every nonzero retained fraction admits failure with unrestricted tuning, even for $K=kI$. For any prescribed physical heading gain $\lambda>0$, choosing $k$ sufficiently large makes $\lambda/\sqrt{k}$ lie in the normalized continuation range, with the damping coefficients scaled by $\sqrt{k}$. At $\tau=0$ and isotropic $K$ the shared-transport theorem gives nominal almost-global convergence for every positive diagonal damping and every positive heading gain with $B_h\ne0$. This yields a sharp statement about a gain-uniform guarantee along this interpolation. For fixed gains the sufficient condition $\tau\le d\min_i h_i/k_i$ can exclude rigid rotations before full cancellation in the zero-heading-gain limit.

## Periodic-orbit fold with an ideal magnetic field

For the published observer write $P=P_1$ and $F=F_1$. Consider any diagonal tangency with $P(s)/s$ Hurwitz. Let $T_A$ be the leading $4\times4$ block of $A$ and let $r_A$ be the first four components of its last row. Eliminating the two horizontal velocity variables at eigenvalue zero gives $\det T_A=-2k_1k_2\ne0$. Indeed $p^\top K\operatorname{diag}(-k_1u,k_2v)^{-1}Jp=q$, leaving the upper system with off-diagonal entries $q,-2q$. The scalar $F$ in (4) is exactly the last equilibrium equation after solving the first four for fixed $Z$. Thus if $x_*(Z)$ is that solution branch in the five-dimensional chart, $w=x_*'(Z_*)$ spans the right kernel of $A$. A left null vector is $\ell^\top=(-r_A T_A^{-1},1)$. For the zero-heading reduced vector field $f$ at the folded equilibrium, differentiation along this branch and multiplication by $\ell^\top$ gives

$$
\ell^\top f_d=F_d=-Z_*<0,\qquad
\ell^\top f_{xx}[w,w]=F_{ZZ}<0 .
\tag{7}
$$

For any fixed unit $B$, choose a phase section of the fiber at the rigid spin. The transversality and smooth return time persist for nearby gains. The return map has one simple multiplier $+1$ and four multipliers within the unit circle at the fold. The parameter derivative and the second state derivative in the neutral direction, projected by $\ell$, are $T$ times the quantities in (7). To verify the factors, integrate the corresponding first and second variational equations of the reduced flow. At the reference point, $\ell^\top A=0$ and $Aw=0$. The terms from derivatives of the return time vanish after projection, since the base trajectory is stationary in the reduced coordinates and the first variation along $w$ is constant. After elimination of the four transverse fixed-point equations, the remaining scalar displacement $g$ has $g_d\ne0$ and $g_{ss}\ne0$ in its neutral coordinate $s$. Applying the implicit function theorem to $g=g_s=0$ continues the fold to $d=d_*(\lambda,B)$. Near it, the side of smaller $d$ contains one attracting orbit and one with a single unstable transverse multiplier. The local pair is absent on the side of larger $d$. [Standard map fold theorem](https://www.scholarpedia.org/article/Saddle-node_bifurcation_for_maps)

The argument also applies at a tangency of the interpolated diagonal model with $P_\tau(s)/s$ Hurwitz. There the scalar last equation is $\tau F_\tau$ in the $W$ coordinate. For general horizontal gains in (3), the corresponding hypotheses are $G_\tau=\partial_\theta G_\tau=0$, $\partial_{\theta\theta}G_\tau\ne0$, and a simple zero eigenvalue with four strictly stable normal eigenvalues. The elimination in (3) again gives a nonzero quadratic coefficient and a nonzero $d$ derivative, since $\partial_d G_\tau=-r m^2/\tau$ at the root.

At a fixed $d$ sufficiently close to and below $d_0(1)$, the four attracting rotations at $\lambda=0$ persist for all sufficiently small $\lambda>0$. The allowable interval can be chosen uniformly over unit $B$, since the magnetic perturbation and its derivatives are uniformly small on the neighborhoods of the compact orbits. For every $B_h\ne0$ the upright equilibrium is also locally exponentially stable. The attracting periodic orbits have open basins, so they give positive-measure failure of convergence on the physical error space. The argument also permits sufficiently small perturbations of $K,D,d$ in the compatible matrix class, since the cycles away from their folds are hyperbolic.

### First-order displacement of the fold

At the base rotation, in the coordinates of $A$, variation of the yaw rate adds the direction $b_c=(1,0,Je,0)^\top$ in the reduced flow. Let $Q_0(t)$ describe the rigid spin and keep $B$ fixed. Its time average satisfies $\overline{Q_0B}=B_z(p,0)$ because rotation about $n=(p,0)$ averages the component orthogonal to $n$ to zero. Differentiate the periodic solution on the continued fold. The reduction of the base trajectory is constant, so differentiating its period contributes zero to the reduced endpoint condition. Multiplication by $\ell^\top$ and integration over one base period eliminate $A$. Dividing by the period yields $0=-Z_*\partial_\lambda d_* +\ell^\top b_c\,\overline{\partial_\lambda c}$. Consequently

$$
\partial_\lambda d_*(0,B)=-\frac{\ell^\top b_c}{Z_*}\,B_z(JB_h)^\top p.
\tag{8}
$$

This describes the dependence on inclination and horizontal field orientation. If $\ell^\top b_c B_z\ne0$, the four folds can split at first order. In fact a reflection $H=\operatorname{diag}(\pm1,\pm1)$ maps $p$ to $Hp$ and changes the sign of $\ell^\top b_c$ by $\det H$, because the yaw vector field changes sign under an improper horizontal reflection. The four slopes are distinct when both components of $B_h$ are nonzero and $|(JB_h)_1p_1|\ne|(JB_h)_2p_2|$.

### Phase coordinates for the magnetic return map

When $B_h\ne0$, a phase chart about an equatorial rotation uses $a=(\cos\varphi,\sin\varphi,0)$, $b=e_3\times a$, $f=n\times b$ and

$$
QB=B_z n+\|B_h\|\bigl(\cos\psi\,b+\sin\psi\,f\bigr).
$$

Both $QB$ and $n$ follow $\dot v=\Omega\times v$. Since $\dot b^\top f=z\dot\varphi$, the phase equation is $\dot\psi=\Omega^\top n-z\dot\varphi=-(Jp)^\top Ke/(1-z^2)$. Its speed is nonzero near the rigid spin and independent of the yaw rate. A section return map can therefore be evaluated by integrating (2) divided by the speed of the increasing phase over a $2\pi$ interval. Right multiplication by a half-turn about $e_3$ changes the sign of the horizontal reference component seen by the attitude error. In particular the system with a horizontal field is conjugate under this map as $\lambda$ changes sign, so its local fold parameter is an even function of $\lambda$. The numerical phase return-map check below reaches the oblique-field derivative independently of the variational calculation.

## Exact witnesses

Choose $K=I$, $p=(6,1)/\sqrt{37}$, $q=2/3$, $u=9$ and $v=1/4$. For the fold take

$$
Z_*={9}/{28},\quad D=\operatorname{diag}({261}/{28},{1}/{14}),\qquad d_0={140}/{81} .
$$

Then $F=F_Z=0$, $F_{ZZ}=-10088/729$, and the quartic at the fold is

$$
P(s)/s=s^4+\frac{3395}{324}s^3+\frac{4603}{324}s^2+\frac{6230}{729}s+\frac{3001}{729}.
$$

All four leading Hurwitz determinants are positive by exact rational arithmetic. In the coordinates $(\delta\varphi,\delta z,\delta e_1/p_1,\delta e_2/p_2,\delta Z)$, $b_c=(1,0,-q,-q,0)^\top$. Solving the upper four equations for $T_A^{-1}(b_c)_{1:4}$ gives $(0,1/q,q/u,-q/v)^\top$, so $\ell^\top b_c/Z_*=686/243$. For the magnetic field $B=(3/5,0,-4/5)$ of the earlier certificate, (8) gives $\partial_\lambda d_* = 2744/(2025\sqrt{37})$ on the stated orientation. The centered differences in the phase return map converge quadratically to this value. Richardson extrapolation differs by $4.34\times10^{-10}$ in the diagnostic run. All the gains in the perturbed example with $\lambda>0$ are positive and fit the original published structure. The equality of the horizontal stiffness gains shows that different velocity damping alone can produce the fold. [Phase shooting check](check_nominal_fold_shooting.py)

### An exact orbit at a specified positive heading gain

Keep $p,q,u,v$ above and choose $Z=3/8$, $D=\operatorname{diag}(75/8,1/8)$, $d=40/27$. Choose the unit horizontal reference with $JB_h=p$ and $B_z=0$. On the full fiber, $n^\top QB=e_3^\top B=0$, so $c=0$ at every phase. The period is exactly $3\pi$ for every $\lambda$. With $x=(\delta\varphi,\delta z,\delta e_1/p_1,\delta e_2/p_2,\delta Z)$, the transverse linearization is

$$
\dot x=\bigl(A+\lambda b_c w(t)^\top C\bigr)x ,\qquad Cx=(\delta\varphi,\delta z),\quad \|w(t)\|=1 .
$$

In this expression $A$ is taken in the stated scaled coordinates. Differentiating $n^\top QB=0$ gives $\delta c=\lambda (QB)_*^\top\delta n$ since $JB_h=p_*$ and $\delta n$ is the combination of $Jp_*$ and $e_3$ with coefficients $Cx$. These form an orthonormal basis for the plane of $(QB)_*$, giving the unit vector $w(t)$. The reduced variational equation is independent of tangent phase perturbations since $c$ vanishes all along the fiber. The same bound applies to the antipodal rotation using $JB_h=-p_*$.

The exact arithmetic verifier gives a rational symmetric $S\succ I/2500$ such that

$$
-A^\top S-SA-C^\top C-\tfrac1{25} S b_c b_c^\top S \succ I/1500 .
$$

For every $0<\lambda\le1/5$, Young's inequality gives $\frac{d}{dt}(x^\top Sx)\le-\|x\|^2/1500$. The nontrivial return multipliers therefore lie strictly inside the unit circle. This is a positive-gain analytic example with an exact period and an open basin. Hyperbolicity gives an open neighborhood in gains and in magnetic direction at each such point, including nearby fields with nonzero vertical component. The particular gains of the original outward-rounding certificate remain a separately verified case. [Exact verifier](verify_nominal_rotating_waves.py) · [Original interval proof](../MATHEMATICS.md)

## Sharpness of both transport corrections for the nominal observer

Extend (2) by replacing $cJe$ in the velocity equation by $cT_\sigma e$, where $T_\sigma=(1-\sigma)K^{-1/2}JK^{1/2}+\sigma J$ and $0\le\sigma\le1$. The fraction $\tau$ controls residual horizontal transport and $\sigma$ controls residual yaw mismatch. For this two-parameter family, nominal almost-global convergence for every positive diagonal tuning and every nonvertical ideal magnetic reference holds if and only if $(\tau,\sigma)=(0,0)$.

At $(0,0)$ the result follows from the strict shared-transport Lyapunov function of [THEORY.md](THEORY.md). When $\tau>0$, take $K=kI$ so that $T_\sigma=J$ for every $\sigma$. The preceding stable-fold and continuation results give failure. It remains to construct nominal failure at $\tau=0$ for every $\sigma>0$.

### A tilted rotation in the near-vertical-field limit

When $\tau=0$, set $K=\operatorname{diag}(1,36)$, $D=\operatorname{diag}(5\sigma/9,30\sigma)$, and $d=1$. For the moment use $c=\ell^\top p$ with $\ell=(-3/5,-24/5)^\top$. This law will arise as a smooth limit of exact reference measurements. A reduced equilibrium is

$$
p=(2/3,1/3)^\top,\qquad z=2/3,\qquad e=(-1,1/18)^\top,\qquad Z=1/3 .
$$

Here $Ke=3Jp$, $c=-2$, and $\Omega=-3n$. The full circle fiber is a rigid periodic orbit of period $2\pi/3$. The matrix in the velocity transport is

$$
T_\sigma=\begin{bmatrix}0&-(6-5\sigma)\\(1+5\sigma)/6&0\end{bmatrix} .
$$

Since $z>0$, use $z=\sqrt{1-\|p\|^2}$ in the local chart $(p,e)$. The Jacobian in these four coordinates is

$$
A_\sigma=\begin{bmatrix}
cJ-(Ke)p^\top/z+(Jp)\ell^\top& zK\\
-I+(T_\sigma e)\ell^\top& -D+cT_\sigma
\end{bmatrix} .
$$

The $Z$ coordinate adds a stable eigenvalue $-1$ without feeding back. The four coefficients of the monic polynomial of $A_\sigma$ are

$$
\begin{split}
a_1&=3+275\sigma/9,\qquad a_2=(201+112\sigma)/9,\\
a_3&=46/3+5206\sigma/9-100\sigma^2,\qquad
a_4=(20/3)\sigma(43-20\sigma).
\end{split}
$$

The middle two leading Hurwitz determinants are

$$
\begin{split}
H_2&=155/3+(3815/27)\sigma+(38900/81)\sigma^2,\\
H_3&=7130/9+(2387300/81)\sigma+(7915390/243)\sigma^2\\
   &\qquad +(14920400/729)\sigma^3+(18580000/243)\sigma^4 .
\end{split}
$$

Hence $a_1,H_2,H_3,a_4H_3$ are positive for every $0<\sigma\le1$. There is a hyperbolic attracting orbit for each of these values. The rational identities can also be checked by evaluation at five distinct values of $\sigma$ because only the lower two rows of the Jacobian depend on $\sigma$ and the stated Hurwitz polynomials have degree at most four.

### Restore the exact ideal reference

Take $b=J\ell/\|\ell\|=(8,-1)^\top/\sqrt{65}$, $B_\varepsilon=(\varepsilon b,\sqrt{1-\varepsilon^2})$, and $\lambda_\varepsilon=\|\ell\|/\varepsilon$ for $0<\varepsilon<1$. The exact magnetometer law is now

$$
c_\varepsilon(Q)=\ell^\top\left(\sqrt{1-\varepsilon^2}\,p + \varepsilon(Q[b;0])_h\right) .
$$

This is analytic through $\varepsilon=0$ as a function of the error state and parameter. It tends in $C^1$ to the law of the tilted rigid rotation. For each fixed $\sigma>0$ the hyperbolic attracting orbit persists for all sufficiently small positive $\varepsilon$. The correct state is also locally exponentially stable, since the tilt polynomials are unchanged and its yaw eigenvalue is $-\lambda_\varepsilon\varepsilon^2=-\|\ell\|\varepsilon$. Each continued orbit has an open basin and persists under small perturbations of the ideal reference direction and gains. This gives nominal failure from residual yaw mismatch after complete horizontal cancellation. The construction permits any prescribed positive physical heading gain by scaling $K$ by the square of a positive time scale and scaling $D,d,\lambda$ by that time scale. The sharpness result quantifies over the full gain and magnetic-reference class in the stated interpolation.

## Relation to positive convergence results

The original observer's sufficient matrix criterion (6) of [THEORY.md](THEORY.md) has an exact scalar feasibility form for diagonal gains. It requires $h_i d>k_i$ for both axes. Write $s_i=\sqrt{h_i d-k_i}/d$. The criterion holds precisely when the two intervals

$$
\left(\frac{|1-s_i|}{\sqrt{k_i}},\frac{1+s_i}{\sqrt{k_i}}\right),\qquad i=1,2,
$$

have a common point $\sqrt\beta$. The Schur complement gives $|s_i^2-1-\beta k_i|<2\sqrt{\beta k_i}$, which is equivalent to the stated intervals. This original-observer convergence region is disjoint from the rigid-rotation region at $\lambda=0$, whose necessary condition is $d\min_i h_i/k_i<1$. The region between the criteria is outside these results. At the same gains on the attracting spin branch, cancellation of the horizontal transport plus matching the yaw transport in the $K^{1/2}$ metric yields the strict common Lyapunov function of [THEORY.md](THEORY.md). It gives the full-state almost-global nominal result for $B_h\ne0$ without altering the local poles. For the isotropic $K$ in the exact witnesses, the horizontal cancellation alone already implements the matched design. Hua, Martin and Hamel previously obtained positive results for related modified observers. The fold, the scalar rigid-rotation criteria and the gain-for-gain comparison here address the dynamics of the original observer. [Hua–Martin–Hamel, Automatica 2016](https://doi.org/10.1016/j.automatica.2015.10.014)
