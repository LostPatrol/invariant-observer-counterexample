# Velocity-aided attitude observation with matched heading transport

Research proof notes, 2026-11-28. The design preserves the local tuning of the invariant observer and extends its convergence analysis to general horizontal matrices. The positive and negative results below use the same body-velocity sensor model. Numerical results exercise the formulas and the implementation.

The discrete extension derives a packet-only estimator with its own strict dissipation inequality, and gives a finite-window criterion for partial velocity channels. [Discrete theory and field replays](PACKET_OBSERVER.md)

The nominal negative result classifies rigid nonpolar rotations in the zero-heading-gain reduction and continues a fold of cycles into the ideal magnetic system. Every positive fraction of residual horizontal transport, or of residual yaw mismatch after horizontal cancellation, admits attracting cycles for positive diagonal tuning and ideal references. The matched design converges almost globally at the same gains. Full matching is the unique point of the two-parameter interpolation with a nominal convergence guarantee uniform over those gains and references. [Nominal rotating orbits and exact gain criteria](NOMINAL_ROTATING_WAVES.md)

## 1. Sphere alignment with a shared skew term

Let $n=(p,z)\in S^m\subset\mathbb R^{m+1}$, $w\in\mathbb R^m$, and let $Z$ be a separate scalar velocity error. Consider

$$
\dot p=zH w+C p,\qquad
\dot z=-p^\top H w,\qquad
\dot w=-H p-A w+C w,\qquad
\dot Z=1-z-d Z.
\tag{1}
$$

Here $d>0$, $H=H^\top$ with $m_H I\preceq H\preceq M_H I$, $\operatorname{Sym} A\succeq a I$ and $\|A\|_2\le\ell$, for strictly positive constants. The proof allows measurable $H(t),A(t)$ with these uniform bounds. The same locally integrable skew matrix $C(t)$ acts on $p,w$. The norm and Lyapunov conclusions also hold along solutions with state-dependent skew terms. The measure statement below compares trajectories with the same prescribed $C(t)$.

**Proposition 1.** Every solution with prescribed $C(t)$ exists forward and satisfies $w\to0$, $n\to s e_{m+1}$ for some $s\in\{+1,-1\}$, and $Z\to (1-s)/d$. Initial conditions tending to the inverted pole are a null set in $S^m\times\mathbb R^m\times\mathbb R$. For every compact sublevel below the inverted energy there is an exponential estimate with constants independent of the magnitude and variation of $C$. In particular, zero initial horizontal velocity error and any initial tilt other than exactly inverted belong to the upright basin for every heading signal.

Choose

$$
0<\epsilon\le\min\!\left\{\frac12,\frac{a}{2(M_H+\ell^2/(2m_H))}\right\},\quad
V=1-z+\frac12\|w\|^2+\epsilon p^\top w,\quad
\kappa=\frac12\min\{a,\epsilon m_H\}.
$$

Since $\|p\|^2=(1-z)(1+z)$, the term $\epsilon p^\top w$ has magnitude at most $\epsilon(1-z+\|w\|^2/2)$. The differential of $V$ has an exact cancellation of the two skew terms:

$$
\dot V=-w^\top A w+\epsilon
   \big(z\,w^\top H w-p^\top H p-p^\top A w\big)
   \le -\kappa(\|p\|^2+\|w\|^2).
\tag{2}
$$

Use $\epsilon\ell\|p\|\|w\|\le(\epsilon m_H/2)\|p\|^2+(\epsilon\ell^2/(2m_H))\|w\|^2$ for the bound. The dynamics preserve $\|n\|=1$, $V$ bounds $w$, and $Z$ follows a stable scalar filter. This proves forward completeness for prescribed locally integrable $C$. Write $u=\|p\|^2+\|w\|^2$. Along (1),

$$
|\dot u|=\left|2(z-1)p^\top H w-2 w^\top A w\right|
\le 2(M_H+\ell)u .
$$

By (2), $\int_0^\infty u(t)\,dt<\infty$. The preceding differential estimate bounds $u(t)$ by a fixed multiple of $\int_t^{t+1}u(s)\,ds$, giving $u\to0$. Continuity of $z$ and $z^2=1-\|p\|^2$ then fix the limiting sign. The vertical limit follows from its filter.

For $r\in(0,2)$, the sublevel $V\le r$ is invariant and excludes the inverted limit, which has $V=2$. With $q=1-z$, completing the square gives

$$
V=\frac12\|w+\epsilon p\|^2+f(q),\qquad
f(q)=(1-\epsilon^2)q+\frac{\epsilon^2}{2}q^2.
$$

The inverse $q_r=f^{-1}(r)$ on $[0,2]$ satisfies $q_r<2$. On the sublevel, $\|p\|^2=q(2-q)\ge(2-q_r)q$ and $V\le C_r u$ for $C_r=(1+\epsilon)/(2-q_r)$. Hence $V(t)\le V(0)\exp(-\kappa t/C_r)$. If $w(0)=0$, then $V(0)=1-z(0)<2$ whenever $z(0)>-1$. The estimate is uniform over heading histories, including intermittent updates and dropout.

### Null set at the inverted pole for prescribed heading inputs

Near the inverted pole take $z=-\sqrt{1-\|p\|^2}$. Use the quadratic form

$$
U_-(\Delta p,\Delta w)=-\frac12\|\Delta p\|^2+
                    \frac12\|\Delta w\|^2+\epsilon\Delta p^\top\Delta w .
$$

For differences of two solutions of the linearized inverted system its derivative is at most $-\kappa(\|\Delta p\|^2+\|\Delta w\|^2)$. This follows from (2) by replacing $z$ with $-1$ in the cross term and reversing the sign of the $\|p\|^2/2$ term. The linear skew terms still cancel because both trajectories have the same $C(t)$. In a radius $\rho\le1/2$ ball in the $(p,w)$ chart, the only nonlinear remainder is $(1-\sqrt{1-\|p\|^2})H w$ in $\dot p$. Its spatial Lipschitz constant is at most $3M_H\rho^2$. The norm of the Hessian of $U_-$ is $\sqrt{1+\epsilon^2}$, so sufficiently small $\rho$ gives $\dot U_-(\Delta p,\Delta w)\le -\kappa(\|\Delta p\|^2+\|\Delta w\|^2)/2$ for differences between any two trajectories staying in the ball.

If both trajectories converge to the inverted pole, the final value of $U_-$ is zero and its initial value in that ball must be nonnegative. Consequently any two initial states in the small-ball stable set satisfy $\|\Delta p\|\le(\epsilon+\sqrt{1+\epsilon^2})\|\Delta w\|$. Their set lies in a Lipschitz graph over the $w$ coordinates and has zero $2m$-dimensional volume. Every trajectory converging to the inverted pole is eventually in the ball for all future times. Taking preimages of the small-ball sets at integer times preserves the null property. One can see local bi-Lipschitzness of each finite-time flow by rotating both $p$ and $w$ with the solution of $\dot U=C(t)U$, which removes $C$ and leaves bounded coefficients with locally bounded spatial derivatives. The product with $Z$ also has zero volume.

For use with autonomous heading feedback, every solution converging to the inverted pole has exponential decay of $p,w$. Monotonicity gives $V-2\ge0$ along that solution and $V-2\le(1+\epsilon)u/2$. Equation (2) gives exponential decay of $V-2$ and $\int_t^\infty u\le(V(t)-2)/\kappa$. The radial estimate above gives exponential decay of $u$. This proof uses (2) along one trajectory and hence also covers state-dependent $C$.

## 2. Physical observer on SO(3)

Use body-to-inertial rotations and the noiseless plant $\dot R=R[\omega]_\times$, $\dot v=v\times\omega+gR^\top e_3+a_b$, where $a_b$ is specific acceleration. The observer receives the three components of body-fixed velocity $v$, angular rate $\omega$, and specific acceleration $a_b$. A separate heading module produces a scalar correction $c$. Direct full body velocity is available in systems with three-axis bottom-track DVL or another 3D body-velocity sensor.

Let $Q=\hat R R^\top$, $n=Qe_3$, $E=\hat R(\hat v-v)/g=[e;Z]$, and let $J=\begin{bmatrix}0&-1\\1&0\end{bmatrix}$. Choose any symmetric positive definite horizontal attitude injection $K$, horizontal damping $D$ with $\operatorname{Sym}(KD)\succ0$, and vertical damping $d>0$. Define

$$
H=K^{1/2},\quad A=H D H^{-1},\quad J_K=H^{-1}JH,\quad
N=\operatorname{diag}(D,d),\quad \Omega_h=[JKe;0],\quad \Omega=\Omega_h+c e_3.
$$

Apply the attitude correction $[\Omega]_\times\hat R$ and add $g\hat R^\top U_v$ to the body-velocity model, with

$$
U_v=-NE-\Omega_h\times E+[c(J_K-J)e;0].
\tag{3}
$$

The observer evaluates (3) from the measured residual $E_m=\hat R(\hat v-v_m)/g$ and the same $c$ used in the attitude equation. The term $-\Omega_h\times E$ cancels the horizontal rate's action on velocity error. The yaw term $cJ_Ke$ then rotates $w=He$ with exactly the same $cJ$ that rotates the tilt projection $p$. Thus the physical error equations are (1), with $m=2$, $C=cJ$, and $\operatorname{Sym} A=H^{-1}\operatorname{Sym}(KD)H^{-1}\succ0$. With fixed nominal heading law and the same gains, (3) preserves the complete linearization at the correct physical equilibrium. The two added terms are quadratic there.

A noncommuting parameterization uses arbitrary $K\succ0$ and $D=H^{-1} A H$ with arbitrary $\operatorname{Sym} A\succ0$. It includes all original positive diagonal gain choices. If $D=D^\top$ is specified, the compatibility test is the linear matrix inequality $\operatorname{Sym}(KD)\succ0$ with $K$ fixed. The theory permits heading-dependent transients. Its tilt and velocity convergence bounds are uniform over heading corrections.

### Directional tuning has a measurable purpose

For diagonal $K,D$ and healthy nominal operation, the linearized axis $i$ has nominal characteristic polynomial $s^2+h_i s+k_i$. Let $\nu_i$ denote the normalized velocity measurement error in the same horizontal axis. Ignoring the other sensor noises in this transfer calculation, $\dot p_i=k_i(e_i+\nu_i)$ and $\dot e_i=-p_i-h_i(e_i+\nu_i)$. Eliminating $e_i$ gives

$$
T_{\nu_i\to p_i}(s)=\frac{k_i s}{s^2+h_i s+k_i},\qquad
\|T_{\nu_i\to p_i}\|_{\mathcal H_\infty}=\frac{k_i}{h_i}.
$$

The gain peaks at $\omega=\sqrt{k_i}$ since the squared magnitude is $k_i^2/[h_i^2+(k_i/\omega-\omega)^2]$. The nominal spectral decay rate $\rho_i$ is $h_i/2$ if $h_i^2\le4k_i$ and $2k_i/(h_i+\sqrt{h_i^2-4k_i})$ otherwise. It follows that $\rho_i\le2\|T_{\nu_i\to p_i}\|_{\mathcal H_\infty}$ with equality at critical damping. Thus an isotropic design with axis 1 requirement $\rho_1>2b$ and axis 2 requirement $\|T_{\nu_2\to p_2}\|_{\mathcal H_\infty}\le b$ is infeasible for every positive isotropic tuning. Separate gains can satisfy both. For example $K=\operatorname{diag}(9,1)$, $D=\operatorname{diag}(6,2)$ have nominal spectral decay rate 3 on axis 1 and velocity-noise gain $1/2$ on axis 2. These meet requirements of at least 2.5 and at most 0.6, respectively. The matched correction preserves those poles and nominal linear transfer functions, with the separate global tilt and heading-fault estimates proved above. The directional gains here refer to the nominal linearization and the input axes of the invariant residual.

### Nominal attitude and velocity convergence with multiple heading references

Take any fixed inertial vectors $b_j$, measured as $R^\top b_j$, and constant positive weights $\lambda_j$. Use

$$
c(Q)=\sum_j\lambda_j e_3^\top((Qb_j)\times b_j),\qquad
S=\sum_j\lambda_j b_{j,h}b_{j,h}^\top .
\tag{4}
$$

The condition $\operatorname{tr} S>0$ means that at least one vector is noncollinear with gravity. It includes a single magnetometer vector or multiple simultaneous known direction measurements such as magnetic and optical references. The yaw estimates below are for the fixed, correctly modeled directions in (4).

On either pole, $p=w=0$ and $Z=(1-z)/d$. Write $Q=R_z(\psi)$ on the upright pole and $Q=R_z(\psi)\operatorname{diag}(1,-1,-1)$ on the inverted pole. The heading fields on these two circles are

$$
c_+(\psi)=-\operatorname{tr}S\sin\psi,\qquad
c_-(\psi)=2S_{12}\cos\psi-(S_{11}-S_{22})\sin\psi .
$$

Equations (1) and (2) with $C=c(Q)J$ imply that every trajectory tends to one of the pole circles. In a smooth local choice of heading phase around its limiting pole, $\dot\psi=c_s(\psi)+O(\|p\|+\|w\|)$. To see this, choose a smooth rotation taking $s e_3$ to $n$, use it to parametrize the circle over $n$, and evaluate the smooth phase vector field at $p=w=0$. The error is exponentially integrable by the pole estimates. For a nonzero sine field, the endpoints of small neighborhoods of its stable zero point inward and of its unstable zero point outward for large times. Between those neighborhoods the speed is bounded away from zero. Shrinking the neighborhoods proves phase convergence to one of the two zeros. For degenerate $c_-\equiv0$, the entire inverted circle consists of equilibria and the integrable phase speed still gives a limit.

At equilibria, the tilt linearization is the block matrix $[0,sH;-H,-A]$. At $s=1$ the quadratic part of $V$ and its derivative certify a Hurwitz block. At $s=-1$ the indefinite quadratic form $U_-$ has a strictly negative derivative. It rules out eigenvalues on the imaginary axis by testing complex eigenvectors. It also determines the splitting. The quadratic form is positive on the stable subspace by integration forward, and negative on the unstable subspace by integration backward. Its inertia $(m,m)$ implies two stable and two unstable tilt modes. The vertical mode is $-d$, and the phase equation is triangular with the normal modes. Therefore the incorrect upright heading is a hyperbolic saddle. The inverted equilibria are hyperbolic saddles for $c_-\not\equiv 0$. For $c_-\equiv0$, the compact equilibrium circle has a neutral tangent, three stable normal modes, and two unstable normal modes, and is normally hyperbolic. In each case, the stable set of the undesired equilibria has measure zero by the stable manifold theorem, using the stable manifold of a normally hyperbolic compact manifold for the degenerate circle. This proves almost-global asymptotic and local exponential stability on $SO(3)\times\mathbb R^3$ in the nominal case. [Primary reference on normally hyperbolic manifolds](https://iumj.s3-us-west-2.amazonaws.com/abstracts/21017_abs.pdf)

### Sensor perturbation estimate

For a general skew perturbation of $\dot n$ with norm bounded by $\eta_\Omega$, and additive perturbation $b_h$ in $\dot w$, set $\Delta^2=\eta_\Omega^2+\|b_h\|^2$. The additional derivative in (2) is bounded by

$$
(\|p\|+\epsilon\|w\|)\eta_\Omega+
(\|w\|+\epsilon\|p\|)\|b_h\|
\le (1+\epsilon)\sqrt{u}\,\Delta .
$$

Here the change in the vertical tilt component is at most $\|p\|\eta_\Omega$ because the perturbation is skew. Define $\mu_r=\kappa/(2C_r)$, $\gamma=(1+\epsilon)^2/(2\kappa)$. For $V(0)\le r<2$ and $\gamma\|\Delta\|_\infty^2<\mu_r r$, the sublevel stays invariant and

$$
V(t)\le e^{-\mu_r t}V(0)+\gamma\int_0^t e^{-\mu_r(t-s)}\Delta(s)^2\,ds .
\tag{5}
$$

The required comparison follows by completing the square in (2) with the extra derivative and using $V\le C_r u$ throughout the sublevel. The lower comparison for $V$ gives an explicit error bound on $n-e_3$ and $w$. If $b_3$ perturbs $\dot Z$, then $|Z(t)|\le e^{-dt}|Z(0)|+\int_0^t e^{-d(t-s)}(1-z(s)+|b_3(s)|)\,ds$.

To relate (5) to measurements, let $v_m=v+\eta_v$, $\omega_m=\omega+\eta_\omega$, $a_m=a_b+\eta_a$, and $\nu=-\hat R\eta_v/g$. The extra angular rate on $Q$ is $[JK\nu_h;0]+\hat R\eta_\omega$. In the $E$ equation the additive perturbation is exactly

$$
b_E=-N\nu-\Omega_{h,m}\times\nu+[c(J_K-J)\nu_h;0]
+\hat R\big(\eta_a+v\times\eta_\omega\big)/g,\qquad
\Omega_{h,m}=[JK(e+\nu_h);0].
$$

Use $b_h=H(b_E)_h$ and $b_3=(b_E)_3$. With an exact velocity measurement, the heading signal is absent from both perturbation bounds. With simultaneous velocity noise, a known limit on the implemented $|c|$ bounds the product term, and the remaining factor $\|\Omega_{h,m}\|$ is bounded on the energy sublevel. The result is a tilt and velocity bound for the prescribed errors. Heading accuracy depends on the separate heading measurements. For sample-and-hold inputs, use the hold-error estimate below.

### Heading corrections at discrete times

A heading update can be applied as an exact rotation instead of being integrated together with the continuous feedback. For a heading increment $\theta$, put $U=\exp(\theta J)$ and set

$$
\hat R^+=\operatorname{diag}(U,1)\hat R^-,\qquad
\hat v^+=v_m+g(\hat R^+)^\top
             \operatorname{diag}(H^{-1}U H,1) E_m^-,\qquad
E_m^-=\hat R^-(\hat v^--v_m)/g.
$$

With exact velocity, the resulting error update is $p^+=Up^-$, $w^+=Uw^-$, $z^+=z^-$, $Z^+=Z^-$. It preserves $V$ and $u$ for every angle. Consequently (2) and the sublevel exponential estimate apply to continuous matched tilt flows with any locally finite sequence of heading updates. For a prescribed common sequence, $U_-$ on differences is also invariant at updates, and the proof of the inverted null set uses the same cones and finite-time flow maps, composed with rotations. This supplies a heading-step guarantee with a rate that depends on the tilt gains and energy sublevel.

With velocity error, the extra displacement of $w^+$ is exactly

$$
b_k=(U H-H U)\nu_h^-,\qquad
\|b_k\|\le|\sin\theta|(M_H-m_H)\|\nu_h^-\|.
$$

The equality for the commutator norm in two dimensions follows by diagonalizing $H$ with a rotation and using $U=\cos\theta\,I+\sin\theta\,J$. The vertical velocity error still has no jump. From the completed-square form of $V$, the jump estimate is $\sqrt{2V^+}\le\sqrt{2V^-}+\|b_k\|$.

On $V\le r<2$ define $Y=\sqrt{2V}$, $\mu_r=\kappa/(2C_r)$ and $b_r=(1+\epsilon)/\sqrt{1-\epsilon}$. During the flows, $\dot Y\le-\mu_rY+b_r\Delta$ by the derivative estimate for $V$ and $u\le2V/(1-\epsilon)$. The completed-square form represents $Y$ as the norm of $(w+\epsilon p,\sqrt{1-\epsilon^2+\epsilon^2 q/2}\|n-e_{m+1}\|)$, so $Y$ is locally absolutely continuous and its derivative vanishes almost everywhere on its zero set. For a trajectory whose comparison bound stays below $\sqrt{2r}$, induction over the update times $t_k$ gives

$$
Y(t)\le e^{-\mu_r t}Y(0)+b_r\int_0^t e^{-\mu_r(t-s)}\Delta(s)\,ds
                +\sum_{t_k\le t}e^{-\mu_r(t-t_k)}\|b_k\|.
$$

The strict comparison also verifies invariance of the chosen sublevel. If velocity errors consist of bounded per-packet error $\bar\eta_v$ and holding a sample for at most $h_v$, with $\|\dot v\|\le L_v$, then each formula uses the bound $\|\nu\|\le(\bar\eta_v+h_v L_v)/g$. Analogous held gyro and accelerometer errors enter $\Delta$. This gives a sufficient test for the continuous observer driven by held measurements and exact heading updates. Numerical integration of the tilt dynamics adds discretization error, which is assessed empirically in the replay below.

## 3. Matrix test for the original observer

For the original unmodified innovation $U_v=-NE$, use the same $K=K^\top\succ0$ and $N=\operatorname{diag}(D,d)$ with general real $D$. Write $G=e_3-n$, $\delta=E-G/d$, $L=D-dI-K/d$. The angular rate is the one in §2 and the error dynamics give

$$
\dot\delta=\Omega\times\delta-d\delta-[Le;0],\qquad
\frac{d}{dt}\left(\frac12\|\delta\|^2+\beta(1-z)\right)
=-d\|\delta\|^2-\beta d e^\top K e+\delta_h^\top(\beta d K-L)e .
$$

It suffices to find a single $\beta>0$ satisfying the following linear matrix inequality:

$$
\begin{bmatrix}
dI & (L-\beta dK)/2\\
(L-\beta dK)^\top/2 & \beta d K
\end{bmatrix}\succ0 .
\tag{6}
$$

This condition need not be formulated in the principal axes of either gain. For example, $d=1$, $K=\operatorname{diag}(1,3)$, $\beta=1/2$, $D=[2,1/2;1/2,4]$ satisfy (6), with $KD\ne DK$.

The Lyapunov sublevels are compact in the velocity variables and the derivative is negative definite in $(\delta,e)$. Let $u_o=\|\delta\|^2+\|e\|^2$. Since $p=d(\delta_h-e)$, the norm identities for $\dot\delta$ and $\dot e=(ZK-D)e-p+cJe$ give $|\dot u_o|\le L_o u_o$ with a finite constant $L_o$ on each such sublevel. Both skew terms disappear. Thus $u_o\to0$, and $p\to0$ gives convergence to one pole. The upright and inverted storage limits are $0$ and $2\beta$. Near the limiting pole, the storage minus its limit is nonnegative by monotonicity and bounded above by a multiple of $u_o$, since $|1-z-(1-s)|=1-\sqrt{1-\|p\|^2}$. The tail-integral argument of §1 gives exponential convergence of $u_o$ along each trajectory approaching either pole.

Under the fixed healthy heading law (4), the phase reduction still applies. For the normal eigenvalues, the storage Hessian in $(\delta,p)$ is positive definite at the upright pole and has two negative, three positive directions at the inverted pole. Its derivative is negative definite in those coordinates by (6). The same inertia and stable-manifold argument proves almost-global convergence for the unmodified observer under (6), including for noncommuting matrices. For $K=kI,D=hI$ at $hd=k$, take $\beta=1/k$. Then $\dot V=-\|p\|^2/d-d\delta_3^2$. Invariance of the zero-derivative set implies $e=0$ since $\dot p=\pm Ke$ at either pole. LaSalle's principle gives the same limiting poles, and their normal eigenvalues follow directly from the linearized tilt–velocity equations.

### A gain test for partial compensation

Interpolate in (3) by using $-(1-\alpha)\Omega_h\times E$ and $(1-\sigma)[c(J_K-J)e;0]$, where $\alpha,\sigma\in[0,1]$. The unmodified observer is $(1,1)$ and the matched observer is $(0,0)$. In normalized coordinates,

$$
\dot w=-H p-Aw+cJw+\alpha ZK w+\sigma c (HJH^{-1}-J)w,\qquad
\dot Z=1-z-\alpha\|w\|^2-dZ .
$$

For a known bound $|c|\le\bar c$, write $F=\operatorname{Sym}(HJH^{-1})$. A sufficient test is

$$
\operatorname{Sym}A-\frac{2\alpha}{d}K\ \pm\ \sigma\bar c F\succ0
\quad\text{for both signs}.
\tag{7}
$$

This follows from $\limsup Z\le2/d$ and the derivative of $1-z+\|w\|^2/2$. The bound on $Z$ first implies a finite-interval growth estimate for this energy, hence forward completeness. After a transient the same energy strictly dissipates $\|w\|^2$ and bounds $w$, after which the scalar filter also bounds $Z$ below. In $\dot w$, the matrix multiplying $w$ apart from the common $cJ$ then has bounded norm and uniformly negative symmetric part. Adding the cross term of (2) with a sufficiently small weight proves convergence to a pole and the same exponential tail estimate. The proof requires no bound on $c$ when $\sigma=0$. Under healthy (4), the inverted normal damping is $A-2\alpha K/d$ with positive symmetric part, so the nominal measure-zero and heading arguments apply. The existing certified attracting orbit persists near $(1,1)$ at its published gains by hyperbolicity, giving another open failure region in the same two-parameter family.

## 4. Exact failure of partial cancellation under sustained heading error

Consider the design with $-\Omega_h\times E$ alone in (3), so the horizontal velocity transport remains $cJe$. This is the anisotropic extension of horizontal-only cancellation. For $D=hI$, $K=\operatorname{diag}(k_1,k_2)$ with positive distinct eigenvalues, and constant $c$, the upright tilt linearization has characteristic polynomial

$$
P(\lambda)=(\lambda^2+h\lambda+k_1-c^2)
            (\lambda^2+h\lambda+k_2-c^2)+c^2(2\lambda+h)^2 .
\tag{8}
$$

Indeed substituting $p=-(\lambda+h)e+cJe$ into the first block equation gives a $2\times2$ determinant. Let $B=k_1+k_2+2c^2$ and $p_0=(k_1-c^2)(k_2-c^2)+h^2c^2$. The remaining coefficients of $P$ are $1,2h,h^2+B,hB$. The second Routh determinant is $h(2h^2+B)>0$. The third is $h^2[B(2h^2+B)-4p_0]$, whose bracket equals $2h^2(k_1+k_2)+(k_1-k_2)^2+8c^2(k_1+k_2)>0$. Therefore the upright tilt is exponentially stable exactly for $p_0>0$. It has a positive real eigenvalue for $p_0<0$, and has a simple zero eigenvalue for $p_0=0$. Stability for every constant heading rate is equivalent to $h>|\sqrt{k_2}-\sqrt{k_1}|$. Otherwise the roots of $x^2+(h^2-k_1-k_2)x+k_1 k_2$ bound the non-Hurwitz band in $x=c^2$.

There is also an open family with a stable nonzero tilt. For fixed $c\ne0$ and $h>0$, define

$$
F(z)=\det(zK-c^2 I-c hJ)
=(zk_1-c^2)(zk_2-c^2)+c^2h^2 .
$$

If $F(1)<0$, then $F(0)>0$ gives a simple smaller root $z_*\in(0,1)$. Let $e_*$ lie in the corresponding one-dimensional kernel and set $p_*=(cJ-hI)e_*$. Rescale so $\|p_*\|^2=1-z_*^2$. The two horizontal equilibrium conditions then imply $p_*^\top K e_*=0$, so the vertical component of $n$ is stationary as well. This gives two tilted equilibria of the reduced tilt dynamics, paired by $(p,e)\mapsto(-p,-e)$. The vertical velocity equilibrium is $(1-z_*)/d$. The full orientation generally rotates even though its tilt error is constant, because the angular rate is parallel to $n$.

With $W=cJ-hI$, the tilt linearization at a nonvertical equilibrium is

$$
B_*=\begin{bmatrix}
cJ-(K e_*)p_*^\top/z_* & z_* K\\
-I & W
\end{bmatrix}.
$$

In fact the entire smaller-root branch with $0<z_*<1$ is stable. Put $M=z_*K$, $S_m=\operatorname{tr}M$, $\vartheta=(1-z_*^2)/z_*^2$, and $r_p=p_*^\top M p_*/\|p_*\|^2$. The equilibrium relation $M W^{-1}p_*=-cJp_*$, tested against $p_*$ and $Jp_*$, gives

$$
r_p=\frac{c^2(S_m-h^2-c^2)}{h^2+c^2}.
$$

To compute the polynomial, eliminate the horizontal tilt perturbation using the lower block of $B_*$. The resulting determinant is the marginal upright determinant with stiffness $M$, updated by the rank-one matrix $(K e_*)p_*^\top(\lambda I-W)/z_*$. For the unperturbed $2\times 2$ pencil $P_2(\lambda)=(\lambda I-cJ)(\lambda I-W)+M$, use $\operatorname{adj}P_2=(\lambda^2+h\lambda-c^2)I+\operatorname{adj}M+c(2\lambda+h)J$. Evaluating the rank-one determinant term using $M e_*=-cJp_*$ gives the monic coefficients

$$
a_1=2h,\quad a_2=h^2+S_m+2c^2+\vartheta c^2,\quad
a_3=h\big(S_m+2c^2+\vartheta(2c^2-r_p)\big),\quad
a_4=\vartheta(h^2+c^2)(c^2-r_p).
$$

The root identity $\det M=c^2(S_m-h^2-c^2)$ gives $z_*F'(z_*)=c^2(S_m-2(c^2+h^2))$. Thus $0<r_p<c^2$ on the smaller-root branch, whereas $r_p>c^2$ on the larger-root branch. For the smaller root $a_1 a_2-a_3=h(2h^2+S_m+2c^2+\vartheta r_p)>0$. The third Routh determinant divided by $h^2$ is a quadratic in $\vartheta$. Its constant, linear and quadratic coefficients are

$$
(S_m+2c^2)(2h^2+S_m+2c^2),\qquad
2c^2 S_m+(2h^2+4c^2)r_p,\qquad (2c^2-r_p)r_p .
$$

They are all positive, so the entire branch is Hurwitz. For the larger root $a_4<0$ implies a positive real eigenvalue. The inverted pole has two unstable modes for all constant $c$. Its polynomial is (8) with $k_i$ replaced by $-k_i$. Its constant is positive. A nonzero imaginary root would require $2c^2>k_1+k_2$ from the imaginary part, and a vanishing third Routh determinant. For $2c^2>k_1+k_2$ the determinant is strictly negative because its bracket is $(k_1-k_2)^2-(2h^2+8c^2)(k_1+k_2)<0$. There is therefore no crossing of the imaginary axis from $c=0$, where the two unstable modes are immediate.

For example, scale $K=s\operatorname{diag}(1/2,3)$ with $c=h=1$. The smaller and larger roots of the upright determinant as a function of $s$ are $1$ and $4/3$. At $s=1$ the simple upright zero eigenvalue crosses right and the two stable tilted states appear with $z_*=1/s$. Their horizontal amplitudes grow proportionally to $\sqrt{s-1}$, giving a supercritical pitchfork. For $s>4/3$ the upright tilt is again Hurwitz and coexists with both stable tilted states and the larger-root tilted saddles. The coexistence occurs on an open gain region.

The tilted equilibria lift to attracting periodic orbits of the full error system. Their angular rate is constant and equals $c n/z_*$, so their physical period is $2\pi z_*/|c|$. The return multipliers transverse to the circle are the exponentials of the reduced Jacobian eigenvalues and the vertical mode, evaluated at that period. The phase-dependent linearization is triangular because the reduced dynamics are independent of phase. The smaller-root orbits thus persist under small smooth changes of the heading law, such as an added weak state-dependent correction to the constant bias. The upright pole also has a yaw orbit when $c$ is forced to be a nonzero constant.

An exact rational instance uses $c=h=1$, $K=\operatorname{diag}(11/18,11/3)$, $z_*=9/11$, $p_*=(-6,2)/11$ and $e_*=(4,2)/11$. Its tilt Jacobian polynomial is

$$
\lambda^4+2\lambda^3+\frac{1133}{162}\lambda^2+
\frac{991}{162}\lambda+\frac{20}{81}.
$$

The second and third Routh determinants are $425/54$ and $412535/8748$. The reduced equilibrium is strictly stable, including the vertical velocity mode $-d$. Its open attraction basin pulls back through the submersion $Q\mapsto Q e_3$ to an open set of physical attitude/velocity errors. With the same gains and heading input, (3) guarantees alignment from every $V<2$. This failure and the project's certified periodic attractor of the unmodified observer with ideal magnetic measurements arise in different conditions of the invariant error model.

Complete cancellation of the yaw transport has a different limitation. For $K=kI,D=hI$ its upright complex-mode polynomial is $(\lambda-ic)(\lambda+h)+k$. As $|c|\to\infty$ one root has real part $-kh/c^2+O(c^{-4})$. More generally if the scaled velocity rotates at $\rho c$ instead of $c$, replace the second factor by $\lambda+h-i\rho c$. For $\rho\ne1$ the convergence rate again tends to zero, with coefficient $kh/(1-\rho)^2$. Thus a kinetic-energy metric by itself gives no uniform decay rate across yaw inputs. Matching the angular rates removes this loss.

## 5. Reproduction and prior results

Run benchmark_transport.py with Python 3.13, NumPy 2.3.5, and SciPy 1.17 in the project environment. The optional --figure flag also uses Matplotlib 3.11.2. The script checks the rational equilibrium and Hurwitz polynomial and tests 108 branch-polynomial instances with exact arithmetic, compares both disturbed velocity and tilt equations to the physical observer on 100 non-diagonal gain cases, and integrates the physical estimator with a moving rigid body. It writes the sampled time series and compares the same tuning under distinct velocity transport choices. The constant heading fault is an injection at the heading-rate interface. Other cases use healthy reference vectors, or a changing heading correction and small gyro, accelerometer, and velocity errors. For the latter the bound on the input in (5) is 0.031682 versus an allowance of 0.041393 for the chosen energy sublevel. [Benchmark script](benchmark_transport.py)

Hua, Martin and Hamel established almost-global stability and exact heading/tilt decoupling for symmetric gain designs, including an observer with horizontal quadratic cancellation. When $K=kI$, $J_K=J$ and the yaw part of the extra term in (3) vanishes. The anisotropic rate-independent result, explicit robustness bound, and analytic failure band in §4 are the specific distinctions to check against later literature. Geometry-free extended-state observers can achieve stronger nominal global convergence under the same sensors. Direct velocity aiding assumes all three velocity components. Reconstruction using a single Pitot channel uses observability conditions in known solutions. [Hua–Martin–Hamel, CDC 2014](https://arxiv.org/pdf/1411.3953#page=2) · [Automatica 2016](https://doi.org/10.1016/j.automatica.2015.10.014) · [Martin et al., geometry-free observer](https://arxiv.org/abs/1608.07450) · [Tchonkeu–Berkane–Hamel, Pitot cascade](https://arxiv.org/abs/2602.08273)
