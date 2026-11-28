# Mathematical specification and proof certificate

The source reference is [arXiv v3, Eq. (30)](SOURCES.md).

## 1. Exact original system and gains
Let R and Rhat be true and estimated body-to-inertial rotations, v and vhat body velocities, A_grav=g e3, g>0, and B=(3/5,0,-4/5)^T the unit inertial magnetic field. Use the original observer (30), with exactly the gain structure on preprint p.27:

- L_v^q = [[0,-M12,0],[M21,0,0],[0,0,0]], M12=5/g, M21=1/(40g).
- L_v^v = -diag(2,1/20,3/20) = -N.
- L_b^q has zero first two rows, third row (-lambda B2,lambda B1,0), lambda=5/2.
- L_b^v=0.

All gains are positive in the original parameterization, and B is noncollinear with e3. Set Q=Rhat R^T, E=Rhat(vhat-v)/g, and let q=(w,x,y,z) be a unit quaternion representing Q. Time is physical time in seconds; the velocity error has been scaled by g. Using qdot = (1/2)(0,Omega) * q and the original invariant output errors E_v=g E and E_b=B-QB gives the autonomous equations

    Omega=(-10 E_y, E_x/20, -5 (3/5) (QB)_y),
    Qdot=[Omega]_x Q,
    Edot=Omega cross E + e3-Qe3-N E.

This is precisely the original observer, not a modified innovation. It holds for any noiseless trajectory; take R=I, v=0, angular rate 0, accelerometer -g e3 and magnetic measurement B to realize it during hover. The estimate is Rhat=Q, vhat=g Q^T E.

With E=(X,Y,Z), define nx=2(xz+wy), ny=2(yz-wx), nz=1-2(x^2+y^2), by=2 Bx(xy+wz)+Bz ny, a=-10Y, b=X/20, c=-5 Bx by. The exact polynomial extension F on R^7 used by the code is

    wdot=-(a*x+b*y+c*z)/2
    xdot=(w*a+b*z-c*y)/2
    ydot=(w*b+c*x-a*z)/2
    zdot=(w*c+a*y-b*x)/2
    Xdot=b*Z-c*Y-nx-2*X
    Ydot=c*X-a*Z-ny-Y/20
    Zdot=a*Y-b*X+1-nz-3*Z/20.

Quaternion norm is invariant exactly: q dot qdot=0. On the unit sphere the extension is the desired vector field. At (Q,E)=(I,0), use infinitesimal rotation r. The roll and pitch characteristic polynomials are s^2+s/20+10 and s^2+2s+1/20. The vertical and yaw eigenvalues are -3/20 and -9/5; yaw may have tilt coupling but does not affect those eigenvalues. All are Hurwitz, so the correct equilibrium is locally exponentially stable.

## 2. Existence of a nonconstant orbit
Approximate initial point q=(0.0237364095904,0.8946623826412,0,-0.4461118738014), E=(0.3846038843042,-0.6150222895250,0.0903351359754). Approximate period T=7.533966007041053 s. The fixed center data contain 256 consecutive approximate states, and tau=T/8. Integrate the polynomial augmented field (tau F(U),0) for h=1/32 from each node, so 256 segments have total physical duration 8 tau.

For node variables U_j (7 each) and tau, let H comprise the 7 continuity equations for each adjacent pair, the final continuity equations excluding x, the initial quaternion norm squared minus 1, and initial y. There are 7*256+1=1793 unknowns/equations. The omitted coordinate is recovered from norm preservation and verified positive initial/final x. Each node and tau is enclosed by radius r=1e-10 about its exact binary64 center. Time positivity and initial y=0 are part of the certificate.

The C++ interval Taylor integrator encloses the local flow at each center and its derivatives over the node cube. It integrates the autonomous variational system via dual numbers (the augmented state comprises the state and Jacobian). A strict interval Picard self-inclusion X0+[0,h]F_aug(X) subset interior(X) encloses the entire local trajectory. The Taylor recurrence gives coefficients through order 19 at the initial value, and order 20 over the Picard enclosure bounds the remainder, component by component. The same applies to variational derivatives. Arithmetic is outward rounded; constants are exact rationals enclosed in binary64 intervals.

Let R be the binary64 preconditioner proposed by a numerical inverse of the midpoint Jacobian, considered as an exact real matrix. The verifier bounds ||I-R DH||_infty <= qbound and ||R H(center)||_infty <= eta. The actual run found qbound <= 3.564e-5 and eta <= 3.863e-11; eta+qbound*r <= 3.864e-11 < r. Thus X -> X-RH(X) maps the closed cube into itself and is a contraction. The derivative bound <1 implies R is nonsingular, hence its fixed point solves H=0. Concatenating the local flows and recovering x gives a true periodic solution, not a shooting residual tolerance test. The verified period lies in [7.5339660062410,7.5339660078411] seconds (rounded outward). Initial/final x>0; ydot>1.3435 at the section, so the orbit is nonconstant and transverse.

## 3. Attraction and positive-measure failure of convergence
On the local section y=0,x>0, use coordinates s=(w,z,X,Y,Z), with x=sqrt(1-w^2-z^2). Let W be the 7x5 derivative of the section lift (the x row contains -w/x,-z/x), M=D_U phi_T(U*) the seven-dimensional time-T flow derivative at the validated periodic point, and f=F(U*). The implicit function theorem gives a local return map (return near T, not necessarily the first return), with derivative

    DP = select_{w,z,X,Y,Z} [ M W - f (e_y^T M W)/(e_y^T f) ].

Here e_y selects the quaternion y coordinate, not velocity Y. The interval M is obtained by a balanced product of the interval segment derivatives at fixed tau; the unknown tau is enclosed in the validated box. The return time derivative has been removed by the projection. The five-dimensional DP is the derivative on the actual manifold section; ambient radial and time-shift multipliers are not used.

The numerical midpoint eigenspectrum is about 0.825333 +/- 0.114963 i, 0.00132051, 1.05853e-7, 3.57616e-7 (diagnostic only). Instead of treating these as proof, choose the proposed symmetric binary64 matrix S and verify positive definiteness of S and S-DP^T S DP. For S, an approximate inverse Cholesky factor Qc is merely a proposal: ||Qc S Qc^T-I||_infty <= 5.04e-14 <1 gives S>0 (and Qc nonsingular). For the derivative, ||S-DP^T S DP-I||_infty <= 0.011670 <1, uniformly for every DP in the enclosure. Both bounds are calculated with explicit outward interval operations. Since these matrices are symmetric, their eigenvalues differ from 1 by no more than the infinity norm bound. The verified return-map fixed point is locally exponentially attracting. Its flow saturation includes an open set in the 6D state manifold S^3 x R^3; the local covering map to SO(3) preserves openness. All points in that open set approach the nonconstant periodic orbit, rather than the correct attitude/velocity equilibrium. A nonconstant periodic orbit cannot intersect the desired equilibrium by uniqueness. Therefore its distance from the equilibrium is strictly positive by compactness, and the nonconvergent initial set has positive measure. This is a counterexample to almost-global convergence for the unrestricted positive constant gains of the original conjecture. Hyperbolicity also implies persistence under sufficiently small gain perturbations, although no explicit perturbation radius is claimed here.

## 4. Scope
The proof is computer-assisted and depends on correctness of the interval implementation and elementary ODE, Banach fixed-point, and Poincare return-map theorems. It is not an independently audited or Lean kernel-certified result. It does not refute a conjecture restricted to the particular equal-horizontal-gain simulation case. The original statement is broad and informal; the interpretation of its quantifier should be reviewed with the published journal version. Further independent replication, source audit, literature search, and analysis of gain symmetry would improve a submission.
