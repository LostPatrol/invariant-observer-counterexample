# Sources and exact target

Silvère Bonnabel, Philippe Martin, and Pierre Rouchon, *Symmetry-Preserving Observers*, IEEE Transactions on Automatic Control 53(11) (2008), 2514–2526. [Journal DOI](https://doi.org/10.1109/TAC.2008.2006929) · [Original arXiv v3, p. 28](https://arxiv.org/pdf/math/0612193v3#page=28)

Immediately after Theorem 6 and observer Eq. (30), the arXiv v3 text says:

> We conjecture that such non-linear invariant observer is almost globally convergent.

Equation (25) gives the invariant error dynamics. Equations (26)–(29) state the linearized stability conditions for the gain choice. The candidate satisfies those gain conditions and uses unequal horizontal gains. The equal-horizontal-gain simulation choices and more restrictive convergence statements require separate analysis. See [the certificate](manuscript/supplement.pdf).

The earlier arXiv v2 places the same discussion after Theorem 5 and Eq. (38) on PDF page 35. [Original arXiv v2](https://arxiv.org/pdf/math/0612193v2#page=35)

The journal version gives the observer in Eq. (31) and discusses the conjecture after Theorem 6 on p. 2524. The analytic note uses a rotation-matrix formulation and specifies how its heading gain maps to the quaternion coefficient. [Journal PDF](https://cas.minesparis.psl.eu/~rouchon/publications/PR2008/IeeeTacInvariantObs.pdf#page=11) · [Analytic error model](manuscript/manuscript.pdf)

Miaomiao Wang and Abdelhamid Tayebi, *Nonlinear Attitude Estimation Using Intermittent Linear Velocity and Vector Measurements*, arXiv:2109.10872v1 (2021), concerns the separate fixed-gain auxiliary cascade. Proposition 2 asserts that the gain rule in Eq. (26) guarantees a common quadratic certificate for Eq. (25). The conditional common-quadratic premise of Theorem 2 remains in force. [Preprint, Section IV-B](https://arxiv.org/pdf/2109.10872v1#page=5) · [Appendix D](https://arxiv.org/pdf/2109.10872v1#page=8) · [Target equations and counterexample](https://github.com/LostPatrol/invariant-observer-counterexample/blob/fe82bbb1a59daa2b9974e9bee781bbd373bf09b7/transport/AUXILIARY_CASCADE.md)

The printed gain conditions in Eq. (26) are

$$
0<k_r<1,\qquad 0<k_v<1,\qquad
0<k_g<\frac{1-\sqrt{1-k_v}}{T_M}.
$$
