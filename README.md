# Periodic Error Orbits and Matched Transport in an Invariant Observer

Research by LostPatrol.

A computer-assisted example for the Bonnabel–Martin–Rouchon invariant observer uses anisotropic positive gains. An interval calculation certifies a nonconstant periodic orbit of period about $7.534$ s and transverse exponential attraction. An open basin gives failure of almost-global convergence for these gains under the broad interpretation of the arXiv conjecture.

The verifier checks 256 flow and derivative enclosures, a multiple-shooting contraction, and a positive discrete Lyapunov margin on the Poincaré section. The fixed binary64 shooting centers are proposals. The proof depends on the checked interval inequalities and their mathematical interpretation. Independent proof audit and full Lean verification remain pending.

[Mathematical specification and certificate](MATHEMATICS.md) · [Original conjecture and references](SOURCES.md)

## Analytic results

- [Rotating error orbits](transport/NOMINAL_ROTATING_WAVES.md) derives a sharp existence boundary for diagonal gains at zero heading gain, attracting branches and local folds, and positive-heading-gain examples under ideal magnetic measurements. A rational witness uses a horizontal magnetic field and has period $3\pi$.
- [Matched heading transport](transport/THEORY.md) gives a strict tilt–velocity Lyapunov estimate independent of the heading rate. With healthy heading references, the modified observer converges almost globally under the stated nominal hypotheses while retaining the original local tuning. Both corrections are necessary for a uniform guarantee across the specified two-parameter interpolation and gain class.
- [Velocity-packet observer](transport/PACKET_OBSERVER.md) derives a discrete dissipation identity for the matched design. [Irregular fixed-gain sampling](transport/AUXILIARY_CASCADE.md) gives an exact common-quadratic condition and a rational switching counterexample to the sufficient gain rule in Wang–Tayebi's preprint.

The fixed interval certificate and the newer analytic constructions are distinct witnesses. The analytic notes are research drafts pending independent review. The packet results use the sensor and observability assumptions stated in the notes.

## Reproduce

Use Python 3.13. Use a C++17 compiler available as g++. The interval primitives require IEEE-754 binary64, round to nearest with gradual underflow, and disabled fast-math and contraction. The verifier writes certificate_output.npz locally. Install GNU g++ on Windows through a native toolchain such as MinGW-w64.

```powershell
python -m pip install -r requirements.txt
python verify.py
python transport/verify_nominal_rotating_waves.py
python transport/verify_irregular_sampling.py
python transport/benchmark_transport.py
```

The rotating-wave and irregular-sampling checks use rational arithmetic. The transport benchmark combines exact identities with synthetic simulations and writes `transport/benchmark.csv`. `python transport/check_nominal_fold_shooting.py` gives a supplementary floating-point continuation check.

## Citation and evidence

The Windows run passed all 256 flow and derivative enclosures. The preconditioned shooting contraction bound was below $3.564\times10^{-5}$ and the discrete Lyapunov residual bound was below $0.011670$.

Use [v0.1.0](https://github.com/LostPatrol/invariant-observer-counterexample/releases/tag/v0.1.0) and [CITATION.cff](CITATION.cff) for the original interval certificate. Cite the Git commit for the analytic notes and their verification scripts. Original materials in this repository are available under the [MIT License](LICENSE). Source excerpts in [SOURCES.md](SOURCES.md) retain their original attribution.

[research-commitment.sha256](research-commitment.sha256) records the original release's SHA-256 commitment. Compare the supplied manifest's hash with that release, then hash each supplied file and compare it with its manifest entry.
