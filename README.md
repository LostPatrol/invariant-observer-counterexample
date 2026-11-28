# An Attracting Periodic Orbit of an Invariant Observer

Research by LostPatrol.

A computer-assisted example for the Bonnabel–Martin–Rouchon invariant observer uses anisotropic positive gains. An interval calculation certifies a nonconstant periodic orbit of period about $7.534$ s and transverse exponential attraction. An open basin gives failure of almost-global convergence for these gains under the broad interpretation of the arXiv conjecture.

The verifier checks 256 flow and derivative enclosures, a multiple-shooting contraction, and a positive discrete Lyapunov margin on the Poincaré section. The fixed binary64 shooting centers are proposals. The proof depends on the checked interval inequalities and their mathematical interpretation. Independent proof audit and full Lean verification remain pending.

[Mathematical specification and certificate](MATHEMATICS.md) · [Original conjecture and references](SOURCES.md)

## Reproduce

Use Python 3.13. Use a C++17 compiler available as g++. The interval primitives require IEEE-754 binary64, round to nearest with gradual underflow, and disabled fast-math and contraction. The verifier writes certificate_output.npz locally. Install GNU g++ on Windows through a native toolchain such as MinGW-w64.

```powershell
python -m pip install -r requirements.txt
python verify.py
```

## Citation and evidence

The Windows run passed all 256 flow and derivative enclosures. The preconditioned shooting contraction bound was below $3.564\times10^{-5}$ and the discrete Lyapunov residual bound was below $0.011670$.

Use the immutable release and [CITATION.cff](CITATION.cff) to cite this snapshot. Original materials in this repository are available under the [MIT License](LICENSE). Source excerpts in [SOURCES.md](SOURCES.md) retain their original attribution.

[research-commitment.sha256](research-commitment.sha256) records the SHA-256 digest of a retained research manifest. The manifest contains one UTF-8 LF-terminated entry per selected file, with its SHA-256 and relative path separated by two spaces. To verify a later disclosure, compare the supplied manifest's hash with this release, then hash each supplied file and compare it with its manifest entry. A match links the disclosed bytes to the digest recorded at release.
