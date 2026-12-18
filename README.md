# A periodic-orbit obstruction and common transport for invariant observers

The paper studies attracting periodic error in an invariant observer and a correction that transports attitude and velocity errors together.

- [Paper PDF](manuscript/manuscript.pdf) and [TeX source](manuscript/manuscript.tex)
- [Supplement PDF](manuscript/supplement.pdf) and [TeX source](manuscript/supplement.tex)

## Reproduce the checks

Run from the repository root with Python 3.13 and assertions enabled. Use a fresh virtual environment.

```sh
python -m pip install -r requirements.txt
python reproduction/verify_rounding_caps.py
python reproduction/verify_transport_tests.py
```

The rounding check compares the saved [parameter box](reproduction/parameter-box-output.npz) against rational caps. The transport script checks 48 held-rate cases, 36 storage identities and an anisotropic correction example. The longer calculations below recompute interval enclosures from the frozen inputs.

### Recompute the interval enclosures

Use a fresh checkout with a C++17 compiler available as `g++`. The first command replaces the supplied parameter box. Run the cap check again after the replacement. The shared [interval arithmetic](reproduction/inputs/frozen/verify.py) and [Taylor kernel](reproduction/inputs/frozen/interval_taylor.cpp) are included.

```powershell
python reproduction/verify_parameter_box.py --baseline reproduction
python reproduction/verify_rounding_caps.py
python reproduction/verify_section_continuation.py --baseline reproduction --trial '16,18,18,13,16,18,22,26,19' --slabs 8 --blocks 2 --return-method split --balance 2 --field-degrees '0.0000245' '0.0000434' '0.0000229'
python reproduction/verify_low_damping_spin.py --baseline reproduction
```

## Build the PDFs

Use TeX Live with pdfLaTeX.

In [manuscript](manuscript) run

```sh
pdflatex manuscript.tex
bibtex manuscript
pdflatex manuscript.tex
pdflatex manuscript.tex

pdflatex supplement.tex
bibtex supplement
pdflatex supplement.tex
pdflatex supplement.tex
```

[Original papers and statements](SOURCES.md)

## Lean checks

From [formal](formal), use Lean 4.36.0 and the pinned Mathlib revision.

```sh
lake exe cache get
lake build
```

The Lean file checks implications of the interval estimates. The C++ runs supply the numerical enclosures.
