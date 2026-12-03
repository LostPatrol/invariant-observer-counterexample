# A periodic-orbit obstruction and common transport for invariant observers

## Manuscripts

- [manuscript PDF](manuscript/manuscript.pdf) and [TeX source](manuscript/manuscript.tex)
- [supplement PDF](manuscript/supplement.pdf) and [TeX source](manuscript/supplement.tex)

## Reproduction

Install the Python dependencies in `requirements.txt`. Run `python reproduction/verify_rounding_caps.py` and `python reproduction/verify_transport_tests.py`. The first command checks the supplied `parameter-box-output.npz` certificate.

With a C++17 `g++` on your path, rerun the interval calculations from the repository root.

```powershell
python reproduction/verify_parameter_box.py --baseline reproduction
python reproduction/verify_section_continuation.py --baseline reproduction --trial '16,18,18,13,16,18,22,26,19' --slabs 8 --blocks 2 --return-method split --balance 2 --field-degrees '0.0000245' '0.0000434' '0.0000229'
python reproduction/verify_low_damping_spin.py --baseline reproduction
```

Lean sources are in `formal/`.

[Original papers and statements](SOURCES.md)
