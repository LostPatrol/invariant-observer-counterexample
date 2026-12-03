"""Tie the exported binary64 bounds to the rational caps checked by Lean."""

from fractions import Fraction
from pathlib import Path
import re

import numpy as np


def main():
    """Compare the freshly created interval outputs with exact rational caps."""
    folder = Path(__file__).resolve().parent
    lean_source = (folder.parent / "formal" / "ProofBridges.lean").read_text(encoding="utf-8")
    list_literal = re.search(r"def blockBounds[^\n]*\n\s*\[([\d,\s]+)\]\.map", lean_source)
    if list_literal is None:
        raise ValueError("could not identify the explicit Lean block bounds")
    denomin = 10**6  # The Lean list's decimal scaling.
    caps = [Fraction(int(x.strip()), denomin) for x in list_literal[1].split(",")]
    with np.load(folder / "parameter-box-output.npz", allow_pickle=False) as result:
        exact = lambda name: Fraction(float(result[name]))
        blocks = [Fraction(float(value)) for value in result["squared_block_gains"]]
        if not (exact("qbound") < Fraction(377447, 10**6)
                and exact("eta") < Fraction(2953829, 10**13)
                and exact("state_radius") == Fraction(1, 2**21)
                and exact("parameter_radius") == Fraction(1, 2**27)):
            raise ArithmeticError("reported radii or inward bounds exceed the Lean caps")
    if len(blocks) != 16 or len(caps) != 16:
        raise ValueError("expected sixteen blocks")
    if any(bound > cap for bound, cap in zip(blocks, caps, strict=True)):
        raise ArithmeticError("a reported block gain exceeded the formal rational cap")
    print("PASS: binary64 shooting margins and all 16 block gains are below the Lean rational caps.")


if __name__ == "__main__":
    main()
