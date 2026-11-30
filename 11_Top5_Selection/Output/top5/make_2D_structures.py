#!/usr/bin/env python3
r"""
make_2D_structures.py
=====================
2D depictions of the five selected FABP4 (2NNQ) candidates together with the
co-crystal reference ligand T4B, labelled with the FABR naming convention.

Output  top5_2NNQ_2D_structures.png / .pdf  (same folder)

Usage
-----
    py -3 make_2D_structures.py
"""
from __future__ import annotations

import os
import sys

from rdkit import Chem
from rdkit.Chem import Draw, rdCoordGen
from rdkit.Chem.Draw import rdMolDraw2D

HERE = os.path.dirname(os.path.abspath(__file__))

# (display label, identifier, SMILES)
PANELS = [
    ("T4B", "co-crystal reference",
     "n1(nc(c(c2ccccc2)c1CC)c1ccccc1)c1ccccc1c1cc(OCC(O)O)ccc1"),
    ("FABR3", "R115, SilicoDock rank 1",
     "COC1CCN(Cc2cccc(Cn3c4c(c5cccc(C(=O)O)c53)CCCC4)c2)CC1"),
    ("FABR1", "R74, SilicoDock rank 2",
     "NC(=O)c1cccc(Cn2c3c(c4cccc(C(=O)O)c42)CCN(C2CCCC2)C3)c1"),
    ("FABR4", "R117, SilicoDock rank 3",
     "CN(C)CCCOc1cccc(Cn2c3c(c4cccc(C(=O)O)c42)CCCC3)c1"),
    ("R22", "SilicoDock rank 4",
     "CN1CCC(Oc2cccc(Cn3c4c(c5cccc(C(=O)O)c53)CCCC4)c2)CC1"),
    ("FABR2", "R96, SilicoDock rank 5",
     "CN1CCCCC1CCn1c2c(c3cccc(C(=O)O)c31)CCCCC2"),
]

NCOLS = 3
CELL = (520, 440)


def main() -> int:
    mols, legends = [], []
    for label, note, smi in PANELS:
        m = Chem.MolFromSmiles(smi)
        if m is None:
            print("  FAILED to parse %s" % label)
            return 1
        rdCoordGen.AddCoords(m)          # cleaner layout than Compute2DCoords
        mols.append(m)
        legends.append("%s  (%s)" % (label, note))

    nrows = -(-len(mols) // NCOLS)
    d = rdMolDraw2D.MolDraw2DCairo(CELL[0] * NCOLS, CELL[1] * nrows,
                                   CELL[0], CELL[1])
    o = d.drawOptions()
    o.legendFontSize = 26
    o.legendFraction = 0.16
    o.bondLineWidth = 2
    o.addStereoAnnotation = True
    d.DrawMolecules(mols, legends=legends)
    d.FinishDrawing()

    png = os.path.join(HERE, "top5_2NNQ_2D_structures.png")
    with open(png, "wb") as fh:
        fh.write(d.GetDrawingText())
    print("  -> %s" % os.path.basename(png))

    try:
        from PIL import Image
        img = Image.open(png).convert("RGB")
        pdf = os.path.join(HERE, "top5_2NNQ_2D_structures.pdf")
        img.save(pdf, "PDF", resolution=150.0)
        print("  -> %s" % os.path.basename(pdf))
    except Exception as exc:                                   # noqa: BLE001
        print("  (pdf not written: %s)" % exc)
    return 0


if __name__ == "__main__":
    sys.exit(main())
