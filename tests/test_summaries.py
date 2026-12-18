"""Regression tests for marker selection from paired GCTA files."""
import io
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "growth-architecture/regional"))
from from_summary import select

HEADER = b"Chr SNP bp A1 A2 Freq b se p\n"
MARKERS = b"1:10:A:C\n1:20:C:T\n1:30:T:C\n1:40:T:G\n"


def table(pvalues):
    result = bytearray(HEADER)
    for snp, p in zip(MARKERS.decode().splitlines(), pvalues):
        chrom, pos, ref, alt = snp.split(":")
        result.extend(f"{chrom} {snp} {pos} {ref} {alt} 0.3 1.2 0.4 {p}\n".encode())
    return bytes(result)


BW = table([0.25, 0.05, 0.4, 0.2])
BL = table([0.25, 0.2, 0.03, 0.8])


def run(bw=BW, bl=BL, markers=MARKERS):
    return list(select(io.BytesIO(markers), io.BytesIO(bw), io.BytesIO(bl), 4))


class Selection(unittest.TestCase):
    def test_union_and_strict_boundary(self):
        rows = run()
        self.assertEqual([r[2] for r in rows], ["20", "30", "40"])
        self.assertEqual([r[-2:] for r in rows], [[1, 0], [0, 1], [0, 0]])

    def test_invalid_inputs(self):
        for kw in [dict(bl=BL.replace(b"T C 0.3", b"C T 0.3")),
                   dict(bw=BW.replace(b"0.05", b"nan")),
                   dict(markers=MARKERS.split(b"1:40")[0]),
                   dict(bl=BL.replace(b"1:20:C:T", b"1:21:C:T"))]:
            with self.subTest(kw=kw), self.assertRaises(ValueError):
                run(**kw)


if __name__ == "__main__":
    unittest.main()
