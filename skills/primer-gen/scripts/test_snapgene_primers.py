"""Behavioral tests with synthetic DNA records, no user data or network needed."""

from pathlib import Path
import struct
import tempfile
import unittest

from Bio.Seq import reverse_complement

import snapgene_primers as sg
from primertools import read_sequence_file

A = "ACTGgtTGGaTcagCGTCGGtAC"
B = "TggAcCGTCAgCaGTGaCgAtGc"
C = "CGTgCTaCgTGCaCAgGTcAcCT"
ORDER = [("pF", A.upper(), None, ""), ("pR", reverse_complement(B.upper()), None, "")]


def packet(k, data):
    return struct.pack(">BI", k, len(data)) + data


def fixture(seq=A + B + C, circular=True, primers=None):
    data = packet(9, struct.pack(">8sHHH", b"SnapGene", 1, 15, 19))
    data += packet(0, bytes([int(circular)]) + seq.encode("ascii"))
    data += packet(
        10,
        b'<Features><Feature name="old" type="misc_feature"><Segment range="3-9" color="#65a977"/></Feature></Features>',
    )
    if primers is not None:
        data += packet(5, primers)
    data += packet(
        20,
        b'<StrandColors><TopStrand><ColorRange range="2..9" colors="red"/></TopStrand></StrandColors>',
    )
    return data


class Preserve(unittest.TestCase):
    def test_new_primer_packet_and_case(self):
        for px in (None, b"<Primers/>", b'<Primers nextValidID="0"></Primers>'):
            raw = fixture(primers=px)
            out, _, _ = sg.plan(raw, ORDER)
            ps, added = sg.verify(raw, out, ORDER)
            self.assertEqual(len(added), 2)
            self.assertEqual([p.sequence for p in ps], [A, reverse_complement(B)])
            self.assertEqual(
                b"".join(c for c in sg.packets(out) if c[0] != 5),
                b"".join(c for c in sg.packets(raw) if c[0] != 5),
            )
            self.assertEqual(sg.plan(out, ORDER)[0], out)

    def test_keep_prior_records(self):
        old = b'<Primer recentID="2" name="keep" sequence="AGTAG"/>'
        px = b'<Primers recycledIDs="1,0" nextValidID="3">' + old + b"</Primers>"
        raw = fixture(primers=px)
        out, _, _ = sg.plan(raw, ORDER)
        sg.verify(raw, out, ORDER)
        self.assertIn(old, out)
        self.assertIn(b'<Primer recentID="3" name="pF"', out)
        self.assertIn(b'nextValidID="5"', out)
        with self.assertRaisesRegex(ValueError, "conflict"):
            sg.plan(out, [("pF", B.upper(), None, "")])

    def test_preservation_failure(self):
        raw = fixture()
        out = sg.plan(raw, ORDER)[0]
        for old, new in [(b"red", b"tan"), (b"#65", b"#44"), (b"ACTGg", b"ACTGG"), (b"pR", b"pX")]:
            with self.assertRaises(ValueError):
                sg.verify(raw, out.replace(old, new, 1), ORDER)
        with self.assertRaises(ValueError):
            sg.plan(raw[:-1], ORDER)

    def test_origin_wrap(self):
        span = C[-11:] + A[:14]
        for strand, x in [("+", span), ("-", reverse_complement(span))]:
            orders = [("wrap", x.upper(), None, "")]
            out = sg.plan(fixture(), orders)[0]
            ps, _ = sg.verify(fixture(), out, orders)
            self.assertEqual(ps[0].strand, strand)
            self.assertEqual(ps[0].sequence, x)
            self.assertGreater(ps[0].start, ps[0].end)
            with self.assertRaises(ValueError):
                sg.plan(fixture(circular=False), orders)

    def test_coordinate_disambiguation(self):
        raw = fixture(A + A + B)
        with self.assertRaisesRegex(ValueError, "multiple sites"):
            sg.plan(raw, ORDER)
        with self.assertRaisesRegex(ValueError, "no full match"):
            sg.plan(raw, [("absent", C.upper(), None, "")])
        orders = [("specified", A.upper(), (len(A), 2 * len(A) - 1, "+"), "")]
        out = sg.plan(raw, orders)[0]
        sg.verify(raw, out, orders)
        with self.assertRaises(ValueError):
            sg.plan(raw, [("incorrect", A.upper(), (1, len(A), "+"), "")])

    def test_paths_and_readback(self):
        with tempfile.TemporaryDirectory() as tmp:
            src = Path(tmp) / "target.dna"
            dst = Path(tmp) / "target_primers.dna"
            table = Path(tmp) / "order.tsv"
            src.write_bytes(fixture())
            self.assertEqual(read_sequence_file(src), (A + B + C).upper())
            table.write_text(
                f"name\tsequence\tstart\tend\tstrand\tnote\np1\t{A}\t1\t{len(A)}\t+\tGC & Tm\n",
                encoding="utf-8-sig",
            )
            sg.run("add", src, dst, table)
            sg.run("check", src, dst, table)
            prev = dst.read_bytes()
            with self.assertRaises(FileExistsError):
                sg.run("add", src, dst, table)
            with self.assertRaises(ValueError):
                sg.run("add", src, src, table)
            self.assertEqual(src.read_bytes(), fixture())
            self.assertEqual(dst.read_bytes(), prev)
            table.write_text("p1\tTTTTTTTTTTTTTTTTTTTT\n")
            rejected = Path(tmp) / "invalid.dna"
            with self.assertRaises(ValueError):
                sg.run("add", src, rejected, table)
            self.assertFalse(rejected.exists())


if __name__ == "__main__":
    unittest.main()
