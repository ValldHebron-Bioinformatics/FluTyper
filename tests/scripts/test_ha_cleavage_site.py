"""Tests for scripts/ha_cleavage_site.py.

The motifs used here are the ones FluTyper's own protein output gives for this protocol's
samples: an H5 clade 2.3.4.4b HPAI virus ends HA1 with ...SPLREKRRKR and an H5 LPAI virus
with ...LRNVPQRETR, both followed by HA2 starting GLFGA.
"""
import sys
import unittest
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "scripts"))

from ha_cleavage_site import h_subtype, read_cleavage, read_subtypes  # noqa: E402

HPAI_HA1 = "MEKIVLLLAIVSPLREKRRKR"
LPAI_HA1 = "MEKIVLLLAIVLRNVPQRETR"
HA2 = "GLFGAIAGFIE"


class TestReadCleavage(unittest.TestCase):
    def test_polybasic_motif_is_hpai(self):
        out = read_cleavage(HPAI_HA1, HA2)
        self.assertEqual(out["call"], "HPAI")
        self.assertTrue(out["motif"].endswith("/GLF"), out["motif"])
        self.assertIn("REKRRKR", out["motif"])

    def test_monobasic_motif_is_lpai(self):
        out = read_cleavage(LPAI_HA1, HA2)
        self.assertEqual(out["call"], "LPAI")
        self.assertIn("PQRETR", out["motif"])

    def test_a_furin_consensus_with_three_basics_is_hpai(self):
        # R-X-K/R-R immediately before the junction is the furin site, even with fewer basics
        out = read_cleavage("MEKIVLLLAIVPQRETRGKR", HA2)
        self.assertEqual(out["call"], "HPAI")

    def test_missing_ha1_is_indeterminate_not_lpai(self):
        out = read_cleavage("", HA2)
        self.assertEqual(out["call"], "indeterminate")
        self.assertEqual(out["motif"], "")

    def test_missing_ha2_anchor_is_indeterminate(self):
        out = read_cleavage(HPAI_HA1, "")
        self.assertEqual(out["call"], "indeterminate")
        self.assertIn("anchor", out["reason"])

    def test_wrong_ha2_anchor_is_indeterminate(self):
        out = read_cleavage(HPAI_HA1, "MKTIIALSYI")
        self.assertEqual(out["call"], "indeterminate")
        self.assertIn("anchor", out["reason"])

    def test_an_unresolved_residue_in_the_motif_is_indeterminate(self):
        out = read_cleavage("MEKIVLLLAIVSPLREKRXKR", HA2)
        self.assertEqual(out["call"], "indeterminate")
        self.assertIn("X", out["reason"])

    def test_a_gap_in_the_motif_is_indeterminate(self):
        out = read_cleavage("MEKIVLLLAIVSPLREK-RKR", HA2)
        self.assertEqual(out["call"], "indeterminate")

    def test_trailing_stop_and_gaps_are_stripped_before_reading(self):
        out = read_cleavage(HPAI_HA1 + "*--", HA2)
        self.assertEqual(out["call"], "HPAI")

    def test_an_ha1_too_short_to_hold_a_motif_is_indeterminate(self):
        out = read_cleavage("KR", HA2)
        self.assertEqual(out["call"], "indeterminate")

    def test_the_basic_count_is_reported(self):
        self.assertEqual(read_cleavage(HPAI_HA1, HA2)["basic_p1_p5"], 5)
        self.assertEqual(read_cleavage(LPAI_HA1, HA2)["basic_p1_p5"], 2)

    def test_a_non_basic_p1_is_indeterminate(self):
        # the cleavage P1 residue is an arginine in every readable HA; anything else means the
        # junction was not where the alignment put it
        out = read_cleavage("MEKIVLLLAIVLRNVPQRETQ", HA2)
        self.assertEqual(out["call"], "indeterminate")


class TestSubtypeGating(unittest.TestCase):
    """The WOAH/EFSA cleavage-site criterion is defined for H5 and H7 only."""

    def test_h5_is_called_as_before(self):
        self.assertEqual(read_cleavage(HPAI_HA1, HA2, subtype="H5N1")["call"], "HPAI")
        self.assertEqual(read_cleavage(LPAI_HA1, HA2, subtype="H5N3")["call"], "LPAI")

    def test_h7_is_in_scope_too(self):
        self.assertEqual(read_cleavage(LPAI_HA1, HA2, subtype="H7N7")["call"], "LPAI")

    def test_a_monobasic_h13_is_not_lpai(self):
        out = read_cleavage(LPAI_HA1, HA2, subtype="H13N2")
        self.assertEqual(out["call"], "not applicable")
        self.assertIn("H13", out["reason"])

    def test_a_polybasic_non_h5_h7_is_not_called_hpai_either(self):
        # the criterion does not apply in either direction
        self.assertEqual(read_cleavage(HPAI_HA1, HA2, subtype="H4N6")["call"], "not applicable")

    def test_the_motif_is_still_reported_so_the_site_stays_auditable(self):
        out = read_cleavage(LPAI_HA1, HA2, subtype="H13N2")
        self.assertEqual(out["motif"], "RNVPQRETR/GLF")   # MOTIF_FLANK = 9 HA1 residues

    def test_no_subtype_reads_exactly_as_before(self):
        # an absent inferred_subtypes.csv must not turn every sample into 'not applicable'
        for subtype in (None, "", "HxNx", "HxN1"):
            self.assertEqual(read_cleavage(LPAI_HA1, HA2, subtype=subtype)["call"], "LPAI",
                             f"subtype {subtype!r} should not gate the call")

    def test_an_unreadable_sequence_still_reports_the_data_problem(self):
        out = read_cleavage("", HA2, subtype="H13N2")
        self.assertEqual(out["call"], "indeterminate")
        self.assertEqual(out["reason"], "no HA1 protein")


class TestHSubtype(unittest.TestCase):
    def test_the_h_number_is_extracted_from_the_usual_spellings(self):
        for label, expected in [("H5N1", "H5"), ("A / H5N1", "H5"), ("H5Nx", "H5"),
                                ("h13n2", "H13"), ("H5N1(HPAI)", "H5")]:
            self.assertEqual(h_subtype(label), expected, label)

    def test_an_undetermined_h_is_none_not_a_subtype(self):
        for label in ("HxNx", "HxN1", "", None):
            self.assertIsNone(h_subtype(label), label)


class TestFurinConsensus(unittest.TestCase):
    """R-X-K/R-R as written: R at P4, K or R at P2, R at P1."""

    def test_a_real_consensus_is_named_in_the_reason(self):
        out = read_cleavage("MEKIVLLLAIVSPLREKRRKR", HA2, subtype="H5N1")
        self.assertIn("furin consensus", out["reason"])

    def test_a_k_at_p1_is_not_the_consensus_but_is_still_hpai_by_count(self):
        # ...RERRKK: 4 basic residues, so HPAI, but P1 is K and P4 is R-X-K/R-K, not the motif
        out = read_cleavage("MEKIVLLLAIVSPLRERRKK", HA2, subtype="H5N1")
        self.assertEqual(out["call"], "HPAI")
        self.assertNotIn("furin consensus", out["reason"])

    def test_the_consensus_never_decides_a_call_on_its_own(self):
        # any R-X-K/R-R site already has at least 3 basic residues in P1-P5
        out = read_cleavage("MEKIVLLLAIVSPLREKRRKR", HA2, subtype="H5N1")
        self.assertGreaterEqual(out["basic_p1_p5"], 3)


class TestReadSubtypes(unittest.TestCase):
    def test_a_missing_file_yields_no_subtypes_rather_than_failing(self):
        self.assertEqual(read_subtypes("/nonexistent/results/dir"), {})

    def test_the_subtype_detection_table_is_read(self):
        import tempfile
        with tempfile.TemporaryDirectory() as tmp:
            Path(tmp, "inferred_subtypes.csv").write_text(
                "Sample_ID,inferred_subtype,pathotype\n25CR6244,H5N1,HPAI\nEPI_ISL_1,H13N2,\n")
            got = read_subtypes(tmp)
        self.assertEqual(got, {"25CR6244": "H5N1", "EPI_ISL_1": "H13N2"})


if __name__ == "__main__":
    unittest.main()
