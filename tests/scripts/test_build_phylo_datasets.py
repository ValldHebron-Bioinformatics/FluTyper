"""Tests for scripts/build_phylo_datasets.py."""
import sys
import tempfile
import unittest
from pathlib import Path

import pandas

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "scripts"))

from build_phylo_datasets import build_all, classify, own_record_id, read_calls  # noqa: E402

META_HEADER = ("ID,DATE,LOCATION,COUNTRY,HOST,SUBTYPE,PATHOGENICITY,CLADE,GENOTYPE,"
               "AGE GROUP,SEX,ORIGINATING_LAB")

# id, pathogenicity, clade — the call column lives in the pathotype table below
CONTEXT = [
    ("EPI_ISL_20060001", "HPAI", "2.3.4.4b"),
    ("EPI_ISL_20060002", "HPAI", "2.3.4.4b"),
    ("EPI_ISL_20060003", "LPAI", ""),
    ("EPI_ISL_20060004", "LPAI", ""),
    ("EPI_ISL_20060005", "", ""),          # blank field, resolved by the call
    ("EPI_ISL_20060006", "", ""),          # blank field, no call -> UNKNOWN
    ("EPI_ISL_20060007", "HPAI", "2.3.4.4b"),
    ("EPI_ISL_20060008", "HPAI", ""),      # field says HPAI, the call says LPAI
]
# the cleavage read per sample, as scripts/ha_cleavage_site.py writes it
CALLS = {"EPI_ISL_20060005": "LPAI", "EPI_ISL_20060008": "LPAI", "25CR6244": "LPAI"}
FOCUS = "25CR6244"
FOCUS_SEGMENTS = ["HA", "PB2", "PB1", "NP", "MP", "NS"]


def fasta_headers(path):
    with open(path) as fh:
        return [line[1:].strip() for line in fh if line.startswith(">")]


def write_fixture(tmp, context):
    """Write the four inputs build_all() reads into tmp; returns their paths."""
    meta = tmp / "gisaid_meta.csv"
    with open(meta, "w") as fh:
        fh.write(META_HEADER + "\n")
        for iid, patho, clade in context:
            fh.write(f"{iid},2025-07-01,Malmo,Sweden,Mallard,A / H5N3,{patho},{clade},,,,Some Lab\n")

    patho_csv = tmp / "ha_cleavage.csv"
    with open(patho_csv, "w") as fh:
        fh.write("ID,cleavage_motif,pathotype_cleavage,basic_p1_p5,cleavage_reason\n")
        for sid, call in CALLS.items():
            fh.write(f"{sid},PQRETR/GLF,{call},2,monobasic cleavage site\n")

    gisaid_fasta = tmp / "gisaid.fasta"
    with open(gisaid_fasta, "w") as fh:
        for iid, _, _ in context:
            for seg in ("HA", "NP"):
                fh.write(f">{iid}|{seg}|2025-07-01|A/Mallard/Sweden/{iid}/2025|Some_Lab\nACGT\n")

    own_fasta = tmp / "own.fasta"
    with open(own_fasta, "w") as fh:
        for seg in FOCUS_SEGMENTS:
            fh.write(f">{FOCUS}_{seg}_H5N3_Avian_A/Mallard/Netherlands/OM_17/2018_EPI_ISL_19613905\nACGT\n")

    own_meta = tmp / "own_meta.csv"
    with open(own_meta, "w") as fh:
        fh.write("ID, DATE, LOCATION\n25CR6244, 2025-11-26, Barcelona\n")

    return meta, patho_csv, gisaid_fasta, own_fasta, own_meta


class TestClassify(unittest.TestCase):
    """classify() follows the HA cleavage site read, which is a reading of the sequence."""

    def test_the_cleavage_read_wins_over_the_gisaid_field(self):
        row = {"ID": "EPI_ISL_1", "PATHOGENICITY": "HPAI", "CLADE": "2.3.4.4b"}
        self.assertEqual(classify(row, {"EPI_ISL_1": "LPAI"}), "LPAI")

    def test_blank_gisaid_field_is_resolved_by_the_cleavage_read(self):
        row = {"ID": "EPI_ISL_2", "PATHOGENICITY": "", "CLADE": ""}
        self.assertEqual(classify(row, {"EPI_ISL_2": "LPAI"}), "LPAI")

    def test_no_read_and_no_field_is_unknown_never_assumed(self):
        row = {"ID": "EPI_ISL_3", "PATHOGENICITY": "", "CLADE": ""}
        self.assertEqual(classify(row, {}), "UNKNOWN")

    def test_an_indeterminate_read_falls_back_to_the_gisaid_field(self):
        row = {"ID": "EPI_ISL_4", "PATHOGENICITY": "HPAI", "CLADE": "2.3.4.4b"}
        self.assertEqual(classify(row, {"EPI_ISL_4": "indeterminate"}), "HPAI")

    def test_an_indeterminate_read_with_no_field_is_unknown_not_lpai(self):
        row = {"ID": "EPI_ISL_5", "PATHOGENICITY": "", "CLADE": ""}
        self.assertEqual(classify(row, {"EPI_ISL_5": "indeterminate"}), "UNKNOWN")

    def test_a_blank_read_does_not_override_the_gisaid_field(self):
        row = {"ID": "EPI_ISL_6", "PATHOGENICITY": "HPAI", "CLADE": "2.3.4.4b"}
        self.assertEqual(classify(row, {"EPI_ISL_6": ""}), "HPAI")


class TestBuild(unittest.TestCase):
    """build_all() over a fixture where no isolate is both LPAI and clade 2.3.4.4b."""

    n_clade_2344b = 3

    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        tmp = Path(cls.tmp.name)
        cls.outdir = tmp / "out"
        paths = write_fixture(tmp, CONTEXT)
        cls.counts = build_all(*[str(p) for p in paths], FOCUS, str(cls.outdir))
        cls.report = (cls.outdir / "dataset_report.txt").read_text()

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def test_focus_sample_is_in_every_dataset(self):
        for ds in ("lpai", "hpai", "combined"):
            ids = {h.split("_")[0] for h in fasta_headers(self.outdir / f"{ds}.fasta")}
            self.assertIn("25CR6244", ids)

    def test_focus_keeps_all_six_of_its_segments_in_every_dataset(self):
        for ds in ("lpai", "hpai", "combined"):
            segs = [h.split("_")[1] for h in fasta_headers(self.outdir / f"{ds}.fasta")
                    if h.startswith("25CR6244_")]
            self.assertEqual(sorted(segs), sorted(FOCUS_SEGMENTS))

    def test_hpai_dataset_is_every_2344b_isolate(self):
        self.assertEqual(self.counts["hpai"]["context"], self.n_clade_2344b)

    def test_lpai_dataset_uses_the_call_over_the_gisaid_field(self):
        ids = {h.split("|")[0] for h in fasta_headers(self.outdir / "lpai.fasta")
               if h.startswith("EPI_ISL_")}
        self.assertEqual(ids, {"EPI_ISL_20060003", "EPI_ISL_20060004",
                               "EPI_ISL_20060005", "EPI_ISL_20060008"})

    def test_combined_is_the_union_of_both_contexts(self):
        self.assertEqual(self.counts["combined"]["context"],
                         self.counts["lpai"]["context"] + self.counts["hpai"]["context"])

    def test_unknown_isolates_are_listed_not_silently_dropped(self):
        self.assertIn("UNKNOWN", self.report)
        self.assertIn("EPI_ISL_20060006", self.report)

    def test_an_unknown_isolate_without_the_clade_is_in_no_dataset(self):
        for ds in ("lpai", "hpai", "combined"):
            headers = " ".join(fasta_headers(self.outdir / f"{ds}.fasta"))
            self.assertNotIn("EPI_ISL_20060006", headers)

    def test_the_report_says_unknown_means_no_pathotype_call_not_excluded(self):
        # HPAI membership is by clade, so an isolate with no pathotype call but clade
        # 2.3.4.4b does belong to the HPAI dataset. The report must not claim otherwise.
        self.assertIn("no pathotype call", self.report)
        self.assertNotIn("in no dataset", self.report)

    def test_focus_metadata_row_carries_its_own_called_pathotype(self):
        meta = pandas.read_csv(self.outdir / "lpai_metadata.csv", keep_default_na=False)
        row = meta[meta["ID"] == FOCUS].iloc[0]
        self.assertEqual(row["PATHOGENICITY"], "LPAI")
        self.assertEqual(row["DATE"], "2025-11-26")
        self.assertEqual(row["LOCATION"], "Barcelona")

    def test_context_metadata_carries_the_pathotype_the_dataset_was_built_on(self):
        # EPI_ISL_20060008: the GISAID field says HPAI, the cleavage read says LPAI. The tree is
        # coloured from this column, so it must show the call the membership used.
        meta = pandas.read_csv(self.outdir / "lpai_metadata.csv", keep_default_na=False)
        row = meta[meta["ID"] == "EPI_ISL_20060008"].iloc[0]
        self.assertEqual(row["PATHOGENICITY"], "LPAI")

    def test_the_report_counts_what_each_pathotype_call_was_based_on(self):
        # 2 by cleavage read (20060005, 20060008), 5 by the GISAID field, 1 left UNKNOWN
        self.assertIn("cleavage read 2, GISAID field 5, UNKNOWN 1", self.report)

    def test_every_dataset_metadata_has_the_pipeline_header(self):
        for ds in ("lpai", "hpai", "combined"):
            meta = pandas.read_csv(self.outdir / f"{ds}_metadata.csv")
            self.assertEqual(list(meta.columns), META_HEADER.split(","))

    def test_metadata_and_fasta_cover_the_same_samples(self):
        for ds in ("lpai", "hpai", "combined"):
            meta_ids = set(pandas.read_csv(self.outdir / f"{ds}_metadata.csv")["ID"])
            fasta_ids = {h.split("|")[0] if h.startswith("EPI_ISL_") else h.split("_")[0]
                         for h in fasta_headers(self.outdir / f"{ds}.fasta")}
            self.assertEqual(meta_ids, fasta_ids)


class TestBuildWithUnknownInClade(unittest.TestCase):
    """An isolate with no pathotype call but clade 2.3.4.4b is still HPAI context."""

    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        tmp = Path(cls.tmp.name)
        cls.outdir = tmp / "out"
        # blank Pathogenicity, clade recorded, and no cleavage read for it
        context = CONTEXT + [("EPI_ISL_20060010", "", "2.3.4.4b")]
        paths = write_fixture(tmp, context)
        cls.counts = build_all(*[str(p) for p in paths], FOCUS, str(cls.outdir))
        cls.report = (cls.outdir / "dataset_report.txt").read_text()

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def test_it_is_in_the_hpai_dataset(self):
        ids = {h.split("|")[0] for h in fasta_headers(self.outdir / "hpai.fasta")
               if h.startswith("EPI_ISL_")}
        self.assertIn("EPI_ISL_20060010", ids)

    def test_it_is_not_in_the_lpai_dataset(self):
        ids = {h.split("|")[0] for h in fasta_headers(self.outdir / "lpai.fasta")
               if h.startswith("EPI_ISL_")}
        self.assertNotIn("EPI_ISL_20060010", ids)

    def test_the_report_counts_it_among_the_unknown_that_are_still_hpai_context(self):
        self.assertIn("EPI_ISL_20060010", self.report)
        self.assertIn("1 of them carry clade 2.3.4.4b", self.report)


class TestBuildWithOverlap(unittest.TestCase):
    """An isolate that is both LPAI and clade 2.3.4.4b belongs to both contexts."""

    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        tmp = Path(cls.tmp.name)
        cls.outdir = tmp / "out"
        context = CONTEXT + [("EPI_ISL_20060009", "", "2.3.4.4b")]
        calls = dict(CALLS, **{"EPI_ISL_20060009": "LPAI"})
        paths = list(write_fixture(tmp, context))
        with open(paths[1], "w") as fh:   # rewrite the cleavage table with the extra read
            fh.write("ID,cleavage_motif,pathotype_cleavage,basic_p1_p5,cleavage_reason\n")
            for sid, call in calls.items():
                fh.write(f"{sid},PQRETR/GLF,{call},2,monobasic cleavage site\n")
        cls.counts = build_all(*[str(p) for p in paths], FOCUS, str(cls.outdir))

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def test_overlapping_isolate_is_in_both_contexts(self):
        self.assertEqual(self.counts["lpai"]["context"], 5)
        self.assertEqual(self.counts["hpai"]["context"], 4)

    def test_combined_counts_it_once(self):
        self.assertEqual(self.counts["combined"]["context"], 8)
        self.assertEqual(self.counts["overlap"], 1)

class TestOwnRecordId(unittest.TestCase):
    """Our own headers put the segment after the sample ID, but the ID may itself contain '_'."""

    def test_the_segment_suffix_is_cut_off(self):
        self.assertEqual(own_record_id("25CR6244_HA_H5N3_Avian_A/Mallard/NL/2018", "25CR6244"),
                         "25CR6244")

    def test_a_sample_id_containing_an_underscore_is_kept_whole(self):
        self.assertEqual(own_record_id("25CR_6244_HA_H5N3_Avian_A/Mallard/NL/2018", "25CR_6244"),
                         "25CR_6244")

    def test_a_different_sample_still_splits_at_the_first_underscore(self):
        self.assertEqual(own_record_id("25CR9999_HA_H5N3", "25CR_6244"), "25CR9999")

    def test_without_a_known_id_it_splits_at_the_first_underscore(self):
        self.assertEqual(own_record_id("25CR6244_HA_H5N3"), "25CR6244")


class TestFocusWithUnderscoreInItsId(unittest.TestCase):
    """A focus sample whose ID contains '_' must still be found in its own FASTA."""

    focus = "25CR_6244"

    def test_the_focus_is_found_and_keeps_every_segment(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            paths = list(write_fixture(tmp, CONTEXT))
            own_fasta = tmp / "own_underscore.fasta"
            with open(own_fasta, "w") as fh:
                for seg in FOCUS_SEGMENTS:
                    fh.write(f">{self.focus}_{seg}_H5N3_Avian_A/Mallard/NL/OM_17/2018\nACGT\n")
            own_meta = tmp / "own_meta_underscore.csv"
            own_meta.write_text(f"ID, DATE, LOCATION\n{self.focus}, 2025-11-26, Barcelona\n")
            paths[3], paths[4] = own_fasta, own_meta
            outdir = tmp / "out_underscore"
            counts = build_all(*[str(x) for x in paths], self.focus, str(outdir))

            self.assertEqual(counts["combined"]["total"],
                             counts["combined"]["context"] + 1)
            headers = fasta_headers(outdir / "combined.fasta")
            segs = [h.split("_")[2] for h in headers if h.startswith(f"{self.focus}_")]
            self.assertEqual(sorted(segs), sorted(FOCUS_SEGMENTS))
            report = (outdir / "dataset_report.txt").read_text()
            self.assertIn(f"{len(FOCUS_SEGMENTS)} segments", report)


class TestWrappedFocusFasta(unittest.TestCase):
    """The segment count in the report counts records, not lines: a wrapped FASTA is still 6."""

    def test_wrapped_sequence_lines_do_not_inflate_the_segment_count(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            paths = list(write_fixture(tmp, CONTEXT))
            wrapped = tmp / "own_wrapped.fasta"
            with open(wrapped, "w") as fh:
                for seg in FOCUS_SEGMENTS:
                    fh.write(f">{FOCUS}_{seg}_H5N3_Avian_A/Mallard/NL/2018\n")
                    fh.write("ACGTACGTAC\nGTACGTACGT\nACGT\n")
            paths[3] = wrapped
            outdir = tmp / "out_wrapped"
            build_all(*[str(x) for x in paths], FOCUS, str(outdir))
            report = (outdir / "dataset_report.txt").read_text()
        self.assertIn(f"{len(FOCUS_SEGMENTS)} segments", report)


class TestBareAccessionInTheMetadata(unittest.TestCase):
    """GISAID writes the bare number in its export but the prefixed form in the FASTA headers."""

    def test_a_bare_accession_still_finds_its_sequence(self):
        bare = [(iid.replace("EPI_ISL_", ""), patho, clade) for iid, patho, clade in CONTEXT]
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            paths = list(write_fixture(tmp, CONTEXT))
            meta = tmp / "gisaid_meta_bare.csv"
            with open(meta, "w") as fh:
                fh.write(META_HEADER + "\n")
                for iid, patho, clade in bare:
                    fh.write(f"{iid},2025-07-01,Malmo,Sweden,Mallard,A / H5N3,{patho},"
                             f"{clade},,,,Some Lab\n")
            paths[0] = meta
            outdir = tmp / "out_bare"
            counts = build_all(*[str(x) for x in paths], FOCUS, str(outdir))
        self.assertEqual(counts["no_sequence"], [])
        self.assertEqual(counts["combined"]["context"], len(CONTEXT) - 1)


class TestReadCalls(unittest.TestCase):
    def test_a_bare_accession_in_the_cleavage_table_matches_its_prefixed_form(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "c.csv"
            path.write_text("ID,pathotype_cleavage\n20060005,LPAI\n25CR6244,LPAI\n")
            calls = read_calls(str(path))
        self.assertEqual(calls.get("EPI_ISL_20060005"), "LPAI")
        self.assertEqual(calls.get("25CR6244"), "LPAI")


if __name__ == "__main__":
    unittest.main()
