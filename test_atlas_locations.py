import csv
import json
import tempfile
import unittest
from pathlib import Path

from build_atlas_locations import COLS, build

class LocationTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)

    def fixture(self, dataset, **patch):
        root = Path(self.tmp.name) / dataset
        root.mkdir()
        meta = dict(dataset_id=dataset, atlas="Synthetic atlas", source_release="1",
                    source_url="https://example.org/source", license_url="https://example.org/license",
                    species="NCBITaxon:9606", assay="synthetic-spatial", analysis_release="1",
                    method_url="https://example.org/method", publication="approved")
        meta.update(patch.pop("meta", {}))
        (root / "dataset.json").write_text(json.dumps(meta))
        row = dict(gene_id="HGNC:9999999", source_symbol="EXAMPLE1", tissue="Example organ",
                   tissue_id="", stage_label="7 PCW", native_region="Native region A", region_id="",
                   scope="section-level contrast", source_section="synthetic-section",
                   status="scored", metric="rank_biserial", value="0.25")
        row.update(patch)
        with (root / "observations.tsv").open("w", newline="") as f:
            writer = csv.DictWriter(f, delimiter="\t", fieldnames=COLS)
            writer.writeheader()
            writer.writerow(row)
        return root

    def test_adding_second_atlas_keeps_native_context_and_no_score_state(self):
        a = self.fixture("one")
        b = self.fixture("two", native_region="Different label", status="not_scored", metric="", value="")
        out = build([b, a])
        self.assertEqual(out, build([a, b]))
        rows = out["genes"]["HGNC:9999999"]
        self.assertEqual([r["dataset_id"] for r in rows], ["one", "two"])
        self.assertEqual([r["native_region"] for r in rows], ["Native region A", "Different label"])
        self.assertEqual([r["value"] for r in rows], [0.25, None])

    def test_nonapproved_rejected(self):
        with self.assertRaisesRegex(ValueError, "not been marked approved"):
            build([self.fixture("private", meta={"publication": "draft"})])

    def test_nonfinite_score_rejected(self):
        with self.assertRaisesRegex(ValueError, "not finite"):
            build([self.fixture("bad", value="NaN")])

    def test_nonscored_cannot_be_zero_filled(self):
        with self.assertRaisesRegex(ValueError, "cannot have a score"):
            build([self.fixture("bad", status="not_scored", value="0")])

    def test_duplicate_active_dataset_rejected(self):
        one = self.fixture("one")
        two = self.fixture("two", meta={"dataset_id": "one"})
        with self.assertRaisesRegex(ValueError, "duplicate dataset"):
            build([one, two])

if __name__ == "__main__":
    unittest.main()
