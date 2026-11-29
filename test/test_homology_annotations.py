"""Run: python3 -B -m unittest discover -s test -p 'test_homology_annotations.py' -v

Ranking tests use the real CICERO code and tabular dependencies. BioPerl imports
are stubbed because ranking does not call them; BAM/assembly are not exercised.
"""
import csv
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import subprocess
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location("builder", ROOT / "src/scripts/build_common_mapping_evidence.py")
BUILDER = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(BUILDER)

# These modules are imported transitively by CiceroUtil, but never called by
# rank_SVs.pl. Keep all actual ranking, gene-name, and table-reading code intact.
BOOTSTRAP = r"""
BEGIN {
    $INC{'Bio/SeqIO.pm'} = 1;
    $INC{'Bio/DB/Sam.pm'} = 1;
    $INC{'Bio/DB/Sam/Constants.pm'} = 1;
    package Bio::DB::Sam::Constants;
    sub import { no strict 'refs'; *{caller() . '::RFLAGS'} = sub { die 'Unexpected BAM access in ranking test' }; }
}
my $script = shift @ARGV;
my $result = do $script;
die $@ if $@;
die "Cannot run $script: $!" unless defined $result;
"""


class HomologyTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory(prefix="cicero-homology-")
        self.addCleanup(self.tmp.cleanup)
        self.work = Path(self.tmp.name)
        self.env = dict(os.environ, LC_ALL="C", LANG="C", PYTHONDONTWRITEBYTECODE="1")
        self.libs = ["-I", str(ROOT / "src/perllib"), "-I", str(ROOT / "dependencies/lib/perl")]

    def write(self, name, text):
        path = self.work / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text)
        return str(path)

    def annotate(self, args, a="A", b="B", success=True):
        program = r"""use CiceroHomology; use JSON::PP;
my ($args, $a, $b) = @ARGV;
my $h = CiceroHomology->new(%{decode_json($args)});
print encode_json($h->annotate($a, $b));"""
        result = subprocess.run(["perl", *self.libs, "-e", program, json.dumps(args), a, b], env=self.env, text=True, capture_output=True)
        if not success:
            self.assertNotEqual(result.returncode, 0)
            return result.stderr
        self.assertEqual(result.returncode, 0, result.stderr)
        return json.loads(result.stdout)

    def test_missing_evidence(self):
        self.assertEqual(self.annotate({}), ["NA"] * 6)

    def test_labels_are_symmetric_and_distinct(self):
        pairs = self.write("pairs", "geneA\tgeneB\trelationship\nA\tB\tparalog\nB\tA\tparalog\nB\tA\tparent_pseudogene\n")
        self.assertEqual(self.annotate({"pairs": pairs}, "B", "A")[:2], ["paralog,parent_pseudogene", "A:B"])
        self.assertEqual(self.annotate({"pairs": pairs}, "X", "Y")[0], "none")

    def test_counts_zero_missing_aliases_and_alternatives(self):
        counts = self.write("counts", "geneA\tgeneB\tcount\nID_A\tB\t3\nB\tA\t3\nC\tB\t7\nX\tY\t0\n")
        mapping = self.write("map", "gene_id\tgene_symbol\nID_A\tA\n")
        args = {"common_mapping": counts, "gene_map": mapping}
        result = self.annotate(args, "A|C,A", "B")
        self.assertEqual(result[2:4], [7, "A:B=3,B:C=7"])
        self.assertEqual(self.annotate(args, "X", "Y")[2], 0)
        self.assertEqual(self.annotate(args, "X", "Z")[2], "NA")
        self.assertEqual(self.annotate(args, "A", "A")[2], "NA")

    def test_invalid_and_conflicting_inputs(self):
        for text in ("A\tB\t-1\n", "A\tB\t1.5\n", "A\tB\t2\nB\tA\t3\n", "A\tB\n"):
            with self.subTest(text=text):
                self.annotate({"common_mapping": self.write("counts", text)}, success=False)
        self.annotate({"pairs": self.write("pairs", "A\tB\tbad_label\n")}, success=False)
        self.annotate({"pairs": str(self.work / "absent")}, success=False)
        self.annotate({"gene_map": self.write("map", "ID\tA\nID\tB\n")}, success=False)

    def test_builder_counts_read_ends_once_and_emits_zeros(self):
        candidates = self.write("candidates", "geneA\tgeneB\nA|C\tB\nA\tA\n")
        reads = self.write("reads", "read_id\tgene_id\nr1/1\tA\nr1/1\tA\nr1/1\tB\nr1/2\tA\nr2/1\tA\nr2/2\tB\n")
        output = self.work / "counts"
        BUILDER.build(reads, candidates, output)
        self.assertEqual(output.read_text(), "geneA\tgeneB\tcount\nA\tB\t1\nB\tC\t0\n")

    def test_builder_normalizes_ids_before_counting(self):
        candidates = self.write("candidates", "geneA\tgeneB\nA\tB\n")
        reads = self.write("reads", "r1/1\tID_A\nr1/1\tA\nr1/1\tID_B\n")
        mapping = self.write("map", "gene_id\tgene_symbol\nID_A\tA\nID_B\tB\n")
        output = self.work / "counts"
        BUILDER.build(reads, candidates, output, mapping)
        self.assertEqual(output.read_text(), "geneA\tgeneB\tcount\nA\tB\t1\n")

    def test_builder_rejects_unsorted_and_malformed(self):
        candidates = self.write("candidates", "geneA\tgeneB\nA\tB\n")
        for text in ("z\tA\na\tB\n", "r\tA\nbad\n"):
            with self.subTest(text=text), self.assertRaises(ValueError):
                BUILDER.build(self.write("reads", text), candidates, self.work / "counts")
        self.assertFalse((self.work / "counts").exists())

    def test_real_ranking_regression(self):
        known = self.write("known", "TCF3\tPBX1\n")
        itds = self.write("itds", "")
        self.write("config/genome/test.config.txt", f"KNOWN_FUSIONS\t{known}\nKNOWN_ITD_FILE\t{itds}\n")
        self.env["SJ_CONFIGS"] = str(self.work / "config")
        # Golden digest captured from the original ranking output: no Git binary
        # or mutable HEAD is needed to validate the disabled annotation path.
        baseline_script = ROOT / "src/scripts/rank_SVs.pl"
        fixture = ROOT / "test/data/output/test/annotated.all.txt.frame.tab"
        def rank(script, name, extra=()):
            output = str(self.work / name)
            result = subprocess.run(["perl", *self.libs, "-e", BOOTSTRAP, str(script), "-i", str(fixture), "-genome", "test", "-l", "150", "-o", output, *extra], env=self.env, text=True, capture_output=True)
            self.assertEqual(result.returncode, 0, result.stderr)
            return Path(output).read_text()
        baseline = rank(baseline_script, "baseline.tsv")
        self.assertEqual(hashlib.sha256(baseline.encode()).hexdigest(), "912c3c11bc91c28427cb6a67ee958cdae4946c63f6f3be217a63543a3f633153")
        current = rank(ROOT / "src/scripts/rank_SVs.pl", "current.tsv")
        self.assertEqual(baseline, current)
        pairs = self.write("pairs", "TCF3\tPBX1\tparalog\n")
        counts = self.write("counts", "TCF3\tPBX1\t9\n")
        annotated = rank(ROOT / "src/scripts/rank_SVs.pl", "annotated.tsv", ["--homology-pairs", pairs, "--common-mapping-counts", counts])
        old_rows = list(csv.reader(baseline.splitlines(), delimiter="\t"))
        new_rows = list(csv.reader(annotated.splitlines(), delimiter="\t"))
        self.assertGreater(len(old_rows), 1)
        self.assertEqual(old_rows, [r[:-6] for r in new_rows])
        matched = [r for r in csv.DictReader(annotated.splitlines(), delimiter="\t") if {r["geneA"], r["geneB"]} == {"TCF3", "PBX1"}]
        self.assertTrue(matched)
        self.assertTrue(all(r["homology_labels"] == "paralog" and r["common_mapping_reads"] == "9" for r in matched))
        print(f"\nRegression: {len(old_rows)-1} retained fixture calls; original columns and ordering identical.")
        with open(fixture) as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            headers = reader.fieldnames
            template = next(reader)
        synthetic = self.work / "synthetic.tsv"
        with synthetic.open("w", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=headers, delimiter="\t", lineterminator="\n")
            writer.writeheader()
            for index, (a, b, kind, feature, support) in enumerate([
                ("A", "B", "CTX", "coding", "20"),
                ("C", "D", "CTX", "intron", "20"),
                ("E", "E", "Internal_dup", "coding", "20"),
                ("F", "G", "read_through", "coding", "20"),
                ("H", "I", "CTX", "coding", "0"),
            ]):
                row = dict(template, geneA=a, geneB=b, type=kind, featureA=feature,
                           featureB=feature, readsA=support, readsB=support,
                           posA=str(1000000 + index * 10000), posB=str(2000000 + index * 10000),
                           sv_posB_adjusted="", sv_inframe="1")
                writer.writerow(row)
        fixture = synthetic
        synthetic_baseline = rank(baseline_script, "synthetic.baseline.tsv")
        pairs = self.write("synthetic.pairs", "A\tB\tparalog\nC\tD\tparent_pseudogene\n")
        counts = self.write("synthetic.counts", "A\tB\t100000\nC\tD\t0\nE\tE\t10\nF\tG\t8\nH\tI\t9\n")
        synthetic_annotated = rank(ROOT / "src/scripts/rank_SVs.pl", "synthetic.annotated.tsv", ["--homology-pairs", pairs, "--common-mapping-counts", counts])
        before = list(csv.reader(synthetic_baseline.splitlines(), delimiter="\t"))
        after = list(csv.reader(synthetic_annotated.splitlines(), delimiter="\t"))
        self.assertEqual(before, [r[:-6] for r in after])
        events = list(csv.DictReader(synthetic_annotated.splitlines(), delimiter="\t"))
        self.assertEqual({r["type"] for r in events}, {"CTX", "Internal_dup", "read_through"})
        self.assertNotIn("H", {r["geneA"] for r in events})
        self.assertEqual(next(r for r in events if r["geneA"] == "E")["common_mapping_reads"], "NA")
        self.assertEqual(next(r for r in events if r["geneA"] == "A")["common_mapping_reads"], "100000")
        # Counts-only inputs also append annotations without changing results.
        counts_only = rank(ROOT / "src/scripts/rank_SVs.pl", "counts-only.tsv", ["--common-mapping-counts", counts])
        self.assertEqual(before, [r[:-6] for r in csv.reader(counts_only.splitlines(), delimiter="\t")])
        print(f"Synthetic regression: {len(events)} retained calls across canonical, intronic, ITD, and read-through events; low-support exclusion unchanged.")


if __name__ == "__main__":
    unittest.main()
