import gzip
import json
from pathlib import Path
import random
import shutil
import subprocess
import sys
import tempfile
import unittest
from unittest import mock

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "workflow/scripts"))
from species_composition import (AMBIG, NONE, RAW, REASON_COLORS, TOTAL, call_rows, classify, queries, render,
                                 species_call)
from species_screen import Hit, Policy, dust, genome_bp, low_complexity, screen

TABLE_HEADER = "read_id\traw_length\tunit_id\tinsert_start\tinsert_end\tinsert_length\tis_adapter_dimer\tassignment_status\tscope_id\n"


class SpeciesCompositionTests(unittest.TestCase):
    def test_reconstructed_units_and_raw_reads_have_separate_denominators(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            raw = root / "raw.fq"
            raw.write_text("".join(f"@r{i}\nACGTACGT\n+\nIIIIIIII\n" for i in range(3)))
            table = root / "table.gz"
            with gzip.open(table, "wt") as out:
                out.write(TABLE_HEADER + "r0\t8\tu0\t0\t4\t4\t0\tassigned\tlib01\n"
                          "r0\t8\tu1\t4\t8\t4\t0\tunassigned\t\n"
                          "r1\t8\tu2\t4\t4\t0\t1\tunassigned\t\n")
            self.assertEqual(queries([raw], table, 3), (["lib01", "Unassigned index", RAW], ["ACGT", "ACGT", "ACGTACGT"]))
            # Prepared RNA inserts replace the adapter-bounded insert; an emptied unit stays as an absent query.
            self.assertEqual(queries([raw], table, 3, prepared={"u0": "CG"})[1], ["CG", "", "ACGTACGT"])
            units = []
            queries([raw], table, 3, units=units)
            self.assertEqual(units, ["u0", "u1", None])
            with self.assertRaises(ValueError):
                queries([raw], table, 3, prepared={"u9": "CG"})
            with self.assertRaises(ValueError):
                queries([raw], table, 4)

    def test_microc_end_queries_respect_the_contact_window(self):
        seq = "A" * 30 + "G" * 40 + "T" * 30
        with tempfile.TemporaryDirectory() as tmp:
            raw = Path(tmp) / "raw.fq"
            raw.write_text(f"@r0\n{seq}\n+\n{'I'*100}\n@raw\nTTGCAA\n+\nIIIIII\n")
            table = Path(tmp) / "table.gz"
            with gzip.open(table, "wt") as out:
                out.write(TABLE_HEADER + "r0\t100\tu0\t0\t100\t100\t0\tassigned\tlib01\n")
            scopes, sequences = queries([raw], table, 2, leg_length=30)
            self.assertEqual(scopes, ["lib01", RAW])
            self.assertEqual(sequences, ["A" * 30, "A" * 30, "TTGCAA", None])

    def test_microc_counts_inserts_once_and_keeps_conflicting_ends_ambiguous(self):
        left = [("dm6", 80, True, ("chr2", 4))]
        right = [("dm6", 70, True, ("chr3", 1))]
        mouse = [("mm39", 68, True, ("chr1", 2))]
        tied = left + [("mm39", 77, True, None)]
        hits = [left, right, [], left, left, mouse, tied, left, [], [], mouse, []]
        notes = [""] * 8 + ["too_short", "", "", ""]
        result = classify(["lib01"] * 5 + [RAW], hits, ["dm6", "mm39"], "dm6", leg_length=100, notes=notes)
        total = result["rows"][0]
        self.assertEqual(total["n"], 5)
        self.assertEqual(total["counts"], {"dm6": 2, AMBIG: 2, NONE: 1})
        self.assertEqual(total["windows"], {"dm6": 2})
        # Two unresolved ends keep the reason that is closest to a call.
        self.assertEqual(total["reasons"], {"no_alignment": 1})
        self.assertEqual(total["ambiguous_reasons"], {"discordant_ends": 1, "shared_sequence": 1})
        self.assertEqual(result["rows"][-1]["counts"], {"mm39": 1})
        self.assertEqual(result["end_evidence"], dict(concordant=1, one_end=1, discordant=1, ambiguous=1, neither=1))
        chart, details = render(result).split("<details>")
        self.assertIn("<b>40.0%</b>", chart)
        self.assertIn("up to 100 bp per end", details)
        self.assertIn("Micro-C ends match different genomes", details)

    def test_calls_carry_reasons(self):
        strong = Hit("hg38", 60, True, ("chr1", 0), "", True)
        self.assertEqual(species_call([strong]), ("hg38", ("chr1", 0), "", True))
        self.assertEqual(species_call([strong, Hit("mm39", 55, True, None)])[0], AMBIG)
        self.assertEqual(species_call([strong, Hit("mm39", 54, True, None)])[0], "hg38")
        self.assertEqual(species_call([Hit("hg38", 90, False, None, "partial_match")])[2], "partial_match")
        self.assertEqual(species_call([("hg38", 90, False, None)])[2], "too_divergent")
        self.assertEqual(species_call([]), (NONE, None, "no_alignment", False))
        self.assertEqual(species_call([], "too_short")[2], "too_short")
        self.assertEqual(species_call([strong], "unknown_bases")[2], "unknown_bases")
        self.assertEqual(species_call([], "low_complexity")[2], "low_complexity")
        self.assertEqual(species_call([strong, Hit("mm39", 60, True, None)], "low_complexity")[2], "low_complexity")

    def test_score_margin_reasons_and_multi_locus(self):
        panel = ["hg38", "mm39"]
        strong = Hit("hg38", 60, True, ("chr1", 0), "", True)
        mixed = [strong, Hit("mm39", 55, True, None)]
        separated = [strong, Hit("mm39", 54, True, None)]
        weak = [Hit("hg38", 90, False, None, "partial_match")]
        data = classify(["lib01"] * 5, [mixed, separated, weak, [], []], panel, "hg38",
                        notes=["", "", "", "too_short", ""])
        row = data["rows"][0]
        self.assertEqual(row["counts"], {AMBIG: 1, "hg38": 1, NONE: 3})
        self.assertEqual(row["reasons"], {"partial_match": 1, "too_short": 1, "no_alignment": 1})
        self.assertEqual(row["multi_locus"], 1)
        page = render(data)
        chart, details = page.split("<details>", 1)
        self.assertIn("Human (expected)", page)
        # Reasons are segments of the bar; their table is in the collapsed details.
        for key, label in (("partial_match", "Only part of the insert matches"), ("too_short", "Too short to place"),
                           ("no_alignment", "No alignment in any panel genome")):
            self.assertIn(f"title='No confident match · {label} 20.0%' style='width:20.00000000%;"
                          f"background:{REASON_COLORS[key]}", chart)
            self.assertIn(f"{REASON_COLORS[key]}'></i>{label}</li>", chart)
        self.assertNotIn("background:#e2e7ec", chart)
        self.assertIn("No confident match:</li>", chart)
        self.assertNotIn("No confident match · sublibraries", chart)
        self.assertEqual(details.count("<caption>No confident match · sublibraries</caption>"), 1)
        self.assertEqual(details.count("<caption>No confident match · whole library</caption>"), 1)
        # The legend follows the table: the expected species first.
        self.assertLess(chart.index("</i>Human (expected)</li>"), chart.index("</i>Ambiguous species</li>"))
        self.assertIn("several equally good loci", page)
        self.assertEqual(classify([], [], panel, "hg38")["rows"][0]["n"], 0)

    def test_per_unit_calls_follow_the_aggregate(self):
        strong = Hit("hg38", 60, True, ("chr1", 0))
        calls = []
        data = classify(["lib01", "lib01", "lib02", RAW], [[strong], [Hit("mm39", 60, True, None)], [], [strong]],
                        ["hg38", "mm39"], "hg38", notes=["", "", "too_short", ""], calls=calls)
        rows = list(call_rows(["u1", "u2", "u3", None], ["lib01", "lib01", "lib02", RAW], calls, "hg38"))
        self.assertEqual([(r["unit_id"], r["scope"], r["call"], r["species"], r["reason"]) for r in rows],
                         [("u1", "lib01", "expected", "hg38", ""), ("u2", "lib01", "other", "mm39", ""),
                          ("u3", "lib02", "none", "", "too_short")])
        self.assertEqual(data["rows"][0]["counts"], {"hg38": 1, "mm39": 1, NONE: 1})

    def test_detected_dimer_only_library_remains_visible_without_species_percentages(self):
        data = classify(['lib01'], [[]], ['hg38', 'mm39'], 'hg38', scope_ids=['lib01', 'lib02'])
        rows = {r['scope']: r for r in data['rows']}
        self.assertEqual(rows[TOTAL]['n'], 1)
        self.assertEqual(rows['lib02']['n'], 0)
        chart, details = render(data).split('<details>')
        self.assertIn("lib02</span><span class='muted'>No screened inserts", chart)
        self.assertIn("<th scope='col'>lib02</th>", details)
        self.assertIn("<th scope='row'>Screened</th><td>1</td><td>0</td>", details)

    def test_visible_bars_use_each_assigned_library_as_denominator(self):
        hit = ("hg38", 60, True, ("chr1", 0))
        scopes = ["lib01", "lib01", "lib02", "Unassigned index", "Ambiguous index", RAW]
        data = classify(scopes, [[hit], [], [hit], [], [], []], ["hg38", "mm39"], "hg38")
        chart, details = render(data).split("<details>")
        self.assertEqual(chart.count("class='species-bar'"), 2)
        self.assertIn("lib01, Human (expected) 50.0%", chart)
        self.assertIn("lib02, Human (expected) 100.0%", chart)
        for scope in (TOTAL, RAW, "Unassigned index", "Ambiguous index"):
            self.assertNotIn(f">{scope}<", chart)
            self.assertIn(scope, details)
        self.assertEqual(details.count("class='species-counts'"), 2)
        self.assertIn("class='species-counts species-reasons'", details)
        self.assertIn("<th scope='row'>Screened</th><td>2</td><td>1</td>", details)
        self.assertIn("<td><span>1</span> <small>50.0%</small></td>", details)
        empty = classify([], [], ["hg38", "mm39"], "hg38")
        self.assertIn("<th scope='row'>Human (expected)</th><td>—</td><td>—</td>", render(empty))
        self.assertIn("No inserts assigned to a sublibrary", render(empty))

    def test_legacy_reports_still_render(self):
        legacy = {"method": "competitive-local-v1", "reference": "hg38", "panel": ["hg38", "mm39"],
                  "rows": [{"scope": TOTAL, "n": 1, "counts": {NONE: 1}, "windows": {}},
                           {"scope": "lib01", "n": 1, "counts": {NONE: 1}, "windows": {}}]}
        page = render(legacy)
        self.assertIn("class='species-bar'", page)
        self.assertNotIn("reasons</caption>", page)

    def test_refresh_moves_existing_section_and_navigation_once(self):
        from report_refresh import refresh_species_layout
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            directory = root / "data/species_composition"
            directory.mkdir(parents=True)
            data = classify(["lib01"], [[]], ["hg38", "mm39"], "hg38")
            (directory / "sample.json").write_text(json.dumps(data))
            sequencing = "<section id='sequencing'></section>"
            mixture = "<section id='sublibrary-composition'><h2>Sublibrary composition</h2></section>"
            nav = "<nav><a href='#sequencing'>Sequencing</a><a href='#species-composition'>Species</a></nav>"
            for previous in (mixture, ""):
                page = nav + previous + sequencing + render(data)
                new = refresh_species_layout(root, "sample", page)
                self.assertIn(previous + render(data) + sequencing, new)
                self.assertIn("<nav><a href='#species-composition'>", new)
                self.assertEqual(refresh_species_layout(root, "sample", new), new)


class PolicyTests(unittest.TestCase):
    def test_default_panel_limits_match_the_cutoff_study(self):
        policy = Policy(10_539_384_695)
        self.assertEqual(policy.min_length, 21)
        self.assertEqual([t["min_length"] for t in policy.thresholds()], [21, 24, 27, 29])
        self.assertEqual([policy.max_edits(n) for n in (20, 21, 23, 24, 26, 27, 29)], [-1, 0, 0, 1, 1, 2, 3])
        # Smaller panels can place shorter inserts.
        self.assertEqual(Policy(160_000_000).min_length, 18)
        self.assertEqual(Policy(3_209_286_105).min_length, 20)
        # Clipped matches pay for every possible offset.
        self.assertTrue(policy.accepts(24, 1))
        self.assertFalse(policy.accepts(24, 1, length=32))
        self.assertTrue(policy.accepts(26, 1, length=32))
        with self.assertRaises(ValueError):
            Policy(0)

    def test_panel_size_comes_from_the_index_sequence_file(self):
        with tempfile.TemporaryDirectory() as tmp:
            prefix = Path(tmp) / "genome"
            Path(str(prefix) + ".4.bt2").write_bytes(bytes(250))
            self.assertEqual(genome_bp(prefix), 1000)
            large = Path(tmp) / "large"
            Path(str(large) + ".4.bt2l").write_bytes(bytes(10))
            self.assertEqual(genome_bp(large), 40)
            with self.assertRaisesRegex(ValueError, "no .4.bt2"):
                genome_bp(Path(tmp) / "missing")

    def test_low_complexity(self):
        self.assertLess(dust("ACGTTGCAAGTCCTAGGATCCAT"), 1)
        self.assertTrue(low_complexity("A" * 24))
        self.assertTrue(low_complexity("AT" * 12))
        self.assertFalse(low_complexity("TGAGGTAGTAGGTTGTATAGTT"))

    def test_only_short_inserts_are_flagged_low_complexity(self):
        # The whole-read score grows with length, so a random 500 nt insert scores above the cutoff.
        long = "".join(random.Random(3).choice("ACGT") for _ in range(500))
        self.assertTrue(low_complexity(long))
        with tempfile.TemporaryDirectory() as tmp, mock.patch("species_screen.run_mode", return_value={}):
            _, notes, _ = screen([long, "A" * 30], {"a": "a"}, "bowtie2", 1, tmp, panel_bp=1e8)
        self.assertEqual(notes, ["", "low_complexity"])

    def test_accepted_local_hit_replaces_rejected_end_to_end_hit(self):
        # 25 nt, two mismatches in the last three bases: end to end -12 (needs 24 nt per edit), local 22M3S accepted.
        rejected = Hit("a", -12, False, None, "too_divergent")
        accepted = Hit("a", -18, True, ("chr1", 0))

        def run(mode, fasta, indexes, bowtie2, threads, parse, extra=()):
            return {0: {"a": rejected if mode == "end_to_end" else accepted}}
        with tempfile.TemporaryDirectory() as tmp, mock.patch("species_screen.run_mode", run):
            hits, _, _ = screen(["ACGTTGCAAGGCTTACGATCGATGC"], {"a": "a"}, "bowtie2", 1, tmp, panel_bp=1e10)
        self.assertEqual(hits, [[accepted]])
        self.assertEqual(species_call(hits[0])[0], "a")


@unittest.skipUnless(shutil.which("bowtie2-build") and shutil.which("bowtie2"), "Bowtie 2 required")
class AlignmentTests(unittest.TestCase):
    def build(self, root, genomes):
        indexes = {}
        for species, contigs in genomes.items():
            ref = root / (species + ".fa")
            ref.write_text("".join(f">{name}\n{seq}\n" for name, seq in contigs.items()))
            indexes[species] = root / species
            subprocess.run(["bowtie2-build", "--quiet", ref, indexes[species]], check=True)
        return indexes

    def test_known_mixture_including_shared_sequence(self):
        rng = random.Random(27)
        seq = lambda: "".join(rng.choices("ACGT", k=160))
        host, other, shared, novel = [seq() for _ in range(4)]
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            indexes = self.build(root, {"hg38": {"one": host, "shared": shared}, "mm39": {"one": other, "shared": shared}})
            hits, notes, policy = screen([host, other, shared, novel, host], indexes, "bowtie2", 1, root)
            self.assertIsNone(policy)
            data = classify(["lib01", "lib02", "lib01", "lib02", RAW], hits, indexes, "hg38", notes=notes)
            rows = {r["scope"]: r for r in data["rows"]}
            self.assertEqual(rows[TOTAL]["counts"], {"hg38": 1, "mm39": 1, AMBIG: 1, NONE: 1})
            self.assertEqual(rows[TOTAL]["reasons"], {"no_alignment": 1})
            self.assertEqual(rows[RAW]["counts"], {"hg38": 1})
            self.assertIn("Human (expected)", render(data))

    def test_short_inserts_follow_the_length_policy(self):
        rng = random.Random(42)
        host, other, shared, absent = ["".join(rng.choices("ACGT", k=60)) for _ in range(4)]
        flip = lambda s, i: s[:i] + ("C" if s[i] == "A" else "A") + s[i + 1:]
        # Panel size of the production panel: exact from 21 nt, one edit from 24 nt.
        queries = {
            "host21": host[:21], "other22": other[:22], "shared25": shared[:25],
            "host24_1mm": flip(host[:24], 12), "other23_1mm": flip(other[:23], 11),
            "absent30": absent[:30], "host19": host[:19], "N25": "ACGTN" * 5,
            "clipped": "GGTCA" + host[10:36], "polyA": "A" * 26, "empty": "",
        }
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            indexes = self.build(root, {"dm6": {"one": host, "two": shared}, "mm39": {"one": other, "two": shared}})
            names = list(queries)
            hits, notes, policy = screen([queries[n] for n in names], indexes, "bowtie2", 1, root, panel_bp=10_539_384_695)
            self.assertEqual(policy["min_length"], 21)
            calls = {n: species_call(h, note) for n, h, note in zip(names, hits, notes)}
        self.assertEqual(calls["host21"][0], "dm6")
        self.assertEqual(calls["other22"][0], "mm39")
        self.assertEqual(calls["shared25"][0], AMBIG)
        self.assertEqual(calls["host24_1mm"][0], "dm6")
        self.assertEqual(calls["other23_1mm"][:3:2], (NONE, "too_divergent"))
        self.assertEqual(calls["absent30"][:3:2], (NONE, "no_alignment"))
        self.assertEqual(calls["host19"][:3:2], (NONE, "too_short"))
        self.assertEqual(calls["N25"][:3:2], (NONE, "unknown_bases"))
        self.assertEqual(calls["clipped"][0], "dm6")
        self.assertEqual(calls["polyA"][:3:2], (NONE, "low_complexity"))
        self.assertEqual(calls["empty"][:3:2], (NONE, "too_short"))


if __name__ == "__main__":
    unittest.main()
