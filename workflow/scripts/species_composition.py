"""Competitive, insert-level screening against a fixed panel of genome indexes."""
import argparse
import collections
import csv
import gzip
import html
import json
import tempfile
from pathlib import Path

from library_sequences import fastq_records, is_adapter_dimer, microc_leg_span, rc
from library_scopes import detected_index_pairs
from report_palette import WIDE_SCOPES, bar_ink, scope_color
from species_screen import AMBIGUOUS_REASONS, LEAD, REASON_LABELS, REASONS, RANDOM_MATCH_RATE, screen

NAMES = {"ARS_UCD2": "Cattle", "hg38": "Human", "mm39": "Mouse", "dm6": "Fruit fly",
         "ecoli": "E. coli", "ce11": "C. elegans", "sacCer3": "Budding yeast",
         "TAIR10": "Arabidopsis", "GRCz12ab": "Zebrafish"}
RAW = "Reads without a reconstructed insert"
AMBIG = "Ambiguous species"
NONE = "No confident match"
TOTAL = "Total inserts"

# Keyed by species, so panel order never changes the legend. No species is red or amber: those read as
# the fail and warning lights, and the expected species often fills the whole bar. The species that meet
# most often (human, mouse, fly, E. coli, yeast) stay apart for every pair, also under red-green deficiency.
SPECIES_COLORS = {
    "hg38": "#2a6ebb", "mm39": "#96551b", "dm6": "#b44b43", "ecoli": "#e37222", "sacCer3": "#c50084",
    "GRCz12ab": "#7d5cc6", "danRer11": "#7d5cc6", "TAIR10": "#69be28", "ce11": "#e58fb1", "ARS_UCD2": "#8a8f2a",
}
# Keep a larger lightness gap between ambiguous calls and the first no-match reason.
UNRESOLVED_RAMP = ("#142235", "#306b68", "#657687", "#7b8c9d", "#91a2b3", "#a8b9ca", "#bfcfe0")
CUSTOM_REFERENCE_COLORS = ("#1f3a93", "#9a8555", "#b56576", "#5c7f2b")
SPECIES_STATUS_COLORS = {AMBIG: UNRESOLVED_RAMP[0], NONE: "#e2e7ec"}  # NONE: reports without reasons
REASON_COLORS = dict(zip(REASONS, UNRESOLVED_RAMP[1:]))
CALL_FIELDS = ["unit_id", "scope", "call", "species", "reason"]


def queries(raw, table, expected_reads, leg_length=None, prepared=None, units=None):
    """Return query scopes and sequences in raw-read order.

    A list passed as ``units`` receives the unit ID of each scope (None for raw reads).

    ``prepared`` maps RNA unit IDs to their technically trimmed analysis sequence.
    A unit missing from it was emptied by trimming and is kept as an absent query.
    Micro-C inserts contribute two end queries; raw reads without a reconstructed
    insert contribute one sequence and an absent second end.
    """
    by_read = collections.defaultdict(list)
    with gzip.open(table, "rt") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            by_read[row["read_id"]].append(row)
    scopes, sequences = [], []
    seen = set()
    def emit(scope, sequence, unit=None):
        if units is not None:
            units.append(unit)
        if leg_length is None:
            sequences.append(sequence)
        elif scope == RAW:
            sequences.extend((sequence, None))
        else:
            length = microc_leg_span(len(sequence), leg_length)
            sequences.extend((sequence[:length], rc(sequence[-length:])) if length else (None, None))
        scopes.append(scope)
    for name, seq, _ in fastq_records(raw):
        if name in seen:
            raise ValueError("Duplicate raw read identifier")
        seen.add(name)
        rows = by_read.pop(name, [])
        if not rows:
            emit(RAW, seq)
        for row in rows:
            start, end = int(row["insert_start"]), int(row["insert_end"])
            if (len(seq) != int(row["raw_length"]) or not 0 <= start <= end <= len(seq)
                    or end - start != int(row["insert_length"])):
                raise ValueError("Original FASTQ does not match retained insert coordinates")
            if is_adapter_dimer(row):
                continue
            if start == end:
                raise ValueError("Empty non-dimer insert")
            scope = row["scope_id"] if row["assignment_status"] == "assigned" else ""
            if not scope:
                scope = "Ambiguous index" if row["assignment_status"] == "ambiguous" else "Unassigned index"
            insert = seq[start:end]
            if prepared is not None:
                insert = prepared.pop(row["unit_id"], "")
            emit(scope, insert, row["unit_id"])
    if by_read or len(seen) != expected_reads:
        raise ValueError("Original FASTQ does not match the report's reads")
    if prepared:
        raise ValueError("Prepared RNA inserts are absent from the adapter table")
    return scopes, sequences


def species_call(candidates, note=""):
    """Return label, locus window, reason and whether the called genome has tied loci."""
    if note in ("too_short", "unknown_bases"):
        return NONE, None, note, False
    ordered = sorted(candidates, key=lambda hit: (hit[1], bool(hit[2])), reverse=True)
    if not ordered or not ordered[0][2]:
        if note == "low_complexity":
            reason = note
        elif ordered:
            reason = getattr(ordered[0], "reason", "") or "too_divergent"
        else:
            reason = "no_alignment"
        return NONE, None, reason, False
    top = ordered[0]
    if len(ordered) > 1 and top[1] - ordered[1][1] < LEAD:
        return AMBIG, None, "low_complexity" if note == "low_complexity" else "shared_sequence", False
    return top[0], top[3], "", bool(getattr(top, "multi", False))


def classify(scopes, hits, panel, reference, leg_length=None, *, scope_ids=(), notes=None, policy=None, calls=None):
    """Aggregate per-insert calls. A list passed as ``calls`` receives (label, reason) per scope entry."""
    counts = collections.defaultdict(collections.Counter)
    reasons = collections.defaultdict(collections.Counter)
    ambiguous = collections.defaultdict(collections.Counter)
    multi = collections.Counter()
    windows = collections.defaultdict(lambda: collections.defaultdict(set))
    end_evidence = collections.Counter()
    counts[TOTAL]
    counts[RAW]
    for scope in scope_ids:
        counts[scope]
    stride = 2 if leg_length is not None else 1
    if len(scopes) * stride != len(hits):
        raise ValueError("Missing query results")
    notes = notes or [""] * len(hits)
    for i, scope in enumerate(scopes):
        label, window, reason, repeated = species_call(hits[i * stride], notes[i * stride])
        loci = [window] if window is not None else []
        if stride == 2 and scope != RAW:
            other, other_window, other_reason, other_repeated = species_call(hits[i * stride + 1], notes[i * stride + 1])
            if AMBIG in (label, other):
                reason = reason if label == AMBIG else other_reason
                label, evidence = AMBIG, "ambiguous"
            elif label == other:
                evidence = "neither" if label == NONE else "concordant"
                if label == NONE:
                    reason = min(reason, other_reason, key=REASONS.index)
            elif NONE in (label, other):
                if label == NONE:
                    label, repeated = other, other_repeated
                evidence = "one_end"
            else:
                label, evidence, reason = AMBIG, "discordant", "discordant_ends"
            repeated = repeated and other_repeated if evidence == "concordant" else repeated
            end_evidence[evidence] += 1
            if other_window is not None:
                loci.append(other_window)
        if calls is not None:
            calls.append((label, reason if label in (NONE, AMBIG) else ""))
        for group in ([RAW] if scope == RAW else [TOTAL, scope]):
            counts[group][label] += 1
            if label == NONE:
                reasons[group][reason] += 1
            elif label == AMBIG:
                ambiguous[group][reason] += 1
            else:
                multi[group] += repeated
                if loci:
                    windows[group][label].update(loci)
    rows = [{"scope": k, "n": sum(counts[k].values()), "counts": dict(counts[k]),
             "reasons": dict(reasons[k]), "ambiguous_reasons": dict(ambiguous[k]), "multi_locus": multi[k],
             "windows": {s: len(w) for s, w in windows[k].items()}}
            for k in [TOTAL, *sorted(counts.keys() - {TOTAL, RAW}), RAW]]
    result = {"method": "competitive-length-aware-v2", "reference": reference, "panel": list(panel),
              "policy": policy, "rows": rows}
    if leg_length is not None:
        result.update(method="competitive-microc-ends-v2", maximum_end_bp=leg_length, end_evidence=dict(end_evidence))
    return result


def percent(n, total):
    value = 100 * n / total
    return "&lt;0.1%" if 0 < value < 0.1 else f"{value:.1f}%" if n else "0%"


def count_cell(n, total):
    if n:
        return f"<td><span>{n:,}</span> <small>{percent(n, total)}</small></td>"
    return "<td class='species-zero'>0</td>" if total else "<td>—</td>"


def count_matrix(title, corner, scopes, columns, first="", extra_class=""):
    """Counts by scope and category. ``columns`` is (heading, key, value(scope, key)) per category.

    A few scopes read as columns. Many scopes become rows, so the table grows downwards instead of sideways.
    """
    if len(scopes) > WIDE_SCOPES:
        heads = (f"<th scope='col'>{first}</th>" if first else "") + "".join(f"<th scope='col'>{label}</th>" for label, _, _ in columns)
        body = "".join(
            f"<tr><th scope='row'>{html.escape(scope['scope'])}</th>" + (f"<td>{scope['n']:,}</td>" if first else "")
            + "".join(count_cell(value(scope, key), scope["n"]) for _, key, value in columns) + "</tr>" for scope in scopes)
        corner = "Library"
    else:
        heads = "".join(f"<th scope='col'>{html.escape(r['scope'])}</th>" for r in scopes)
        body = (f"<tr class='species-screened'><th scope='row'>{first}</th>" + "".join(f"<td>{r['n']:,}</td>" for r in scopes) + "</tr>"
                if first else "")
        body += "".join(f"<tr><th scope='row'>{label}</th>" + "".join(count_cell(value(scope, key), scope["n"]) for scope in scopes) + "</tr>"
                        for label, key, value in columns)
    return (f"<div class='table-scroll' tabindex='0' aria-label='{title}'><table class='species-counts{extra_class}'>"
            f"<caption>{title}</caption><thead><tr><th scope='col'>{corner}</th>{heads}</tr></thead>"
            f"<tbody>{body}</tbody></table></div>")


def counts_table(title, scopes, species_keys, labels):
    if not scopes:
        return ""
    return count_matrix(title, "Species", scopes, [(labels[key], key, lambda scope, key: scope["counts"].get(key, 0)) for key in species_keys],
                        first="Screened")


def reason_table(scopes, group):
    """One row per reason; percentages use each scope's screened inserts."""
    present = [key for key in REASONS if any(r.get("reasons", {}).get(key) for r in scopes)]
    if not present:
        return ""
    return count_matrix(f"No confident match · {group}", "Reason", scopes,
                        [(REASON_LABELS[key], key, lambda scope, key: scope.get("reasons", {}).get(key, 0)) for key in present],
                        extra_class=" species-reasons")


def policy_text(policy, panel_size):
    if not policy:
        return ""
    steps = [f"{t['edits']} edit{'s' if t['edits'] != 1 else ''} from {t['min_length']} nt" for t in policy["thresholds"][1:]]
    return (f"Inserts up to {policy['short_max_bp']} nt need a full-length match: exact from "
            f"{policy['min_length']} nt, then {', '.join(steps)}. These limits keep the chance that a random "
            f"sequence matches any of the {panel_size} genomes ({policy['panel_bp'] / 1e9:.1f} Gb) below "
            f"{100 * policy['random_match_rate']:g}%. Shorter inserts are not screened. Up to a quarter of a short insert "
            "may be clipped at its ends if the remaining match still meets the limit; clipped bases count like edits. ")


def render(data, names=None):
    """``names`` maps a sublibrary id to the name shown elsewhere in the report."""
    data = data.get("small_rna_screen", data)
    names = names or {}
    cdna = data.get("method") == "competitive-cdna-v1"
    if cdna and data.get("status") != "complete":
        message = ("No cDNA passed the barcode, UMI and length filters." if data.get("status") == "no_qualified_cdna"
                   else "A competitive species panel was not configured for this run.")
        return "<section class='report-section' id='species-composition'><h2>Species composition</h2><p>" + message + "</p></section>"
    columns = [*data["panel"], AMBIG, NONE]
    # Keep known references stable across panels. Use the unused colors first for custom references.
    panel = set(data["panel"])
    used = {SPECIES_COLORS[key] for key in panel & SPECIES_COLORS.keys()}
    available = [color for color in dict.fromkeys(SPECIES_COLORS.values()) if color not in used]
    available.extend(CUSTOM_REFERENCE_COLORS)
    colors = dict(SPECIES_COLORS)
    for i, key in enumerate(sorted(panel - SPECIES_COLORS.keys())):
        colors[key] = available[i % len(available)]
    colors.update(SPECIES_STATUS_COLORS)
    colors.update(REASON_COLORS)
    labels = {k: html.escape(NAMES.get(k, k) + (" (expected)" if k == data["reference"] else ""))
              for k in columns}
    labels.update({k: html.escape(v) for k, v in REASON_LABELS.items()})

    rows = data["rows"]
    extras = {TOTAL, RAW, "Unassigned index", "Ambiguous index"}
    libraries = [r for r in rows if r["scope"] not in extras]
    whole = [r for r in rows if r["scope"] in extras]
    # Show each sublibrary under the name used in the rest of the report.
    libraries = [dict(r, library_id=r["scope"], scope=names.get(r["scope"], r["scope"])) for r in libraries]
    table_order = sorted(data["panel"], key=lambda key: key != data["reference"]) + [AMBIG, NONE]
    if cdna:
        libraries = [r for r in rows if r["scope"] not in (TOTAL, RAW)]
        whole = [dict(r, scope="All qualified cDNA") for r in rows if r["scope"] == TOTAL]
        if data.get("non_rrna_row") is not None:
            whole.append(dict(data["non_rrna_row"], scope="Excluding rRNA and mt-rRNA"))
    tables = (counts_table("Sublibraries", libraries, table_order, labels)
              + counts_table("Whole library", whole, table_order, labels))
    bars, unresolved_bars = [], []
    visible = set()
    for scope in libraries:
        if not scope["n"]:
            bars.append("<div class='species-row'><span class='mixture-label'>"
                        + html.escape(scope['scope'])
                        + "</span><span class='muted'>No screened inserts</span></div>")
            continue
        segments, descriptions = [], []
        # Inserts without a call are split by reason when the report records reasons.
        parts = [(key, scope["counts"].get(key, 0)) for key in table_order[:-1]]  # expected species first
        split = scope.get("reasons") or {}
        if sum(split.values()) == scope["counts"].get(NONE, 0) and split:
            parts += [(key, split.get(key, 0)) for key in REASONS]
        else:
            parts.append((NONE, scope["counts"].get(NONE, 0)))
        for key, n in parts:
            if not n:
                continue
            visible.add(key)
            prefix = "No confident match · " if key in REASON_LABELS else ""
            description = f"{prefix}{labels[key]} {percent(n, scope['n'])}"
            descriptions.append(description)
            width = 100 * n / scope["n"]
            ink = bar_ink(colors[key])
            segments.append(f"<span class='species-segment' title='{description}' style='width:{width:.8f}%;"
                            f"background:{colors[key]};color:{ink}'><b>{percent(n, scope['n'])}</b></span>")
        label = html.escape(scope["scope"])
        description_list = ", ".join(descriptions)
        group = unresolved_bars if cdna and scope["scope"] in ("Unassigned index", "Ambiguous index") else bars
        library = scope.get("library_id", scope["scope"])
        attrs = f" style='--library-color:{scope_color(library)}'" if library.startswith("lib") else ""
        group.append(f"<div class='species-row'{attrs}><span class='mixture-label'>{label}</span>"
                    f"<div class='species-bar' role='img' aria-label='{label}, {description_list}'>"
                    + "".join(segments) + f"</div><span class='species-n' title='Screened'>n = {scope['n']:,}</span></div>")
    # Same order as the tables: the expected species first.
    legend = "".join(f"<li><i aria-hidden='true' style='background:{colors[k]}'></i>{labels[k]}</li>"
                     for k in table_order if k in visible)
    shown = [k for k in REASONS if k in visible]
    if shown:
        legend += ("</ul><ul class='species-legend species-unmatched'><li class='species-legend-group'>No confident match:</li>"
                   + "".join(f"<li><i aria-hidden='true' style='background:{colors[k]}'></i>{labels[k]}</li>" for k in shown))
    chart = "<p class='muted'>No inserts assigned to a sublibrary.</p>"
    if bars or unresolved_bars:
        chart = "<div class='species-rows'>" + "".join(bars) + "</div>"
        if unresolved_bars:
            chart += ("<details><summary>Unresolved indexes</summary><div class='species-rows'>"
                      + "".join(unresolved_bars) + "</div></details>")
        chart += f"<ul class='species-legend'>{legend}</ul>"
    reasons = reason_table(libraries, "sublibraries") if any("reasons" in r for r in rows) else ""
    microc_note = ""
    if data.get("method", "").startswith("competitive-microc-ends"):
        ends = data["end_evidence"]
        microc_note = (f"<p>Micro-C inserts are screened from both ends (up to {int(data['maximum_end_bp'])} bp per end). "
                       f"Both ends agreed in {ends.get('concordant', 0):,} inserts. One end assigned in "
                       f"{ends.get('one_end', 0):,}. Ends assigned to different species ({ends.get('discordant', 0):,}) "
                       "and ambiguous end matches count as ambiguous inserts. Each insert counts once.</p>")
    windows = " · ".join(html.escape(NAMES.get(k,k)) + f" {rows[0]['windows'].get(k,0):,}" for k in data["panel"])
    total = rows[0]
    intro = ""
    policy = data.get("policy")
    if policy:
        intro = (f"<p>{total['n']:,} inserts · {len(panel)} genomes · species calls from "
                 f"{policy['min_length']} nt</p>")
    details_note = ("Counts and percentages use the screened total in each column. Total inserts excludes adapter dimers. "
                    "Reads without a reconstructed insert are counted separately.")
    method_note = ("Close matches are ambiguous. RNA splice junctions can reduce assignment. A species match can also reflect a spike-in. "
                   "Raw-read matches alone cannot identify free genomic DNA.")
    if cdna:
        intro = f"<p>{total['n']:,} barcode- and UMI-qualified cDNA fragments screened against {len(data['panel'])} genomes.</p>"
        details_note = "Each fragment counts once per column. The whole-library comparison uses all qualified cDNA and the subset remaining after RNA family classification excludes rRNA and mt-rRNA."
        if data.get("host_assembly") and data["host_assembly"] != data["reference"]:
            details_note += (f" The species panel uses {html.escape(data['reference'])} for the expected organism. "
                             f"RNA alignment uses {html.escape(data['host_assembly'])}.")
        method_note = ("Similar scores across genomes are reported as ambiguous. Conserved rRNA may match several species, "
                       "and splice junctions can reduce coverage in this genomic screen.")
    ambiguous = collections.Counter()
    for key, n in total.get("ambiguous_reasons", {}).items():
        ambiguous[AMBIGUOUS_REASONS.get(key, key)] += n
    ambiguous_note = ("<p>Ambiguous inserts: " + " · ".join(f"{k} {n:,}" for k, n in ambiguous.most_common())
                      + ".</p>") if ambiguous else ""
    multi_note = (f"<p>{total['multi_locus']:,} called inserts have several equally good loci in the called genome. "
                  "They still count once for that species.</p>") if total.get("multi_locus") else ""
    method = (policy_text(policy, len(panel))
              + "Longer inserts use local alignments that need at least 30 aligned bases, 70% query coverage and 85% identity. "
              "The best genome must lead every other genome by six alignment score points: one edit or one unmatched base "
              "for short inserts, about one mismatch or three clipped bases for longer ones. "
              "Otherwise the insert is ambiguous. " + method_note)
    return ("<section class='report-section' id='species-composition'><h2>Species composition</h2>"
            "<style>.species-rows{display:grid;grid-template-columns:fit-content(20%) minmax(0,1fr) max-content;gap:.65em 12px}"
            ".species-row{display:grid;grid-column:1/-1;grid-template-columns:5em minmax(0,1fr) 5em;"
            "grid-template-columns:subgrid;align-items:center;column-gap:12px}.species-row .mixture-label{overflow-wrap:anywhere}"
            ".species-bar{display:flex;height:22px;border-radius:5px;overflow:hidden}"
            ".species-segment{container:species-segment / inline-size;display:grid;place-items:center;overflow:hidden}"
            ".species-segment b{display:none;font:600 12px/1 system-ui;white-space:nowrap}"
            "@container species-segment (min-width:50px){.species-segment b{display:inline}}"
            ".species-legend{display:flex;flex-wrap:wrap;padding:0;list-style:none}"
            ".species-legend li{display:inline-flex;align-items:center;gap:.4em}"
            ".species-legend i{width:.85em;height:.85em;border-radius:2px}"
            ".species-reasons caption{text-align:left;font-weight:600}"
            ".species-segment+.species-segment{box-shadow:inset 2px 0 0 #fff}"
            ".species-legend .species-legend-group{font-weight:600}"
            ".species-n{text-align:right;color:var(--muted);font-size:13px;font-variant-numeric:tabular-nums}"
            ".species-legend{font-size:13px;margin:16px 0;gap:6px 16px}"
            ".species-unmatched{margin-top:-6px;color:var(--muted)}"
            "@media screen and (max-width:700px){.species-rows{display:block}.species-row{grid-template-columns:1fr auto;gap:4px;margin:12px 0}.species-bar{grid-area:2/1/3/-1}}"
            ".species-bar,.species-legend i{print-color-adjust:exact;-webkit-print-color-adjust:exact}</style>"
            + intro + chart + "<details><summary>Counts, reasons and whole-library totals</summary><p>" + details_note + "</p>"
            + tables + reasons + reason_table(whole, "whole library") + ambiguous_note + multi_note + microc_note
            + "<p>Distinct 10 kb windows with a confidently placed total-library insert (MAPQ ≥20): " + windows +
            ".</p><p>" + method + "</p></details></section>")


def call_rows(units, scopes, calls, reference):
    for unit, scope, (label, reason) in zip(units, scopes, calls):
        if unit is None:
            continue
        kind = ("ambiguous" if label == AMBIG else "none" if label == NONE
                else "expected" if label == reference else "other")
        yield dict(unit_id=unit, scope=scope, call=kind, species="" if kind in ("ambiguous", "none") else label,
                   reason=reason)


def write_calls(path, units, scopes, calls, reference):
    pending = Path(str(path) + ".partial")
    with gzip.open(pending, "wt", newline="") as handle:
        writer = csv.DictWriter(handle, CALL_FIELDS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(call_rows(units, scopes, calls, reference))
    pending.replace(path)


def read_calls(path):
    """unit_id -> call row, for reports that colour other figures by species evidence."""
    with gzip.open(path, "rt") as handle:
        return {row["unit_id"]: row for row in csv.DictReader(handle, delimiter="\t")}


def read_prepared(path):
    if not path:
        return None
    prepared = {}
    for name, sequence, _ in fastq_records([path]):
        if name in prepared:
            raise ValueError("Duplicate prepared RNA unit")
        prepared[name] = sequence
    return prepared


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--prepared", help="Technically trimmed RNA inserts named by unit_id")
    parser.add_argument("--raw", nargs="+", required=True)
    for key in ("table", "summary", "reference", "indexes", "output"):
        parser.add_argument("--"+key, required=True)
    parser.add_argument("--units-output", help="Per-unit calls (TSV.gz): unit_id, scope (display name), call, species, reason")
    parser.add_argument("--threads", type=int, default=2)
    parser.add_argument("--bowtie2", default="bowtie2")
    parser.add_argument("--random-match-rate", type=float, default=RANDOM_MATCH_RATE)
    parser.add_argument("--microc-leg-length", type=int)
    args = parser.parse_args()
    if args.microc_leg_length is not None and args.microc_leg_length <= 0:
        parser.error("Micro-C leg length must be positive")
    summary = json.loads(Path(args.summary).read_text())
    leg_length = args.microc_leg_length
    if leg_length is None and summary.get("assay") == "microc":
        leg_length = 100
    indexes = json.loads(args.indexes)
    if args.reference not in indexes or len(indexes) < 2:
        raise ValueError("Species panel needs the selected reference and a competitor")
    target = Path(args.output)
    target.parent.mkdir(parents=True, exist_ok=True)
    units = []
    scopes, sequences = queries(args.raw, args.table, summary["raw"]["count"], leg_length, read_prepared(args.prepared), units)
    with tempfile.TemporaryDirectory(dir=target.parent) as tmp:
        hits, notes, policy = screen(sequences, indexes, args.bowtie2, args.threads, tmp, rate=args.random_match_rate)
        scope_ids = [p["scope_id"] for p in detected_index_pairs(summary.get("index_pairing", {}))]
        calls = []
        result = classify(scopes, hits, indexes, args.reference, leg_length, scope_ids=scope_ids,
                          notes=notes, policy=policy, calls=calls)
        if args.units_output:
            write_calls(args.units_output, units, scopes, calls, args.reference)
        result["query_sequences"] = "prepared_rna_inserts" if args.prepared else "adapter_bounded_inserts"
        pending = Path(tmp) / "aggregate.json"
        pending.write_text(json.dumps(result, indent=2) + "\n")
        pending.replace(target)


if __name__ == "__main__":
    main()
