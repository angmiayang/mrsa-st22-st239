"""Frozen-archive metadata audit only; does not open assemblies or resistance data."""
import argparse
from collections import Counter, defaultdict
import csv
from datetime import date
from hashlib import sha256
from pathlib import Path
import platform
import re
import sys


ROOT = Path(__file__).resolve().parents[4]
HERE = Path(__file__).resolve().parent.parent
M = "00_Data/Processed_Data/Cohort_Manifests/"
P = "04_Manuscript/Author_Review_Contribution_20261212/"
FILES = {
    "regional": M + "sea_mrsa_all_available_phylogeny_manifest.tsv",
    "primary": M + "primary_manifest_analysis_enriched.tsv",
    "ledger": "00_Data/Raw_Data/Assembly_Accessions_and_Checksums.tsv",
    "display": P + "Evidence/Figure2_comparison_manifest.tsv",
    "dates": "03_Results/MRSA_PH_Surveillance_Interpretation/run_001/PH01_date_classification.tsv",
    "date_control": P + "Evidence/PH01_year_completeness.tsv",
    "selection": "03_Results/MRSA_QC/Cohort_Flow/ena_accession_level_selection_ledger.tsv",
    "prior_work": "05_Revision/20261211_Abstract_and_Supplement/Closest_Prior_Work.md",
    "overlap": M + "overlap_audit_2024_hctm.tsv",
    "historical_template": "99_Archive/Pre_Sort_20261204/01_metadata/sample_manifest.tsv",
}
COUNTRIES = ("Malaysia", "Singapore", "Thailand")
ST = ("ST22", "ST239")
CELLS = [(c, s) for c in COUNTRIES for s in ST]
STATUS = ("exact_year", "range", "missing", "conflict", "unresolved")
MISSING = {"", "unknown", "not available", "not provided", "not collected",
           "not reported", "missing", "n/a", "na", "none", "null", "-"}


def need(condition, message):
    if not condition:
        raise ValueError(message)


def load(name, allowed_missing=()):
    with (ROOT / FILES[name]).open(newline="", encoding="utf-8-sig") as f:
        reader = csv.DictReader(f, delimiter="\t")
        rows = list(reader)
        need(len(reader.fieldnames) == len(set(reader.fieldnames)), f"{name}: duplicate header")
        need(all(None not in row and all(v is not None or k in allowed_missing for k, v in row.items())
                 for row in rows), f"{name}: malformed row affecting required fields")
        return rows


def index(rows, col, label):
    out = {}
    for row in rows:
        key = row[col].strip()
        need(key and key not in out, f"{label}: blank or duplicate accession: {key}")
        out[key] = row
    return out


def project(raw):
    value = raw.strip().upper()
    need(re.fullmatch(r"PRJ(?:NA|EB|DB)[0-9]+", value), f"Missing or ambiguous project assignment: {raw!r}")
    return value


def category(raw):
    value = raw.strip().lower()
    if value in MISSING:
        return "missing", None
    if value == "conflict":
        return "conflict", None
    if re.fullmatch(r"[12][0-9]{3}", value):
        return "exact_year", int(value)
    if re.fullmatch(r"[12][0-9]{3}-[12][0-9]{3}", value):
        first, last = map(int, value.split("-"))
        return ("range", None) if first < last else ("unresolved", None)
    if re.fullmatch(r"[12][0-9]{3}-[0-9]{2}-[0-9]{2}", value):
        try:
            return "exact_year", date.fromisoformat(value).year
        except ValueError:
            pass
    return "unresolved", None


def from_cell(counts, omit):
    return sum(n for p, n in counts.items() if p != omit), len(counts) - int(omit in counts)


def self_test():
    for raw, expected in (("2009", ("exact_year", 2009)), ("2017-04-16", ("exact_year", 2017)),
                          ("2016-2020", ("range", None)), ("unknown", ("missing", None)),
                          ("2017-02-30", ("unresolved", None)), ("conflict", ("conflict", None))):
        need(category(raw) == expected, "Date classification fixture failed")
    a, b, c = (Counter(x) for x in ({"p": 34, "q": 1}, {"p": 49, "r": 1}, {"x": 5}))
    need([from_cell(group, "p") for group in (a, b, c)] == [(1, 1), (1, 1), (5, 1)],
         "Joint omission fixture failed")
    need(from_cell(Counter(p=3), "p") == (0, 0), "Empty cell fixture failed")


def summary(basis, group, labels):
    counts = Counter(status for status, _ in labels)
    years = [year for status, year in labels if status == "exact_year"]
    return (basis, *group, len(labels), *(counts[s] for s in STATUS),
            min(years, default=""), max(years, default=""))


def save(reldir, name, header, rows):
    with (HERE / reldir / name).open("x", newline="", encoding="utf-8") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


def main(dry_run):
    self_test()
    inputs = {p: sha256((ROOT / p).read_bytes()).hexdigest() for p in FILES.values()}
    for item in ("Artifact_Manifest.tsv", "Manuscript_MRSA_ST22_ST239.docx"):
        inputs[P + item] = sha256((ROOT / (P + item)).read_bytes()).hexdigest()
    region = index(load("regional"), "assembly_accession", "regional")
    ledger = index(load("ledger"), "accession", "ledger")
    # Two historical rows omit their trailing owner. Owner is not a verified collection site.
    primary = index(load("primary", allowed_missing=("biosample_owner",)), "assembly_accession", "primary")
    omitted_owners = sum(r["biosample_owner"] is None for r in primary.values())
    shown = index((r for r in load("display") if r["Comparison"] == "Regional"),
                  "Assembly accession", "Figure 2 regional")
    dates = load("dates")
    original = index((r for r in dates if r["date_basis"] == "original"), "assembly_accession", "original dates")
    curated = index((r for r in dates if r["date_basis"] == "curated"), "assembly_accession", "curated dates")
    need(len(region) == 208 and region.keys() == ledger.keys() == shown.keys(), "Regional accession membership differs")
    need(len(primary) == 99 and primary.keys() == original.keys() == curated.keys()
         == {k for k, r in region.items() if r["country"] == "Malaysia"}, "Malaysian accession membership differs")
    cells = {cell: Counter() for cell in CELLS}
    frozen = defaultdict(list)
    primary_dates = defaultdict(list)
    mal_dates = defaultdict(list)
    date_layer_differences = []
    for key, r in region.items():
        l, v = ledger[key], shown[key]
        g = r["country"], r["lineage"]
        p = project(r["study_accession"])
        need(g in cells and (l["country"], l["lineage"], project(l["study_accession"])) == (*g, p)
             and (v["Recorded country"], v["Sequence type"], project(v["Study accession or source"])) == (*g, p),
             f"Country, lineage or project discordance in regional sources: {key}")
        need(r["sequence_type"] == r["lineage"][2:] and r["sample_id"] == l["sample_id"], f"Identifier mismatch: {key}")
        cells[g][p] += 1
        t = category(r["collection_date"])
        frozen[g].append(t)
        if g[0] == "Malaysia":
            a, o, b = primary[key], original[key], curated[key]
            for x in (a, o, b):
                need(x["lineage"] == g[1] and project(x["bioproject"]) == p, f"Malaysian project/lineage mismatch: {key}")
            need(a["sample_id"] == r["sample_id"] and a["country"] == g[0], f"Malaysian identity mismatch: {key}")
            need(a["collection_year"].strip().lower() == o["recorded_label"].strip().lower(),
                 f"Primary manifest/PH01 date disagreement: {key}")
            primary_t = category(a["collection_year"])
            need(primary_t[0] == o["status"].replace("unknown", "missing"), f"Primary original status mismatch: {key}")
            primary_dates[g].append(primary_t)
            if a["collection_year"].strip().lower() != r["collection_date"].strip().lower():
                # No substitution: compare frozen regional fields; reproduce PH01 on its separate basis.
                date_layer_differences.append((key, g[1], r["collection_date"], a["collection_year"]))
            state = b["status"].replace("unknown", "missing")
            year = int(b["included_exact_year"]) if state == "exact_year" else None
            need(state in STATUS and (state == "conflict" or category(b["recorded_label"]) == (state, year)),
                 f"Unreconciled curated date status: {key}")
            need(state == "exact_year" or not b["included_exact_year"], f"Nonexact entry counted as exact: {key}")
            mal_dates[g].append((state, year))

    expected = dict(zip(CELLS, (71, 28, 19, 35, 5, 50)))
    need({g: sum(v.values()) for g, v in cells.items()} == expected, "Country-by-lineage margin mismatch")
    need(len(load("historical_template")) == 0, "Historical clinical template now has rows; inspect scope")
    need({row[0]: row[1:] for row in date_layer_differences} == {
         "GCF_000312985.1": ("ST239", "unknown", "2009"),
         "GCF_000313005.1": ("ST239", "unknown", "2009")}, "Unexpected regional vs primary date-layer difference")
    dates_out = [summary("frozen_regional", g, frozen[g]) for g in CELLS]
    dates_out += [summary("frozen_regional", (c, "All"), frozen[c, ST[0]] + frozen[c, ST[1]]) for c in COUNTRIES]
    dates_out += [summary("retained_primary_original", ("Malaysia", s), primary_dates["Malaysia", s]) for s in ST]
    dates_out += [summary("retained_primary_original", ("Malaysia", "All"), sum(primary_dates.values(), []))]
    dates_out += [summary("retained_malaysia_curated", ("Malaysia", s), mal_dates["Malaysia", s]) for s in ST]
    dates_out += [summary("retained_malaysia_curated", ("Malaysia", "All"), sum(mal_dates.values(), []))]
    control = {(r["date_basis"], r["lineage"]): r for r in load("date_control")}
    for basis, c, lin, n, exact, rng, miss, conflict, unknown, *_ in dates_out:
        if basis != "frozen_regional" and lin in ST:
            v = control["original" if basis == "retained_primary_original" else "curated", lin]
            need((n, exact, rng, miss, conflict, unknown) == (
                 *(int(v[k]) for k in ("assemblies", "usable_exact_year", "range", "unknown", "conflict")), 0),
                 "Previously retained Malaysian date totals do not reconcile")

    a_rows, contributions = [], []
    for g, counts in cells.items():
        total = sum(counts.values())
        top = max(counts.values())
        winners = ";".join(sorted(p for p in counts if counts[p] == top))
        a_rows.append((*g, total, len(counts), winners, top, f"{100*top/total:.2f}", 0))
        contributions.extend((*g, p, n, total) for p, n in sorted(counts.items()))
    projects = sorted({p for group in cells.values() for p in group})
    c_rows, scenarios = [], []
    for p in projects:
        affected = [g for g in cells if p in cells[g]]
        country_set = [c for c in COUNTRIES if any(g[0] == c for g in affected)]
        remaining_cells, zero_cells = 0, []
        for g, counts in cells.items():
            n, k = from_cell(counts, p)
            remaining_cells += n
            if not n:
                zero_cells.append("/".join(g))
            c_rows.append((p, *g, sum(counts.values()), counts.get(p, 0), n, len(counts), k))
        lost = 208 - remaining_cells
        need(lost == sum(cells[g][p] for g in affected), "Whole-project omission does not reconcile")
        scenarios.append((p, len(country_set), ";".join(country_set), len(affected),
                          ";".join("/".join(g) for g in affected), lost, remaining_cells, len(projects)-1,
                          ";".join(zero_cells)))

    need(all(sha256((ROOT / p).read_bytes()).hexdigest() == h for p, h in inputs.items()), "Input changed during audit")
    if dry_run:
        print("PASS: synthetic cases, accession/cell checks, date controls and unchanged hashes; no files written")
        return
    save("01_Input_Validation", "input_sha256.tsv", ("path", "sha256", "bytes"),
         ((p, h, (ROOT / p).stat().st_size) for p, h in sorted(inputs.items())))
    save("01_Input_Validation", "checks.tsv", ("check", "status"),
         [(c, "PASS") for c in ("Synthetic date, shared-omission and empty-cell controls",
                               "208 unique accessions and exact cohort/ledger/regional display sets",
                               "208 country/lineage/project matches and 0 unresolved project IDs",
                               "99 primary/accession/PH01 assignments and primary original labels reconciled",
                               "Malaysian prior original/curated date control totals agree",
                               "All output omission counts reconcile; input hashes unchanged")]
         + [(f"Historical rows missing optional trailing biosample_owner: {omitted_owners}; owner unused", "NOTE"),
            ("Two frozen regional vs primary date-layer differences recorded without substitution", "NOTE")])
    save("01_Input_Validation", "date_layer_differences.tsv",
         ("assembly_accession", "lineage", "frozen_regional_label", "primary_original_label"), date_layer_differences)
    save("02_Study_Representation", "country_lineage_summary.tsv",
         ("country", "lineage", "assemblies", "project_ids", "largest_project_ids", "largest_n", "largest_pct",
          "unresolved_project_assignments"), a_rows)
    save("02_Study_Representation", "project_contributions.tsv",
         ("country", "lineage", "project", "assemblies", "cell_denominator"), contributions)
    save("03_Metadata_Completeness", "collection_date_availability.tsv",
         ("date_basis", "country", "lineage", "assemblies", *STATUS, "first_exact_year", "last_exact_year"), dates_out)
    save("04_Project_Dependency", "omission_summary.tsv",
         ("omitted_project", "countries_affected_n", "countries_affected", "cells_affected_n", "cells_affected",
          "removed_assemblies", "remaining_assemblies", "remaining_project_ids", "emptied_cells"), scenarios)
    save("04_Project_Dependency", "omission_by_cell.tsv",
         ("omitted_project", "country", "lineage", "original_assemblies", "removed_assemblies",
          "remaining_assemblies", "original_project_ids", "remaining_project_ids"), c_rows)
    print(f"PASS: {len(region)} accessions, {len(projects)} project IDs, {len(scenarios)} whole-project scenarios;"
          f" Python {platform.python_version()} ({sys.executable})")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dry-run", action="store_true")
    main(parser.parse_args().dry_run)
