#!/usr/bin/env python3
"""Check the retained sampling and metadata results without the project tree."""
from collections import Counter, defaultdict
from gzip import open as gzip_open
from pathlib import Path
from tempfile import TemporaryDirectory

import archive_sampling_source as sampling
import regional_metadata_source as regional_source


EVIDENCE = Path(__file__).resolve().parents[2] / "02_Figure_Source_Data" / "Figure_1"
REGIONAL = EVIDENCE.parents[1] / "03_Statistical_Supporting_Data" / "Regional"


def check(ok, label):
    if not ok:
        raise ValueError(label)


def check_malaysia(tips):
    rows = sampling.read_tsv(EVIDENCE / "PH01_date_classification.tsv")
    layers = {(r["assembly_accession"], r["date_basis"]): r for r in rows}
    tips = [r for r in tips if r["Recorded country"] == "Malaysia"]
    check(len(layers) == len(rows) == 2 * len(tips) == 198, "PH01 accession/date counts")
    records = []
    for tip in tips:
        accession = tip["Assembly accession"]
        original, curated = (layers[accession, k] for k in ("original", "curated"))
        check((original["bioproject"], original["lineage"]) ==
              (curated["bioproject"], curated["lineage"]) ==
              (tip["Study accession or source"], tip["Sequence type"]), "PH01 accession assignment")
        records.append(dict(assembly_accession=accession, sample_id=tip["Retained tree tip label"],
                            lineage=original["lineage"], bioproject=original["bioproject"],
                            original_year_label=original["recorded_label"], curated_year_label=curated["recorded_label"],
                            date_conflict=curated["status"] == "conflict", curated_year_source=curated["curated_source"]))
    # ponytail: these checks reuse the exact retained statistical functions;
    # raw metadata reconciliation stays in the historical project entry point.
    results = sampling.archive_coverage(records)
    pairs = sampling.distances(EVIDENCE.parent, records)
    with TemporaryDirectory(prefix="mrsa-retained-") as scratch:
        draw = Path(scratch) / "draws.tsv.gz"
        results["PH02_fixed10_summary.tsv"] = sampling.resample(records, pairs, draw)
        with gzip_open(draw, "rb") as actual, gzip_open(EVIDENCE / "PH02_fixed10_draws.tsv.gz", "rb") as expected:
            check(actual.read() == expected.read(), "PH02 draw mismatch")
        for name, data in results.items():
            out = Path(scratch) / name
            sampling.write_tsv(out, data)
            observed, archived = sampling.read_tsv(out), sampling.read_tsv(EVIDENCE / name)
            if name == "PH01_date_classification.tsv":
                key = lambda r: (r["assembly_accession"], r["date_basis"])
                observed, archived = sorted(observed, key=key), sorted(archived, key=key)
            check(observed == archived, f"{name} mismatch")
    print("PASS PH01 and PH02: 99 Malaysian assemblies, 2,863 verified pair counts, 20,000 replayed draws.")


def check_region(tips):
    groups = defaultdict(Counter)
    for r in tips:
        groups[r["Recorded country"], r["Sequence type"]][r["Study accession or source"]] += 1
    projects = sorted({p for counts in groups.values() for p in counts})
    check(len(tips) == len({r["Assembly accession"] for r in tips}) == 208 and len(projects) == 34,
          "Regional cohort mismatch")
    expected = {(r["country"], r["lineage"]): r for r in sampling.read_tsv(REGIONAL / "country_lineage_summary.tsv")}
    check(groups.keys() == expected.keys(), "Regional groups mismatch")
    for key, c in groups.items():
        r = expected[key]
        top = max(c.values())
        check((sum(c.values()), len(c), top, ";".join(sorted(p for p in c if c[p] == top))) ==
              (int(r["assemblies"]), int(r["project_ids"]), int(r["largest_n"]), r["largest_project_ids"]),
              f"Regional group {key}")
    omit_rows = sampling.read_tsv(REGIONAL / "omission_by_cell.tsv")
    omissions = {(r["omitted_project"], r["country"], r["lineage"]): r for r in omit_rows}
    check(len(omissions) == len(omit_rows) == len(projects) * len(groups), "Omission count mismatch")
    for p in projects:
        for (country, lineage), c in groups.items():
            row = omissions[p, country, lineage]
            actual = (sum(c.values()), c[p], sum(c.values()) - c[p], len(c), len(c) - (p in c))
            fields = ("original_assemblies", "removed_assemblies", "remaining_assemblies",
                      "original_project_ids", "remaining_project_ids")
            check(actual == tuple(int(row[f]) for f in fields), f"Regional omission {p}/{country}/{lineage}")
    frozen = sampling.read_tsv(REGIONAL / "regional_collection_date_labels.tsv")
    reference = {r["Assembly accession"]: (r["Recorded country"], r["Sequence type"], r["Study accession or source"])
                 for r in tips}
    check(len({r["assembly_accession"] for r in frozen}) == len(frozen) == len(reference), "Frozen date membership")
    classifications = defaultdict(list)
    for row in frozen:
        group = row["country"], row["lineage"]
        check((*group, row["study_accession"]) == reference[row["assembly_accession"]], "Frozen date alignment")
        parsed = regional_source.category(row["collection_date"])
        for key in (group, (group[0], "All")):
            classifications[key].append(parsed)
    date_header = ("date_basis", "country", "lineage", "assemblies", *regional_source.STATUS,
                   "first_exact_year", "last_exact_year")
    observed = {k: tuple(map(str, regional_source.summary("frozen_regional", k, v)))
                for k, v in classifications.items()}
    expected_dates = {(r["country"], r["lineage"]): tuple(r[f] for f in date_header)
                      for r in sampling.read_tsv(REGIONAL / "collection_date_availability.tsv")
                      if r["date_basis"] == "frozen_regional"}
    check(observed == expected_dates, "Frozen regional date summaries")
    print("PASS regional A, B (frozen dates), C: six country–lineage groups and all 34 whole-project omissions.")


if __name__ == "__main__":
    # The source function reads its frozen pair table by this package-relative path.
    sampling.PAIRWISE = EVIDENCE / "pairwise_callable_snp_distances.tsv"
    regional = [r for r in sampling.read_tsv(EVIDENCE.parent / "Figure_2" / "Figure2_comparison_manifest.tsv") if r["Comparison"] == "Regional"]
    check_malaysia(regional)
    check_region(regional)
