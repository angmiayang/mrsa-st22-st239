"""MRSA-PH01/02: use frozen metadata and pair counts. No sequence files are opened."""
import csv
import gzip
import hashlib
import io
import json
import os
import platform
import random
import re
import resource
import sys
from collections import Counter, defaultdict
from datetime import datetime, timezone
from itertools import combinations
from pathlib import Path
from statistics import median, quantiles
from time import perf_counter

from openpyxl import __version__ as openpyxl_version, load_workbook

RELEASE = Path("04_Manuscript/Author_Review_Three_Figures_20261205")
PRIMARY = Path("00_Data/Processed_Data/Cohort_Manifests/primary_manifest_analysis_enriched.tsv")
FROZEN = Path("99_Archive/Pre_Sort_20261204/01_metadata/primary_manifest_analysis.tsv")
PAIRWISE = RELEASE / "Evidence/pairwise_callable_snp_distances.tsv"
TABLE_S1 = RELEASE / "Table_S1.xlsx"
PROJECT = "PRJNA722830"
CONFLICTED_BIOSAMPLE = "SAMN19687253"  # Explicitly flagged in the signed-off Table S1 date notes.
LINEAGES = ("ST22", "ST239")
SEED, DRAWS, SAMPLE_N = 20261205, 10000, 10


def read_tsv(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write_tsv(path, rows):
    with path.open("x", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0], delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def date_kind(value):
    if not value or value.lower() in {"unknown", "na", "n/a"}:
        return "unknown", None
    if re.fullmatch(r"(?:19|20)\d{2}", value):
        return "exact_year", int(value)
    if re.fullmatch(r"(?:19|20)\d{2}[-–](?:19|20)\d{2}", value):
        return "range", None
    raise ValueError(f"Unexpected date label: {value!r}; do not impute a year")


def metadata(root):
    records = read_tsv(root / PRIMARY)
    archive_rows = read_tsv(root / FROZEN)
    archived = {r["sample_id"]: r for r in archive_rows}
    assert len(records) == len({r["assembly_accession"] for r in records}) == len({r["sample_id"] for r in records}) == 99
    assert len(archive_rows) == len(archived) == 99 and set(archived) == {r["sample_id"] for r in records}
    assert all(r["country"] == "Malaysia" and r["bioproject"] for r in records)
    assert Counter(r["lineage"] for r in records) == {"ST22": 71, "ST239": 28}
    wb = load_workbook(root / TABLE_S1, read_only=True, data_only=True)
    try:
        assert wb.sheetnames == ["Table S1"]
        rows = list(wb.active.values)
    finally:
        wb.close()
    header = next(i for i, row in enumerate(rows) if row[:2] == ("Genome identifier", "Assembly accession"))
    assert rows[header][6] == "Malaysian primary cohort (yes/no)"
    assert rows[header][10:13] == ("Original collection date label (used for Malaysian temporal sensitivity)",
                                  "Curated year or range (not used for temporal sensitivity)", "Source of curated year or range")
    assert sum(row[0] and CONFLICTED_BIOSAMPLE in str(row[0]) and "unresolved" in str(row[0])
               for row in rows[:header] if row[0]) == 1
    primary = [row for row in rows[header + 1:] if row[6] == "Yes"]
    lookup = {row[1]: row for row in primary}
    assert len(primary) == len(lookup) == 99 and set(lookup) == {r["assembly_accession"] for r in records}
    for r in records:
        w = lookup[r["assembly_accession"]]
        assert w[:5] == (r["sample_id"], r["assembly_accession"], "Malaysia", r["bioproject"], r["lineage"])
        assert w[8] == r["biosample_accession"]
        frozen, curated = (str(x).strip() if x is not None else "" for x in w[10:12])
        ref = archived[r["sample_id"]]
        assert all(ref[k] == r[k] for k in ("assembly_accession", "biosample_accession", "bioproject", "lineage", "country"))
        # The original statistical script read collection_year, not the pre-enrichment field added later.
        assert frozen == ref["collection_year"].strip() == r["collection_year"].strip(), r["assembly_accession"]
        r["original_year_label"], r["curated_year_label"] = frozen, curated
        r["curated_year_source"] = w[12]
        r["date_conflict"] = w[8] == CONFLICTED_BIOSAMPLE
    assert sum(r["date_conflict"] for r in records) == 1
    return records


def archive_coverage(records):
    projects = defaultdict(Counter)
    for r in records:
        projects[r["bioproject"]][r["lineage"]] += 1
    project_rows = [dict(bioproject=k, st22=v["ST22"], st239=v["ST239"], total=v.total()) for k, v in sorted(projects.items())]
    summaries, strata, support, date_ledger = [], [], [], []
    for basis in ("original", "curated"):
        observed = defaultdict(Counter)
        statuses = defaultdict(Counter)
        years = defaultdict(list)
        for r in records:
            lab = r[f"{basis}_year_label"]
            status, year = date_kind(lab)
            if basis == "curated" and r["date_conflict"]:
                status, year = "conflict", None
            project, lin = r["bioproject"], r["lineage"]
            statuses[lin][status] += 1
            if year is not None:
                observed[project, year][lin] += 1
                years[lin].append(year)
            date_ledger.append(dict(date_basis=basis, assembly_accession=r["assembly_accession"], bioproject=project, lineage=lin,
                                    recorded_label=lab, status=status, included_exact_year=year, curated_source=r["curated_year_source"]))
        for lin in LINEAGES:
            counts = {k: v[lin] for k, v in projects.items() if v[lin]}
            top_project = max(counts, key=lambda k: (counts[k], k))
            n = sum(counts.values())
            assert sum(statuses[lin].values()) == n
            summaries.append(dict(date_basis=basis, lineage=lin, assemblies=n, distinct_bioprojects=len(counts),
                                  top_project=top_project, top_project_n=counts[top_project], top_project_fraction=counts[top_project] / n,
                                  usable_exact_year=statuses[lin]["exact_year"], range=statuses[lin]["range"],
                                  unknown=statuses[lin]["unknown"], conflict=statuses[lin]["conflict"],
                                  first_usable_exact_year=min(years[lin]), last_usable_exact_year=max(years[lin])))
        for (project, year), v in sorted(observed.items()):
            strata.append(dict(date_basis=basis, bioproject=project, year=year, st22=v["ST22"], st239=v["ST239"],
                               both_lineages=int(min(v["ST22"], v["ST239"]) >= 1), at_least_3_each=int(min(v["ST22"], v["ST239"]) >= 3)))
        support.append(dict(date_basis=basis, observed_project_year_cells=len(observed),
                            with_both_lineages=sum(min(v["ST22"], v["ST239"]) >= 1 for v in observed.values()),
                            with_at_least_3_each=sum(min(v["ST22"], v["ST239"]) >= 3 for v in observed.values()),
                            shared_years_ignoring_project=",".join(map(str, sorted(set(years["ST22"]) & set(years["ST239"]))))))
    assert sum(r["total"] for r in project_rows) == 99 and len(project_rows) == 29
    return {"PH01_by_project.tsv": project_rows, "PH01_year_completeness.tsv": summaries, "PH01_project_year_counts.tsv": strata,
            "PH01_project_year_support.tsv": support, "PH01_date_classification.tsv": date_ledger}


def distances(root, records):
    pairs = {lin: {} for lin in LINEAGES}
    for r in read_tsv(root / PAIRWISE):
        key = tuple(sorted((r["sample_a"], r["sample_b"])))
        snps, callable_sites = int(r["snps"]), int(r["callable_sites"])
        assert key not in pairs[r["lineage"]] and callable_sites > 0 and 0 <= snps <= callable_sites
        pairs[r["lineage"]][key] = snps
    for lin, n, m in (("ST22", 2485, 33), ("ST239", 378, 122.5)):
        ids = sorted(r["sample_id"] for r in records if r["lineage"] == lin)
        assert pairs[lin].keys() == set(combinations(ids, 2)) and len(pairs[lin]) == n
        assert median(pairs[lin].values()) == m
    return pairs


def resample(records, pairs, target):
    rng = random.Random(SEED)
    scenarios = (("full_cohort", None, (71, 28)), ("exclude_PRJNA722830", PROJECT, (10, 26)))
    summary = []
    # ponytail: retain draw medians, not every repeatedly selected ID; the recorded RNG stream reproduces the selections.
    with target.open("xb") as fp, gzip.GzipFile(fileobj=fp, mode="wb", filename="", mtime=0) as gz, io.TextIOWrapper(gz, encoding="utf-8", newline="") as txt:
        writer = csv.writer(txt, delimiter="\t", lineterminator="\n")
        writer.writerow(["scenario", "draw", "median_st22_snps", "median_st239_snps", "st239_st22_ratio"])
        for scenario, omit, expected in scenarios:
            pool = {lin: sorted(r["sample_id"] for r in records if r["lineage"] == lin and r["bioproject"] != omit) for lin in LINEAGES}
            assert tuple(map(len, pool.values())) == expected
            vals = {lin: [] for lin in LINEAGES}
            ratio, gt, eq = [], 0, 0
            for draw in range(1, DRAWS + 1):
                med = []
                for lin in LINEAGES:
                    subset = sorted(rng.sample(pool[lin], SAMPLE_N))
                    med.append(median([pairs[lin][key] for key in combinations(subset, 2)]))
                    vals[lin].append(med[-1])
                a, b = med
                q = b / a if a else None
                if q is not None:
                    ratio.append(q)
                gt += int(b > a)
                eq += int(b == a)
                writer.writerow((scenario, draw, a, b, q))
            assert len(ratio) >= 2, f"Cannot summarise {scenario}: fewer than 2 finite ratios"
            row = dict(scenario=scenario, available_st22=expected[0], available_st239=expected[1], n_per_lineage=SAMPLE_N,
                       pairs_per_lineage=SAMPLE_N * (SAMPLE_N - 1) // 2, draws=DRAWS, finite_ratios=len(ratio), zero_st22_medians=DRAWS - len(ratio),
                       st239_higher=gt, tied=eq, st239_lower=DRAWS - gt - eq)
            for key, data in (("st22_snps", vals["ST22"]), ("st239_snps", vals["ST239"]), ("ratio", ratio)):
                cuts = quantiles(data, n=40, method="inclusive")
                row.update({f"median_{key}": median(data), f"q025_{key}": cuts[0], f"q975_{key}": cuts[-1]})
            if omit is not None:
                assert len(set(vals["ST22"])) == 1, "Expected all 10 eligible ST22 assemblies every draw"
            summary.append(row)
    return summary


def main(root, out):
    started, t0 = datetime.now(timezone.utc), perf_counter()
    input_paths = [PRIMARY, FROZEN, TABLE_S1, PAIRWISE, RELEASE / "Artifact_Manifest.tsv", RELEASE / "Evidence/Figure2_3_display_input_hashes.tsv", Path("02_Methods/Analysis_Plan.md")]
    before = {str(p): sha(root / p) for p in input_paths}
    manifest = {r["path"]: r["sha256"] for r in read_tsv(root / RELEASE / "Artifact_Manifest.tsv")}
    for p in (TABLE_S1, PAIRWISE):
        assert before[str(p)] == manifest[p.relative_to(RELEASE).as_posix()], f"Source edition SHA mismatch: {p}"
    fig_inputs = {r["path"]: r["sha256"] for r in read_tsv(root / RELEASE / "Evidence/Figure2_3_display_input_hashes.tsv")}
    assert before[str(PRIMARY)] == fig_inputs[PRIMARY.as_posix()], "Frozen manifest SHA mismatch"
    records = metadata(root)
    counts = archive_coverage(records)
    pairs = distances(root, records)
    out.mkdir()
    for name, rows in counts.items():
        write_tsv(out / name, rows)
    summary = resample(records, pairs, out / "PH02_fixed10_draws.tsv.gz")
    write_tsv(out / "PH02_fixed10_summary.tsv", summary)
    assert before == {str(p): sha(root / p) for p in input_paths}
    usage = resource.getrusage(resource.RUSAGE_SELF)
    report = dict(packet_id="MRSA-PH-20261205", ids=["MRSA-PH01", "MRSA-PH02"], input_sha256=before,
                  script_sha256=sha(Path(__file__)), output_sha256={p.name: sha(p) for p in sorted(out.iterdir())},
                  command=[sys.executable, *sys.argv], python=sys.version, openpyxl=openpyxl_version,
                  system=f"{platform.system()} {platform.machine()}", processes=1,
                  thread_settings={k: os.getenv(k) for k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS")},
                  max_rss=usage.ru_maxrss, max_rss_unit="bytes on macOS; KiB on Linux", elapsed_seconds=round(perf_counter() - t0, 4),
                  started_utc=started.isoformat(), completed_utc=datetime.now(timezone.utc).isoformat(),
                  seed=SEED, draws_per_rule=DRAWS, n_per_lineage=SAMPLE_N,
                  checks=["99 exact joining assembly and sample IDs", "2,863 complete unique within-lineage pairs",
                          "2,485 ST22 pairs, median 33; 378 ST239 pairs, median 122.5", "eligible cohorts 71/28 and 10/26", "source hashes unchanged"])
    with (out / "Run_Metadata.json").open("x", encoding="utf-8") as f:
        json.dump(report, f, indent=2)
        f.write("\n")
    print(f"{out}: 99 retained assemblies, 2,863 checked pairs, {DRAWS:,} draws per rule; {report['elapsed_seconds']:.3f} s")


if __name__ == "__main__":
    assert len(sys.argv) == 3, "Usage: run_archive_sampling_audit.py PROJECT_ROOT NEW_OUTPUT_DIRECTORY"
    main(Path(sys.argv[1]).resolve(strict=True), Path(sys.argv[2]).resolve())
