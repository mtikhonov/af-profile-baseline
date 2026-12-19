"""Colab entry point for the 60-query PF02518 pilot."""
import argparse
import csv
from datetime import datetime, timezone
from hashlib import sha256
import json
import math
from pathlib import Path
import statistics as stats
import subprocess
import time

from make_a3m import ROOT, build, read_pairs


def verified_jobs():
    reference = (ROOT / "results/a3m.sha256").read_text(encoding="ascii").splitlines()
    jobs = []
    for arm, count in (("natural", 20), ("profile", 40)):
        path = ROOT / "artifacts" / f"queries_{arm}.fasta"
        for header, aligned in read_pairs(path.read_bytes(), count):
            name = header[1:].decode("ascii")
            jobs.append((arm, ROOT / "a3m" / f"{name}.a3m", len(aligned.replace(b"-", b""))))
    if len(reference) != 60 or len({path for _, path, _ in jobs}) != 60:
        raise ValueError("Expected 60 distinct queries and 60 reference hashes")
    build()  # Rebuild and check all rows. Only Stage 1 writes the reference.
    for (_, path, _), expected in zip(jobs, reference):
        digest = sha256(path.read_bytes()).hexdigest()
        if expected != f"{digest}  {path.name}":
            raise ValueError(f"Stage 1 checksum or filename mismatch at {path.name}: {expected}")
    print("PASS: all 60 A3Ms match Stage 1", flush=True)
    return jobs


def score(job, folder):
    arm, path, length = job
    files = list(folder.glob(f"{path.stem}_scores_rank_001_*.json"))
    if len(files) != 1:
        raise ValueError(f"{path.stem}: expected one rank-001 score file, found {len(files)}")
    with files[0].open(encoding="utf-8") as stream:
        values = json.load(stream)["plddt"]
    if (not isinstance(values, list) or len(values) != length
            or any(type(v) not in (int, float) or not math.isfinite(v)
                   or not 0 <= v <= 100 for v in values)):
        raise ValueError(f"{path.stem}: invalid pLDDT or residue count")
    mean = stats.fmean(values)
    if mean == 0:
        raise ValueError(f"{path.stem}: all pLDDT values are zero")
    return arm, path.stem, length, mean, files[0].name


def predict(jobs, folder, weights):
    if len(jobs) == 1:
        source = jobs[0][1]
    else:
        source = folder.parent / "remaining_inputs"
        source.mkdir()
        for _, path, _ in jobs:
            (source / path.name).symlink_to(path)
    subprocess.run(["colabfold_batch", str(source), str(folder),
                    "--data", str(weights), "--skip-output", "msa,plots,pae_json",
                    "--num-models", "5", "--rank", "plddt"], check=True)
    return [score(job, folder) for job in jobs]


def write_csv(path, header, rows):
    with path.open("x", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream)
        writer.writerow(header)
        writer.writerows(rows)
    with path.open(newline="", encoding="utf-8") as stream:
        if list(csv.reader(stream)) != [header] + [list(map(str, row)) for row in rows]:
            raise ValueError(f"{path}: CSV verification failed")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=Path("/content/drive/MyDrive/colabfold_weights"))
    parser.add_argument("--results", type=Path, default=ROOT / "results")
    args = parser.parse_args()
    jobs = verified_jobs()
    run = datetime.now(timezone.utc).strftime("pf02518_%Y%m%dT%H%M%S%fZ")
    raw = ROOT / "out" / run
    results = args.results / run
    raw.mkdir(parents=True)
    results.mkdir(parents=True)
    args.data.mkdir(parents=True, exist_ok=True)
    print(f"Results: {results}", flush=True)
    print(f"First natural query: {jobs[0][1].stem}", flush=True)
    start = time.perf_counter()
    rows = predict(jobs[:1], raw / "first", args.data)
    elapsed = time.perf_counter() - start
    print(f"First query {rows[0][1]}: rank 1 mean pLDDT={rows[0][3]:.3f}, "
          f"wall time={elapsed:.1f} s (including startup and any weight download)", flush=True)
    columns = ["arm", "id", "length", "mean_plddt", "score_file"]
    write_csv(results / "first.csv", columns + ["wall_seconds"], [(*rows[0], elapsed)])
    print("Continuing with the remaining 59 queries", flush=True)
    rows.extend(predict(jobs[1:], raw / "remaining", args.data))
    write_csv(results / "queries.csv", columns, rows)
    summary = []
    print("Natural protocol check: published median 88.0 (SD 6.0).")
    for arm, count in (("natural", 20), ("profile", 40)):
        scores = [row[3] for row in rows if row[0] == arm]
        if len(scores) != count:
            raise ValueError(f"Incomplete {arm} arm")
        median, sd, mean = stats.median(scores), stats.stdev(scores), stats.fmean(scores)
        summary.append((arm, count, median, sd, mean))
        print(f"{arm}: n={count} median={median:.3f} SD={sd:.3f} mean={mean:.3f}")
        if arm == "natural":
            print(f"Natural median minus published: {median-88:+.3f} points. "
                  "Interpret the profile only if the natural control agrees.")
    write_csv(results / "summary.csv", ["arm", "n", "median", "sample_sd", "mean"], summary)
    print(f"Verified CSVs: {results}")


if __name__ == "__main__":
    main()
