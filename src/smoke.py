"""Check the local environment and verify a CSV round trip."""

import csv
import platform
import subprocess
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def check_gpu():
    try:
        result = subprocess.run(
            ["nvidia-smi", "-L"], capture_output=True, text=True
        )
    except FileNotFoundError:
        print("no GPU")
        return False

    print(result.stdout.strip() or result.stderr.strip() or "no GPU")
    return result.returncode == 0 and result.stdout.startswith("GPU ")


def main():
    commit = subprocess.check_output(
        ["git", "rev-parse", "HEAD"], cwd=ROOT, text=True
    ).strip()
    print(f"Commit: {commit}")
    print(f"Python: {platform.python_version()}")
    gpu = check_gpu()

    files = sorted(path for path in (ROOT / "data").rglob("*") if path.is_file())
    if not files:
        print("data/ empty or absent")
    for path in files:
        print(f"{path.relative_to(ROOT).as_posix()} ({path.stat().st_size} bytes)")

    output = ROOT / "results" / "smoke.csv"
    output.parent.mkdir(exist_ok=True)
    rows = [
        ["commit", "timestamp_utc", "gpu_found"],
        [commit, datetime.now(timezone.utc).isoformat(), str(gpu)],
    ]
    with output.open("w", encoding="utf-8", newline="") as stream:
        csv.writer(stream).writerows(rows)

    contents = output.read_text(encoding="utf-8")
    if list(csv.reader(contents.splitlines())) != rows:
        raise ValueError("results/smoke.csv failed read-back verification")
    print(contents, end="")


if __name__ == "__main__":
    main()
