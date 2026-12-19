"""Construct and verify query-anchored A3Ms from aligned FASTA records."""
from hashlib import sha256
from pathlib import Path
import string
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
LOWER = string.ascii_lowercase.encode()


def read_pairs(raw, count):
    lines = raw.splitlines()
    if len(lines) != 2 * count or any(not h.startswith(b">") for h in lines[::2]):
        raise ValueError(f"Expected {count} two-line FASTA records")
    return list(zip(lines[::2], lines[1::2]))


def build(*, record_reference=False):
    art = ROOT / "artifacts"
    out = ROOT / "a3m"
    out.mkdir(exist_ok=True)
    context = read_pairs((art / "context.fasta").read_bytes(), 80714)
    originals = [s.replace(b"-", b"") for _, s in context]
    if any(len(s) != 111 for _, s in context):
        raise ValueError("Invalid context width")
    matrix = np.frombuffer(b"".join(s for _, s in context), dtype="u1").reshape(-1, 111)
    checksums = []
    for arm, count in [("natural", 20), ("profile", 40)]:
        queries = read_pairs((art / f"queries_{arm}.fasta").read_bytes(), count)
        for header, aligned in queries:
            name = header[1:].decode("ascii")
            if len(aligned) != 111 or not name.replace("_", "").isalnum():
                raise ValueError("Invalid query")
            query = aligned.replace(b"-", b"")
            gaps = np.frombuffer(aligned, dtype="u1") == ord("-")
            rows = matrix.copy()
            # At query gaps, encode residues in lowercase and remove double gaps.
            for col in np.flatnonzero(gaps):
                vals = rows[:, col]
                vals[:] = np.where(vals == ord("-"), 0, vals + 32)
            path = out / f"{name}.a3m"
            with path.open("wb") as stream:
                stream.write(header + b"\n" + query + b"\n")
                for (h, _), row in zip(context, rows):
                    stream.write(h + b"\n" + row.tobytes().replace(b"\0", b"") + b"\n")
            raw = path.read_bytes()
            records = read_pairs(raw, len(context) + 1)
            h, q = records[0]
            if h != header or q != query or not q.isalpha() or not q.isupper():
                raise ValueError(f"{name}: invalid query")
            for i, (h, row) in enumerate(records[1:]):
                if h != context[i][0] or row.upper().replace(b"-", b"") != originals[i]:
                    raise ValueError(f"{name}: residue loss or wrong row {i}")
                matches = row.translate(None, LOWER)
                if len(matches) != len(q) or matches.translate(None, b"-ACDEFGHIKLMNPQRSTVWY"):
                    raise ValueError(f"{name}: register error at row {i}")
            digest = sha256(raw).hexdigest()
            print(f"{path.name} {digest}", flush=True)
            checksums.append(f"{digest}  {path.name}\n")
        print(f"PASS {arm}: {count} queries, {count*len(context):,} context rows verified")
    if {p.name for p in out.glob("*.a3m")} != {s.split()[1] for s in checksums}:
        raise ValueError("Unexpected A3M files")
    if record_reference:
        manifest = ROOT / "results/a3m.sha256"
        with manifest.open("wb") as stream:
            stream.write("".join(checksums).encode())
        if manifest.read_text().splitlines(keepends=True) != checksums:
            raise ValueError("Checksum manifest read-back failed")
    return checksums


if __name__ == "__main__":
    build()
