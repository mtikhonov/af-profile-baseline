"""PF02518 Stage 1. Run from the repository with python src/build_pool.py."""
from pathlib import Path
from hashlib import sha256
from urllib.request import urlopen
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ("https://raw.githubusercontent.com/Bitbol-Lab/Phylogeny-MSA-Transformer/"
          "b3d911148335bf19f8647d9726c28106f32cb2a5/data/Pfam_full/msa/PF02518.fasta")
DIGEST = "57d18054c4cbb103762ecdda90ce00156481ad698f2d87cd0a6cf51790641256"
ALPHABET = b"-ACDEFGHIKLMNPQRSTVWY"


def pool():
    path = ROOT / "data/PF02518.fasta"
    if not path.exists():
        path.parent.mkdir(exist_ok=True)
        with urlopen(SOURCE, timeout=90) as response:
            raw = response.read()
        if sha256(raw).hexdigest() != DIGEST:
            raise ValueError("Unexpected FASTA download")
        with path.open("xb") as stream:
            stream.write(raw)
    raw = path.read_bytes()
    if sha256(raw).hexdigest() != DIGEST:
        raise ValueError("PF02518 source checksum mismatch")
    lines = raw.splitlines()
    ids = [h[1:].decode("ascii") for h in lines[::3]]
    if (len(lines) != 80714 * 3 or len(set(ids)) != 80714
            or any(not h.startswith(b">") for h in lines[::3])
            or any(lines[2::3]) or any(len(s) != 111 for s in lines[1::3])):
        raise ValueError("Unexpected pinned FASTA record layout")
    lookup = np.full(256, 255, dtype=np.uint8)
    lookup[list(ALPHABET)] = np.arange(21)
    x = lookup[np.frombuffer(b"".join(lines[1::3]), dtype=np.uint8)].reshape(-1, 111)
    if x.max() >= 21:
        raise ValueError("Unknown residue")
    return ids, x


def reweight(x, block=1024):
    # float32 SGEMM is exact for these binary dot products (integers 0..111).
    hot = np.eye(21, dtype=np.float32)[x].reshape(len(x), -1)
    counts = np.zeros(len(x), dtype=np.int32)
    print(f"One-hot {hot.shape}, block={block}, threshold=89/111, self included")
    for i in range(0, len(x), block):
        left = slice(i, i + block)
        for j in range(i, len(x), block):
            right = slice(j, j + block)
            neighbors = (hot[left] @ hot[right].T) >= 89
            counts[left] += neighbors.sum(axis=1, dtype=np.int32)
            if i != j:
                counts[right] += neighbors.sum(axis=0, dtype=np.int32)
        if i % (10 * block) == 0:
            print(f"Rows complete: {min(i+block,len(x))}/{len(x)}", flush=True)
    for k in (0, 1023, 1024, len(x)-1):
        if counts[k] != np.count_nonzero((x == x[k]).sum(axis=1) >= 89):
            raise ValueError("Neighbor cross-check failed")
    return counts


def check(counts):
    if np.any(counts < 1):
        raise ValueError("Missing self match")
    weights = 1.0 / counts
    meff = weights.sum()
    print(f"Meff={meff:.6f}  Meff/M={meff/len(counts):.8f}  published=59189  delta={meff-59189:+.6f}")
    if abs(meff - 59189) >= 1:
        raise ValueError("Effective depth differs by at least one row. Stop.")
    return weights


if __name__ == "__main__":
    names, matrix = pool()
    print("Pool", matrix.shape, ALPHABET.decode())
    counts = reweight(matrix)
    check(counts)
    cache = ROOT / "data/PF02518.neighbors.npy"
    with cache.open("wb") as stream:
        np.save(stream, counts)
    if not np.array_equal(np.load(cache), counts):
        raise ValueError("Counts read-back failed")
    print(f"PASS: {len(counts)} counts verified")
