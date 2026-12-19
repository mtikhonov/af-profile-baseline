"""Run Stage 1 from the checked neighbor counts. No structure prediction."""
import json
import numpy as np
from build_pool import ALPHABET, ROOT, check, pool
from make_a3m import build, read_pairs


def save(name, ids, matrix):
    path = ROOT / "artifacts" / (name + ".fasta")
    path.parent.mkdir(exist_ok=True)
    alphabet = np.frombuffer(ALPHABET, dtype="u1")
    records = [(b">" + ident.encode(), alphabet[row].tobytes())
               for ident, row in zip(ids, matrix)]
    with path.open("wb") as stream:
        for h, s in records:
            stream.write(h + b"\n" + s + b"\n")
    if read_pairs(path.read_bytes(), len(matrix)) != records:
        raise ValueError(f"{name} read-back failed")


def summarize(label, rows):
    lengths = np.count_nonzero(rows, axis=1)
    low, q1, med, q3, high = np.percentile(lengths, [0, 25, 50, 75, 100])
    print(f"{label} n={len(rows)} min={low:g} Q1={q1:g} median={med:g} "
          f"Q3={q3:g} IQR={q3-q1:g} max={high:g} mean={lengths.mean():.3f}")
    return np.bincount(lengths, minlength=112).cumsum() / len(rows)


def diagnostics(x, samples, natural, p):
    print("Ungapped lengths (residues)")
    a = summarize("Profile", samples)
    b = summarize("Natural queries", natural)
    c = summarize("Natural pool", x)
    print(f"KS profile vs pool={max(abs(a-c)):.5f}, vs natural queries={max(abs(a-b)):.5f}")
    n = len(samples)
    observed = np.eye(21)[samples].mean(axis=0)
    error = observed - p
    # Compare the largest column discrepancy and aggregate signed biases
    # to independent multinomial draws with the same n and probabilities.
    def stats(delta):
        tv = np.abs(delta).sum(axis=-1) / 2
        return np.stack([tv.mean(axis=-1), tv.max(axis=-1),
                         np.abs(delta.mean(axis=-2)).max(axis=-1)], axis=-1)

    rng = np.random.default_rng(2520)
    sims = np.stack([rng.multinomial(n, col, size=5000) for col in p], axis=1)
    null = stats(sims / n - p)
    values = stats(error)
    tails = (1 + (null >= values).sum(axis=0)) / (len(null) + 1)
    print("Marginals: mean column TV, max column TV, max absolute mean state bias")
    print("Observed", values, "Monte Carlo upper tails", tails)
    print(f"Gap fraction observed={observed[:,0].mean():.6f} expected={p[:,0].mean():.6f}")
    nearest = np.array([(x == row).sum(axis=1).max() for row in samples])
    print("Nearest aligned natural matches /111 by profile ID:", nearest.tolist())
    print(f"Median identity={np.median(nearest)/111:.2%}, range={nearest.min()/111:.2%}–{nearest.max()/111:.2%}")
    copies = np.count_nonzero(nearest >= 100)
    print(f"Near copies (>=90%): {copies}/{n} ({copies/n:.2%})")
    if copies or np.any(tails < 0.001):
        raise ValueError("Near copy or extreme marginal discrepancy. Stop.")
    print("PASS: marginal and near-copy checks")


def main():
    cfg = json.loads((ROOT / "configs/pf02518.yaml").read_text())
    ids, x = pool()
    w = check(np.load(ROOT / "data/PF02518.neighbors.npy"))
    alpha = cfg["pseudocount_total_per_column"]
    counts = np.array([np.bincount(col, weights=w, minlength=21) for col in x.T])
    p = (counts + alpha / 21) / (w.sum() + alpha)
    np.testing.assert_allclose(p.sum(axis=1), 1)
    print(f"21 states including gap, uniform pseudocount mass {alpha} per column")
    rng = np.random.default_rng(cfg["profile_seed"])
    n = cfg["profile_count"]
    samples = np.column_stack([rng.choice(21, size=n, p=col) for col in p])
    idx = np.random.default_rng(cfg["natural_seed"]).choice(
        len(x), size=cfg["natural_count"], replace=False)
    names = [ids[i] for i in idx]
    print("Natural IDs:", ", ".join(names))
    save("context", ids, x)
    save("queries_natural", names, x[idx])
    save("queries_profile", [f"profile_{k+1:02d}" for k in range(n)], samples)
    build(record_reference=True)
    diagnostics(x, samples, x[idx], p)


if __name__ == "__main__":
    main()
