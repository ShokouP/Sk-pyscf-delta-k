"""Reproduce coefficient counts from saved monomer bounds. No integral generation."""
import argparse
import hashlib
import json
import math
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from deltak.atg import dense_storage


def evaluate(source, cap_mb, width, distance):
    raw = source.read_bytes().replace(b"\r\n", b"\n")
    data = json.loads(raw)
    row, = [r for r in data["rows"] if r["distance_A"] == distance]
    n = data["moment_data"]["n"]
    k = math.isqrt(n - 1) + 1
    result = dense_storage(n, n, row["cosine_lower"], row["crossed"]["rtol"],
                           k*k, word_bytes=width, cap_mb=cap_mb)
    product = 16*n*n/1.e6
    rings = 16*width*n*k*k/1.e6
    return dict(
        geometry=data["geometry"], source_sha256=hashlib.sha256(raw).hexdigest(),
        n=n, k=k, distance_A=distance, rtol=row["crossed"]["rtol"],
        cosine_lower=row["cosine_lower"], four_core=result,
        explicit_two_rings_MB=rings, rings_fit_by_size=rings <= cap_mb,
        product_f64_MB=product, product_rel_upper=row["product_rel_upper"],
        product_passes=(product <= cap_mb and row["product_rel_upper"] <= row["crossed"]["rtol"]),
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input", type=Path, default=ROOT / "experiments" / "observations")
    p.add_argument("--distance", type=float, default=18.)
    p.add_argument("--word-bytes", type=int, default=2)
    p.add_argument("--cap-mb", type=float, nargs=3, default=(112., 112., 144.))
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    names = ("caffeine", "estradiol", "strychnine")
    rows = [evaluate(a.input / f"axial-{name}.json", cap, a.word_bytes, a.distance)
            for name, cap in zip(names, a.cap_mb)]
    for row in rows:
        print(row["geometry"], row["explicit_two_rings_MB"],
              row["four_core"]["required_MB_lower"], row["product_f64_MB"])
    report = dict(rows=rows, scope=(
        "Conditional on the spectral theorem. Explicit untied four-core maps, "
        "all six edges allowed, per-term xy<=k^2. No FP16 fit, no peak memory measurement."
    ))
    with a.out.open("x", encoding="utf8") as fp:
        fp.write(json.dumps(report, allow_nan=False, indent=2) + "\n")
