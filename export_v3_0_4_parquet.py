"""Fast streaming CSV-to-Parquet exporter (Zstd) for rubble-bench v3.0.4 release assets.

Prefers `pyarrow` streaming reader/writer (constant low RAM), with a `polars` fallback.

Usage:
    python export_v3_0_4_parquet.py ^
        --input C:\\rubble-bench\\runs\\explore_roche_breakup_1798476878\\results.csv ^
        --output C:\\rubble-bench\\releases\\roche_breakup_v3_0_3_1009k.parquet ^
        --expected-rows 1008952
"""

from __future__ import annotations

import argparse
import hashlib
import time
from pathlib import Path


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        while True:
            chunk = f.read(8 * 1024 * 1024)
            if not chunk:
                break
            h.update(chunk)
    return h.hexdigest()


def _export_pyarrow(src: Path, dst: Path) -> tuple[int, list[str]]:
    import pyarrow as pa
    import pyarrow.csv as pacsv
    import pyarrow.parquet as pq

    read_opts = pacsv.ReadOptions(block_size=16 * 1024 * 1024)
    convert_opts = pacsv.ConvertOptions(
        column_types={
            "stage": pa.int8(),
            "run_id": pa.int64(),
            "seed": pa.uint64(),
            "q_over_r_roche": pa.float64(),
            "v_imp": pa.float64(),
            "impact_b": pa.float64(),
            "mu_s": pa.float64(),
            "mu_r": pa.float64(),
            "c_adh": pa.float64(),
            "e_n": pa.float64(),
            "spin0": pa.float64(),
            "m_lr_frac": pa.float64(),
            "primary_metric": pa.float64(),
            "secondary_metric": pa.float64(),
            "m_ej_frac": pa.float64(),
            "fragments": pa.int32(),
            "max_omega": pa.float64(),
            "e_diss": pa.float64(),
            "dP": pa.float64(),
            "dL_tot": pa.float64(),
            "anomaly_score": pa.float64(),
            "flag": pa.string(),
        }
    )

    reader = pacsv.open_csv(src, read_options=read_opts, convert_options=convert_opts)
    writer = None
    total_rows = 0
    try:
        for batch in reader:
            if writer is None:
                writer = pq.ParquetWriter(
                    dst,
                    batch.schema,
                    compression="zstd",
                    compression_level=9,
                    use_dictionary=["flag"],
                )
            writer.write_batch(batch)
            total_rows += batch.num_rows
    finally:
        if writer is not None:
            writer.close()

    pf = pq.ParquetFile(dst)
    verified_rows = pf.metadata.num_rows
    col_names = [pf.schema_arrow.field(i).name for i in range(len(pf.schema_arrow))]
    if verified_rows != total_rows:
        raise RuntimeError(f"Row mismatch: wrote {total_rows}, Parquet reports {verified_rows}")
    return verified_rows, col_names


def _export_polars(src: Path, dst: Path) -> tuple[int, list[str]]:
    import polars as pl

    lf = pl.scan_csv(src, infer_schema_length=10_000)
    lf.sink_parquet(dst, compression="zstd", compression_level=9)
    pf = pl.scan_parquet(dst)
    rows = int(pf.select(pl.len()).collect().item())
    cols = list(pf.collect_schema().names())
    return rows, cols


def main() -> int:
    parser = argparse.ArgumentParser(description="Stream rubble-bench explorer CSV to Zstd Parquet")
    parser.add_argument("--input", required=True, help="Path to results.csv")
    parser.add_argument("--output", required=True, help="Destination .parquet path")
    parser.add_argument("--expected-rows", type=int, default=None, help="Optional expected row count check")
    args = parser.parse_args()

    src = Path(args.input)
    dst = Path(args.output)
    if not src.is_file():
        print(f"ERROR: input not found: {src}")
        return 1
    dst.parent.mkdir(parents=True, exist_ok=True)

    t0 = time.perf_counter()
    engine = "pyarrow"
    try:
        rows, cols = _export_pyarrow(src, dst)
    except ImportError:
        engine = "polars"
        rows, cols = _export_polars(src, dst)
    dt = time.perf_counter() - t0

    src_mb = src.stat().st_size / (1024 * 1024)
    dst_mb = dst.stat().st_size / (1024 * 1024)
    ratio = src_mb / dst_mb if dst_mb > 0 else 0.0
    digest = _sha256(dst)

    print(f"OK [{engine}] {src.name} -> {dst}")
    print(f"  rows   : {rows:,} | cols: {len(cols)} ({', '.join(cols[:4])} ... {cols[-1]})")
    print(f"  size   : {src_mb:.2f} MB CSV -> {dst_mb:.2f} MB Parquet ({ratio:.2f}x smaller)")
    print(f"  time   : {dt:.2f}s")
    print(f"  sha256 : {digest}")

    if args.expected_rows is not None and rows != args.expected_rows:
        print(f"WARNING: expected {args.expected_rows:,} rows, got {rows:,} rows!")
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
