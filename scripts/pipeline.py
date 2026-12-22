"""Run from the repository root with python -m scripts.pipeline."""

import argparse
import platform
from importlib.metadata import version
from pathlib import Path

from . import annotation
from . import data_loader as loader
from .preprocessing import LOCUS, clean
from .statistics import positions, summarize
from .visualization import render

ROOT = Path(__file__).resolve().parents[1]
BUNDLED = ROOT / "data" / "snapshot"


def run(out, *, snapshot=BUNDLED, source=None, refresh=False, count=None):
    out = Path(out)
    if source is not None or refresh:
        cache = out / "data" / "snapshot"
        if cache.resolve() == BUNDLED.resolve():
            raise ValueError("Use a separate --out directory to preserve the bundled snapshot")
        if refresh:
            path, ref_file, meta = loader.download(out / "data" / "raw")
        else:
            path, ref_file = Path(source), BUNDLED / "refseq.fasta.gz"
            meta = dict(
                source=path.name,
                downloaded="unknown",
                processed=loader.today(),
                reference_url=loader.FASTA,
                reference_source="bundled " + loader.REFSEQ,
            )
        reference = loader.read_reference(ref_file)
        raw, scan = loader.project(path)
        meta.update(scan)
        frame, excluded, qc = clean(raw, reference)
        cache.mkdir(exist_ok=True, parents=True)
        limit = count if count is not None else (250 if refresh else 0)
        annotation.fetch(frame, limit, cache / "vep.json")
        meta["vep_sha256"] = loader.digest(cache / "vep.json")
        loader.save_projection(raw, cache, reference, meta)
        snapshot = cache
    else:
        if count is not None:
            raise ValueError("--vep-count is only for --refresh or --input")
        raw, reference, meta = loader.replay(snapshot)
        frame, excluded, qc = clean(raw, reference)
    if loader.digest(snapshot / "vep.json") != meta["vep_sha256"]:
        raise ValueError("VEP snapshot integrity check failed")
    df, vep = annotation.replay_annotations(frame, snapshot)
    tables, results = out / "data" / "processed", out / "results"
    for folder in (tables, results / "figures", out / "report"):
        folder.mkdir(parents=True, exist_ok=True)
    df.to_csv(tables / "tp53_variants.csv", index=False)
    excluded.to_csv(tables / "excluded.csv", index=False)
    summarize(df).to_csv(results / "summary.csv", index=False)
    positions(df).to_csv(results / "positions.csv", index=False)
    qc.update(
        vep=vep,
        locus=LOCUS,
        source=meta,
        python=platform.python_version(),
        packages={
            pkg: version(pkg)
            for pkg in ("pandas", "numpy", "matplotlib", "biopython", "cyvcf2", "requests")
        },
    )
    loader.write_json(results / "qc.json", qc)
    render(df, qc, out, reference)
    print(
        f"{len(df):,} retained | {len(excluded):,} excluded | "
        f"{vep['matched_alleles']:,} MANE matches | {out.resolve()}"
    )
    return df, qc


def main():
    parser = argparse.ArgumentParser(description="TP53 on GRCh38. Offline replay by default.")
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument(
        "--refresh", action="store_true", help="Download NCBI summary, RefSeq and VEP"
    )
    modes.add_argument(
        "--input", type=Path, help="Local ClinVar summary or ClinVar VCF, optionally gzipped"
    )
    modes.add_argument("--snapshot", type=Path, help="Replay an existing data/snapshot directory")
    parser.add_argument(
        "--out", type=Path, help="Output root (default runs/latest for new sources)"
    )
    parser.add_argument(
        "--vep-count", type=int, help="Max public alleles sent to Ensembl (refresh 250, input 0)"
    )
    args = parser.parse_args()
    if args.vep_count is not None and args.vep_count < 0:
        parser.error("VEP count must be nonnegative")
    out = args.out or (
        ROOT / "runs/latest" if args.input or args.refresh or args.snapshot else ROOT
    )
    run(
        out,
        snapshot=args.snapshot or BUNDLED,
        source=args.input,
        refresh=args.refresh,
        count=args.vep_count,
    )


if __name__ == "__main__":
    main()
