#!/usr/bin/env python3
"""Download GEO supplementary files and series matrix for a public dataset.

Designed for GSE138266 but works for any GEO series accession that stores files
under the standard GEO FTP layout.
"""
from __future__ import annotations

import argparse
import ftplib
import hashlib
import tarfile
import zipfile
from pathlib import Path

GEO_HOST = "ftp.ncbi.nlm.nih.gov"


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--accession", default="GSE138266", help="GEO series accession")
    p.add_argument(
        "--outdir",
        default="./public_datasets/GSE138266",
        help="Destination directory for downloaded files",
    )
    p.add_argument(
        "--extract-archives",
        action="store_true",
        help="Extract zip/tar archives after download",
    )
    p.add_argument(
        "--overwrite",
        action="store_true",
        help="Redownload files even if they already exist",
    )
    return p.parse_args()


def geo_series_prefix(accession: str) -> str:
    head = "".join(ch for ch in accession if ch.isalpha())
    tail = "".join(ch for ch in accession if ch.isdigit())
    if len(tail) <= 3:
        return f"{head}nnn"
    return f"{head}{tail[:-3]}nnn"


def ftp_list(ftp: ftplib.FTP, remote_dir: str) -> list[str]:
    items: list[str] = []
    ftp.cwd(remote_dir)
    ftp.retrlines("NLST", items.append)
    return sorted(Path(x).name for x in items)


def ensure_dir(path: Path) -> None:
    path.mkdir(parents=True, exist_ok=True)


def md5sum(path: Path, chunk_size: int = 1024 * 1024) -> str:
    h = hashlib.md5()
    with path.open("rb") as fh:
        while True:
            block = fh.read(chunk_size)
            if not block:
                break
            h.update(block)
    return h.hexdigest()


def download_file(
    ftp: ftplib.FTP,
    remote_dir: str,
    filename: str,
    local_path: Path,
    overwrite: bool = False,
) -> None:
    if local_path.exists() and not overwrite:
        print(f"[skip] {local_path} already exists")
        return
    ensure_dir(local_path.parent)
    ftp.cwd(remote_dir)
    print(f"[download] {filename} -> {local_path}")
    with local_path.open("wb") as out:
        ftp.retrbinary(f"RETR {filename}", out.write)


def maybe_extract_archive(path: Path, outdir: Path) -> None:
    name = path.name.lower()
    target = outdir / "extracted" / path.stem
    ensure_dir(target)
    if name.endswith(".zip"):
        print(f"[extract] {path.name} -> {target}")
        with zipfile.ZipFile(path) as zf:
            zf.extractall(target)
    elif name.endswith((".tar", ".tar.gz", ".tgz", ".tar.bz2", ".tbz2", ".tar.xz")):
        print(f"[extract] {path.name} -> {target}")
        with tarfile.open(path) as tf:
            tf.extractall(target)
    else:
        print(f"[extract] skip unsupported archive type: {path.name}")


def write_inventory(root: Path) -> Path:
    out = root / "download_inventory.tsv"
    rows = ["relative_path\tsize_bytes\tmd5\n"]
    for path in sorted(p for p in root.rglob("*") if p.is_file()):
        rows.append(f"{path.relative_to(root)}\t{path.stat().st_size}\t{md5sum(path)}\n")
    out.write_text("".join(rows))
    return out


def main() -> None:
    args = parse_args()
    accession = args.accession.strip()
    outdir = Path(args.outdir).resolve()
    ensure_dir(outdir)

    prefix = geo_series_prefix(accession)
    base_dir = f"/geo/series/{prefix}/{accession}"
    suppl_dir = f"{base_dir}/suppl"
    matrix_dir = f"{base_dir}/matrix"

    print(f"[geo] accession={accession}")
    print(f"[geo] FTP prefix={prefix}")

    with ftplib.FTP(GEO_HOST) as ftp:
        ftp.login()

        downloaded: list[Path] = []

        try:
            suppl_files = ftp_list(ftp, suppl_dir)
            print(f"[geo] supplementary files found: {len(suppl_files)}")
            for fn in suppl_files:
                local = outdir / "suppl" / fn
                download_file(ftp, suppl_dir, fn, local, overwrite=args.overwrite)
                downloaded.append(local)
        except ftplib.error_perm as exc:
            print(f"[warn] could not list supplementary directory: {exc}")

        try:
            matrix_files = ftp_list(ftp, matrix_dir)
            print(f"[geo] series matrix files found: {len(matrix_files)}")
            for fn in matrix_files:
                local = outdir / "matrix" / fn
                download_file(ftp, matrix_dir, fn, local, overwrite=args.overwrite)
                downloaded.append(local)
        except ftplib.error_perm as exc:
            print(f"[warn] could not list series matrix directory: {exc}")

    if not downloaded:
        raise SystemExit("No GEO files were downloaded. Check the accession or network access.")

    if args.extract_archives:
        for path in downloaded:
            if path.suffix.lower() == ".zip" or ".tar" in path.name.lower():
                maybe_extract_archive(path, outdir)

    inv = write_inventory(outdir)
    print(f"[done] wrote inventory: {inv}")
    print(f"[done] GEO files ready under: {outdir}")


if __name__ == "__main__":
    main()
