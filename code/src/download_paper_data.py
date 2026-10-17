"""Download pinned AbductGRN input and evaluation files.

The default action is read-only. Example:
    python download_paper_data.py --plan
    python download_paper_data.py --fetch beeline-networks scperturb-dixit --extract
"""

from __future__ import annotations

from heargrn.paths import data_path, cellline_path

import argparse
import datetime as dt
import hashlib
import json
import os
from pathlib import Path
import sys
import time
import urllib.error
import urllib.request
import zipfile


DEFAULT_ROOT = data_path('')
ZENODO_BEELINE = "https://zenodo.org/api/records/19009603/files"
ZENODO_SCPERTURB = "https://zenodo.org/api/records/13350497/files"

DATA = {
    "beeline-networks": {
        "role": "evaluation + independent TF lists; ChIP and STRING are partial references",
        "url": f"{ZENODO_BEELINE}/BEELINE-Networks.zip/content",
        "relative": "official_beeline_v4/BEELINE-Networks.zip",
        "bytes": 16824176,
        "md5": "a7dca84d302bb127bad962ae52815662",
        "record": "Zenodo 19009603 (BEELINE data v4)",
    },
    "beeline-data-v4": {
        "role": "input expression + simulation generating networks; optional when local older BEELINE-data is used",
        "url": f"{ZENODO_BEELINE}/BEELINE-data.zip/content",
        "relative": "official_beeline_v4/BEELINE-data.zip",
        "bytes": 262296806,
        "md5": "9ea93065004f2f12022adeeaf3728edd",
        "record": "Zenodo 19009603 (BEELINE data v4)",
    },
    "scperturb-dixit": {
        "role": "perturbation-response evaluation; TF perturbations, not binding truth",
        "url": f"{ZENODO_SCPERTURB}/DixitRegev2016_K562_TFs_13_days.h5ad/content",
        "relative": "scperturb_v1.4/DixitRegev2016_K562_TFs_13_days.h5ad",
        "bytes": 121166672,
        "md5": "b594d224cf17b268cd7e02efc976cea7",
        "record": "Zenodo 13350497 (scPerturb RNA v1.4)",
    },
    "scperturb-norman": {
        "role": "optional perturbation-response evaluation; check perturbed genes are in TF list",
        "url": f"{ZENODO_SCPERTURB}/NormanWeissman2019_filtered.h5ad/content",
        "relative": "scperturb_v1.4/NormanWeissman2019_filtered.h5ad",
        "bytes": 698680199,
        "md5": "c870e6967d91c017d9da827bab183cd6",
        "record": "Zenodo 13350497 (scPerturb RNA v1.4)",
    },
    "scperturb-replogle": {
        "role": "optional perturbation-response evaluation; TF subset only",
        "url": f"{ZENODO_SCPERTURB}/ReplogleWeissman2022_K562_essential.h5ad/content",
        "relative": "scperturb_v1.4/ReplogleWeissman2022_K562_essential.h5ad",
        "bytes": 1546729675,
        "md5": "d8cba17576d1a8afc0f7d71b79cad0f7",
        "record": "Zenodo 13350497 (scPerturb RNA v1.4)",
    },
    "bmmc-multiome": {
        "role": "optional paired RNA/ATAC input; not independent edge truth",
        "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE194nnn/GSE194122/suppl/GSE194122_openproblems_neurips2021_multiome_BMMC_processed.h5ad.gz",
        "relative": "GSE194122_openproblems_neurips2021_multiome_BMMC_processed.h5ad.gz",
        "bytes": 2917117242,
        "md5": None,
        "record": "GEO GSE194122",
        "already_usable": "GSE194122_openproblems_neurips2021_multiome_BMMC_processed.h5ad",
    },
    "jaspar2026": {
        "role": "optional motif prior/input; not edge truth",
        "url": "https://jaspar.elixir.no/download/data/2026/CORE/JASPAR2026_CORE_vertebrates_non-redundant_pfms_meme.txt",
        "relative": "JASPAR2026_CORE_vertebrates_non-redundant_pfms_meme.txt",
        "bytes": None,
        "md5": None,
        "record": "JASPAR 2026 CORE vertebrates non-redundant",
        "already_usable": "JASPAR2026_CORE_vertebrates_non-redundant_pfms.meme",
    },
    "gencode-v49": {
        "role": "optional GRCh38 gene annotation for peak-to-gene mapping",
        "url": "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_49/gencode.v49.annotation.gtf.gz",
        "relative": "gencode.v49.annotation.gtf.gz",
        "bytes": 93374019,
        "md5": None,
        "record": "GENCODE human release 49",
        "already_usable": "gencode.V49.annotation.gtf",
    },
    "javierre-pchic": {
        "role": "external primary-blood promoter capture Hi-C structural reference; not complete causal edge truth",
        "url": "https://osf.io/download/63hh4/",
        "relative": "PCHiC_peak_matrix_cutoff5.txt.gz",
        "bytes": 104275699,
        "md5": "447698a6bc64dcf450bcd0eefe0f7e29",
        "record": "Javierre et al. 2016 OSF file 63hh4 (GRCh37)",
    },
    "hocomoco12-core": {
        "role": "independent motif collection for structural-reference construction",
        "url": "https://hocomoco12.autosome.org/final_bundle/hocomoco12/H12CORE/formatted_motifs/H12CORE_meme_format.meme",
        "relative": "H12CORE_meme_format.meme",
        "bytes": 1619601,
        "md5": "fd5ca2175e1a0230973cc69cfb734c12",
        "record": "HOCOMOCO v12 CORE MEME motifs",
    },
    "hg19-to-hg38-chain": {
        "role": "coordinate conversion for Javierre GRCh37 contacts to BMMC GRCh38",
        "url": "https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/hg19ToHg38.over.chain.gz",
        "relative": "hg19ToHg38.over.chain.gz",
        "bytes": 227698,
        "md5": "35887f73fe5e2231656504d1f6430900",
        "record": "UCSC hg19ToHg38 chain",
    },
    "javierre-pir-activity": {
        "role": "optional independent active-PIR sensitivity for monocytes and naive CD4 T cells",
        "url": "https://raw.githubusercontent.com/Steven-M-Hill/PCHiC-specificity-score-analysis/master/PIRactivity.Rds",
        "relative": "Javierre2016_PIRactivity.Rds",
        "bytes": 2673179,
        "md5": "6e6468481f44739a7c5d7cd50198f2a8",
        "record": "Javierre et al. 2016 specificity-score analysis GitHub",
    },
}


def digest(path: Path, algorithm: str) -> str:
    h = hashlib.new(algorithm)
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(8 * 1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def status(spec: dict, root: Path) -> str:
    usable = spec.get("already_usable")
    if usable and (root / usable).is_file():
        return f"available: {root / usable}"
    dest = root / spec["relative"]
    if not dest.exists():
        part = dest.with_name(dest.name + ".part")
        return f"partial: {part.stat().st_size:,} bytes" if part.exists() else "missing"
    if spec["bytes"] is not None and dest.stat().st_size != spec["bytes"]:
        return "INVALID SIZE: existing file left untouched"
    if spec["md5"] and digest(dest, "md5") != spec["md5"]:
        return "INVALID MD5: existing file left untouched"
    return f"verified: {dest}" if spec["md5"] else f"present (no upstream MD5): {dest}"


def download(spec: dict, root: Path) -> tuple[Path, str]:
    dest = root / spec["relative"]
    state = status(spec, root)
    if state.startswith(("available:", "verified:", "present ")):
        return dest, state
    if state.startswith("INVALID"):
        raise ValueError(f"{dest}: {state}; inspect or move it manually")
    dest.parent.mkdir(parents=True, exist_ok=True)
    part = dest.with_name(dest.name + ".part")
    for attempt in range(1, 4):
        offset = part.stat().st_size if part.exists() else 0
        headers = {"User-Agent": "AbductGRN-data-downloader/1.0 (research reproducibility)"}
        if offset:
            headers["Range"] = f"bytes={offset}-"
        try:
            request = urllib.request.Request(spec["url"], headers=headers)
            with urllib.request.urlopen(request, timeout=90) as response:
                code = response.status
                if offset and code != 206:
                    # The host ignored Range: restart rather than append duplicate content.
                    offset = 0
                mode = "ab" if offset else "wb"
                with part.open(mode) as out:
                    while True:
                        chunk = response.read(8 * 1024 * 1024)
                        if not chunk:
                            break
                        out.write(chunk)
            break
        except (OSError, urllib.error.URLError) as exc:
            if attempt == 3:
                raise RuntimeError(f"download failed after 3 attempts; resume file retained: {part}") from exc
            time.sleep(2 ** attempt)
    if spec["bytes"] is not None and part.stat().st_size != spec["bytes"]:
        raise ValueError(f"size mismatch for {part}: got {part.stat().st_size}, expected {spec['bytes']}")
    if spec["md5"] and digest(part, "md5") != spec["md5"]:
        raise ValueError(f"MD5 mismatch for {part}; file retained for inspection")
    sha256 = digest(part, "sha256")
    os.replace(part, dest)
    return dest, sha256


def extract_zip(archive: Path, root: Path) -> None:
    if not archive.is_file():
        return
    target = root / "official_beeline_v4" / "extracted"
    base = target.resolve()
    with zipfile.ZipFile(archive) as zf:
        for item in zf.infolist():
            candidate = (base / item.filename).resolve()
            if not candidate.is_relative_to(base) or item.filename.startswith(("/", "\\")):
                raise ValueError(f"unsafe ZIP member: {item.filename}")
        zf.extractall(base)
    print(f"extracted {archive.name} -> {base}")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=DEFAULT_ROOT)
    parser.add_argument("--plan", action="store_true", help="list files without downloading (default)")
    parser.add_argument("--fetch", nargs="+", choices=sorted(DATA), metavar="NAME")
    parser.add_argument("--extract", action="store_true", help="extract selected BEELINE ZIP archives after checksum verification")
    # argparse stops consuming ``nargs='+'`` at the next option. Allow names
    # after --extract too, so the order of these two options is immaterial.
    args, trailing = parser.parse_known_args()
    if trailing:
        if not args.fetch or any(name not in DATA for name in trailing):
            parser.error("unrecognized arguments: " + " ".join(trailing))
        args.fetch.extend(trailing)
    root = args.root.expanduser().resolve()
    if not args.fetch:
        for name, spec in DATA.items():
            mb = f"{spec['bytes'] / 1e6:.1f} MB" if spec["bytes"] is not None else "size varies"
            print(f"{name:21} {mb:>12}  {status(spec, root)}")
            print(f"    role={spec['role']}; source={spec['record']}")
        return 0
    manifest_dir = root / "abductgrn_download_manifests"
    manifest_dir.mkdir(parents=True, exist_ok=True)
    for name in args.fetch:
        spec = DATA[name]
        print(f"[{name}] {status(spec, root)}", flush=True)
        try:
            path, outcome = download(spec, root)
            if outcome.startswith("available:"):
                print(outcome)
                continue
            sha256 = outcome if len(outcome) == 64 else digest(path, "sha256")
            record = {
                "name": name,
                "role": spec["role"],
                "record": spec["record"],
                "url": spec["url"],
                "path": str(path),
                "bytes": path.stat().st_size,
                "upstream_md5": spec["md5"],
                "sha256": sha256,
                "checked_at_utc": dt.datetime.now(dt.timezone.utc).isoformat(),
            }
            (manifest_dir / f"{name}.json").write_text(json.dumps(record, indent=2, ensure_ascii=False), encoding="utf-8")
            label = "verified existing" if outcome.startswith(("verified:", "present ")) else "downloaded and verified"
            print(f"{label}: {path} (SHA256 {sha256})", flush=True)
            if args.extract and name.startswith("beeline-"):
                extract_zip(path, root)
        except Exception as exc:
            print(f"ERROR [{name}]: {exc}", file=sys.stderr)
            return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
