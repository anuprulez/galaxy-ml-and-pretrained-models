"""Download fixed public releases. Run from any directory; no credentials required."""
import hashlib
import json
from pathlib import Path
import urllib.request

ROOT = Path(__file__).resolve().parent
SOURCES = {
    "GDSC2_fitted_dose_response_27Oct23.xlsx":
        "https://cog.sanger.ac.uk/cancerrxgene/GDSC_release8.5/GDSC2_fitted_dose_response_27Oct23.xlsx",
    "CCLE_expression_22Q2.csv": "https://ndownloader.figshare.com/files/34989919",
    "sample_info_22Q2.csv": "https://ndownloader.figshare.com/files/35020903",
    "DepMap_22Q2_README.txt": "https://ndownloader.figshare.com/files/34990054",
}


def sha256(path):
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def main():
    raw = ROOT / "data/raw"
    raw.mkdir(parents=True, exist_ok=True)
    manifest_path = raw / "sources.json"
    previous = json.loads(manifest_path.read_text()) if manifest_path.exists() else {}
    manifest = {}
    for name, url in SOURCES.items():
        path = raw / name
        if not path.exists():
            print(f"Downloading {name}", flush=True)
            partial = path.with_suffix(path.suffix + ".part")
            with urllib.request.urlopen(url, timeout=120) as source, partial.open("wb") as out:
                for block in iter(lambda: source.read(1024 * 1024), b""):
                    out.write(block)
            partial.replace(path)
        digest = sha256(path)
        if name in previous and previous[name]["sha256"] != digest:
            raise ValueError(f"Checksum changed for {name}; inspect the source before proceeding")
        manifest[name] = {"url": url, "bytes": path.stat().st_size, "sha256": digest}
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n")
    print(f"Sources verified: {manifest_path}")


if __name__ == "__main__":
    main()
