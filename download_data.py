"""Download and verify the five input files listed in data/manifest.csv."""
from pathlib import Path
import csv
import hashlib
import shutil
import urllib.request


def verify(path, entry):
    if path.stat().st_size != int(entry["bytes"]):
        raise ValueError(f"Size mismatch: {path.name}")
    with path.open("rb") as stream:
        actual = hashlib.file_digest(stream, "sha256").hexdigest()
    if actual != entry["sha256"]:
        raise ValueError(f"SHA256 mismatch: {path.name}")


def main():
    data_dir = Path(__file__).resolve().parent / "data"
    with (data_dir / "manifest.csv").open(newline="", encoding="utf-8") as stream:
        entries = list(csv.DictReader(stream))
    for entry in entries:
        path = data_dir / entry["filename"]
        if not path.exists():
            partial = path.with_name(path.name + ".part")
            request = urllib.request.Request(
                entry["url"], headers={"Accept": "application/vnd.github.raw+json",
                                       "User-Agent": "scatac-pbmc"})
            print(f"Downloading {path.name}", flush=True)
            with urllib.request.urlopen(request, timeout=120) as response:
                with partial.open("wb") as output:
                    shutil.copyfileobj(response, output, length=1024 * 1024)
            verify(partial, entry)
            partial.replace(path)
        verify(path, entry)
        print(f"Verified {path.name}", flush=True)


if __name__ == "__main__":
    main()
