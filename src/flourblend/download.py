"""Download the raw sources and record where each file came from.

Run:  python -m flourblend.download

For every file we store the URL, the version label, the UTC download time,
the size and a SHA-256 checksum in data/raw/SOURCES.json. The checksum is the
fingerprint of the exact bytes: if FAO or USDA ever replace a file, the
fingerprint changes and `verify_raw` fails instead of silently giving new numbers.
"""
import datetime as dt
import hashlib
import json
import urllib.request

from .config import MANIFEST, RAW, SOURCES


def sha256_of(path):
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def _fetch(url):
    request = urllib.request.Request(url, headers={"User-Agent": "flourblend research data download"})
    with urllib.request.urlopen(request, timeout=180) as response:
        return response.read(), response.headers.get("Last-Modified")


def download_all(force=False):
    """Download every source that is not already on disk. Returns the manifest.

    A source already in SOURCES.json is a promise about its exact bytes. On a fresh
    clone (manifest present, files absent) the file is fetched again and must match
    the recorded checksum, or the download stops: if FAO or USDA has replaced the
    file, the results would change, and that has to be a visible decision, not a
    silent one. Only force=True (or a source not yet in the manifest) records a new
    download.
    """
    RAW.mkdir(parents=True, exist_ok=True)
    manifest = json.loads(MANIFEST.read_text()) if MANIFEST.exists() else {}
    for key, source in SOURCES.items():
        path = RAW / source["file"]
        recorded = manifest.get(key) if not force else None
        if recorded and path.exists():
            continue  # keep the original download date
        data, last_modified = _fetch(source["url"])
        # xlsx and zip files both start with "PK"; a PDF starts with "%PDF".
        # An error page saved under the right name would pass a naive check.
        expected = b"%PDF" if source["file"].lower().endswith(".pdf") else b"PK"
        if not data.startswith(expected):
            raise RuntimeError(f"{source['url']} did not return the expected file type")
        digest = hashlib.sha256(data).hexdigest()
        if recorded:
            if digest != recorded["sha256"]:
                raise RuntimeError(
                    f"{source['url']} now differs from the file recorded on {recorded['downloaded_utc']} "
                    f"(sha256 {digest[:12]}... instead of {recorded['sha256'][:12]}...). The source was replaced. "
                    "Run python -m flourblend.download --force only if you mean to rebuild on the new file.")
            path.write_bytes(data)
            continue  # same bytes as recorded: keep the original entry and date
        path.write_bytes(data)
        manifest[key] = {
            "title": source["title"],
            "version": source["version"],
            "url": source["url"],
            "file": source["file"],
            "bytes": len(data),
            "sha256": digest,
            "downloaded_utc": dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds"),
            "server_last_modified": last_modified,
        }
    MANIFEST.write_text(json.dumps(manifest, indent=2) + "\n")
    return manifest


def verify_raw():
    """Stop if any raw file is missing or differs from the recorded checksum."""
    if not MANIFEST.exists():
        raise FileNotFoundError("No data/raw/SOURCES.json. Run: python -m flourblend.download")
    manifest = json.loads(MANIFEST.read_text())
    for key, source in SOURCES.items():
        path = RAW / source["file"]
        if not path.exists():
            raise FileNotFoundError(f"Missing raw file {path.name}. Run: python -m flourblend.download")
        if sha256_of(path) != manifest[key]["sha256"]:
            raise RuntimeError(f"{path.name} does not match the checksum in SOURCES.json")
    return manifest


if __name__ == "__main__":
    import sys

    for key, entry in download_all(force="--force" in sys.argv).items():
        print(f"{key}: {entry['file']}  {entry['bytes']:,} bytes  downloaded {entry['downloaded_utc']}")
