"""A fresh clone must get the same bytes as the published results, or stop."""
import hashlib
import json

import pytest

from flourblend import download as dl


@pytest.fixture
def sandbox(tmp_path, monkeypatch):
    raw = tmp_path / "raw"
    raw.mkdir()
    manifest = raw / "SOURCES.json"
    sources = {"demo": {"title": "demo table", "version": "v1", "url": "https://example.org/demo.xlsx",
                        "file": "demo.xlsx"}}
    content = b"PK original bytes"
    manifest.write_text(json.dumps({"demo": {
        **sources["demo"], "bytes": len(content), "sha256": hashlib.sha256(content).hexdigest(),
        "downloaded_utc": "2026-12-16T14:50:13+00:00", "server_last_modified": None}}))
    monkeypatch.setattr(dl, "RAW", raw)
    monkeypatch.setattr(dl, "MANIFEST", manifest)
    monkeypatch.setattr(dl, "SOURCES", sources)
    monkeypatch.setattr(dl, "WAIT_S", 0)
    return raw, manifest, content


def test_fresh_clone_gets_the_recorded_file_and_keeps_its_date(sandbox, monkeypatch):
    raw, manifest, content = sandbox
    before = json.loads(manifest.read_text())
    monkeypatch.setattr(dl, "_fetch", lambda url: (content, "today"))
    dl.download_all()
    assert (raw / "demo.xlsx").read_bytes() == content
    assert json.loads(manifest.read_text()) == before
    dl.verify_raw()


def test_a_replaced_source_stops_the_download(sandbox, monkeypatch):
    raw, manifest, _ = sandbox
    monkeypatch.setattr(dl, "_fetch", lambda url: (b"PK new bytes from the server", "today"))
    with pytest.raises(RuntimeError, match="or the source was replaced"):
        dl.download_all()
    assert not (raw / "demo.xlsx").exists()


def test_an_error_page_is_refused(sandbox, monkeypatch):
    monkeypatch.setattr(dl, "_fetch", lambda url: (b"<html>Not found</html>", None))
    with pytest.raises(RuntimeError, match="expected file type"):
        dl.download_all()


def test_force_records_a_new_download(sandbox, monkeypatch):
    raw, manifest, _ = sandbox
    new = b"PK new bytes from the server"
    monkeypatch.setattr(dl, "_fetch", lambda url: (new, "today"))
    dl.download_all(force=True)
    entry = json.loads(manifest.read_text())["demo"]
    assert entry["sha256"] == hashlib.sha256(new).hexdigest()
    assert entry["downloaded_utc"] != "2026-12-16T14:50:13+00:00"


def test_a_stale_copy_from_the_server_is_fetched_again(sandbox, monkeypatch):
    """USDA's server once answered with an incomplete zip and the right file on the next request."""
    raw, manifest, content = sandbox
    answers = iter([(b"PK stale incomplete copy", "old date"), (content, "today")])
    monkeypatch.setattr(dl, "_fetch", lambda url: next(answers))
    dl.download_all()
    assert (raw / "demo.xlsx").read_bytes() == content


def test_a_replaced_source_is_tried_attempts_times(sandbox, monkeypatch):
    calls = []
    monkeypatch.setattr(dl, "_fetch", lambda url: calls.append(url) or (b"PK new bytes", "today"))
    with pytest.raises(RuntimeError):
        dl.download_all()
    assert len(calls) == dl.ATTEMPTS
