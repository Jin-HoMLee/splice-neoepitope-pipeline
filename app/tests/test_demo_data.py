import json
import subprocess
from pathlib import Path

import pytest

from app.demo_data import DEMO_MANIFEST_PATH, DEMO_PATH, DemoFixtureError, load_demo


def test_autocrlf_checkout_preserves_exact_demo_bytes(tmp_path, monkeypatch):
    """Windows checkout must not turn a valid export into a checksum mismatch."""
    root = Path(__file__).resolve().parents[2]
    fixture = DEMO_PATH.relative_to(root)
    subprocess.run(
        ["git", "-c", "core.autocrlf=true", "checkout-index",
         f"--prefix={tmp_path.as_posix()}/", "--", fixture.as_posix()],
        cwd=root,
        check=True,
    )
    path = tmp_path / fixture
    # Only the bundled path gets the manifest check, not arbitrary JSON inputs.
    monkeypatch.setattr("app.demo_data.DEMO_PATH", path)
    manifest = json.loads(DEMO_MANIFEST_PATH.read_bytes())
    assert load_demo(path)["verified_sha256"] == manifest["files"][path.name]

    path.write_bytes(path.read_bytes().replace(b"\n", b"\r\n"))
    with pytest.raises(DemoFixtureError, match="checksum mismatch"):
        load_demo(path)


def test_bundled_demo_is_explicitly_synthetic_and_offline():
    demo = load_demo()
    metadata = demo["metadata"]
    assert metadata["demo_fixture"] is True
    assert metadata["synthetic"] is True
    assert metadata["network_required"] is False
    assert metadata["clinical_use"] is False
    assert "not a MHCflurry prediction" in metadata["prediction_status"]
    assert demo["funnel"][0]["count"] == 124


def test_unsafe_demo_metadata_is_rejected(tmp_path: Path):
    payload = json.loads(DEMO_PATH.read_text())
    payload["metadata"]["synthetic"] = False
    path = tmp_path / "demo.json"
    path.write_text(json.dumps(payload))
    with pytest.raises(DemoFixtureError, match="synthetic"):
        load_demo(path)
