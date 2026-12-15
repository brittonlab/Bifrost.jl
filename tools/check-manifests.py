"""Check the tracked Julia manifests against the workspace and publication projects."""

import os
import subprocess
import sys
from pathlib import Path

files = subprocess.check_output(["git", "ls-files", "-z"]).split(b"\0")
paths = {Path(os.fsdecode(item)) for item in files if item}
expected = {Path("Manifest.toml")}
expected.update(
    path.with_name("Manifest.toml")
    for path in paths
    if path.match("publications/*/Project.toml") and len(path.parts) == 3
)
actual = {
    path for path in paths
    if path.name in {"Manifest.toml", "JuliaManifest.toml"}
    or path.match("Manifest-v*.toml") or path.match("JuliaManifest-v*.toml")
}
for path in sorted(expected - actual):
    print(f"Missing tracked manifest: {path}", file=sys.stderr)
for path in sorted(actual - expected):
    print(f"Unexpected tracked manifest: {path}", file=sys.stderr)
sys.exit(actual != expected)
