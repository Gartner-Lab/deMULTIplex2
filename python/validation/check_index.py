"""Verify the published files, then install the matching wheel in a clean environment."""

import argparse
import hashlib
import json
import subprocess
import tempfile
import time
import tomllib
import urllib.error
import urllib.request
import venv
from pathlib import Path

EXAMPLE = """
from importlib.metadata import version
import sys
import demultiplex2 as dm

assert version("demultiplex2") == sys.argv[1]
result = dm.demultiplex(dm.load_example())
counts = result.assignments["droplet_type"].value_counts().to_dict()
assert counts == {"singlet": 12591, "multiplet": 2471, "negative": 51}, counts
print(sys.argv[1], counts)
"""


def verify_files(host, version, dist):
    wheel = f"demultiplex2-{version}-py3-none-any.whl"
    sdist = f"demultiplex2-{version}.tar.gz"
    expected = {
        name: hashlib.sha256((dist / name).read_bytes()).hexdigest() for name in (wheel, sdist)
    }
    url = f"https://{host}/pypi/demultiplex2/{version}/json"
    for attempt in range(20):
        try:
            with urllib.request.urlopen(url, timeout=20) as response:
                files = json.load(response)["urls"]
        except urllib.error.HTTPError as error:
            if error.code != 404:
                raise
            files = []
        published = {item["filename"]: item["digests"]["sha256"] for item in files}
        if any(expected.get(name) != digest for name, digest in published.items()):
            raise ValueError(f"Unexpected file or digest on {host}")
        if published == expected:
            print(f"Verified both distributions on {host}", flush=True)
            return expected[wheel]
        if attempt < 19:
            time.sleep(6)
    raise TimeoutError(f"Both distributions were not visible at {url}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("host", choices=["test.pypi.org", "pypi.org"])
    parser.add_argument("dist", type=Path)
    args = parser.parse_args()
    metadata = Path(__file__).resolve().parents[1] / "pyproject.toml"
    project = tomllib.loads(metadata.read_text(encoding="utf-8"))["project"]
    version = project["version"]
    digest = verify_files(args.host, version, args.dist)
    with tempfile.TemporaryDirectory() as directory:
        root = Path(directory)
        venv.create(root, with_pip=True)
        python = str(root / "bin/python")
        pip = [python, "-Im", "pip", "--isolated"]
        # Keep dependency resolution on PyPI even when verifying TestPyPI.
        subprocess.run([*pip, "install", *project["dependencies"]], check=True)
        req = root / "wheel.txt"
        req.write_text(f"demultiplex2=={version} --hash=sha256:{digest}\n", encoding="utf-8")
        subprocess.run(
            [
                *pip,
                "install",
                "--index-url",
                f"https://{args.host}/simple/",
                "--no-deps",
                "--no-cache-dir",
                "--require-hashes",
                "--only-binary=:all:",
                "-r",
                str(req),
            ],
            check=True,
        )
        subprocess.run([*pip, "check"], check=True)
        subprocess.run([python, "-I", "-c", EXAMPLE, version], check=True)


if __name__ == "__main__":
    main()
