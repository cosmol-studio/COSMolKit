"""Materialize the pinned wwPDB archive for the parity runner's prepare stage."""
import gzip
import hashlib
import io
import json
from http.client import HTTPException
from pathlib import Path
import sys
import tempfile
from urllib.request import urlopen


def checksum(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def fetch(archive, pin):
    if archive.is_file() and checksum(archive) == pin["archive_sha256"]:
        return
    errors = []
    for url in pin["urls"]:
        print(f"Downloading {url}", file=sys.stderr, flush=True)
        try:
            with tempfile.TemporaryDirectory(dir=archive.parent) as work:
                path = Path(work) / archive.name
                with urlopen(url, timeout=60) as reply, path.open("wb") as out:
                    while chunk := reply.read(1024 * 1024):
                        out.write(chunk)
                        if out.tell() > pin["archive_bytes"]:
                            raise ValueError("oversized archive")
                if checksum(path) != pin["archive_sha256"]:
                    raise ValueError("archive SHA-256 mismatch")
                path.replace(archive)
                return
        except (OSError, HTTPException, ValueError) as error:
            errors.append(f"{url}: {error}")
    raise RuntimeError("CCD download failed\n" + "\n".join(errors))


def blocks(lines):
    # This frozen file uses standalone data_ headers at column one. Keep
    # the original bytes, including comments, whitespace and the header.
    block = bytearray()
    multiline = False
    for line in lines:
        if line.startswith(b";"):
            multiline = not multiline
        if not multiline and line.startswith(b"data_") and block:
            yield block
            block = bytearray()
        block.extend(line)
    if multiline:
        raise ValueError("unterminated CCD text field")
    if block:
        yield block


def convert(archive, dest):
    digest = hashlib.sha256()
    count = 0
    with gzip.open(archive) as raw, dest.open("wb") as out:
        for block in blocks(io.BufferedReader(raw)):
            digest.update(block)
            header = block[:block.index(b"\n")].rstrip()
            if not header.startswith(b"data_") or not header[5:]:
                raise ValueError("invalid CCD block header")
            name = header[5:].decode("ascii")
            row = {"id": name, "block": name, "text": block.decode("utf-8")}
            out.write(json.dumps(row, separators=(",", ":")).encode("ascii") + b"\n")
            count += 1
    return count, digest.hexdigest()


def prepare(directory, pin):
    directory.mkdir(parents=True, exist_ok=True)
    archive = directory / "components.cif.gz"
    fetch(archive, pin)
    with tempfile.TemporaryDirectory(dir=directory) as work:
        output = Path(work) / "components.jsonl"
        if convert(archive, output) != (pin["records"], pin["cif_sha256"]):
            raise ValueError("CCD source SHA-256 or block count mismatch")
        if checksum(output) != pin["jsonl_sha256"]:
            raise ValueError("CCD JSONL SHA-256 mismatch")
        output.replace(directory / output.name)


if __name__ == "__main__":
    prepare(Path(sys.argv[1]), json.load(sys.stdin))
