"""Verify published releases and stage files for offline scanning. Never run them."""
import csv
import hashlib
from pathlib import Path
import re
import stat
import subprocess
import sys
import zipfile


def git(*args):
    return subprocess.check_output(["git", *args])


def require(ok, label):
    if not ok:
        raise ValueError(label)


def sha(data):
    return hashlib.sha256(data).hexdigest()


def verify(row, destination):
    version, commit = row["version"], row["commit"]
    require(re.fullmatch(r"\d+\.\d+\.\d+", version), "Invalid version")
    require(re.fullmatch("[0-9a-f]{40}", commit), "Invalid commit")
    file = Path("dist") / f"Mars-Win64-v{version}.zip"
    require(not file.is_symlink() and file.stat().st_size <= 64 << 20, str(file))
    require(sha(file.read_bytes()) == row["zip_sha256"], f"ZIP mismatch {file}")
    checksum = file.with_suffix(".zip.sha256")
    if version in ("0.5.0", "0.6.0", "0.7.0") or checksum.exists():
        require(checksum.read_text().split() == [row["zip_sha256"], file.name], str(checksum))
    sources = set(git("ls-tree", "-r", "--name-only", commit, "--",
                      "src", "tests", "ci", "README.txt").decode().splitlines())
    expected = sources | {"Mars.exe"}
    if version in ("0.2.0", "0.3.0", "0.4.0", "0.5.0", "0.6.0"):
        expected.add("Mars.bundle")
    root = destination / version
    root.mkdir()
    with zipfile.ZipFile(file) as archive:
        entries = archive.infolist()
        require(sum(x.file_size for x in entries) <= 128 << 20, "Oversized ZIP")
        require(len({x.filename.casefold() for x in entries}) == len(entries), "Duplicate paths")
        for entry in entries:
            name = entry.filename
            require(re.fullmatch(r"[\w./-]+", name, re.ASCII) and
                    all(p and not p.endswith(".") for p in name.rstrip("/").split("/")) and
                    not stat.S_ISLNK(entry.external_attr >> 16) and not entry.flag_bits & 1,
                    "Unexpected ZIP entry")
            if entry.is_dir():
                require(any(s.startswith(name) for s in sources), name)
                continue
            require(name in expected, f"Unexpected {name}")
            expected.remove(name)
            data = archive.read(entry)
            if name == "Mars.exe":
                require(sha(data) == row["exe_sha256"], f"EXE mismatch {version}")
            elif name in sources:
                original = git("show", f"{commit}:{name}")
                if name.endswith(".bin"):
                    require(data == original, name)
                else:
                    require(data.replace(b"\r\n", b"\n") == original.replace(b"\r\n", b"\n"), name)
            path = root / name
            path.parent.mkdir(parents=True, exist_ok=True)
            with path.open("xb") as target:
                target.write(data)
        require(not expected, f"Missing {expected}")
    bundle = root / "Mars.bundle"
    if bundle.exists():
        git("bundle", "verify", str(bundle))
        print(git("bundle", "list-heads", str(bundle), "HEAD").decode().strip())
    print(version, "ZIP", row["zip_sha256"], "EXE", row["exe_sha256"], "sources", len(sources))
    return file


def main():
    destination = Path(sys.argv[1])
    destination.mkdir(parents=True, exist_ok=False)
    with open("security/releases.tsv", newline="", encoding="utf-8") as file:
        releases = list(csv.DictReader(file, delimiter="\t"))
    require({f"0.{i}.0" for i in range(1, 8)} <= {r["version"] for r in releases},
            "Incomplete release history")
    checked = {verify(row, destination) for row in releases}
    require(checked == set(Path("dist").glob("*.zip")), "Unlisted/missing ZIP")


if __name__ == "__main__":
    main()
