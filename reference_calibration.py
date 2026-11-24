"""Shared file handling and pinned serial OPALX invocation for independent references."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys

IMAGE = "opalx@sha256:1aebe286fc6699e9707caf0361c174189e03ce9cde800f6ef15d84fc16d80be0"


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load(path):
    return json.loads(path.read_text())


def save(path, value):
    with path.open("x") as stream:
        json.dump(value, stream, indent=2, allow_nan=False)
        stream.write("\n")


def verify_sources(root):
    for name, entry in load(root / "sources.json")["files"].items():
        if digest(root / name) != entry["sha256"]:
            raise ValueError(f"Changed reference file: {name}")


def change(text, old, new):
    if text.count(old) != 1:
        raise ValueError(f"Expected exactly one occurrence of {old!r}")
    return text.replace(old, new)


def run_case(directory):
    work = directory / "execution"
    work.mkdir()
    (work / "case.in").write_bytes((directory / "case.in").read_bytes())
    command = ["docker", "run", "--rm", "--pull=never", "--network=none",
               "--user", f"{os.getuid()}:{os.getgid()}", "-e", "HOME=/tmp",
               "-e", "OMP_NUM_THREADS=1", "-e", "OMP_DYNAMIC=false",
               "-v", f"{work.resolve()}:/work", "-w", "/work",
               "--entrypoint", "/usr/local/bin/opalx", IMAGE, "--info", "1", "--input", "case.in"]
    save(work / "command.json", command)
    with (work / "run.log").open("x") as log:
        status = subprocess.run(command, stdout=log, stderr=subprocess.STDOUT).returncode
    save(work / "exit.json", status)
    if status:
        raise RuntimeError(f"OPALX exited {status}. See {work / 'run.log'}")


def campaign(root, cases, analyze, scorer_files=()):
    parser = argparse.ArgumentParser(description="Prepare OPALX decks, execute them, or analyze a complete batch.")
    parser.add_argument("action", choices=("prepare", "run", "analyze"))
    parser.add_argument("batch", type=Path)
    parser.add_argument("--case", help="Run one prepared case")
    args = parser.parse_args()
    if args.case and args.action != "run":
        parser.error("--case applies to run only")
    verify_sources(root)
    planned = cases()
    manifest = {"study": root.parent.name, "image": IMAGE, "sources_sha256": digest(root / "sources.json"),
                "scripts_sha256": {p.name: digest(p) for p in
                                   (root / "calibrate.py", root / "analytic.py", Path(__file__))},
                "scorer_sha256": {p.name: digest(p) for p in scorer_files},
                "inputs_sha256": {key: hashlib.sha256(deck.encode()).hexdigest() for key, deck in planned.items()}}
    batch = args.batch.resolve()
    if args.action == "prepare":
        batch.mkdir(parents=True, exist_ok=False)
        save(batch / "batch.json", manifest)
        for key, deck in planned.items():
            directory = batch / key
            directory.mkdir()
            (directory / "case.in").write_bytes(deck.encode())
        print(f"Prepared {len(planned)} cases in {batch}")
        return
    if load(batch / "batch.json") != manifest:
        parser.error("The prepared batch and current reference or scripts differ")
    if args.case and args.case not in planned:
        parser.error("Unknown case")
    for key, checksum in manifest["inputs_sha256"].items():
        work = batch / key / "execution"
        if digest(batch / key / "case.in") != checksum:
            parser.error(f"Prepared input changed: {key}")
        if args.case and key != args.case:
            continue
        if args.action == "run" and not work.exists():
            run_case(batch / key)
        if not (work / "exit.json").is_file() or load(work / "exit.json") != 0:
            parser.error(f"{key} has no successful execution. Inspect it before preparing a new batch.")
        if digest(work / "case.in") != checksum:
            parser.error(f"Executed input changed: {key}")
    if args.action == "analyze":
        report = analyze(batch)
        save(batch / "report.json", report)
        print(batch / "report.json")
        if not report["passed"]:
            sys.exit(1)
