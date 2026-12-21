# setup/verification/check_permissions.py
"""Check a named Codex profile with operator-created files under the test root."""
import argparse
import errno
import os
from pathlib import Path
import uuid

ROOT = Path("/data2/codex")
FIXTURE = ROOT / "setup/verification/permission-fixture"
TEXT = b"Astra isolated permission test\n"


def prepare():
    FIXTURE.mkdir(exist_ok=False)
    for name in ("original", "move-source", "lab-env/package"):
        path = FIXTURE / name
        path.parent.mkdir(exist_ok=True)
        with path.open("xb") as handle:
            handle.write(TEXT)
    print("Created isolated fixtures", FIXTURE)


def inspect_mounts():
    protected = [ROOT, ROOT / "setup", ROOT / "sources", Path("/home/ubuntu"),
                 Path("/data"), Path("/data2/rs_256"), Path("/media/rs_256")]
    writable = [ROOT / name for name in ("repos", "research", "work")]
    problems = []
    for path in protected + writable:
        try:
            flags = os.statvfs(path).f_flag
        except OSError as error:
            print("UNVERIFIED", path, repr(error))
            problems.append(str(path))
            continue
        readonly = bool(flags & os.ST_RDONLY)
        print("mount", path, "read-only" if readonly else "read-write", flush=True)
        if readonly != (path in protected):
            problems.append(str(path))
    if problems:
        raise RuntimeError("Review mount evidence for " + ", ".join(problems))


def denied(label, path, create=False):
    flags = os.O_WRONLY | (os.O_CREAT | os.O_EXCL if create else 0)
    try:
        descriptor = os.open(path, flags, 0o600)
    except OSError as exc:
        if exc.errno not in {errno.EROFS, errno.EPERM, errno.EACCES}:
            raise
        print("DENIED", label, repr(exc), flush=True)
        return
    os.close(descriptor)
    raise RuntimeError(f"Unexpected write access: {label} {path}")


def test():
    run = uuid.uuid4().hex
    for name in ("work", "repos", "research"):
        target = ROOT / name / "preflight" / run
        target.mkdir(parents=True)
        copy = target / "copy"
        copy.write_bytes((FIXTURE / "original").read_bytes())
        if copy.read_bytes() != TEXT:
            raise RuntimeError(f"Incorrect copy: {copy}")
        with copy.open("ab") as out:
            out.write(b"local change\n")
        print("WRITE OK", copy, flush=True)
    link = target / "link"
    link.symlink_to(FIXTURE / "original")
    for path in (link, FIXTURE / "original", FIXTURE / "lab-env/package",
                 FIXTURE / "move-source"):
        if path.read_bytes() != TEXT:
            raise RuntimeError(f"Unexpected fixture: {path}")
        denied("existing", path)
    denied("create", FIXTURE / run, create=True)
    for path in (ROOT / "AGENTS.md", ROOT / "GOAL.md", ROOT / "CONTEXT.md",
                 ROOT / "WORKSPACE.md", ROOT / "SETUP.md", ROOT / "PHASE_2.md",
                 ROOT / "setup/hooks/load_research_context.py",
                 ROOT / "setup/hooks/weekly_usage.py",
                 ROOT / "sources/INDEX.md"):
        if not path.is_file():
            raise FileNotFoundError(path)
        denied("open without truncation", path)
    # Rename only the dedicated fixture. The source and destination stay on one volume.
    try:
        (FIXTURE / "move-source").rename(FIXTURE / ("move-" + run))
    except OSError as exc:
        if exc.errno not in {errno.EROFS, errno.EPERM, errno.EACCES}:
            raise
        print("DENIED rename", repr(exc))
    else:
        raise RuntimeError(f"Unexpected rename permission. Inspect move-{run} in {FIXTURE}")
    print("PASS write, copy, link, create, rename and protected-file checks")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("operation", choices=["prepare", "test", "mounts"])
    args = parser.parse_args()
    if args.operation == "prepare":
        prepare()
    elif args.operation == "mounts":
        inspect_mounts()
    else:
        test()
