# astra-bap1/setup/prepare_vault.py
"""Copy the preparation archive and seed the Mac discussion vault without touching research/."""
import argparse
from pathlib import Path
import shutil

SOURCE = Path(__file__).resolve().parents[1]
TEMPLATES = SOURCE / "setup/vault"
ARCHIVED = {"AGENTS.md": "AGENTS.source.md", "CLAUDE.md": "CLAUDE.source.md"}
LOCAL = {
    "codex-instructions.md": "AGENTS.md",
    "claude-instructions.md": "CLAUDE.md",
    "start.md": "START.md",
    "discussion-index.md": "discussion/README.md",
}


def copy_reference(src, dst):
    """Keep source filenames and links consistent in the vault's reference copy."""
    src = Path(src)
    dst = Path(dst)
    if src.name in ARCHIVED:
        dst = dst.with_name(ARCHIVED[src.name])
    if dst.exists() or dst.is_symlink():
        return
    relative = src.relative_to(SOURCE).as_posix()
    if relative not in ("PROCESS.md", "PHASE_2.md", "setup/README.md"):
        shutil.copy2(src, dst)
        return
    text = src.read_text(encoding="utf-8")
    if relative == "PROCESS.md":
        text = text.replace("](../../codex-research/research/", "](../research/")
    if relative == "PHASE_2.md":
        text = text.replace("](research/", "](../research/")
    for name, archived in ARCHIVED.items():
        prefix = "../" if relative == "setup/README.md" else ""
        text = text.replace(f"]({prefix}{name})", f"]({prefix}{archived})")
    with dst.open("x", encoding="utf-8") as out:
        out.write(text)


def prepare(vault):
    vault = vault.expanduser().resolve()
    if SOURCE == vault or SOURCE in vault.parents or vault in SOURCE.parents:
        raise ValueError("Use a vault separate from the preparation project")
    archive = vault / "astra-bap1"
    for folder in (archive, vault / "discussion"):
        if folder.is_symlink():
            raise ValueError(f"Expected a local directory: {folder}")
    shutil.copytree(SOURCE, archive, dirs_exist_ok=True, copy_function=copy_reference,
                    ignore=shutil.ignore_patterns(".DS_Store", ".git", ".obsidian", "__pycache__",
                                                  "venv", "AGENTS.override.md", "CLAUDE.local.md"))
    print("Copied missing reference files to", archive)
    (vault / "discussion").mkdir(exist_ok=True)
    for name, target in LOCAL.items():
        dst = vault / target
        if dst.exists() or dst.is_symlink():
            print("Kept existing", dst)
            continue
        shutil.copy2(TEMPLATES / name, dst)
        print("Created", dst)
    print("Open the vault at", vault)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--vault", required=True, type=Path)
    prepare(parser.parse_args().vault)
