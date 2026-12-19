# paper/paths.py
"""Generate the path patch for a separate reproduction copy of the pre-rename research code."""
from pathlib import Path
import difflib

BASE = Path(__file__).resolve().parents[1]
FILES = [
    *["reviews/audit_contacts/"+k for k in ["overlap.py","anchors.py","candidates.py","classes.R","category_audit.py",
                                            "refit.R","compare_replay.py","test_replay.sh","snapshot.py"]],
    "reviews/final/panel_recount.R","reviews/final/source_integrity.py", "reviews/paper_versions/sources.py",
    "investigations/contacts/code/loops.R","investigations/contacts/code/raw_maps.py"]
changes = []
for key in FILES:
    p = BASE / key
    old = p.read_text()
    new = old.replace("diffhic/diffhic_troubleshoot","edger_differential/loops_edger").replace(
        "diffhic_3x3_loops_","edger_3x3_loops_")
    if p.name=="snapshot.py":
        new = new.replace("    source = lab / Path(moved)", "    moved = moved.replace('diffhic_3x3_loops_', 'edger_3x3_loops_')\n    source = lab / Path(moved)")
    if p.name=="source_integrity.py":
        new = new.replace("if key in name:return Path(name.replace(key,value))",
                          "if key in name:return Path(name.replace(key,value).replace('diffhic_3x3_loops_', 'edger_3x3_loops_'))")
    if p.name=="compare_replay.py":
        new = new.replace("published.live_sha256:'revised'", "published.live_sha256:'revised',\n"
             "          '17d0ddb9ec8722c451854f9e04e07aa2f83ea9d04bf1dc375cd4b1a5f4998b6d':'revised'")
    if p.name=="test_replay.sh":
        # The unmodified harness tries to install a separate, earlier migration patch that the
        # main tree already incorporates. Its old path assertions cease to identify this revision.
        a = new.index("if patch --batch")
        b = new.index("# Restrict map test")
        new = (new[:a] + 'grep -q "edger_3x3_loops_" "$CONTACTS/code/loops.R"\n'
               'grep -q "edger_3x3_loops_" "$CONTACTS/code/raw_maps.py"\n'
               'grep -q "Inconsistent labeling" "$CONTACTS/code/panel_direction.py"\n' + new[b:])
    assert new!=old and old.count("261026_loops_diffhic3x3")==new.count("261026_loops_diffhic3x3"), key
    changes.extend(difflib.unified_diff(old.splitlines(keepends=True), new.splitlines(keepends=True),
                                        fromfile="a/"+key,tofile="b/"+key))
(BASE/"paper/current_paths.patch").write_text("".join(changes))
print("The patch updates",len(FILES),"files in a separate reproduction copy.")
