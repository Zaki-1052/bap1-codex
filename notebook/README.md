# BAP1 research notebook

[Browse all collections](Catalog/Source%20Index.md) · [Trace a file to its original](Catalog/Inventory.tsv)

## Reading the findings

Start with [Synthesis](Sources/04%20-%20Findings%20and%20Synthesis/Synthesis.md) for the Phase 2 results and [Fable Final](Sources/04%20-%20Findings%20and%20Synthesis/Fable%20Final.md) for an independent interpretation. The [correction register](Sources/04%20-%20Findings%20and%20Synthesis/Final%20Correction%20Register.md) and [Opus audit summary](Sources/04%20-%20Findings%20and%20Synthesis/Opus%20Closing%20Audit%20Summary.md) explain which earlier claims changed. For Hi-C, check [which analyses the lab replaced](Sources/06%20-%20Reviews/Synthesis%20Contacts/Review%20-%20Synthesis%20Contacts%20-%20Versions.md) before using an older figure review.

## Choosing NotebookLM sources

To recreate the notebook, select all 267 files in **research/NotebookLM Final**, beside this vault. The upload combines related notes, includes the detailed Opus audit and uses a plain-text replacement for the second Contacts collection.

The seven **Sources** folders keep the same material organized for reading as 410 Markdown files and the grant PDF.

| Folders | Files | What they cover |
| --- | ---: | --- |
| 01 through 04 | 37 | Questions, lab context, manuscripts, literature, methods and main findings |
| 05 | 200 | Individual investigations grouped by topic |
| 06 | 91 | Reviews, alternative explanations and checks |
| 07 | 83 | Detailed Opus audits and verification reports |

The main audit summary is in 04. Use 07 for the evidence behind individual corrections. The source material includes private lab documents and communications.

## Reading the history in Obsidian

Open this folder as a vault and use the [source index](Catalog/Source%20Index.md). The [process notes](Catalog/History%20-%2001%20-%20Process%20and%20Planning.md) include the workspace instructions and research assignments. [Research memory](Catalog/History%20-%2003%20-%20Research%20Memory.md) includes all nine parts of the hypotheses record. The [Polycomb questions](Catalog/History%20-%2005%20-%20Investigations.md#Polycomb/Study%20-%20Polycomb%20-%20Questions) span eight parts. These records include provisional results and abandoned explanations.

Figures and rendered reports have their own collections. The original links inside documents still refer to the old folder layout. Use the catalog to find a copy, or open the original in the repository to follow its links.

## Checking a copy

The inventory lists paths from the repository root, SHA-256 hashes, the retained original for identical copies, and the destination relative to this folder. Each part has its own row with inclusive line numbers. The word count refers to the entire original and repeats across parts. Selected plain text files have Markdown filenames. Their bytes are unchanged.

Inventory paths beginning with `delete/` record exclusions from the original collection. Those spare copies are no longer part of the vault. The [packaging map](Catalog/Packaging/contents.tsv) records the original 01–06 groups. The final upload replaces `Review - Audit Contacts - Collection 02.md` with `Hi-C Contacts - Loop Lineage, Panels and Verification.txt`.

From the repository root, `python3 research/notebook/Catalog/collect.py --verify` checks the inventory and retained documents against the original files. Run `python3 -B research/notebook/Catalog/Packaging/final_upload.py` to verify the 267 upload files against the vault. Add `--write` only to rebuild a missing final folder. Neither check needs the cleanup folder.
