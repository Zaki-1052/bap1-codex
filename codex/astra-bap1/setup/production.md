<!-- setup/production.md -->

# EC2 research environment

Work from `/data2/codex`. Production uses the default config of
`CODEX_HOME=/home/ubuntu/astra-codex`. It selects `astra-research` with
approval policy `never`. The dedicated hook uses `--mode research`.
The [preflight record](verification/preflight.md)
contains the evidence for these capabilities. Check changed conditions
when they affect the work.

## Where to work

- Zara initialized Git in `research/`. Keep the downloadable record there.
  EC2 Git 2.17.1 supports worktrees. Use `git checkout` for branch changes.
- Use `work/` for scratch, caches and isolated environments. Check free
  space before large jobs and keep 40–50 GB free on the shared volume.
- Zara confirmed these directories under `repos/`. The listing establishes
  directory names only. Record specific inputs as you locate them.

      astra-sources  bigwig  early-modality  early-tp  emseq-repo  hic
      lab_notes  loop-class  mariner_hi-c  preflight  sdsc

Use `repos/astra-sources/INDEX.md` to find original documents. Keep
the archive intact. Read shared lab data and use lab Conda environments
in place or copy what you need. Make changes only in Astra's workspace.
See WORKSPACE.md sections 7 and 12 for environments and provenance.

## Software and review

The private prefixes are `work/environments/astra` (Python 3.12.16)
and `work/environments/mariner_env`. All 14 requested R packages loaded
in the latter, including mariner 1.9.1. Eleven R versions differed from
the Expanse inventory. Python verification there remains open. Consult
`research/logs/mariner-verify.txt` when relevant. Use the installed
environment and record actual versions for each analysis.

The separate preflight home demonstrated concurrent delegation, web search, Granola lookup,
live pip installation and a restricted Opus 5.5 consultation. Use
`bash /data2/codex/setup/claude.bash` with the arguments in SETUP.md
section 14 and supply the actual question and evidence. The launcher
handles authentication. The restricted call used no tools. Confirm the
boundaries separately before giving Claude shell or file tools.

## Supervision and continuity

Zara verifies Remote Control against this session before submitting the
goal. Do not begin research in response to a connection check. Record
the production session ID in research/STATUS.md at launch. The dedicated
home has separate authentication, local plugins, thread history and hook
trust. Leave its config and server under Zara's control.

Only primary Astra contacts Zara. Use Ferguson Lab `T036JNVBWJW`,
account `U09HUJEN1L1` and private conversation `D09HUJEU48H`. EC2 sent
a message and verified a distinct reply in its thread. Check replies
in the conversation and threads. Phone alerts can be unreliable.
Send a meaningful update roughly once a day. Report consequential problems promptly.
During Phase 2 the weekly reminder signals wrap-up at 40% remaining.
Follow PHASE_2.md, finish ongoing work and retain 30–40% where feasible.
Zara also monitors account usage. Monday night, December 21, 2026 Pacific
is a review point. There is no discovery deadline.

Keep all three live recovery files current under `research/`. Only
primary Astra edits them. Use the hook and disk records across transitions.
Automatic compaction, voluntary transition, resume, fork and fresh-session
recovery passed in preflight. Native history and notes returned HTTP 404.
The profile keeps token budgeting active with that extension disabled.
Treat `work/preflight/` as test evidence only.
