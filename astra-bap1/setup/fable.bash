# setup/fable.bash
# Keep the first and final reviews in separate interactive sessions.
export CODEX_HOME=/home/ubuntu/astra-codex
root=/data2/codex
prompt_file=fable-review.md
review_file=FABLE_REVIEW.md
config_dir=claude-fable

if [[ ${1-} == --final ]]; then
    prompt_file=fable-final.md
    review_file=FABLE_FINAL.md
    config_dir=claude-fable-final
    shift
fi
if [[ $# == 0 ]]; then
    prompt=$(cat "$root/setup/prompts/$prompt_file") || exit 1
    : "${prompt:?Empty Fable review prompt}"
    set -- "$prompt"
elif [[ $# != 1 || $1 != --continue ]]; then
    echo "Usage: bash $root/setup/fable.bash [--final] [--continue]" >&2
    exit 1
fi

exec codex sandbox \
  --permission-profile astra-research \
  --cd "$root" \
  -- /usr/bin/env \
    CLAUDE_CONFIG_DIR="$root/work/$config_dir" \
    CLAUDE_CODE_TMPDIR="$root/work/scratch" \
    TMPDIR="$root/work/scratch" \
    XDG_CACHE_HOME="$root/work/cache" \
    bash "$root/setup/claude.bash" "$@" \
      --model claude-fable-5-2 \
      --autocompact 1M \
      --effort max \
      --setting-sources user \
      --settings '{
        "statusLine": {"type":"command","command":"bash /home/ubuntu/.claude/statusline-command.sh"},
        "claudeMdExcludes": ["/data2/codex/CLAUDE.md","/data2/codex/AGENTS.md"],
        "autoMemoryEnabled": false,
        "permissions": {
          "allow": ["Read","WebSearch","WebFetch","Edit(//data2/codex/research/reviews/'"$review_file"')"]
        }
      }' \
      --strict-mcp-config \
      --disallowedTools 'mcp__*' \
      --permission-mode dontAsk \
      --tools "Read,Glob,Grep,WebSearch,WebFetch,Write,Edit"
