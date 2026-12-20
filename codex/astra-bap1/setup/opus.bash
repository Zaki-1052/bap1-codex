# setup/opus.bash
# Run the entire Claude Code session under Astra's EC2 filesystem policy.
export CODEX_HOME=/home/ubuntu/astra-codex
root=/data2/codex

exec codex sandbox \
  --permission-profile astra-research \
  --cd "$root" \
  -- /usr/bin/env \
    CLAUDE_CONFIG_DIR="$root/work/claude" \
    CLAUDE_CODE_TMPDIR="$root/work/scratch" \
    TMPDIR="$root/work/scratch" \
    CONDA_PKGS_DIRS="$root/work/cache/conda" \
    CONDA_ENVS_PATH="$root/work/environments:/home/ubuntu/miniconda3/envs" \
    PIP_CACHE_DIR="$root/work/cache/pip" \
    XDG_CACHE_HOME="$root/work/cache" \
    PYTHONNOUSERSITE=1 \
    bash "$root/setup/claude.bash" \
      --model claude-opus-5-5 \
      --settings '{
        "statusLine": {"type":"command","command":"bash /home/ubuntu/.claude/statusline-command.sh"},
        "hooks": {
          "SessionStart": [{
            "matcher": "^(startup|resume|compact|clear|fork)$",
            "hooks": [{
              "type": "command",
              "command": "/usr/bin/python3 -I -B /data2/codex/setup/hooks/load_opus_context.py",
              "timeout": 30
            }]
          }],
          "PreCompact": [{
            "matcher": "^(manual|auto)$",
            "hooks": [{
              "type": "command",
              "command": "/usr/bin/python3 -I -B /data2/codex/setup/hooks/load_opus_context.py",
              "timeout": 30
            }]
          }]
        }
      }' \
      --permission-mode dontAsk \
      --strict-mcp-config \
      --mcp-config "$root/setup/configuration/opus.mcp.json" \
      --allowedTools Bash Read Write Edit Glob Grep Agent Workflow WebSearch WebFetch \
        mcp__slack__slack_read_channel mcp__slack__slack_read_thread \
        mcp__slack__slack_read_user_profile mcp__slack__slack_search_public_and_private \
        mcp__slack__slack_send_message
