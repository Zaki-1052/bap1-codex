# setup/verification/test-fork.bash
# Use the existing EC2 preflight thread and a single interactive terminal.
root=/data2/codex
verify=$root/setup/verification
python=$root/work/environments/astra/bin/python
log=$root/work/preflight/shared-permissions.txt
parent=01a2868b-04fa-7e61-8743-889bcfc7134a

"$python" -E -s -B "$verify/install_preflight.py" 2>&1 | tee -a "$log"
install_status=("${PIPESTATUS[@]}")
printf 'Installer exit: %s   tee exit: %s\n' "${install_status[@]}"
if (( install_status[0] != 0 || install_status[1] != 0 )); then
  echo 'Installation or logging failed. No Codex launch.'
  exit 1
fi

echo 'Ordinary Codex. Check /status for Workspace, then exit without a prompt.'
codex --strict-config --cd "$root"
ordinary_status=$?
printf 'Ordinary Codex exit: %s\n' "$ordinary_status" | tee -a "$log"

echo 'Direct fork. Copy the reply, check /status for astra-research (never), then exit.'
start=$(date +%s)
codex --strict-config --profile astra-preflight --cd "$root" fork "$parent" \
  'Preflight only. Use no tools or conversation lookup. Report the latest ASTRA_CONTEXT mode, source, session ID and START, MIDDLE and END markers. Quote the latest Preflight update in the supplied CONTINUATION.md exactly. If absent, say so. Stop without performing the task.'
fork_status=$?
printf 'Direct fork exit: %s\n' "$fork_status" | tee -a "$log"
"$python" -I -B "$verify/check_setup.py" fork --since "$start" --parent "$parent" 2>&1 | tee -a "$log"
audit_status=("${PIPESTATUS[@]}")
printf 'Audit exit: %s   tee exit: %s\n' "${audit_status[@]}"
if (( ordinary_status || fork_status || audit_status[0] || audit_status[1] )); then
  exit 1
fi
