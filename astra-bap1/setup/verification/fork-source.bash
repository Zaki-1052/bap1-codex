# setup/verification/fork-source.bash
(
  base=https://raw.githubusercontent.com/openai/codex/rust-v0.178.0/codex-rs/tui/src
  for file in resume_permissions.rs resume_permissions_tests.rs
  do
    printf '\n%s\n' "$file"
    curl -fsSL "$base/$file" |
      tee "/data2/codex/work/preflight/$file" |
      grep -n -F -C 30 'Cannot verify local permission rules when forking'
    printf 'curl exit: %s   tee exit: %s   grep exit: %s\n' "${PIPESTATUS[@]}"
  done
) 2>&1 | tee -a /data2/codex/work/preflight/fork-source.txt
