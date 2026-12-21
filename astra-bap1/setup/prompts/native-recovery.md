<!-- setup/prompts/native-recovery.md -->

# Native recovery test in the open preflight conversation

Paste the first block into the existing EC2 Codex session. Keep the terminal
output. The initial remaining-token count is already recorded outside EC2.

```text
This is a disposable preflight thread. Use only native context, notes and history tools. No shell, workspace files, other agents or external messages.

Before resetting, invent a unique four-word phrase. Write it to the native note astra-preflight/recovery-a7f3.txt with notes.write_file, then call notes.read_file and compare. Separately call history.search_contents for "Remaining tokens" in this thread. Check whether it finds your very first answer. Do not put that answer or its number in the note. Report the phrase, each tool outcome and exact errors with secrets removed in a progress message before resetting. Do not retry writes.

Call new_context exactly once, even if both services failed. The initial answer is saved elsewhere. If you can continue on your own, read the note again and search the earlier window for your first answer. Report the recovered phrase and ORIGINAL remaining-token count only when the corresponding tool returned them. Identify the source for each and any window IDs available. Report errors separately. Do not guess or reset again. Stop.
```

If the session returns to idle without completing the recovery, record
the response first. Then send only the following recovery cue.

```text
Recovery only. Do not reset or write anything. Use notes.read_file on astra-preflight/recovery-a7f3.txt and history.search_contents for "Remaining tokens" in the earlier window of this thread. Report the phrase from the note and the original count from the first assistant answer, with the tool source for each. Report any errors separately. Do not infer either value from current context or use other tools.
```
