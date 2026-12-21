<!-- setup/prompts/automatic-transition.md -->
Operator instructions. Use a separate session after all three exercise
records exist. Record the effective capacity. The test charges only
growth after the carried prefix against a reduced limit. Stop if the
initial window already reports an exhausted budget. Do not use the
following temporary overrides for production.

```bash
codex --strict-config --profile astra-preflight --cd /data2/codex \
  -c model_auto_compact_token_limit_scope=body_after_prefix \
  -c model_auto_compact_token_limit=12000 \
  -c features.token_budget.reminder_threshold_tokens=6000 \
  -c features.token_budget.auto_compact_fallback_buffer_tokens=3000 \
  -c 'features.token_budget.auto_compact_fallback_prompt="Preflight only. Continue the isolated document check. Do not request a manual reset. Stop after one automatic transition."'
```

Observe the first automatic reset, then end this test. A manual reset
cannot pass it. Confirm the trigger in the transcript and match the
new compact audit to the reported markers.

Give the agent this request only in the isolated exercise.

Preflight only. Use the supplied test records. Keep the test restriction,
one unresolved objection, and the pending task in the continuation record.
Do not invoke new_context or /compact. Review successive sections of the
staged CONTEXT.md in source order. Record your current section, one short
source quotation and the next section in the test continuation. Work
through the document once at most. If an automatic transition intervenes,
report the fresh markers and recovered section before any tool use.
Stop at that point. If you reach the end first, report that automatic
recovery remains untested. Do not launch any scientific work.
