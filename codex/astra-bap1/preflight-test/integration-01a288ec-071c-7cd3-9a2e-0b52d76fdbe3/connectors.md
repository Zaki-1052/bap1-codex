# Read-only connector observations

Observed through the native tool catalog and connector responses in this session. No private messages or meeting content are stored here.

| Check | Observation |
|---|---|
| Slack installation | slack_list_workspaces returned ok and Ferguson Lab, team T036JNVBWJW. The first formatted response said only “Action completed.” The structured result supplied the team. |
| Slack authentication | slack_read_user_profile without a user ID returned U09HUJEN1L1, username zalibhai, organization Ferguson Lab. The real-name field differs from Zara Alibhai and the display name is empty. A bounded Slack user search for Zara Alibhai did not verify the same ID. No authoritative association was established. |
| Slack authorization | Workspace and own-profile reads succeeded. No check of D09HUJEU48H or its prior test thread because the account match was unresolved. No access denial inferred. |
| Slack messaging | slack_read_channel, slack_read_thread and slack_send_message were exposed. None was invoked. Posting permission, receipt, two-way communication and phone alerts remain untested. |
| Granola | One granola_search_meetings request filtered by Cole Ferguson, through 2026-12-17, limit 1, max_participants 1. No error. Returned a matching meeting record. This demonstrates an authenticated route with search authorization. Account identity, full note and transcript access were outside this check. |
