# Coordinator recovery instructions

1. Read `../state.json` (state, round, sessions, ownership, running jobs, barrier, blockers) and the tail of `../event_log.jsonl`.
2. Check usage: `cat ../usage/latest.json` (stale if `observed_at` is old; never treat missing as 0). Pause threshold: 5-hour or 7-day used >= 95%.
3. Re-discover sessions with ListAgents; names: reviewer1, reviewer2, rebuttal_reviewer1, rebuttal_reviewer2.
4. Re-arm the watcher: `bash review/checkpoints/watch.sh` (run in background; exits on a batch marker, a dead batch, usage >= 90%, or a 110-min heartbeat). `.markers_seen` records markers already handled.
5. Continue from `next_actions` in `state.json`. Do not re-dispatch tasks recorded as done.
