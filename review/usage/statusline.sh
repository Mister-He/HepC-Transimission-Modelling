#!/usr/bin/env bash
# Status line for Claude Code that records subscription rate-limit usage for the review workflow.
# Reads the status-line JSON on stdin, writes review/usage/latest.json atomically and appends
# review/usage/history.jsonl when the values change. Prints a one-line summary.
dir="$(cd "$(dirname "$0")" && pwd)"
in="$(cat)"
now="$(date -u +%Y-%m-%dT%H:%M:%SZ)"
rec="$(printf '%s' "$in" | jq -c --arg now "$now" '{
  observed_at: $now,
  session_id: .session_id,
  five_hour_used_percentage: (.rate_limits.five_hour.used_percentage // null),
  five_hour_resets_at: (.rate_limits.five_hour.resets_at // null),
  seven_day_used_percentage: (.rate_limits.seven_day.used_percentage // null),
  seven_day_resets_at: (.rate_limits.seven_day.resets_at // null)
}' 2>/dev/null)"
if [ -n "$rec" ] && [ "$(printf '%s' "$rec" | jq -r '.five_hour_used_percentage // .seven_day_used_percentage // "null"')" != "null" ]; then
  key="$(printf '%s' "$rec" | jq -c '[.five_hour_used_percentage,.seven_day_used_percentage,.five_hour_resets_at,.seven_day_resets_at]')"
  last="$(cat "$dir/.lastkey" 2>/dev/null)"
  tmp="$dir/.latest.$$"; printf '%s\n' "$rec" > "$tmp" && mv "$tmp" "$dir/latest.json"
  if [ "$key" != "$last" ]; then printf '%s\n' "$rec" >> "$dir/history.jsonl"; printf '%s' "$key" > "$dir/.lastkey"; fi
  printf '%s' "$rec" | jq -r '"5h \(.five_hour_used_percentage // "?")% · 7d \(.seven_day_used_percentage // "?")%"'
else
  printf 'usage n/a'
fi
