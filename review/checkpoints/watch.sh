#!/usr/bin/env bash
# Coordinator watcher (no LLM). Exits with one line when something needs the coordinator:
# a new batch marker, a batch process gone without its marker, usage >= 90%, or a 110-min heartbeat.
cd /Users/yichenhe/Documents/Work/HepC-Transimission-Modelling || exit 1
seen="review/checkpoints/.markers_seen"; touch "$seen"
declare -A M=( [AUDIT_REFITS_DONE]=logs/audit_refits_20261231.log [AUDIT_REVISED_DONE]=logs/audit_refits_20261231_revised.log [AUDIT_CESS10_DONE]=logs/audit_refits_20261231_cess10.log [SECOND_ROUND_DONE]=logs/second_round_20261231.log [REF_CASE_DONE]=logs/ref_case_20270101.log )
declare -A S=( [AUDIT_REFITS_DONE]=audit_refits_20261231.sh [AUDIT_REVISED_DONE]=audit_refits_20261231_revised.sh [AUDIT_CESS10_DONE]=audit_refits_20261231_cess10.sh [SECOND_ROUND_DONE]=second_round_20261231.sh [REF_CASE_DONE]=ref_case_20270101.sh )
end=$(( $(date +%s) + 6600 ))
while [ "$(date +%s)" -lt "$end" ]; do
  for k in "${!M[@]}"; do
    grep -qx "$k" "$seen" && continue
    if grep -q "$k" "${M[$k]}" 2>/dev/null; then echo "$k" >> "$seen"; echo "EVENT marker $k $(date '+%F %T')"; exit 0; fi
    if [ -f "${M[$k]}" ] && ! pgrep -f "${S[$k]}" >/dev/null; then echo "EVENT batch_gone_without_marker ${S[$k]} $(date '+%F %T')"; exit 0; fi
  done
  u=$(jq -r '[.five_hour_used_percentage // 0, .seven_day_used_percentage // 0] | max' review/usage/latest.json 2>/dev/null)
  if [ -n "$u" ] && [ "${u%.*}" -ge 90 ]; then echo "EVENT usage_high $u $(date '+%F %T')"; exit 0; fi
  sleep 120
done
echo "HEARTBEAT no events $(date '+%F %T')"
