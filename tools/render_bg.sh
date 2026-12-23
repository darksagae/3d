#!/bin/bash
# render_bg.sh JOBFILE : runs each line of JOBFILE in the background, one after another, and restarts a line that crashes (3 tries).
# Finished frames are skipped by the scene tools, so running it again simply continues.
J="$(realpath "$1")"; L="$J.log"; [ -f "$J" ] || { echo "no job file"; exit 1; }
[ -f "$J.pid" ] && kill -0 "$(cat "$J.pid")" 2>/dev/null && { echo "already running"; exit 0; }
rm -f "$J.done"
setsid nohup bash -c '
  bad=0; while IFS= read -r c || [ -n "$c" ]; do [ -z "$c" ] && continue; [ "${c:0:1}" = "#" ] && continue
    ok=0; for k in 1 2 3; do nice -n 4 bash -c "$c" </dev/null >>"'"$L"'" 2>&1 && { ok=1; break; }; sleep 5; done
    [ $ok = 1 ] || { bad=1; echo "FAILED: $c" >>"'"$L"'"; }; done <"'"$J"'"
  [ $bad = 0 ] && echo OK >"'"$J"'.done" || echo "FINISHED WITH FAILURES" >"'"$J"'.done"' >/dev/null 2>&1 &
echo $! > "$J.pid"; echo started
