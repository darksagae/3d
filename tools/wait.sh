#!/bin/bash
# wait.sh JOBFILE FRAMES_DIR [seconds=590] : sleeps, then prints ONE short line. Starts the render again if the computer was restarted.
J="$(realpath "$1")"; D="$2"; T="${3:-590}"; H="$(cd "$(dirname "$0")" && pwd)"
[ -f "$J.done" ] || kill -0 "$(cat "$J.pid" 2>/dev/null)" 2>/dev/null || bash "$H/render_bg.sh" "$J" >/dev/null
E=$((SECONDS+T)); while [ $SECONDS -lt $E ] && [ ! -f "$J.done" ]; do sleep 5; done
echo "$([ -f "$J.done" ] && cat "$J.done" || echo RUNNING) frames:$(find "$D" -type f \( -name '*.png' -o -name '*.jpg' \) ! -name '*tmp*' 2>/dev/null | wc -l) free:$(df -h . | tail -1 | awk '{print $4}')"
