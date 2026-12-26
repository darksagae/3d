#!/bin/bash
# auto_render.sh start FILM FILM ... : renders all films in this order in the background. Each finished clip is checked, packed, committed and pushed, then its loose pictures are deleted.
# auto_render.sh wait                : sleeps up to 9.5 minutes, prints ONE line, and starts the work again if it was interrupted. Clips already pushed are skipped.
cd "$(git rev-parse --show-toplevel)" || exit 1; S=.auto; mkdir -p $S; ME="$PWD/tools/auto_render.sh"
alive(){ [ -f $S/pid ] && kill -0 "$(cat $S/pid)" 2>/dev/null; }
jobs(){ cat films/$1/jobs.txt; echo; grep -qw "$1" agents/APPROVED_MORE.txt 2>/dev/null && cat films/$1/jobs_more.txt 2>/dev/null; }   # the extra clips of a long version only after the main agent approved them
save(){ local ok=1; for i in $(seq 20); do git add "$@" 2>/dev/null && { git diff --cached --quiet -- "$@" || git commit -qm "$MSG" -- "$@"; } && { ok=0; break; }; sleep 3; done   # only these files; waits if the agent is committing
  [ $ok = 0 ] || return 1; for i in 1 2 3 4 5; do git push -q origin HEAD && return 0; sleep $((i*5)); done; return 1; }
work(){ for F in $(cat $S/films); do bad=0; ls films/$F/frames_packed/*.tar >/dev/null 2>&1 && { MSG="Film $F: clips"; save films/$F/frames_packed; } >>$S/log 2>&1
  while IFS= read -r c <&3 || [ -n "$c" ]; do n=$(sed -nE 's#.*mkdir -p films/[0-9]+/render/([A-Za-z0-9_]+).*#\1#p' <<<"$c"); [ -z "$n" ] && continue
    [ -f films/$F/frames_packed/${n}_00.tar ] && continue
    want=$(grep -oE ' [0-9]+(,[0-9]+)+ ' <<<"$c" | tail -1 | tr ',' '\n' | grep -c .); D=films/$F/render/$n; echo "$F $n" >$S/now; ok=0
    for k in 1 2 3; do bash -c "$c" </dev/null >>$S/log 2>&1; have=$(find $D -type f \( -name '*.png' -o -name '*.jpg' \) ! -name '*tmp*' -size +2k 2>/dev/null | wc -l); [ "$have" -ge "$want" ] && [ "$have" -gt 0 ] && { ok=1; break; }; sleep 5; done
    if [ $ok = 1 ] && python3 tools/pack.py $D films/$F/frames_packed >>$S/log 2>&1; then MSG="Film $F: $n rendered"; save films/$F/frames_packed >>$S/log 2>&1 && rm -rf "$D" || { bad=1; echo "$F $n not pushed" >>$S/problems; }
    else bad=1; echo "$F $n failed ($have of $want pictures)" >>$S/problems; rm -f films/$F/frames_packed/${n}_*.tar; fi
  done 3< <(jobs $F)
  if [ $bad = 0 ] && ! grep -q '^RENDERED' films/$F/STATUS.md; then sed -i '1i RENDERED (all clips packed and pushed)\n' films/$F/STATUS.md; MSG="Film $F: RENDERED"; save films/$F/STATUS.md >>$S/log 2>&1; fi; done; echo done >$S/now; }
case "$1" in
 start) shift; for q in films/*/jobs.txt.pid; do [ -f "$q" ] && kill -- -"$(ps -o pgid= -p "$(cat "$q")" 2>/dev/null | tr -d ' ')" 2>/dev/null; rm -f "$q"; done   # an older render of ours stops, its pictures are kept
    [ $# -gt 0 ] || { echo "which films?"; exit 1; }; alive && { echo "already running: $(cat $S/now)"; exit 0; }; for f in "$@"; do [ -f films/$f/jobs.txt ] || { echo "films/$f/jobs.txt is missing"; exit 1; }; done
   echo "$@" >$S/films; echo starting >$S/now; rm -f $S/problems; grep -qx '.auto/' .git/info/exclude 2>/dev/null || echo '.auto/' >>.git/info/exclude; setsid nohup bash "$ME" work >/dev/null 2>&1 & sleep 1; echo started;;
 work) echo $$ >$S/pid; work;;
 wait) if ! alive && [ "$(cat $S/now 2>/dev/null)" != done ]; then setsid nohup bash "$ME" work >/dev/null 2>&1 & sleep 1; fi
   e=$((SECONDS+${2:-570})); while [ $SECONDS -lt $e ] && [ "$(cat $S/now)" != done ]; do sleep 5; done
   echo "$(cat $S/now) | clips pushed: $(for f in $(cat $S/films); do echo -n "$f $(ls films/$f/frames_packed/*_00.tar 2>/dev/null | wc -l)/$(jobs $f | grep -c 'mkdir -p films')  "; done)| free $(df -h . | tail -1 | awk '{print $4}')$([ -f $S/problems ] && echo " | PROBLEMS: $(tail -2 $S/problems | tr '\n' ';')")";;
 *) echo "auto_render.sh start FILM... | wait";;
esac
