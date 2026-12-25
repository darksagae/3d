**Old. The current order is `agents/NOW.md`.**

# Render order, 25 December. Read only this page.

All 36 films are approved. Your job is only to render yours. One script does everything: it renders, checks, packs, commits and pushes each clip, and skips clips that are already on GitHub.

| Agent | Films, in this order |
|---|---|
| 1 | 03 04 05 06 |
| 2 | 09 16 11 13 |
| 3 | 23 24 21 27 |
| 4 | 29 30 32 31 |
| 5 | 34 38 37 40 |
| 6 | 46 43 45 41 |
| 7 | 50 48 51 62 |
| 8 | 53 56 59 55 |
| 9 | 64 67 70 68 |

You are agent N. `N` is in the message from the user.

1. If the repository is not here yet: `git clone https://github.com/darksagae/3d` (you need push access). Then `git checkout agent-N && git pull --no-edit origin main`.
2. If `python3 -c "import bpy"` fails: `bash setup.sh 2>&1 | tail -3`.
3. If an older render is running from before, let its current clip finish or stop it; do not run two at once.
4. `tools/auto_render.sh start FILM FILM FILM FILM` with your films from the table.
5. Then only this, again and again, with a tool time limit of 600 seconds: `tools/auto_render.sh wait`. It sleeps and prints one line. Write nothing between two calls.
6. When the line begins with `done`, stop and tell the user in one sentence, with any PROBLEMS it shows.

Rules: do not read scripts, scenes or pictures. Do not change any film. No helper agents, no summaries. If a clip failed, run step 4 once more; if it fails again, only report it. If the chat stops, the user types "continue": go to step 5.
