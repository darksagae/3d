# The current order for every agent (25 December, midday)

This page always holds the newest order. It replaces NEXT, LIGHT and RENDER.

**Aim: good films with few tokens.** The computer renders by itself. You think only about the new films, and only once about each thing.

| Agent | Render, in this order (all approved) | Build E | Build F |
|---|---|---|---|
| 1 | 03 04 05 06 | 07 Shock, oedema and travelling clots | 20 The gift of blood |
| 2 | 09 16 11 13 | 17 The clot that travels | 18 White cells and leukaemia |
| 3 | 23 24 21 27 | 28 From patient to diagnosis | 25 Proteins that fold wrong |
| 4 | 29 30 32 31 | 76 Can you trust the test? | 74 The disease detectives |
| 5 | 34 38 37 40 | 35 Water, salt and electrolytes | 36 Acid and base |
| 6 | 46 43 45 41 | 44 The colon: slow, blocked or inflamed | 26 Vitamins, minerals and hunger |
| 7 | 50 48 51 62 | 52 Womb, cervix and breast | 47 The master gland |
| 8 | 53 56 59 55 | 60 Nerve and muscle | 58 The fading brain |
| 9 | 64 67 70 68 | 66 Herpes and pox | 65 Viruses you breathe in |

## 1. Start the render (two minutes)

1. `git checkout agent-N && git pull --no-edit origin main`
2. `tools/auto_render.sh start FILM FILM FILM FILM` with your four films.

The script renders, checks, packs, commits and pushes each clip by itself. It continues where an older render stopped. Never render, pack or push frames by hand.

## 2. Build film E, then film F

Method, format and quality rules: `agents/BUILD.md` (read it again only if you no longer remember it). The story of each film is in your `agents/agent-N.md`.

**Quality that must stay:** the picture matches every sentence; anatomy, left and right, and the order of layers are right; every number, drug and dose has a real source in FACTS.md; nothing jumps, appears or vanishes suddenly.

**How to use few tokens:**

- Reuse first. Take cells, vessels, bodies and organs from films that already exist (yours, or `git show origin/agent-M:films/NN/...`). Build a new object only when none fits.
- 7 to 9 clips per film, 24 to 30 blocks, 6 to 8 minutes. One good clip may serve several sentences.
- Write script and facts together, in one go. Web search only for doses, danger signs, numbers and Ugandan guidelines, at most 8 searches per film.
- Test each scene once with 4 pictures on one small sheet. Correct everything you see in one edit. Test once more. A third test only if something is truly wrong.
- One command for edit, test, commit and push together. No whole files, long logs or lists of pictures on the screen.
- No helper agents, no progress messages, no summary at the end.
- If git says `index.lock` exists, the render is saving a clip: wait 5 seconds and try again. Never delete the lock.
- Commit only your own film folders, and always pull with `git pull --no-edit`.

Each time a film step is finished, run `tools/auto_render.sh wait 5` once. It prints one line and restarts the render if it had stopped.

When E and F are finished: review sheets, `jobs.txt`, `POINTERS.md`, `CREDITS.md`, and **READY FOR REVIEW** in STATUS.md. Do not add them to the render; they need the main agent's review first.

## 3. After building

Repeat only `tools/auto_render.sh wait`, with a tool time limit of 600 seconds, and write nothing between two calls. When the line begins with `done`, stop and tell the user in one sentence, with any PROBLEMS it shows.

If the chat stops, the user types "continue": run `tools/auto_render.sh wait 5` and `git status`, and go on.
