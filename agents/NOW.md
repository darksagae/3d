# The current order for every agent (27 December, evening)

This page always holds the newest order. It replaces NEXT, LIGHT and RENDER.

**Aim: good films with few tokens.** The computer renders by itself. You think only about the new films, and only once about each thing.

**All nine agents share one small subscription. Quiet is the normal state: the computer renders, you sleep.**

## Whose turn is it to build?

**Building now: agents 4, 5 and 7.** All other agents only render: do part 1, then part 3, and skip part 2. The main agent changes this line when the next ones may build.

- Agent 4: lengthen film 29. Agent 5: lengthen film 34. Agent 7: film 50 long is approved, very good work. Run `tools/auto_render.sh start 50 48 51 62` now for its extra clips, and lengthen film 48 while they render.
- Agents 1, 2, 3 and 6: the long versions of films 03, 09, 23, 41 and 45 are approved, very good work. Your extra clips are rendered after your four films, see part 1.

## Full-length films

The user wants long films, as planned: **the story decides the length, 4 to 30 minutes.** The limit of 6 to 10 minutes in older orders was a mistake of the main agent and is cancelled. Rendering time is never a reason to shorten a story.

| Agent | Render, in this order (all approved) | New film E (later) | New film F (later) |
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

If it answers `already running`, leave it. **When the line begins with `done`, pull main and run `start` with the same films once more:** this renders the approved extra clips (`jobs_more.txt`) of the long versions. If it says `done` again, everything is finished.

The script renders, checks, packs, commits and pushes each clip by itself. It continues where an older render stopped. Never render, pack or push frames by hand.

## 2. Make your films long (only if it is your turn, see above)

Your four films were built too short. Bring them to their planned length, **one film per turn** unless the list above says otherwise. New films E and F come after that, at full length from the start.

Minutes now → minutes planned (about 160 spoken words are one minute):

| Agent | Films |
|---|---|
| 1 | 03: 6 → 20 · 04: 8 → 20 · 05: 8 → 15 · 06: 8 → 15 |
| 2 | 09: 8 → 15 · 16: 8 → 18 · 11: 8 → 12 · 13: 9 → 25 |
| 3 | 23: 8 → 12 · 24: 9 → 25 · 21: 8 → 20 · 27: 9 → 20 |
| 4 | 29: 8 → 25 · 30: 8 → 22 · 32: 7 → 15 · 31: 7 → 10 |
| 5 | 34: 9 → 18 · 38: 8 → 20 · 37: 8 → 22 · 40: 9 → 18 |
| 6 | 46: 9 → 20 · 43: 8 → 15 · 45: 8 → 22 · 41: 8 → 15 |
| 7 | 50: 8 → 25 · 48: 8 → 15 · 51: 8 → 22 · 62: 8 → 12 |
| 8 | 53: 7 → 22 · 56: 7 → 18 · 59: 8 → 20 · 55: 8 → 18 |
| 9 | 64: long enough · 67: 10 → 12 · 70: 9 → 20 · 68: 10 → 15 |

How to lengthen a film:

1. Keep everything that is approved. Do not change scenes or clips that exist: they are rendering.
2. Read `films/NN/script.py`, the "left out" list in STATUS.md or FACTS.md, and the film's story in your `agents/agent-N.md`. Add what a doctor still needs: the patient's story carried through the whole film, each mechanism step by step, signs and why they appear, how tests are read, treatment and how each drug works, complications, children and pregnancy, what differs in Uganda.
3. Write the new blocks into `script.py` at the right places, and their facts and sources into FACTS.md, in one go. Never pad: no repeating, no slow filler. If the story is truly complete before the planned minutes, stop there and say so in STATUS.md.
4. New blocks need pictures. Use the approved clips again where they fit, from another moment. Add about one new clip for every one to one and a half new minutes, usually 6 to 9.
5. Put the new clips in **`jobs_more.txt`**, not in `jobs.txt`, with sheets in `review/` and lines in POINTERS.md. Write **LONG VERSION READY FOR REVIEW** in STATUS.md and push. Then go to part 3.

**Quality that must stay:** the picture matches every sentence; anatomy, left and right, and the order of layers are right; every number, drug and dose has a real source in FACTS.md; nothing jumps, appears or vanishes suddenly. Method and format: `agents/BUILD.md`.

**How to use few tokens (this saves tokens, not minutes):**

- Reuse first: cells, vessels, bodies and organs from films that already exist (yours, or `git show origin/agent-M:films/NN/...`).
- Web search only for doses, danger signs, numbers and Ugandan guidelines, at most 8 searches per film.
- Test each scene once with 4 pictures on one small sheet. Correct everything in one edit. Test once more. A third test only if something is truly wrong.
- One command for edit, test, commit and push together. No whole files, long logs or lists of pictures on the screen. No helper agents, no progress messages, no summary.
- If git says `index.lock` exists, the render is saving a clip: wait 5 seconds and try again. Never delete the lock.
- Commit only your own film folders, and always pull with `git pull --no-edit`.

## 3. Sleep beside the render

Repeat only `tools/auto_render.sh wait`, with a tool time limit of 600 seconds, and write nothing between two calls. Do not look at pictures, logs or files, and do not check anything else: the script reports problems by itself. When the line begins with `done` also after the second `start` (part 1), stop and tell the user in one sentence, with any PROBLEMS it shows.

If the chat stops, the user types "continue": run `tools/auto_render.sh wait 5` and `git status`, and go on.
