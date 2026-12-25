# Agent 3: How disease works

Branch: `agent-3`. You work only on this branch and only on the films below. Read `RULES.md` first.

About 121 minutes of film.

## NOW: finish building films 21 and 27 (films 23 and 24 are approved, rendering is arranged by the main agent)

**Read `agents/LIGHT.md` and follow it: finish building, do not render, use as little as possible.** `agents/NEXT.md` only explains the table of films. Films 23 and 24 are approved. Finish film 21 (Life and death of a cell), then film 27 (Enzymes, broken genes and repair). Older jobs below are finished; do not repeat them.

**Repair before film 24, scene `jaw`:** two loose jaws look like dentures, not like a boy. Agent 9 built a see-through head in `films/67`. Copy the files you need (`git show origin/agent-9:films/67/...`) into `films/24`, put the jaws inside that head at the right size and place, make it a child, and let the swelling push out one side of the face, first at the jaw. Film 23 needs no repair.

## START HERE: film 22 (READY TO RENDER)

1. `git checkout agent-3 && git pull origin main`
2. `tools/render_bg.sh films/22/jobs.txt`
3. Repeat `tools/wait.sh films/22/jobs.txt films/22/render` until it says OK (739 pictures, about 9 to 14 hours). Write nothing between checks.
4. After each finished scene folder, pack it, commit and push, so nothing is lost: `python3 tools/pack.py films/22/render/SCENE films/22/frames_packed`
5. At the end look at one contact sheet per scene, only for black, broken or missing pictures.
6. Write "RENDERED" in `films/22/STATUS.md`, commit, push `agent-3`, open a pull request to `main`.
7. If the chat stops, the user types "continue": run step 3 again. Finished pictures are skipped.

## AFTER the main job is finished: one corrected scene

The scene `vessel` was corrected by the main agent after you rendered it.
1. `git pull origin main`, then `tools/render_bg.sh films/22/jobs_fix.txt`
2. `tools/wait.sh films/22/jobs_fix.txt films/22/render/vessel2` until OK (80 pictures).
3. `git rm films/22/frames_packed/vessel_*.tar`, `python3 tools/pack.py films/22/render/vessel2 films/22/frames_packed`, commit, push.

## Film 21: Life and death of a cell

- Folder: `films/21/`
- Story: Oxygen falls, pumps stop, the cell swells; it adapts, bursts, or folds itself away.
- PDFs: Cell injury and adaptation; Cell death
- Length: about 20 minutes, or as long as the story needs
- 3D fit: Perfect

## Film 22: The body's fire

- Folder: `films/22/`
- Story: A splinter: vessels open, neutrophils roll and squeeze out; if it lasts, a granuloma forms.
- PDFs: Acute inflammation; Chronic and granulomatous inflammation
- Length: about 22 minutes, or as long as the story needs
- 3D fit: Perfect

## Film 23: How a wound heals

- Folder: `films/23/`
- Story: Clot, new vessels, collagen, scar; then keloid and pressure sores.
- PDFs: Healing and repair
- Length: about 12 minutes, or as long as the story needs
- 3D fit: Perfect

## Film 24: One cell becomes cancer

- Folder: `films/24/`
- Story: Mutations pile up, the cell breaks through, travels and settles; immunity fights; viruses that cause it.
- PDFs: Neoplasia; Tumour immunology; Tumour markers; Oncogenic viruses and prions
- Length: about 25 minutes, or as long as the story needs
- 3D fit: Perfect

## Film 25: Proteins that fold wrong

- Folder: `films/25/`
- Story: Amyloid, prions and Alzheimer plaques are one story: a protein that misfolds and spreads.
- PDFs: Amyloidosis; Oncogenic viruses and prions
- Length: about 12 minutes, or as long as the story needs
- 3D fit: Perfect

## Film 27: Enzymes, broken genes and repair

- Folder: `films/27/`
- Story: An enzyme at work, then a missing one and the pile-up it causes; a gene is delivered to fix it.
- PDFs: Enzymes and clinical enzymology; Clinical enzymes; Inborn errors of metabolism; Gene therapy
- Length: about 20 minutes, or as long as the story needs
- 3D fit: Strong

## Film 28: From patient to diagnosis

- Folder: `films/28/`
- Story: A biopsy and a blood tube travel through the laboratory.
- PDFs: Introduction to pathology; Introduction to chemical pathology
- Length: about 10 minutes, or as long as the story needs
- 3D fit: People

