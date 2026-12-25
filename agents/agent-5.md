# Agent 5: Kidney, fluids and lungs

Branch: `agent-5`. You work only on this branch and only on the films below. Read `RULES.md` first.

About 122 minutes of film.

## NOW: finish building films 37 and 40 (films 34 and 38 are approved, rendering is arranged by the main agent)

**Read `agents/LIGHT.md` and follow it: finish building, do not render, use as little as possible.** `agents/NEXT.md` only explains the table of films. Films 34 and 38 are approved. Finish film 37 (The failing kidney), then film 40 (The long war with TB). Older jobs below are finished; do not repeat them.

No repairs needed.

## START HERE: film 39 (READY TO RENDER)

1. `git checkout agent-5 && git pull origin main`
2. `tools/render_bg.sh films/39/jobs.txt`
3. Repeat `tools/wait.sh films/39/jobs.txt films/39/render` until it says OK (516 pictures, about 6 to 10 hours). Write nothing between checks.
4. After each finished scene folder, pack it, commit and push, so nothing is lost: `python3 tools/pack.py films/39/render/SCENE films/39/frames_packed`
5. At the end look at one contact sheet per scene, only for black, broken or missing pictures.
6. Write "RENDERED" in `films/39/STATUS.md`, commit, push `agent-5`, open a pull request to `main`.
7. If the chat stops, the user types "continue": run step 3 again. Finished pictures are skipped.

## Film 34: One nephron, one drop of urine

- Folder: `films/34/`
- Story: Follow one drop from filter to bladder; each diuretic closes one gate.
- PDFs: Normal kidney function; Diuretics
- Length: about 18 minutes, or as long as the story needs
- 3D fit: Perfect

## Film 35: Water, salt and electrolytes

- Folder: `films/35/`
- Story: Brain cells swell and shrink with sodium; the heartbeat changes with potassium.
- PDFs: Water and sodium balance; Potassium calcium magnesium and other electrolytes
- Length: about 22 minutes, or as long as the story needs
- 3D fit: Perfect

## Film 36: Acid and base

- Folder: `films/36/`
- Story: Lungs blow off acid while kidneys save bicarbonate; two emergency patients.
- PDFs: Acid-base balance
- Length: about 12 minutes, or as long as the story needs
- 3D fit: Perfect

## Film 37: The failing kidney

- Folder: `films/37/`
- Story: The filter leaks protein or bleeds; tubes die; infection climbs from the bladder; the urine shows it all.
- PDFs: Renal failure and glomerular disease; Urinalysis; Urinary tract infections
- Length: about 22 minutes, or as long as the story needs
- 3D fit: Perfect

## Film 38: Asthma and failing breath

- Folder: `films/38/`
- Story: One airway tightens, swells and fills with mucus; each drug opens it; then oxygen fails.
- PDFs: Respiratory drugs; Respiratory failure and the ageing lung
- Length: about 20 minutes, or as long as the story needs
- 3D fit: Perfect

## Film 39: Pneumonia

- Folder: `films/39/`
- Story: One air sac floods, turns solid, then clears, stage by stage.
- PDFs: Pneumonia
- Length: about 10 minutes, or as long as the story needs
- 3D fit: Perfect

## Film 40: The long war with TB

- Folder: `films/40/`
- Story: One breath in, a walled-off nodule, years of sleep, then spread to brain and spine.
- PDFs: Tuberculosis of the brain and spine; Chronic and granulomatous inflammation
- Length: about 18 minutes, or as long as the story needs
- 3D fit: Perfect

