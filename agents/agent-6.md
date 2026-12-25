# Agent 6: Gut, liver and nutrition

Branch: `agent-6`. You work only on this branch and only on the films below. Read `RULES.md` first.

About 130 minutes of film.

## NOW: finish building films 45 and 41 (films 46 and 43 are approved, rendering is arranged by the main agent)

**Read `agents/LIGHT.md` and follow it: finish building, do not render, use as little as possible.** `agents/NEXT.md` only explains the table of films. Films 46 and 43 are approved. Finish film 45 (The liver, bile and blood proteins), then film 41 (The swallow). Older jobs below are finished; do not repeat them.

No repairs needed.

## START HERE: film 42 (READY TO RENDER)

1. `git checkout agent-6 && git pull origin main`
2. `tools/render_bg.sh films/42/jobs.txt`
3. Repeat `tools/wait.sh films/42/jobs.txt films/42/render` until it says OK (727 pictures, about 9 to 14 hours). Write nothing between checks.
4. After each finished scene folder, pack it, commit and push, so nothing is lost: `python3 tools/pack.py films/42/render/SCENE films/42/frames_packed`
5. At the end look at one contact sheet per scene, only for black, broken or missing pictures.
6. Write "RENDERED" in `films/42/STATUS.md`, commit, push `agent-6`, open a pull request to `main`.
7. If the chat stops, the user types "continue": run step 3 again. Finished pictures are skipped.

## AFTER the main job is finished: one corrected scene

The scene `stomach` was corrected by the main agent after you rendered it.
1. `git pull origin main`, then `tools/render_bg.sh films/42/jobs_fix.txt`
2. `tools/wait.sh films/42/jobs_fix.txt films/42/render/stomach2` until OK (60 pictures).
3. `git rm films/42/frames_packed/stomach_*.tar`, `python3 tools/pack.py films/42/render/stomach2 films/42/frames_packed`, commit, push.

## Film 41: The swallow

- Folder: `films/41/`
- Story: A bite of food goes down; every way it can go wrong.
- PDFs: Dysphagia; Oesophagus stomach and small intestine disorders
- Length: about 15 minutes, or as long as the story needs
- 3D fit: Perfect

## Film 42: Acid, ulcer and H. pylori

- Folder: `films/42/`
- Story: The germ burrows under the mucus and acid eats the wall; the pump is switched off.
- PDFs: Gastritis peptic ulcer and H pylori; Gastrointestinal drugs
- Length: about 20 minutes, or as long as the story needs
- 3D fit: Perfect

## Film 43: How food becomes you

- Folder: `films/43/`
- Story: A meal reaches the villi: enzymes, bile, absorption, and what malabsorption looks like.
- PDFs: Malabsorption and maldigestion
- Length: about 15 minutes, or as long as the story needs
- 3D fit: Perfect

## Film 44: The colon: slow, blocked or inflamed

- Folder: `films/44/`
- Story: Constipation, bleeding, obstruction and Crohn disease along one tube.
- PDFs: Constipation; Oesophagus stomach and small intestine disorders; Gastritis peptic ulcer and H pylori
- Length: about 18 minutes, or as long as the story needs
- 3D fit: Strong

## Film 45: The liver, bile and blood proteins

- Folder: `films/45/`
- Story: A tour of one liver lobule; bilirubin, gallstones, and why low albumin swells the belly.
- PDFs: Liver function tests; Liver and gallbladder disorders; Plasma proteins; Proteins and acute-phase reactants; Body fluids and CSF
- Length: about 22 minutes, or as long as the story needs
- 3D fit: Perfect

## Film 46: Hepatitis to cirrhosis to cancer

- Folder: `films/46/`
- Story: Five viruses enter one liver cell; decades later the liver is scarred.
- PDFs: Hepatitis; Hepatitis: viruses, clinical disease and liver cancer
- Length: about 20 minutes, or as long as the story needs
- 3D fit: Perfect

## Film 26: Vitamins, minerals and hunger

- Folder: `films/26/`
- Story: One child's body missing one thing at a time: gums, bones, eyes, nerves.
- PDFs: Nutrition vitamins and minerals; Trace elements
- Length: about 20 minutes, or as long as the story needs
- 3D fit: Strong

