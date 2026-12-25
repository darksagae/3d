# Agent 8: Brain and nerves

Branch: `agent-8`. You work only on this branch and only on the films below. Read `RULES.md` first.

About 156 minutes of film.

## NOW: finish building films 59 and 55 (films 53 and 56 are approved, rendering is arranged by the main agent)

**Read `agents/LIGHT.md` and follow it: finish building, do not render, use as little as possible.** `agents/NEXT.md` only explains the table of films. Films 53 and 56 are approved. Finish film 59 (Infection reaches the brain), then film 55 (Pain and how to stop it). Older jobs below are finished; do not repeat them.

**Repair before film 53, scene `breath`:** the diaphragm has a torn, jagged edge and hangs in a V, the windpipe is too short to reach the mouth, and the breath comes out beside the neck. Use the diaphragm of agent 5 (`git show origin/agent-5:films/38/...`, scene `lungs`): a smooth dome that moves down when breathing in. Put brain, airway and lungs inside the see-through body of agent 9 (`origin/agent-9:films/67`), and let the breath pass through the nose or mouth. Copy files into your own film folder.

**Repair before film 56, scene `side`:** organs lying on a floor without a body look strange. Use the same see-through body, lying on its side, head tilted back a little, so that the tongue falls forward and the fluid runs out of the mouth. Keep the light pulses slow, as you did.

## START HERE: film 57 (READY TO RENDER)

1. `git checkout agent-8 && git pull origin main`
2. `tools/render_bg.sh films/57/jobs.txt`
3. Repeat `tools/wait.sh films/57/jobs.txt films/57/render` until it says OK (728 pictures, about 9 to 14 hours). Write nothing between checks.
4. After each finished scene folder, pack it, commit and push, so nothing is lost: `python3 tools/pack.py films/57/render/SCENE films/57/frames_packed`
5. At the end look at one contact sheet per scene, only for black, broken or missing pictures.
6. Write "RENDERED" in `films/57/STATUS.md`, commit, push `agent-8`, open a pull request to `main`.
7. If the chat stops, the user types "continue": run step 3 again. Finished pictures are skipped.

## AFTER the main job is finished: corrected scenes

The scenes `arrive` and `pull` were corrected by the main agent.
1. `git pull origin main`, then `tools/render_bg.sh films/57/jobs_fix.txt`
2. `tools/wait.sh films/57/jobs_fix.txt films/57/render/pull2` until OK (132 pictures in all).
3. Pack each new folder (arrive2, pull2) into `films/57/frames_packed` with `tools/pack.py`, `git rm` the old packs of the same scenes (without the 2) if they are there, commit, push.

## Film 53: How nerves talk

- Folder: `films/53/`
- Story: Fly into one synapse; then see which drug calms it: sleep, anxiety, alcohol.
- PDFs: Introduction to CNS pharmacology; Sedative-hypnotics and anxiolytics; CNS depressants
- Length: about 22 minutes, or as long as the story needs
- 3D fit: Perfect

## Film 54: Mood and mind

- Folder: `films/54/`
- Story: Depression, bipolar disorder and psychosis as a person and as a synapse.
- PDFs: Antidepressants and antimanic drugs; Antipsychotics
- Length: about 22 minutes, or as long as the story needs
- 3D fit: Strong

## Film 55: Pain and how to stop it

- Folder: `films/55/`
- Story: A burn travels to the brain; morphine shuts the gate; anaesthesia; what overdose does.
- PDFs: Opioid analgesics and buprenorphine; Analgesics and anaesthetics
- Length: about 18 minutes, or as long as the story needs
- 3D fit: Perfect

## Film 56: The electrical storm

- Folder: `films/56/`
- Story: A seizure spreads across a real brain, then each drug calms one channel.
- PDFs: Epilepsy pathophysiology; Epilepsy; Antiepileptic drugs
- Length: about 18 minutes, or as long as the story needs
- 3D fit: Perfect

## Film 57: Stroke

- Folder: `films/57/`
- Story: The brain's arteries, a blocked one and a burst one, and the body part each controls.
- PDFs: Stroke
- Length: about 15 minutes, or as long as the story needs
- 3D fit: Perfect

## Film 58: The fading brain

- Folder: `films/58/`
- Story: Parkinson's and Alzheimer's: which cells die and what each drug replaces.
- PDFs: Neurodegenerative disorders; Neurodegenerative disorders (drugs); Drugs for neurodegenerative diseases; Amyloidosis
- Length: about 18 minutes, or as long as the story needs
- 3D fit: Perfect

## Film 59: Infection reaches the brain

- Folder: `films/59/`
- Story: Germs cross into the brain's lining; pressure rises; the lumbar puncture gives the answer.
- PDFs: Meningitis; Encephalitis; Meningitis, encephalitis and other CNS infections; Body fluids and CSF
- Length: about 20 minutes, or as long as the story needs
- 3D fit: Perfect

## Film 60: Nerve and muscle

- Folder: `films/60/`
- Story: From spinal cord to twitch: Guillain-Barré, multiple sclerosis, myasthenia, muscular dystrophy.
- PDFs: Skeletal muscle and peripheral nerve diseases; Immune-mediated neurological syndromes
- Length: about 15 minutes, or as long as the story needs
- 3D fit: Perfect

## Film 61: Building a nervous system

- Folder: `films/61/`
- Story: The neural tube folds and closes in the fourth week, or fails to.
- PDFs: Malformations and developmental abnormalities of the CNS
- Length: about 8 minutes, or as long as the story needs
- 3D fit: Perfect

