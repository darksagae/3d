# Agent 1: Heart

Branch: `agent-1`. You work only on this branch and only on the films below. Read `RULES.md` first. You only render films whose `STATUS.md` says READY TO RENDER.

About 145 minutes of film.

## START HERE: film 2, part 1 (READY TO RENDER)

The heart attack film is shared by agents 1 and 2. You do **part 1 only**.

1. `git checkout agent-1 && git pull origin main`
2. `tools/render_bg.sh films/02/jobs_part1.txt`
3. Repeat `tools/wait.sh films/02/jobs_part1.txt films/02/render` until it says OK (431 frames, roughly 6 to 9 hours). Write nothing between checks.
4. Look at one contact sheet per scene for black, broken or missing frames.
5. For each folder in `films/02/render/`: `python3 tools/pack.py films/02/render/SCENE films/02/frames_packed`
6. Write "RENDERED" in `films/02/STATUS_part1.md`, commit, push `agent-1`, open a pull request to `main`.
7. If the chat stops, the user types "continue": run step 3 again. Finished frames are skipped. After each finished scene, pack it, commit and push, so nothing is lost.

## Film 2: Atherosclerosis to heart attack

- Folder: `films/02/`
- Story: One LDL particle slips under the wall; years pass; the plaque cracks, a clot forms, muscle dies, troponin leaks out; each drug acts on the spot.
- PDFs: Atherosclerosis and ischaemic heart disease; Drugs for angina; Angina arrhythmia and lipid drugs; Drugs for hyperlipidaemia; Lipid profile; Cardiac markers
- Length: about 25 minutes, or as long as the story needs
- 3D fit: Perfect

## Film 3: The failing heart

- Folder: `films/03/`
- Story: The CT-like heart from film 1 slowly stretches and weakens; lungs fill, legs swell; drugs unload it.
- PDFs: Heart failure hypertension shock and congenital heart disease; Drugs for heart failure
- Length: about 20 minutes, or as long as the story needs
- 3D fit: Perfect

## Film 4: High blood pressure

- Folder: `films/04/`
- Story: A stiffening artery, the kidney hormone loop, then damage in brain, eye, kidney and aorta.
- PDFs: Hypertension, aneurysms and vasculitis (pathology); Drugs for hypertension
- Length: about 20 minutes, or as long as the story needs
- 3D fit: Perfect

## Film 5: Valves, heart muscle and the sac

- Folder: `films/05/`
- Story: The same heart with a stiff valve, a leaking valve, infected valve, thick muscle, fluid in the sac.
- PDFs: Valvular disease, cardiomyopathy and pericardial effusion; Cardiomyopathy and valvular disease
- Length: about 15 minutes, or as long as the story needs
- 3D fit: Perfect

## Film 6: When rhythm breaks

- Folder: `films/06/`
- Story: The electrical wave goes round in circles, beside a live ECG; drugs block the channels.
- PDFs: Arrhythmias; Drugs for arrhythmia (already made into 9 videos)
- Length: about 15 minutes, or as long as the story needs
- 3D fit: Perfect

## Film 7: Shock, oedema and travelling clots

- Folder: `films/07/`
- Story: One patient bleeding: vessels, capillaries and organs fail stage by stage.
- PDFs: Oedema shock and disorders of circulation
- Length: about 15 minutes, or as long as the story needs
- 3D fit: Perfect

## Film 8: The heart before birth

- Folder: `films/08/`
- Story: Fetal blood flow, the holes that should close at birth, and what happens when they do not.
- PDFs: Heart failure hypertension shock and congenital heart disease
- Length: about 10 minutes, or as long as the story needs
- 3D fit: Perfect

## Film 20: The gift of blood

- Folder: `films/20/`
- Story: One bag from the donor's arm to the patient; matching, reactions, and Rhesus disease in a baby.
- PDFs: Blood transfusion; Blood donation; Blood preservation and component therapy; Complications of blood transfusion; Haemolytic disease of the newborn; RBC antigens and antibodies
- Length: about 25 minutes, or as long as the story needs
- 3D fit: Strong

