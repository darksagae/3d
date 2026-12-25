# Agent 1: Heart

Branch: `agent-1`. You work only on this branch and only on the films below. Read `RULES.md` first.

About 145 minutes of film.

## NOW: finish building films 5 and 6 (films 3 and 4 are approved, rendering is arranged by the main agent)

**Read `agents/LIGHT.md` and follow it: finish building, do not render, use as little as possible.** `agents/NEXT.md` only explains the table of films. Films 3 and 4 are approved. Finish film 5 (Valves, heart muscle and the sac), then film 6 (When rhythm breaks). Older jobs below are finished; do not repeat them.

No repairs needed.

## START HERE: re-render one scene of film 2 (READY TO RENDER)

Part 1 is done, thank you. Only the spasm scene was wrong and is now corrected in `scenes/_artery.py`.

1. `git checkout agent-1 && git pull origin main`
2. `tools/render_bg.sh films/02/jobs_spasm.txt`
3. Repeat `tools/wait.sh films/02/jobs_spasm.txt films/02/render/art_spasm2` until OK (100 pictures, about 80 minutes). Write nothing between checks.
4. Look at one contact sheet: during the squeeze the red muscle layer thickens on both sides, and no yellow appears.
5. `git rm films/02/frames_packed/art_spasm_*.tar`, then `python3 tools/pack.py films/02/render/art_spasm2 films/02/frames_packed`
6. Commit, push `agent-1`. The open pull request updates itself. Then stop and wait.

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

