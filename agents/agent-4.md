# Agent 4: Immunity and populations

Branch: `agent-4`. You work only on this branch and only on the films below. Read `RULES.md` first.

About 152 minutes of film.

## NOW: finish building films 32 and 31 (films 29 and 30 are approved, rendering is arranged by the main agent)

**Read `agents/LIGHT.md` and follow it: finish building, do not render, use as little as possible.** `agents/NEXT.md` only explains the table of films. Films 29 and 30 are approved. Finish film 32 (A new kidney), then film 31 (Skin and hair under attack). Older jobs below are finished; do not repeat them.

No repairs needed.

## START HERE: film 33 (READY TO RENDER)

1. `git checkout agent-4 && git pull origin main`
2. `tools/render_bg.sh films/33/jobs.txt`
3. Repeat `tools/wait.sh films/33/jobs.txt films/33/render` until it says OK (1065 pictures, about 13 to 21 hours). Write nothing between checks.
4. After each finished scene folder, pack it, commit and push, so nothing is lost: `python3 tools/pack.py films/33/render/SCENE films/33/frames_packed`
5. At the end look at one contact sheet per scene, only for black, broken or missing pictures.
6. Write "RENDERED" in `films/33/STATUS.md`, commit, push `agent-4`, open a pull request to `main`.
7. If the chat stops, the user types "continue": run step 3 again. Finished pictures are skipped.

## Film 29: The immune army

- Folder: `films/29/`
- Story: A germ lands on the gut wall; every cell plays its part; memory forms; vaccines train it.
- PDFs: Cells of the immune system; Mucosal immunity; Digestive and mucosal immunity; HLA system; Vaccines
- Length: about 25 minutes, or as long as the story needs
- 3D fit: Perfect

## Film 30: When defence attacks

- Folder: `films/30/`
- Story: The four hypersensitivity types, then lupus and arthritic joints, then the drugs.
- PDFs: Hypersensitivity and autoimmunity; Diseases of the immune system; Rheumatoid arthritis and gout
- Length: about 22 minutes, or as long as the story needs
- 3D fit: Perfect

## Film 31: Skin and hair under attack

- Folder: `films/31/`
- Story: Psoriasis speeds the skin up; alopecia breaks the follicle's hiding place.
- PDFs: Psoriasis; Alopecia areata
- Length: about 10 minutes, or as long as the story needs
- 3D fit: Perfect

## Film 32: A new kidney

- Folder: `films/32/`
- Story: Matching, surgery, and rejection in minutes, weeks and years; marrow attacking the host.
- PDFs: Transplantation; Transplantation: solid organ and bone marrow
- Length: about 15 minutes, or as long as the story needs
- 3D fit: Perfect

## Film 33: When defence is missing

- Folder: `films/33/`
- Story: A child born without defences, and HIV taking them away one T cell at a time.
- PDFs: Immunodeficiency; HIV
- Length: about 18 minutes, or as long as the story needs
- 3D fit: Strong

## Film 74: The disease detectives

- Folder: `films/74/`
- Story: London 1854: a 3D street, a water pump, deaths appearing on the map; then counting disease and stopping it.
- PDFs: Introduction and history of epidemiology; 1 Introduction and measures of disease; 2 Descriptive epidemiology; Descriptive epidemiology bias and prevention; 4 Prevention strategies; Hospital infection and emerging diseases; Clinical outcomes issues and questions
- Length: about 25 minutes, or as long as the story needs
- 3D fit: People

## Film 75: Proving a cause

- Folder: `films/75/`
- Story: One village followed forwards, backwards and in a trial; how chance and bias fool us.
- PDFs: Study designs overview and descriptive studies; Case-control studies; Cohort studies; Intervention studies; Measures of association; 3 Chance, bias and confounding; Dr Asiimwe complete lecture series
- Length: about 25 minutes, or as long as the story needs
- 3D fit: People

## Film 76: Can you trust the test?

- Folder: `films/76/`
- Story: A thousand 3D people walk through a test: true, false, missed.
- PDFs: Disease screening and diagnosis; Dr Asiimwe complete lecture series
- Length: about 12 minutes, or as long as the story needs
- 3D fit: People

