# 3D medical films

76 films, one story each. Film 1 (the heart) and a short sickle cell film are done.

## Who does what

The main agent owns the `main` branch. It writes the scripts, builds and tests the scenes, adds the voices, and does the final checks and every merge.
Agents 1 to 9 each own one branch and one group of films. They only render what is marked ready.

| Agent | Branch | Group | Films | Minutes |
|---|---|---|---|---|
| 1 | `agent-1` | Heart | 2, 3, 4, 5, 6, 7, 8, 20 | 145 |
| 2 | `agent-2` | Blood | 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19 | 161 |
| 3 | `agent-3` | How disease works | 21, 22, 23, 24, 25, 27, 28 | 121 |
| 4 | `agent-4` | Immunity and populations | 29, 30, 31, 32, 33, 74, 75, 76 | 152 |
| 5 | `agent-5` | Kidney, fluids and lungs | 34, 35, 36, 37, 38, 39, 40 | 122 |
| 6 | `agent-6` | Gut, liver and nutrition | 41, 42, 43, 44, 45, 46, 26 | 130 |
| 7 | `agent-7` | Hormones, reproduction and sexual infections | 47, 48, 49, 50, 51, 52, 62, 63 | 149 |
| 8 | `agent-8` | Brain and nerves | 53, 54, 55, 56, 57, 58, 59, 60, 61 | 156 |
| 9 | `agent-9` | Germs and parasites | 64, 65, 66, 67, 68, 69, 70, 71, 72, 73 | 148 |

## Start a new agent

Open a new chat with this repository connected and paste this, changing the number:

> You are agent 1. Open the repository darksagae/3d. Read RULES.md and agents/agent-1.md, run setup.sh, switch to branch agent-1, pull main, and render the first film marked READY TO RENDER. Only render and check, do not change any scene. Keep messages short.

## Folders

- `s3d/` scene tools, real heart scenes, red cell and haemoglobin scenes
- `heart/` real heart anatomy (BodyParts3D)
- `real/` finished examples: script, voice, editing and pointer checks for the heart (`hf`) and sickle cell (`pv`) films
- `tts/` the two voices, downloaded by `setup.sh`
- `films/NN/` everything for film NN

## Credits that must stay

- Voices: Piper `lessac` (Blizzard 2013 licence, research use) and `ryan` (CC BY-NC-SA 4.0). Neither is cleared for selling. Replace them before any film is sold.
- Heart anatomy: BodyParts3D, (c) DBCLS, CC BY-SA 2.1 JP. Films that use it carry this credit and the same licence.
- Protein structures: Protein Data Bank, named by code in each film.
