# Working in Planetary Diffusion

- Read the [current plate-layer state](planet-layer/STATE.md) for the adopted model, references and next experiment.
- Use the [plate sweep workflow](../CLAUDE.md#plate-sweep-workflow) for launch commands, borrowing, timing and result checks.
- Follow the [experiment and seed rules](../CLAUDE.md#how-the-work-is-judged) and read the relevant
  [gotchas](planet-layer/gotchas.md#runs-identity-and-borrowing) before starting a sweep.
- Use the terminal and process-monitoring tools available in your environment. Some tool names in `CLAUDE.md` are
  specific to Claude Code.

## Continuing the tectonics work in Codex

- Start from **Right now** in the [plate-layer state](planet-layer/STATE.md). The earlier checklist is historical.
  Continue through related experiments to a natural decision point. Useful side investigations are welcome.
- Preserve the tectonics output contract. Keep the water inventory fixed and let the solver find sea level.
  Do not adjust sea level to fit the land distribution. Use Earth Start as a recurring comparison.
- Keep existing to-do lists intact. Put new follow-up work in a separate file and link it from the current state.
- The user allows downloads below 500 MB. See the [download guidance](../CLAUDE.md#running-things) for larger sets.
- Recent Codex passes ended with a local commit and the user pushing it. Check branch status on resuming.
