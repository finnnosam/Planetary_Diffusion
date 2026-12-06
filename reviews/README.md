# Independent review

Use this in a fresh session to assess the project independently. The review is read-only with respect to the project:
put any report and probes in the review folder. Do not change the model, project notes, tests or existing data.

## Before starting

Use the user's request as the assignment; if no focus is supplied, assess the project broadly. A focus is a starting
point, not a limit on what may matter. Identify the project's actual scope from the implementation, its interfaces
and available evidence; do not assume that the working session's current priorities define the scope.

Follow applicable user, repository and environment instructions. Some may already have exposed the reviewer to
project opinions or require reading them. Do not disregard those instructions: record any such exposure in the
first read and report, and qualify independence accordingly. Do not seek out additional opinions during the assessment.

## Find the evidence

Start with the least you need to understand what exists and how it fits together:

- `pyproject.toml` and `requirements-dev.txt` describe root configuration and dependencies.
- `packages/` contains the implementation; `scripts/` contains entry points and utilities; `tests/` shows tested
  behavior. Inspect relevant parts and follow their dependencies, expanding the scope when the evidence warrants it.
- `data/` contains local reference datasets; `outputs/planet-reference/` contains prepared reference data.
- `outputs/planet-calibration/sweep-*/` contains saved sweeps. A sweep may have arm folders containing
  `seed<number>/snapshots/`, with run parameters and statistics alongside them. Layouts can differ between runs.
  Use development seeds only, and establish which configuration and revision produced an artifact before relying
  on it; do not assume that the newest sweep represents the current implementation.
- `outputs/` may also contain results from other parts of the project. Local datasets and outputs are not tracked
  with the repository and may be absent on another machine.

These are starting points, not a checklist to read in full. Source comments, test names, filenames and result
metadata can also contain opinions or conclusions; distinguish those from evidence. Avoid broad searches that
return working notes, previous reviews, interpretations or recommendations. Until the report is finished, do not
open those materials or project plans and status summaries unless an applicable instruction requires it. Do not
read existing analyses embedded alongside saved results; inspect the underlying data instead where practical.

## Review

1. Create `reviews/YYYY-MM-DD-reviewer/`, using the date and a short, filesystem-safe reviewer or model label
   Previous reviews have used 'codex', but you should use the specific model name such as Astra, Opus, etc. Record the revision and any
   uncommitted changes relevant to the assessment, and identify the data or runs used.
2. Examine the relevant implementation, tests and evidence. Run checks and write probes as extensively as the
   evidence requires, without consulting project opinions. Do not assume every package or dataset needs a full
   inspection.
3. Before consulting any project opinions beyond those required by applicable instructions, write `first-read.md`:
   what you examined, the scope you inferred, your main findings and uncertainties, and any prior exposure. Leave it
   unchanged; put corrections in the report. If required instructions have already exposed you to opinions, say so.
4. Investigate further where useful, then write `report.md` using [TEMPLATE.md](TEMPLATE.md). Separate observations
   from interpretations, rank findings by their likely impact, and describe limitations and unexamined areas.
   If a focus was supplied, answer it without neglecting other consequential findings.
5. Give the user a short summary and the report location. Only after the assessment is complete, and if requested,
   compare it with the project's existing opinions; keep that comparison separate from the original assessment.

Use existing results where they answer the question. Do not start expensive, long sweeps during a review.
Development seeds are 1001–1006; confirmation seeds 2001–2006 are reserved and must not be used for probes or
design. If a fresh trajectory is essential, ask the user for an unused seed without consulting the working notes.
Follow other applicable operational rules, and report missing data or permissions as limitations.

Make claims traceable: cite code locations and identify data, methods and results. Use appropriate comparisons,
sample sizes and weighting, and state uncertainty. Do not present a suspected cause as a measured result.
