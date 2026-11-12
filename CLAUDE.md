# CLAUDE.md

## Data
- Real data lives in `data/` and is never committed.
- Study details are in `local/STUDY.md`, which is not committed.
  @local/STUDY.md
- Nothing derived from the data goes into commits, PR text, issues or
  comments. Use made-up data and neutral labels there.
- Outputs go to `results/<dataset>/<goal>/`, which is not committed.

## Running things
- Use R or Python, scripts or notebooks.
- Read the cleaned CSVs from `data/clean/<dataset>/`. Set the dataset name once,
  at the top of your script or notebook.
- Your analysis must re-run from the top without manual steps. For a
  notebook, "Restart and run all" must work.
- Python packages are in `requirements.txt`. R packages are listed in
  `README.md`.

## Coding
- Read sample IDs as text, not numbers.
- Never save a data CSV from Excel.
- Set and record the random seed for anything that shuffles or resamples.
- Save every figure with the table of numbers behind it.
- Clear notebook outputs before you commit.
