# Protein array hackathon

Shared code for a three-day analysis of protein array data.

## Set up

```sh
git config core.hooksPath hooks      # refuses commits that contain data files
pip install -r requirements.txt      # Python users
```

R users need `tidyverse`, `limma` and `data.table`.

Copy the data into `data/`. Git ignores that folder, and the commit hook refuses data files.

## Layout

```
analyses/
  01_clean/           build the shared dataset
  02_qc/              check and correct the arrays
  03_background/      is the background signal technical or biological
  04_hit_rule/        the yes/no rule for calling a hit
  05_targets/         genes and gene sets hit more in cases
  06_subtypes/        do cases fall into groups
  07_mimicry/         similarity to microbe proteins
  08_brain_regions/   predicted against measured tissue staining
  09_shortlist/       shortlist and summary
hooks/pre-commit      refuses data files
CLAUDE.md, AGENTS.md  rules for coding agents
requirements.txt      Python packages
data/                 raw files, and cleaned CSVs in data/clean/<version>/   (not in git)
results/              figures and tables, in results/<version>/<goal>/        (not in git)
local/STUDY.md        study details for people and agents                    (not in git)
```

Each folder in `analyses/` has a short README with its aim. Put your scripts or notebooks in the folder for your goal. Goals 3 to 5 start from goal 1. Goals 6 to 8 need the hit list from goal 4.

Set the version once, at the top:

```python
VERSION = "v0"
DATA = f"data/clean/{VERSION}"
OUT = f"results/{VERSION}/05_targets"
```

```r
version <- "v0"
data_dir <- file.path("data/clean", version)
out_dir <- file.path("results", version, "05_targets")
```

## Rules

- Nothing derived from the data goes into git or GitHub. That covers values, group sizes, file names and the study name.
- Set the dataset version once, at the top of your script or notebook. When a corrected dataset arrives, change that line and run again.
- Your analysis must run from the top with no manual steps.
- Read sample IDs as text. Never save a data CSV from Excel, because it turns some gene names into dates.
- Clear notebook outputs before you commit.
