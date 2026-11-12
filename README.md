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
hooks/pre-commit      refuses data files
CLAUDE.md, AGENTS.md  rules for coding agents
requirements.txt      Python packages
data/                 raw files, and cleaned CSVs in data/clean/<dataset>/   (not in git)
results/              figures and tables, in results/<dataset>/<goal>/        (not in git)
local/STUDY.md        study details for people and agents                    (not in git)
```

Each folder in `analyses/` has a short README with its aim. Put your scripts or notebooks in the folder for your goal. Goals 3 to 5 start from goal 1. Goals 6 to 8 need the hit list from goal 4.

## Load the data

Goal 1 writes four CSVs to `data/clean/<dataset>/`. `analyses/01_clean/README.md` describes them. Set the dataset name once, at the top, and read sample IDs as text. The datasets are `original` (the readings as cleaned) and `qc` (after quality control).

The `qc` dataset has the same four files, plus two more with the same layout as `log2_mfi.csv`. `slide_centred.csv` has each slide's median subtracted. Use it to compare people at the same spot. `slide_zscore.csv` divides that by the slide's spread, which makes it a z score built from the median and MAD. Use it to decide which spots are bright on a slide. Its `spots.csv` has `flag_` columns. Drop the flagged rows before making hit lists.

```python
import pandas as pd

DATASET = "original"
DATA = f"data/clean/{DATASET}"
OUT = f"results/{DATASET}/05_targets"

samples = pd.read_csv(f"{DATA}/samples.csv", dtype={"sample_id": str})
spots = pd.read_csv(f"{DATA}/spots.csv")
log2 = pd.read_csv(f"{DATA}/log2_mfi.csv", index_col="spot_id")
controls = pd.read_csv(f"{DATA}/controls_log2_mfi.csv")

cases = samples.loc[samples.group == "case", "sample_id"]
log2[cases]   # readings for the cases only
```

```r
library(readr)

dataset <- "original"
data_dir <- file.path("data/clean", dataset)
out_dir <- file.path("results", dataset, "05_targets")

samples <- read_csv(file.path(data_dir, "samples.csv"), col_types = cols(sample_id = "c"))
spots <- read_csv(file.path(data_dir, "spots.csv"))
log2 <- read_csv(file.path(data_dir, "log2_mfi.csv"))
controls <- read_csv(file.path(data_dir, "controls_log2_mfi.csv"))

cases <- samples$sample_id[samples$group == "case"]
log2[, cases]   # readings for the cases only
```

The sample columns in `log2_mfi.csv` are in the same order as the rows of `samples.csv`. In R, use `readr`. Base `read.csv` renames the sample columns.

## Rules

- Nothing derived from the data goes into git or GitHub. That covers values, group sizes, file names and the study name.
- Set the dataset name once, at the top of your script or notebook. To move from `original` to `qc`, change that line and run again.
- Your analysis must run from the top with no manual steps.
- Read sample IDs as text. Never save a data CSV from Excel, because it turns some gene names into dates.
- Clear notebook outputs before you commit.
