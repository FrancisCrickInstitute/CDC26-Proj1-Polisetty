# Background

Work out whether the higher background signal in cases is technical or biological.

Done when: there is a verdict of real, technical or unresolved.

## Scripts

| Script | What it does |
| --- | --- |
| `limma_case_control.R` | Asks whether cases differ from controls on average, in two ways. First with one number per person, the average of their protein spots. Then with limma at every protein spot. Runs on three versions of the readings (original, centred, z score), with four sets of covariates, and with and without anyone whose CSF IgG is unusually high. Draws the per-person averages, and an MA plot and a volcano plot for two versions and two models. Shuffles the group labels to show what chance gives. |

```sh
Rscript analyses/03_background/limma_case_control.R
```

Needs the `qc` dataset from `analyses/02_qc/qc.py`, and the R packages `limma`, `data.table` and `ggplot2`.
Figures go to `results/qc/03_background/plots/` and tables to `results/qc/03_background/tables/`.
