# Array background

Status: accepted on 2026-11-11. Applied by `analyses/02_qc/qc.py`. Amended the same day by `qc-process.md`, which splits the step into two outputs.

## Decision

Do not subtract the buffer-spot level from the protein spots. Remove each array's background by centring within the array on its own protein spots (the median). Divide by the spread (MAD) only for calling bright spots on an array, not for comparing people. Keep the buffer spots as a quality check.

## Context

- Data: one protein array per person, two groups of unequal size, log2 median foreground intensity per spot. No local background values and no scanner files are available.
- Each array carries control spots: printing buffer only, a GST dilution series, a printed human IgG series, an anti-human IgG series, and assay-specific positives.
- The output feeds hit calling and every case-versus-control comparison.
- The run order of the arrays is not known.

## Options considered

| Option | What would make it wrong here |
| --- | --- |
| Do nothing (raw log2) | Arrays differ in overall level, so a group difference in level reads as binding. |
| Subtract the array's buffer level on the raw scale | Buffer spots are not below the protein spots, so most values become zero or negative. |
| Centre and scale within the array on protein spots | A person with very many true hits shifts their own centre. An additive background also compresses the log scale, which centring does not undo. |
| Robust linear model on the IgG series | Needs the series to be free of sample effects. The anti-human IgG series captures antibody from the sample. |
| Model-based correction (normexp) | Designed for foreground and local background pairs, which we do not have. |

## Evidence

| Source | Tested | Found | Did not test | Fit |
| --- | --- | --- | --- | --- |
| CDI Labs, HuProt v4.0 User Manual, section 4 and control table | Vendor guidance, no benchmark | Uses foreground median only. Advises against subtracting spot-specific background, because protein bleeds into the halo. Buffer is listed only as "negative control". The human IgG and anti-human IgG series are named for robust-linear-model normalisation. | Buffer subtraction. Comparing groups of arrays. | Same platform. |
| CDI Labs, HuProt FAQ (cdilabs.com/resources/faqs) | Vendor guidance, no benchmark | Hits are ranked by a z score of foreground against all spots on the same array, with z > 3 as a hit. Advises against GST normalisation. | Background subtraction, between-array comparison. | Same platform. |
| Bérubé et al. 2022, Proteomics, doi:10.1002/pmic.202100033 | HuProt and a malaria antibody array, three arrays each, plus simulation. Log transform, robust linear model for array and sub-array effects, then standardisation on control probes. | No background subtraction step. Technical variation remained after every step. On simulated HuProt data the error in means fell and the error in variances rose. | Buffer spots. Main text does not name the control probes used. | Same platform, few arrays. |
| Mwai et al. 2021, protGear, Comput Struct Biotechnol J, doi:10.1016/j.csbj.2021.04.044 | A malaria antigen chip. Describes background methods, compares normalisations. | Subtraction often gives negative values, which a log transform cannot take. Buffer spots are used for monitoring only. | Does not benchmark background methods against each other. | Different platform. |

No source benchmarks buffer subtraction on this platform. Sboner et al. 2009 (doi:10.1021/pr900412k), the origin of the robust linear model, was not opened and is unverified.

## Local test

Run on the project data with `analyses/02_qc/qc_plots.py`. The numbers are in `results/`, not here.

- A majority of protein spots read at or below their own array's buffer level. Subtracting the buffer level would leave them without a usable log value.
- The buffer level, the lowest GST spots and the median protein spot rise and fall together across arrays. All three track the same array-level background.

The test shows that buffer subtraction fails mechanically. It cannot show which of the remaining options gives the most accurate hit calls.

## Why this one

It is the simplest option that survives the local test. Like the vendor, it uses the foreground signal and subtracts no local background. It needs no control spot to behave as a floor.

## When it refuses

- An array whose protein-spot spread (MAD) is zero or missing.
- An array flagged as failed in quality control. Exclude it by a recorded decision, not by this step.

## Reopen when

- Scanner files with local background become available.
- The duplicate-spot agreement check shows another option gives more repeatable hit calls.
- A benchmark of background methods on this platform is found.

Weakest point: within-array scaling does not fully remove a background that adds on the raw scale. After scaling, the buffer spots still sit at a different relative position in the two groups. Group comparisons therefore stay exploratory.

## References

- CDI Labs. HuProt Human Proteome Microarray v4.0 User Manual.
- CDI Labs. HuProt FAQs. https://www.cdilabs.com/resources/faqs/
- Bérubé S, et al. A pre-processing pipeline to quantify, visualize, and reduce technical variation in protein microarray studies. Proteomics. 2022. doi:10.1002/pmic.202100033
- Mwai K, et al. protGear: a protein microarray data pre-processing suite. Comput Struct Biotechnol J. 2021. doi:10.1016/j.csbj.2021.04.044
