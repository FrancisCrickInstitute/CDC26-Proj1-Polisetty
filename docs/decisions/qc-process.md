# QC process

Status: accepted on 2026-11-11. Applied by `analyses/02_qc/qc.py`, which writes `slide_centred.csv` and `slide_zscore.csv`.

## Decision

Write two outputs from slide scaling. `slide_centred.csv` holds readings with each slide's median subtracted and is used to compare people at the same spot. `slide_zscore.csv` divides that by the slide's spread and is used to decide which spots are bright on a slide. Treat general binding to heavily printed spots as an open problem, not as solved.

## Context

- Data: one protein array per person in two groups of unequal size, one array with no sample, and one array stained for the purification tag as a measure of printed amount. Readings are log2 median foreground. A small set of arrays run with known antibodies is also available.
- The process today marks spots that give signal with no sample, marks spots with too little printed protein, removes no array, and scales each array by its median and MAD. See `array-background.md`.
- The output feeds hit calling, per-protein group comparisons, clustering and the sequence-similarity and tissue analyses.

## Options considered

| Option | What would make it wrong here |
| --- | --- |
| Do nothing (raw log2) | Arrays differ in background, so background reads as binding. |
| Current process, one output | The spread differs between groups. Dividing by it moves group differences. |
| Current process, plus a centred-only output for group comparisons | Arrays keep different widths in that output. |
| Add a correction for printed amount to the readings | The effect is in the upper tail, not in the centre, so a shift or rescale by printed amount does not remove it. |
| Scale the hit threshold by printed amount | Published once on this platform without validation. The form of the scaling is arbitrary. |

## Evidence

| Source | Tested | Found | Did not test | Fit |
| --- | --- | --- | --- | --- |
| CDI Labs, HuProt v4.0 User Manual and FAQ | Vendor guidance | Foreground signal, within-array z score, z above 3 as a hit. Advises against using the tag signal for normalisation, because spots with low tag signal get amplified. | Group comparisons. Printed-amount effects on sample signal. | Same platform. |
| Lung adenocarcinoma autoantibody study, eBioMedicine 2020, PMC7047177 | HuProt v3.1, 15 sera from 5 patients | Multiplies a mean + 3 SD cutoff by (1 + tag signal / mean tag signal) per protein. Drops proteins that bind the secondary antibody. | No validation or comparison of the scaled cutoff. Its support is stated as data not shown. | Same platform, serum, small n. |
| Bérubé et al. 2022, Proteomics, doi:10.1002/pmic.202100033 | HuProt and a malaria array, three arrays each, plus simulation | Technical variation remains after log transform, robust linear model and standardisation. | Printed amount. Flagging rules. | Same platform, few arrays. |

No source benchmarks within-array against per-protein hit calling on this platform. No source tests a correction for printed amount.

## Local test

Run with `analyses/02_qc/qc_plots.py` and `analyses/03_background/limma_case_control.R`, unless a line says otherwise. The numbers are in `results/`, not here.

- Known antibodies: on every array run with a known antibody, the best spot for a known target scores near the top of the array, and so does the next target spot.
- Subtracting the no-sample array on the raw scale with a floor of 1 MFI, centring each print block, and centring within printed-amount bands each fail to improve agreement between duplicate spots.
- Run once, and not in the repo: levelling by the printed IgG spots did no better than the median shift on proteins that are bright on most arrays. Few more spots follow storage time than shuffled storage times give. Spots beside a very bright spot read only slightly higher. With the shift alone, the two groups had similar counts of bright spots.
- Pooled over the sample arrays, spots with more printed protein read bright more often. The no-sample array shows no such rise. Duplicate copies agree when their printed amounts are similar and disagree when they differ.
- The per-protein difference between groups rises with printed amount only when people with unusually high CSF IgG are included. Binding to heavily printed spots follows CSF IgG within each group.
- Printed reference spots that should read the same on every array stay about as consistent after the shift and become much less consistent after the division.
- The known-antibody check tests the ranking of spots within an array. Neither the shift nor the division changes that ranking, so the check does not choose between them.

These tests show that the scoring finds strong known antibodies and that the rejected corrections do not help. They do not show sensitivity to weak antibodies, and they do not validate either flag cutoff.

## Why this one

Ranking within a slide passes the one check against known truth. Every added correction that was tested failed to help. The shift does the work of making slides comparable. The division is kept only for calling bright spots on a slide, where a noisy slide needs a higher bar.

## When it refuses

- An array with zero or missing spread.
- A dataset whose sample columns do not match its sample table.
- A printed-amount file with no usable blank spots.

## Reopen when

- A per-person measure of general binding is built and tested as a covariate.
- Scanner files or images become available, so spatial faults and local background can be checked.
- A second no-sample array or a second printed-amount array is available.

Weakest points: both flag cutoffs are conventions and were not tuned or validated. The known-antibody arrays test strong antibodies only. Group comparisons remain exposed to general binding on heavily printed spots.

## References

- CDI Labs. HuProt Human Proteome Microarray v4.0 User Manual. HuProt FAQs, https://www.cdilabs.com/resources/faqs/
- Longitudinal serum autoantibody repertoire profiling identifies surgery-associated biomarkers in lung adenocarcinoma. eBioMedicine. 2020. https://pmc.ncbi.nlm.nih.gov/articles/PMC7047177
- Bérubé S, et al. A pre-processing pipeline to quantify, visualize, and reduce technical variation in protein microarray studies. Proteomics. 2022. doi:10.1002/pmic.202100033
