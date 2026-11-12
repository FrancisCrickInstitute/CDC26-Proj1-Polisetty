# QC and corrections

Check every slide and write a QC'd dataset in the same format as the first.

Done when: the `qc` dataset is in `data/clean/`.

## Steps

```mermaid
flowchart TB
    A[("original dataset<br/>log2 readings")]

    A --> S1["<b>Step 1</b><br/>Flag spots that light up<br/>with no sample"]
    S1 --> S2["<b>Step 2</b><br/>Flag spots with<br/>too little protein"]
    S2 --> F0[("spots.csv<br/>flag_ columns")]

    A --> S3["<b>Step 3</b><br/>Subtract the<br/>slide's median"]
    S3 --> S4["<b>Step 4</b><br/>Divide by the<br/>slide's spread"]
    S3 --> F1[("slide_centred.csv<br/>compare people")]
    S4 --> F2[("slide_zscore.csv<br/>call bright spots")]

    S1 -.- N1("<b>Covers</b><br/>no-sample slide subtraction")
    S2 -.- N2("<b>Partly covers</b><br/>printed amount<br/>low end only")
    S3 -.- N3("<b>Covers</b><br/>buffer-spot subtraction<br/>printed-IgG levelling<br/>storage time, whole slide<br/>batch, if there is one")
    S4 -.- N4("<b>Covers</b><br/>removing slides")

    classDef src fill:#f6f8fa,stroke:#57606a,color:#24292f
    classDef mark fill:#fff8c5,stroke:#d4a72c,color:#4d2d00
    classDef scale fill:#ddf4ff,stroke:#54aeff,color:#0a3069
    classDef file fill:#dafbe1,stroke:#4ac26b,color:#0f3d1e
    classDef note fill:#f6f8fa,stroke:#afb8c1,color:#424a53,stroke-dasharray:4 3
    class A src
    class S1,S2 mark
    class S3,S4 scale
    class F0,F1,F2 file
    class N1,N2,N3,N4 note
```

Yellow steps flag spots and blue steps change the readings. Green is a file to use. A grey dashed box is a correction that was tested and left out, because the step it hangs from already does its job.

Step 1 flags a spot that reads above 2 × the no-sample slide's median. Step 2 flags a spot printed at or below 1.5 × the buffer spots. The spread in step 4 is 1.4826 × MAD, which makes the result a robust z score.

- Steps 1 and 2 only flag spots. Steps 3 and 4 use every spot, flagged ones included. Drop the flagged rows before making hit lists.
- Step 4 covers slide removal only for calling bright spots.
- The batch link is inferred, because no batch was recorded.
- Three more corrections were tested and found nothing to fix. They are position on the slide, spill-over from bright neighbours, and storage time spot by spot.
- One problem is still open. Heavily printed spots read brighter, and no tested correction helped.

## Scripts

Two files. Run both from the repo root.

| Script | What it does |
| --- | --- |
| `qc.py` | Reads the `original` dataset and writes the `qc` dataset. Flags spots that are bright with no sample, and spots with too little protein printed. Adds `slide_centred.csv`, for comparing people at the same spot, and `slide_zscore.csv`, for calling bright spots on a slide. Leaves `log2_mfi.csv` unchanged. |
| `qc_plots.py` | Reads the `qc` dataset and draws ten figures, each with its table. They show what each step does, the slides run with a known antibody, three corrections that QC leaves out, and what QC does not remove. |

```sh
python analyses/02_qc/qc.py
python analyses/02_qc/qc_plots.py
```

Figures go to `results/qc/02_qc/plots/` and their tables to `results/qc/02_qc/tables/`. Both scripts need `local/clean_inputs.toml`. It names the raw printed-amount file, and the folder and targets of the known-antibody slides.

Decisions are recorded in `docs/decisions/`.
