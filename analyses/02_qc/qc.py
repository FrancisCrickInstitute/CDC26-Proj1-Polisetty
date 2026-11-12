"""Build the QC'd dataset data/clean/qc/ from data/clean/original/.

Run from the repo root: python analyses/02_qc/qc.py
The output has the same four files as the input, so an analysis switches by changing its dataset name.
Each step is one function, applied in the order listed in STEPS. Add new steps there.

The flag steps flag spots and remove none. The scaling step adds slide_centred.csv and slide_zscore.csv,
and leaves log2_mfi.csv as it was. See docs/decisions/qc-process.md.
"""
import shutil
import tomllib
from pathlib import Path

import numpy as np
import pandas as pd

# A spot is flagged when its no-sample reading is more than this many times the median no-sample reading.
NO_SAMPLE_FOLD = 2
# A spot is flagged when its printed amount is not more than this many times the median buffer spot.
# 1.5 is the array maker's own pass mark for a printed spot.
PRINT_FOLD = 1.5
BUFFER = "Buffer"
SOURCE, TARGET = Path("data/clean/original"), Path("data/clean/qc")
CONFIG = Path("local/clean_inputs.toml")  # names the raw printed-amount file


def flag_no_sample_signal(spots, cfg, data_dir):
    """True where the spot lights up with no sample on the array."""
    reading = spots["secondary_only_log2"]
    if reading.isna().any():
        raise SystemExit("A spot has no reading on the no-sample array")
    flag = reading > reading.median() + np.log2(NO_SAMPLE_FOLD)
    return flag, (f"True for {int(flag.sum())} of {len(spots)} spots whose no-sample reading is more than "
                  f"{NO_SAMPLE_FOLD} times the median no-sample reading. Leave these out of hit lists.")


def flag_low_print_amount(spots, cfg, data_dir):
    """True where too little protein was printed for the spot to give a signal."""
    a = cfg["arrays"]
    printed = pd.read_csv(data_dir / a["print_amount_log2"], encoding="latin-1")
    buffer = printed.loc[printed["Name"] == BUFFER, a["print_column"]]
    if buffer.empty or buffer.isna().any():
        raise SystemExit(f"The printed-amount file has no usable {BUFFER!r} spots")
    amount = spots["print_amount_log2"]
    if amount.isna().any():
        raise SystemExit("A spot has no printed amount")
    flag = amount <= buffer.median() + np.log2(PRINT_FOLD)
    return flag, (f"True for {int(flag.sum())} of {len(spots)} spots whose printed amount is not more than "
                  f"{PRINT_FOLD} times the median of the {len(buffer)} buffer spots. These cannot show binding.")


STEPS = [flag_no_sample_signal, flag_low_print_amount]


def slide_scale(readings):
    """Return two versions of the readings, with each slide's median and spread.

    centred  the log2 reading minus the slide's median protein spot. For comparing people at the same spot.
    zscore   centred, divided by the slide's spread (1.4826 x MAD). For deciding which spots are bright on a slide.
    """
    median = readings.median()
    centred = readings - median
    spread = 1.4826 * centred.abs().median()
    if (spread <= 0).any() or spread.isna().any():
        raise SystemExit("A slide has zero or missing spread, so it cannot be scaled")
    return centred, centred / spread, median, spread


README = """QC'd dataset. Built by analyses/02_qc/qc.py from the {source} dataset. Same files as that dataset.
spots.csv has one extra True/False column per flag step. log2_mfi.csv is unchanged.

Steps applied, in order:
{notes}
- slide_scale: two new files, both with one row per spot and one column per sample.
  slide_centred.csv  log2 reading minus that slide's median protein spot. Still in log2 units. 0 is the
                     slide's typical spot. Use it to compare people at the same spot.
  slide_zscore.csv   the centred value divided by that slide's spread (1.4826 x the median absolute
                     deviation). This is a z score built from the median and MAD. 5 is five spreads
                     above the typical spot. Use it to decide which spots are bright on a slide. Do not
                     use it to compare how strong a signal is between people.
  samples.csv gains slide_median_log2 and slide_spread_log2, the two numbers used for each slide.

Read sample_id and the sample column names as text. Do not save these files from Excel.
"""


def main():
    source, target = SOURCE, TARGET
    cfg = tomllib.loads(CONFIG.read_text(encoding="utf-8"))

    spots = pd.read_csv(source / "spots.csv")
    notes = []
    for step in STEPS:
        flag, note = step(spots, cfg, Path(cfg["data_dir"]))
        spots[step.__name__] = flag.to_numpy()
        notes.append(f"- {step.__name__}: {note}")
        print(notes[-1])

    target.mkdir(parents=True, exist_ok=True)
    spots.to_csv(target / "spots.csv", index=False, encoding="utf-8")
    for name in ["log2_mfi.csv", "controls_log2_mfi.csv"]:  # no step changes these
        shutil.copyfile(source / name, target / name)

    samples = pd.read_csv(source / "samples.csv", dtype=str, keep_default_na=False)
    readings = pd.read_csv(source / "log2_mfi.csv", index_col="spot_id")
    if set(readings.columns) != set(samples["sample_id"]):
        raise SystemExit("The sample columns of log2_mfi.csv do not match samples.csv")
    centred, zscore, median, spread = slide_scale(readings)
    centred.round(6).to_csv(target / "slide_centred.csv", encoding="utf-8")
    zscore.round(6).to_csv(target / "slide_zscore.csv", encoding="utf-8")
    samples["slide_median_log2"] = samples["sample_id"].map(median.round(6))
    samples["slide_spread_log2"] = samples["sample_id"].map(spread.round(6))
    samples.to_csv(target / "samples.csv", index=False, encoding="utf-8")
    print(f"slide_scale: wrote slide_centred.csv and slide_zscore.csv for {zscore.shape[1]} slides")
    (target / "README.txt").write_text(README.format(source=source.name, notes="\n".join(notes)), encoding="utf-8")
    print(f"Wrote {target}")


if __name__ == "__main__":
    main()
