"""Draw the QC figures, each with the table behind it.

Run from the repo root, after qc.py: python analyses/02_qc/qc_plots.py
Reads data/clean/qc/ and local/clean_inputs.toml. Writes ten figures to results/qc/02_qc/plots/ and ten tables to
results/qc/02_qc/tables/.

"Before" is the original readings, every spot, with one brightness cutoff for all slides.
"After" leaves out the flagged spots and uses each slide's robust z score.

  flagged_spots      the spots qc.py flags, and the two cutoffs
  slide_check        does any slide stand apart
  buffer_level       buffer spots against protein spots on every slide
  dilution_series    the printed dilution series on every slide
  slide_boxplots     how each slide's spots are spread, before and after scaling
  known_antibodies   on slides run with a known antibody, where its target ranks
  left_out           three corrections QC leaves out, judged by duplicate spots
  csf_igg            binding to heavily printed spots against each person's CSF IgG
  print_amount       heavily printed spots read bright more often (not corrected)
  repeatability      duplicate spots agree only when printed alike (not corrected)
"""
import re
import textwrap
import tomllib
from pathlib import Path
from types import SimpleNamespace

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

DATA = Path("data/clean/qc")
OUT = Path("results/qc/02_qc")
CONFIG = Path("local/clean_inputs.toml")  # names the folder of known-antibody slides and their targets
NO_SAMPLE_FOLD, PRINT_FOLD = 2, 1.5  # the cutoffs in qc.py, repeated here for the figure text
BRIGHT = 5  # a reading is bright when its robust z score is above this
LIMIT = 3  # a slide is labelled when it is this many robust SDs from the typical slide
SEED = 20261111
BLUE, ORANGE, INK, GREY, PALE, GRID = "#2a78d6", "#eb6834", "#0b0b0b", "#52514e", "#9a9994", "#e6e6e3"
COLOUR = {"case": BLUE, "control": ORANGE}
MARKER = {"case": "o", "control": "s"}
# The three versions of the readings: key, panel title, axis label, and what the step leaves.
VERSIONS = [("log2", "Original readings", "Signal (log2 MFI)", "Each slide sits at its own level."),
            ("centred", "Minus slide median", "Signal minus slide median (log2)", "Same centre, own width."),
            ("zscore", "Robust z score", "Robust z score", "Same centre, nearly the same width.")]


def load():
    samples = pd.read_csv(DATA / "samples.csv", dtype={"sample_id": str})
    ids = list(samples["sample_id"])
    spots = pd.read_csv(DATA / "spots.csv").set_index("spot_id", drop=False)
    log2, centred, zscore = (pd.read_csv(DATA / name, index_col="spot_id")[ids]
                             for name in ("log2_mfi.csv", "slide_centred.csv", "slide_zscore.csv"))
    if not all(table.index.equals(spots.index) for table in (log2, centred, zscore)):
        raise SystemExit("The reading files do not line up with spots.csv")
    storage = [c for c in samples.columns if c.lower().startswith("days in freezer")]
    if len(storage) != 1 or samples[storage[0]].isna().any():
        raise SystemExit("samples.csv needs one complete storage-time column")
    samples["storage_days"] = samples[storage[0]].astype(float)
    slide_median, slide_spread = samples["slide_median_log2"].to_numpy(), samples["slide_spread_log2"].to_numpy()
    return SimpleNamespace(
        samples=samples, ids=ids, spots=spots, log2=log2, centred=centred, zscore=zscore,
        slide_median=slide_median, slide_spread=slide_spread,
        controls=pd.read_csv(DATA / "controls_log2_mfi.csv"),
        usable=~spots.filter(like="flag_").any(axis=1),  # spots that no step has flagged
        # "Before" needs one cutoff for every slide: the typical slide's median plus BRIGHT typical spreads.
        raw_cut=float(np.median(slide_median) + BRIGHT * np.median(slide_spread)))


def save(fig, table, name, title, caption):
    """The title goes above the panels and the caption below. The figure is saved beside its table."""
    for ax in fig.axes:
        ax.grid(color=GRID, lw=0.6)
        ax.set_axisbelow(True)
        ax.spines[["top", "right"]].set_visible(False)
    fig.suptitle(title, x=0.01, ha="left", fontsize=12, fontweight="bold")
    fig.tight_layout()
    fig.text(0.01, -0.01, textwrap.fill(caption + " Exploratory.", int(13 * fig.get_figwidth())), fontsize=9, color=GREY, va="top")
    fig.savefig(OUT / "plots" / f"{name}.png", dpi=200, bbox_inches="tight")
    plt.close(fig)
    table.to_csv(OUT / "tables" / f"{name}.csv", index=False)
    print(f"wrote {name}")


def robust_z(values):
    gap = values - values.median()
    spread = 1.4826 * gap.abs().median()
    if not spread > 0:
        raise SystemExit("robust_z needs values with some spread")
    return gap / spread


def duplicate_pairs(spots):
    pairs = [list(i) for i in spots.groupby("clone").groups.values() if len(i) == 2]
    return [p[0] for p in pairs], [p[1] for p in pairs]


def group_sizes(samples):
    return ", ".join(f"{n} {g}" for g, n in samples["group"].value_counts().items())


def scatter(ax, x, table, column):
    """One point per slide, coloured by group."""
    for group, part in table.groupby("group"):
        ax.plot(x[part.index], part[column], MARKER[group], color=COLOUR[group], ms=5, mec="white", mew=0.5)


def flagged_spots(d):
    spots = d.spots
    reading, amount = spots["secondary_only_log2"], spots["print_amount_log2"]
    glow, thin = spots["flag_no_sample_signal"], spots["flag_low_print_amount"]
    fig, (left, right) = plt.subplots(1, 2, figsize=(12, 4.6))
    values = (2 ** reading).sort_values()
    flagged = glow[values.index].to_numpy()
    rank = np.arange(1, len(values) + 1)
    left.plot(rank[~flagged], values[~flagged], ".", color=PALE, ms=3)
    left.plot(rank[flagged], values[flagged], "o", color=ORANGE, ms=4)
    left.axhline(NO_SAMPLE_FOLD * 2 ** reading.median(), color=INK, lw=1, ls="--")
    left.set_ylim(bottom=0)
    left.set_xlabel("Protein spots, ranked by signal with no sample")
    left.set_ylabel("Signal with no sample (MFI)")
    left.set_title(f"Signal with no sample: {int(glow.sum())} of {len(spots):,} spots flagged", loc="left", fontsize=10)
    right.hist([amount[~thin], amount[thin]], bins=50, stacked=True, color=[PALE, ORANGE])
    # The true cutoff needs the raw printed-amount file, so the line sits at the highest flagged spot.
    right.axvline(amount[thin].max(), color=INK, lw=1, ls="--")
    right.set_xlabel("Protein printed on the spot (log2 MFI on the tag-stained slide)")
    right.set_ylabel("Number of spots")
    right.set_title(f"Too little protein printed: {int(thin.sum())} of {len(spots):,} spots flagged", loc="left", fontsize=10)
    table = spots[["spot_id", "gene", "flag_no_sample_signal", "flag_low_print_amount", "print_amount_log2"]].assign(no_sample_mfi=2 ** reading)
    save(fig, table, "flagged_spots", "Which spots does QC flag?",
         f"Orange: flagged. Left: signal above {NO_SAMPLE_FOLD} x the median of the one no-sample slide, with the cutoff dashed. "
         f"Right: printed amount at or below {PRINT_FOLD} x the median buffer spot on the one tag-stained slide. "
         "The dashed line there is the highest flagged spot.")


def slide_check(d):
    first, second = duplicate_pairs(d.spots)
    kept_first, kept_second = duplicate_pairs(d.spots[d.usable])
    table = d.samples[["sample_id", "group"]].copy()
    table["spread_before"] = d.slide_spread
    table["bright_spots_before"] = (d.log2 > d.raw_cut).sum().to_numpy()
    table["bright_spots_after"] = (d.zscore[d.usable] > BRIGHT).sum().to_numpy()
    table["duplicate_rho_before"] = [spearmanr(d.log2.loc[first, i], d.log2.loc[second, i])[0] for i in d.ids]
    table["duplicate_rho_after"] = [spearmanr(d.zscore.loc[kept_first, i], d.zscore.loc[kept_second, i])[0] for i in d.ids]
    panels = {  # measure: panel title, y label. Spread has no After panel, because the z score sets it to 1.
        "spread_before": ("Before: spread of protein spots", "1.4826 x MAD (log2)"),
        "bright_spots_before": (f"Before: bright spots (above {d.raw_cut:.2f} log2 MFI)", "Spots per slide"),
        "duplicate_rho_before": ("Before: agreement of duplicate spots", "Spearman rho"),
        "bright_spots_after": (f"After: bright spots (robust z above {BRIGHT})", "Spots per slide"),
        "duplicate_rho_after": ("After: agreement of duplicate spots", "Spearman rho"),
    }
    fig, axes = plt.subplots(2, 3, figsize=(12, 8), sharey="col")
    axes[1, 0].axis("off")
    x = (table["group"] != "case") + np.random.default_rng(SEED).uniform(-0.18, 0.18, len(table))  # sideways jitter only
    for ax, (measure, (title, unit)) in zip(np.delete(axes.ravel(), 3), panels.items()):
        table[f"{measure}_robust_z"] = robust_z(table[measure])
        scatter(ax, x, table, measure)
        for k, (_, part) in enumerate(table.groupby("group")):
            ax.hlines(part[measure].median(), k - 0.3, k + 0.3, color=INK, lw=1.2)
        for xi, (_, row) in zip(x, table.iterrows()):
            if abs(row[f"{measure}_robust_z"]) > LIMIT:
                ax.annotate(row["sample_id"], (xi, row[measure]), xytext=(4, 0), textcoords="offset points", fontsize=7)
        ax.set_xticks([0, 1], ["case", "control"], fontsize=8)
        ax.set_xlim(-0.6, 1.6)
        ax.set_title(title, loc="left", fontsize=10)
        ax.set_ylabel(unit, fontsize=8)
    save(fig, table, "slide_check", "Does any slide stand apart from the rest?",
         f"Point: one slide ({group_sizes(table)}). Bar: group median. A slide carries its sample number when it is more than "
         f"{LIMIT} robust SDs from the typical slide. The After panels leave out the flagged spots.")


def buffer_level(d):
    buffer = d.controls.loc[d.controls["name"] == "Buffer", d.ids]
    if buffer.empty:
        raise SystemExit("buffer_level needs the Buffer control spots")
    table = d.samples[["sample_id", "group", "storage_days"]].copy()
    for q, value in [("median", buffer.median()), ("q25", buffer.quantile(0.25)), ("q75", buffer.quantile(0.75))]:
        table[f"buffer_{q}_log2"] = value.to_numpy()
        table[f"buffer_{q}_zscore"] = (value.to_numpy() - d.slide_median) / d.slide_spread  # the same spots as robust z scores
    table["protein_median_log2"] = d.slide_median
    table["share_of_protein_spots_at_or_below_buffer"] = (d.log2 <= buffer.median()).mean().to_numpy()
    fig, (before, after) = plt.subplots(2, 1, figsize=(11, 8.4), sharex=True)
    for ax, (key, stage, unit, _) in [(before, VERSIONS[0]), (after, VERSIONS[2])]:
        for group, t in table.groupby("group"):
            rho, p = spearmanr(t["storage_days"], t[f"buffer_median_{key}"])
            ax.vlines(t["storage_days"], t[f"buffer_q25_{key}"], t[f"buffer_q75_{key}"], color=COLOUR[group], lw=1, alpha=0.4)
            ax.plot(t["storage_days"], t[f"buffer_median_{key}"], MARKER[group], color=COLOUR[group], ms=5.5, mec="white", mew=0.6,
                    label=f"buffer spots, {group} slides (n = {len(t)}): rho = {rho:.2f}, p = {p:.2g}")
        ax.set_ylabel(unit)
        ax.set_title(stage, loc="left", fontsize=10)
    before.plot(table["storage_days"], table["protein_median_log2"], "D", color=GREY, ms=3, label="protein spots, slide median")
    after.axhline(0, color=GREY, lw=1, label="protein spots, slide median (0 by construction)")
    after.set_xlabel("Storage time before the assay (days)")
    for ax in (before, after):
        ax.legend(frameon=False, fontsize=8, loc="upper left")
        ax.set_ylim(top=ax.get_ylim()[1] + 0.28 * (ax.get_ylim()[1] - ax.get_ylim()[0]))
    save(fig, table, "buffer_level", "Where do the buffer spots sit on each slide, before and after scaling?",
         f"Point: median of the slide's {len(buffer)} buffer spots. Line: 25th to 75th percentile. "
         "rho: Spearman correlation of that median with storage time.")


def dilution_series(d):
    by_type = d.controls.groupby("name")[d.ids].median()
    rows = []
    for name in by_type.index:  # a series is a spot name that starts with one of these, then its concentration
        match = re.match(r"^(human IgG|Anti-human IgG|GST)\s*([\d.]+)", name)
        if match:
            part = d.samples[["sample_id", "group", "storage_days"]].copy()
            part["series"], part["concentration"] = match[1], float(match[2])
            part["log2"] = by_type.loc[name].to_numpy()
            part["centred"] = part["log2"] - d.slide_median
            part["zscore"] = part["centred"] / d.slide_spread
            rows.append(part)
    if not rows:
        raise SystemExit("No control spot type matches a dilution series")
    table = pd.concat(rows, ignore_index=True)
    names = sorted(table["series"].unique())
    fig, axes = plt.subplots(len(names), len(VERSIONS), figsize=(16, 3.3 * len(names)), sharex=True, squeeze=False)
    for row, name in zip(axes, names):
        part = table[table["series"] == name]
        steps = sorted(part["concentration"].unique())
        for ax, (key, stage, unit, _) in zip(row, VERSIONS):
            for step in steps:
                for group, line in part[part["concentration"] == step].groupby("group"):
                    line = line.sort_values("storage_days")
                    ax.plot(line["storage_days"], line[key], "-", color=COLOUR[group], lw=0.7, alpha=0.6)
                    ax.plot(line["storage_days"], line[key], MARKER[group], color=COLOUR[group], ms=2.5)
            middles = part.groupby("concentration")[key].median()
            apart = np.diff(middles.sort_values()).min() > 0.06 * (part[key].max() - part[key].min())
            if apart:  # name each concentration at the right-hand edge when the bands do not overlap
                for step, middle in middles.items():
                    ax.text(part["storage_days"].max() + 40, middle, f"{step:g}", fontsize=7, va="center", color=GREY)
            ax.set_title(f"{name}, {stage.lower()}" + ("" if apart else " (bands overlap)"), loc="left", fontsize=10)
            ax.set_ylabel(unit, fontsize=8)
    for ax in axes[-1]:
        ax.set_xlabel("Storage time before the assay (days)")
    handles = [plt.Line2D([], [], marker=MARKER[g], color=COLOUR[g], lw=0.7, ms=4, label=f"{g} slides (n = {n})")
               for g, n in d.samples["group"].value_counts().sort_index().items()]
    fig.legend(handles=handles, loc="upper right", bbox_to_anchor=(0.99, 0.995), ncols=2, frameon=False, fontsize=8)
    save(fig, table, "dilution_series", "Do the printed dilution series read the same on every slide?",
         "Point: median of one concentration's spots on one slide. Lines join slides in order of storage time. "
         "Labels at the right: printed concentration in ng/ul, from the spot names.")


def slide_boxplots(d):
    order = d.samples.assign(slide_median=d.slide_median).sort_values(["group", "slide_median"])
    groups = order["group"].to_numpy()
    x = np.arange(len(order)) + 2 * (groups != groups[0])  # a gap between the two groups
    fig, axes = plt.subplots(len(VERSIONS), 1, figsize=(13, 10.5), sharex=True)
    tables = []
    for ax, (key, stage, unit, effect) in zip(axes, VERSIONS):
        q = getattr(d, key)[order["sample_id"]].quantile([0.05, 0.25, 0.5, 0.75, 0.95]).T
        q.columns = ["p05", "p25", "median", "p75", "p95"]
        drawn = ax.bxp([{"whislo": r.p05, "q1": r.p25, "med": r.median, "q3": r.p75, "whishi": r.p95} for r in q.itertuples()],
                       positions=x, widths=0.7, showfliers=False, showcaps=False, patch_artist=True, manage_ticks=False,
                       medianprops={"color": INK, "lw": 1.2}, whiskerprops={"color": GREY, "lw": 0.8})
        for patch, group in zip(drawn["boxes"], groups):
            patch.set(facecolor=COLOUR[group], edgecolor=COLOUR[group], alpha=0.8)
        ax.set_xticks([])
        ax.set_ylabel(unit, fontsize=9)
        ax.set_title(f"{stage}. {effect}", loc="left", fontsize=10)
        tables.append(q.round(3).reset_index(drop=True).assign(sample_id=order["sample_id"].to_numpy(), group=groups, version=key))
    axes[0].legend(handles=[plt.Rectangle((0, 0), 1, 1, color=COLOUR[g], alpha=0.8, label=f"{g} slides (n = {n})")
                            for g, n in order["group"].value_counts().sort_index().items()], frameon=False, fontsize=9, loc="upper left")
    axes[-1].set_xlabel("Slides: cases, then controls, each group in order of the slide's original median")
    table = pd.concat(tables, ignore_index=True)[["sample_id", "group", "version", "p05", "p25", "median", "p75", "p95"]]
    save(fig, table, "slide_boxplots", "How are the protein spots on each slide spread, before and after scaling?",
         f"Box: one slide's {len(d.log2):,} protein spots, quartiles with a line at the median. Whiskers: 5th to 95th percentile. "
         "The 10% of readings beyond the whiskers are not drawn. Minus slide median is slide_centred.csv. "
         "Robust z score is slide_zscore.csv.")


def known_antibodies(d):
    cfg = tomllib.loads(CONFIG.read_text(encoding="utf-8"))
    known = cfg["known_antibodies"]
    rows = []
    for path in sorted((Path(cfg["data_dir"]) / known["folder"]).glob("[A-Z]*.xlsx")):  # the pattern skips Excel lock files
        slide = pd.read_excel(path, usecols=["Name", "F635 Median"])
        slide = slide[slide["F635 Median"] > 0]
        z = robust_z(np.log2(slide["F635 Median"]))
        gene = slide["Name"].astype(str).str.split("|").str[0].str.split("_").str[0]
        ranks = z.rank(ascending=False, method="first")[gene.isin(known["targets"][path.name.split("_")[0]])].sort_values()
        if len(ranks) < 2:
            raise SystemExit(f"{path.name} has fewer than two spots for its target")
        rows.append({"slide": path.name.rsplit("_", 1)[0], "n_spots": len(slide), "best_target_rank": int(ranks.iloc[0]),
                     "next_target_rank": int(ranks.iloc[1]), "best_target_robust_z": z[ranks.index[0]],
                     "spots_above_bright": int((z > BRIGHT).sum())})
    table = pd.DataFrame(rows)
    fig, ax = plt.subplots(figsize=(10, 4.6))
    ax.plot(table["slide"], table["next_target_rank"], "o", color=BLUE, mfc="white", ms=6, label="next target spot")
    ax.plot(table["slide"], table["best_target_rank"], "o", color=BLUE, ms=6, label="best target spot")
    ax.axhline(10, color=INK, lw=1, ls="--")
    ax.set_yscale("log")
    ax.set_yticks([1, 2, 5, 10], ["1", "2", "5", "10"])
    ax.tick_params(axis="x", rotation=45)
    ax.set_ylabel("Rank on the slide (1 is the brightest spot)")
    ax.legend(frameon=False, fontsize=9, ncols=2, loc="lower right", bbox_to_anchor=(1, 1))
    save(fig, table, "known_antibodies", "Does a known antibody put its target near the top of the slide?",
         f"Point: one of {len(table)} slides run with a known antibody. Rank is by robust z score among about "
         f"{round(table['n_spots'].median(), -3):,.0f} spots, leaving out readings of 0 or less. Dashed line: rank 10. "
         "Targets are the genes named in the local config.")


def left_out(d):
    first, second = (np.array(pair) for pair in duplicate_pairs(d.spots[d.usable]))

    def agreement(readings, keep):  # Spearman rho between the two copies of each protein, on every slide
        return np.array([spearmanr(readings.loc[first[keep], i], readings.loc[second[keep], i])[0] for i in d.ids])

    def centred_within(groups):  # judged on pairs that straddle two groups, so a shared group cannot pass as agreement
        return d.log2 - d.log2.groupby(groups).transform("median"), (groups[first].to_numpy() != groups[second].to_numpy())

    tried = {"no_sample_subtracted": ("Subtract the\nno-sample slide", np.ones(len(first), bool),
                                      np.log2((2 ** d.log2).sub(2 ** d.spots["secondary_only_log2"], axis=0).clip(lower=1))),
             "print_block_centred": ("Centre each\nprint block", *centred_within(d.spots["block"])[::-1]),
             "print_amount_band_centred": ("Centre each band\nof printed amount",
                                           *centred_within(pd.qcut(d.spots["print_amount_log2"], 20, labels=False))[::-1])}
    table = d.samples[["sample_id", "group"]].copy()
    fig, ax = plt.subplots(figsize=(9, 5))
    jitter = np.random.default_rng(SEED).uniform(-0.2, 0.2, len(table))  # sideways only
    for k, (column, (label, keep, readings)) in enumerate(tried.items()):
        table[f"rho_{column}_before"] = agreement(d.log2, keep)
        table[f"rho_{column}_change"] = agreement(readings, keep) - table[f"rho_{column}_before"]
        scatter(ax, k + jitter, table, f"rho_{column}_change")
        ax.hlines(table[f"rho_{column}_change"].median(), k - 0.3, k + 0.3, color=INK, lw=1.2)
    ax.axhline(0, color=GREY, lw=1)
    ax.set_xticks(range(len(tried)), [f"{label}\n(n = {keep.sum():,} proteins)" for label, keep, _ in tried.values()])
    ax.set_ylabel("Change in agreement of duplicate spots (Spearman rho)")
    save(fig, table, "left_out", "Would a correction that QC leaves out make duplicate spots agree better?",
         f"Point: one slide ({group_sizes(table)}). Bar: median. Agreement is the Spearman rho between the two copies of n twice-printed "
         "proteins, flagged spots left out. Above 0 means the correction helps. The subtraction is in MFI and stops at 1 MFI. "
         "The two centring corrections use only proteins whose copies sit in different blocks or bands.")


def csf_igg(d):
    heavy = d.usable & (d.spots["print_amount_log2"] >= d.spots.loc[d.usable, "print_amount_log2"].quantile(0.9))
    table = d.samples[["sample_id", "group", "CSF_IgG"]].copy()
    table["heavy_spots_mean_centred_log2"] = d.centred[heavy].mean().to_numpy()
    fig, ax = plt.subplots(figsize=(9, 5))
    for group, t in table.groupby("group"):
        rho, p = spearmanr(t["CSF_IgG"], t["heavy_spots_mean_centred_log2"])
        ax.plot(t["CSF_IgG"], t["heavy_spots_mean_centred_log2"], MARKER[group], color=COLOUR[group], ms=5.5, mec="white", mew=0.6,
                label=f"{group} slides (n = {len(t)}): rho = {rho:.2f}, p = {p:.2g}")
    for _, row in table[robust_z(np.log2(table["CSF_IgG"])) > LIMIT].iterrows():
        ax.annotate(row["sample_id"], (row["CSF_IgG"], row["heavy_spots_mean_centred_log2"]), xytext=(5, 0), textcoords="offset points",
                    fontsize=7)
    ax.set_xscale("log")
    ax.xaxis.set_major_formatter("{x:g}")
    ax.xaxis.set_minor_formatter("{x:g}")
    ax.set_xlabel("CSF IgG (as recorded, log scale)")
    ax.set_ylabel("Mean signal minus slide median\non heavily printed spots (log2)")
    ax.legend(frameon=False, fontsize=8, loc="upper left")
    save(fig, table, "csf_igg", "Does binding to heavily printed spots follow a person's CSF IgG?",
         f"Point: one person. Heavily printed: the {int(heavy.sum()):,} unflagged spots in the top tenth by amount printed. "
         f"rho: Spearman correlation. Labelled: CSF IgG more than {LIMIT} robust SDs above the median, on the log scale.")


def print_amount(d):
    band = pd.qcut(d.spots["print_amount_log2"], 10, labels=False)
    no_sample = d.spots["secondary_only_log2"]
    table = pd.DataFrame({
        "group_least_to_most": range(1, 11),
        "percent_bright_before": 100 * (d.log2 > d.raw_cut).mean(axis=1).groupby(band).mean().to_numpy(),
        "percent_bright_after": 100 * (d.zscore[d.usable] > BRIGHT).mean(axis=1).groupby(band[d.usable]).mean().to_numpy(),
        "no_sample_percent_bright_before": 100 * (no_sample > d.raw_cut).groupby(band).mean().to_numpy(),
        "no_sample_percent_bright_after": 100 * (robust_z(no_sample)[d.usable] > BRIGHT).groupby(band[d.usable]).mean().to_numpy(),
    })
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.8), sharey=True)
    x = np.arange(10)
    panels = [("before", f"Before: bright is above {d.raw_cut:.2f} log2 MFI"), ("after", f"After: bright is a robust z above {BRIGHT}")]
    for ax, (when, title) in zip(axes, panels):
        ax.bar(x, table[f"percent_bright_{when}"], color=BLUE, width=0.75, label=f"slides with a sample (n = {len(d.ids)})")
        ax.plot(x, table[f"no_sample_percent_bright_{when}"], "D-", color=INK, ms=5, lw=1, label="slide with no sample (n = 1)")
        ax.set_xticks(x, ["least\nprotein"] + [""] * 8 + ["most\nprotein"])
        ax.set_xlabel("Tenths of the protein spots, by amount of protein printed")
        ax.set_title(title, loc="left", fontsize=10)
    axes[0].set_ylabel("Bright readings (%)")
    axes[0].legend(frameon=False, fontsize=9, loc="upper left")
    save(fig, table, "print_amount", "Do heavily printed spots read bright more often?",
         f"Bar: share of readings that are bright, in a tenth of the {len(d.spots):,} protein spots. The After panel leaves out the "
         "flagged spots. QC does not correct this.")


def repeatability(d):
    first, second = duplicate_pairs(d.spots)  # the same pairs before and after
    gap = np.abs(d.spots.loc[first, "print_amount_log2"].to_numpy() - d.spots.loc[second, "print_amount_log2"].to_numpy())
    unflagged = d.usable.loc[first].to_numpy() & d.usable.loc[second].to_numpy()

    def summary(bright, keep, when):
        x, y = bright.loc[first].to_numpy(), bright.loc[second].to_numpy()
        everything = np.flatnonzero(keep)
        similar, between, different = (np.flatnonzero(keep & part) for part in (gap < 0.5, (gap >= 0.5) & (gap <= 1.5), gap > 1.5))
        partner = np.random.default_rng(SEED).permutation(everything)  # each first copy meets another pair's second copy
        cases = [("All pairs", everything, everything), ("Similar\namounts", similar, similar),
                 ("Somewhat\ndifferent", between, between), ("Very\ndifferent", different, different),
                 ("Unrelated\nspots", everything, partner)]
        rows = []
        for label, mine, other in cases:
            either, both = int((x[mine] | y[other]).sum()), int((x[mine] & y[other]).sum())
            rows.append({"when": when, "pairs": label, "n_pairs": len(mine), "readings_with_either_copy_bright": either,
                         "readings_with_both_copies_bright": both, "percent_both": 100 * both / either})
        return pd.DataFrame(rows)

    parts = [summary(d.log2 > d.raw_cut, np.ones(len(first), bool), "before"), summary(d.zscore > BRIGHT, unflagged, "after")]
    titles = [f"Before: bright is above {d.raw_cut:.2f} log2 MFI", f"After: bright is a robust z above {BRIGHT}"]
    fig, axes = plt.subplots(1, 2, figsize=(14, 5), sharey=True)
    for ax, part, title in zip(axes, parts, titles):
        bars = ax.bar(range(len(part)), part["percent_both"], color=[BLUE] * 4 + [GREY], width=0.65)
        for bar, (_, row) in zip(bars, part.iterrows()):
            ax.text(bar.get_x() + bar.get_width() / 2, bar.get_height() + 1.5,
                    f"{row['percent_both']:.0f}%\n{row['readings_with_both_copies_bright']:,} of {row['readings_with_either_copy_bright']:,}",
                    ha="center", fontsize=8)
        ax.set_xticks(range(len(part)), [f"{row['pairs']}\n(n = {row['n_pairs']:,})" for _, row in part.iterrows()], fontsize=9)
        ax.set_ylim(0, 100)
        ax.set_title(title, loc="left", fontsize=10)
    axes[0].set_ylabel("Both copies bright (% of the times either was)")
    table = pd.concat(parts, ignore_index=True)
    table["pairs"] = table["pairs"].str.replace("\n", " ")
    save(fig, table, "repeatability", "When one copy of a twice-printed protein is bright, is the other copy bright too?",
         f"n: proteins printed at two spots. A time is one protein on one of the {len(d.ids)} slides. The After panel leaves out the "
         "flagged spots. Similar amounts: the two copies are printed within 1.4-fold of each other. Very different: more than "
         "2.8-fold apart. Unrelated spots: each copy paired with a copy of another protein, to show chance.")


def main():
    d = load()
    for kind in ("plots", "tables"):
        (OUT / kind).mkdir(parents=True, exist_ok=True)
    for figure in (flagged_spots, slide_check, buffer_level, dilution_series, slide_boxplots, known_antibodies, left_out, csf_igg,
                   print_amount, repeatability):
        figure(d)


if __name__ == "__main__":
    main()
