"""Build data/clean/<dataset>/ from the raw files named in local/clean_inputs.toml.

Values are copied, never changed. Any mismatch between tables stops the run.
"""
import argparse
import re
import tomllib
from pathlib import Path

import pandas as pd

POSITION = ["Block", "Column", "Rows"]


def read_table(path, **kwargs):
    if path.suffix == ".sav":
        import pyreadstat
        return pyreadstat.read_sav(path, apply_value_formats=True)[0]
    if path.suffix in (".xlsx", ".xls"):
        return pd.read_excel(path)
    return pd.read_csv(path, encoding="latin-1", **kwargs)


def sample_id(value):
    """'101a', ' 101' and 101.0 all become '101'."""
    found = re.search(r"\d+", str(value))
    if not found:
        raise SystemExit(f"No sample number in {value!r}")
    return found.group()


def clean_arrays(cfg, data_dir):
    a = cfg["arrays"]
    kept = read_table(data_dir / a["filtered_log2"])
    everything = read_table(data_dir / a["all_spots_log2"])
    removed = read_table(data_dir / a["removed"])
    printed = read_table(data_dir / a["print_amount_log2"])

    columns = {c: m.group(1) for c in kept.columns if (m := re.match(cfg["sample_column"], c))}
    if len(set(columns.values())) != len(columns):
        raise SystemExit("Two array columns map to the same sample ID")
    if len(kept) != len(everything) - len(removed):
        raise SystemExit("Kept spots do not equal all spots minus removed spots")
    if kept["ID"].duplicated().any() or kept[list(columns)].isna().any().any():
        raise SystemExit("Duplicate spot IDs or missing readings in the kept spots")

    name = kept["Name"].str.replace("\xa0", " ").str.strip()
    spots = pd.DataFrame({
        "spot_id": kept["ID"],
        "name": name,
        "gene": name.str.split("|").str[0],
        "uniprot": name.str.split("|").str[1],
        "clone": kept["ID"].str.split(".").str[0],
        "block": kept["Block"], "column": kept["Column"], "rows": kept["Rows"],
        "secondary_only_log2": kept[a["secondary_column"]],
        "print_amount_log2": kept[POSITION].merge(printed, on=POSITION, how="left", validate="1:1")[a["print_column"]],
    })
    if spots["print_amount_log2"].isna().any():
        raise SystemExit("A kept spot has no printed amount")
    spots["n_spots_gene"] = spots.groupby("gene")["gene"].transform("size")
    spots["n_spots_clone"] = spots.groupby("clone")["clone"].transform("size")

    readings = kept[["ID", *columns]].rename(columns={"ID": "spot_id", **columns})

    is_control = removed["Reason"] == a["control_reason"]
    controls = removed.loc[is_control, POSITION].merge(everything, on=POSITION, how="left", validate="1:1")
    if controls[list(columns)].isna().any().any():
        raise SystemExit("A control spot has no readings")
    controls = controls.rename(columns={
        "Name": "name", "Block": "block", "Column": "column", "Rows": "rows",
        a["secondary_column"]: "secondary_only_log2", **columns})
    controls["name"] = controls["name"].str.replace("\xa0", " ").str.strip()
    controls = controls[["name", "block", "column", "rows", "secondary_only_log2", *columns.values()]]

    array_columns = pd.DataFrame({"sample_id": list(columns.values()), "array_column": list(columns)})
    return spots, readings, controls, array_columns


def clean_samples(cfg, data_dir, array_columns):
    samples = array_columns
    for t in cfg["tables"]:
        table = read_table(data_dir / t["path"])
        if "filter" in t:
            table = table[table[t["filter"]["column"]] == t["filter"]["equals"]]
        table = table.assign(sample_id=table[t["id"]].map(sample_id)).drop(columns=t["id"])
        if t["name"] == cfg["group"]["table"]:
            group = table[cfg["group"]["column"]].astype(str).map(cfg["group"]["map"])
            table = table.drop(columns=cfg["group"]["column"]).assign(group=group)
        table = table.drop(columns=t.get("drop", []))
        if "keep" in t:
            table = table[["sample_id", *[c for c in table.columns if re.search(t["keep"], c)]]]
        if set(table["sample_id"]) != set(samples["sample_id"]) or table["sample_id"].duplicated().any():
            odd = sorted(set(table["sample_id"]) ^ set(samples["sample_id"]))
            raise SystemExit(f"Table '{t['name']}' does not have exactly one row per array sample. Differences: {odd}")
        clash = set(table.columns) & set(samples.columns) - {"sample_id"}
        if clash:
            raise SystemExit(f"Table '{t['name']}' repeats columns already present: {sorted(clash)}")
        samples = samples.merge(table, on="sample_id", validate="1:1")

    if samples["group"].isna().any():
        raise SystemExit("A sample has no group")
    counts = samples["group"].value_counts().to_dict()
    if len(samples) != cfg["expect_people"] or counts != cfg["expect_groups"]:
        raise SystemExit(f"Expected {cfg['expect_people']} people in {cfg['expect_groups']}, found {len(samples)} in {counts}")
    first = ["sample_id", "group", "array_column"]
    return samples[first + [c for c in samples.columns if c not in first]]


README = """Cleaned dataset. Built by analyses/01_clean/clean.py. Values are copied from the raw files, never changed.

spots.csv               one row per protein spot kept by the array company: gene, UniProt ID, clone, position,
                        reading on the no-sample array, printed amount, and how many spots share its gene and clone
log2_mfi.csv            log2 signal, one row per spot (spot_id) and one column per sample (sample_id)
controls_log2_mfi.csv   the same readings for the control spots, which are not in spots.csv
samples.csv             one row per person: group, clinical, antibody and albumin, storage time, cytokines

Read sample_id and the sample column names as text. Do not save these files from Excel.
"""


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dataset", default="original")
    parser.add_argument("--config", default="local/clean_inputs.toml")
    parser.add_argument("--out", default="data/clean")
    args = parser.parse_args()
    cfg = tomllib.loads(Path(args.config).read_text(encoding="utf-8"))
    data_dir = Path(cfg["data_dir"])

    spots, readings, controls, array_columns = clean_arrays(cfg, data_dir)
    samples = clean_samples(cfg, data_dir, array_columns)

    out = Path(args.out) / args.dataset
    out.mkdir(parents=True, exist_ok=True)
    for name, table in [("spots", spots), ("log2_mfi", readings), ("controls_log2_mfi", controls), ("samples", samples)]:
        table.to_csv(out / f"{name}.csv", index=False, encoding="utf-8")
        print(f"{name}.csv: {len(table)} rows, {table.shape[1]} columns")
    (out / "README.txt").write_text(README, encoding="utf-8")


if __name__ == "__main__":
    main()
