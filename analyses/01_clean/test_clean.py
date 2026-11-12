"""Run clean.py on a tiny made-up dataset. Run with: python -m pytest analyses/01_clean"""
import subprocess
import sys
from pathlib import Path

import pandas as pd
import pytest

HERE = Path(__file__).parent


def make_inputs(root, lab_rows, printed_rows=4):
    (root / "data/arrays").mkdir(parents=True)
    (root / "data/tables").mkdir()
    (root / "local").mkdir()
    head = "Block,Column,Rows,Name,ID,S_101,S_102,S_1001,Secondary,anti_gst\n"
    all_rows = ["1,1,1|2,GENEA|P1,X1.B1C1R2,5.0,6.0,7.0,4.0,9.0", "1,2,1|2,GENEA|P1-2,X2.B1C2R2,5.5,6.5,7.5,4.5,9.5",
                "1,3,1|2,Buffer,Buffer,3.0,3.1,3.2,3.3,3.4", "1,4,1|2,ND,ND,1.0,1.0,1.0,1.0,1.0"]
    (root / "data/arrays/all_log2.csv").write_text(head + "\n".join(all_rows) + "\n")
    (root / "data/arrays/kept_log2.csv").write_text(head + "\n".join(all_rows[:2]) + "\n")
    (root / "data/arrays/print_log2.csv").write_text(head + "\n".join(r[:-3] + "12.0" for r in all_rows[-printed_rows:]) + "\n")
    (root / "data/arrays/removed.csv").write_text(
        "Block,Column,Rows,Name,ID,Reason\n1,3,1|2,Buffer,Buffer,Assay_Control\n1,4,1|2,ND,ND,Sequencing_Fail\n")
    (root / "data/tables/clinical.csv").write_text("ID,status,age\n 101,Patient,30\n102,Patient,31\n1001,Healthy,32\n")
    (root / "data/tables/lab.csv").write_text("Sample,Visit,igg\n" + lab_rows)
    (root / "local/clean_inputs.toml").write_text((HERE / "clean_inputs.example.toml").read_text())


def run(root):
    return subprocess.run([sys.executable, str(HERE / "clean.py")], cwd=root, capture_output=True, text=True)


def test_builds_one_row_per_person_and_copies_values(tmp_path):
    make_inputs(tmp_path, "101a,Baseline,1.5\n101b,Followup,9.9\n102a,Baseline,2.5\n1001,Baseline,3.5\n")
    result = run(tmp_path)
    assert result.returncode == 0, result.stderr
    out = tmp_path / "data/clean/original"
    samples = pd.read_csv(out / "samples.csv", dtype=str)
    assert samples.to_dict("list") == {
        "sample_id": ["101", "102", "1001"], "group": ["case", "case", "control"],
        "array_column": ["S_101", "S_102", "S_1001"], "age": ["30", "31", "32"], "igg": ["1.5", "2.5", "3.5"]}
    readings = pd.read_csv(out / "log2_mfi.csv")
    assert readings.to_dict("list") == {"spot_id": ["X1.B1C1R2", "X2.B1C2R2"], "101": [5.0, 5.5], "102": [6.0, 6.5], "1001": [7.0, 7.5]}
    spots = pd.read_csv(out / "spots.csv")
    assert spots[["gene", "uniprot", "clone", "n_spots_gene", "n_spots_clone", "secondary_only_log2", "print_amount_log2"]].to_dict("list") == {
        "gene": ["GENEA", "GENEA"], "uniprot": ["P1", "P1-2"], "clone": ["X1", "X2"], "n_spots_gene": [2, 2],
        "n_spots_clone": [1, 1], "secondary_only_log2": [4.0, 4.5], "print_amount_log2": [12.0, 12.0]}
    controls = pd.read_csv(out / "controls_log2_mfi.csv")
    assert controls["name"].tolist() == ["Buffer"] and controls["1001"].tolist() == [3.2]


def test_stops_when_a_person_is_missing_from_a_table(tmp_path):
    make_inputs(tmp_path, "101a,Baseline,1.5\n1001,Baseline,3.5\n")
    result = run(tmp_path)
    assert result.returncode != 0 and "102" in result.stderr
    assert not (tmp_path / "data/clean/original/samples.csv").exists()


def test_stops_when_a_kept_spot_has_no_printed_amount(tmp_path):
    make_inputs(tmp_path, "101a,Baseline,1.5\n102a,Baseline,2.5\n1001,Baseline,3.5\n", printed_rows=3)
    result = run(tmp_path)
    assert result.returncode != 0 and "printed amount" in result.stderr
    assert not (tmp_path / "data/clean/original/spots.csv").exists()
