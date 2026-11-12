# Clean dataset

Join the array readings to the sample tables and write the shared CSVs to `data/clean/<dataset>/`.

```sh
python analyses/01_clean/clean.py --dataset original
```

The script reads the file names, ID columns and expected group sizes from `local/clean_inputs.toml`, which is not committed. `clean_inputs.example.toml` shows the format. Values are copied, never changed. The run stops if any table does not have exactly one row per array sample.

| File | Contents |
| --- | --- |
| `spots.csv` | One row per protein spot: gene, UniProt ID, clone, position, reading on the no-sample array, printed amount |
| `log2_mfi.csv` | Log2 signal, one row per spot and one column per sample |
| `controls_log2_mfi.csv` | The same readings for the control spots |
| `samples.csv` | One row per person: group, clinical, antibody and albumin, storage time, cytokines |

Test on made-up data with `python -m pytest analyses/01_clean`.

Done when: everyone reads the same files.
