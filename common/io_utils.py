from pathlib import Path
import csv, json

def ensure_outdir(outdir):
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    return out

def save_json(path, obj):
    with open(path, "w", encoding="utf-8") as f:
        json.dump(obj, f, indent=2)

def save_csv_dict_of_arrays(path, arrays):
    keys = list(arrays.keys())
    n = len(arrays[keys[0]])
    with open(path, "w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow(keys)
        for i in range(n):
            writer.writerow([arrays[k][i] for k in keys])

def save_csv_rows(path, rows, fieldnames):
    with open(path, "w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)
