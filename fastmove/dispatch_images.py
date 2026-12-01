"""Submit ready Slurm image tasks while keeping the total active array bounded."""
from __future__ import annotations

import argparse
from pathlib import Path
import subprocess
from time import strftime
from uuid import uuid4

from inventory import save_json


def main():
    p = argparse.ArgumentParser()
    p.add_argument("run", type=Path)
    p.add_argument("--parallel", type=int, default=12)
    p.add_argument("--batch-name", default="fastmove-images")
    a = p.parse_args()
    product_dir = a.run / "products" / "nightly"
    product_dir.mkdir(parents=True, exist_ok=True)
    pending = subprocess.run(["squeue", "-h", "-n", a.batch_name, "-o", "%i"], check=True,
                             text=True, capture_output=True).stdout.strip()
    if pending:
        print("image array active", pending.splitlines()[0])
        return
    scheduled = []
    for path in sorted((a.run/"exact").glob("????????.json")):
        target = product_dir/path.name
        if target.exists():
            continue
        if path.stat().st_size <= 2:
            save_json(target, dict(night=path.stem, accepted=[], audit=[], counts={}))
        else:
            scheduled.append(path.stem)
    if not scheduled:
        print("no newly ready image nights")
        return
    list_path = a.run/f"image_nights_{strftime('%Y%m%d_%H%M%S')}_{uuid4().hex[:6]}.txt"
    list_path.write_text("\n".join(scheduled)+"\n")
    proc = subprocess.run(["sbatch", "--parsable", "-J", a.batch_name, "-c", "1", "--mem=4G", "--nice=100",
                           "-t", "01:25:00", "--array", f"0-{len(scheduled)-1}%{a.parallel}", "-o",
                           "logs/images-%A_%a.log", "batch.sh", "image", str(a.run), str(list_path)],
                          check=True,text=True,capture_output=True)
    job = proc.stdout.strip()
    with (a.run/"image_jobs.tsv").open("a") as handle:
        handle.write(f"{job}\t{list_path}\t{len(scheduled)}\n")
    print("submitted", job, len(scheduled), "nights", "parallel", a.parallel)


if __name__ == "__main__":
    main()
