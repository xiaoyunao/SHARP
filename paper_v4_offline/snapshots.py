import os, tarfile, hashlib, csv
from pathlib import Path
from collections import Counter

root = Path(os.environ["P"])
with open("private/refs.csv", "w") as out:
    w = csv.writer(out)
    w.writerow(["reference", "sha256", "records", "epoch", "count"])

    def inspect(label, stream):
        sha = hashlib.sha256()
        epochs = Counter()
        for line in stream:
            sha.update(line)
            epoch = line[81:89] if label == "MPC" else line[106:114]
            epochs[epoch.decode().strip()] += 1
        for k, n in epochs.most_common():
            w.writerow([label, sha.hexdigest(), sum(epochs.values()), k, n])

    with tarfile.open(os.environ["HISTORIC"]) as tar:
        for info in tar:
            if info.name.endswith("known_asteroid/astorb.dat") and info.isfile():
                inspect("archive_ASTORB", tar.extractfile(info))
                break
    for label, file in [
        ("prior_ASTORB", "v2/runtime/reference_updates/previous/astorb.dat"),
        ("latest_ASTORB", "known_asteroid/astorb.dat"),
        ("MPC", "v2/runtime/extra_references/Soft00Cmt.txt"),
    ]:
        with open(root / file, "rb") as f:
            inspect(label, f)
    for label, file in [
        ("station_327", root / "v2/runtime/extra_references/satellites.npz"),
        ("historical_327", Path("private/sats/satellites.npz")),
    ]:
        import numpy as np

        with np.load(file) as db:
            w.writerow(
                [
                    label,
                    hashlib.sha256(file.read_bytes()).hexdigest(),
                    len(db["ids"]),
                    str(db["start"]) + ".." + str(db["stop"]),
                    len(db["ids"]),
                ]
            )
