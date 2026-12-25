"""Count frame overlap and separate identities, detections and path memberships."""

from collections import Counter, defaultdict
from pathlib import Path
import csv, json
from statistics import median


def census():
    groups = defaultdict(lambda: (Counter(), set(), Counter()))
    for p in sorted(Path("private/graph").glob("*.json")):
        graph = json.loads(p.read_bytes())
        reverse = json.loads((Path("private/geometry") / p.name).read_bytes())["votes"]
        for r in graph["links"]:
            assert r["candidate"] == (r["fit_ok"] and r["known_members"] == 0)
            assert not (r["known_members"] and not r["fit_ok"])
            stage = (
                "unidentified"
                if r["candidate"]
                else "known_member" if r["known_members"] else "orbit_fit_failed"
            )
            labels = ["all_eligible", stage]
            if r["known_members"]:
                labels.append(
                    "every_member_matched"
                    if r["known_members"] == len(r["seq"])
                    else "partial_member_match"
                )
            if reverse[r["hash"]]["test"] == "R":
                labels.append("reverse_all")
                if r["candidate"]:
                    labels.append("reverse_unidentified")
            for label in labels:
                frames, points, lengths = groups[label]
                lengths[len(r["seq"])] += 1
                for f, i in r["seq"]:
                    frames[p.stem, f] += 1
                    points.add((p.stem, f, i))
    cols = [
        "all_eligible",
        "known_member",
        "orbit_fit_failed",
        "unidentified",
        "every_member_matched",
        "partial_member_match",
        "reverse_all",
        "reverse_unidentified",
    ]
    a, k, o, u = [groups[s][0].keys() for s in cols[:4]]
    assert a == k | o | u and len(u & k) == 12178 and len(a - u) == 28673
    assert len(a) == 41370 and len(u) == 12697
    for key in cols:
        f, p, l = groups[key]
        assert sum(n * count for n, count in l.items()) == sum(f.values())
        yield dict(
            scope=key,
            links=sum(l.values()),
            three_points=l[3],
            member_visits=sum(f.values()),
            distinct_detections=len(p),
            distinct_frames=len(f),
            frames_shared_with_unidentified=len(f.keys() & u),
            frames_with_multiple_links=sum(v > 1 for v in f.values()),
            median_links_per_frame=median(f.values()),
            mean_links_per_frame=round(sum(f.values()) / len(f), 4),
        )


if __name__ == "__main__":
    records = list(census())
    dest = Path("release/population.csv")
    dest.parent.mkdir(exist_ok=True)
    with dest.open("w") as f:
        writer = csv.DictWriter(f, fieldnames=list(records[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)
    print(dest.read_text())
