import requests, pandas as pd, io, time
from pathlib import Path

for k in [80605, 104179, 159781, 190434, 194592, 1514, 1557]:
    for tag, start, end, step in [
        ("old", "2025-11-14", "2026-11-16", "3h"),
        ("new", "2026-12-25", "2028-06-01", "30m"),
    ]:
        f = Path(f"private/{k}_{tag}.txt")
        if f.exists():
            continue
        p = dict(
            COMMAND=f"{k};",
            CENTER="327",
            START_TIME=start,
            STOP_TIME=end,
            STEP_SIZE=step,
            QUANTITIES="1,4,20,21",
            CSV_FORMAT="YES",
            ANG_FORMAT="DEG",
            TIME_DIGITS="SECONDS",
        )
        try:
            a = requests.get(
                "https://ssd.jpl.nasa.gov/api/horizons.api",
                params={"format": "text", **{x: "'" + v + "'" for x, v in p.items()}},
                timeout=100,
            ).text
            assert "$$EOE" in a and str(k) in a[:400], a[:400]
            f.write_text(a)
            print(k, tag)
        except Exception as e:
            print(e)
        time.sleep(1)
