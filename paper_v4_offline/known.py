import pandas as pd

a = pd.read_parquet(
    "../paper_revision_20261115/inputs/known_mask15.parquet",
    columns=["night", "source_file", "obj_id", "asteroid_number", "asteroid_name"],
)
a["name"] = (
    a.asteroid_number.fillna("").replace("", None).fillna(a.asteroid_name.str.strip())
)
a["member"] = a.source_file + ":" + a.obj_id.astype(int).astype(str)
a[["night", "member", "name"]].to_csv("private/known.csv.gz", index=False)
