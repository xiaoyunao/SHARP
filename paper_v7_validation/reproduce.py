"""Re-enter the uncorrected measurements, using the same machinery as E/F."""

from period import *


def main():
    if "report" not in sys.argv:
        p = pd.read_parquet("private/epochs.parquet")
        run([(k, d, m, False) for k, d in p.groupby("number") for m in ["A", "C"]], "reproduced")
    df = pd.read_csv("tables/reproduced.csv")
    b = pd.read_csv("base/fits.csv.gz")
    for mode, oldmode in [("A", "all"), ("C", "empirical")]:
        r = df[df["mode"] == mode].set_index("number")
        q = b[b["mode"] == oldmode].set_index("number").loc[r.index]
        assert len(r) == 855
        print(
            mode,
            r.selected.sum(),
            q.selected.sum(),
            "diff",
            r.index[r.selected != q.selected].tolist(),
        )
        print(
            "max freq change",
            ((24 / r.P_h - 24 / q.P_h) * r.span_d).abs().max(),
            "max gap change",
            abs(r.delta_bic_next - q.delta_bic_next).max(),
        )
        assert r.selected.equals(q.selected)


if __name__ == "__main__":
    main()
