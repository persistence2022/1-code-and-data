from pathlib import Path
import argparse
import numpy as np
import pandas as pd


def compare(source, output):
    df = pd.read_csv(source / "selection_pairs.csv", float_precision="round_trip")
    assert len(df) == 4104 and not df.duplicated(["Geometry", "id"]).any()
    np.testing.assert_allclose(df.D4, df.Truth, rtol=1e-12, atol=0)
    assert (df.Dexpanded >= df.D4).all() and (df.D4 > 0).all()
    assert df.groupby("Geometry")[["top_D4", "top_Dexpanded"]].sum().eq(86).all().all()
    rows = []
    for name, subset in (("All", df), ("D4", df[df.top_D4]), ("D18", df[df.top_Dexpanded])):
        local = subset.Covariance / subset.D4 - 1
        gap = 1 - subset.D4 / subset.Dexpanded
        combined = subset.Covariance / subset.Dexpanded - 1
        np.testing.assert_allclose((1 + local) * (1 - gap) - 1, combined, rtol=0, atol=1e-14)
        for level in (0.02, 0.05, 0.10):
            under = combined < -level
            within = local.abs() <= level
            rows.append(dict(Ranking=name, Threshold=level, Pairs=len(subset),
                             Records=subset.id.nunique(), MedianSignedError=combined.median(),
                             LocalOutside=int((~within).sum()), SpatialAbove=int((gap > level).sum()),
                             CombinedUnder=int(under.sum()), CombinedOver=int((combined > level).sum()),
                             UnderWithLocalWithin=int((under & within).sum()),
                             DistinctRecordsUnderWithLocalWithin=subset.loc[under & within, "id"].nunique(),
                             UnderWithSpatialWithin=int((under & (gap <= level)).sum()),
                             SpatialAboveWithoutUnder=int((~under & (gap > level)).sum())))
    output.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).to_csv(output / "combined_errors.csv", index=False, lineterminator="\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Compare the covariance estimate over four sites with both direct peak searches.")
    parser.add_argument("--source", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    compare(args.source, args.output)
