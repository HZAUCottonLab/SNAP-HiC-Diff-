from pathlib import Path
import sys
import pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))


def test_primary_and_preliminary_are_kept_separate():
    from audit_cohort import class_counts
    p = pd.DataFrame(dict(point_state=["lost_in_B", "lost_in_B", "not_at_boundary"], position_state=["lost"] * 3))
    out = class_counts(p, "A_vs_B", "primary")
    row = out[(out.field == "point_state") & (out.state == "lost_in_B")].iloc[0]
    assert row["count"] == 2 and row.tier == "primary"
    assert set(out.tier) == {"primary"}
