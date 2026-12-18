"""Attach post-fit SBDB values without altering ranks."""
import sys
import tempfile
from pathlib import Path
import pandas as pd
sys.path.insert(0,'..')
from check_references import check

d=pd.read_csv('periods.csv')
with tempfile.TemporaryDirectory() as tmp:
    p=Path(tmp)
    pd.DataFrame(dict(object_key='N:'+d.number.astype(str),candidate_period_h=d.P_h)).to_csv(p/'pilot_summary.csv',index=False)
    for attempt in range(3):
        check(p)
        refs=pd.read_csv(p/'reference_comparison.csv')
        if not refs.interpretation.eq('lookup_failed').any():
            break
    assert len(refs)==len(d) and (refs.object_key=='N:'+d.number.astype(str)).all()
    for k in ['sbdb_period_h','retrieved_utc','api_version']:
        d[k]=refs.get(k)
    d['sbdb_lookup']=refs.interpretation.map({'lookup_failed':'failed','no_sbdb_period_is_not_evidence_of_novelty':'unlisted','reference_exists_not_new_by_this_check':'listed'})
    d.to_csv('periods.csv',index=False)
    print(d.sbdb_lookup.value_counts())
