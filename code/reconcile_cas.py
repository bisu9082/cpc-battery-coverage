"""Apply the name-CAS reconciliation to the extracted permeation records.

Run after build_dataset.py.  For the chart entries listed in
data/name_cas_conflicts.csv the printed name and the printed CAS number
identify different substances; the CAS number of the named substance is
written to `cas` and the number as printed is kept in `cas_printed`.
"""
import pandas as pd
d=pd.read_csv('data/suitgate_permeation.csv')
if 'cas_printed' not in d: d['cas_printed']=d['cas']
for _,r in pd.read_csv('data/name_cas_conflicts.csv').iterrows():
    m=(d.cas_printed==r.cas_printed)&(d.chemical==r.chart_name)
    assert m.sum()>0,(r.chart_name,r.cas_printed)
    d.loc[m,'cas']=r.cas_used
d.to_csv('data/suitgate_permeation.csv',index=False)
print('records',len(d),'CAS printed',d.cas_printed.nunique(),'CAS used',d.cas.nunique(),'rows changed',(d.cas!=d.cas_printed).sum())
