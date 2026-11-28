"""Final selection for attempt 2: keep every tier-1/2 evidence gene, fill the rest by score, order by score."""
import os, pandas as pd
HD = os.path.expanduser('~/mnt/Helical')
d = pd.read_csv(f'{HD}/ranking_full.csv', index_col=0)
d = d[~d.index.duplicated()]
must = d[d.tier.isin([1, 2])]
fill = d[~d.index.isin(must.index)].head(100 - len(must))
top = pd.concat([must, fill]).sort_values('score', ascending=False)
top['rank'] = range(1, 101)
top.reset_index().rename(columns={'index': 'gene'})[['rank', 'gene']].to_csv(f'{HD}/submission/attempt2_top100.csv', index=False)
