"""Print the ten pilot captures and missed directions at step 5e-6."""

from pathlib import Path
from validate_blind_motion import configurations, run
Path('target/round70').mkdir(exist_ok=True, parents=True)
for i in [0, 1, 8, 13, 21]:
    for rev in [False, True]:
        x, s = list(configurations())[i]
        row = dict(x=x, sign=s, segments=24, reverse=rev)
        try:
            run(row, Path('target/round70/test.step'))
        except Exception as e:
            print(i, rev, repr(e), flush=True)
            continue
        print(i, rev, row['ok'], row['mesh']['vertices'], row['direct']['ok'], row['direct']['shared'], row['direct']['disks'], row['rates'], flush=True)
        for q in row['probes'][::2]:
            if not q['ok']:
                print(q['name'], q.get('errors', str(q['ends'][0])[:60]), q['reference'], flush=True)
