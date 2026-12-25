"""Merge replay outputs of disjoint node batches into one file (node lines sorted, one summary line).
usage: merge.py OUT IN1 IN2 ..."""
import sys
rows={}; meta=set()
for fn in sys.argv[2:]:
    for l in open(fn):
        if l.startswith('#'): meta.add(l)
        elif l.strip(): i=int(l.split()[0]); assert i not in rows, f"node {i} twice"; rows[i]=l
assert len(meta)==1, "the batches disagree on the summary line"
open(sys.argv[1],'w').write(''.join(rows[i] for i in sorted(rows))+meta.pop())
