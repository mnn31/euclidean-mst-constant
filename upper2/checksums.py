"""Check files against their SHA-256.
No arguments: every file listed in SHA256SUMS (same as `sha256sum -c SHA256SUMS`).
Argument `search.txt`: the unpacked search file against search.txt.sha256."""
import hashlib, sys
def load(fn):
    want={}
    for l in open(fn):
        h,n=l.split(); want[n.lstrip('*')]=h
    return want
if sys.argv[1:]==['search.txt']: want=load('search.txt.sha256')
elif not sys.argv[1:]: want=load('SHA256SUMS')
else: sys.exit("usage: checksums.py [search.txt]")
for n in want:
    got=hashlib.sha256(open(n,'rb').read()).hexdigest()
    if got!=want[n]: sys.exit(f"checksum MISMATCH: {n}")
print(f"checksums ok ({len(want)} files)")
