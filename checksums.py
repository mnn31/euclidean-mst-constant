"""Check files against SHA256SUMS. With no arguments: every file listed except the decompressed ones;
with arguments: only those files."""
import hashlib, sys
want={}
for l in open('SHA256SUMS'):
    h,n=l.split(); want[n.lstrip('*')]=h
names=sys.argv[1:] or [n for n in want if n not in ('search.txt','search_eriksson.txt')]
for n in names:
    got=hashlib.sha256(open(n,'rb').read()).hexdigest()
    if got!=want[n]: sys.exit(f"checksum MISMATCH: {n}")
print(f"checksums ok ({len(names)} files)")
