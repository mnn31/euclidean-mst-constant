"""Compare the 128 values of W from the two programs (units 2^-62 and 2^-60)."""
a={int(l.split()[0]):int(l.split()[1])/2**62 for l in open('../expected/replay_full.txt') if l.strip() and l[0]!='#'}
b={int(l.split()[0]):int(l.split()[1])/2**60 for l in open('expected_w.txt')}
assert sorted(a)==sorted(b)==list(range(1,129))
print('largest difference between the two programs over 128 nodes: %.1e'%max(abs(a[i]-b[i]) for i in a))
