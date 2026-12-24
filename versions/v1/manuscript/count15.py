"""Check the sharp families, degree counts and edit distances on Z/15Z."""
from collections import Counter
from math import comb
from itertools import combinations

n = 15
R = range(n)
families = {}
for a in R:
    if a*a % n != 1:
        continue
    family = set()
    for mask in range(1, 1 << n):
        row = tuple((mask >> z) & 1 for z in R)
        if any(row[(1-a)*x % n] for x in R):
            continue
        if any(row[z] != row[-a*z % n] for z in R):
            continue
        family.add(tuple(tuple(row[(y-a*x) % n] for y in R) for x in R))
    families[a] = family
    print("multiplier", a, "matrices", len(family))

for a,b in combinations(families, 2):
    print("intersection", a, b, len(families[a] & families[b]))
matrices = set.union(*families.values())
assert len(matrices) == 217
example = tuple(tuple(int(x%3 != y%3 and (x+y)%5 in (0,1)) for y in R) for x in R)
assert example in families[4] and example not in families[1]
print("Example 4.8 has multiplier 4 and degree", sum(example[0]))
# For each Fourier column k, compute all the numerator polynomials
# sum_{x,y} M(x,y) z^{ky-ix} modulo Phi_15(z).
phi = [1,-1,0,1,-1,1,0,-1,1]
for M in matrices:
    E = [(x,y) for x in R for y in R if M[x][y]]
    assert all(x != y and M[y][x] for x,y in E)
    for k in R:
        occupied = 0
        for i in R:
            c = [0]*n
            for x,y in E:
                c[(k*y-i*x) % n] += 1
            for j in range(14,7,-1):
                for h,v in enumerate(phi):
                    c[j-8+h] -= c[j]*v
            occupied += any(c)
        assert occupied <= 1
print("Distinct matrices satisfying the Fourier support condition", len(matrices))

# Encode undirected edge sets in the 105 low bits of an integer.
edges = list(combinations(R, 2))
def mask_of(M):
    return sum(M[x][y] << i for i,(x,y) in enumerate(edges))

sharp = {mask_of(M) for M in matrices}
for M in matrices:
    multipliers = [a for a in families if M in families[a]]
    assert len(multipliers) == 1 + (len(set(M)) < n)
    for a in multipliers:
        assert all(M[x][y] == M[(x+1)%n][(y+a)%n] for x in R for y in R)
print("Matrices with two multipliers", sum(len(set(M)) < n for M in matrices))
degrees = Counter(sum(M[0]) for M in matrices)
for k in range(1,8):
    expected = comb(7,k)+comb(5,k)+comb(6,k)
    if k % 5 == 0:
        expected -= comb(1,k//5)
    if k % 3 == 0:
        expected -= comb(2,k//3)
    assert degrees[2*k] == expected
print("Degrees and counts", sorted(degrees.items()))

def partition(a):
    forbidden, pairs = 0, {}
    for i,(x,y) in enumerate(edges):
        z,w = (y-a*x)%n, (x-a*y)%n
        if z == w:
            forbidden |= 1 << i
        else:
            r = min(z,w)
            pairs[r] = pairs.get(r,0) | (1 << i)
    assert pairs and all(b.bit_count()==n for b in pairs.values())
    classes = [sum(1 << i for i,(x,y) in enumerate(edges)
                   if (y-a*x)%n == z) for z in R if (1+a)*z % n == 0]
    return forbidden, list(pairs.values()), classes

parts = [partition(a) for a in families if a != n-1]
def distance(g):
    costs = []
    for forbidden, pairs, classes in parts:
        counts = [(g & b).bit_count() for b in pairs]
        h = (forbidden & g).bit_count()
        costs.append(h + sum(min(c,n-c) for c in counts) + max(0,n-2*max(counts)))
    return min(costs)

def check_bound(g,D):
    for forbidden, pairs, classes in parts:
        h = (forbidden & g).bit_count()
        fixed = [2*(g & b).bit_count() for b in classes]
        counts = [(g & b).bit_count() for b in pairs]
        assert sum(fixed) == 2*h
        scaled = n*h + sum(c*(n-c) for c in fixed + counts*2)
        if scaled < n*g.bit_count():
            assert n*D <= scaled

tests = {g ^ (1 << i) for g in sharp for i in range(len(edges))}
tests.update(sharp)
tests.update(1 << i for i in range(len(edges)))
tests.update((1 << k)-1 for k in range(1,len(edges)+1))
assert 0 not in tests
for g in tests:
    D = distance(g)
    check_bound(g,D)
    assert D == min((g^f).bit_count() for f in sharp)
print("Graphs checked for edit distance", len(tests))
