### Дерево задач с Розалинда

# Задача 1
with open("rosalind_dna.txt") as f:
    s = f.read().strip()
print(s.count("A"), s.count("C"), s.count("G"), s.count("T"))

# Задача 2
with open("rosalind_rna.txt") as f:
    s = f.read().strip()
print(s.replace("T", "U"))

# Задача 3
with open("rosalind_revc.txt") as f:
    s = f.read().strip()
print(s.translate(str.maketrans("ACGT", "TGCA"))[::-1])

# Задача 4
with open("rosalind_fib.txt") as f:
    n, k = map(int, f.read().split())
a, b = 1, 1
for _ in range(n - 2):
    a, b = b, b + k * a
print(b if n >= 2 else 1)

# Задача 5
with open("rosalind_gc.txt") as f:
    raw = f.read().strip().split(">")[1:]
best_id, best_gc = "", -1.0
for block in raw:
    lines = block.splitlines()
    seq_id = lines[0].strip()
    seq = "".join(lines[1:])
    gc = (seq.count("G") + seq.count("C")) / len(seq) * 100
    if gc > best_gc:
        best_id, best_gc = seq_id, gc
print(best_id)
print(f"{best_gc:.6f}")

# Задача 6
with open("rosalind_hamm.txt") as f:
    s, t = f.read().splitlines()[:2]
print(sum(a != b for a, b in zip(s, t)))

# Задача 7
with open("rosalind_iprb.txt") as f:
    k, m, n = map(int, f.read().split())
total = k + m + n
recessive = (n * (n - 1) + 0.25 * m * (m - 1) + m * n) / (total * (total - 1))
print(1 - recessive)

# Задача 8
with open("rosalind_prot.txt") as f:
    s = f.read().strip()
codons = {
    "UUU": "F",
    "CUU": "L",
    "AUU": "I",
    "GUU": "V",
    "UUC": "F",
    "CUC": "L",
    "AUC": "I",
    "GUC": "V",
    "UUA": "L",
    "CUA": "L",
    "AUA": "I",
    "GUA": "V",
    "UUG": "L",
    "CUG": "L",
    "AUG": "M",
    "GUG": "V",
    "UCU": "S",
    "CCU": "P",
    "ACU": "T",
    "GCU": "A",
    "UCC": "S",
    "CCC": "P",
    "ACC": "T",
    "GCC": "A",
    "UCA": "S",
    "CCA": "P",
    "ACA": "T",
    "GCA": "A",
    "UCG": "S",
    "CCG": "P",
    "ACG": "T",
    "GCG": "A",
    "UAU": "Y",
    "CAU": "H",
    "AAU": "N",
    "GAU": "D",
    "UAC": "Y",
    "CAC": "H",
    "AAC": "N",
    "GAC": "D",
    "UAA": "*",
    "CAA": "Q",
    "AAA": "K",
    "GAA": "E",
    "UAG": "*",
    "CAG": "Q",
    "AAG": "K",
    "GAG": "E",
    "UGU": "C",
    "CGU": "R",
    "AGU": "S",
    "GGU": "G",
    "UGC": "C",
    "CGC": "R",
    "AGC": "S",
    "GGC": "G",
    "UGA": "*",
    "CGA": "R",
    "AGA": "R",
    "GGA": "G",
    "UGG": "W",
    "CGG": "R",
    "AGG": "R",
    "GGG": "G",
}
res = []
for i in range(0, len(s) - 2, 3):
    aa = codons[s[i : i + 3]]
    if aa == "*":
        break
    res.append(aa)
print("".join(res))

# Задача 9
with open("rosalind_subs.txt") as f:
    s, t = f.read().splitlines()[:2]
print(*[i + 1 for i in range(len(s) - len(t) + 1) if s[i : i + len(t)] == t])

# Задача 10
with open("rosalind_cons.txt") as f:
    raw = f.read().strip().split(">")[1:]
seqs = ["".join(b.splitlines()[1:]) for b in raw]
length = len(seqs[0])
profile = {b: [0] * length for b in "ACGT"}
for seq in seqs:
    for i, ch in enumerate(seq):
        profile[ch][i] += 1
consensus = "".join(max("ACGT", key=lambda b: profile[b][i]) for i in range(length))
print(consensus)
for b in "ACGT":
    print(f"{b}:", *profile[b])

# Задача 11
with open("rosalind_fibd.txt") as f:
    n, m = map(int, f.read().split())
ages = [1] + [0] * (m - 1)
for _ in range(n - 1):
    ages = [sum(ages[1:])] + ages[:-1]
print(sum(ages))

# Задача 12
import math

with open("rosalind_pmch.txt") as f:
    seq = "".join(f.read().strip().splitlines()[1:])
print(math.factorial(seq.count("A")) * math.factorial(seq.count("C")))

# Задача 13
with open("rosalind_grph.txt") as f:
    raw = f.read().strip().split(">")[1:]
records = [(b.splitlines()[0].strip(), "".join(b.splitlines()[1:])) for b in raw]
for id1, s1 in records:
    for id2, s2 in records:
        if id1 != id2 and s1[-3:] == s2[:3]:
            print(id1, id2)

# Задача 14
with open("rosalind_lcsm.txt") as f:
    raw = f.read().strip().split(">")[1:]
seqs = ["".join(b.splitlines()[1:]) for b in raw]
base = min(seqs, key=len)
lo, hi, best = 1, len(base), ""
while lo <= hi:
    mid = (lo + hi) // 2
    found = ""
    for i in range(len(base) - mid + 1):
        sub = base[i : i + mid]
        if all(sub in s for s in seqs):
            found = sub
            break
    if found:
        best = found
        lo = mid + 1
    else:
        hi = mid - 1
print(best)

# Задача 15
import itertools

with open("rosalind_perm.txt") as f:
    n = int(f.read().strip())
perms = list(itertools.permutations(range(1, n + 1)))
print(len(perms))
for p in perms:
    print(*p)

# Задача 16
with open("rosalind_tran.txt") as f:
    raw = f.read().strip().split(">")[1:]
s1, s2 = ["".join(b.splitlines()[1:]) for b in raw]
ts_pairs = {("A", "G"), ("G", "A"), ("C", "T"), ("T", "C")}
ts = tv = 0
for a, b in zip(s1, s2):
    if a != b:
        if (a, b) in ts_pairs:
            ts += 1
        else:
            tv += 1
print(ts / tv)

# Задача 17
from collections import Counter

with open("rosalind_corr.txt") as f:
    raw = f.read().strip().split(">")[1:]
reads = ["".join(b.splitlines()[1:]) for b in raw]
tr = str.maketrans("ACGT", "TGCA")
revc = lambda s: s.translate(tr)[::-1]
counts = Counter(reads)
correct, incorrect = set(), []
for r in reads:
    rc = revc(r)
    total = counts[r] if r == rc else counts[r] + counts[rc]
    if total >= 2:
        correct.add(r)
        correct.add(rc)
    else:
        incorrect.append(r)
for bad in incorrect:
    for good in correct:
        if sum(a != b for a, b in zip(bad, good)) == 1:
            print(f"{bad}->{good}")
            break

# Задача 18
with open("rosalind_pdst.txt") as f:
    raw = f.read().strip().split(">")[1:]
seqs = ["".join(b.splitlines()[1:]) for b in raw]
length = len(seqs[0])
for s1 in seqs:
    print(*[f"{sum(a != b for a, b in zip(s1, s2)) / length:.5f}" for s2 in seqs])

# Задача 19
with open("rosalind_iev.txt") as f:
    nums = list(map(int, f.read().split()))
weights = [1.0, 1.0, 1.0, 0.75, 0.5, 0.0]
print(2 * sum(n * w for n, w in zip(nums, weights)))

# Задача 20
import math

with open("rosalind_lia.txt") as f:
    k, n_min = map(int, f.read().split())
total = 2**k
print(
    sum(
        math.comb(total, i) * (0.25**i) * (0.75 ** (total - i))
        for i in range(n_min, total + 1)
    )
)

# Задача 21
import math

with open("rosalind_prob.txt") as f:
    lines = f.read().strip().splitlines()
s = lines[0].strip()
gcs = map(float, lines[1].split())
gc_cnt = s.count("G") + s.count("C")
at_cnt = s.count("A") + s.count("T")
print(
    *[
        f"{gc_cnt * math.log10(g / 2) + at_cnt * math.log10((1 - g) / 2):.3f}"
        for g in gcs
    ]
)

# Задача 22
with open("rosalind_tree.txt") as f:
    lines = [ln.strip() for ln in f if ln.strip()]
n = int(lines[0])
print((n - 1) - (len(lines) - 1))

# Задача 23
import re
import urllib.request

with open("rosalind_mprt.txt") as f:
    ids = [ln.strip() for ln in f if ln.strip()]
pattern = re.compile(r"(?=(N[^P][ST][^P]))")
for raw_id in ids:
    uid = raw_id.split("_")[0]
    url = f"https://rest.uniprot.org/uniprotkb/{uid}.fasta"
    with urllib.request.urlopen(url) as resp:
        fasta = resp.read().decode("utf-8")
    seq = "".join(fasta.strip().splitlines()[1:])
    hits = [m.start() + 1 for m in pattern.finditer(seq)]
    if hits:
        print(raw_id)
        print(*hits)

# Задача 24
with open("rosalind_mrna.txt") as f:
    p = f.read().strip()
counts = {
    "F": 2,
    "L": 6,
    "S": 6,
    "Y": 2,
    "C": 2,
    "W": 1,
    "P": 4,
    "H": 2,
    "Q": 2,
    "R": 6,
    "I": 3,
    "M": 1,
    "T": 4,
    "N": 2,
    "K": 2,
    "V": 4,
    "A": 4,
    "D": 2,
    "E": 2,
    "G": 4,
}
res = 3
for aa in p:
    res = (res * counts[aa]) % 1_000_000
print(res)

# Задача 25
with open("rosalind_orf.txt") as f:
    dna = "".join(f.read().strip().splitlines()[1:])
codons = {
    "UUU": "F",
    "CUU": "L",
    "AUU": "I",
    "GUU": "V",
    "UUC": "F",
    "CUC": "L",
    "AUC": "I",
    "GUC": "V",
    "UUA": "L",
    "CUA": "L",
    "AUA": "I",
    "GUA": "V",
    "UUG": "L",
    "CUG": "L",
    "AUG": "M",
    "GUG": "V",
    "UCU": "S",
    "CCU": "P",
    "ACU": "T",
    "GCU": "A",
    "UCC": "S",
    "CCC": "P",
    "ACC": "T",
    "GCC": "A",
    "UCA": "S",
    "CCA": "P",
    "ACA": "T",
    "GCA": "A",
    "UCG": "S",
    "CCG": "P",
    "ACG": "T",
    "GCG": "A",
    "UAU": "Y",
    "CAU": "H",
    "AAU": "N",
    "GAU": "D",
    "UAC": "Y",
    "CAC": "H",
    "AAC": "N",
    "GAC": "D",
    "UAA": "*",
    "CAA": "Q",
    "AAA": "K",
    "GAA": "E",
    "UAG": "*",
    "CAG": "Q",
    "AAG": "K",
    "GAG": "E",
    "UGU": "C",
    "CGU": "R",
    "AGU": "S",
    "GGU": "G",
    "UGC": "C",
    "CGC": "R",
    "AGC": "S",
    "GGC": "G",
    "UGA": "*",
    "CGA": "R",
    "AGA": "R",
    "GGA": "G",
    "UGG": "W",
    "CGG": "R",
    "AGG": "R",
    "GGG": "G",
}
rc = dna.translate(str.maketrans("ACGT", "TGCA"))[::-1]
proteins = set()
for strand in (dna.replace("T", "U"), rc.replace("T", "U")):
    for i in range(len(strand) - 2):
        if strand[i : i + 3] == "AUG":
            prot = []
            for j in range(i, len(strand) - 2, 3):
                aa = codons[strand[j : j + 3]]
                if aa == "*":
                    proteins.add("".join(prot))
                    break
                prot.append(aa)
for p in proteins:
    print(p)

# Задача 26
with open("rosalind_prtm.txt") as f:
    p = f.read().strip()
masses = {
    "A": 71.03711,
    "C": 103.00919,
    "D": 115.02694,
    "E": 129.04259,
    "F": 147.06841,
    "G": 57.02146,
    "H": 137.05891,
    "I": 113.08406,
    "K": 128.09496,
    "L": 113.08406,
    "M": 131.04049,
    "N": 114.04293,
    "P": 97.05276,
    "Q": 128.05858,
    "R": 156.10111,
    "S": 87.03203,
    "T": 101.04768,
    "V": 99.06841,
    "W": 186.07931,
    "Y": 163.06333,
}
print(f"{sum(masses[aa] for aa in p):.3f}")

# Задача 27
with open("rosalind_splc.txt") as f:
    raw = f.read().strip().split(">")[1:]
seqs = ["".join(b.splitlines()[1:]) for b in raw]
dna = seqs[0]
for intron in seqs[1:]:
    dna = dna.replace(intron, "")
rna = dna.replace("T", "U")
codons = {
    "UUU": "F",
    "CUU": "L",
    "AUU": "I",
    "GUU": "V",
    "UUC": "F",
    "CUC": "L",
    "AUC": "I",
    "GUC": "V",
    "UUA": "L",
    "CUA": "L",
    "AUA": "I",
    "GUA": "V",
    "UUG": "L",
    "CUG": "L",
    "AUG": "M",
    "GUG": "V",
    "UCU": "S",
    "CCU": "P",
    "ACU": "T",
    "GCU": "A",
    "UCC": "S",
    "CCC": "P",
    "ACC": "T",
    "GCC": "A",
    "UCA": "S",
    "CCA": "P",
    "ACA": "T",
    "GCA": "A",
    "UCG": "S",
    "CCG": "P",
    "ACG": "T",
    "GCG": "A",
    "UAU": "Y",
    "CAU": "H",
    "AAU": "N",
    "GAU": "D",
    "UAC": "Y",
    "CAC": "H",
    "AAC": "N",
    "GAC": "D",
    "UAA": "*",
    "CAA": "Q",
    "AAA": "K",
    "GAA": "E",
    "UAG": "*",
    "CAG": "Q",
    "AAG": "K",
    "GAG": "E",
    "UGU": "C",
    "CGU": "R",
    "AGU": "S",
    "GGU": "G",
    "UGC": "C",
    "CGC": "R",
    "AGC": "S",
    "GGC": "G",
    "UGA": "*",
    "CGA": "R",
    "AGA": "R",
    "GGA": "G",
    "UGG": "W",
    "CGG": "R",
    "AGG": "R",
    "GGG": "G",
}
res = []
for i in range(0, len(rna) - 2, 3):
    aa = codons[rna[i : i + 3]]
    if aa == "*":
        break
    res.append(aa)
print("".join(res))

# Задача 28
with open("rosalind_trie.txt") as f:
    words = [ln.strip() for ln in f if ln.strip()]
trie = {1: {}}
next_id = 2
for w in words:
    node = 1
    for ch in w:
        if ch not in trie[node]:
            trie[node][ch] = next_id
            trie[next_id] = {}
            print(node, next_id, ch)
            next_id += 1
        node = trie[node][ch]

# Задача 29
with open("rosalind_revp.txt") as f:
    s = "".join(f.read().strip().splitlines()[1:])
tr = str.maketrans("ACGT", "TGCA")
for i in range(len(s)):
    for length in range(4, 13, 2):
        if i + length <= len(s):
            sub = s[i : i + length]
            if sub == sub.translate(tr)[::-1]:
                print(i + 1, length)

# Задача 30
with open("rosalind_kmp.txt") as f:
    s = "".join(f.read().strip().splitlines()[1:])
pi = [0] * len(s)
j = 0
for i in range(1, len(s)):
    while j > 0 and s[i] != s[j]:
        j = pi[j - 1]
    if s[i] == s[j]:
        j += 1
    pi[i] = j
print(*pi)

# Задача 31
with open("rosalind_rstr.txt") as f:
    lines = f.read().strip().splitlines()
n, x = lines[0].split()
n, x = int(n), float(x)
s = lines[1].strip()
gc = s.count("G") + s.count("C")
at = len(s) - gc
p = ((x / 2) ** gc) * (((1 - x) / 2) ** at)
print(f"{1 - (1 - p) ** n:.3f}")

# Задача 32
with open("rosalind_mult.txt") as f:
    raw = f.read().strip().split(">")[1:]
seqs = ["".join(b.splitlines()[1:]) for b in raw]
n0, n1, n2, n3 = map(len, seqs)
dp = {(0, 0, 0, 0): 0}
back = {}
for i0 in range(n0 + 1):
    for i1 in range(n1 + 1):
        for i2 in range(n2 + 1):
            for i3 in range(n3 + 1):
                if i0 == i1 == i2 == i3 == 0:
                    continue
                best_val = -(10**9)
                best_mask = 0
                for mask in range(1, 16):
                    p0 = i0 - (mask & 1)
                    p1 = i1 - ((mask >> 1) & 1)
                    p2 = i2 - ((mask >> 2) & 1)
                    p3 = i3 - ((mask >> 3) & 1)
                    if p0 < 0 or p1 < 0 or p2 < 0 or p3 < 0:
                        continue
                    c0 = seqs[0][p0] if mask & 1 else "-"
                    c1 = seqs[1][p1] if (mask >> 1) & 1 else "-"
                    c2 = seqs[2][p2] if (mask >> 2) & 1 else "-"
                    c3 = seqs[3][p3] if (mask >> 3) & 1 else "-"
                    col = (c0, c1, c2, c3)
                    pen = 0
                    for a in range(4):
                        for b in range(a + 1, 4):
                            if col[a] != col[b]:
                                pen -= 1
                    val = dp[(p0, p1, p2, p3)] + pen
                    if val > best_val:
                        best_val = val
                        best_mask = mask
                dp[(i0, i1, i2, i3)] = best_val
                back[(i0, i1, i2, i3)] = best_mask
print(dp[(n0, n1, n2, n3)])
aligned = [[], [], [], []]
cur = (n0, n1, n2, n3)
while cur != (0, 0, 0, 0):
    mask = back[cur]
    nxt = []
    for k in range(4):
        if (mask >> k) & 1:
            aligned[k].append(seqs[k][cur[k] - 1])
            nxt.append(cur[k] - 1)
        else:
            aligned[k].append("-")
            nxt.append(cur[k])
    cur = tuple(nxt)
for row in aligned:
    print("".join(reversed(row)))

# Задача 33
with open("rosalind_long.txt") as f:
    raw = f.read().strip().split(">")[1:]
seqs = ["".join(b.splitlines()[1:]) for b in raw]
while len(seqs) > 1:
    best_ov, best_i, best_j = -1, 0, 1
    for i in range(len(seqs)):
        for j in range(len(seqs)):
            if i == j:
                continue
            max_k = min(len(seqs[i]), len(seqs[j]))
            for k in range(max_k, best_ov, -1):
                if seqs[i].endswith(seqs[j][:k]):
                    best_ov, best_i, best_j = k, i, j
                    break
    merged = seqs[best_i] + seqs[best_j][best_ov:]
    for idx in sorted((best_i, best_j), reverse=True):
        seqs.pop(idx)
    seqs.append(merged)
print(seqs[0])

# Задача 34
with open("rosalind_sgra.txt") as f:
    weights = sorted(float(ln) for ln in f if ln.strip())
masses = {
    "A": 71.03711,
    "C": 103.00919,
    "D": 115.02694,
    "E": 129.04259,
    "F": 147.06841,
    "G": 57.02146,
    "H": 137.05891,
    "I": 113.08406,
    "K": 128.09496,
    "L": 113.08406,
    "M": 131.04049,
    "N": 114.04293,
    "P": 97.05276,
    "Q": 128.05858,
    "R": 156.10111,
    "S": 87.03203,
    "T": 101.04768,
    "V": 99.06841,
    "W": 186.07931,
    "Y": 163.06333,
}
mass_items = list(masses.items())
best = [""] * len(weights)
for i in range(len(weights)):
    for j in range(i + 1, len(weights)):
        diff = weights[j] - weights[i]
        for aa, m in mass_items:
            if abs(diff - m) < 0.001:
                if len(best[i]) + 1 > len(best[j]):
                    best[j] = best[i] + aa
print(max(best, key=len))

# Задача 35
with open("rosalind_eval.txt") as f:
    lines = f.read().strip().splitlines()
n = int(lines[0])
s = lines[1].strip()
gcs = map(float, lines[2].split())
gc = s.count("G") + s.count("C")
at = len(s) - gc
slots = n - len(s) + 1
print(*[f"{slots * ((g / 2) ** gc) * (((1 - g) / 2) ** at):.3f}" for g in gcs])

# Задача 36
import math

with open("rosalind_indc.txt") as f:
    n = int(f.read().strip())
m = 2 * n
total = 2**m
tail = 0
out = []
for k in range(m, 0, -1):
    tail += math.comb(m, k)
    out.append(f"{math.log10(tail / total):.3f}")
print(*reversed(out))

# Задача 37
with open("rosalind_ebin.txt") as f:
    lines = f.read().strip().splitlines()
n = int(lines[0])
ps = map(float, lines[1].split())
print(*[f"{n * p:.3f}" for p in ps])

# Задача 38
import bisect


def lis(arr):
    tails = []
    tail_idx = []
    prev = [-1] * len(arr)
    for i, x in enumerate(arr):
        pos = bisect.bisect_left(tails, x)
        if pos == len(tails):
            tails.append(x)
            tail_idx.append(i)
        else:
            tails[pos] = x
            tail_idx[pos] = i
        if pos > 0:
            prev[i] = tail_idx[pos - 1]
    res = []
    k = tail_idx[-1]
    while k != -1:
        res.append(arr[k])
        k = prev[k]
    return res[::-1]


with open("rosalind_lgis.txt") as f:
    data = list(map(int, f.read().split()))
perm = data[1:]
print(*lis(perm))
print(*[-x for x in lis([-x for x in perm])])

# Задача 39
with open("rosalind_lcsq.txt") as f:
    raw = f.read().strip().split(">")[1:]
s, t = ["".join(b.splitlines()[1:]) for b in raw]
n, m = len(s), len(t)
dp = [[0] * (m + 1) for _ in range(n + 1)]
for i in range(1, n + 1):
    si = s[i - 1]
    row, prev_row = dp[i], dp[i - 1]
    for j in range(1, m + 1):
        if si == t[j - 1]:
            row[j] = prev_row[j - 1] + 1
        else:
            row[j] = prev_row[j] if prev_row[j] >= row[j - 1] else row[j - 1]
res = []
i, j = n, m
while i > 0 and j > 0:
    if s[i - 1] == t[j - 1]:
        res.append(s[i - 1])
        i -= 1
        j -= 1
    elif dp[i - 1][j] >= dp[i][j - 1]:
        i -= 1
    else:
        j -= 1
print("".join(reversed(res)))

# Задача 40
with open("rosalind_lrep.txt") as f:
    lines = [ln.strip() for ln in f if ln.strip()]
s = lines[0]
k = int(lines[1])
children = {}
parent = {}
nodes = set()
for ln in lines[2:]:
    u, v, loc, length = ln.split()
    loc, length = int(loc) - 1, int(length)
    children.setdefault(u, []).append((v, loc, length))
    parent[v] = (u, loc, length)
    nodes.add(u)
    nodes.add(v)
root = next(iter(nodes - parent.keys()))
depth = {root: 0}
order = []
stack = [root]
while stack:
    u = stack.pop()
    order.append(u)
    for v, loc, length in children.get(u, []):
        depth[v] = depth[u] + length
        stack.append(v)
leaves = {}
for u in reversed(order):
    if u not in children:
        leaves[u] = 1
    else:
        leaves[u] = sum(leaves[v] for v, _, _ in children[u])
best_node = max((u for u in order if leaves[u] >= k), key=lambda u: depth[u])
parts = []
cur = best_node
while cur != root:
    u, loc, length = parent[cur]
    parts.append(s[loc : loc + length])
    cur = u
ans = "".join(reversed(parts))
print(ans.rstrip("$") if k == 1 else ans)

# Задача 41
with open("rosalind_pper.txt") as f:
    n, k = map(int, f.read().split())
res = 1
for i in range(n - k + 1, n + 1):
    res = (res * i) % 1_000_000
print(res)

# Задача 42
with open("rosalind_cat.txt") as f:
    s = "".join(f.read().strip().splitlines()[1:])
comp = {"A": "U", "U": "A", "C": "G", "G": "C"}
memo = {}


def solve_cat(l, r):
    if l >= r:
        return 1
    if (l, r) in memo:
        return memo[(l, r)]
    total = 0
    c = comp[s[l]]
    for m in range(l + 1, r + 1, 2):
        if s[m] == c:
            total = (total + solve_cat(l + 1, m - 1) * solve_cat(m + 1, r)) % 1_000_000
    memo[(l, r)] = total
    return total


print(solve_cat(0, len(s) - 1))

# Задача 43
import math

with open("rosalind_mmch.txt") as f:
    s = "".join(f.read().strip().splitlines()[1:])
a, u, c, g = s.count("A"), s.count("U"), s.count("C"), s.count("G")
print(math.perm(max(a, u), min(a, u)) * math.perm(max(c, g), min(c, g)))

# Задача 44
with open("rosalind_sset.txt") as f:
    n = int(f.read().strip())
print(pow(2, n, 1_000_000))

# Задача 45
with open("rosalind_cunr.txt") as f:
    n = int(f.read().strip())
res = 1
for x in range(1, 2 * n - 4, 2):
    res = (res * x) % 1_000_000
print(res)

# Задача 46
import itertools

with open("rosalind_lexf.txt") as f:
    lines = f.read().strip().splitlines()
alpha = lines[0].split()
n = int(lines[1])
for p in itertools.product(alpha, repeat=n):
    print("".join(p))

# Задача 47
import itertools

with open("rosalind_sign.txt") as f:
    n = int(f.read().strip())
out = []
for p in itertools.permutations(range(1, n + 1)):
    for signs in itertools.product((-1, 1), repeat=n):
        out.append([x * sg for x, sg in zip(p, signs)])
print(len(out))
for row in out:
    print(*row)

# Задача 48
with open("rosalind_glob.txt") as f:
    raw = f.read().strip().split(">")[1:]
s, t = ["".join(b.splitlines()[1:]) for b in raw]
aa = "ARNDCQEGHILKMFPSTWYV"
idx = {ch: i for i, ch in enumerate(aa)}
blosum62 = [
    [4, -1, -2, -2, 0, -1, -1, 0, -2, -1, -1, -1, -1, -2, -1, 1, 0, -3, -2, 0],
    [-1, 5, 0, -2, -3, 1, 0, -2, 0, -3, -2, 2, -1, -3, -2, -1, -1, -3, -2, -3],
    [-2, 0, 6, 1, -3, 0, 0, 0, 1, -3, -3, 0, -2, -3, -2, 1, 0, -4, -2, -3],
    [-2, -2, 1, 6, -3, 0, 2, -1, -1, -3, -4, -1, -3, -3, -1, 0, -1, -4, -3, -3],
    [0, -3, -3, -3, 9, -3, -4, -3, -3, -1, -1, -3, -1, -2, -3, -1, -1, -2, -2, -1],
    [-1, 1, 0, 0, -3, 5, 2, -2, 0, -3, -2, 1, 0, -3, -1, 0, -1, -2, -1, -2],
    [-1, 0, 0, 2, -4, 2, 5, -2, 0, -3, -3, 1, -2, -3, -1, 0, -1, -3, -2, -2],
    [0, -2, 0, -1, -3, -2, -2, 6, -2, -4, -4, -2, -3, -3, -2, 0, -2, -2, -3, -3],
    [-2, 0, 1, -1, -3, 0, 0, -2, 8, -3, -3, -1, -2, -1, -2, -1, -2, -2, 2, -3],
    [-1, -3, -3, -3, -1, -3, -3, -4, -3, 4, 2, -3, 1, 0, -3, -2, -1, -3, -1, 3],
    [-1, -2, -3, -4, -1, -2, -3, -4, -3, 2, 4, -2, 2, 0, -3, -2, -1, -2, -1, 1],
    [-1, 2, 0, -1, -3, 1, 1, -2, -1, -3, -2, 5, -1, -3, -1, 0, -1, -3, -2, -2],
    [-1, -1, -2, -3, -1, 0, -2, -3, -2, 1, 2, -1, 5, 0, -2, -1, -1, -1, -1, 1],
    [-2, -3, -3, -3, -2, -3, -3, -3, -1, 0, 0, -3, 0, 6, -4, -2, -2, 1, 3, -1],
    [-1, -2, -2, -1, -3, -1, -1, -2, -2, -3, -3, -1, -2, -4, 7, -1, -1, -4, -3, -2],
    [1, -1, 1, 0, -1, 0, 0, 0, -1, -2, -2, 0, -1, -2, -1, 4, 1, -3, -2, -2],
    [0, -1, 0, -1, -1, -1, -1, -2, -2, -1, -1, -1, -1, -2, -1, 1, 5, -2, -2, 0],
    [-3, -3, -4, -4, -2, -2, -3, -2, -2, -3, -2, -3, -1, 1, -4, -3, -2, 11, 2, -3],
    [-2, -2, -2, -3, -2, -1, -2, -3, 2, -1, -1, -2, -1, 3, -3, -2, -2, 2, 7, -1],
    [0, -3, -3, -3, -1, -2, -2, -3, -3, 3, 1, -2, 1, -1, -2, -2, 0, -3, -1, 4],
]
n, m = len(s), len(t)
prev = [-5 * j for j in range(m + 1)]
for i in range(1, n + 1):
    row_score = blosum62[idx[s[i - 1]]]
    cur = [-5 * i] + [0] * m
    for j in range(1, m + 1):
        match = prev[j - 1] + row_score[idx[t[j - 1]]]
        cur[j] = max(match, prev[j] - 5, cur[j - 1] - 5)
    prev = cur
print(prev[m])

# Задача 49
with open("rosalind_spec.txt") as f:
    weights = [float(ln) for ln in f if ln.strip()]
masses = {
    "A": 71.03711,
    "C": 103.00919,
    "D": 115.02694,
    "E": 129.04259,
    "F": 147.06841,
    "G": 57.02146,
    "H": 137.05891,
    "I": 113.08406,
    "K": 128.09496,
    "L": 113.08406,
    "M": 131.04049,
    "N": 114.04293,
    "P": 97.05276,
    "Q": 128.05858,
    "R": 156.10111,
    "S": 87.03203,
    "T": 101.04768,
    "V": 99.06841,
    "W": 186.07931,
    "Y": 163.06333,
}
print(
    "".join(
        min(masses, key=lambda aa: abs(masses[aa] - (weights[i + 1] - weights[i])))
        for i in range(len(weights) - 1)
    )
)

# Задача 50
with open("rosalind_rnas.txt") as f:
    s = f.read().strip()
pairs = {("A", "U"), ("U", "A"), ("C", "G"), ("G", "C"), ("G", "U"), ("U", "G")}
n = len(s)
dp = [[1] * (n + 1) for _ in range(n + 1)]
for length in range(5, n + 1):
    for l in range(n - length + 1):
        r = l + length - 1
        total = dp[l + 1][r]
        cl = s[l]
        for m in range(l + 4, r + 1):
            if (cl, s[m]) in pairs:
                left = dp[l + 1][m - 1]
                right = dp[m + 1][r] if m + 1 <= r else 1
                total += left * right
        dp[l][r] = total
print(dp[0][n - 1] if n > 0 else 1)

# Задача 51
from collections import Counter

with open("rosalind_pdpl.txt") as f:
    dists = list(map(int, f.read().split()))
width = max(dists)
rem = Counter(dists)
rem[width] -= 1
if rem[width] == 0:
    del rem[width]
ans = None


def place(rem, x):
    global ans
    if ans is not None:
        return
    if not rem:
        ans = sorted(x)
        return
    y = max(rem)
    for cand in (y, width - y):
        need = Counter(abs(cand - p) for p in x)
        if all(rem[d] >= c for d, c in need.items()):
            for d, c in need.items():
                rem[d] -= c
                if rem[d] == 0:
                    del rem[d]
            x.append(cand)
            place(rem, x)
            x.pop()
            for d, c in need.items():
                rem[d] += c


place(rem, [0, width])
print(*ans)

# Задача 52
with open("rosalind_sseq.txt") as f:
    raw = f.read().strip().split(">")[1:]
s, t = ["".join(b.splitlines()[1:]) for b in raw]
pos = []
j = 0
for i, ch in enumerate(s):
    if j < len(t) and ch == t[j]:
        pos.append(i + 1)
        j += 1
print(*pos)

# Задача 53
import itertools

with open("rosalind_kmer.txt") as f:
    s = "".join(f.read().strip().splitlines()[1:])
counts = {"".join(p): 0 for p in itertools.product("ACGT", repeat=4)}
for i in range(len(s) - 3):
    counts[s[i : i + 4]] += 1
print(*counts.values())

# Задача 54
import math

with open("rosalind_aspc.txt") as f:
    n, m = map(int, f.read().split())
print(sum(math.comb(n, k) for k in range(m, n + 1)) % 1_000_000)

# Задача 55
with open("rosalind_lexv.txt") as f:
    lines = f.read().strip().splitlines()
alpha = lines[0].split()
n = int(lines[1])


def gen(prefix):
    if prefix:
        print(prefix)
    if len(prefix) == n:
        return
    for ch in alpha:
        gen(prefix + ch)


gen("")

# Задача 56
import heapq


def rev_dist(p, q):
    n = len(p)
    pos = {v: i + 1 for i, v in enumerate(q)}
    start = tuple(pos[v] for v in p)
    target = tuple(range(1, n + 1))
    if start == target:
        return 0

    def h(s):
        bp = 0
        if s[0] != 1:
            bp += 1
        for i in range(n - 1):
            if abs(s[i] - s[i + 1]) != 1:
                bp += 1
        if s[-1] != n:
            bp += 1
        return (bp + 1) // 2

    g = {start: 0}
    pq = [(h(start), 0, start)]
    while pq:
        _, d, cur = heapq.heappop(pq)
        if d > g[cur]:
            continue
        if cur == target:
            return d
        for i in range(n):
            for j in range(i + 2, n + 1):
                nxt = cur[:i] + cur[i:j][::-1] + cur[j:]
                nd = d + 1
                if nd < g.get(nxt, 10**9):
                    g[nxt] = nd
                    heapq.heappush(pq, (nd + h(nxt), nd, nxt))


with open("rosalind_rear.txt") as f:
    lines = [ln.strip() for ln in f if ln.strip()]
res = []
for k in range(0, len(lines), 2):
    p = list(map(int, lines[k].split()))
    q = list(map(int, lines[k + 1].split()))
    res.append(rev_dist(p, q))
print(*res)

# Задача 57
with open("rosalind_dbru.txt") as f:
    reads = [ln.strip() for ln in f if ln.strip()]
tr = str.maketrans("ACGT", "TGCA")
all_s = set(reads) | {r.translate(tr)[::-1] for r in reads}
for r in sorted(all_s):
    print(f"({r[:-1]}, {r[1:]})")

# Задача 58
with open("rosalind_oap.txt") as f:
    raw = f.read().strip().split(">")[1:]
s, t = ["".join(b.splitlines()[1:]) for b in raw]
n, m = len(s), len(t)
dp = [[0] * (m + 1) for _ in range(n + 1)]
bt = [[0] * (m + 1) for _ in range(n + 1)]
for j in range(1, m + 1):
    dp[0][j] = -2 * j
    bt[0][j] = 2
for i in range(1, n + 1):
    si = s[i - 1]
    dpi, dpp, bti = dp[i], dp[i - 1], bt[i]
    for j in range(1, m + 1):
        d = dpp[j - 1] + (1 if si == t[j - 1] else -2)
        u = dpp[j] - 2
        l = dpi[j - 1] - 2
        if d >= u and d >= l:
            dpi[j] = d
            bti[j] = 0
        elif u >= l:
            dpi[j] = u
            bti[j] = 1
        else:
            dpi[j] = l
            bti[j] = 2
best_j = max(range(m + 1), key=lambda j: dp[n][j])
print(dp[n][best_j])
as_, at_ = [], []
i, j = n, best_j
while j > 0:
    mv = bt[i][j]
    if mv == 0:
        as_.append(s[i - 1])
        at_.append(t[j - 1])
        i -= 1
        j -= 1
    elif mv == 1:
        as_.append(s[i - 1])
        at_.append("-")
        i -= 1
    else:
        as_.append("-")
        at_.append(t[j - 1])
        j -= 1
print("".join(reversed(as_)))
print("".join(reversed(at_)))

# Задача 59
with open("rosalind_inod.txt") as f:
    n = int(f.read().strip())
print(n - 2)

# Задача 60
with open("rosalind_motz.txt") as f:
    s = "".join(f.read().strip().splitlines()[1:])
comp = {"A": "U", "U": "A", "C": "G", "G": "C"}
memo = {}


def motz(l, r):
    if l >= r:
        return 1
    if (l, r) in memo:
        return memo[(l, r)]
    total = motz(l + 1, r)
    c = comp[s[l]]
    for m in range(l + 1, r + 1):
        if s[m] == c:
            total += motz(l + 1, m - 1) * motz(m + 1, r)
    total %= 1_000_000
    memo[(l, r)] = total
    return total


print(motz(0, len(s) - 1))

# Задача 61
from collections import deque


def newick_dist(tree_str, x, y):
    tree_str = tree_str.rstrip(";")
    adj = {}
    name_to_id = {}
    nid = 0

    def new_node():
        nonlocal nid
        u = nid
        nid += 1
        adj[u] = []
        return u

    stack = []
    cur = new_node()
    i = 0
    n = len(tree_str)
    while i < n:
        ch = tree_str[i]
        if ch == "(":
            stack.append(cur)
            nxt = new_node()
            adj[cur].append(nxt)
            adj[nxt].append(cur)
            cur = nxt
            i += 1
        elif ch == ",":
            par = stack[-1]
            nxt = new_node()
            adj[par].append(nxt)
            adj[nxt].append(par)
            cur = nxt
            i += 1
        elif ch == ")":
            cur = stack.pop()
            i += 1
        else:
            j = i
            while j < n and tree_str[j] not in "(),":
                j += 1
            label = tree_str[i:j].strip()
            if label:
                name_to_id[label] = cur
            i = j
    start, goal = name_to_id[x], name_to_id[y]
    q = deque([(start, 0)])
    seen = {start}
    while q:
        u, d = q.popleft()
        if u == goal:
            return d
        for v in adj[u]:
            if v not in seen:
                seen.add(v)
                q.append((v, d + 1))


with open("rosalind_nwck.txt") as f:
    lines = [ln.strip() for ln in f if ln.strip()]
out = []
for k in range(0, len(lines), 2):
    x, y = lines[k + 1].split()
    out.append(newick_dist(lines[k], x, y))
print(*out)

# Задача 62
with open("rosalind_ctbl.txt") as f:
    s = f.read().strip().rstrip(";")
nid = 0
children = {}
labels = {}


def parse_newick(s):
    global nid

    def new_node():
        global nid
        u = nid
        nid += 1
        children[u] = []
        return u

    stack = []
    cur = new_node()
    root = cur
    i = 0
    while i < len(s):
        ch = s[i]
        if ch == "(":
            stack.append(cur)
            nxt = new_node()
            children[cur].append(nxt)
            cur = nxt
            i += 1
        elif ch == ",":
            nxt = new_node()
            children[stack[-1]].append(nxt)
            cur = nxt
            i += 1
        elif ch == ")":
            cur = stack.pop()
            i += 1
        else:
            j = i
            while j < len(s) and s[j] not in "(),":
                j += 1
            lbl = s[i:j].strip()
            if lbl:
                labels[cur] = lbl
            i = j
    return root


root = parse_newick(s)
taxa = sorted(labels.values())
n_taxa = len(taxa)
sub = {}
order = []
st = [root]
while st:
    u = st.pop()
    order.append(u)
    for v in children[u]:
        st.append(v)
for u in reversed(order):
    if u in labels and not children[u]:
        sub[u] = {labels[u]}
    else:
        acc = set()
        for v in children[u]:
            acc |= sub[v]
        sub[u] = acc
for u in order:
    if u != root and 1 < len(sub[u]) < n_taxa - 1:
        print("".join("1" if t in sub[u] else "0" for t in taxa))

# Задача 63
with open("rosalind_edit.txt") as f:
    raw = f.read().strip().split(">")[1:]
s, t = ["".join(b.splitlines()[1:]) for b in raw]
n, m = len(s), len(t)
prev = list(range(m + 1))
for i in range(1, n + 1):
    si = s[i - 1]
    cur = [i] + [0] * m
    for j in range(1, m + 1):
        cost = 0 if si == t[j - 1] else 1
        cur[j] = min(prev[j] + 1, cur[j - 1] + 1, prev[j - 1] + cost)
    prev = cur
print(prev[m])

# Задача 64
with open("rosalind_scsp.txt") as f:
    s, t = f.read().strip().splitlines()[:2]
n, m = len(s), len(t)
dp = [[0] * (m + 1) for _ in range(n + 1)]
for i in range(1, n + 1):
    si = s[i - 1]
    for j in range(1, m + 1):
        if si == t[j - 1]:
            dp[i][j] = dp[i - 1][j - 1] + 1
        else:
            dp[i][j] = max(dp[i - 1][j], dp[i][j - 1])
res = []
i, j = n, m
while i > 0 and j > 0:
    if s[i - 1] == t[j - 1]:
        res.append(s[i - 1])
        i -= 1
        j -= 1
    elif dp[i - 1][j] >= dp[i][j - 1]:
        res.append(s[i - 1])
        i -= 1
    else:
        res.append(t[j - 1])
        j -= 1
while i > 0:
    res.append(s[i - 1])
    i -= 1
while j > 0:
    res.append(t[j - 1])
    j -= 1
print("".join(reversed(res)))

# Задача 65
import heapq

with open("rosalind_sort.txt") as f:
    lines = [ln.strip() for ln in f if ln.strip()]
p = list(map(int, lines[0].split()))
q = list(map(int, lines[1].split()))
n = len(p)
pos = {v: i + 1 for i, v in enumerate(q)}
start = tuple(pos[v] for v in p)
target = tuple(range(1, n + 1))


def h(s):
    bp = 0
    if s[0] != 1:
        bp += 1
    for i in range(n - 1):
        if abs(s[i] - s[i + 1]) != 1:
            bp += 1
    if s[-1] != n:
        bp += 1
    return (bp + 1) // 2


g = {start: 0}
parent = {}
pq = [(h(start), 0, start)]
while pq:
    _, d, cur = heapq.heappop(pq)
    if d > g[cur]:
        continue
    if cur == target:
        break
    for i in range(n):
        for j in range(i + 2, n + 1):
            nxt = cur[:i] + cur[i:j][::-1] + cur[j:]
            nd = d + 1
            if nd < g.get(nxt, 10**9):
                g[nxt] = nd
                parent[nxt] = (cur, i + 1, j)
                heapq.heappush(pq, (nd + h(nxt), nd, nxt))
moves = []
cur = target
while cur != start:
    prev_s, l, r = parent[cur]
    moves.append((l, r))
    cur = prev_s
moves.reverse()
print(len(moves))
for l, r in moves:
    print(l, r)

# Задача 66
with open("rosalind_seto.txt") as f:
    lines = f.read().strip().splitlines()
n = int(lines[0])
a = eval(lines[1])
b = eval(lines[2])
u = set(range(1, n + 1))
for s in (a | b, a & b, a - b, b - a, u - a, u - b):
    print("{" + ", ".join(map(str, sorted(s))) + "}")

# Задача 67
from collections import Counter

with open("rosalind_conv.txt") as f:
    lines = f.read().strip().splitlines()
s1 = list(map(float, lines[0].split()))
s2 = list(map(float, lines[1].split()))
cnt = Counter(round(a - b, 5) for a in s1 for b in s2)
val, mult = cnt.most_common(1)[0]
print(mult)
print(abs(val))

# Задача 68
with open("rosalind_edta.txt") as f:
    raw = f.read().strip().split(">")[1:]
s, t = ["".join(b.splitlines()[1:]) for b in raw]
n, m = len(s), len(t)
dp = [[0] * (m + 1) for _ in range(n + 1)]
for i in range(n + 1):
    dp[i][0] = i
for j in range(m + 1):
    dp[0][j] = j
for i in range(1, n + 1):
    si = s[i - 1]
    dpi, dpp = dp[i], dp[i - 1]
    for j in range(1, m + 1):
        cost = 0 if si == t[j - 1] else 1
        dpi[j] = min(dpp[j - 1] + cost, dpp[j] + 1, dpi[j - 1] + 1)
print(dp[n][m])
as_, at_ = [], []
i, j = n, m
while i > 0 or j > 0:
    if (
        i > 0
        and j > 0
        and dp[i][j] == dp[i - 1][j - 1] + (0 if s[i - 1] == t[j - 1] else 1)
    ):
        as_.append(s[i - 1])
        at_.append(t[j - 1])
        i -= 1
        j -= 1
    elif i > 0 and dp[i][j] == dp[i - 1][j] + 1:
        as_.append(s[i - 1])
        at_.append("-")
        i -= 1
    else:
        as_.append("-")
        at_.append(t[j - 1])
        j -= 1
print("".join(reversed(as_)))
print("".join(reversed(at_)))

# Задача 69
with open("rosalind_mrep.txt") as f:
    s = f.read().strip()
n = len(s)
repeats = set()
for i in range(n):
    li = s[i - 1] if i > 0 else "^"
    for j in range(i + 1, n):
        if s[i] != s[j]:
            continue
        lj = s[j - 1] if j > 0 else "^"
        if li == lj:
            continue
        k = 0
        while j + k < n and s[i + k] == s[j + k]:
            k += 1
        if k >= 20:
            repeats.add(s[i : i + k])
for r in repeats:
    print(r)

# Задача 70
from collections import deque


def newick_wdist(tree_str, x, y):
    tree_str = tree_str.rstrip(";")
    adj = {}
    name_to_id = {}
    nid = 0

    def new_node():
        nonlocal nid
        u = nid
        nid += 1
        adj[u] = []
        return u

    def set_edge(u, v, w):
        adj[u].append((v, w))
        adj[v].append((u, w))

    stack = []
    cur = new_node()
    parent_of = {}
    pending_edges = []
    i = 0
    n = len(tree_str)
    while i < n:
        ch = tree_str[i]
        if ch == "(":
            stack.append(cur)
            nxt = new_node()
            parent_of[nxt] = cur
            cur = nxt
            i += 1
        elif ch == ",":
            par = stack[-1]
            nxt = new_node()
            parent_of[nxt] = par
            cur = nxt
            i += 1
        elif ch == ")":
            cur = stack.pop()
            i += 1
        else:
            j = i
            while j < n and tree_str[j] not in "(),":
                j += 1
            tok = tree_str[i:j].strip()
            if ":" in tok:
                lbl, w = tok.split(":")
                lbl = lbl.strip()
                w = int(w.strip())
            else:
                lbl, w = tok, 0
            if lbl:
                name_to_id[lbl] = cur
            if cur in parent_of:
                set_edge(cur, parent_of[cur], w)
            i = j
    start, goal = name_to_id[x], name_to_id[y]
    q = deque([(start, 0)])
    seen = {start}
    while q:
        u, d = q.popleft()
        if u == goal:
            return d
        for v, w in adj[u]:
            if v not in seen:
                seen.add(v)
                q.append((v, d + w))


with open("rosalind_nkew.txt") as f:
    lines = [ln.strip() for ln in f if ln.strip()]
out = []
for k in range(0, len(lines), 2):
    x, y = lines[k + 1].split()
    out.append(newick_wdist(lines[k], x, y))
print(*out)

# Задача 71
with open("rosalind_eubt.txt") as f:
    taxa = f.read().split()
trees = [((0, taxa[0]), (0, taxa[1]), (0, taxa[2]))]
next_int = 1
for t in taxa[3:]:
    nxt_trees = []
    for edges in trees:
        for idx, (u, v) in enumerate(edges):
            w = next_int
            new_e = edges[:idx] + edges[idx + 1 :] + ((u, w), (w, v), (w, t))
            nxt_trees.append(new_e)
    next_int += 1
    trees = nxt_trees


def to_newick(edges, root):
    adj = {}
    for u, v in edges:
        adj.setdefault(u, []).append(v)
        adj.setdefault(v, []).append(u)

    def dfs(u, par):
        kids = [dfs(v, u) for v in adj[u] if v != par]
        if not kids:
            return str(u)
        return "(" + ",".join(kids) + ")"

    return dfs(root, None) + ";"


for edges in trees:
    print(to_newick(edges, 0))

# Задача 72
with open("rosalind_mend.txt") as f:
    s = f.read().strip().rstrip(";")


def norm_g(g):
    return "".join(sorted(g))


base = {"AA": (1.0, 0.0, 0.0), "Aa": (0.0, 1.0, 0.0), "aa": (0.0, 0.0, 1.0)}


def cross(p1, p2):
    aa = p1[0] * p2[0] + 0.5 * (p1[0] * p2[1] + p1[1] * p2[0]) + 0.25 * p1[1] * p2[1]
    Aa = (
        p1[0] * p2[2]
        + p1[2] * p2[0]
        + 0.5 * (p1[0] * p2[1] + p1[1] * p2[0] + p1[1] * p2[2] + p1[2] * p2[1])
        + 0.5 * p1[1] * p2[1]
    )
    aa_r = p1[2] * p2[2] + 0.5 * (p1[1] * p2[2] + p1[2] * p2[1]) + 0.25 * p1[1] * p2[1]
    return (aa, Aa, aa_r)


pos = 0


def parse_mend():
    global pos
    if s[pos] == "(":
        pos += 1
        left = parse_mend()
        pos += 1
        right = parse_mend()
        pos += 1
        return cross(left, right)
    tok = s[pos : pos + 2]
    pos += 2
    return base[norm_g(tok)]


res = parse_mend()
print(*[f"{x:.3f}" for x in res])

# Задача 73
from collections import Counter


def can_interweave(sub, t, u):
    lt, lu = len(t), len(u)
    dp = [[False] * (lu + 1) for _ in range(lt + 1)]
    dp[0][0] = True
    for i in range(lt + 1):
        for j in range(lu + 1):
            if i == 0 and j == 0:
                continue
            ch = sub[i + j - 1]
            if i > 0 and dp[i - 1][j] and t[i - 1] == ch:
                dp[i][j] = True
            elif j > 0 and dp[i][j - 1] and u[j - 1] == ch:
                dp[i][j] = True
    return dp[lt][lu]


with open("rosalind_itwv.txt") as f:
    lines = [ln.strip() for ln in f if ln.strip()]
s = lines[0]
pats = lines[1:]
n = len(pats)
p_cnt = [Counter(p) for p in pats]
mat = [[0] * n for _ in range(n)]
for a in range(n):
    for b in range(a, n):
        t, u = pats[a], pats[b]
        wlen = len(t) + len(u)
        need = p_cnt[a] + p_cnt[b]
        ok = 0
        if wlen <= len(s):
            cur = Counter(s[:wlen])
            if cur == need and can_interweave(s[:wlen], t, u):
                ok = 1
            else:
                for i in range(1, len(s) - wlen + 1):
                    old_c = s[i - 1]
                    cur[old_c] -= 1
                    if cur[old_c] == 0:
                        del cur[old_c]
                    cur[s[i + wlen - 1]] += 1
                    if cur == need and can_interweave(s[i : i + wlen], t, u):
                        ok = 1
                        break
        mat[a][b] = mat[b][a] = ok
for row in mat:
    print(*row)

# Задача 74
with open("rosalind_chbp.txt") as f:
    lines = [ln.strip() for ln in f if ln.strip()]
taxa = lines[0].split()
chars = lines[1:]
adj = {0: set(taxa)}
for t in taxa:
    adj[t] = {0}
next_id = 1


def comp_leaves(start, block):
    res = set()
    st = [start]
    seen = {block, start}
    while st:
        u = st.pop()
        if isinstance(u, str):
            res.add(u)
        for v in adj[u]:
            if v not in seen:
                seen.add(v)
                st.append(v)
    return res


internal_nodes = [0]
for ch in chars:
    ones = {taxa[i] for i, c in enumerate(ch) if c == "1"}
    zeros = set(taxa) - ones
    for v in list(internal_nodes):
        if len(adj[v]) < 4:
            continue
        na, nb = [], []
        ok = True
        for nbr in adj[v]:
            lf = comp_leaves(nbr, v)
            if lf <= ones:
                na.append(nbr)
            elif lf <= zeros:
                nb.append(nbr)
            else:
                ok = False
                break
        if ok and len(na) >= 2 and len(nb) >= 2:
            w = next_id
            next_id += 1
            internal_nodes.append(w)
            adj[w] = set(nb) | {v}
            adj[v] = set(na) | {w}
            for nbr in nb:
                adj[nbr].remove(v)
                adj[nbr].add(w)
            break


def to_newick(u, par):
    if isinstance(u, str):
        return u
    kids = [to_newick(v, u) for v in adj[u] if v != par]
    return "(" + ",".join(kids) + ")"


print(to_newick(0, None) + ";")

# Задача 75
with open("rosalind_sexl.txt") as f:
    qs = map(float, f.read().split())
print(*[f"{2 * q * (1 - q):.3f}" for q in qs])

# Задача 76
with open("rosalind_full.txt") as f:
    vals = [float(ln) for ln in f if ln.strip()]
parent_mass = vals[0]
ions = sorted(vals[1:])
n = len(ions) // 2 - 1
masses = {
    "A": 71.03711,
    "C": 103.00919,
    "D": 115.02694,
    "E": 129.04259,
    "F": 147.06841,
    "G": 57.02146,
    "H": 137.05891,
    "I": 113.08406,
    "K": 128.09496,
    "L": 113.08406,
    "M": 131.04049,
    "N": 114.04293,
    "P": 97.05276,
    "Q": 128.05858,
    "R": 156.10111,
    "S": 87.03203,
    "T": 101.04768,
    "V": 99.06841,
    "W": 186.07931,
    "Y": 163.06333,
}
mass_items = list(masses.items())
comp = {}
for i in range(len(ions)):
    for j in range(len(ions)):
        if i != j and abs(ions[i] + ions[j] - parent_mass) < 0.001:
            comp[i] = j
adj = {i: [] for i in range(len(ions))}
for i in range(len(ions)):
    for j in range(i + 1, len(ions)):
        diff = ions[j] - ions[i]
        for aa, m in mass_items:
            if abs(diff - m) < 0.001:
                adj[i].append((j, aa))
                break
ans = None


def dfs(u, path, used):
    global ans
    if ans is not None:
        return
    if len(path) == n:
        ans = "".join(path)
        return
    for v, aa in adj[u]:
        if v not in used and comp.get(v) not in used:
            used.add(v)
            path.append(aa)
            dfs(v, path, used)
            path.pop()
            used.remove(v)


for start in range(len(ions)):
    if ans is not None:
        break
    dfs(start, [], {start})
print(ans)

# Задача 77
from collections import Counter

with open("rosalind_prsm.txt") as f:
    lines = [ln.strip() for ln in f if ln.strip()]
n = int(lines[0])
prots = lines[1 : 1 + n]
spec = [float(x) for x in lines[1 + n :]]
masses = {
    "A": 71.03711,
    "C": 103.00919,
    "D": 115.02694,
    "E": 129.04259,
    "F": 147.06841,
    "G": 57.02146,
    "H": 137.05891,
    "I": 113.08406,
    "K": 128.09496,
    "L": 113.08406,
    "M": 131.04049,
    "N": 114.04293,
    "P": 97.05276,
    "Q": 128.05858,
    "R": 156.10111,
    "S": 87.03203,
    "T": 101.04768,
    "V": 99.06841,
    "W": 186.07931,
    "Y": 163.06333,
}
best_mult, best_prot = -1, ""
for p in prots:
    cs = []
    acc = 0.0
    for aa in p:
        acc += masses[aa]
        cs.append(acc)
    acc = 0.0
    for aa in reversed(p):
        acc += masses[aa]
        cs.append(acc)
    cnt = Counter(round(r - s, 5) for r in spec for s in cs)
    mult = cnt.most_common(1)[0][1]
    if mult > best_mult:
        best_mult, best_prot = mult, p
print(best_mult)
print(best_prot)

# Задача 78
from collections import Counter

with open("rosalind_cstr.txt") as f:
    seqs = [ln.strip() for ln in f if ln.strip()]
for j in range(len(seqs[0])):
    col = [s[j] for s in seqs]
    cnt = Counter(col)
    if len(cnt) == 2 and min(cnt.values()) >= 2:
        one = col[0]
        print("".join("1" if c == one else "0" for c in col))

# Задача 79
import itertools

with open("rosalind_qrt.txt") as f:
    lines = [ln.strip() for ln in f if ln.strip()]
taxa = lines[0].split()
qrts = set()
for ch in lines[1:]:
    zeros = [taxa[i] for i, c in enumerate(ch) if c == "0"]
    ones = [taxa[i] for i, c in enumerate(ch) if c == "1"]
    if len(zeros) < 2 or len(ones) < 2:
        continue
    for p1 in itertools.combinations(zeros, 2):
        for p2 in itertools.combinations(ones, 2):
            a = tuple(sorted(p1))
            b = tuple(sorted(p2))
            qrts.add(tuple(sorted((a, b))))
for (a, b), (c, d) in qrts:
    print(f"{{{a}, {b}}} {{{c}, {d}}}")

# Задача 80
with open("rosalind_pcov.txt") as f:
    kmers = [ln.strip() for ln in f if ln.strip()]
nxt = {k[:-1]: k[1:] for k in kmers}
start = kmers[0][:-1]
cur = start
res = []
while True:
    res.append(cur[0])
    cur = nxt[cur]
    if cur == start:
        break
print("".join(res))

# Задача 81
with open("rosalind_ctea.txt") as f:
    raw = f.read().strip().split(">")[1:]
s, t = ["".join(b.splitlines()[1:]) for b in raw]
n, m = len(s), len(t)
MOD = 134_217_727
dp = [[0] * (m + 1) for _ in range(n + 1)]
cnt = [[0] * (m + 1) for _ in range(n + 1)]
for i in range(n + 1):
    dp[i][0] = i
    cnt[i][0] = 1
for j in range(m + 1):
    dp[0][j] = j
    cnt[0][j] = 1
for i in range(1, n + 1):
    si = s[i - 1]
    for j in range(1, m + 1):
        d = dp[i - 1][j - 1] + (0 if si == t[j - 1] else 1)
        u = dp[i - 1][j] + 1
        l = dp[i][j - 1] + 1
        best = min(d, u, l)
        dp[i][j] = best
        ways = 0
        if d == best:
            ways += cnt[i - 1][j - 1]
        if u == best:
            ways += cnt[i - 1][j]
        if l == best:
            ways += cnt[i][j - 1]
        cnt[i][j] = ways % MOD
print(cnt[n][m])

# Задача 82
import math

with open("rosalind_afrq.txt") as f:
    ps = map(float, f.read().split())
out = []
for p in ps:
    q = math.sqrt(p)
    out.append(f"{2 * q - p:.3f}")
print(*out)

# Задача 83
with open("rosalind_suff.txt") as f:
    s = f.read().strip()
n = len(s)
root = {}
for i in range(n):
    node = root
    for ch in s[i:]:
        if ch not in node:
            node[ch] = {}
        node = node[ch]


def emit(node):
    for ch, child in node.items():
        edge = ch
        cur = child
        while len(cur) == 1:
            nch, nchild = next(iter(cur.items()))
            edge += nch
            cur = nchild
        print(edge)
        emit(cur)


emit(root)

# Задача 84
import math

with open("rosalind_wfmd.txt") as f:
    N, m, g, k = map(int, f.read().split())
M = 2 * N
probs = [0.0] * (M + 1)
probs[M - m] = 1.0
combs = [math.comb(M, j) for j in range(M + 1)]
for _ in range(g):
    nxt = [0.0] * (M + 1)
    for r, pr in enumerate(probs):
        if pr == 0.0:
            continue
        q = r / M
        p = 1.0 - q
        for j in range(M + 1):
            nxt[j] += pr * combs[j] * (q**j) * (p ** (M - j))
    probs = nxt
print(sum(probs[k:]))

# Задача 85
with open("rosalind_alph.txt") as f:
    text = f.read().strip()
tree_line, fasta_part = text.split("\n", 1)
tree_str = tree_line.strip().rstrip(";")
seqs = {}
for b in fasta_part.strip().split(">")[1:]:
    ls = b.splitlines()
    seqs[ls[0].strip()] = "".join(ls[1:])
children = {}
internal_order = []
pos = 0


def parse_alph():
    global pos
    if tree_str[pos] == "(":
        pos += 1
        kids = [parse_alph()]
        while tree_str[pos] == ",":
            pos += 1
            kids.append(parse_alph())
        pos += 1
        j = pos
        while j < len(tree_str) and tree_str[j] not in "(),":
            j += 1
        name = tree_str[pos:j].strip()
        pos = j
        children[name] = kids
        internal_order.append(name)
        return name
    j = pos
    while j < len(tree_str) and tree_str[j] not in "(),":
        j += 1
    name = tree_str[pos:j].strip()
    pos = j
    children[name] = []
    return name


root = parse_alph()
L = len(next(iter(seqs.values())))
alpha = "ACGT-"
assigned = {name: [] for name in internal_order}
total_dist = 0
INF = 10**9
for c in range(L):
    dp = {}
    for u in internal_order:
        dp[u] = {}
    stack = []

    def post(u):
        if not children[u]:
            dp[u] = {ch: (0 if ch == seqs[u][c] else INF) for ch in alpha}
            return
        for v in children[u]:
            post(v)
        for ch in alpha:
            dp[u][ch] = sum(
                min(dp[v][ch2] + (0 if ch == ch2 else 1) for ch2 in alpha)
                for v in children[u]
            )

    post(root)
    best_r = min(alpha, key=lambda ch: dp[root][ch])
    total_dist += dp[root][best_r]

    def pre(u, ch):
        if not children[u]:
            return
        assigned[u].append(ch)
        for v in children[u]:
            if children[v]:
                best_v = min(
                    alpha, key=lambda ch2: dp[v][ch2] + (0 if ch == ch2 else 1)
                )
                pre(v, best_v)

    pre(root, best_r)
print(total_dist)
for name in internal_order:
    print(f">{name}")
    print("".join(assigned[name]))

# Задача 86
with open("rosalind_mgap.txt") as f:
    raw = f.read().strip().split(">")[1:]
s, t = ["".join(b.splitlines()[1:]) for b in raw]
n, m = len(s), len(t)
prev = [0] * (m + 1)
for i in range(1, n + 1):
    si = s[i - 1]
    cur = [0] * (m + 1)
    for j in range(1, m + 1):
        if si == t[j - 1]:
            cur[j] = prev[j - 1] + 1
        else:
            cur[j] = prev[j] if prev[j] >= cur[j - 1] else cur[j - 1]
    prev = cur
print(n + m - 2 * prev[m])

# Задача 87
with open("rosalind_osym.txt") as f:
    raw = f.read().strip().split(">")[1:]
s, t = ["".join(b.splitlines()[1:]) for b in raw]


def align_table(a, b):
    n, m = len(a), len(b)
    dp = [[0] * (m + 1) for _ in range(n + 1)]
    for i in range(1, n + 1):
        dp[i][0] = -i
    for j in range(1, m + 1):
        dp[0][j] = -j
    for i in range(1, n + 1):
        ai = a[i - 1]
        dpi, dpp = dp[i], dp[i - 1]
        for j in range(1, m + 1):
            d = dpp[j - 1] + (1 if ai == b[j - 1] else -1)
            dpi[j] = max(d, dpp[j] - 1, dpi[j - 1] - 1)
    return dp


fwd = align_table(s, t)
rev = align_table(s[::-1], t[::-1])
n, m = len(s), len(t)
total = 0
for i in range(n):
    si = s[i]
    fi = fwd[i]
    ri = rev[n - 1 - i]
    for j in range(m):
        total += fi[j] + (1 if si == t[j] else -1) + ri[m - 1 - j]
print(fwd[n][m])
print(total)

# Задача 88
with open("rosalind_root.txt") as f:
    n = int(f.read().strip())
res = 1
for x in range(1, 2 * n - 2, 2):
    res = (res * x) % 1_000_000
print(res)


# Задача 89
def get_splits(tree_str, taxa):
    s = tree_str.strip().rstrip(";")
    all_taxa = set(taxa)
    anchor = taxa[0]
    nid = 0
    children = {}
    labels = {}

    def new_node():
        nonlocal nid
        u = nid
        nid += 1
        children[u] = []
        return u

    st = []
    cur = new_node()
    root = cur
    i = 0
    while i < len(s):
        ch = s[i]
        if ch == "(":
            st.append(cur)
            nxt = new_node()
            children[cur].append(nxt)
            cur = nxt
            i += 1
        elif ch == ",":
            nxt = new_node()
            children[st[-1]].append(nxt)
            cur = nxt
            i += 1
        elif ch == ")":
            cur = st.pop()
            i += 1
        else:
            j = i
            while j < len(s) and s[j] not in "(),":
                j += 1
            lbl = s[i:j].strip()
            if lbl:
                labels[cur] = lbl
            i = j
    sub = {}
    order = []
    q = [root]
    while q:
        u = q.pop()
        order.append(u)
        for v in children[u]:
            q.append(v)
    for u in reversed(order):
        if u in labels and not children[u]:
            sub[u] = {labels[u]}
        else:
            acc = set()
            for v in children[u]:
                acc |= sub[v]
            sub[u] = acc
    splits = set()
    n = len(taxa)
    for u in order:
        if u != root and 1 < len(sub[u]) < n - 1:
            part = sub[u] if anchor in sub[u] else (all_taxa - sub[u])
            splits.add(frozenset(part))
    return splits


with open("rosalind_sptd.txt") as f:
    lines = [ln.strip() for ln in f if ln.strip()]
taxa = lines[0].split()
s1 = get_splits(lines[1], taxa)
s2 = get_splits(lines[2], taxa)
print(2 * (len(taxa) - 3) - 2 * len(s1 & s2))

# Задача 90
with open("rosalind_gcon.txt") as f:
    raw = f.read().strip().split(">")[1:]
s, t = ["".join(b.splitlines()[1:]) for b in raw]
aa = "ARNDCQEGHILKMFPSTWYV"
idx = {ch: i for i, ch in enumerate(aa)}
blosum62 = [
    [4, -1, -2, -2, 0, -1, -1, 0, -2, -1, -1, -1, -1, -2, -1, 1, 0, -3, -2, 0],
    [-1, 5, 0, -2, -3, 1, 0, -2, 0, -3, -2, 2, -1, -3, -2, -1, -1, -3, -2, -3],
    [-2, 0, 6, 1, -3, 0, 0, 0, 1, -3, -3, 0, -2, -3, -2, 1, 0, -4, -2, -3],
    [-2, -2, 1, 6, -3, 0, 2, -1, -1, -3, -4, -1, -3, -3, -1, 0, -1, -4, -3, -3],
    [0, -3, -3, -3, 9, -3, -4, -3, -3, -1, -1, -3, -1, -2, -3, -1, -1, -2, -2, -1],
    [-1, 1, 0, 0, -3, 5, 2, -2, 0, -3, -2, 1, 0, -3, -1, 0, -1, -2, -1, -2],
    [-1, 0, 0, 2, -4, 2, 5, -2, 0, -3, -3, 1, -2, -3, -1, 0, -1, -3, -2, -2],
    [0, -2, 0, -1, -3, -2, -2, 6, -2, -4, -4, -2, -3, -3, -2, 0, -2, -2, -3, -3],
    [-2, 0, 1, -1, -3, 0, 0, -2, 8, -3, -3, -1, -2, -1, -2, -1, -2, -2, 2, -3],
    [-1, -3, -3, -3, -1, -3, -3, -4, -3, 4, 2, -3, 1, 0, -3, -2, -1, -3, -1, 3],
    [-1, -2, -3, -4, -1, -2, -3, -4, -3, 2, 4, -2, 2, 0, -3, -2, -1, -2, -1, 1],
    [-1, 2, 0, -1, -3, 1, 1, -2, -1, -3, -2, 5, -1, -3, -1, 0, -1, -3, -2, -2],
    [-1, -1, -2, -3, -1, 0, -2, -3, -2, 1, 2, -1, 5, 0, -2, -1, -1, -1, -1, 1],
    [-2, -3, -3, -3, -2, -3, -3, -3, -1, 0, 0, -3, 0, 6, -4, -2, -2, 1, 3, -1],
    [-1, -2, -2, -1, -3, -1, -1, -2, -2, -3, -3, -1, -2, -4, 7, -1, -1, -4, -3, -2],
    [1, -1, 1, 0, -1, 0, 0, 0, -1, -2, -2, 0, -1, -2, -1, 4, 1, -3, -2, -2],
    [0, -1, 0, -1, -1, -1, -1, -2, -2, -1, -1, -1, -1, -2, -1, 1, 5, -2, -2, 0],
    [-3, -3, -4, -4, -2, -2, -3, -2, -2, -3, -2, -3, -1, 1, -4, -3, -2, 11, 2, -3],
    [-2, -2, -2, -3, -2, -1, -2, -3, 2, -1, -1, -2, -1, 3, -3, -2, -2, 2, 7, -1],
    [0, -3, -3, -3, -1, -2, -2, -3, -3, 3, 1, -2, 1, -1, -2, -2, 0, -3, -1, 4],
]
n, m = len(s), len(t)
NEG = -(10**9)
pm = [NEG] * (m + 1)
pd = [NEG] * (m + 1)
pi = [NEG] * (m + 1)
pm[0] = 0
for j in range(1, m + 1):
    pi[j] = -5
for i in range(1, n + 1):
    rs = blosum62[idx[s[i - 1]]]
    cm = [NEG] * (m + 1)
    cd = [NEG] * (m + 1)
    ci = [NEG] * (m + 1)
    cd[0] = -5
    for j in range(1, m + 1):
        cd[j] = max(pm[j] - 5, pd[j], pi[j] - 5)
        ci[j] = max(cm[j - 1] - 5, cd[j - 1] - 5, ci[j - 1])
        cm[j] = max(pm[j - 1], pd[j - 1], pi[j - 1]) + rs[idx[t[j - 1]]]
    pm, pd, pi = cm, cd, ci
print(max(pm[m], pd[m], pi[m]))

# Задача 91
with open("rosalind_loca.txt") as f:
    raw = f.read().strip().split(">")[1:]
s, t = ["".join(b.splitlines()[1:]) for b in raw]
aa = "ARNDCQEGHILKMFPSTWYV"
idx = {ch: i for i, ch in enumerate(aa)}
pam250 = [
    [2, -2, 0, 0, -2, 0, 0, 1, -1, -1, -2, -1, -1, -3, 1, 1, 1, -6, -3, 0],
    [-2, 6, 0, -1, -4, 1, -1, -3, 2, -2, -3, 3, 0, -4, 0, 0, -1, 2, -4, -2],
    [0, 0, 2, 2, -4, 1, 1, 0, 2, -2, -3, 1, -2, -3, 0, 1, 0, -4, -2, -2],
    [0, -1, 2, 4, -5, 2, 3, 1, 1, -2, -4, 0, -3, -6, -1, 0, 0, -7, -4, -2],
    [-2, -4, -4, -5, 12, -5, -5, -3, -3, -2, -6, -5, -5, -4, -3, 0, -2, -8, 0, -2],
    [0, 1, 1, 2, -5, 4, 2, -1, 3, -2, -2, 1, -1, -5, 0, -1, -1, -5, -4, -2],
    [0, -1, 1, 3, -5, 2, 4, 0, 1, -2, -3, 0, -2, -5, -1, 0, 0, -7, -4, -2],
    [1, -3, 0, 1, -3, -1, 0, 5, -2, -3, -4, -2, -3, -5, 0, 1, 0, -7, -5, -1],
    [-1, 2, 2, 1, -3, 3, 1, -2, 6, -2, -2, 0, -2, -2, 0, -1, -1, -3, 0, -2],
    [-1, -2, -2, -2, -2, -2, -2, -3, -2, 5, 2, -2, 2, 1, -2, -1, 0, -5, -1, 4],
    [-2, -3, -3, -4, -6, -2, -3, -4, -2, 2, 6, -3, 4, 2, -3, -3, -2, -2, -1, 2],
    [-1, 3, 1, 0, -5, 1, 0, -2, 0, -2, -3, 5, 0, -5, -1, 0, 0, -3, -4, -2],
    [-1, 0, -2, -3, -5, -1, -2, -3, -2, 2, 4, 0, 6, 0, -2, -2, -1, -4, -2, 2],
    [-3, -4, -3, -6, -4, -5, -5, -5, -2, 1, 2, -5, 0, 9, -5, -3, -3, 0, 7, -1],
    [1, 0, 0, -1, -3, 0, -1, 0, 0, -2, -3, -1, -2, -5, 6, 1, 0, -6, -5, -1],
    [1, 0, 1, 0, 0, -1, 0, 1, -1, -1, -3, 0, -2, -3, 1, 2, 1, -2, -3, -1],
    [1, -1, 0, 0, -2, -1, 0, 0, -1, 0, -2, 0, -1, -3, 0, 1, 3, -5, -3, 0],
    [-6, 2, -4, -7, -8, -5, -7, -7, -3, -5, -2, -3, -4, 0, -6, -2, -5, 17, 0, -6],
    [-3, -4, -2, -4, 0, -4, -4, -5, 0, -1, -1, -4, -2, 7, -5, -3, -3, 0, 10, -2],
    [0, -2, -2, -2, -2, -2, -2, -1, -2, 4, 2, -2, 2, -1, -1, -1, 0, -6, -2, 4],
]
n, m = len(s), len(t)
dp = [[0] * (m + 1) for _ in range(n + 1)]
bt = [[0] * (m + 1) for _ in range(n + 1)]
best_val = 0
bi = bj = 0
for i in range(1, n + 1):
    rs = pam250[idx[s[i - 1]]]
    dpi, dpp, bti = dp[i], dp[i - 1], bt[i]
    for j in range(1, m + 1):
        d = dpp[j - 1] + rs[idx[t[j - 1]]]
        u = dpp[j] - 5
        l = dpi[j - 1] - 5
        if d >= u and d >= l and d > 0:
            dpi[j] = d
            bti[j] = 1
        elif u >= l and u > 0:
            dpi[j] = u
            bti[j] = 2
        elif l > 0:
            dpi[j] = l
            bti[j] = 3
        if dpi[j] > best_val:
            best_val = dpi[j]
            bi, bj = i, j
i, j = bi, bj
while bt[i][j] != 0:
    mv = bt[i][j]
    if mv == 1:
        i -= 1
        j -= 1
    elif mv == 2:
        i -= 1
    else:
        j -= 1
print(best_val)
print(s[i:bi])
print(t[j:bj])

# Задача 92
with open("rosalind_smgb.txt") as f:
    raw = f.read().strip().split(">")[1:]
s, t = ["".join(b.splitlines()[1:]) for b in raw]
n, m = len(s), len(t)
dp = [[0] * (m + 1) for _ in range(n + 1)]
bt = [[0] * (m + 1) for _ in range(n + 1)]
for i in range(1, n + 1):
    si = s[i - 1]
    dpi, dpp, bti = dp[i], dp[i - 1], bt[i]
    for j in range(1, m + 1):
        d = dpp[j - 1] + (1 if si == t[j - 1] else -1)
        u = dpp[j] - 1
        l = dpi[j - 1] - 1
        if d >= u and d >= l:
            dpi[j] = d
            bti[j] = 1
        elif u >= l:
            dpi[j] = u
            bti[j] = 2
        else:
            dpi[j] = l
            bti[j] = 3
best_val = -(10**9)
bi, bj = n, m
for j in range(m + 1):
    if dp[n][j] > best_val:
        best_val = dp[n][j]
        bi, bj = n, j
for i in range(n + 1):
    if dp[i][m] > best_val:
        best_val = dp[i][m]
        bi, bj = i, m
as_, at_ = [], []
for ii in range(n, bi, -1):
    as_.append(s[ii - 1])
    at_.append("-")
for jj in range(m, bj, -1):
    as_.append("-")
    at_.append(t[jj - 1])
i, j = bi, bj
while i > 0 and j > 0:
    mv = bt[i][j]
    if mv == 1:
        as_.append(s[i - 1])
        at_.append(t[j - 1])
        i -= 1
        j -= 1
    elif mv == 2:
        as_.append(s[i - 1])
        at_.append("-")
        i -= 1
    else:
        as_.append("-")
        at_.append(t[j - 1])
        j -= 1
while i > 0:
    as_.append(s[i - 1])
    at_.append("-")
    i -= 1
while j > 0:
    as_.append("-")
    at_.append(t[j - 1])
    j -= 1
print(best_val)
print("".join(reversed(as_)))
print("".join(reversed(at_)))

# Задача 93
with open("rosalind_gasm.txt") as f:
    reads = [ln.strip() for ln in f if ln.strip()]
tr = str.maketrans("ACGT", "TGCA")
rlen = len(reads[0])
for k in range(rlen - 1, 1, -1):
    kmers = set()
    for r in reads:
        rc = r.translate(tr)[::-1]
        for i in range(rlen - k + 1):
            kmers.add(r[i : i + k])
            kmers.add(rc[i : i + k])
    adj = {}
    ok = True
    for km in kmers:
        u, v = km[:-1], km[1:]
        if u in adj:
            ok = False
            break
        adj[u] = v
    if not ok:
        continue
    start = next(iter(adj))
    cur = start
    seq = []
    seen = set()
    while cur not in seen:
        seen.add(cur)
        seq.append(cur[0])
        cur = adj[cur]
    if cur == start and len(seen) == len(kmers) // 2:
        print("".join(seq))
        break

# Задача 94
import math

with open("rosalind_cntq.txt") as f:
    n = int(f.readline().strip())
print(math.comb(n, 4))

# Задача 95
with open("rosalind_ling.txt") as f:
    s = f.read().strip()
n = len(s)


def build_sa(s):
    n = len(s)
    k = 1
    rank = [ord(c) for c in s]
    tmp = [0] * n
    sa = list(range(n))
    while True:
        sa.sort(key=lambda i: (rank[i], rank[i + k] if i + k < n else -1))
        tmp[sa[0]] = 0
        for i in range(1, n):
            a, b = sa[i - 1], sa[i]
            pa = (rank[a], rank[a + k] if a + k < n else -1)
            pb = (rank[b], rank[b + k] if b + k < n else -1)
            tmp[b] = tmp[a] + (pa != pb)
        rank, tmp = tmp, rank
        if rank[sa[-1]] == n - 1:
            break
        k <<= 1
    return sa, rank


def lcp_sum(s, sa, rank):
    n = len(s)
    h = 0
    total = 0
    for i in range(n):
        if rank[i] == 0:
            h = 0
            continue
        j = sa[rank[i] - 1]
        while i + h < n and j + h < n and s[i + h] == s[j + h]:
            h += 1
        total += h
        if h > 0:
            h -= 1
    return total


sa, rank = build_sa(s)
sub = n * (n + 1) // 2 - lcp_sum(s, sa, rank)
m = 0
pow4 = 1
for k in range(1, n + 1):
    if pow4 <= n - k + 1:
        pow4 *= 4
        m += pow4 // 4
    else:
        m += n - k + 1
print(sub / m)

# Задача 96
with open("rosalind_cset.txt") as f:
    rows = [ln.strip() for ln in f if ln.strip()]


def compat(r1, r2):
    seen = set()
    for a, b in zip(r1, r2):
        seen.add(a + b)
        if len(seen) == 4:
            return False
    return True


m = len(rows)
bad = [0] * m
for i in range(m):
    for j in range(i + 1, m):
        if not compat(rows[i], rows[j]):
            bad[i] += 1
            bad[j] += 1
drop = max(range(m), key=lambda i: bad[i])
for i, r in enumerate(rows):
    if i != drop:
        print(r)

# Задача 97
import math


def parse_unrooted_triples(tree_str, taxon_bit, full_mask):
    s = tree_str.strip().rstrip(";")
    nid = 0
    adj = {}
    labels = {}

    def new_node():
        nonlocal nid
        u = nid
        nid += 1
        adj[u] = []
        return u

    st = []
    cur = new_node()
    i = 0
    while i < len(s):
        ch = s[i]
        if ch == "(":
            st.append(cur)
            nxt = new_node()
            adj[cur].append(nxt)
            adj[nxt].append(cur)
            cur = nxt
            i += 1
        elif ch == ",":
            par = st[-1]
            nxt = new_node()
            adj[par].append(nxt)
            adj[nxt].append(par)
            cur = nxt
            i += 1
        elif ch == ")":
            cur = st.pop()
            i += 1
        else:
            j = i
            while j < len(s) and s[j] not in "(),":
                j += 1
            lbl = s[i:j].strip()
            if lbl:
                labels[cur] = lbl
            i = j
    root = next(u for u in adj if len(adj[u]) == 3)
    parent = {root: None}
    order = []
    q = [root]
    while q:
        u = q.pop()
        order.append(u)
        for v in adj[u]:
            if v != parent[u]:
                parent[v] = u
                q.append(v)
    sub = {}
    for u in reversed(order):
        if u in labels and len(adj[u]) == 1:
            sub[u] = taxon_bit[labels[u]]
        else:
            m = 0
            for v in adj[u]:
                if v != parent[u]:
                    m |= sub[v]
            sub[u] = m
    triples = []
    for u in order:
        if len(adj[u]) == 3:
            parts = []
            for v in adj[u]:
                if v == parent[u]:
                    parts.append(full_mask ^ sub[u])
                else:
                    parts.append(sub[v])
            triples.append(tuple(parts))
    return triples


with open("rosalind_qrtd.txt") as f:
    lines = [ln.strip() for ln in f if ln.strip()]
taxa = lines[0].split()
n = len(taxa)
taxon_bit = {t: 1 << i for i, t in enumerate(taxa)}
full_mask = (1 << n) - 1
t1 = parse_unrooted_triples(lines[1], taxon_bit, full_mask)
t2 = parse_unrooted_triples(lines[2], taxon_bit, full_mask)
butterflies = 0
for a0, a1, a2 in t1:
    for b0, b1, b2 in t2:
        m00 = (a0 & b0).bit_count()
        m01 = (a0 & b1).bit_count()
        m02 = (a0 & b2).bit_count()
        m10 = (a1 & b0).bit_count()
        m11 = (a1 & b1).bit_count()
        m12 = (a1 & b2).bit_count()
        m20 = (a2 & b0).bit_count()
        m21 = (a2 & b1).bit_count()
        m22 = (a2 & b2).bit_count()
        if m00 >= 2:
            butterflies += (m00 * (m00 - 1) // 2) * (m11 * m22 + m12 * m21)
        if m01 >= 2:
            butterflies += (m01 * (m01 - 1) // 2) * (m10 * m22 + m12 * m20)
        if m02 >= 2:
            butterflies += (m02 * (m02 - 1) // 2) * (m10 * m21 + m11 * m20)
        if m10 >= 2:
            butterflies += (m10 * (m10 - 1) // 2) * (m01 * m22 + m02 * m21)
        if m11 >= 2:
            butterflies += (m11 * (m11 - 1) // 2) * (m00 * m22 + m02 * m20)
        if m12 >= 2:
            butterflies += (m12 * (m12 - 1) // 2) * (m00 * m21 + m01 * m20)
        if m20 >= 2:
            butterflies += (m20 * (m20 - 1) // 2) * (m01 * m12 + m02 * m11)
        if m21 >= 2:
            butterflies += (m21 * (m21 - 1) // 2) * (m00 * m12 + m02 * m10)
        if m22 >= 2:
            butterflies += (m22 * (m22 - 1) // 2) * (m00 * m11 + m01 * m10)
shared = butterflies // 2
print(2 * (math.comb(n, 4) - shared))

# Задача 98
with open("rosalind_asmq.txt") as f:
    lens = sorted((len(ln.strip()) for ln in f if ln.strip()), reverse=True)
total = sum(lens)
n50 = n75 = None
acc = 0
for x in lens:
    acc += x
    if n50 is None and acc * 2 >= total:
        n50 = x
    if n75 is None and acc * 4 >= total * 3:
        n75 = x
        break
print(n50, n75)

# Задача 99
from collections import Counter

with open("rosalind_grep.txt") as f:
    reads = [ln.strip() for ln in f if ln.strip()]
k = len(reads[0]) - 1
edges = {}
for r in reads[1:]:
    u, v = r[:-1], r[1:]
    edges.setdefault(u, Counter())[v] += 1
results = set()
total_steps = len(reads)


def dfs(u, path, left):
    if left == 0:
        if u == reads[0][:-1]:
            results.add("".join(path))
        return
    if u not in edges:
        return
    for v in list(edges[u].keys()):
        if edges[u][v] > 0:
            edges[u][v] -= 1
            path.append(v[0])
            dfs(v, path, left - 1)
            path.pop()
            edges[u][v] += 1


dfs(reads[0][1:], [reads[0][0], reads[0][1]], total_steps - 1)
for s in results:
    print(s)

# Задача 100
with open("rosalind_gaff.txt") as f:
    raw = f.read().strip().split(">")[1:]
s, t = ["".join(b.splitlines()[1:]) for b in raw]
aa = "ARNDCQEGHILKMFPSTWYV"
idx = {ch: i for i, ch in enumerate(aa)}
blosum62 = [
    [4, -1, -2, -2, 0, -1, -1, 0, -2, -1, -1, -1, -1, -2, -1, 1, 0, -3, -2, 0],
    [-1, 5, 0, -2, -3, 1, 0, -2, 0, -3, -2, 2, -1, -3, -2, -1, -1, -3, -2, -3],
    [-2, 0, 6, 1, -3, 0, 0, 0, 1, -3, -3, 0, -2, -3, -2, 1, 0, -4, -2, -3],
    [-2, -2, 1, 6, -3, 0, 2, -1, -1, -3, -4, -1, -3, -3, -1, 0, -1, -4, -3, -3],
    [0, -3, -3, -3, 9, -3, -4, -3, -3, -1, -1, -3, -1, -2, -3, -1, -1, -2, -2, -1],
    [-1, 1, 0, 0, -3, 5, 2, -2, 0, -3, -2, 1, 0, -3, -1, 0, -1, -2, -1, -2],
    [-1, 0, 0, 2, -4, 2, 5, -2, 0, -3, -3, 1, -2, -3, -1, 0, -1, -3, -2, -2],
    [0, -2, 0, -1, -3, -2, -2, 6, -2, -4, -4, -2, -3, -3, -2, 0, -2, -2, -3, -3],
    [-2, 0, 1, -1, -3, 0, 0, -2, 8, -3, -3, -1, -2, -1, -2, -1, -2, -2, 2, -3],
    [-1, -3, -3, -3, -1, -3, -3, -4, -3, 4, 2, -3, 1, 0, -3, -2, -1, -3, -1, 3],
    [-1, -2, -3, -4, -1, -2, -3, -4, -3, 2, 4, -2, 2, 0, -3, -2, -1, -2, -1, 1],
    [-1, 2, 0, -1, -3, 1, 1, -2, -1, -3, -2, 5, -1, -3, -1, 0, -1, -3, -2, -2],
    [-1, -1, -2, -3, -1, 0, -2, -3, -2, 1, 2, -1, 5, 0, -2, -1, -1, -1, -1, 1],
    [-2, -3, -3, -3, -2, -3, -3, -3, -1, 0, 0, -3, 0, 6, -4, -2, -2, 1, 3, -1],
    [-1, -2, -2, -1, -3, -1, -1, -2, -2, -3, -3, -1, -2, -4, 7, -1, -1, -4, -3, -2],
    [1, -1, 1, 0, -1, 0, 0, 0, -1, -2, -2, 0, -1, -2, -1, 4, 1, -3, -2, -2],
    [0, -1, 0, -1, -1, -1, -1, -2, -2, -1, -1, -1, -1, -2, -1, 1, 5, -2, -2, 0],
    [-3, -3, -4, -4, -2, -2, -3, -2, -2, -3, -2, -3, -1, 1, -4, -3, -2, 11, 2, -3],
    [-2, -2, -2, -3, -2, -1, -2, -3, 2, -1, -1, -2, -1, 3, -3, -2, -2, 2, 7, -1],
    [0, -3, -3, -3, -1, -2, -2, -3, -3, 3, 1, -2, 1, -1, -2, -2, 0, -3, -1, 4],
]
n, m = len(s), len(t)
NEG = -(10**9)
M = [[NEG] * (m + 1) for _ in range(n + 1)]
D = [[NEG] * (m + 1) for _ in range(n + 1)]
I = [[NEG] * (m + 1) for _ in range(n + 1)]
bm = [[0] * (m + 1) for _ in range(n + 1)]
bd = [[0] * (m + 1) for _ in range(n + 1)]
bi = [[0] * (m + 1) for _ in range(n + 1)]
M[0][0] = 0
for i in range(1, n + 1):
    D[i][0] = -11 - (i - 1)
    bd[i][0] = 1 if i > 1 else 0
for j in range(1, m + 1):
    I[0][j] = -11 - (j - 1)
    bi[0][j] = 2 if j > 1 else 0
for i in range(1, n + 1):
    rs = blosum62[idx[s[i - 1]]]
    for j in range(1, m + 1):
        vals = (M[i - 1][j] - 11, D[i - 1][j] - 1, I[i - 1][j] - 11)
        st = max(range(3), key=lambda k: vals[k])
        D[i][j] = vals[st]
        bd[i][j] = st
        vals = (M[i][j - 1] - 11, D[i][j - 1] - 11, I[i][j - 1] - 1)
        st = max(range(3), key=lambda k: vals[k])
        I[i][j] = vals[st]
        bi[i][j] = st
        sc = rs[idx[t[j - 1]]]
        vals = (M[i - 1][j - 1], D[i - 1][j - 1], I[i - 1][j - 1])
        st = max(range(3), key=lambda k: vals[k])
        M[i][j] = vals[st] + sc
        bm[i][j] = st
end_vals = (M[n][m], D[n][m], I[n][m])
state = max(range(3), key=lambda k: end_vals[k])
print(end_vals[state])
as_, at_ = [], []
i, j = n, m
while i > 0 or j > 0:
    if state == 0:
        state = bm[i][j]
        as_.append(s[i - 1])
        at_.append(t[j - 1])
        i -= 1
        j -= 1
    elif state == 1:
        state = bd[i][j]
        as_.append(s[i - 1])
        at_.append("-")
        i -= 1
    else:
        state = bi[i][j]
        as_.append("-")
        at_.append(t[j - 1])
        j -= 1
print("".join(reversed(as_)))
print("".join(reversed(at_)))

# Задача 101
with open("rosalind_sims.txt") as f:
    raw = f.read().strip().split(">")[1:]
s, t = ["".join(b.splitlines()[1:]) for b in raw]
n, m = len(s), len(t)
dp = [[0] * (m + 1) for _ in range(n + 1)]
bt = [[0] * (m + 1) for _ in range(n + 1)]
for j in range(1, m + 1):
    dp[0][j] = -j
    bt[0][j] = 3
for i in range(1, n + 1):
    si = s[i - 1]
    dpi, dpp, bti = dp[i], dp[i - 1], bt[i]
    for j in range(1, m + 1):
        d = dpp[j - 1] + (1 if si == t[j - 1] else -1)
        u = dpp[j] - 1
        l = dpi[j - 1] - 1
        if d >= u and d >= l:
            dpi[j] = d
            bti[j] = 1
        elif u >= l:
            dpi[j] = u
            bti[j] = 2
        else:
            dpi[j] = l
            bti[j] = 3
bi = max(range(n + 1), key=lambda i: dp[i][m])
print(dp[bi][m])
as_, at_ = [], []
i, j = bi, m
while j > 0:
    mv = bt[i][j]
    if mv == 1:
        as_.append(s[i - 1])
        at_.append(t[j - 1])
        i -= 1
        j -= 1
    elif mv == 2:
        as_.append(s[i - 1])
        at_.append("-")
        i -= 1
    else:
        as_.append("-")
        at_.append(t[j - 1])
        j -= 1
print("".join(reversed(as_)))
print("".join(reversed(at_)))

# Задача 102
with open("rosalind_laff.txt") as f:
    raw = f.read().strip().split(">")[1:]
s, t = ["".join(b.splitlines()[1:]) for b in raw]
aa = "ARNDCQEGHILKMFPSTWYV"
idx = {ch: i for i, ch in enumerate(aa)}
blosum62 = [
    [4, -1, -2, -2, 0, -1, -1, 0, -2, -1, -1, -1, -1, -2, -1, 1, 0, -3, -2, 0],
    [-1, 5, 0, -2, -3, 1, 0, -2, 0, -3, -2, 2, -1, -3, -2, -1, -1, -3, -2, -3],
    [-2, 0, 6, 1, -3, 0, 0, 0, 1, -3, -3, 0, -2, -3, -2, 1, 0, -4, -2, -3],
    [-2, -2, 1, 6, -3, 0, 2, -1, -1, -3, -4, -1, -3, -3, -1, 0, -1, -4, -3, -3],
    [0, -3, -3, -3, 9, -3, -4, -3, -3, -1, -1, -3, -1, -2, -3, -1, -1, -2, -2, -1],
    [-1, 1, 0, 0, -3, 5, 2, -2, 0, -3, -2, 1, 0, -3, -1, 0, -1, -2, -1, -2],
    [-1, 0, 0, 2, -4, 2, 5, -2, 0, -3, -3, 1, -2, -3, -1, 0, -1, -3, -2, -2],
    [0, -2, 0, -1, -3, -2, -2, 6, -2, -4, -4, -2, -3, -3, -2, 0, -2, -2, -3, -3],
    [-2, 0, 1, -1, -3, 0, 0, -2, 8, -3, -3, -1, -2, -1, -2, -1, -2, -2, 2, -3],
    [-1, -3, -3, -3, -1, -3, -3, -4, -3, 4, 2, -3, 1, 0, -3, -2, -1, -3, -1, 3],
    [-1, -2, -3, -4, -1, -2, -3, -4, -3, 2, 4, -2, 2, 0, -3, -2, -1, -2, -1, 1],
    [-1, 2, 0, -1, -3, 1, 1, -2, -1, -3, -2, 5, -1, -3, -1, 0, -1, -3, -2, -2],
    [-1, -1, -2, -3, -1, 0, -2, -3, -2, 1, 2, -1, 5, 0, -2, -1, -1, -1, -1, 1],
    [-2, -3, -3, -3, -2, -3, -3, -3, -1, 0, 0, -3, 0, 6, -4, -2, -2, 1, 3, -1],
    [-1, -2, -2, -1, -3, -1, -1, -2, -2, -3, -3, -1, -2, -4, 7, -1, -1, -4, -3, -2],
    [1, -1, 1, 0, -1, 0, 0, 0, -1, -2, -2, 0, -1, -2, -1, 4, 1, -3, -2, -2],
    [0, -1, 0, -1, -1, -1, -1, -2, -2, -1, -1, -1, -1, -2, -1, 1, 5, -2, -2, 0],
    [-3, -3, -4, -4, -2, -2, -3, -2, -2, -3, -2, -3, -1, 1, -4, -3, -2, 11, 2, -3],
    [-2, -2, -2, -3, -2, -1, -2, -3, 2, -1, -1, -2, -1, 3, -3, -2, -2, 2, 7, -1],
    [0, -3, -3, -3, -1, -2, -2, -3, -3, 3, 1, -2, 1, -1, -2, -2, 0, -3, -1, 4],
]
n, m = len(s), len(t)
t_idx = [idx[c] for c in t]
NEG = -(10**9)
pm = [0] * (m + 1)
pms = [(0, 0)] * (m + 1)
pd = [NEG] * (m + 1)
pds = [(0, 0)] * (m + 1)
pi = [NEG] * (m + 1)
pis = [(0, 0)] * (m + 1)
best_val = 0
best_span = (0, 0, 0, 0)
for i in range(1, n + 1):
    rs = blosum62[idx[s[i - 1]]]
    cm = [0] * (m + 1)
    cms = [(i, 0)] * (m + 1)
    cd = [NEG] * (m + 1)
    cds = [(0, 0)] * (m + 1)
    ci = [NEG] * (m + 1)
    cis = [(0, 0)] * (m + 1)
    for j in range(1, m + 1):
        dm_o = pm[j] - 11
        dm_e = pd[j] - 1
        if dm_o >= dm_e:
            cd[j] = dm_o
            cds[j] = pms[j]
        else:
            cd[j] = dm_e
            cds[j] = pds[j]
        im_o = cm[j - 1] - 11
        im_e = ci[j - 1] - 1
        if im_o >= im_e:
            ci[j] = im_o
            cis[j] = cms[j - 1]
        else:
            ci[j] = im_e
            cis[j] = cis[j - 1]
        sc = rs[t_idx[j - 1]]
        v0 = pm[j - 1] + sc
        v1 = cd[j]
        v2 = ci[j]
        if v0 >= v1 and v0 >= v2 and v0 > 0:
            cm[j] = v0
            cms[j] = pms[j - 1] if pm[j - 1] > 0 else (i - 1, j - 1)
        elif v1 >= v2 and v1 > 0:
            cm[j] = v1
            cms[j] = cds[j]
        elif v2 > 0:
            cm[j] = v2
            cms[j] = cis[j]
        else:
            cm[j] = 0
            cms[j] = (i, j)
        if cm[j] > best_val:
            best_val = cm[j]
            si, sj = cms[j]
            best_span = (si, i, sj, j)
    pm, pms, pd, pds, pi, pis = cm, cms, cd, cds, ci, cis
si, ei, sj, ej = best_span
print(best_val)
print(s[si:ei])
print(t[sj:ej])

# Задача 103
import math

with open("rosalind_foun.txt") as f:
    lines = [ln.strip() for ln in f if ln.strip()]
N, m = map(int, lines[0].split())
arr = list(map(int, lines[1].split()))
M = 2 * N
combs = [math.comb(M, j) for j in range(M + 1)]
trans = []
for r in range(M + 1):
    q = r / M
    p = 1.0 - q
    trans.append([combs[j] * (q**j) * (p ** (M - j)) for j in range(M + 1)])
out = [[0.0] * len(arr) for _ in range(m)]
for col, init_r in enumerate(arr):
    probs = [0.0] * (M + 1)
    probs[init_r] = 1.0
    for g in range(m):
        nxt = [0.0] * (M + 1)
        for r, pr in enumerate(probs):
            if pr == 0.0:
                continue
            row = trans[r]
            for j in range(M + 1):
                nxt[j] += pr * row[j]
        probs = nxt
        out[g][col] = math.log10(probs[0]) if probs[0] > 0 else float("-inf")
for row in out:
    print(*row)

# Задача 104
with open("rosalind_rsub.txt") as f:
    text = f.read().strip()
tree_line, fasta_part = text.split("\n", 1)
tree_str = tree_line.strip().rstrip(";")
seqs = {}
for b in fasta_part.strip().split(">")[1:]:
    ls = b.splitlines()
    seqs[ls[0].strip()] = "".join(ls[1:])
children = {}
pos = 0


def parse_rsub():
    global pos
    if tree_str[pos] == "(":
        pos += 1
        kids = [parse_rsub()]
        while tree_str[pos] == ",":
            pos += 1
            kids.append(parse_rsub())
        pos += 1
        j = pos
        while j < len(tree_str) and tree_str[j] not in "(),":
            j += 1
        name = tree_str[pos:j].strip()
        pos = j
        children[name] = kids
        return name
    j = pos
    while j < len(tree_str) and tree_str[j] not in "(),":
        j += 1
    name = tree_str[pos:j].strip()
    pos = j
    children[name] = []
    return name


root = parse_rsub()
L = len(next(iter(seqs.values())))


def walk(u, idx, state):
    su = seqs[u][idx]
    for v in children[u]:
        sv = seqs[v][idx]
        if sv == su:
            walk(v, idx, state)
        else:
            if state is not None and sv == state[0]:
                print(state[2], v, idx + 1, f"{state[0]}->{su}->{sv}")
            walk(v, idx, (su, sv, v))


for idx in range(L):
    walk(root, idx, None)

# Задача 105
with open("rosalind_ksim.txt") as f:
    lines = [ln.strip() for ln in f if ln.strip()]
k = int(lines[0])
s = lines[1]
t = lines[2]
ns, nt = len(s), len(t)
cands = set()
parts = k + 1
if ns < parts:
    cands.update(range(nt))
else:
    q, rem = divmod(ns, parts)
    seeds = {}
    p = 0
    for i in range(parts):
        slen = q + (1 if i < rem else 0)
        seed = s[p : p + slen]
        seeds.setdefault(seed, []).append(p)
        p += slen
    seed_lens = {len(sd) for sd in seeds}
    for slen in seed_lens:
        for pos in range(nt - slen + 1):
            sub = t[pos : pos + slen]
            if sub in seeds:
                for p0 in seeds[sub]:
                    lo = max(0, pos - p0 - k)
                    hi = min(nt - 1, pos - p0 + k)
                    for a in range(lo, hi + 1):
                        cands.add(a)
INF = k + 1
results = []
for a in sorted(cands):
    max_len = min(ns + k, nt - a)
    if max_len < ns - k:
        continue
    prev = [j if j <= k else INF for j in range(max_len + 1)]
    alive = True
    for i in range(1, ns + 1):
        si = s[i - 1]
        lo = max(0, i - k)
        hi = min(max_len, i + k)
        cur = [INF] * (max_len + 1)
        row_min = INF
        for j in range(lo, hi + 1):
            if j == 0:
                val = i
            else:
                val = prev[j - 1] if si == t[a + j - 1] else prev[j - 1] + 1
                if prev[j] + 1 < val:
                    val = prev[j] + 1
                if cur[j - 1] + 1 < val:
                    val = cur[j - 1] + 1
            if val <= k:
                cur[j] = val
                if val < row_min:
                    row_min = val
        if row_min > k:
            alive = False
            break
        prev = cur
    if alive:
        for j in range(max(0, ns - k), max_len + 1):
            if prev[j] <= k:
                results.append((a + 1, j))
for loc, length in results:
    print(loc, length)
