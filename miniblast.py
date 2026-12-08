"""Mini-BLAST: k-mer index + seed-and-extend search (ungapped).

Idea: instead of comparing the query with every position of the genome,
index every k-mer of the genome in a hash table once, find exact k-mer
"seeds" shared with the query, and extend each seed left and right while
the score stays good (X-drop). Index build is O(n); each query k-mer lookup
is O(1) on average.
"""
from collections import defaultdict


def read_fasta(path):
    """Read the first sequence of a FASTA file. Returns an upper-case string."""
    seq = []
    with open(path) as f:
        for line in f:
            if line.startswith(">"):
                if seq:
                    break
                continue
            seq.append(line.strip().upper())
    return "".join(seq)


def build_kmer_index(seq, k):
    """Map every k-mer to the list of positions where it occurs. O(n)."""
    index = defaultdict(list)
    for i in range(len(seq) - k + 1):
        index[seq[i:i + k]].append(i)
    return index


def _extend(seq, query, r, q, k, match, mismatch, xdrop):
    """Extend a seed (seq[r:r+k] == query[q:q+k]) both ways with X-drop.
    Returns (score, ref_start, ref_end, query_start, query_end)."""
    score = k * match
    # extend right
    best_r, best_score, cur = 0, 0, 0
    i, j = r + k, q + k
    steps = 0
    while i < len(seq) and j < len(query):
        cur += match if seq[i] == query[j] else mismatch
        steps += 1
        if cur > best_score:
            best_score, best_r = cur, steps
        if best_score - cur > xdrop:
            break
        i += 1; j += 1
    score += best_score
    right = best_r
    # extend left
    best_l, best_score, cur = 0, 0, 0
    i, j = r - 1, q - 1
    steps = 0
    while i >= 0 and j >= 0:
        cur += match if seq[i] == query[j] else mismatch
        steps += 1
        if cur > best_score:
            best_score, best_l = cur, steps
        if best_score - cur > xdrop:
            break
        i -= 1; j -= 1
    score += best_score
    return score, r - best_l, r + k + right, q - best_l, q + k + right


def seed_and_extend(seq, index, query, k, match=2, mismatch=-3, xdrop=6,
                    min_score=20):
    """Find high-scoring ungapped matches of `query` in `seq`.
    Returns hits sorted by score: (score, ref_start, ref_end, q_start, q_end)."""
    hits = []
    covered = {}  # diagonal -> furthest query position already covered
    for q in range(len(query) - k + 1):
        for r in index.get(query[q:q + k], ()):
            diag = r - q
            if covered.get(diag, -1) >= q:
                continue  # this seed lies inside a hit we already extended
            hit = _extend(seq, query, r, q, k, match, mismatch, xdrop)
            covered[diag] = hit[4]
            if hit[0] >= min_score:
                hits.append(hit)
    hits.sort(reverse=True)
    return hits


def naive_best_hit(seq, query, match=2, mismatch=-3):
    """Baseline: score the query at every position of the genome. O(n*m)."""
    m = len(query)
    best = (float("-inf"), -1)
    for r in range(len(seq) - m + 1):
        s = 0
        for j in range(m):
            s += match if seq[r + j] == query[j] else mismatch
        if s > best[0]:
            best = (s, r)
    return best
