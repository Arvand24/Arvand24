"""Genome assembly with a de Bruijn graph.

Reads are cut into k-mers. Each k-mer is an edge from its (k-1)-prefix to its
(k-1)-suffix. Walking the graph spells out the genome:
  - eulerian_assembly(): one path that uses every edge (Hierholzer, O(E))
  - assemble_contigs():  maximal non-branching paths (robust to repeats/errors)
"""
import random
from collections import defaultdict, Counter


def simulate_reads(genome, read_len, coverage, error_rate=0.0, seed=0,
                   cover_ends=True):
    """Sample random reads (optionally with sequencing errors).
    Number of reads ~ coverage*len/read_len. Random sampling can miss the very
    first/last letters of the genome, so with cover_ends=True one read is
    taken from each end (like a real genome whose ends are always covered)."""
    rng = random.Random(seed)
    n_reads = int(coverage * len(genome) / read_len)
    reads = [genome[:read_len], genome[-read_len:]] if cover_ends else []
    for _ in range(n_reads):
        s = rng.randint(0, len(genome) - read_len)
        r = list(genome[s:s + read_len])
        for i in range(read_len):
            if rng.random() < error_rate:
                r[i] = rng.choice([c for c in "ACGT" if c != r[i]])
        reads.append("".join(r))
    return reads


def count_kmers(reads, k):
    counts = Counter()
    for r in reads:
        for i in range(len(r) - k + 1):
            counts[r[i:i + k]] += 1
    return counts


def build_graph(kmer_counts, min_count=1):
    """Return (out_edges, in_degree). Only k-mers seen >= min_count times
    become edges (low-count k-mers are most likely sequencing errors)."""
    out_edges = defaultdict(list)
    in_deg = defaultdict(int)
    for kmer, c in kmer_counts.items():
        if c < min_count:
            continue
        u, v = kmer[:-1], kmer[1:]
        out_edges[u].append(v)
        in_deg[v] += 1
        in_deg.setdefault(u, in_deg.get(u, 0))
    return out_edges, in_deg


def eulerian_assembly(out_edges, in_deg):
    """Hierholzer's algorithm for a directed graph. Returns the spelled
    sequence if one path uses every edge, else None."""
    n_edges = sum(len(v) for v in out_edges.values())
    if n_edges == 0:
        return None
    start = None
    for node in list(out_edges):
        if len(out_edges[node]) - in_deg.get(node, 0) == 1:
            start = node
            break
    if start is None:
        start = next(iter(out_edges))
    edges = {u: list(vs) for u, vs in out_edges.items()}
    stack, path = [start], []
    while stack:
        u = stack[-1]
        if edges.get(u):
            stack.append(edges[u].pop())
        else:
            path.append(stack.pop())
    path.reverse()
    if len(path) != n_edges + 1:
        return None
    return path[0] + "".join(node[-1] for node in path[1:])


def assemble_contigs(out_edges, in_deg):
    """Maximal non-branching paths (unitigs). Returns contigs, longest first."""
    def out_deg(n): return len(out_edges.get(n, ()))
    contigs = []
    for node in list(in_deg):
        if in_deg[node] == 1 and out_deg(node) == 1:
            continue  # inside a non-branching path, not a start
        for nxt in out_edges.get(node, ()):
            seq, cur = node + nxt[-1], nxt
            while in_deg[cur] == 1 and out_deg(cur) == 1:
                cur = out_edges[cur][0]
                seq += cur[-1]
            contigs.append(seq)
    return sorted(contigs, key=len, reverse=True)


def n50(contigs):
    lengths = sorted((len(c) for c in contigs), reverse=True)
    half, total = sum(lengths) / 2, 0
    for L in lengths:
        total += L
        if total >= half:
            return L
    return 0
