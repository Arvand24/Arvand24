import random
from assembler import *


def _genome(n, seed=0):
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(n))


def test_euler_reconstructs_simple_genome():
    g = _genome(800)
    reads = simulate_reads(g, 60, 40)
    out, ind = build_graph(count_kmers(reads, 25))
    assert eulerian_assembly(out, ind) == g


def test_contigs_are_substrings_even_with_repeat():
    g = _genome(1500)
    g = g[:300] + g[100:140] + g[300:]        # insert a 40-letter repeat
    reads = simulate_reads(g, 80, 40)
    out, ind = build_graph(count_kmers(reads, 21))
    contigs = assemble_contigs(out, ind)
    assert contigs and all(c in g for c in contigs)


def test_error_filter_removes_false_kmers():
    g = _genome(1500)
    reads = simulate_reads(g, 80, 40, error_rate=0.005, seed=1)
    out, ind = build_graph(count_kmers(reads, 31), min_count=3)
    contigs = assemble_contigs(out, ind)
    assert contigs and all(c in g for c in contigs)


def test_n50():
    assert n50(["A" * 10, "A" * 6, "A" * 4]) == 10
    assert n50([]) == 0


def test_no_edges():
    assert eulerian_assembly({}, {}) is None
