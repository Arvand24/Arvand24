import random
from miniblast import build_kmer_index, seed_and_extend, naive_best_hit


def test_index_positions():
    idx = build_kmer_index("ACGTACGT", 4)
    assert idx["ACGT"] == [0, 4]
    assert idx["CGTA"] == [1]


def test_exact_match_found():
    genome = "TTTTTACGTACGGATCCATTTT"
    hits = seed_and_extend(genome, build_kmer_index(genome, 5), "ACGTACGGATCC", 5, min_score=10)
    assert hits and hits[0][1] == 5 and hits[0][2] == 17


def test_match_with_mismatch_found():
    random.seed(0)
    g = "".join(random.choice("ACGT") for _ in range(2000))
    q = list(g[500:600]); q[50] = "A" if q[50] != "A" else "C"; q = "".join(q)
    hits = seed_and_extend(g, build_kmer_index(g, 8), q, 8)
    assert hits and abs(hits[0][1] - 500) <= 2


def test_no_hit_for_unrelated_query():
    g = "A" * 500
    assert seed_and_extend(g, build_kmer_index(g, 6), "CGCGCGCGCGCG", 6) == []


def test_agrees_with_naive():
    random.seed(3)
    g = "".join(random.choice("ACGT") for _ in range(3000))
    q = g[1200:1280]
    hits = seed_and_extend(g, build_kmer_index(g, 9), q, 9)
    _, pos = naive_best_hit(g, q)
    assert hits[0][1] == pos == 1200
