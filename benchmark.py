"""Compare index + seed-and-extend with the naive scan on a synthetic genome.
Replace the synthetic genome with a real FASTA to test on real data:
    genome = read_fasta("genome.fasta")
"""
import random, time
from miniblast import build_kmer_index, seed_and_extend, naive_best_hit

random.seed(1)


def random_dna(n):
    return "".join(random.choice("ACGT") for _ in range(n))


def mutate(s, rate):
    out = []
    for c in s:
        out.append(random.choice([x for x in "ACGT" if x != c]) if random.random() < rate else c)
    return "".join(out)


K = 11
for n in (20_000, 50_000, 100_000):
    genome = random_dna(n)
    start = random.randint(0, n - 200)
    query = mutate(genome[start:start + 150], 0.05)

    t0 = time.perf_counter()
    index = build_kmer_index(genome, K)
    t_index = time.perf_counter() - t0

    t0 = time.perf_counter()
    hits = seed_and_extend(genome, index, query, K)
    t_seed = time.perf_counter() - t0

    t0 = time.perf_counter()
    score, pos = naive_best_hit(genome, query)
    t_naive = time.perf_counter() - t0

    ok = hits and abs(hits[0][1] - pos) <= 5
    print(f"n={n:>7}  index={t_index:.3f}s  search={t_seed:.4f}s  naive={t_naive:.3f}s  same location: {bool(ok)}")
