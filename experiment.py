"""Effect of k, coverage and sequencing errors on assembly quality."""
import random
from assembler import *

rng = random.Random(7)
base = "".join(rng.choice("ACGT") for _ in range(4000))
repeat = base[500:530]                      # plant a 30-letter repeat
genome = base[:2000] + repeat + base[2000:]  # genome length 4030
READ = 100


def evaluate(reads, k, min_count):
    g, ind = build_graph(count_kmers(reads, k), min_count)
    contigs = assemble_contigs(g, ind)
    ok = all(c in genome for c in contigs)   # every contig must be real genome
    longest = len(contigs[0]) if contigs else 0
    return len(contigs), longest, n50(contigs), ok


print("Error-free reads, coverage 30")
print(" k   contigs  longest  N50   all contigs are genome substrings")
reads = simulate_reads(genome, READ, 30)
for k in (11, 15, 21, 31, 41):
    n, longest, n50v, ok = evaluate(reads, k, 1)
    print(f"{k:>3} {n:>8} {longest:>8} {n50v:>6}   {ok}")

print("\nWith 0.5% sequencing errors, k=31, coverage 30")
reads_err = simulate_reads(genome, READ, 30, error_rate=0.005, seed=2)
for mc in (1, 2, 3):
    n, longest, n50v, ok = evaluate(reads_err, 31, mc)
    print(f" min_count={mc}: contigs={n}, longest={longest}, N50={n50v}, all real={ok}")

print("\nCoverage effect (error-free, k=31)")
for cov in (3, 5, 10, 30):
    r = simulate_reads(genome, READ, cov, seed=3)
    n, longest, n50v, ok = evaluate(r, 31, 1)
    print(f" coverage={cov:>2}: contigs={n}, longest={longest}, N50={n50v}, all real={ok}")

print("\nEulerian assembly on a genome without repeats (error-free, k=31)")
clean = base[:3000]
r = simulate_reads(clean, READ, 30)
g, ind = build_graph(count_kmers(r, 31))
print(" reconstructed exactly:", eulerian_assembly(g, ind) == clean)
