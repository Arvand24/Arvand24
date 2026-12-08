# Mini-BLAST: k-mer index + seed-and-extend

A small, from-scratch search tool in the spirit of BLAST. Given a genome and a short query sequence (which may contain mutations), it finds where the query matches, without comparing it against every position.

## Problem
Searching a query of length m in a genome of length n by scoring every position costs O(n·m). Genomes have millions to billions of letters, so this does not scale.

## Approach
1. **Index (once):** store every k-mer of the genome in a hash table (`k-mer -> positions`). O(n).
2. **Seed:** look up each k-mer of the query in the table. Exact k-mer hits are "seeds". Each lookup is O(1) on average.
3. **Extend:** from each seed, extend left and right with match/mismatch scoring and stop with an X-drop rule when the score falls too far below its best value.
4. **Report:** hits above a minimum score, sorted by score. Seeds that fall inside an already-extended hit (same diagonal) are skipped.

## Results (synthetic random genome, 150-letter query with 5% mutations, k = 11)
| Genome length | Index build | Seed-and-extend search | Naive scan |
|---|---|---|---|
| 20,000 | 0.008 s | 0.0001 s | 0.144 s |
| 50,000 | 0.021 s | 0.0001 s | 0.361 s |
| 100,000 | 0.054 s | 0.0001 s | 0.729 s |

In every run the best hit matched the naive scan's location. The naive scan grows linearly with genome size, while the search is nearly independent of it once the index exists (the index itself is built once).

Run on real data: download a small genome FASTA from NCBI (for example a phage genome), save it as `genome.fasta`, and use `read_fasta("genome.fasta")` in `benchmark.py`.

## Complexity
- Index: O(n) time, O(n) memory
- Search: O(m) lookups, plus extension work per seed
- Naive baseline: O(n·m)

## Tests
```
python -c "import test_miniblast as t; [getattr(t,n)() for n in dir(t) if n.startswith('test_')]"
```
Covers index positions, exact matches, matches with a mismatch, unrelated queries, and agreement with the naive scan.

## Limitations
- **Ungapped** extension only (no insertions/deletions); real BLAST uses gapped alignment.
- Exact seeds only: a query with mutations spaced closer than k may produce no seed. Smaller k is more sensitive but slower and noisier.
- Reverse-complement strand is not searched.
- Scores are simple (+2 match, -3 mismatch), not statistical significance (no E-values).
- Tested on synthetic data and small inputs; large genomes need a more memory-efficient index.

## What I learned
(Write 3-4 sentences in your own words: why hashing makes the search fast, how k affects the results, what you would improve.)
