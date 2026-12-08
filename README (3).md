# Genome Assembly with a de Bruijn Graph

A from-scratch short-read assembler. It rebuilds a genome from many short, overlapping reads using a de Bruijn graph, and measures how k, coverage and sequencing errors affect the result. All data here is simulated, so the true genome is known and every result can be verified.

## Problem
Sequencing machines produce millions of short reads, not the whole genome. Comparing every pair of reads for overlaps does not scale. A de Bruijn graph avoids pairwise comparison.

## Approach
1. Cut every read into k-mers and count them.
2. Each k-mer is an **edge** from its (k-1)-letter prefix to its (k-1)-letter suffix. Overlaps between reads become shared nodes automatically.
3. Spell the genome by walking the graph:
   - `eulerian_assembly`: a single path through every edge (Hierholzer's algorithm, O(E)). Works when the genome has no repeats longer than k-1 and coverage is complete.
   - `assemble_contigs`: maximal non-branching paths (unitigs). Works with repeats and errors, but returns several pieces (contigs).
4. Drop k-mers seen fewer than `min_count` times to remove sequencing errors.

## Results (simulated genome of 4,030 letters containing a planted 30-letter repeat, reads of length 100)

**Effect of k (error-free reads, coverage 30)**
| k | contigs | longest | N50 | all contigs real |
|---|---|---|---|---|
| 11 | 16 | 667 | 338 | yes |
| 15 | 4 | 2014 | 1497 | yes |
| 21 | 4 | 2020 | 1509 | yes |
| 31 | 4 | 2030 | 1529 | yes |
| 41 | 1 | 4030 | 4030 | yes |

Small k makes repeats and chance matches branch the graph (many short contigs). When k is longer than the repeat, the graph becomes a single path and the whole genome is recovered.

**Effect of coverage (error-free, k = 31)**: coverage 3 gives 22 contigs (N50 235); coverage 5 gives 13 (N50 654); coverage 10 gives 6 (N50 1206); coverage 30 gives 4 (N50 1529). Low coverage leaves gaps because some regions are never sequenced.

**Effect of sequencing errors (0.5% error rate, k = 31, coverage 30)**
| min_count | contigs | N50 | all contigs real |
|---|---|---|---|
| 1 | 1230 | 45 | no |
| 2 | 25 | 290 | no |
| 3 | 4 | 1529 | yes |

Every error creates up to k false k-mers, which shatters the graph. Filtering by count fixes it, but a threshold of 2 was not enough here, because the same error occasionally appears in two reads.

**Exact reconstruction:** on a 3,000-letter genome without repeats (error-free, k = 31), the Eulerian path reproduces the genome exactly.

## Complexity
- Counting k-mers: O(total read length)
- Building the graph: O(number of distinct k-mers)
- Eulerian path / contig extraction: O(E)

## Run
```
python experiment.py
python -c "import test_assembler as t; [getattr(t,n)() for n in dir(t) if n.startswith('test_')]"
```

## Limitations
- Simulated reads only; real reads have uneven coverage, strand differences (reverse complement) and non-random errors.
- Does not handle both strands, paired reads, or graph bubbles caused by errors.
- Contig correctness is checked against the known genome, which is only possible in simulation.
- Pure Python; real assemblers use memory-efficient data structures for large genomes.
- The reads simulator always includes one read from each end of the genome, since random sampling often misses the first and last letters.

## What I learned
(Write 3-4 sentences in your own words: why k matters, what errors do to the graph, what you would add next.)
