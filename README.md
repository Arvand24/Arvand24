# Sequence Alignment Toolkit (Needleman-Wunsch & Smith-Waterman)

Pure-Python implementations of two classic dynamic-programming algorithms for comparing biological sequences, written from scratch (no Biopython inside the algorithms).

## Why this matters
Comparing a new DNA/protein sequence with known ones is a core bioinformatics task (gene function, mutation analysis, evolution). Naive comparison of every possible alignment grows exponentially; dynamic programming solves it by reusing the best score of smaller prefixes.

## What is implemented
- **Needleman-Wunsch** (global alignment): aligns two sequences end to end.
- **Smith-Waterman** (local alignment): finds the best matching region only.
- Linear gap penalty; configurable match / mismatch / gap scores.

## Example
```python
from alignment import needleman_wunsch, smith_waterman

needleman_wunsch("GATTACA", "GCATGCU")
# (0, 'G-ATTACA', 'GCA-TGCU')

smith_waterman("GGTTGACTA", "TGTTACGG")
# (4, 'GTTGAC', 'GTT-AC')
```

## How it works
1. Build a table `F[i][j]` = best score aligning the first `i` letters of A with the first `j` letters of B.
2. Each cell is the maximum of: diagonal (match or mismatch), up (gap in B), left (gap in A).
3. Global: start the traceback at the bottom-right cell. Local: scores never go below 0, and traceback starts at the highest cell.

## Complexity
Time O(m·n), memory O(m·n), where m and n are the sequence lengths.

## Tests
```
python -c "import test_alignment as t; [getattr(t,n)() for n in dir(t) if n.startswith('test_')]"
```
(or `pytest` if installed). Tests cover small cases, identical sequences, empty input, alignment length consistency, and gap-penalty effects.

## Limitations
- Linear gap penalty only (no affine gaps); real tools such as BLAST use more refined scoring.
- Quadratic memory makes it unsuitable for whole genomes.
- Scores are simple and not based on a substitution matrix (e.g. BLOSUM62).
- When several alignments have the same score, only one is returned.

## What I learned
(Write 3-4 sentences in your own words: what surprised you, what was hard, what you would improve.)
