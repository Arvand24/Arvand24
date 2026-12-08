"""Pairwise sequence alignment with dynamic programming.

Needleman-Wunsch (global) and Smith-Waterman (local), linear gap penalty.
Time O(m*n), memory O(m*n) for m = len(a), n = len(b).
"""


def _score(x, y, match, mismatch):
    return match if x == y else mismatch


def needleman_wunsch(a, b, match=1, mismatch=-1, gap=-1):
    """Global alignment. Returns (score, aligned_a, aligned_b)."""
    m, n = len(a), len(b)
    F = [[0] * (n + 1) for _ in range(m + 1)]
    for i in range(1, m + 1):
        F[i][0] = i * gap
    for j in range(1, n + 1):
        F[0][j] = j * gap

    for i in range(1, m + 1):
        for j in range(1, n + 1):
            F[i][j] = max(
                F[i - 1][j - 1] + _score(a[i - 1], b[j - 1], match, mismatch),
                F[i - 1][j] + gap,
                F[i][j - 1] + gap,
            )

    # traceback: prefer diagonal, then up, then left
    i, j, ra, rb = m, n, [], []
    while i > 0 or j > 0:
        if i > 0 and j > 0 and F[i][j] == F[i - 1][j - 1] + _score(
            a[i - 1], b[j - 1], match, mismatch
        ):
            ra.append(a[i - 1]); rb.append(b[j - 1]); i -= 1; j -= 1
        elif i > 0 and F[i][j] == F[i - 1][j] + gap:
            ra.append(a[i - 1]); rb.append("-"); i -= 1
        else:
            ra.append("-"); rb.append(b[j - 1]); j -= 1
    return F[m][n], "".join(reversed(ra)), "".join(reversed(rb))


def smith_waterman(a, b, match=1, mismatch=-1, gap=-1):
    """Local alignment. Returns (score, aligned_a, aligned_b)."""
    m, n = len(a), len(b)
    H = [[0] * (n + 1) for _ in range(m + 1)]
    best, best_pos = 0, (0, 0)

    for i in range(1, m + 1):
        for j in range(1, n + 1):
            H[i][j] = max(
                0,
                H[i - 1][j - 1] + _score(a[i - 1], b[j - 1], match, mismatch),
                H[i - 1][j] + gap,
                H[i][j - 1] + gap,
            )
            if H[i][j] > best:
                best, best_pos = H[i][j], (i, j)

    # traceback from the best cell until the score drops to 0
    i, j = best_pos
    ra, rb = [], []
    while i > 0 and j > 0 and H[i][j] > 0:
        if H[i][j] == H[i - 1][j - 1] + _score(a[i - 1], b[j - 1], match, mismatch):
            ra.append(a[i - 1]); rb.append(b[j - 1]); i -= 1; j -= 1
        elif H[i][j] == H[i - 1][j] + gap:
            ra.append(a[i - 1]); rb.append("-"); i -= 1
        else:
            ra.append("-"); rb.append(b[j - 1]); j -= 1
    return best, "".join(reversed(ra)), "".join(reversed(rb))


if __name__ == "__main__":
    s, x, y = needleman_wunsch("GATTACA", "GCATGCU")
    print("Global:", s); print(x); print(y)
    s, x, y = smith_waterman("GGTTGACTA", "TGTTACGG")
    print("Local:", s); print(x); print(y)
