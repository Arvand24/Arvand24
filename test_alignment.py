from alignment import needleman_wunsch, smith_waterman


def test_nw_small():
    assert needleman_wunsch("AG", "AT") == (0, "AG", "AT")


def test_nw_identical():
    s, x, y = needleman_wunsch("ACGT", "ACGT")
    assert s == 4 and x == y == "ACGT"


def test_nw_empty():
    assert needleman_wunsch("", "ACG") == (-3, "---", "ACG")
    assert needleman_wunsch("", "") == (0, "", "")


def test_nw_alignment_lengths_match():
    _, x, y = needleman_wunsch("GATTACA", "GCATGCU")
    assert len(x) == len(y)
    assert x.replace("-", "") == "GATTACA"
    assert y.replace("-", "") == "GCATGCU"


def test_nw_gap_penalty_changes_result():
    s1, _, _ = needleman_wunsch("GATTACA", "GCATGCU", gap=-1)
    s2, _, _ = needleman_wunsch("GATTACA", "GCATGCU", gap=-3)
    assert s2 <= s1


def test_sw_finds_local_match():
    s, x, y = smith_waterman("GGTTGACTA", "TGTTACGG")
    assert (s, x, y) == (4, "GTTGAC", "GTT-AC")


def test_sw_no_similarity():
    assert smith_waterman("AAAA", "CCCC") == (0, "", "")


def test_sw_never_negative():
    s, _, _ = smith_waterman("ACGT", "TGCA")
    assert s >= 0
