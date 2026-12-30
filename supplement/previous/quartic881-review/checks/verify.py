"""Independent 881 audit. No original calculation module or local point file is read."""

from arch import real
from bounds import arithmetic, independence, trace
from local import Local, examine, sqrt881
from lower import check
from pencil import F, mask9, support


def test_valuation_parity():
    """Only gamma_0 changes: split at 19.11, nonsplit at 19.8."""
    roots = {r % 19: r for r in sqrt881(19)}
    for residue, split in [(11, True), (8, False)]:
        place = Local(19, roots[residue])
        first = [root is not None for j, _, root in place.fibers if j == 0]
        assert first == ([True, True] if split else [False])
        place.classes(mask9)
        place.classes(mask9 * 19**2)  # Even shift preserves the square classes.
        try:
            place.classes(mask9 * 19)
        except AssertionError as error:
            if str(error) != f"odd component valuation at {place.name}":
                raise
        else:
            raise AssertionError(f"accepted an odd component valuation at {place.name}")


def run():
    test_valuation_parity()
    S = support()
    print("Checked the pencil and plane restrictions. Support", S)
    assert S == [2, 5, 11, 13, 19, 41, 61, 419, 881]
    entries = [examine(q, r) for q in S for r in sqrt881(q)]
    print(
        "Place, invariant in halves, witnesses, last search index, match to first (zero-based)"
    )
    for entry in entries:
        print(*entry)
    for s in (-1, 1):
        A, points, match, bits = real(s)
        print("Real", s, "alpha signs", A, "point signs", points)
        assert match and bits == {0}
    # A square combined norm alone is insufficient.
    assert real(1, F(1))[2:] == (False, {0, 1})
    contributing = {name for name, t, *_ in entries if t}
    assert len(entries) == 17 and contributing == {
        "2.103",
        "2.153",
        "5.4",
        "19.11",
        "881.0",
    }
    print("Higher sum = 1/2")
    check()
    print("Lower minor is nonsingular")
    arithmetic()
    trace()
    independence()


if __name__ == "__main__":
    run()
