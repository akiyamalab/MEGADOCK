"""Calculate the MEGADOCK protein-protein interaction score (E)."""
# Copyright (C) 2014-2026 Institute of Science Tokyo
# Contact address: Institute of Science Tokyo, AKIYAMA Lab.

import math
import os
import sys


class UndefinedScoreError(ValueError):
    """The selected scores have zero variance."""


def _read_scores(path, *, ranking=False):
    # Read bytes so that names in the header and ranking labels need no encoding.
    header, separator, column = (0, b"\t", 1) if ranking else (4, None, 6)
    scores = []
    with open(path, "rb") as stream:
        for _ in range(header):
            if not stream.readline():
                raise ValueError(f"incomplete header in {path}")
        for row, line in enumerate(stream, header + 1):
            try:
                field = line.split(separator)[column]
                value = float(field)
                # Python accepts digit separators, unlike the original file format.
                if b"_" in field or not math.isfinite(value):
                    raise ValueError
            except (IndexError, ValueError):
                raise ValueError(f"invalid score in {path} at line {row}") from None
            scores.append(value)
    return scores


def calculate_ppiscore(outfile, count, ordering=None):
    """Return the unrounded population z-score of the first of count predictions.

    Read MEGADOCK scores from column 7 of outfile. An optional tab-separated
    ordering file ranks all rows by ascending column 2 before selection.
    Paths may be strings or path-like objects. Raise OSError for file errors
    and ValueError for invalid data, invalid counts or zero variance.
    """
    if isinstance(count, bool) or not isinstance(count, int) or count < 1:
        raise ValueError("count must be a positive integer")
    scores = _read_scores(outfile)
    if len(scores) < count:
        raise ValueError(f"fewer than {count} predictions in {outfile}")

    if ordering is None:
        selected = scores[:count]
    else:
        keys = _read_scores(ordering, ranking=True)
        if len(keys) != len(scores):
            raise ValueError(f"expected one ranking row per prediction in {ordering}")
        # Stable sorting preserves the input order for equal external scores.
        order = sorted(range(len(scores)), key=keys.__getitem__)
        selected = [scores[i] for i in order[:count]]

    # A rounded mean can differ from the common value for identical decimals.
    if all(score == selected[0] for score in selected):
        raise UndefinedScoreError("selected scores have zero variance")

    # Keep the two passes and sequential accumulation of the original CLI.
    total = 0.0
    for score in selected:
        total += score
    mean = total / count
    variance = 0.0
    for score in selected:
        delta = score - mean
        variance += delta * delta
    std = math.sqrt(variance / count)
    if std == 0:
        raise UndefinedScoreError("selected scores have zero variance")
    if not math.isfinite(std):
        raise ValueError("score variance out of range")
    return (selected[0] - mean) / std


def main():
    args = sys.argv[1:]
    try:
        if len(args) not in (2, 3) or not args[1].isascii() or not args[1].isdigit():
            raise ValueError
        count = int(args[1])
        if count < 1:
            raise ValueError
    except ValueError:
        print(f"Usage: {sys.argv[0]} docking.out count [scores.tsv]", file=sys.stderr)
        return 2

    name = os.path.basename(args[0])
    ordering = args[2] if len(args) == 3 else None
    try:
        score = calculate_ppiscore(args[0], count, ordering)
    except UndefinedScoreError:
        print(f"{name}, !!zero divided error!!")
        return 0
    except OSError as exc:
        print(f"ppiscore: cannot open {exc.filename}: {exc.strerror}", file=sys.stderr)
        return 1
    except ValueError as exc:
        print(f"ppiscore: {exc}", file=sys.stderr)
        return 1

    suffix = ", with Reranking" if ordering is not None else ""
    print(f"{name}, E = {score:.4f}, {count} decoys{suffix}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
