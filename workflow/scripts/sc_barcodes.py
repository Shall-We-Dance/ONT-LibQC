"""Barcode statistics that hold at shallow depth, where most barcodes are seen once or never.

They rest on repeats: two units drawn from the library share a barcode with probability sum(p^2).
The count of such repeated pairs estimates that probability without bias at any depth.
"""
import math
from collections import Counter


def effective_barcodes(counts):
    """Inverse Simpson diversity: the number of equally used barcodes with the same repeat rate.

    It is not a cell count. A few dominant barcodes pull it down; a large background of barcodes
    that each hold little of the library pushes it up.
    """
    values = [n for n in counts if n]
    units = sum(values)
    pairs = sum(n * (n - 1) for n in values) // 2
    result = {'units': units, 'repeat_pairs': pairs, 'estimate': None, 'low': None, 'high': None}
    if units < 3 or not pairs:
        if units >= 3:
            # No repeat among units*(units-1)/2 pairs: one-sided 95% lower bound.
            result['low'] = units * (units - 1) / 2 / poisson_upper(0)
        return result
    s2 = 2 * pairs / (units * (units - 1))
    s3 = sum(n * (n - 1) * (n - 2) for n in values) / (units * (units - 1) * (units - 2))
    variance = (4 * (units - 2) * max(s3 - s2 * s2, 0) + 2 * s2 * (1 - s2)) / (units * (units - 1))
    spread = 1.96 * math.sqrt(variance)
    result.update(estimate=1 / s2, low=1 / (s2 + spread), high=1 / (s2 - spread) if s2 > spread else None)
    return result


def summarize(counts):
    """``counts`` maps a barcode to its number of units."""
    ranks = sorted(counts.values(), reverse=True)
    units = sum(ranks)
    def share(k):
        return sum(ranks[:k]) / units if units else None
    return {'units': units, 'barcodes': len(ranks), 'singleton_barcodes': sum(n == 1 for n in ranks),
            'top_share': {str(k): share(k) for k in (10, 100, 1000) if len(ranks) > k},
            'effective': effective_barcodes(ranks), 'ranks': ranks}


def sharing(per_scope, minimum_units=200):
    """Do two sample indexes carry the same barcode population (one capture) or different ones?

    For each pair, ``ratio`` compares barcode repeats between the two indexes with repeats inside
    the pooled pair. It is near 1 for one capture split over several indexes, as 10x single-index
    wells are, and near 0 for independent captures.
    """
    rows = []
    scopes = sorted(scope for scope, counts in per_scope.items() if sum(counts.values()) >= minimum_units)
    for i, a in enumerate(scopes):
        for b in scopes[i + 1:]:
            ca, cb = per_scope[a], per_scope[b]
            na, nb = sum(ca.values()), sum(cb.values())
            between = sum(n * cb[barcode] for barcode, n in ca.items() if barcode in cb)
            pooled = effective_barcodes((ca + cb).values())
            row = {'a': a, 'b': b, 'units_a': na, 'units_b': nb, 'shared_pairs': between, 'ratio': None, 'call': 'unresolved'}
            if pooled['estimate']:
                expected = na * nb / pooled['estimate']
                row['expected_pairs_if_one_capture'] = expected
                row['ratio'] = between / expected
                if expected >= 10:
                    row['call'] = 'shared' if row['ratio'] >= .5 else 'distinct' if row['ratio'] <= .1 else 'unresolved'
            rows.append(row)
    calls = {row['call'] for row in rows}
    verdict = ('one_capture' if calls == {'shared'} else 'separate_captures' if calls == {'distinct'}
               else 'not_assessed' if not rows else 'unresolved')
    return {'pairs': rows, 'call': verdict}


def poisson_upper(count, z=1.645):
    """One-sided 95% upper limit on a Poisson mean (Wilson-Hilferty); 3.0 for a count of zero."""
    k = count + 1
    return k * (1 - 1 / (9 * k) + z / (3 * math.sqrt(k))) ** 3


def distinct_molecules(units, repeat_pairs):
    """Library size from repeated observations of the same molecule.

    Among ``units`` draws from M equally likely molecules, about units^2 / (2 M) pairs repeat.
    ``low`` is a one-sided 95% lower bound and exists even when nothing repeats.
    """
    if units < 2:
        return {'units': units, 'repeat_pairs': repeat_pairs, 'estimate': None, 'low': None}
    total_pairs = units * (units - 1) / 2
    return {'units': units, 'repeat_pairs': repeat_pairs,
            'estimate': total_pairs / repeat_pairs if repeat_pairs >= 5 else None,
            'low': total_pairs / poisson_upper(repeat_pairs)}


def count_by(pairs):
    """(scope, barcode) pairs -> {scope: Counter(barcode)} plus the pooled Counter."""
    per_scope, pooled = {}, Counter()
    for scope, barcode in pairs:
        per_scope.setdefault(scope, Counter())[barcode] += 1
        pooled[barcode] += 1
    return per_scope, pooled
