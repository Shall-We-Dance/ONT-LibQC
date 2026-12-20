"""One rule for deciding which barcode layout a library carries, shared by every single-cell workflow.

A kit is recognised by reads that carry its whole layout with a barcode from its list. Lists of different
kits share entries by chance: a tenth of the 10x 3′ v2 barcodes are also 3′ v3 barcodes, and a tenth of
the Multiome GEX barcodes are 3′ v4 barcodes. So a unit counts for one kit only, and a kit must explain
most of the units that carry its layout.
"""
MIN_PARENTS = 10    # ONT reads that carry the layout with a listed barcode
MIN_BARCODES = 3    # distinct barcodes among them
MIN_SHARE = .05     # of the reads tested
MIN_LISTED = .25    # of the units with the layout, the share whose barcode is listed
RIVAL = .5          # a kit that explains this share of another kit's units cannot be told from it
VERDICTS = {
    'supported': 'Recognised',
    'absent': 'Not found',
    'few_reads': 'Too few reads',
    'unlisted': 'Barcodes not on this list',
    'explained': 'Explained by another kit',
    'rival': 'Same reads as another kit',
    'control': 'Fails the control',
    'no_list': 'List not installed',
}


def settle(found, parents, controls=None, layout_units=None, exact=None):
    """Which kits a set of units supports.

    ``found[kit]`` maps each unit that carries the kit's whole layout with a listed barcode to
    (ONT read, barcode). ``parents`` is the number of ONT reads tested. Optional per-kit counts:
    ``controls`` (the same barcode test where no barcode belongs), ``exact`` (units with a listed barcode
    where it belongs, layout or not; defaults to the found units) and ``layout_units`` (units with the
    layout, whatever their barcode).

    Kits are taken in order of the reads they explain. Each later kit keeps only the units that no
    earlier kit explains, and is recognised only on those. A kit meeting the raw thresholds but lacking independent
    support can be a rival if it explains at least half of an earlier kit's units. Rival kits are
    returned for ambiguity reporting and never claim units.
    Returns (supported kits in that order, evidence per kit).
    """
    controls, layout_units, exact = controls or {}, layout_units or {}, exact or {}
    evidence, supported, taken = {}, [], set()
    totals = {kit: len({read for read, _ in units.values()}) for kit, units in found.items()}
    for kit in sorted(found, key=lambda k: -totals[k]):  # stable: ties keep the caller's order
        units = found[kit]
        own = {name: value for name, value in units.items() if name not in taken}
        own_parents = len({read for read, _ in own.values()})
        own_barcodes = len({barcode for _, barcode in own.values()})
        listed = exact.get(kit, len(units))
        with_layout = layout_units.get(kit)
        enough = (own_parents >= MIN_PARENTS and own_barcodes >= MIN_BARCODES and own_parents >= MIN_SHARE * parents)
        rival = next((other for other in supported
                      if len(units.keys() & found[other].keys()) >= RIVAL * len(found[other])), None)
        distinct = len({barcode for _, barcode in units.values()})
        if not units:
            verdict = 'unlisted' if with_layout and with_layout >= max(MIN_PARENTS, MIN_SHARE * parents) else 'absent'
        elif listed < 3 * controls.get(kit, 0):
            verdict = 'control'
        elif with_layout and len(units) < MIN_LISTED * with_layout:
            verdict = 'unlisted'
        elif enough:
            verdict = 'supported'
        elif rival and totals[kit] >= max(MIN_PARENTS, MIN_SHARE * parents) and distinct >= MIN_BARCODES:
            verdict = 'rival'
        elif totals[kit] >= MIN_PARENTS and totals[kit] >= MIN_SHARE * parents and len(own) < len(units):
            verdict = 'explained'
        else:
            verdict = 'few_reads'
        evidence[kit] = {
            'supported_units': len(units), 'parents': totals[kit],
            'distinct_barcodes': distinct,
            'own_units': len(own), 'own_parents': own_parents, 'own_barcodes': own_barcodes,
            'exact_barcode_units': listed, 'control_exact': controls.get(kit, 0),
            'layout_units': with_layout, 'verdict': verdict,
        }
        if verdict == 'rival':
            evidence[kit]['rival_of'] = rival
        if verdict == 'supported':
            supported.append(kit)
            taken.update(own)
    supported.extend(kit for kit, row in evidence.items() if row['verdict'] == 'rival')
    return supported, {kit: evidence[kit] for kit in found}


def status(supported, parents):
    """The call for one library: its kit, or why there is none."""
    if len(supported) > 1:
        return 'mixed_or_ambiguous', None
    if supported:
        return 'identified', supported[0]
    return ('insufficient_evidence' if parents < MIN_PARENTS else 'unresolved'), None
