"""Observed physical index groups, independent of the sample's index balance."""


def detected_index_pairs(pairing):
    # Expected but unobserved index pairs are not detected sublibraries. Retain
    # legacy pairs whose assigned-unit count was not recorded.
    return [pair for pair in pairing.get('pairs', [])
            if pair.get('support_units') is None or pair['support_units'] > 0]
