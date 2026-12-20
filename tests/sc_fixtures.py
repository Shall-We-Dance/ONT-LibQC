"""A small standard-metrics record, as ``sc_opening.standard_metrics`` stores it in a single-cell or spatial summary."""


def library_metrics(assay='chromatin', family='nextera', libraries=(('lib01', '', 'AAACGGCG'), ('lib02', '', 'CCTACCAT')),
                    raw_reads=510):
    units = 250
    total = units * len(libraries)
    shared = dict(sequencing_yield_call='pass', adapter_dimer_call='pass', adapter_dimer_rate=.02, complete_read_rate=.98,
                  mean_read_q=20.1, raw_median_bp=264, raw_n50_bp=304, insert_median_bp=113.0, outer_complete_unit_rate=.98,
                  primary_mapping_rate=.99, adapter_dimer_max_bp=10)
    pairs = [dict(scope_id=scope, name=scope, i5=i5, i7=i7, support_units=units, informative_support=units - 10,
                  support_fraction=1 / len(libraries), index_architecture='dual_index' if i5 else 'single_index')
             for scope, i5, i7 in libraries]
    metric = dict(shared, sample='fixture', assay=assay, reference_assembly='dm6', raw_reads=raw_reads, library_units=total,
                  mappable_library_units=total - 10, adapter_dimer_units=10, index_assignment_rate=1.0,
                  library_structure={'mode': 'auto'},
                  index_pairing={'mode': 'multiplexed_library' if len(libraries) > 1 else 'single_library',
                                 'top_pair_fraction': 1 / len(libraries), 'informative_units': total - 20,
                                 'unassigned_units': 0, 'ambiguous_units': 0, 'pairs': pairs},
                  sub_libraries=[dict(shared, scope_id=scope, scope_name=scope, i5=i5, i7=i7, raw_reads=units,
                                      library_units=units, mappable_library_units=units - 5,
                                      scope_unit_fraction=1 / len(libraries)) for scope, i5, i7 in libraries])
    adapter = {'adapter_families': {family: total}, 'library_structure': {'mode': 'auto'},
               'i5': {'sequence': '', 'purity': 1.0, 'all_flanked_observations': total - 10},
               'i7': {'sequence': None, 'purity': .5, 'all_flanked_observations': total - 10}}
    return {'metric': metric, 'adapter_summary': adapter,
            'unit_counts': [[scope, 'assigned', family, '1', '1', units] for scope, _, _ in libraries]}
