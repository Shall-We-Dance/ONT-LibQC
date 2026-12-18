# Maintainability review and remediation

All seven issues from the maintenance review have been addressed. Scientific
thresholds, mapping parameters, backgrounds and metric denominators are unchanged.
The work covered code structure only; it was not a security audit or a biological
validation.

| Reviewed issue | Resolution |
| --- | --- |
| CLI and report monolith | `ont_qc.py` is a compatibility facade and CLI. `qc_analysis.py` owns analysis helpers; `report_metrics.py` owns formatting; `report_render.py` separates per-sample rendering, summary/provenance writing and command orchestration. Existing helper imports remain compatible. |
| Analysis imports report entry point; duplicate adapters | `library_sequences.py` owns adapter sequences, reverse complementation, FASTQ iteration and edit distance. Alignment, motif and structure consumers import it directly without loading report presentation. |
| Plot data recovered from SVG | New reports save versioned numerical profile/SEM and genomic-region JSON alongside the TSV/SVG assets, and bundling keeps them when intermediate files are cleaned up. Numeric readers validate compatibility; SVG readers remain only for older reports. |
| Accumulated CSS overrides | Report base styles and tooltip JS are external resources. Stylesheets use readable declarations and preserve cascade order/media conditions. 100 superseded declarations and inactive RNA-comparison portal styles were removed. |
| Portal backend/frontend monoliths | The application factory registers job, link, report and public route groups with shared access services. Browser task cards and public server statistics have explicit controller interfaces in separate files. |
| Incomplete similarity withdrawal | Report generation no longer calls RNA cohort comparison. Its renderer is isolated as an inactive prototype; the chromatin prototype and its tests remain available for future work. |
| Ad hoc report refresh scripts | `report_refresh.py` provides an external inventory, dry run, validation, unchanged scientific records, ownership preservation, ZIP rebuild, per-report backups, failure recovery and rollback. See `REPORT_REFRESH.md`. |

Workflow inputs track the extracted analysis and report resources, and CI checks
every browser JavaScript file. These changes are in v1.1.1. New analyses record that
release version; older reports keep their own versions and timestamps.

## Validation

Local checks passed: 205 pipeline/report tests (9 skipped because an optional tool
was missing) and 154 portal tests. They also covered numeric SEM agreement with
deepTools' masked-array formula, sidecar retention through bundle cleanup,
transactional refresh and rollback, browser uploads, public counts, short and
legacy private links, profile highlighting and the offline and print paths.
Computed styles of report and portal pages were compared before and after the
consolidation at 1440, 900, 390 and 320 px and in print media; every computed
property matched on the tested pages. The public example bundle also passed a
refresh dry run.

These checks did not include full genome mapping or a production deployment.
Browser checks ran locally in Chromium; CI also runs WebKit and Python 3.11/3.13.
Tests skipped for a missing optional tool are reported as skipped.

## Kept for compatibility

- Long private links, report grants and historical provenance still work.
- The validated SVG readers remain for bundles without numeric sidecars.
- The inactive similarity code and its tests are kept, outside live reports.
- Worker cleanup and transaction exception handling remain in place.
- Custom BED calculation exists in both Python and browser JavaScript so that
  downloaded reports work offline; parity tests cover both implementations.

Further changes should keep to this structure: report CSS, route handlers and
sequence constants stay out of the CLI and the application factory.
