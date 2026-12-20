# Refresh saved reports

`workflow/scripts/report_refresh.py` brings saved report bundles up to the current
presentation. It needs no FASTQ, BAM, reference genome or mapping tool. It redraws
the size and genomic profiles card from the numbers saved with the report, updates
the report styles and tooltips, and removes the withdrawn RNA cohort panel.
Everything else stays as it was: other sections, analysis dates, versions, metrics
and provenance.

## Inventory and preview

The inventory lists the reports to refresh. Keep it outside the repository, because
it contains private deployment paths. Each entry points to a bundle root that
contains `manifest.json`, `samples/`, `assets/` and `data/`:

```json
{
  "schema_version": 1,
  "reports": [
    {"root": "/path/to/retained-report"}
  ]
}
```

Add `manifest_sha256` to an entry to make the refresh stop if the bundle is not the
version you expect.

```sh
python workflow/scripts/report_refresh.py --manifest /path/to/inventory.json
```

Without `--apply` this is a dry run. It renders the report into a temporary
directory next to the original, checks every report link and the sample counts,
confirms that the scientific data are unchanged, and lists the files that would
change. The original report is not touched. A lock file next to the report stops
two refreshes from running at once.

## Apply and rollback

Run the command as the report service account, or as a user who can keep that
account's file ownership. Pick a time when nothing else is publishing reports: the
lock only stops another refresh, not workers, retention cleanup or a deployment.
Reports are refreshed one at a time. If one fails, the reports before it stay
updated.

```sh
python workflow/scripts/report_refresh.py --manifest /path/to/inventory.json --apply
python workflow/scripts/report_refresh.py --rollback /path/to/retained-report /path/to/returned-backup
```

Once the new version passes its checks, the old directory is renamed to a uniquely
named backup next to it and the new one takes its place. If publishing fails, the
original is put back. The report can be unavailable for a moment during the swap,
so plan for that. If the original changes while the update is being prepared, the
command stops and asks you to retry when the report is idle. File ownership is kept,
and an existing `report.zip` is rebuilt with the same `report/` layout, without the
ZIP itself. Rollback puts back the whole previous bundle and its ZIP, and keeps the
version it replaced as another backup. Backups are private: keep them out of any
published path and delete them when the original report's retention period ends.

## Saved data and older reports

New reports save each profile as a versioned `*.profile.json` with the means and
SEM bounds computed from the deepTools matrix. SEM is calculated as deepTools does:
the population standard deviation of the non-missing values, divided by the square
root of the number of matrix rows. Missing bins stay missing. When it reads one of
these files, the refresh checks the axes and means against the saved TSV and rejects
a file that is malformed or does not agree. Error bands are drawn only from saved
values.

New genomic-region figures come with a `*.regions.json`. Older bundles without these
files are refreshed from their profile TSV, the validated bands in their SVG and the
region metrics embedded in the report. If the numbers a figure needs are missing, or
a library's section cannot be identified, the refresh stops before publishing
anything. It only redraws what was saved: nothing is reanalysed, old metrics keep
their meaning, and the genome and background stay the ones the report was made with.
