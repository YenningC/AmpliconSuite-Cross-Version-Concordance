# AmpliconSuite Cross-Version Concordance

Run different releases of AmpliconClassifier (AC) on **the same archived AmpliconArchitect (AA) files** and see which amplification labels and genomic intervals change. The local HTML report shows the number of comparable amplicons, label changes, and base pairs covered by only one version. It also exports a cohort call table using one fixed reference AC.

**Version 0.6.0.dev0** supports nine pinned AC releases from **1.1.2 to 2.0.1**. The default reference is **AC 2.0.1**. The workflow reads archived graph and cycles files. It requires no BAM and does not run AA or CNVkit.

For studies that only need uniform classification, run the same stable official AC release with the same settings on every comparable AA archive. Use this tool when you also want a record of what changed across AC releases. The reports provide descriptive comparisons of the archived reconstructions. This independent project was developed with AI assistance.

[中文说明](README.zh-CN.md) · [Example manifest](examples/cohort.ac.json) · [Sample TSV](examples/cohort.samples.tsv) · [Companion runtime environments](https://github.com/YenningC/AmpliconSuite-Cross-Version-Concordance-Environments)

## Quick start

Use Python 3.10 or newer on Linux or macOS. Run from the repository root.

```sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install .
asconcordance ac-versions
asconcordance demo --out demo_output
asconcordance prepare-ac --versions 1.5.2 2.0.0 2.0.1 --out sources
```

The last command fetches the pinned official AC and matching BFBArchitect sources and writes their locations to `sources/ac_sources.json`. Configure the interpreter and script for each requested AC in a local copy of the example. Each AC needs its own compatible dependencies and the local reference used for the original AA reconstruction. AC 2.0.0 and 2.0.1 require BFBArchitect 1.0.1 and 1.0.2 respectively for these locked comparisons. Existing isolated runtimes can be reused. Use the virtual environment's own Python executable in the manifest. [Official AC installation and usage](https://github.com/AmpliconSuite/AmpliconClassifier)

Edit the example manifest and sample sheet to point at your local files, then run:

```sh
asconcordance check --manifest examples/cohort.ac.json --out runs/my_cohort
asconcordance run --manifest examples/cohort.ac.json --out runs/my_cohort
asconcordance report --from-run runs/my_cohort --out reports/my_cohort
```

Every requested AC, including the source version when selected, is executed or reused after verification. Repeating a run with the same manifest and output directory validates the available cache. Use a separate output directory for a changed design. To export a cohort classified by one release, select the reference AC alone. Exit code 2 signals a configuration problem or incomplete records. A completed partial run retains successful results and the reasons others were excluded.

## Inputs

- Provide a unique `sample_id` and one `aa_dir` per sample. Retain the original `*_ampliconN_graph.txt`, matching `*_cycles.txt`, and the native `*_summary.txt` if available. A sample's genome build must be specified in `reference_build` or the shared `reference.build`. The declared build's resources must exist under `reference.aa_data_repo`.
- Set `reconstruction_scope` to `whole_sample`, `selected_regions`, or `unknown` (default). Whole-sample positivity estimates require a complete inventory and documented whole-sample scope. Paired files without the original summary can still be classified at the supplied-amplicon level. An empty directory is missing input. For a confirmed zero reconstruction, supply the native zero summary and an archived successful AA stage in `stages_json`.
- Include `patient_id` for patient-weighted descriptive results, `cancer_type` for strata, and `aa_version` when known. Optional `ac_dir` and `source_ac` import historical classifications for inspection. Their provenance is distinguished from freshly executed classifications.
- Enter samples in either the `samples` array or a `samples_tsv` file. Sample sheet paths resolve relative to the sheet, and manifest paths relative to the JSON file. Keep outputs outside all input and runtime directories.
- Select exact AC versions using `ac_versions`, including `reference_ac`. The program uses the selected AC's native classification defaults. Local runtime settings can supply extra binary search directories (`extra_path`), library directories (`library_path`), and explicit path/SHA256 pairs (`dependency_overrides`) for locally supplied dependencies.

## Outputs

Open `cohort_report.html` in a browser or read `cohort_report.md`. Both files are local. UTF-8 tab-separated tables cover execution status, per-amplicon calls, unified reference calls, paired label and interval changes, and cohort summaries. Figures identify the reference AC in their names. Relative paths in the figure index point to the sample and cohort figures. Original official filenames and subprocess logs are preserved under `jobs/<sample_id>/<ac_version>/attempt_*/`. Input checksums are kept under `imports/`.

The comparison preserves coexisting labels, tracks unsupported categories, and separates failed, missing, unevaluable and confirmed upstream-zero records. The cohort report gives the change from each selected AC to the fixed reference, both directions of ecDNA positivity change, and patient-weighted descriptive summaries. Tables show agreement in shared classification labels separately from base-pair differences and interval Jaccard overlap. Results apply to the archived reconstructions provided. Structures absent from the original reconstruction cannot be assessed here.

## Changelog

| Version | Changes |
|---|---|
| 0.6.0.dev0 | Reclassify one archived AA reconstruction per sample with multiple pinned AC releases. Export unified calls, paired feature changes, per-sample figures and clustered cohort results. Current analysis commands accept existing reconstructions only. |
| 0.5.0.dev2 and earlier | See the [archived workflow documentation and release table](README.legacy.md#changelog) for previous Suite-wide comparisons. |
