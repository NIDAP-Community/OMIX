# Changelog

## 2.1.0 (development)

- Add opt-in, versioned figure bundles and a render-only CLI for aesthetic
  updates from recorded plotting inputs and statistical results. Partial
  updates apply to all genes or named genes and retain previous settings.
- Expose portable font families, separate axis/title/legend sizes, named group
  colors, point and donor-line styling, annotations, and PNG/PDF/SVG/TIFF
  export through a validated JSON settings contract.
- Record effective settings, renderer checksums, R/ggplot2 versions, immutable
  plotting context and parent version. Use deterministic jitter in this opt-in
  workflow and wrap titles to the requested image width.
- Preserve existing calls, scientific defaults and table outputs (interface 2).

## 2.0.0 (development)

- Match two explicitly selected categories by donor across general datasets,
  optionally within project, rather than requiring TCGA tissue codes. Reject
  missing matching identifiers, including literal `NA`.
- Rename paired-table sample/category columns to group1/group2 and add pair_id
  to the long table; this changes the paired output contract (interface 2).

## 1.1.0 (development)

- Use the same thinner significance bars and more legible p-value labels by
  default for paired, unpaired and precomputed DEG comparisons.
- Return standard and donor-specific output paths for paired runs, and skip
  PNG export for in-memory calls with no output directory.
- Limit the paired expression matrix allocation to requested genes after
  validating gene identities across the full input table.
- Reuse the canonical renderer for matched plots, using paired nominal or
  adjusted values for significance bars. Preserve shared styling controls,
  deterministic line-to-point alignment, and no vertical jitter when
  connecting donors. Wrap matched titles and optionally show pair/test details.
- Add explicit TCGA donor-paired selection, paired Wilcoxon/t-test options,
  complete-panel matching audits, and optional donor connecting lines.
- Preserve independent/precomputed behavior; matched statistics_mode=none
  skips the paired test.
- Preserve metadata as text in the CLI, including tissue code 01 and literal NA.
- Adjustment for paired tests spans the requested genes for one contrast.


## Unreleased

- Complete the existing interface-1 schema with every portable CLI input and
  parameter, public/advanced/internal classifications, exact types, choices,
  order, and defaults.
- Add deterministic schema-to-CLI contract coverage while retaining the
  fixture-tested `duplicate_aggregation = mean` default and the established
  scientific and visual behavior.

## 1.0.0

- Change the canonical wrapper and CLI default for duplicate gene identifiers
  from sample-wise sum to sample-wise mean, appropriate for normalized
  log-space expression.
- Add the explicit `duplicate_aggregation` strategy with `mean`, legacy `sum`,
  and `keep` modes, while temporarily mapping the old direct-R
  `sum_duplicates` logical to its equivalent strategy.
- Preserve plot aesthetics and the original CCBR functions unchanged.

## 0.2.0

- Preserve the original `Boxplot_with_Stats.R` implementation verbatim as the
  module's compatibility reference, including its public functions and
  advanced behavior.
- Replace the simplified implementation with a thin OMIX workflow wrapper.
- Restore original category ordering, duplicate-gene handling, three-sample
  default, and ANOVA/Tukey behavior.
- Retain nominal p-values as the intentional default for the OMIX precomputed
  DEG workflow; adjusted values remain selectable.

## 0.1.2

- Restore the original CCBR boxplot visual defaults: the ordered custom group
  colors, lighter boxes, smaller filled points, right-side legend, and black
  italic comparison annotations.

## 0.1.1

- Draw each p-value as a horizontal comparison bar above its corresponding
  groups, while retaining nominal p-values as the default selectable source.

## 0.1.0

- Initial portable OMIX Gene Boxplots module.
- Supports model-consistent precomputed DEG annotations and optional
  independent within-plot statistical tests.
