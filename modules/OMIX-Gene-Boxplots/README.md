# OMIX Gene Boxplots

Create one publication-ready, sample-level expression boxplot per selected
gene, with model-consistent DEG annotations when available.

## What it does

The module plots selected genes from a sample-level expression table alongside
their individual observations. It can annotate each group comparison with the
p-values already calculated by an upstream DEG model, or it can run a clearly
labelled exploratory within-plot test.

Each requested comparison is drawn as a horizontal bar spanning its two
corresponding groups and labelled with the selected nominal or adjusted
p-value.

## When to use it

Use this module after an expression or differential-expression workflow when
you want to show the sample-level values behind selected genes. It accepts
voom-scale, normalized-CPM, or batch-corrected expression values; do not
supply raw counts unless a raw-count display is specifically intended.

Use `precomputed_deg` when a result such as `DEG_Analysis.csv` is available.
It retains the original design, batch terms, donor blocking, and contrast. Use
`within_plot` only for a simple exploratory comparison of the displayed
values; it is not a replacement for the original DEG model.

## Quick start

**Runtime profile:** [`r-visualization`](../../README.md#run-a-module)

**Command:** `scripts/run_gene_boxplots.R`

Choose the expression and metadata tables, then use the copyable command in
[Run locally or on HPC](#run-locally-or-on-hpc).

## Inputs

| Input | Requirements |
| --- | --- |
| Expression table | CSV, TSV, TXT, or RDS gene-by-sample expression table. The default gene-ID column is `GeneName`. |
| Metadata table | CSV, TSV, TXT, or RDS table. The default sample-ID column is `Sample`; group labels are read from `Group`. |
| DEG table | Required with `--statistics_mode precomputed_deg`. It may be the same file as the expression table when that export contains both expression and DEG statistics. |

Sample IDs in the metadata must exactly match the expression-table sample
column names. For precomputed annotations, the DEG table must contain
comparison columns such as `B-A_pval` and/or `B-A_adjpval`.

## Run locally or on HPC

Set `OMIX_ROOT` to the OMIX checkout, then prepare a writable runtime project:

```bash
export OMIX_RUN=/path/to/omix-gene-boxplots-runtime
Rscript "$OMIX_ROOT/scripts/restore-omix-runtime.R" \
  --module OMIX-Gene-Boxplots \
  --project "$OMIX_RUN"
cd "$OMIX_RUN"
```

Use model-consistent DEG annotations as follows:

```bash
Rscript "$OMIX_ROOT/modules/OMIX-Gene-Boxplots/scripts/run_gene_boxplots.R" \
  --expression_table /path/to/DEG_Analysis.csv \
  --metadata_table /path/to/Sample_Metadata.csv \
  --deg_table /path/to/DEG_Analysis.csv \
  --genes Nfil3,Tox,Zbtb16,Id2,Tcf7,Gata3,Bcl11b \
  --statistics_mode precomputed_deg \
  --pvalue_type nominal \
  --duplicate_aggregation mean \
  --output_dir results/gene-boxplots
```

For a simple exploratory test rather than a precomputed DEG annotation, use
an expression table, metadata table, `--statistics_mode within_plot`, and an
appropriate `--statistical_method` such as `anova`, `t-test`, or `kruskal`.

## Outputs

| File | Contents |
| --- | --- |
| `gene_boxplots/<gene>.png` | One preserved-style plot per requested gene. |
| `gene_boxplot_statistics.csv` | Pairwise values used for the annotations. |
| `gene_boxplot_expression_long.csv` | Exact sample-level values displayed in every plot. |
| `gene_boxplot_run_summary.csv` | Selected analysis settings and input scope. |

## Method notes

### Preserved implementation

[`R/Boxplot_with_Stats.R`](R/Boxplot_with_Stats.R) is the compatibility
reference. It contains the original public
`gene_boxplot_with_stats()` and `gene_boxplot_with_deg_results()` functions,
including category-order handling, duplicate-gene behavior, covariate-aware
tests, compact-letter annotations, beeswarm support, palette controls, and
layout controls. `omix_gene_boxplots()` is a thin wrapper that maps ordinary
input tables and standardized output paths to those functions; it does not
recalculate their logic.

The intentional OMIX default difference is that precomputed DEG annotations
use **nominal** p-values by default (`pvalue_to_plot = "raw"` in the preserved
function). Select `adjusted` when appropriate for the question.

### Duplicate gene identifiers

The canonical OMIX wrapper defaults to `duplicate_aggregation = "mean"` and
averages rows sharing the same gene identifier within each sample. This is the
appropriate default for the module's normalized log-space expression inputs:
it avoids increasing the plotted value merely because an identifier occurs on
more than one row. Partial missing values are ignored; a gene/sample group in
which every value is missing remains missing.

Use `duplicate_aggregation = "sum"` to reproduce the original CCBR behavior,
including converting an all-missing gene/sample group to zero. Use `"keep"`
only when separate rows are intentional; each row then remains a separate
plotted and statistical observation. The old direct-R `sum_duplicates`
argument is accepted temporarily and maps `TRUE` to `"sum"` and `FALSE` to
`"keep"`, with a deprecation warning.

The aggregation is applied only to the expression table. Precomputed
differential-expression statistics continue to come from `deg_results` and
are not recalculated by this module.

### Plot appearance

The default visual style is the established CCBR template: groups are assigned
**Deep Red**, **Vivid Blue**, **Green**, **Purple**, and subsequent original
custom colors in display order; boxes are lightly filled; individual
observations are small filled circles; and a right-side legend is shown.
Comparison bars and italic p-value labels are black. Leave `colors` empty to
retain these defaults, or supply comma-separated original color names in group
order.

Within-plot and precomputed DEG comparisons use the same thin significance
bar and italic p-value label defaults. The direct R interface also supports
`annotation_line_width` and `annotation_text_size` overrides when automatic
font scaling is disabled.

## Edit a figure after analysis

Enable `--save_figure_bundle true` on the initial command to save the plotted
data, selected annotation values, analysis results and resolved aesthetic
settings. This is optional; existing commands retain their defaults. Choose a
new, empty output directory when saving a bundle.

Create an aesthetic-update file such as `figure-update.json`:

```json
{
  "schema_version": 1,
  "global": {
    "font_family": "serif",
    "x_axis_text_size": 12,
    "y_axis_text_size": 12,
    "group_colors": {"Tumor": "#D55E00", "Normal": "#0072B2"},
    "image_format": "pdf"
  },
  "genes": {"ESR1": {"title_size": 15, "legend_position": "bottom"}}
}
```

Use group identities from the data and gene names present in the saved bundle.
Global changes apply to every gene; named gene changes then take precedence.
Only supply the settings being changed. A partial color map keeps the other
groups' colors. Unspecified settings retain their values from the previous
figure version.

```bash
Rscript "$OMIX_ROOT/modules/OMIX-Gene-Boxplots/scripts/render_gene_boxplots.R" \
  --bundle_dir results/gene-boxplots/figure_bundle \
  --settings figure-update.json \
  --output_dir results/gene-boxplots-v2
```

The new directory contains indexed plots such as `gene_boxplots/001_ESR1.pdf`
and its own `figure_bundle/`. Use that new bundle for the next edit. Keep old
directories to view or revert to earlier versions. `--figure_settings PATH`
on the initial analysis command applies settings immediately and also enables
bundle saving. Direct R callers can supply the same document as a named list
to `omix_gene_boxplots(figure_settings = ...)`, then call
`omix_render_gene_boxplots(bundle_dir, output_dir, settings = ...)`.

### Available figure controls

| Controls | Values and behavior |
| --- | --- |
| `font_family` | `sans`, `serif`, or `mono`, across axes, titles, legend and annotation text. Default `sans`; the runtime determines the concrete font. |
| `x_axis_text_size`, `y_axis_text_size`, `x_axis_title_size`, `y_axis_title_size`, `title_size`, `legend_text_size`, `legend_title_size` | Positive font sizes in points. Initial values come from the resolved canonical renderer, including any initial automatic scaling. Explicit edits take precedence. |
| `title`, `x_axis_title`, `y_axis_title`, `legend_title`, `title_face` | Text overrides; `auto` retains the renderer's automatic title/axis/legend behavior. Title face: `plain`, `bold`, `italic`, `bold.italic`. Long titles wrap to the image width. |
| `x_axis_text_angle`, `show_x_axis_text`, `show_y_axis_text` | Angle between -180 and 180 degrees (default 45), and Boolean label visibility. |
| `legend_position`, `group_colors` | `right`, `left`, `top`, `bottom`, `none`; named group-to-color map accepting R colors or hex strings. Initial palette and legend come from the canonical renderer. |
| `dot_size`, `plot_width`, `point_alpha` | Positive point size in mm and box/violin width in category units; opacity from 0 to 1 (default 1). |
| `jitter_width`, `jitter_height` | Nonnegative offsets in category and expression units. The opt-in workflow uses seed 1 so unrelated aesthetic edits retain point positions. |
| `connect_pairs`, `donor_line_width`, `donor_line_alpha` | Boolean connecting lines for recorded pairs, nonnegative linewidth in mm (default 0.35), opacity 0–1 (default 0.4). Connected points always retain their measured y-values. |
| `add_annotations`, `annotation_text_size`, `annotation_line_width` | Show/hide recorded results; positive legacy annotation size, nonnegative bar width in mm. Pairwise labels render at half the annotation-size value in mm; compact letters use 0.8 times that value. Significance thresholds and nominal/adjusted selection stay fixed. |
| `image_width`, `image_height`, `image_dpi`, `image_format` | Positive dimensions in inches, positive integer DPI, `png`, `pdf`, `svg` or `tiff`. Initial dimensions/DPI use the analysis command; initial format is PNG. PDF and SVG retain vector graphics. |

All controls and validation rules are available in
[`schemas/figure-settings.schema.json`](schemas/figure-settings.schema.json)
or by running `render_gene_boxplots.R --describe_settings`. Each bundle's
`settings.json` records its complete effective values for every gene.

Rendering reuses recorded observations, donor matches and statistical results;
it never fits a test. Statistical methods, sample selection, p-value source,
group order and significance thresholds cannot be changed through this file.
Annotations still follow the canonical significance rules, so enabling them
does not force a bar for a nonsignificant or missing result. Paired descriptive
runs have no calculated p-values. Independent descriptive runs preserve the
historical computed statistics, which can be displayed explicitly.

Bundles contain sample-level expression and identifiers as part of the
rendering context. Keep the bundle with the analysis provenance. `context.json`
is an internal typed representation; edit settings through a new update file.
Checksums detect changed context/settings, and rendering requires the recorded
renderer source and R/ggplot2 versions. For reproducible font/device behavior,
use the same pinned runtime and record the OMIX commit and original input
provenance alongside the bundle. A parent bundle identifier links each version
to the preceding one.

### Chat integration

A chat adapter can discover the schema, translate a request into a small
settings patch, call the render command and return the new images. For example,
“make the axes larger on all plots” changes `global` sizes; “hide the ESR1
legend” changes only `genes.ESR1.legend_position`. Persist the resulting bundle
path as the active version so later requests preserve earlier edits. Keep the
version paths for undo. Apply the same settings contract to paired,
independent and precomputed DEG inputs. Chat UI, artifact storage and user
conversation state belong in the deployment adapter.

## Parameter contract

The machine-readable schema classifies every portable CLI control for
deterministic deployment comparison:

- Three **public inputs** identify the expression, metadata, and optional DEG
  tables. **Public parameters** cover gene and group selection, matching,
  statistics source, display settings, and output location.
- Five **advanced parameters** cover within-plot p-value adjustment, duplicate
  aggregation, and exported image dimensions. Advanced controls remain
  user-settable and must retain their canonical defaults in a deployment.
- Two **internal controls** document the canonical `deg_gene_column` derivation
  and the deprecated direct-R `sum_duplicates` compatibility argument. Neither
  is an additional public CLI control.

The complete names, types, choices, order, and defaults are in
[`schemas/interface.yml`](schemas/interface.yml). In particular,
`duplicate_aggregation` remains `mean` by default for normalized log-space
expression, with `sum` and `keep` available as compatibility modes. The
portable CLI image defaults are 6 inches wide, 5 inches high, and 300 DPI.

### Deployment mapping

| Canonical control | Deployment mapping requirement |
| --- | --- |
| `expression_table`, `metadata_table`, and `deg_table` | A deployment may resolve uploads, attached data, or an unambiguous workflow result, then pass the resulting explicit paths to the canonical inputs. |
| `output_dir` | A platform may manage the result directory, but must record that hidden path translation. |
| `gene_column` | The canonical CLI applies this identifier column to both expression and DEG tables. A separately exposed deployment `deg_gene_column` is an adapter-only extension, not a canonical CLI parameter. |
| `duplicate_aggregation` | Preserve canonical choices `mean`, `sum`, and `keep`, in that order, with default `mean`. |
| All other public and advanced parameters | Pass through using the schema name, type, choices, order where meaningful, and default. |
| `sum_duplicates` | Keep internal as deprecated direct-R compatibility; do not expose it alongside `duplicate_aggregation`. |

## Interface and deployment

See [`schemas/interface.yml`](schemas/interface.yml) for the complete
machine-readable input, parameter, and output contract.

**Deployment repository:**
[OMIX-Gene-Boxplots](https://github.com/NIDAP-Community/OMIX-Gene-Boxplots)

## Donor-paired comparisons (2.0.0)

For any two matched groups, such as before/after treatment or tumor/normal,
request `statistics_mode=within_plot` and `donor_matching=required`. Metadata
needs `donor_id` alongside the sample and category columns. Supply exactly
two categories in the desired display/contrast order. If `project_id` is
present, donors are matched within each project. Matching identifiers must
be nonempty and cannot be the missing-value sentinel `NA`.

The application requires unique gene/sample identities and finite expression
for the complete requested gene panel before matching donors. It rejects
multiple eligible samples per donor/group rather than selecting arbitrarily.
Unmatched donors and incomplete panels are recorded in the selection audit.
At least `minimum_samples_per_category` pairs must remain (default three).

`statistical_method=auto` resolves to a two-sided paired Wilcoxon signed-rank
test for matched data and ANOVA for independent data. Select `paired-t-test`
explicitly when a paired-mean analysis is appropriate. The Wilcoxon path uses
`exact=FALSE, correct=TRUE` for consistent handling of ties/zero differences;
its null concerns the paired-difference distribution symmetric about zero.
All-zero differences or non-estimable tests return a status and missing p-value,
never a fabricated significance result. No test is selected by its p-value.

Multiple-testing adjustment defaults to BH across the full requested gene
panel for this one paired contrast, including non-estimable hypotheses in the
family size. Raw p-values remain the default display; choose
`pvalue_type=adjusted` to display the adjusted value. The effect summaries are
mean/median donor differences, group1 minus group2; they are not raw-count fold
changes. Precomputed DEG annotations are not accepted in this matched mode.

Matched plots use the same theme, palette, boxes, legend and significance-bar
rules as independent plots. Bars use the selected paired nominal or adjusted
p-value; non-significant and non-estimable results have no bar under the
canonical threshold. Long titles wrap within the output width.
`show_pair_subtitle=true` adds the number of matched donors and paired test
name beneath the title; it is off by default.

`connect_pairs=true` joins each donor's two observations. Points use matching
horizontal offsets so lines meet their endpoints, with no vertical jitter.
Without connecting lines, matched plots use the same jitter defaults as
independent plots.
The plot retains all selected observations. For matched plots,
`statistics_mode=none` skips statistical testing. The existing independent
workflow retains its historical behavior: it hides annotations but still
computes and returns within-plot statistics.

Additional matched outputs: `gene_boxplot_donor_pairs.csv`,
`gene_boxplot_donor_selection_audit.csv`, and
`gene_boxplot_donor_matching_summary.csv`. The long expression table includes
donor/project/group identity and a pair identifier. The pairs table uses
`group1_sample_id`, `group2_sample_id`, `group1_category`, and
`group2_category`; these replace the former tumor/normal fields. Selection/QC exclusions before input preparation
remain the caller's responsibility.

For direct R calls with an output directory, `output_files` includes the
standard plot and table paths plus `donor_pairs`, `donor_selection_audit`,
and `donor_matching_summary`. Without an output directory, the call returns
plots and statistics in memory and `output_files` is empty; no PNGs are exported.

```bash
Rscript scripts/run_gene_boxplots.R \
  --expression_table /path/to/expression.tsv \
  --metadata_table /path/to/metadata.tsv \
  --genes CD8A,STC1 --categories Primary_tumor,Solid_tissue_normal \
  --statistics_mode within_plot --donor_matching required \
  --statistical_method paired-wilcoxon --connect_pairs true \
  --y_axis_label 'TMM log2CPM' --output_dir /path/to/results
```

Method references: [R Wilcoxon documentation](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/wilcox.test.html)
and [R paired t-test documentation](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/t.test.html).

OncoChat container adapter: [gene-boxplots](https://github.com/NIDAP-Community/gene-boxplots).
