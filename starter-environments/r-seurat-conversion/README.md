# r-seurat-conversion

`r-seurat-conversion` is the dedicated OMIX compatibility and conversion
runtime for current or legacy serialized Seurat objects, including specialized
classes such as `SCTAssay`. It writes portable matrices, aligned metadata, and
a provenance manifest for downstream OMIX modules.

It serves `OMIX-Seurat-Pseudobulk` as a purpose-built object-conversion
environment. Downstream DEG, Limma, pathway, and visualization modules consume
the portable outputs rather than the serialized Seurat object.

## Conversion boundary

The runtime may read:

- raw `RNA/counts` for count-sum pseudobulk;
- gene-level SCWorkflow `Harmony/data` for donor-level corrected-expression
  means; and
- legacy or current Seurat `SCT/data` for donor-level SCTransform means.

It emits the portable files and `Pseudobulk_Manifest.dcf` declared by the
module. Downstream modules read those tables rather than opening the Seurat
object directly.

The Harmony embedding (`reductions$harmony@cell.embeddings`) is not a
gene-expression matrix and is excluded from the supported conversion inputs.

## Release contract

The initial published version was `r4.4.3-v1`. Its committed `renv.lock` is
pinned to R 4.4.3 and the known working Seurat 5.3.0 stack.

The published `r4.4.3-v3` image includes OmixSeurat 0.4.0. Pooled
Pseudobulk requires OmixSeurat 0.5.0 or later. Candidate CI keeps the same
registry dependency lock and installs the bridge from the checked-out
source. It tests serialized RNA, Harmony and SCT conversion, selected/all
collections, and pooled profiles for all three aggregation methods.
The shared serialized-conversion fixture receives its expected OmixSeurat
version explicitly: candidate CI supplies the source-built bridge version,
while published-image verification reads the version recorded for that image
in the release manifest.

The published `r4.4.3-v4` image packages OmixSeurat 0.5.0 from
[OMIX #158](https://github.com/NIDAP-Community/OMIX/pull/158) and supports
pooled Pseudobulk. The Dockerfile installs the bridge from source after
restoring the locked registry packages. The dependency lock is unchanged.

Use the digest-qualified reference in the [release manifest](../release-manifest.json)
for reproducible runs. The v4 OCI revision label comes from the base image.
The [publication run](https://github.com/NIDAP-Community/OMIX/actions/runs/50156395360),
source-commit tag and matching build inventory identify the conversion source.
The published digest passed [package and conversion checks](https://github.com/NIDAP-Community/OMIX/actions/runs/50161959537)
and the [DEG and Limma handoff comparison](https://github.com/NIDAP-Community/OMIX/actions/runs/50161965230).

The image inherits the verified r-base v1 parent by its immutable OCI digest,
not by a mutable readable tag. CI replaces that parent only when it is
simultaneously validating a changed local r-base candidate.
