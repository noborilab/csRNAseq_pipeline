# Reproducing an analysis

## Software and reference snapshots

With `--use-conda`, the workflow uses the tracked `workflow/envs/full_env.yaml`, resolved
relative to `workflow/Snakefile`; `minimal_env.yaml` is for manually activated bwa-only
runs. Automatic conda deployment in Snakemake 9.13.3 requires the `conda` executable, so
with micromamba alone, activate the prepared environment (or `micromamba run` it) and
omit `--use-conda`. Both specs pin the core analysis packages, but optional tools and
transitive dependencies are not fully locked, and a successful solve does not mean every
platform has been tested. HOMER, needed only for its own TSS callers, must be installed
manually on macOS. `bfqutils`, `bam2td`, `csrnatss` and `tssUtils` are vendored at tagged
releases in `workflow/tools` and built or installed by the pipeline, so their versions
travel with the workflow (`workflow/tools/vendor.sh` refreshes them from an upstream
checkout).

Once an environment is tested, archive its exact package build list:

```bash
micromamba list -n csRNAseq --explicit > environment.explicit.txt
# Recreate on the same OS/architecture:
micromamba create -n csRNAseq_replay -f environment.explicit.txt
```

The export leaves out manually installed tools and R packages installed outside conda,
so keep those (or their source revisions and build instructions) too, and confirm the
replay with the synthetic suite. For automated per-rule locking, Snakemake supports
platform-specific explicit pin files; see its
[deployment documentation](https://snakemake.readthedocs.io/en/stable/snakefiles/deployment.html).

`tsl/singularity.def` is a bwa-focused Linux recipe, not an image with every optional
aligner. It uses a public AlmaLinux base, a fixed revision of bwa, the htslib bundled
with samtools (which the vendored bam2td builds against), a specified HOMER and genome
version and a fixed Bioconductor release, and it copies the local workflow instead of
cloning a moving branch. Build it at the repository root from a clean source snapshot so
that local config and data files are not bundled by accident.

OS repositories, the installer and some R and transitive packages can still change, so
the recipe is **not a complete immutable build lock**. Archive the tested SIF image and
its SHA256 with the analysis rather than rebuilding it and assuming equivalence:

```bash
apptainer build csrnaseq.sif tsl/singularity.def
sha256sum csrnaseq.sif > csrnaseq.sif.sha256
```

The recipe has not been built on the macOS development host, so validate it on Linux
before distributing an image, since exact version pins do not replace that check.

## What `run_info.txt` records

The manifest depends on the final count and QC outputs and on both bigWig strands. It
records:

- the resolved configuration, pipeline version, commit and tracked-change status;
- SHA256 fingerprints of the sample table, provided FASTA, chromosome sizes, GTF and QC
  BED annotations, and every discovered aligner index component;
- for an installed HOMER genome name, its installation `config.txt` and the files under
  the configured genome directory (a failure to resolve an alias is recorded explicitly);
- fingerprints of the workflow source and executables, exact installed Python package
  versions, conda package build identifiers, and R package versions and session
  information.

Hashes identify content but do not archive it, so keep the referenced files, FASTQs,
sample table and software snapshot with the manifest, along with your sequencing
provider's FASTQ checksums, since this rule does not hash FASTQs. (Hashing references can
add I/O for large genomes and indexes.)

Treat reference paths as immutable. Replacing a FASTA or annotation in place is not a
supported way to switch genome versions, because the manifest can describe the current
files without proving that every existing intermediate was regenerated; use a new index
path and a fresh output directory instead. Existing index sentinels are alignment inputs,
but the workflow does not check that every index component is complete or work out which
FASTA built an externally supplied index.

## Normalization and bigWig scale

The count matrix is normalized with edgeR **TMMwsp**, the singleton-pairing variant of
TMM, with library sizes recomputed from the retained TSS count matrix. For sample `s`,
every raw bedGraph value is multiplied by

```
1e6 / (TMMwsp_factor[s] * sum_of_counts_in_retained_TSSs[s])
```

The same factor scales both strands, and negative-strand values are made negative for
display. The `.rpm.*.bw` filenames are kept for compatibility, but the values are
relative to the TMMwsp-adjusted retained-TSS library size rather than total raw, mapped
or nuclear depth, so changing which TSSs are in the catalogue can rescale unchanged loci.
Optional masking removes input-called regions that do not overlap final TSSs, without
refitting the multiplier.

These tracks support relative comparisons under the assumptions of the normalization,
but they cannot establish absolute global changes in transcription or cap capture. For
those, use suitable external controls or a validated stable reference and account for
changes in RNA composition (see the
[edgeR user guide](https://bioconductor.org/packages/release/bioc/vignettes/edgeR/inst/doc/edgeRUsersGuide.pdf)).
