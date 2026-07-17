# Simulation pilot plan (not executed)

## Preconditions

1. Inventory locally installed long-read simulators and versions.
2. Resolve library protocol metadata; do not choose an error model from accession names.
3. Select 500–2,000 transcripts by whole gene, spanning isoform count, length, exon count, sibling similarity, and abundance.
4. Freeze selected transcript IDs, truth abundances, three seeds, and the canonical GRCh38/GENCODE v49 reference.

## Pilot design

Use at least three independent replicates and vary depth, completeness/truncation, error profile, isoform complexity, and low/medium/high truth abundance. Align all simulated reads with one documented alignment procedure and quantify the same fixed known-transcript universe with all tools.

## Execution gate

Before running, write simulator name/version, protocol justification, exact commands, seeds, expected reads, CPU, memory, runtime, storage, and expected outputs to `reports/SIMULATION_EXECUTION_PLAN.md`. Start with one small replicate; do not launch a full transcriptome study automatically.
