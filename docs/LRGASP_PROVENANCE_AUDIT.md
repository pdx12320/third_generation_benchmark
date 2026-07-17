# LRGASP provenance and truth-availability addendum

## Conclusion

The local collection does include LRGASP data. Twelve of the 22 BAM samples (Studies 4–7) are real biological LRGASP datasets. Studies 1–3 are not identified as LRGASP by the local ENCODE metadata.

This corrects a provenance omission, but it does not make the current human-transcript abundance estimates truth-based. The real LRGASP samples and the separately released LRGASP simulation must be distinguished.

## Study mapping

| Local study | Samples | LRGASP status | Official sample / protocol | Evidence and note |
|---|---:|---|---|---|
| Study1, ENCSR706ANY | 4 | no local LRGASP evidence | GM12878 | Local ENCODE CSV does not label these files LRGASP. |
| Study2, ENCSR902GAF | 3 | no local LRGASP evidence | HFFc6 | Local ENCODE CSV does not label these files LRGASP. |
| Study3, ENCSR470HYQ | 3 | no local LRGASP evidence | H9-derived chondrocytes | Local ENCODE CSV does not label these files LRGASP. |
| Study4, ENCSR507JOF | 3 | LRGASP real data | WTC11, cDNA PacBio | Official LRGASP matrix lists ENCFF563QZR, ENCFF370NFS and ENCFF245IPA. |
| Study5, ENCSR127HKN | 3 | LRGASP real data | H1 definitive endoderm, cDNA PacBio | Official LRGASP matrix lists ENCFF712CBL, ENCFF731HST and ENCFF235QXW. |
| Study6, ENCSR271KEJ | 3 | LRGASP real data | H1, cDNA PacBio | Official LRGASP matrix lists ENCFF853OFP, ENCFF400BQQ and ENCFF436GKZ. |
| Study7 | 3 | LRGASP real data | H1, cDNA ONT | Official LRGASP matrix assigns ENCFF326IBB, ENCFF714YOZ and ENCFF955CIA to ENCSR016IKV. The current local sample manifest incorrectly carries ENCSR271KEJ for Study7 and must not be used as authoritative accession metadata. |

Official evidence:

- [LRGASP RNA-seq data matrix](https://lrgasp.github.io/lrgasp-submissions/docs/rnaseq-data-matrix.html)
- [ENCODE ENCSR507JOF: LRGASP WTC11](https://www.encodeproject.org/experiments/ENCSR507JOF/)
- [ENCODE ENCSR016IKV: LRGASP Nanopore PCR-cDNA H1-ES](https://www.encodeproject.org/experiments/ENCSR016IKV/)
- [ENCODE ENCFF714YOZ, assigned to ENCSR016IKV](https://www.encodeproject.org/files/ENCFF714YOZ/)

## What truth is available in principle

The LRGASP design included biological samples, an H1/endoderm mixture experiment, SIRV-Set 4 spike-ins and separate simulated datasets. These truth sources have different scopes:

1. **LRGASP human simulation:** transcript-level simulated abundance truth, suitable in principle for truth-based training after exact files, identifiers, reference and truth tables are validated.
2. **SIRV-Set 4:** partial synthetic spike-in truth only. It does not establish truth for endogenous human transcripts.
3. **H1-mix:** mixture-based evaluation using separately sequenced H1 and endoderm samples and known mixing design. The current 22 BAM collection contains WTC11, H1 and endoderm datasets but no H1-mix BAM accession from the official matrix.
4. **Ordinary real transcripts:** no genome-wide transcript-level biological truth; concordance and reproducibility are not accuracy.

The official LRGASP challenge documentation lists the human simulation inputs separately from the ENCODE biological samples:

```text
Illumina  syn25683372 / syn25683373
PacBio    syn25683376
ONT cDNA  syn25683375
```

Simulation used RSEM for Illumina, IsoSeqSim for PacBio CCS and Trans-NanoSim for ONT. Official Challenge 2 result bundles include simulation ground truth:

- [LRGASP simulated-data description](https://lrgasp.github.io/lrgasp-submissions/docs/simulated-data-description.html)
- [LRGASP Challenge 2 result and simulation-ground-truth bundles](https://cgl.gi.ucsc.edu/data/LRGASP/results/Challenge2/)
- [LRGASP Challenge descriptions, including H1-mix design](https://lrgasp.github.io/lrgasp-submissions/docs/challenges.html)
- [LRGASP Nature Methods study](https://www.nature.com/articles/s41592-024-02298-3)

No LRGASP simulation read or truth file was found under the current local `PROJECT_ROOT` during this audit.

## Why the current BAM/tool outputs cannot directly validate SIRV

The 22 audited BAMs share a 195-contig GRCh38 no-alt/EBV reference signature. Their recorded contig list contains no SIRV or ERCC spike-in contig. The canonical FASTA index also has 195 contigs and no SIRV/ERCC entry. The canonical GTF is plain GENCODE v49; occurrences such as the human gene `ERCC3` are not ERCC spike-in controls.

Therefore, even though the LRGASP biological RNA contained SIRV-Set 4, the current alignments and Bambu/FLAIR/IsoQuant runs cannot quantify those spike-ins against their known transcript catalog. A SIRV validation would require a separate, explicitly planned alignment/quantification branch using the compatible LRGASP GRCh38+SIRV FASTA/GTF and source reads. It must not overwrite the current BAMs or tool outputs.

## Effect on the existing ground-truth audit

The earlier conclusion “no locally validated transcript-level truth table” remains correct for the files currently available and processed. It should be interpreted as an availability statement, not as a claim that the datasets are unrelated to LRGASP.

The refined classifications are:

- Studies 1–3: no truth identified.
- Studies 4–7 endogenous human transcripts: no transcript-level truth in the current project.
- Studies 4–7 SIRV component: partial spike-in truth exists in principle, but is not represented in the current reference/BAM/tool outputs.
- LRGASP human simulation: valid candidate transcript-level truth source, but its reads and truth files are not currently local.

No truth-based error model should be trained until the simulation truth is obtained and validated, and no SIRV validation result should be claimed from the current 195-contig BAMs.
