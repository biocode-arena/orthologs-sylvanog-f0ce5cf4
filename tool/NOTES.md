# SylvanOG 0.1.0

## Algorithm

SylvanOG is an original CPU protein-orthogroup implementation. It reads the uncompressed tar directly and treats each FASTA member as one genome. Every protein is represented by a sorted set of exact four-residue words. Above 5,000 proteins, a second set of six-residue words over ten conservative amino-acid classes adds mutation-tolerant seeds.

Candidate search uses an inverted word index. Words occurring in more than 768 proteins are ignored. The high-sensitivity small-input path retains every cross-genome pair above a weak seed cutoff. The scalable path retains 24 best candidates per protein plus one candidate from each of 16 deterministically sampled reference genomes. Candidate pairs are canonicalized and deduplicated before alignment. This avoids a dense protein-by-protein or genome-pair score matrix.

For each candidate, shared exact three-residue seeds vote for diagonal bins. A local dynamic program evaluates the three strongest bins with BLOSUM62, a linear gap cost of 6, and a half-band of 24 residues on small inputs or 16 residues on large inputs. The local score is divided by the geometric mean of the two full self-scores, removing most sequence-length bias.

Cross-genome edges must be reciprocal near-best matches for their particular genome pair (at least 70% of each retained best score) and pass a normalized-score floor. Edges are processed from strongest to weakest. A coverage guard rejects a bridge when two established components already overlap in at least 80% of the smaller component's genomes; this is intended to keep broad out-paralog lineages separate. A final conservative in-paralog pass attaches a homologous component confined to at most half of the genomes when its genome set is contained in a component with at least twice the coverage. Deterministic disjoint-set components are emitted as orthogroups; isolated proteins are unique singletons.

The FASTA feature construction, candidate counting, and alignment stages use no more than the requested thread count. Frequent-word suppression, bounded large-input shortlists, compact sparse edges, and direct tar parsing are the scaling mechanisms. No GPU is supported and no work runs on a GPU.

## Workflow

The public entry point is `run.sh <proteomes.tar> <out.tsv> <threads>`. `run.sh` resolves its own directory and invokes the locally built executable. `build.sh` compiles the original implementation in `sylvanog.cpp` to `sylvanog` inside the copied tool directory. `tool.json` declares the CPU/protein profile.

`sylvanog.cpp` performs these stages: validate and stream the flat regular-file tar; parse public FASTA identifiers and sequences; construct exact and, for larger inputs, reduced-alphabet features; build sparse candidate lists; perform seed-guided normalized local alignments; select reciprocal edges; apply taxon-coverage-aware graph partitioning and lineage-restricted in-paralog attachment; then write headerless `group_id<TAB>protein_id` rows to the requested output. Input order determines output protein order, and fixed input produces a deterministic partition across thread counts.

Exact final development commands, run from `work/`, were:

```sh
./orthologs/build.sh
/usr/bin/time -f 'elapsed=%e maxrss_kb=%M' \
  ./orthologs/run.sh ../dev/mini/proteomes.tar final.tsv 8
python - <<'PY'
import runpy
from pathlib import Path
score_run = runpy.run_path('../score.py')['score_run']
dev = Path('../dev/mini')
print(score_run(dev, Path('final.tsv'), dev, None))
PY
./orthologs/run.sh ../dev/mini/proteomes.tar final1.tsv 1
cmp final.tsv final1.tsv
```

## References

- S. Henikoff and J. G. Henikoff, “Amino acid substitution matrices from protein blocks,” *PNAS* 89 (1992), 10915–10919. [doi:10.1073/pnas.89.22.10915](https://doi.org/10.1073/pnas.89.22.10915). This is the source of the standard BLOSUM62 substitution scores used by the original aligner.
- M. Remm, C. E. V. Storm, and E. L. L. Sonnhammer, “Automatic Clustering of Orthologs and In-paralogs from Pairwise Species Comparisons,” *Journal of Molecular Biology* 314 (2001), 1041–1052. [doi:10.1006/jmbi.2001.5197](https://doi.org/10.1006/jmbi.2001.5197). This motivated distinguishing in-paralogs from out-paralogs with genome-aware reciprocal evidence.
- R. L. Tatusov, E. V. Koonin, and D. J. Lipman, “A Genomic Perspective on Protein Families,” *Science* 278 (1997), 631–637. [doi:10.1126/science.278.5338.631](https://doi.org/10.1126/science.278.5338.631). This provides background for graph-like clusters of orthologous groups across genomes.

No source code from these papers or from an existing homology, alignment, clustering, or orthology program was used.

## Development results

All quality figures below use only the supplied `../dev/mini` data and the supplied official `score.py`. The initial exact-four-word reciprocal graph was measured at 0.03 s wall time, 14,668 KiB maximum resident set size, and weighted pair F1 0.944325 (precision 1.0, recall 0.894523; 128 predicted groups). Adding the seed-guided normalized alignment produced weighted pair F1 0.978872 at 0.69 s in an intermediate measurement.

The final command shown in Workflow measured 1.57 s wall time and 24,444 KiB maximum resident set size with 8 threads. The official result was weighted pair F1 1.0, precision 1.0, recall 1.0, 100 predicted groups, and 100 of 100 reference families exact across 626 proteins. The 1-thread and 8-thread output files compared byte-for-byte equal. These timings are single development-session observations, not controlled benchmark repetitions.

No supplied full-proteome or hundreds-genome development set existed, so quality, wall time, and peak RAM at those scales were not measured on supplied data. GPU behavior was not measured because this CPU-only profile has no GPU implementation.

## Limits

Orthology is inferred from sequence and anonymous genome boundaries without a supplied species tree. Very remote homologs without a retained exact or reduced-alphabet seed can remain split. Frequent-word suppression can discard evidence from repetitive or low-complexity proteins. The banded local alignment can miss relationships requiring large diagonal shifts, while local domain similarity can still create misleading candidates.

Coverage-aware bridge rejection is deliberately precision-oriented: ancient duplications with differential loss should usually stay separate, but difficult loss patterns or early post-root duplications covering many genomes can be split. Conversely, lineage-restricted proteins that share a strong domain can occasionally be attached incorrectly. The ten-class alphabet is heuristic. Only protein FASTA input on CPU is supported; nucleotide sequences, compressed archives, GPU execution, and species-tree input are not supported.
