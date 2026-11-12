# Protein family aligner

`run.sh <in.fasta> <out.afa> <threads>` builds if necessary and writes aligned FASTA. `build.sh` compiles the original C++17 implementation with GCC and OpenMP. Everything required for the offline build and run is in this directory. No external alignment program, bioinformatics library, pretrained database, network service, or GPU is used.

## Final algorithm

Exact duplicate sequences are aligned once and expanded back to all original headers. Every input residue is preserved, apart from permitted case changes. Output is internally checked for equal row widths and identical ungapped sequences, and written in original input order. Ambiguous residues receive weak or neutral alignment evidence; U and O use C and K for pair scoring while their original letters remain in the output.

### Pair models and guide tree

Two independent five-state partition models estimate residue-match probabilities: match, short insertion in either sequence, and long insertion in either sequence. Match weight is `exp(beta * substitution_score)`. A gap of length k has weight `exp(-beta * (open + (k-1)*extension))`; the short and long components are summed over. Terminal gaps have separate costs. The two posterior matrices are averaged equally.

| Matrix | beta | short open | short extension | long open | long extension |
| --- | ---: | ---: | ---: | ---: | ---: |
| BLOSUM45 | 0.40 | 10 | 0.8 | 23 | 0.04 |
| BLOSUM50 | 0.35 | 14 | 0.6 | 23 | 0.04 |

The standard third-bit substitution tables are scaled by 2/3 to half-bit score units. Terminal open is 1 and extension is 0.03. Forward/backward uses double precision and independent row scaling; only the forward match matrix and row-sized state buffers are retained. Sparse float posteriors discard values below 0.005 and retain at most 80 entries per original row.

A zero-gap maximum expected accuracy score divided by the shorter sequence length supplies guide similarity. Average linkage on `1-similarity` builds the initial tree. Branch lengths divided among descendant leaves supply sequence weights, normalized to mean one with a 0.05 floor.

### Consistency and alignment

Two sparse consistency rounds compute `(2*Pxy + sum_z Pxz*Pzy)/(2+number_of_intermediates)`. Families with at most 40 unique sequences use all intermediates; larger families use the 24 with highest minimum similarity to the two endpoints. Consistency rows retain at most 100 entries.

For assembly only, a pair probability is calibrated to `Pij / max(0.001, row_max_i*column_max_j)^0.25`. Original scalar probabilities are saved and restored before further modeling, avoiding a duplicate sparse-matrix structure. Cross-profile column scores sum calibrated pair support multiplied by the two sequence weights. Existing gaps are carried through merges; there is no extra gap penalty in this assembly objective.

For small profile matrices, dynamic programming uses dense scores and a byte traceback. Above two million cells it solves exactly the same positive-weight objective as a maximum-weight increasing chain, using a Fenwick tree and sparse column accumulation. Pair guide scores also use sparse increasing-chain dynamic programming. This avoids quadratic traceback memory for large insertion-rich alignments.

Refinement strips columns empty in each partition and realigns guide-tree partitions, singleton sequences, and seeded random partitions. A split is accepted only if its fixed weighted pair-support objective improves. Each start permits 80 updates for fewer than 30 unique sequences, otherwise 100, with an early convergence stop. The seed is 19790531. Up to 40 unique sequences, average-linkage, complete-linkage, and neighbor-joining starts are refined and the highest-scoring result is retained. Larger families use the initial guide only. All starts use the same sequence weights and scoring matrices.

### Leave-one-out linear and graph profiles

One further posterior-estimation pass uses the first alignment. Each sequence is registered against a profile of up to eight nearest other sequences, excluding itself. Target weights are the guide weights multiplied by query-to-target guide similarity. Profile columns use weighted non-gap amino-acid frequencies.

Profile substitution odds use BLOSUM50 at beta 0.4, normalized by symmetric matrix scaling so the joint frequencies have the standard amino-acid background marginals. There is a 0.2 match-score offset. Two representations are averaged equally:

- A linear profile attenuates log match scores and profile deletion costs by column occupancy. Short gap costs are 9/0.4; long costs are 23/0.04; terminal costs are 1/0.03.
- A directed acyclic profile graph has edges between consecutive non-gap columns in each target row. Edge weights are target support divided by source-column occupancy. A local forward/backward model follows alternative insertion branches, with occupancy-weighted starts and termination at any match. It uses conditional amino-acid frequencies, short gap costs 6/0.4, and long costs 23/0.04. This avoids treating independent insertions as one long compulsory chain.

The implementation precomputes emissions for 21 residue classes against profile columns, avoiding repeated dot products at every query residue. Registrations map back to the original alignment columns. A residue-pair score averages the two registration directions, then combines with the old probability as `old + 0.8*new*(1-old)`. A row/column capacity normalization bounds match mass. One more consistency round is followed by assembly and refinement using the updated probabilities.

OpenMP parallelizes independent pair calculations, consistency transformations, and sequence/profile registrations, with at most the requested number of threads. There is no GPU code. An emergency Python FASTA-padding fallback preserves sequence integrity if the native executable fails. It was not needed in normal validation; a forced native failure separately verified the wrapper's fallback path.

## Validation

The official scorer accepts all eight supplied families: **TC 0.5883444464, SP 0.7775309407**, 832 reference core columns. The final eight default entry-point calls plus scoring took about 1.77 seconds in the development environment at eight threads. These are development results, not hidden-benchmark claims.

Independent exhaustive tests compare forward/backward marginals with enumerated paths for global/local models, variable gaps, custom emissions, amino-acid-indexed lookups, and branched graphs. Errors were below 3e-8; a linear graph exactly matches the corresponding local sequence model. One thousand randomized sparse/dense optimization checks had zero optimal-score difference. The cleaned source produced byte-identical alignments on all eight development families compared with the tested implementation.

Additional tests cover duplicate expansion, ambiguous letters and stop symbols, empty rows, all-empty families, gap-only rows, indented/CRLF FASTA, and long independent insertions. One and eight threads produce byte-identical output on the 14-sequence development family. Generated ancestry tests include 24 small families and stress cases with 34 and 142 sequences; every output passed explicit sequence/header/width checks. The final 142-sequence stress run took about 90 seconds, with approximately 6.5 GiB peak RSS. Its reference covers six of the inputs and gives TC 0.9390 / SP 0.9784. Saving only scalar probabilities during calibration produced byte-identical outputs on all eight development families and this stress case.

## References and data provenance

All alignment code was written for this task from state recurrences and mathematical definitions. No implementation from another alignment program or library was copied, called, linked, or vendored.

- Do et al., Genome Research (2005), https://doi.org/10.1101/gr.2821705 — maximum expected accuracy and probabilistic consistency concepts.
- Liu et al., Bioinformatics (2010), https://doi.org/10.1093/bioinformatics/btq338 — weighted-profile/consistency context.
- Lee, Grasso and Sharlow, Bioinformatics (2002), https://doi.org/10.1093/bioinformatics/18.3.452 — partial-order representation concept. The weighted graph forward/backward recurrences here were derived independently.
- Standard numeric BLOSUM45 and BLOSUM50 tables: https://ftp.ncbi.nlm.nih.gov/blast/matrices/BLOSUM45 and https://ftp.ncbi.nlm.nih.gov/blast/matrices/BLOSUM50 . Only numeric substitution data were imported. BLOSUM62 is also present as an optional substitution table.
- NCBI scoring explanation: https://www.nlm.nih.gov/ncbi/workshops/2023-08_BLAST_evol/blast_score.html .

During research, additional standard Gonnet, VTML and MIQS numeric tables and Chou–Fasman propensities were tested. Those unused tables and algorithms were removed from the submission. Their data sources were https://www.mathworks.com/help/bioinfo/ref/gonnet.html , GenomeNet AAindex MUET020101/MUET020102/CHOP780201/CHOP780202/CHOP780101, and the public rounded MIQS data table at https://gitlab.com/mcfrith/last/-/raw/main/data/MIQS.mat (Yamada & Tomii, https://doi.org/10.1093/bioinformatics/btt694). No program implementation from these distributions was copied.

## Development commands

Commands were run from the writable work directory. All experiment alignments, scores, generated synthetic data, experiment scripts and test harnesses were kept outside `align/`. Only the supplied `../dev/mini` references were used as real development truth. No hidden evaluation files were sought or read.

Initial inspection and build:

```sh
cat ../TASK.md
cat ../score.py
./align/build.sh
./align/run.sh ../dev/mini/BB11001/in.fasta first.afa 8
python evaluate.py '{}'
```

The first compiler invocation required adding `-static-libstdc++ -static-libgcc` because the compiler's C++ runtime was newer than the system runtime. The build script includes these flags.

The experiment scripts invoke the entry point sequentially, one family at a time, with eight threads, and score using the supplied scorer module. Exact script commands run so far:

```sh
python grid.py > grid.log 2>&1
python matrixgrid.py > matrixgrid.log 2>&1
python localgrid.py > localgrid.log 2>&1
python contextgrid.py > contextgrid.log 2>&1
python ensemblegrid.py > ensemblegrid.log 2>&1
python profilegrid.py > profilegrid.log 2>&1
python matrixgrid2.py > matrixgrid2.log 2>&1
python gapgrid.py > gapgrid.log 2>&1
python normgrid.py > normgrid.log 2>&1
python guardgrid.py > guardgrid.log 2>&1
python normalizegrid.py > normalizegrid.log 2>&1
python rethreadgrid.py > rethreadgrid.log 2>&1
python rethreadgrid2.py > rethreadgrid2.log 2>&1
python productgrid.py > productgrid.log 2>&1
python alternatives.py > alternatives.log 2>&1
python anchorgrid.py > anchorgrid.log 2>&1
python smoothgrid.py > smoothgrid.log 2>&1
python relgrid.py > relgrid.log 2>&1
python knngrid.py > knngrid.log 2>&1
```

Two concurrent early experiment drivers shared an output path, causing a development scoring race; those experiments were stopped, and subsequent alignment experiments were run sequentially. `profilegrid.py` was also stopped after the first parameter blocks established that large profile-only contributions degraded accuracy.

Probability verification and generated-data tests:

```sh
g++ -O2 -std=c++17 -fopenmp -static-libstdc++ -static-libgcc probability_check.cpp -o probability_check
./probability_check
python simulate.py
python synthetic_evaluate.py '{"models":"2:.4:10:.8,1:.35:14:.6"}' > synthetic-base.log 2>&1
python synthetic_evaluate.py '{"models":"2:.4:10:.8,1:.35:14:.6"}' stress > stress-base.log 2>&1
python synthetic_evaluate.py '{"models":"2:.4:10:.8,1:.35:14:.6","rethread":1,"rnormalize":1,"rgaps":1,"rmix":1,"ropen":9,"rext":0.4}' > synthetic-rethread.log 2>&1
python synthetic_evaluate.py '{"models":"2:.4:10:.8,1:.35:14:.6","rethread":1,"rnormalize":1,"rgaps":1,"rmix":0.8,"rfuse":1,"ropen":9,"rext":0.4}' > synthetic-fuse.log 2>&1
python synthetic_evaluate.py '{"models":"2:.4:10:.8,1:.35:14:.6","rethread":1,"rnormalize":1,"rgaps":1,"rmix":0.8,"rfuse":1,"ranchor":0.4,"ropen":9,"rext":0.4}' stress > stress-anchor.log 2>&1
python synthetic_evaluate.py '{"models":"2:.4:10:.8,1:.35:14:.6","rethread":1,"rnormalize":1,"rgaps":1,"rmix":0.8,"rfuse":1,"ropen":9,"rext":0.4,"rrelcoverage":1,"rrelscale":0.1,"rcoverage":1}' stress34 > stress-rel.log 2>&1
python synthetic_evaluate.py '{"models":"2:.4:10:.8,1:.35:14:.6","rethread":1,"rnormalize":1,"rgaps":1,"rmix":0.8,"rfuse":1,"ropen":9,"rext":0.4,"rcoverage":1}' stress34 > stress-coverage.log 2>&1
```

The independent probability harness exhaustively enumerates all allowed paths for short sequence pairs and compares all residue-match marginals, including local/global endpoints, variable gaps, custom emissions and amino-acid-indexed emission lookup. Maximum errors were below 3e-8. Synthetic tests include independent insertions, terminal extensions, subfamilies, up to 142 sequences, and exact output-integrity checks. Their references were generated from the simulated ancestry, not obtained from any benchmark.

Later model experiments, cleanup and final checks:

```sh
python calibgrid.py > calibgrid.log 2>&1
python graphgrid.py > graphgrid.log 2>&1
python hybridgrid.py > hybridgrid.log 2>&1
python refinegrid.py > refinegrid.log 2>&1
python directgrid.py > directgrid.log 2>&1
python finalmodelgrid.py > finalmodelgrid.log 2>&1
python seedgrid.py > seedgrid.log 2>&1
python final_stress_candidates.py > final_stress_candidates.log 2>&1
python cleanup_source.py
g++ -O3 -std=c++17 -fopenmp -DNDEBUG -static-libstdc++ -static-libgcc -I align clean_source.cpp -o clean_aligner
python compare_cleanup.py
cp clean_source.cpp align/aligner.cpp
cp clean_matrices.hpp align/matrices.hpp
./align/build.sh
python validate_final.py
python synthetic_evaluate.py '{}' stress > final-stress.log 2>&1
g++ -O2 -std=c++17 -fopenmp -static-libstdc++ -static-libgcc probability_check.cpp -o probability_check_final
g++ -O2 -std=c++17 -fopenmp -static-libstdc++ -static-libgcc graph_check.cpp -o graph_check_final
g++ -O2 -std=c++17 -fopenmp -static-libstdc++ -static-libgcc sparse_check.cpp -o sparse_check_final
./probability_check_final
./graph_check_final
./sparse_check_final
python fresh_verify.py
```

The final exact memory optimization replaced the assembly-time sparse-matrix copy with scalar save/restore. It was checked against the prior implementation on all development families and the 142-sequence stress case, and with 250 randomized restoration tests. Commands after that source edit:

```sh
./align/build.sh
python synthetic_evaluate.py '{}' stress142 > scope-stress142.log 2>&1
cmp stress142-before-scope.afa synthetic-output/stress142/out.afa
g++ -O2 -std=c++17 -fopenmp -static-libstdc++ -static-libgcc score_scope_check.cpp -o score_scope_check
./score_scope_check
python fresh_verify.py
python final_validate.py
python forced_fallback_check.py
```

`final_validate.py` invokes `./align/run.sh <family>/in.fasta dev-output/<family>/out.afa 8` for every supplied development family, verifies byte identity with the validated outputs, and calls the official `score_run` function. The final scorer was also called directly:

```sh
python - <<'PY'
import runpy
from pathlib import Path
score_run = runpy.run_path('../score.py')['score_run']
dev = Path('../dev/mini')
print(score_run(dev, Path('dev-output'), dev, None))
PY
```

Experiment drivers and generated validation data are development records outside the submission directory, and are not runtime or build dependencies. The submitted source contains only the selected models and their supporting routines; unused experimental scoring tables and prediction methods were removed. The fresh-copy test builds from source without a prebuilt executable, runs from a different working directory with spaces in paths, and also checks automatic rebuilding by `run.sh`.

Final submission cleanup:

```sh
chmod 755 align/run.sh align/build.sh
chmod 644 align/aligner.cpp align/matrices.hpp align/fallback.py align/NOTES.md
rm -- align/aligner
```

The executable is deliberately absent from the submitted directory. `build.sh` recreates it entirely inside the copied tool directory.

