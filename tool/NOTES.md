# RillWeave 1.0.0

## Algorithm

RillWeave aligns proteins on the CPU. It estimates match probabilities for pairs of sequences, combines evidence from other members of the family, then assembles and refines a multiple alignment.

### Pair evidence

A path consists of matched residue pairs separated by zero or more insertions on one side. Each match contributes a positive weight. Each nonempty internal gap of length d contributes the sum of two exponentials of negative affine costs, one favoring short gaps and one allowing long gaps. Unmatched prefixes and suffixes have separate, smaller costs with a long tail. Both sequences can have an overhang at the same end. A forward and a reverse dynamic program sum over paths, with row scaling to control overflow. Multiplying the two messages at each possible match and normalizing by the path sum gives the match probability.

The first pass uses a balanced substitution table and an identity bonus. If the fraction of identical residues among expected matched pairs is low, a second pass uses a table for distant sequences and terms for local residue composition. Its mixing weight increases as identity decreases, up to 0.72. Both tables come from this development session. Nonstandard residues occupy a neutral to slightly unfavorable class and retain their input letters.

### Multiple alignment

I retain sparse match tables in both directions. Mean row maxima scaled for the lengths of the two sequences measure similarity. Each sequence has weight inversely proportional to one plus the sum of cubed similarities to other sequences. This reduces the effect of close relatives. Two synchronous consistency passes reinforce matches through shared neighbors. A pass mixes the current table with a weighted average of sparse matrix products through up to 20 other sequences. The direct share is at least 0.21 and at least the reciprocal of the number of sequences. The weights favor nonredundant neighbors that align well to both sequences.

The guide tree repeatedly joins the most similar clusters, updating similarities by a convex combination of maximum and mean linkage. When merging two profiles I sum weighted residue match probabilities over pairs of rows. A sparse dynamic program finds an increasing chain of matches, penalizing changes of diagonal. It uses a best value per diagonal and a Fenwick tree of prefix maxima over the second coordinate. Unsupported intervals are filled in sequence order, with unpaired residues placed in a single run. For refinement, cuts in the guide tree split the result into two groups. I remove empty columns on each side, then align the two groups again. The work limit for these splits is six times the square of the number of sequences, measured in pairs crossing a split.

Very broad families use recursive grouping by overlap of exact three-residue and chemically reduced four-residue words. Groups are aligned separately, then represented by consensus residues in columns occupied by at least half the group. Skipped columns retain their places in the coordinate map. Expansion restores all member sequences. This controls the number of pairwise comparisons in a single alignment. Very long pairs use a diagonal strip.

## Workflow

The only supported execution profile is CPU with protein input. Build a fresh copy with `./build.sh` and run `./run.sh in.fasta out.afa 8` in the copy. The entry point also builds if needed. The build uses C++17 and OpenMP, with native CPU instructions and contraction of floating-point operations disabled.

* `main.cpp` reads the FASTA records, removes gap characters, uppercases the residues and collapses exact duplicate sequences. It restores every header and duplicate, checks residue order and writes equal-length FASTA rows with hyphens to the requested path.
* `scores.h` constructs the substitution scores and computes per-sequence neighborhood factors.
* `groups.h` schedules the family or its subdivisions, and handles consensus and expansion.
* `posterior.h` contains pairwise probability calculations and sparse storage.
* `weave.h` handles consistency, the guide tree, sparse profile merging, traceback and refinement.

The compiled program reads only its input FASTA. No seeds are needed. Indexed parallel jobs have disjoint outputs. Tables are read from the previous pass, sums use fixed iteration order, and ties use input, coordinate or traversal order.

## References

Algorithmic background came from Do et al., [ProbCons](https://pmc.ncbi.nlm.nih.gov/articles/PMC546535/), Roshan and Livesay, [Probalign](https://academic.oup.com/bioinformatics/article/22/22/2715/197384), and Liu et al., [MSAProbs](https://academic.oup.com/bioinformatics/article/26/16/1958/218540). I consulted descriptions of probabilistic consistency, partition functions and weighted profile alignment. I implemented the algorithms here and did not use other aligners, external alignments, externally fitted scores or pretrained weights.

## Development results

All tests and fits used only the eight directories BB11001 through BB11008 under `../dev/mini`, with `in.fasta` for prediction and `ref.fasta` for development scoring and tuning. All reported final quality measurements are in-sample. These families have 4 to 14 sequences of 52 to 540 residues. There are 832 scored reference columns.

### Score construction and exploratory runs

I ran `python3 -B count.py` from work/ to count 17,200 standard amino acids and 18 X residues, and 18,101 unordered within-column pairs of standard uppercase reference residues. The counts in `scores.h` pool all eight families in both directions, counting diagonal pairs twice. I combine smoothed log observed-to-expected ratios with a prior based on groups of chemically similar residues, then balance the resulting positive matrix to the input frequencies.

I fitted the second score table using original development-only C++ code. For each pair I minimized the difference between the log path sum and the log sum restricted to paths passing through all uppercase core matches. The latter factors into independent intervals between consecutive required matches. The pair weight was 5 divided by the number of other sequences in the family. I differentiated both sums by a reverse sweep and used a limited-memory quasi-Newton update with backtracking and quadratic regularization. The starting substitution score was 0.65 times the balanced score plus 0.10. Adjustable terms included symmetric substitutions, shared chemical groups, identity and per-letter offsets, near and far neighbor composition and gap costs. The fitted table in the tool combines the substitution terms and rounds to units of 0.0001. Neighbor features use centered counts of hydrophobic, turn-associated and charged residues at distances 1–2 and 3–4. The inference constants include rounding, shrinkage and manual tuning. No input identifiers or alignment paths enter the parameters.

Commands below name local development helpers, excluded from the submission. The sweeps used the same eight supplied families. Intermediate in-process scores used a shortcut for these references, in which every core column includes every row. The final test uses the supplied scorer.

* `bash qbuild` and `python3 -B sweep.py | timeout 120 ./q >sw1` tested substitution scaling, gap costs, consistency and refinement. I ran `bash tbuild`, checked sample gradient entries with `./train 0 0.08 0` and fitted with `timeout 120 ./train 0 0.08 50 >fit1 2>log1`. I corrected a reversed index shift in an early development gradient before using the fit. The first fitted variant in `python3 sweep2.py | timeout 90 ./q 8 fit1 >sw2` gave mean TC 0.53265 and SP 0.75617.
* `bash cvbuild`, `timeout 420 python3 cv.py .05 .10 >cvlog` and `timeout 60 ./q 8 .05 <kwargs` evaluated refits leaving out one family at a time, including recomputing the starting matrix without that family. The first setting with regularization scale 0.05 gave TC 0.52541 and SP 0.73795. This was an intermediate model. I used these results in development, so this is not an independent final validation.
* I ran `for r in 03 05 12 16; do timeout 90 ./train 0 0.$r 45 >fit$r 2>log$r || exit; done` and `timeout 60 python3 -B fitrun.py fit03 fit05 fit1 fit12 fit16` to vary the regularization scale. `python3 -B mix.py | timeout 120 ./q 8 fit05 >mixfit05` explored a mixture. `python3 -B profile.py | timeout 160 ./q 8 fit05 >pfit05` compared adding profile evidence at each merge. A profile posterior variant achieved 0.55199 TC and 0.75743 SP in 0.623 s inside the test process versus 0.54022 and 0.75784 in 0.169 s without it. I dropped the extra calculation.
* `bash ctxbuild`, `timeout 180 ./ctxtrain 0 .05 45 >ctx05 2>ctxlog` and `python3 -B optsctx.py | timeout 90 ./q 8 ctx05 >pct` tested composition and local correlations. The initial full-context variant yielded 0.54071 TC and 0.75859 SP in 0.249 s in process. I retained only the simpler composition terms. `bash mbuild` and `timeout 360 python3 -B margin.py .05 >mlog` ran `./margin 0 .05 40` for the pooled fit and eight refits. The pooled fit converged after 35 updates. I used `cp margindir/0_.05.scores marg` for subsequent trials.
* I ran `python3 -B maropts.py | timeout 160 ./q 8 marg >mmarg`, `python3 -B sparse.py | timeout 90 ./q 8 marg >spmarg` and `python3 -B mrange.py | timeout 120 ./q 8 marg >rangemarg` while changing consistency weights, decoding and pruning. Sparse cutoffs of 0.008 and 0.004 gave TC 0.54483 and SP 0.76049 in 0.187 s. Cutoffs of 0.025 and 0.0125 gave about 0.5401 and 0.7625 in 0.102 s. These sweep times exclude process startup, file I/O and building.

### End-to-end tests

I built and ran separate copies in work/. `cp -a align trial` and `./trial/build.sh` built the initial version. After making the output directory, `(ulimit -v 4194304; timeout 15 ./trial/run.sh ../dev/mini/BB11001/in.fasta baseline/BB11001/out.afa 8)` gave a valid smoke prediction with TC 0.3333 and SP 0.6082. The length-ordered baseline passed all eight with mean TC 0.217244 and SP 0.500272 using `python3 -B bench.py baseline 8 3`. Its sum of median wall times was 0.23627 s. Python timeout polling rounded these short times up, so I switched to the external timeout command.

For the following runs, `bench.py` set the address-space limit to 8 GiB and launched each family sequentially with `timeout 60 ./trial/run.sh ../dev/mini/FAMILY/in.fasta RUN/FAMILY/out.afa 8`, substituting each family and run directory. It measured elapsed time with time.perf_counter around each process, including startup, input and output. It then called score.score_run on the output collection using ../score.py. Building and scoring are excluded. Times are sums of per-family medians.

* `./trial/build.sh && python3 -B bench.py proba 8 2` gave 0.473483 TC and 0.696201 SP in 0.20105 s for the initial probability-based version, with no invalid outputs.
* `cp finalcopy/* trial/`, `./trial/build.sh`, `(ulimit -v 8388608; timeout 30 ./trial/run.sh ../dev/mini/BB11001/in.fasta smoke.afa 8)` and `python3 -B bench.py firstfull 8 3` gave 0.547977 TC and 0.762918 SP in 0.15630 s. All outputs passed. BB11002 had zero TC, despite SP 0.7374. One sequence contains two similar regions and the alignment chose a different one from the reference.
* I reduced the group limit to four and the full-grid cutoff to 120,000 cells in a separate copy. `./reduced/build.sh && python3 -B reduced.py force 8 1` exercised both paths on the supplied inputs. All outputs passed with TC 0.469656 and SP 0.707257 in 0.10265 s. These deliberately reduced limits cost quality.

### Additional checks and parameter selection

For the timing and tuning comparisons below, the executable and analysis helpers were built in work/ outside the submission. The C++ sweep drivers directly invoked functions from experimental source copies. They were recompiled for each stage. Only the end-to-end tests include process startup and I/O.

* I ran `python3 -B edgechange.py`, `bash dbuild` and `python3 -B edgeopts.py | timeout 90 ./drv 8 >edgerun`. Charging additional length-dependent penalties on unmatched ends did not help. For example, in this sweep the initial 0.54798 TC and 0.76292 SP fell to 0.4602 TC and 0.7021 SP with a cost of 0.06 per terminal residue in units of the total pair weight.
* `python3 -B probsedit.py`, `bash pdbuild`, `python3 -B popts.py | timeout 120 ./drv 8 pair >pairrun` and `python3 -B popts.py | timeout 120 ./drv 8 >multip` compared pair parameters. In the initial setting, aligning all two-sequence subsets separately and averaging their core pair recovery within each family and then across families gave 0.63931. The full-family mean SP was 0.76292.
* `python3 -B variants.py`, `bash sbuild` and `for k in 0 3 5; do python3 -B conopts.py | timeout 160 ./subs "$k" >"res$k"; done` tested consistency and decoding using cached pair tables. Here 0 means the full family. For sizes 3 and 5 I used up to 16 equally spaced subsets in integer bitmask order per family, taking all rows when fewer were available. On triples a floor of 1 divided by family size for the direct contribution improved mean TC from 0.5666 to 0.5714 and SP from 0.6714 to 0.6753. I adopted that floor. It left the full-family scores unchanged.
* With a shorter shell launcher and floating-point contraction enabled in a trial build, `./fast/build.sh && python3 -B fast.py opttest 1 3 && python3 -B fast.py optthread 8 3` gave the same scores in 0.47046 and 0.14840 s. I kept the launcher and retained the original conservative floating-point flags. The speed differences were small.
* I also tried a vectorized sweep over anti-diagonals. `./diagtest/build.sh && python3 -B diagtest.py diag1 1 2 && python3 -B diagtest.py diag8 8 2` exposed an indexing mistake with TC 0 and SP 0.042115. After correcting the mapping to row-major output, `./diagtest/build.sh && python3 -B diagtest.py correct1 1 2 && python3 -B diagtest.py correct8 8 2` reproduced the original scores. Its 0.64049 and 0.17607 s were slower, so the submission uses the row sweep.
* In a separate checkalt copy I forced grouping at three sequences, banding above 70,000 cells, sparse accumulation above 32 columns and parallel word comparisons from four rows. I ran `(cd checkalt && g++ -std=c++17 -O1 -g -D_GLIBCXX_ASSERTIONS -fsanitize=undefined -fno-sanitize-recover=all -fopenmp -ffp-contract=off main.cpp -o rill)` followed by `python3 -B checkalt.py altcheck 8 1 && python3 -B checkalt.py altcheck1 1 1 && diff -qr altcheck altcheck1`. There were no diagnostics, invalid families or byte differences. TC was 0.462128 and SP was 0.671841 under these artificial limits. The instrumented runs took 0.26797 and 0.48791 s respectively.

### Final build and measurements

I ran `python3 -B validate.py >validation.log` from work/. This development helper used shutil.copytree to copy only align/ to a fresh directory, set an 8 GiB address-space limit and invoked `./freshbuild/build.sh` (4.600 s). It checked the first one, two and three rows of the supplied BB11001 input separately with `timeout 60 ./freshbuild/run.sh subN.fasta subN.afa 8` for N from 1 to 3. The supplied prediction checker accepted all three, with widths 83, 92 and 93. It then measured five complete runs each with 1 and 8 threads. Every run produced eight valid families, and output bytes matched across all repeats and both thread counts.

The following commands reproduce one complete scoring pass for each thread count from work/ using a fresh copy. The measurement helper used the same argument lists in separate subprocesses, with time.perf_counter just around each timeout invocation. These wall times include the wrapper, startup, input, alignment and output. Build, directory creation, byte comparisons and scoring are excluded.

```sh
cp -a align reproduce
./reproduce/build.sh
(
    ulimit -v 8388608
    for nt in 1 8; do
        for f in ../dev/mini/*; do
            dst="run$nt/${f##*/}"
            mkdir -p "$dst"
            timeout 60 ./reproduce/run.sh "$f/in.fasta" "$dst/out.afa" "$nt" || exit 1
        done
        PYTHONPATH=.. python3 -B -c 'import score,sys; print(score.score_run("../dev/mini",sys.argv[1],"../dev/mini",0))' "run$nt"
    done
)
```

| Family | TC | SP | Median 1 thread, ms | Median 8 threads, ms |
| --- | ---: | ---: | ---: | ---: |
| BB11001 | 1.000000 | 1.000000 | 5.876 | 5.620 |
| BB11002 | 0.000000 | 0.737395 | 10.762 | 7.102 |
| BB11003 | 0.655870 | 0.790148 | 25.648 | 12.082 |
| BB11004 | 0.494565 | 0.664855 | 21.642 | 11.050 |
| BB11005 | 0.306818 | 0.663462 | 273.699 | 60.573 |
| BB11006 | 0.479167 | 0.570685 | 34.738 | 14.114 |
| BB11007 | 0.753521 | 0.897887 | 103.614 | 30.594 |
| BB11008 | 0.693878 | 0.778912 | 12.978 | 10.592 |

The supplied scorer reported family means of **0.547977 TC** and **0.762918 SP**. The median time for all eight commands together was **0.48956 s with one thread** and **0.15249 s with eight threads**. The corresponding sums of per-family medians were 0.48896 s and 0.15173 s. Small timing differences can reflect process startup and scheduling.

## Limits

CPU protein FASTA only. The program uses up to 32 threads and no GPU. Ambiguous residues are retained but have little influence on scores. The objective can favor the wrong copy of a repeat and cannot reorder domains or match circular permutations. Early merges and discarded low-probability matches can limit later refinement.

Ordinary pair calculations take time proportional to products of sequence lengths. Consistency also depends on the number and density of sparse tables. Above 10 million pair cells the pair calculation uses a strip, which may miss large offsets. Grouping limits each level to 4–96 profiles according to average length and can hide minority insertions. Very large inputs can still exhaust memory or time.

Peak memory for the final build was not separately profiled. Memory checks used the address-space limit and process exit status. Performance at evaluation scale, generalization to unseen data and hardware other than this CPU session were not measured. The supplied development set is small, there is no independent test set or GPU in the session, and the later evaluation resources are unknown.
