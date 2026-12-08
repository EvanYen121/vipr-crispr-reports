# vrRNA in CRISPR space

Five reports and two interactive viewers on a period-5 repeat grammar found beside *vipr*
effectors, and on the Ace Lake element the thread was built on.

**Read it here: https://evanyen121.github.io/vipr-crispr-reports/**

Work by Evan Yen in the Doudna Lab, July to November 2026, written up on leaving in December.
This is the second of two handoffs; the first, on satellite vrRNAs in *Escherichia* and
*Shigella*, is at https://evanyen121.github.io/vipr-satellite-reports/

## What is here

| | |
|---|---|
| `index.html` | contents, and the four things that will mislead a reader of the raw files |
| `acelake.html` | the Ace Lake element: its array, confirmed at the read level, and its absent YnnGG ladder |
| `grammar.html` | the period-5 grammar, the CnnGG motif, and the specificity controls |
| `search.html` | the array-first search and the caller-free census |
| `open.html` | the published paper, and what none of this establishes |
| `candidates.html` | viewer: all 175 default-minced candidate arrays, tier-filterable |
| `ladder.html` | viewer: ten arrays as pentamer tracks, picked for clean repeat boundaries rather than for strength. Nine are in the triage's underpowered drop bucket |
| `data/` | the result tables and annotated records the pages cite. `final_ranked.json` is the one file to read by prefix: 1,914 of its 2,935 entries are `PERM:` permutation nulls |
| `scripts/` | all 43 scripts from the thread, grouped below |

## Which numbers you can check from here

Everything from the September Evo 2 sweep and the November array-first search has a file in
`data/` and recomputes. The corpus-wide census from 2026-11-06 onward was run on biotite and
only its write-up came back to this machine; figures from it are marked **on the cluster** in
the pages, and the cluster directories are named wherever one appears. The relevant paths are
under `/groups/doudna/evany/`, which is group-readable.

## The scripts

All 43 from the thread's `scripts/` folder, not only the ones a page names. Several produce
files this repository ships, so they are here even where no page cites them.

| arm | scripts |
|---|---|
| Evo 2 sweep | `run_evo.py` `evo2_score_locus.py` `evo2_ladder_profile.py` `evo2_compare_acelake.py` `tracks.py` `checkpoint.py` `parse_sweep.py` |
| the anchor and grammar statistics | `anchor_sweep.py` `grammar_scan.py` `grammar_map.py` `seqscan.py` `single_g_ladder.py` `single_g_corpus.py` |
| repeat ladders and truncation | `repeat_ladder_test.py` `repeat_ladder_compare.py` `truncated_units_scan.py` `pentamer_ladder_data.py` |
| YnnGG labelling | `label_all_ynngg.py` and its independent no-regex check `check_all_ynngg.py` |
| other detectors | `gapless.py` `fixedbase.py` `acelake_gate.py` |
| filters | `infofilter.py` `lowcomp2.py` |
| Mantel test, grammar against effector tree | `mantel_build.py` `mantel_run.py` `mantel_mask.py` `mantel_anchor_signal.py` |
| clade structure | `clade_stratify.py` `effect_sizes.py` |
| never-scanned corpus, round 3 | `round3_build.py` `round3_worker.py` |
| GenBank and windows | `mkgb.py` `candidate_gb.py` `candidate_deep_gb.py` `wingenes2.py` `build_browser_data.py` |
| cluster and sweep drivers | `sweep.sh` `perm_sweep.sh` `enrich.sh` `foldsearch.sh` `allvipr2.sh` `noeff_ann.sh` |

Three of them call the Evo 2 endpoint and read a key from `~/.evo2_key`, which is not in this
repository. Ten of the drivers use `/groups/doudna/evany/` paths on biotite. `wingenes2.py` and
`evo2_compare_acelake.py` take their input directory from `VIPR_CANDIDATES` and
`VIPR_ACELAKE_DIR`; everything else runs from this folder or takes paths as arguments.

## Editing

Page bodies are authored by hand. The shared `<head>` and the set navigation are stamped into
every page from one definition by `build.py`:

```
python3 build.py
```

Edit `NAV` or `head()` in that script, run it, and all seven pages move together. `assets/nav.css`
is the same file as in the satellite report set and should not be edited to suit this site;
`assets/viewer.css` adapts its width to this site's column and is loaded after it.

## The published paper

Peter H. Yoon et al., *A noncontiguous code for RNA-guided DNA recognition at the origin of
CRISPR-Cas*, Science **393**, 1230 (2026), doi
[10.1126/science.aei0498](https://doi.org/10.1126/science.aei0498). `open.html` lists the six
supplementary items this work touches, by figure number.
