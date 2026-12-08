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
| `scripts/` | the code that produced them |

## Which numbers you can check from here

Everything from the September Evo 2 sweep and the November array-first search has a file in
`data/` and recomputes. The corpus-wide census from 2026-11-06 onward was run on biotite and
only its write-up came back to this machine; figures from it are marked **on the cluster** in
the pages, and the cluster directories are named wherever one appears. The relevant paths are
under `/groups/doudna/evany/`, which is group-readable.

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
