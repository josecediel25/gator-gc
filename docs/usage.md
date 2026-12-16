# Queries and window rules

Query files may be **protein FASTA** or **HMM files** (detected from the content, mixable), with any number of
sequences or profiles each.

## Two modes

**Simple:** `-rq` queries are all required, `-op` queries are shown and scored but never define a window.

```bash
gator-gc -rq pigC.faa pigG.faa pf_pigs.hmm -op extras.faa -d DB -o out
```

**Rule:** all files under `-q`, the logic in `-rule`. Only the queries the rule names are used, so a `-q` file can be
a whole library (e.g. Pfam). `-ro` names (space or comma separated) queries that are searched and scored but never
define a window; a query file given to `-ro` makes every query in it optional (those the rule names stay required).

```bash
gator-gc -q queries.faa Pfam-A.hmm -rule "PF00668 and (pigC or pigG) and not PF00109" -ro pigH -d DB -o out
gator-gc -q PF00589.hmm -rule "PF00589 and @lanthipeptide-class-ii" -ro phages_opt.hmm -d DB -o out   # all of a file
```

Check a rule in seconds with `-n/--dry-run`: it resolves the queries and roles, runs the
[overlap check](query-overlap.md), writes `run_parameters.txt` and stops before the search.

## The rule language

- **Names:** the first word of a FASTA header (`>pigC prodigiosin synthase` is `pigC`), or an HMM name or accession
  (`PF00668.25` or `PF00668`). Quote names with spaces: `"my protein (1)"`. A name that matches nothing is an error
  with spelling suggestions.
- **Operators:** `not`, `and`, `xor`, `or` and parentheses, in that order of precedence: `a and b or c` means
  `(a and b) or c`.
- A term is true when the window has a hit for it. Hits are clustered with gap `-rd`, and each cluster is tested
  against the rule; `not x` rejects clusters with `x` within `-rd`.
- **`cds( ... )`** is true when **one gene** satisfies what's inside. Class I lanthipeptides (a LanB, a LanC that is
  not a kinase-fused LanKC, no YcaO):

  ```
  (Lant_dehydr_N or Lant_dehydr_C) and cds(LANC_like and not Pkinase) and not YcaO
  ```

- **`minimum(n, [a, b, c])`** is true when at least `n` of the listed names are found.
- Names the rule only wants absent (Pkinase in `cds(LANC_like and not Pkinase)`) are checked but never link genes or
  widen a window; such a gene is drawn and scored as a neighbour.
- A gene hit only by names used inside `@rules` counts only where one of those rules holds around it (within its
  CUTOFF). Otherwise it is a neighbour and links nothing: APH beside a class-ii cluster, without HopA1 for class-v.
- Without `-rule`, every `-rq` query must be found on its own gene.

## antiSMASH rules

`@name` is an antiSMASH 8 detection rule, so a cluster class combines with your own genes in one rule:

```bash
gator-gc -q pfam_subset.hmm -rule "PF00589 and (@lanthipeptide-class-i or @lanthipeptide-class-ii)" -d db -o out
gator-gc -rule "@deazapurine" -d db -o out          # only antiSMASH rules: -q is not needed
```

- The rules, their `DEFINE`s and their profiles come with GATOR-GC (`gator_gc/flat/antismash`, from the strict,
  relaxed and loose rule files). Profiles are searched with antiSMASH's bit-score cutoffs, not `-he`, and where related
  profiles (antiSMASH's equivalence groups, e.g. KS subtypes) overlap on a protein, only the best scoring counts.
  Those related profiles are searched only on the proteins hit by their group (not cached: seconds).
- Each `@rule` holds where antiSMASH's would: its conditions are met by genes within its `CUTOFF` of one gene with its
  own hit for the rule, and those genes are linked by that `CUTOFF` whatever `-rd` is. `-rd` joins the rest of the rule
  to it (e.g. `-rd 5`: PF00067 within 5 kb of the cluster, whose genes may still be 20 kb apart); by default it is the
  largest `CUTOFF` of the `@rules` named.
- 98 of antiSMASH 8's 103 rules can be used. Refused: oligosaccharide and saccharide (`repeatable()`), and
  cyanobactin, darobactin and triceptide (precursor finders that antiSMASH computes in code, not with an HMM).
- Not used: `NEIGHBOURHOOD` (`-we` sets the context), `EXTENDERS` and `RELATED`. To see RELATED genes, add them with
  `-ro` from your own HMM file.
- `run_parameters.txt` records the antiSMASH version and each `@rule` written out.
- Another antiSMASH version: `python tools/build_antismash_data.py /path/to/antismash -o my_rules`, then
  `--antismash-rules my_rules`.

## The genome prefilter

Before placing hits on contigs, `gator-gc` drops the genomes that cannot hold a window under a relaxed form of the
rule (`not` ignored, `xor` as `or`, `cds()` checked per genome). The windows are the same. With a common domain this
saves hours: PF04055 had 27.5 million hits in 1.9 million genomes, and with a rare required part only the genomes that
also have it are looked at. The log reports `Genome prefilter: N of M genomes with hits could hold a window`.

Two small files next to the database speed up searches: each genome's block of protein ids
(`<database>.genome_ranges.npz`) and where to cut the proteins into search blocks (`<database>.protein_cuts.npz`).
pre-gator-gc writes them when a build or `--update` finishes; for a database made before that, the first search writes
them (in the output folder if the database folder is read-only).

## HMM searches

Custom profiles are searched with pyhmmer on all `-t` cores, straight from the database: each of `-t` worker processes
reads, parses and searches its own blocks of proteins (one profile or hundreds alike). Hits are cached per profile,
E-value and database in `<database>/hmm_cache` (`<output>/hmm_cache` if the database folder is read-only): a later run
searches only profiles it has not searched before. The files are binary (`hmmprofile_<key>.npz`); text files of
earlier versions (`hmmprofile_<key>.tsv`) are no longer read (their profiles are searched once more) and can be deleted.
Files hold distinct proteins only (identical CDS are added when read); those of earlier 2.0 builds are searched again.
`-he` (custom HMMs) and `-e` (NRPS/PKS) filter on the domain E-value of the whole search, so the hits are the same for
any thread count. An E-value threshold is relative to the size of the database: the same `-he` is far stricter against
millions of genomes than against a few thousand. `-hc ga` (or `tc`, `nc`) instead filters each profile by the curated
bit score in the profile itself, as Pfam and InterPro do, which does not move with the database; profiles without that
cutoff fall back to `-he` and are named in a warning. antiSMASH's bundled profiles always keep their own cutoffs.
Changing `-he` or `-hc` changes which hits exist, so such a run cannot be resumed in the same output folder.
