# Specifying queries and window rules

How to tell GATOR-GC what to look for. Two modes exist: *simple* (`-rq` / `-op`) and *rule* (`-q` + `-rule`, optional `-ro`).

## The rule language

`-rule` is a Boolean expression over query names, in the style of antiSMASH rules:

```bash
gator-gc -q pfam_subset.hmm queries.faa extras.hmm -d db/ -o out/ \
         -rule "PF00668 or (kr_query and not(PF00109))"
```

* **Names** are the first word of a protein FASTA header (`>pigC prodigiosin synthase` is `pigC`) and HMM NAME, accession
  (`PF00668.25`) or version-less accession (`PF00668`). Quote names with spaces or parentheses: `"my protein (1)"`.
* **Operators** `not`, `and`, `xor`, `or` and parentheses, any case; precedence `not > and > xor > or`. Rules may span lines.
  `a xor b xor c` is true when an odd number of them are present. **`a and b or c` means `(a and b) or c`**: write the
  parentheses when you mean something else.
* A term is **true** for a window when the window holds at least one hit for it. Hits of all rule terms are clustered
  (gap `-rd`) and every cluster is tested against the rule. `not x` rejects clusters where `x` lies within `-rd` of the other hits.
* **`cds( ... )` — same-gene scope** (as in antiSMASH). `cds(a and not b)` is true when **one single gene** has a hit for
  `a` and none for `b`; a plain `not b` would instead look at the whole window. Example, class I lanthipeptides: a LanB
  plus a LanC that is not a kinase-fused LanKC/LanL, and no YcaO (thiopeptides):

  ```
  (Lant_dehydr_N or Lant_dehydr_C) and cds(LANC_like and not Pkinase) and not YcaO
  ```

  Inside `cds()` every operator works; `cds()` cannot be nested. Every name used must come from the query files given to `-q` (proteins or HMM profiles) so each
  gene's hits are known. A query called `cds` remains a plain name unless a `(` follows it.
* The rule is printed back normalized (lowercase operators, `not(...)`, minimal parentheses) in the log and in
  `run_parameters.txt`; a printed rule parses to the same rule.
* **No `-rule`** (simple mode): every `-rq` query must be present (AND), including the "one gene per required query" check,
  which applies only to pure-AND rules.
* A name that matches nothing is an error with spelling suggestions.

**Required plus optional:** to find windows that contain A and B and also report C when it is there, use
`-rule "A and B" -ro C`. C is searched and scored but never defines a window.

Check a rule before a long run with `-n/--dry-run`: it resolves the queries, the rule and every role, runs the overlap check,
writes `run_parameters.txt` and stops before the genome search.

## How windows are found quickly: the genome prefilter

To find windows, each hit must first be placed on its contig, with one database lookup per hit. A common domain can
have tens of millions of hits. For example, PF04055 (radical SAM) had 27.5 million hits in 1.9 million genomes, and
locating 36 million hits took 1.2 h. Most of those hits can never be in a window when the rule also needs something
rare.

So before locating anything, `gator-gc` finds each hit's genome from its protein id alone. Proteins are numbered
genome by genome, so each genome's block of protein ids is enough. Finding those blocks takes two index scans: about
2 minutes on a 254-million-protein database (measured: 9.8 s per 20 million proteins), 13 minutes on 7.6 billion. The
blocks depend only on the database, so the first run saves them next to it (`<database>.genome_ranges.npz`, about
50 MB for 1.9 million genomes) and later runs, `--resume` included, read them in a second. The file is recomputed
when the database changes (`--update`); if the database folder is not writable, every run does the scan. It then checks every genome against a relaxed form of the rule: `not(...)` is dropped,
`xor` counts as `or`, and `cds(...)` is checked across the whole genome. A genome that fails the relaxed rule cannot
contain a window, so its hits are skipped. For `(PF04055 or p450) and (Lant_dehydr_N or Lant_dehydr_C) and
cds(LANC_like and not Pkinase) and ...`, only genomes with a Lant_dehydr hit, a LANC_like hit and PF04055 or p450 are
looked at.

The windows are the same: the full rule still decides every window. The log reports `Genome prefilter: N of M genomes
with hits could hold a window` (with the time for the id blocks and for the rule), then `Hits of 'req' queries to locate: X of Y`. Nothing is skipped when every genome
with hits could qualify (a single required query, an `or` of everything, ...). Then the run says so and costs only
the scan.

Two checks guard against unusual databases:

* before the filter is used, the protein ids must form one block per genome;
* after the lookup, every located hit must be in the genome its id gave.

If either check fails, every hit is located, as before, and the log says why.

## Specifying queries: two modes

Query files may be **protein FASTA** or **HMM files** (detected from the content, mixable). A file can hold any
number of sequences or profiles; each one is a feature.

**Simple mode (no rule)** - `-rq` required, `-op` optional. A window must contain all `-rq` features (AND);
`-op` features are shown and scored but never define windows.

```bash
gator-gc -rq pigC.faa pigG.faa pf_pigs.hmm -op extras.faa -d DB -o out
```

**Rule mode** - all files under `-q`, the logic in `-rule` (antiSMASH style). Only the proteins and HMM
profiles named in the rule are used (all required); every other query in the files is ignored - not searched,
not scored - so a `-q` file can be a big library (e.g. Pfam). Use `-rq/-op` if you want optional (scoring-only)
queries. A name in the rule that matches nothing is an error with spelling suggestions.

**Optional queries in rule mode: `-ro`.** List names (as in the rule: header first word, HMM name or accession), separated
by spaces or commas, that should be searched and scored but never define windows:

```bash
gator-gc -q all.faa pf.hmm -rule "a and (b or c)" -ro d e -d DB -o out     # or  -ro d,e
```

`d` and `e` count in the GFS and are drawn as optional (orange); everything named neither in `-rule` nor in `-ro` is
ignored. A name in both is an error. The saved `--resume` search (below) covers `-ro` names like rule names.

```bash
gator-gc -q queries.faa pf.hmm \
    -rule "GTP_cyclohydroI and PTPS and (QueE or QueC) and not(dpdA1 or bTGT)" -d DB -o out
```

* `-q` cannot be combined with `-rq`/`-op`, and `-rule` requires `-q` (clear error otherwise).
* In `-rule`, the first word of a FASTA header is an alias (`pigC` for `>pigC prodigiosin synthase`); outputs keep
  the full header (spaces become `_`). Ambiguous first words are not aliased.
* `-n/--dry-run`: loads queries, resolves the rule and roles, runs the overlap check, writes `gator_gc.log` and
  `run_parameters.txt` (roles table), then stops before the genome search.

## Big HMM libraries with a rule (e.g. all of Pfam)

`gator-gc -q Pfam-A.hmm query.faa -rule "PF00501 and (pigC or PF00550)" ...` reads the 25,000 profiles of the file but
keeps only the ones the rule names (by name, accession such as `PF00501.28`, or accession without version). Only those are
searched, shown in the roles table and used for windows, scoring and figures. Hit caches are keyed by the profiles
searched, so a different rule never reuses another rule's cache. Without `-rule`, every profile of an HMM file given to
`-rq`/`-op` is used, as always.

