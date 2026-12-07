# The genome database (pre-gator-gc)

`pre-gator-gc` indexes your genomes once; `gator-gc` then reads everything from that index.

## Genome index: parse the GenBank files once (`.gatordb`)

`pre-gator-gc` now writes two files into `-o`: `<name>.dmnd` (DIAMOND) and **`<name>.gatordb`** (SQLite). The index stores

| table | content | used by gator-gc for |
|---|---|---|
| `contig` | length + byte offset/length of each record in its GenBank file | parsing *one* record to write a window `.gbff` |
| `cds` | start, end, strand, locus, product, translation; indexed on (contig, start) | building a window with a single range query, no GenBank parsing |
| `modular` | proteins that are full NRPS and/or PKS | replaces the huge `.domtblout` text file |
| `genome`, `meta` | file path/size, build settings | locating files, sanity checks |

Consequences
* `gator-gc` no longer needs `-g` (paths are in the index; pass `-g` only if files moved).
* By default `gator-gc` writes no window `.gbff` files, so **no genome file is read at all**; `-wgbff unique|all`, or
  `gator-gc-genbanks` after the run, reads only the contigs of the windows written.
* Window `.gbff` output parses one contig record (seek + read), once per contig, not whole genomes.
* No intermediate protein FASTA is written: the proteins are streamed from the `.gatordb` into the NRPS/PKS search and
  piped into `diamond makedb` (it reads stdin when `--in` is omitted), so the sequences never take a third copy on disk
  (`.faa` + `.dmnd` + `.gatordb`). `--keep-faa` writes the FASTA and keeps it; if the pipe fails the FASTA is written
  temporarily as a fallback.
* pre-gator-gc no longer renames your GenBank files; `--` is replaced by `_` only in the genome *id*.
* A GenBank file whose size changed since indexing, or whose record at the stored offset is not the expected contig, is rejected
  with a "rebuild the database" error instead of producing wrong windows.
* Genomes that fail to parse are skipped with an ERROR and listed at the end (before: logged and silently partial).
* Old databases (`.domtblout`) are detected and you get a "rebuild with the current pre-gator-gc" message.

Behaviour change to be aware of: spliced (`join`) CDS that carry a `/translation` are now included in the protein database
(old pre-gator-gc dropped them, while old gator-gc windows did show them). Eukaryotic users will see more genes. Use
`pre-gator-gc --skip-compound` for the old behaviour.

Disk: the `cds` table stores translations, so the `.gatordb` is roughly the size of the protein FASTA plus coordinates; the deleted
FASTA offsets most of that.


## Compact protein ids + trimmed DIAMOND output (speed/memory/disk)

**Integer headers.** Every CDS gets an integer id when `pre-gator-gc` indexes it; that id is the primary key of
the `.gatordb` `cds` table AND the protein name in the FASTA/`.dmnd` (`>123456`). Locus tag, genome, contig and coordinates
are looked up in the index only for the (few) proteins that actually hit. All-vs-all window headers are `>window|cds_id`
(`>12|123456789`).

| | before | after |
|---|---|---|
| database header (typical NCBI names) | ~81 bytes | ~10 bytes |
| all-vs-all window header | ~104 bytes | ~13 bytes |
| header text per 100 M proteins | ~8 GB | ~1 GB |

Python-side, hit sets hold ints (~28 bytes) instead of 100-char strings (~150 bytes), so hit memory drops several-fold.
Outputs (`gator_hits.tsv`, window names, locus names in tables and figures) are unchanged: names are rebuilt from the index.

**DIAMOND writes only what is read.** Query search: `qseqid sseqid pident qcovhsp evalue bitscore` (the hit
statistics). All-vs-all: `qseqid sseqid qstart qend sstart send bitscore pident` (the figures' links). Not the 12 default
columns: smaller files, faster to write and parse.

**Stage timers.** Every stage logs its time, and a summary table is printed at the end of both tools.

## Identical proteins are searched once

**Why it matters.** Public genome collections are highly redundant: one species can have thousands of sequenced strains,
clinical and environmental isolates are re-sequenced, and reference sets (MIBiG, RefSeq/GenBank pairs) repeat genomes. Every
copy of a protein used to be searched again, by the NRPS/PKS screen, by every `gator-gc` DIAMOND search and by every custom
HMM search, and stored again in the DIAMOND database. Grouping identical proteins once, while indexing, removes that repeated
work for the life of the database, without changing a single result:

| 1,000 Actinobacteria genomes, 3.6 M proteins | every protein | identical proteins grouped |
|---|---|---|
| proteins searched | 3,615,341 | 2,314,691 (36% were copies) |
| NRPS/PKS search | 78 s | 48-52 s |
| DIAMOND database (`.dmnd`) | 1,234 MB | 791 MB |
| `gator-gc` DIAMOND search | 2.3 s | 1.6 s |
| NRPS/PKS proteins, `gator_hits.tsv`, windows, focal scores | - | identical |
| cost: grouping after indexing | - | ~4-5 s |

The share of copies usually grows with the collection (more genomes of the same species), so the saving grows too.

**How.** While indexing, every protein
gets a 128-bit fingerprint of its sequence; after indexing, proteins with the same fingerprint are grouped and the first one
(smallest id) represents the group. Only representatives go into the NRPS/PKS search, the custom HMM searches and the DIAMOND
database; their hits are then copied to every protein of the group (with the same statistics).

The results are the same as searching every protein:

* pyhmmer and DIAMOND score a sequence the same way whatever else is in the database.
* E-values keep the size of the whole collection: Z = every protein for pyhmmer, `--dbsize` = every residue for DIAMOND.
* pyhmmer's domain E-values depend on how many sequences were reported; a reported representative counts once per copy.
* A DIAMOND `-k` limit is applied after the hits are copied, so it keeps the best hits per query as before (only ties between
  identical proteins can be chosen differently).

Measured on 1,000 genomes (3.6 M proteins, 36% copies): identical pyhmmer and DIAMOND hits, 1.8x less HMM search work, a 36%
smaller `.dmnd`, `makedb` 1.8x and `blastp` 1.3x faster.

How the grouping scales: while indexing, each fingerprint (with the protein id and length, 28 bytes) is appended to one of
1,024 files in `<name>.fingerprints/`, chosen by its first bits, so identical sequences always share a file. After indexing,
every file is sorted in memory (`-t` processes; at 7 billion proteins each file holds ~7 M records, ~200 MB) and the copies
are loaded into the database in id order; the folder is then deleted. Plan for about 30 bytes per protein of temporary disk
in the output folder (~200 GB at 7 billion proteins). With `--resume` the file sizes are saved at every commit, and a
resumed build cuts the files back to them, so they always match the committed proteins. `tools/bench_grouping.py` times the
grouping at any size with synthetic proteins.

The groups are stored inside the `.gatordb` (an SQLite file; no extra files are written), in two tables: `dup` (each copy ->
its representative) and `rep_copies` (each representative -> the size of its group). To look at them:
`sqlite3 my_database/my_database.gatordb "SELECT COUNT(*) FROM dup"`. `pre-gator-gc --no-protein-dedup`
builds a database without them (every protein is searched); databases built before this feature work as before. An
`--update` groups its new proteins among themselves (not with the proteins already in the database).

## Example: AllTheBacteria + MIBiG 4 (1.9 million genomes)

One build from scratch with default settings on 88 threads:
`pre-gator-gc -g <AllTheBacteria GenBank folder> <MIBiG 4 GenBank folder> -o allbac_mibig4_db_dedup -b 10000 --resume`.

| | |
|---|---|
| Genome files | 1,935,448 indexed, 0 skipped |
| Proteins (CDS with a translation) | 7,587,958,836 (2.29 × 10¹² residues) |
| Identical copies, not searched | 7,333,872,878 (96.7%) |
| Distinct proteins searched and in the DIAMOND database | 254,085,958 (30x fewer) |
| NRPS/PKS proteins | 5,342,067 |
| `.dmnd` / `.gatordb` | 81.7 GB / 2.8 TB |

| Stage | Time |
|---|---|
| Index the genomes | 12.54 h |
| Group identical proteins | 3.75 h |
| NRPS/PKS search (254 M proteins), with `diamond makedb` alongside (3.11 h) | 3.30 h |
| Final indexes and statistics | 2.74 h |
| **Total** | **22.3 h** |

Indexing is limited by the single SQLite writer about as much as by parsing (the build's DEBUG line: 20,805 s waiting
for parsers, 22,716 s storing, 1,550 s committing). This database is the one behind the
[integrase example](scaling.md#example-an-integrase-across-19-million-genomes).

## Order of a build

Index the genomes (parsers on all threads, one SQLite writer) → group identical proteins → NRPS/PKS search (all threads)
**and, at the same time, `diamond makedb`** (it only reads the committed proteins) → final indexes. If the search fails or is
stopped, the background `makedb` is stopped and its partial file removed; if `makedb` fails, the build fails after the
search. With `--resume`, a finished `.dmnd` is kept. `--update` runs the two one after the other (its new proteins are not
committed yet, so only the main connection can read them). `tools/bench_index.py` measures the single writer.

Genome files that cannot be read are skipped. The first 20 are logged with their error. All of them are listed, with
path and error, in `<output>/skipped_genomes.tsv`, and the end of the build gives the count.

## Compressed genomes (`.gz`, `.xz`), read on the fly


## Adding genomes without rebuilding (`pre-gator-gc --update`)

```bash
pre-gator-gc -g new_genomes/ -o existing_db --update      # existing_db/ = a previous pre-gator-gc output
pre-gator-gc -o existing_db --merge-shards                # now and then: fold the deltas back into one .dmnd
```

- New genomes are appended to the `.gatordb` (their protein ids continue the old ones) and their proteins go into
  a small **delta DIAMOND database** `<name>.deltaNNN.dmnd`. The big main `.dmnd` is not touched or rebuilt.
- The `.gatordb` is extended in ONE transaction that is committed only after the delta database was built: if the
  update fails or is interrupted, the database is exactly as it was (and the partial delta file is removed).
- Genomes whose id is already in the database are skipped, so the same folder can be passed again safely.
- `gator-gc` finds the shards from the `.gatordb` and runs DIAMOND once per database, then merges the tables.
  Every run uses `--dbsize` (total residues over all shards) so E-values match those of a single database.
  Databases built before this feature don't record the total; then E-values of delta hits are computed per shard
  (identity/coverage thresholds are unaffected) and a log line says so.
- HMM searches stream the proteins from the `.gatordb`, so they cover appended genomes automatically; their hit cache
  is invalidated by the update.
- Each delta shard adds one DIAMOND run per search; after ~5 shards `pre-gator-gc` suggests `--merge-shards`.
- The update writes `pre_gator_gc_update.log` and `pre_gator_gc_update_parameters.txt`; the original build's files are kept.
- With `-k` (max targets) the limit applies per shard.

## Resuming an interrupted build (`pre-gator-gc --resume`)

```bash
pre-gator-gc -g genomes/ -o mydb --resume      # first launch, and again after any crash with the identical command
```

- Every `-b` genomes (default 1000) are committed to `mydb.gatordb` with full durability (a normal build skips that for speed
  and cannot be continued). After a stop, the same command finds the unfinished database, skips the genomes already
  committed and indexes the rest.
- The protein FASTA is not written during indexing in this mode; it is streamed from the database afterwards.
  The NRPS/PKS step is remembered once finished, and the `.dmnd` is built under a temporary name and renamed only
  when complete, so a half-written `.dmnd` never looks finished.
- Without `--resume`, running into an unfinished build stops with a message instead of overwriting it.
- Genomes that failed to parse are not stored, so they are tried again on resume. Use the same `--skip-compound`
  setting as the interrupted run (it is checked).
- `--update` is already all-or-nothing and doesn't need it.
