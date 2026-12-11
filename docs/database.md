# The genome database (`pre-gator-gc`)

`pre-gator-gc` indexes GenBank files (`.gbff`, `.gbk`, `.gb`; plain, `.gz` or `.xz`) once into two files:
`<name>.dmnd` (DIAMOND) and `<name>.gatordb` (SQLite: genomes, contigs, CDS, each distinct protein sequence and
product name once, NRPS/PKS proteins). `gator-gc` reads only these; genome files are read again only to write window
GenBank files, and one that changed since indexing is rejected with a "rebuild the database" error.

```bash
pre-gator-gc -g genomes/ -o my_database -t 16
```

- Spliced (`join`) CDS with a `/translation` are included; `--skip-compound` leaves them out.
- Genomes that cannot be read are skipped and listed in `skipped_genomes.tsv`.
- An existing database is never overwritten.
- `pre_gator_gc.log` and `pre_gator_gc_parameters.txt` record the build (`pre_gator_gc_update.*` for `--update` and
  `--merge-shards`).

## Identical proteins are stored and searched once

Genome collections repeat the same proteins (strains of one species, re-sequenced genomes, reference sets). While
indexing, each sequence is stored once and every CDS points to it. Only one copy of each protein goes into the
NRPS/PKS search, the custom HMM searches and the DIAMOND database, and its hits are given to every copy. E-values are
computed for the whole collection (pyhmmer `Z` and DIAMOND `--dbsize`), so the results are those of searching every
protein.

| | 1,000 Actinobacteria genomes | AllTheBacteria + MIBiG 4 |
|---|---|---|
| Proteins | 3.6 million | 7.6 billion |
| Copies, not searched | 36% | 96.7% |
| `.dmnd` | 1,234 → 791 MB | 81.7 GB |

## Example: AllTheBacteria + MIBiG 4 (1.9 million genomes)

`pre-gator-gc -g <AllTheBacteria folder> <MIBiG 4 folder> -o allbac_mibig4_db -b 10000 --resume`, 88 threads:
1,935,448 genomes, 7.6 billion proteins, 254 million distinct. `.gatordb` 761 GB,
`.dmnd` 82 GB.

Used for the [integrase example](scaling.md#example-an-integrase-across-19-million-genomes).

## Adding genomes (`--update`)

```bash
pre-gator-gc -g new_genomes/ -o my_database --update
pre-gator-gc -o my_database --merge-shards        # after several updates
```

New genomes are added to the `.gatordb`; genomes already in it are skipped. Only sequences not already in the
database are stored, searched and put into a delta DIAMOND database (`<name>.deltaNNN.dmnd`), which is made only if
there are new sequences. The update is all-or-nothing. `gator-gc` searches the main and delta databases with the
E-values of one database, but each delta adds one DIAMOND run per search: from 5 deltas the log suggests
`--merge-shards`, which folds them into the main `.dmnd`.

## Resuming a build (`--resume`)

With `--resume`, every `-b` genomes (default 1000) are committed durably; after a stop, the same command continues
where it stopped, including inside the NRPS/PKS search. A build started without `--resume` cannot be continued: delete
it and start again.
