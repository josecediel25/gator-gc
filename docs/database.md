# The genome database (`pre-gator-gc`)

`pre-gator-gc` indexes GenBank files (plain, `.gz` or `.xz`) once into two files: `<name>.dmnd` (DIAMOND) and
`<name>.gatordb` (SQLite: genomes, contigs, CDS with their translations, NRPS/PKS proteins). `gator-gc` reads only
these; genome files are read again only to write window GenBank files.

```bash
pre-gator-gc -g genomes/ -o my_database -t 16
```

- Spliced (`join`) CDS with a `/translation` are included; `--skip-compound` leaves them out.
- Genomes that cannot be read are skipped and listed in `skipped_genomes.tsv`.
- A genome file that changed since indexing is rejected with a "rebuild the database" error.

## Identical proteins are searched once

Genome collections repeat the same proteins (strains of one species, re-sequenced genomes, reference sets). While
indexing, identical proteins are grouped; only one copy of each goes into the NRPS/PKS search, the custom HMM
searches and the DIAMOND database, and its hits are given to every copy. The results are the same as searching every
protein: E-values are computed for the whole collection (pyhmmer Z and DIAMOND `--dbsize`).

| | 1,000 Actinobacteria genomes | AllTheBacteria + MIBiG 4 |
|---|---|---|
| Proteins | 3.6 million | 7.6 billion |
| Copies, not searched | 36% | 96.7% |
| `.dmnd` | 1,234 → 791 MB | 81.7 GB |

The share of copies grows with the collection. `--no-protein-dedup` searches every protein.

## Example: AllTheBacteria + MIBiG 4 (1.9 million genomes)

`pre-gator-gc -g <AllTheBacteria folder> <MIBiG 4 folder> -o allbac_mibig4_db_dedup -b 10000 --resume`, 88 threads:

| Stage | Time |
|---|---|
| Index 1,935,448 genomes (7.6 billion proteins) | 12.5 h |
| Group identical proteins | 3.8 h |
| NRPS/PKS search of 254 million distinct proteins (with `diamond makedb` alongside) | 3.3 h |
| Final indexes | 2.7 h |
| **Total** | **22.3 h** (`.gatordb` 2.8 TB) |

Used for the [integrase example](scaling.md#example-an-integrase-across-19-million-genomes).

## Adding genomes (`--update`)

```bash
pre-gator-gc -g new_genomes/ -o my_database --update
pre-gator-gc -o my_database --merge-shards        # now and then
```

New genomes are added to the `.gatordb` and their proteins go into a small extra DIAMOND database; genomes already
present are skipped. The update is all-or-nothing. `gator-gc` searches every part and E-values stay those of one
database. After about 5 updates, `--merge-shards` folds them back into one `.dmnd`.

## Resuming a build (`--resume`)

With `--resume`, every `-b` genomes (default 1000) are committed; after a stop, the same command continues where it
stopped, including inside the NRPS/PKS search. Without `--resume`, an unfinished build is not overwritten.
