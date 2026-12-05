# HMM searches

## HMM search performance

Custom HMM profiles are searched with pyhmmer directly against the proteins stored in the `.gatordb` (no temporary
FASTA, no extra counting pass: Z comes from the database). Work is split into blocks of ~16 M residues (a range of protein ids each) spread over
`-t` threads, so all cores are used even with a single profile, and memory stays at about `-t` blocks. Every thread reads its own
block straight from the database (SQLite builds the FASTA text, pyhmmer parses it in C): there is no single reader feeding the threads. Hits are cached
per HMM file, E-value and database.

## Reproducible HMM E-values

`-he` (gator-gc) and `-e` (the NRPS/PKS step of pre-gator-gc) filter on pyhmmer's *conditional domain E-value*:
domain p-value x domZ, where domZ is the number of sequences reported by the whole search. Because the search is split
into blocks run on several threads, each block only sees its own count. The code therefore collects every block's
reported-sequence count and domain p-values and applies the threshold once, with the global domZ. The hit list is
identical for any thread count or block size (covered by a test that re-partitions the same data). The full-sequence
E-value uses the total protein count as Z in every block. Cached hit files from earlier versions are not reused
(cache format v3).

