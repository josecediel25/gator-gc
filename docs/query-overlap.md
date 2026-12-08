# Query overlap check (`-qo warn|error|off`)

Before the search, `gator-gc` checks whether two queries are likely to hit the **same genes**: query proteins against
each other (DIAMOND at `-qc`/`-idt`), custom HMMs against query proteins, and NRPS/PKS queries of the same class.

**Why it matters:** in an AND rule each required query must be found on its own gene. Two overlapping required queries
share one gene, so windows holding only that gene are silently rejected.

You get a warning listing the pairs (required/required first), `query_overlaps.tsv`, and a section in
`run_parameters.txt`. `-qo error` stops before the search; `-qo off` skips the check. To fix a pair: keep one query,
make one optional, or join them with `or` in `-rule`.
