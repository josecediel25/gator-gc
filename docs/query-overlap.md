# Query overlap check

## Query overlap check (`-qo warn|error|off`)

Before the long genome search, `gator-gc` checks whether your queries are likely to hit the **same genes**:

| kind | how it is detected |
|---|---|
| `protein-protein` | DIAMOND of the query proteins against themselves, using your `-qc` / `-idt` |
| `hmm-protein` | a custom HMM (a profile given in `-rq`/`-op`, or in `-q` in rule mode) matches one of your query proteins (same `-he` as the real search) |
| `same modular class` / `modular subset` | NRPS/PKS queries match every gene with the same module domains, so same-class queries hit identical gene sets by construction (hybrid vs NRPS/PKS: subset) |

HMM-vs-HMM overlap is not checked (no sequences to compare).

**Why it matters.** In a pure-AND window rule every required feature must be found on its own gene. Two overlapping required
queries are served by one shared gene, so windows that carry only that gene are rejected silently. The warning says this when
a pair is required/required.

**What you get.** A console/log warning listing the pairs (worst first: required/required), `query_overlaps.tsv` with every
pair (kind, roles, identity, coverage both ways, bit score, note), and a section in `run_parameters.txt`.
`-qo error` stops before the genome search; `-qo off` skips the check. With `-us` the check still applies `-qc/-idt`, so it
may under-report relative to the more sensitive genome search (the log says so).
What to do about a pair: keep one query, make one optional (`-op`), or join them with OR in `-rule`.

