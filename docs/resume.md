# Resuming, re-running and reading the log

## Resuming a stopped run (`gator-gc --resume`)

Add `--resume` to a long run. After the genome DIAMOND search, the HMM search, window building and
deduplication, the state is saved to `<output>/checkpoint/`. If the run stops for any reason, repeat the
SAME command (same `-o`) and it continues after the last finished stage.

- Checkpoints are used only if the parameters that affect results, the contents of the query/HMM files and the
  database are unchanged; otherwise the run starts over (and says so). Figure options (`-nc`, `--max-neighbors`,
  ...) and `-t` may change freely between attempts.
- `<output>/tmp` is kept while a `--resume` run is unfinished and removed when it succeeds.
- **Change the rule or the windows without searching again.** A successful `--resume` run keeps the saved search
  (genome DIAMOND + HMM) in `<output>/checkpoint/`. Repeat the command in the same `-o` with `--resume` but a different
  `-rule` (any logic, naming the same queries **or fewer**), `-rd`, `-we`, `--dedup-*`, `-cp` or figure options: the
  searches are reused, the previous windows/scores/figures are deleted, and everything after the search is recomputed.
  So run once with a broad rule (`-rule "A or B or C or D"`) and then try smaller rules on the saved search; the
  queries the new rule does not name are dropped from the saved hits. If the new rule names a query the saved search
  never ran, gator-gc says so and searches again (replacing the saved search). Different query files, thresholds
  (`-id`, `-qc`, `-he`, ...) or database cannot reuse the search: use a new `-o`.
- **Everything needed for a tweak is kept.** A successful `--resume` run keeps the saved search, the built windows (their
  checkpoint and the windows' protein FASTA in `<output>/tmp`) and the deduplication result, and logs how much space
  that takes. Re-run the command with `--resume` and only what the change affects is redone: a figure option
  (`-nc`, `--max-neighbors`, ...) redoes only scores and figures; a `--dedup-*` or `-cp` change redoes
  deduplication, scores and figures; `-rule` (same or fewer names), `-rd`, `-we` or `--no-genbanks` rebuilds the windows
  from the saved search. The outputs of the redone stages are deleted first, so old and new never mix. Without
  `--resume` nothing is kept. To free the space, delete `<output>/checkpoint` and `<output>/tmp`.
- Granularity is the stage: a stop in the middle of the DIAMOND search or of the deduplication repeats that stage.

## Repeating a finished run

`--resume` on a run that already finished with exactly the same options (figure options included) prints
`Nothing to do: this run already finished …` and leaves the saved results and checkpoints alone. Change an option and only what
depends on it is recomputed; `--force` redoes the score tables and figures even when nothing changed.

## How a run ended (log file)

`gator_gc.log` / `pre_gator_gc.log` always end with the reason: `Execution time` (success), a one-line error, *interrupted by
the user (Ctrl-C)*, *terminated by signal SIGTERM/SIGHUP*, *ran out of memory*, or *stopped by an unexpected <Error>* with the
full traceback. A crash inside a C library (segfault) leaves a faulthandler traceback in the same file. `SIGKILL` (the Linux
out-of-memory killer) cannot be caught by any program: the log just stops, and the next `--resume` run warns that the previous
run left no closing message (check `dmesg | grep -i killed`). With `--resume`, progress bars start from the work already done
(e.g. `Indexing genomes 100000/1935448`); the ETA uses only the speed of the current session.

## DIAMOND progress bar

The genome-database search shows one bar for the whole DIAMOND call (all query proteins together; with delta shards, one combined bar),
built from DIAMOND's own `Processing query block Q, reference block r/R, shape s/S, index chunk c/C` lines
(steps = R x S x C per query block). Steps differ in duration, so the ETA is rough. If DIAMOND's output does not match, there is
simply no bar. DIAMOND's output is not printed or logged; only its last lines appear, inside the error message, if it fails.

