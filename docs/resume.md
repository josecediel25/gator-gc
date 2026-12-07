# Resuming, re-running and reading the log

## Resuming a stopped run (`gator-gc --resume`)

Add `--resume` to a long run. After the genome DIAMOND search, the HMM search, window building and
deduplication, the state is saved to `<output>/checkpoint/`. If the run stops for any reason, repeat the
SAME command (same `-o`) and it continues after the last finished stage.

- Checkpoints are used only if the parameters that affect results, the contents of the query/HMM files and the
  database are unchanged (what changed decides which stages are redone, see below); a directory whose run used other
  query files, thresholds or database is refused, with the reason.
- **Updating gator-gc between attempts** makes a run's checkpoints unusable, because they hold the old version's
  internal data: the run is refused with a message that says so, and starts again in a new `-o` (or after deleting the
  old one). Updates that only change how figures, pages and reports are drawn (`output/plotting.py`,
  `heatmap_html.py`, `network_html.py`, `network_files.py`, `report.py`) don't count: the run resumes, and
  `--resume --force` redraws the figures with the new code. Figure options (`-nc`, `--max-neighbors`,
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
  deduplication, scores and figures; `-rule` (same or fewer names), `-rd` or `-we` rebuilds the windows
  from the saved search. The outputs of the redone stages are deleted first, so old and new never mix. Without
  `--resume` nothing is kept. To free the space, delete `<output>/checkpoint` and `<output>/tmp`.
- **Changing `--dedup-cutoff`, `--scoring`, `--diamond-cluster-above`, `--network-neighbors` or `--gfs-floor`** with `--resume`
  redoes the deduplication and everything after it; the searches and windows are reused.
- **`--stop-after windows`** finishes after building the windows (hits, `windows.tsv`, and `-wgbff all` if asked). The
  same command with `--resume` and without `--stop-after` later continues from the saved windows.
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

## Following a long run from the log

Every progress bar is mirrored in the log file, so a run in `screen`/`tmux` (or one you are not watching) can be followed from
any other session with `tail -f <output>/gator_gc.log` (or `pre_gator_gc.log`). For each bar the log gets a line when it starts,
one at every 10% and at least every 5 minutes (counts, percentage, elapsed time, ETA), and one when it completes:

```
NRPS/PKS domain search: started, 7587958836 proteins to do
NRPS/PKS domain search: 3082313536/7587958836 proteins (40.6%), 9.44 h elapsed, ETA 13.80 h
NRPS/PKS domain search: complete, 7587958836/7587958836 proteins in 23.2 h
```

Every stage also logs `Starting: ...` / `Finished: ... in <time>` (`gator-gc` numbers them, e.g. `[4/10]`), and the quiet steps of a
database build are announced too (`Indexing complete: ...`, DIAMOND makedb, creating the indexes). On a terminal the bar lines go to
the log file only, so the screen is not cluttered; when the output is redirected to a file or a scheduler there is no bar and the
same lines appear on the console as well.

The NRPS/PKS search of a `pre-gator-gc --resume` build, which can run for many hours on a large collection, saves its progress in
the `.gatordb` every 5 minutes and when it is interrupted (Ctrl-C, `kill`, a crash that Python can still report). A resume continues
after the last finished block instead of starting that stage again, and gives the same hits as an uninterrupted search (the saved state
includes the per-profile counts the E-value rule needs). Progress saved for other settings (a different `-e`, HMM library or number
of proteins) is discarded and the search starts again; a power loss or `kill -9` costs at most the last 5 minutes. The raw hits wait
in the database, not in memory.

A `--resume` build saves its running totals (proteins, residues) in the same transaction as every batch of genomes, so resuming
never needs to count the database again. Builds interrupted by a version without this record are counted once (the log says so)
and the totals are saved from then on.

## DIAMOND progress bar

The genome-database search shows one bar for the whole DIAMOND call (all query proteins together; with delta shards, one combined bar),
built from DIAMOND's own `Processing query block Q, reference block r/R, shape s/S, index chunk c/C` lines
(steps = R x S x C per query block). Steps differ in duration, so the ETA is rough. If DIAMOND's output does not match, there is
simply no bar. DIAMOND's output is not printed or logged; only its last lines appear, inside the error message, if it fails.

