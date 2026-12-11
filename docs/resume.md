# Resuming and re-running

## `--resume`

With `--resume`, the state is saved after the search, the HMM search, window building and deduplication
(`<output>/checkpoint/`). If the run stops, repeat the same command: it continues after the last finished stage.

A finished `--resume` run keeps its saved state, so the same command with a changed option redoes only what that
option affects:

| Changed | Redone |
|---|---|
| `-nc`, `--max-neighbors`, `--max-heatmap`, `-wgbff`, network options (`--network-cutoffs`, `--network-linkage`, ...), or `--force` | scores and figures |
| `--dedup-*`, `--scoring`, `--diamond-cluster-above`, `--gfs-baseline`, `-cp`, `-nn`, `--score-tables`, `--network-neighbors`, `--gfs-floor` | deduplication onwards |
| `-rule`, `-ro`, `-rd`, `-we` | windows onwards; the search is reused (searched again if the rule names queries it did not cover) |
| query files, search thresholds, database | refused: use a new `-o` |

So a broad first run (`-rule "A or B or C"`) lets you try narrower rules on the saved search. `--stop-after windows`
stops after the windows; the same command without it continues from there.

The outputs of redone stages are deleted first. To free the space, delete `<output>/checkpoint` and `<output>/tmp`.
After updating gator-gc, a saved run resumes only if the update changed figures and pages alone; otherwise it is
refused with that reason.

## Following a run

Every progress bar is mirrored in the log (`tail -f <output>/gator_gc.log`): a line at start, every 10% and every
5 minutes, with the ETA. The log always ends with why the run ended: success, an error, Ctrl-C, a signal or running
out of memory. If the system killed the run (out of memory), the log just stops and the next `--resume` says so.
