# 0001. Keep research evidence in a companion repository

**Accepted.** The default checkout must build and run its core tests without
a research archive. The previous results tree alone used 633.53 MiB of file
content and included scripts, fixtures and logs interleaved with reports.

Keep implementation, small regression inputs, reusable drivers and reviewed
summaries in SolidGrad. Store raw data and experiment-specific sources in
[solidgrad-benchmarks](https://github.com/lassiiter/solidgrad-benchmarks).
Pin the archive commit. Validate hashes before using a dataset. See the
[replay procedure](../../validation/README.md).

Deleting old runs would have lost evidence and invalidated historical commands.
We preserved the original Git history and copied the research tree with
its relative paths. Historical links to source outside the snapshot use the
original kernel revision. Full clones still include the historical objects.
Use a shallow clone for an ordinary fresh checkout.

A benchmark change should document its inputs and update the evidence pin
only after a fresh checkout passes verification. Recheck the previous cohort
when comparing revisions. Keep future archive releases immutable.
