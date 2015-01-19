# Clustering

## cluster_smallmem and cluster_fast: what's the difference?

There is a small difference between them: `--cluster_fast` will sort your sequences by length with the longest sequences first. If two sequences are equally long, they will be sorted alphabetically on the sequence label (identifier in fasta header) as the second key. `--cluster_smallmem` will not sort them, but it will check that the sequences are in length-sorted order, unless you specify the `--usersort` option, in which case it will not check. This behaviour is similar to `usearch`, as we try to make `vsearch` behave like `usearch` in most cases. 

In short, `--cluster_fast` sorts the sequences by decreasing length, no matter what, while `--cluster_smallmem` expects the sequences to be sorted by decreasing length, or according to another criteria if `--usersort` is used.

The names "fast" and "smallmem" are a bit misleading as both commands are usually equally fast and memory hungry. Clustering results may be different if the sequences are processed in a different order, as it affects which sequences are used as centroids.