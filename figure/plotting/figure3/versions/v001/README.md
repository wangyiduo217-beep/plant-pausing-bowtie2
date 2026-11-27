# Figure 3 v001 — preserved published baseline

This is the historical **7-motif, 22-JASPAR-pair** catalogue (same-sign candidate
pool >100; motif support >=30). It is distinct from the current support-60
catalogue of 111 motifs and 494 pairs.

Original files retain their published bytes. The former README is preserved as
`historical_source_README.md`; its original relative links describe the original
checkout and are not the active navigation for this relocated snapshot.

- [Original published directory](https://github.com/wangyiduo217-beep/plant-pausing-bowtie2/tree/64ede5ef308b2cc364d1c99a674e7b636052f4ad/figure/plotting/figure3)
- [Current Figure 3 overview](../../../../README.md)

For the complete historical commands and original directory layout, use a
separate checkout of the fixed baseline (no current files need to be replaced):

```sh
git worktree add --detach ../figure3-v001-checkout 64ede5ef308b2cc364d1c99a674e7b636052f4ad
cd ../figure3-v001-checkout
python figure/plotting/reproduce_all.py --figures figure3 --font-dir /path/to/licensed/Arial
```

This historical command reproduces v001 only. The current batch entry reproduces
the support-60 Figure 3. Neither command runs models, attribution, clustering or
database discovery. Licensed Arial fonts are supplied by the user.
