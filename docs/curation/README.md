# Manual curation of the library

Changes made by hand go through a table, never by editing a library file.

1. `curation_draft.py` turns a proposals file (here, `proposals_<date>.tsv`; cut coordinates either in the segment
   map's version, column `cut_in_base`, translated past every later cut, or already in the curated version's, column
   `cut`) into a draft table: one row per family,
   with the evidence (TEsorter's domains with their positions, the segment map's stretches, earlier repair cuts) and the
   proposed action, with cut coordinates worked out on the version to be curated.
2. The reviewer fills in `decision` (accept or reject), `decided_by` and `date` on every row, and may change
   `action` (relabel, cut, drop, leave), `new_label` or `cut` first. A row left at `review` cannot be accepted. A cut
   row that also gives a new label relabels what is left after the cut.
3. `apply_curation.py` applies the accepted rows to make a new version, and keeps the table and a record in it.

Proposals so far:
- `proposals_2026-12-03.tsv`: the 15 families on which TEsorter disagrees with our label in `RI_v26`, and the two
  families that take the AFC-SINE upstream of *fhl2b* (proposed by the assistant; for the student's decision).
- `proposals_2026-12-04.tsv`: round 2 on `RI_v28`: the 45 families whose label the full Repbase contradicts by the
  80-80-80 rule, relabelled; and a cut for each copy of the AFC-SINE (at least 200 bp) found in 29 families with the
  9 insertions of Santos et al. 2014, the six long families labelled SINE relabelled Unknown after the cut (proposed by
  the assistant; for the student's decision). Twelve families sharing under 200 bp with the AFC-SINE are not cut: AC
  ltr-1 645, AC rnd-5 777, CV ltr-1 445, CV rnd-5 9439, DT rnd-1 156, DT rnd-5 2899, RC ltr-1 688 (the L2-like tail
  at the end of an L2 family), RC rnd-5 6933, RC rnd-5 8686, YH ltr-1 726, YH rnd-5 15696 (at the end of a family
  whose best Repbase match is a LINE), YH rnd-5 2879 (the ~190 bp DNA33 shares with the AFC-SINE).
