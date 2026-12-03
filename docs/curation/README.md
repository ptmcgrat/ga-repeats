# Manual curation of the library

Changes made by hand go through a table, never by editing a library file.

1. `curation_draft.py` turns a proposals file (here, `proposals_<date>.tsv`) into a draft table: one row per family,
   with the evidence (TEsorter's domains with their positions, the segment map's stretches, earlier repair cuts) and the
   proposed action, with cut coordinates worked out on the version to be curated.
2. The reviewer fills in `decision` (accept or reject), `decided_by` and `date` on every row, and may change
   `action` (relabel, cut, drop, leave), `new_label` or `cut` first. A row left at `review` cannot be accepted.
3. `apply_curation.py` applies the accepted rows to make a new version, and keeps the table and a record in it.

Proposals so far:
- `proposals_2026-12-03.tsv`: the 15 families on which TEsorter disagrees with our label in `RI_v26`, and the two
  families that take the AFC-SINE upstream of *fhl2b* (proposed by the assistant; for the student's decision).
