# Repeats (project 1): established findings

**Version 16, 2026-12-09** (B39: where the families were found; B40: the gene filter on the candidate library). Version 15, 2026-12-08: B38, the third curation; what remains of the AFC-SINE is a known limitation. Version 14, 2026-12-07: B36 corrected; B37, the AFC-SINE family added, and what remains. Version 13, 2026-12-04: B35, the curated library; B36, the AFC-SINE has no family of its own. Version 12, 2026-12-03: B34, the evidence for the labels. Version 11, 2026-12-03: B31 completed; B32, the fixed repair, judged by TEsorter; B33, the LTR-pipeline families with other labels; C6 updated. Version 10, 2026-12-02: B30, the disagreement with Ensembl explained; B31, the held-out AFC-SINE insertion fails; C6, the audit's problems. Version 9, 2026-12-02: B28, our repair against EDTA's nested-insertion cleanup; B29, LTR-pipeline families with other labels. Version 8, 2026-12-01: B27, what composites mislabel, measured by relabelling; C1 narrowed. Version 7, 2026-12-01: B25, the shuffled-chromosome control; B26, a first count of composite families. Version 6, 2026-11-30: B19–B24, the seven builds, their merge and benchmark, the published insertions explained; C1 narrowed, C5 resolved. Version 5, 2026-11-25: B15–B18 on Quah et al.'s assembly fAstCal1.2; C4 narrowed. Version 4, 2026-11-23: C4, Quah et al.'s figures are for another assembly. Version 3, 2026-11-19: B5 checked independently; B12–B14 added; C2 resolved as B12; C5 added. A record of what our data show, kept for framing a paper. It is updated whenever a result
becomes solid, and it is not the specification: decisions and open questions stay in `repeats_spec.md`.

**What counts as established:** measured on our data, with a stated method, from recorded inputs that the repository's
scripts can reproduce. Numbers are given as measured, with their caveats. Anything suspected but not yet tested goes in
the last section, not here.

**Common setting** unless stated otherwise:
- **Libraries:** RepeatModeler 2.0.9 with `-LTRStruct`, one per build assembly: `RI_v1` (MZ_MZ4f), `RI_v2` (MZ_NMetZ),
  `RI_v3` (YH_YH2f).
- **Merged library:** `RI_v5`, the three merged. `RI_v6` is `RI_v5` with gene-derived families tagged.
- **Masking:** RepeatMasker 4.2.6, `-engine rmblast -no_is`, from the Dfam TETools 2.01 image. "One label per base"
  means the highest-scoring annotation covering each base.
- **Genomes:** panel P1. DT_004f was never used to build a library and serves as the held-out genome.

---

## A. Building the library (question 1)

**A1. Libraries built from different assemblies mask about the same share of a genome, but not the same sequence.**
- **Share:** each single library masks every genome tested at 39.9–41.6%. On held-out DT_004f, the three give
  40.3–40.8%.
- **Different sequence:** each masks 2.1–2.8% of a genome that another library leaves unmasked.
- **Diminishing returns:** on DT_004f, one library masks 40.6% on average; adding a second gains 2.4 points, a third
  1.2 more, to 44.15% for all three together.

**A2. RepeatModeler models the same repeats differently from one run to the next, even within a species.**
- **Shared families:** two libraries of *M. zebra* (MZ_MZ4f, MZ_NMetZ) share only 36.2% of family groups at 80% identity;
  libraries from different lineages share 32.3%.
- **Robust to the threshold:** the within- versus between-lineage gap stays about 4 points from 80% to 95% identity.
- **Yet nearly everything has a counterpart:** 95–96% of families have a match in another library, 57–62% over at least
  80% of their length, at a median divergence of 2.2–2.9%.

**A3. Class labels disagree between libraries, most for LTR elements.**
- **Agreement:** 81.8% of bases masked by two libraries get the same class within a species, 79.2–80.3% between
  lineages.
- **Kinds of disagreement:** 54–59% are two different transposon classes, 33–37% Unknown against a class.
- **Concentration:** the top 50 family pairs carry 30–39% of the disagreement.

**A4. Merging at 80% identity over 80% of both families keeps families and labels intact.** Setting: cd-hit-est
`-c 0.80 -aS 0.80 -aL 0.80`, local alignment.
- **Conflicts:** 16 label conflicts among 5,288 clusters (0.3%), and no classified family overruled.
- **Coverage:** `RI_v5` masks 43.91% of DT_004f, against 44.15% for its three sources together, a loss of 0.25 points.
- **Faithful representatives:** members cover their cluster's representative over a median 99.9% (at least 79.5%).
- **Against one-sided coverage** (`-aS 0.80` only, `RI_v4`): 132 conflicts, 30 classified families relabelled, and a
  loss of 0.44 points.

**A5. Merging beats concatenating the libraries.** `RI_v8`, the three libraries concatenated, against `RI_v5`, on DT_004f:
- **Coverage:** concatenation gains only 0.09 points (44.00% against 43.91%).
- **Unchanged:** labels (97.9% the same on shared bases) and fragmentation (1,371 against 1,363 interspersed annotations
  per Mb).
- **The cost:** in 980 of the 1,150 multi-member clusters, two or more members each hold at least 10% of the cluster's
  bases. About 164 Mb of annotation would divide one family's copies among several names.
- **Time:** masking takes 5:10 h against 4:30 h.

**A6. Merging costs a build genome almost nothing of its own masking.** On each build genome, the merged library against
that genome's own library:

| build genome | own library | merged | own library masks, merged doesn't | same class on shared bases |
|---|---|---|---|---|
| MZ_MZ4f | 40.43% | 43.54% | 0.107% | 86.1% |
| YH_YH2f | 41.60% | 44.92% | 0.122% | 87.1% |

**A7. A full-length copy-number filter (panEDTA's rule) does not suit these genomes.** The rule keeps a family only with
at least 3 full-length copies (80-80-80) in its own genome.
- **Families dropped:** 1,290 of 7,100 (18%). That includes 40% of families of 8 kb or more, and 74% of the dropped
  families have one or two full-length copies.
- **What was lost:** large LINE, LTR and DNA families that rarely occur full-length, such as L1 at 3.0 Mb and
  hAT-Charlie at 3.5 Mb on DT_004f.
- **Cost:** in their own libraries' masking, the dropped families account for 4.3–5.2% of DT_004f (an upper bound).

**A8. Masking time grows with library size.** About 2.75–3.4 h per genome with one library (about 2,400 families);
4.5 h with 5,288 families; 5.2 h with 7,100. All at 16 threads per genome.

## B. Accuracy and completeness (question 2)

**B1. The de novo library masks host genes.**
- **Coding sequence masked by `RI_v5`:** 12.9–14.0% in three annotated genomes (DT_005m, MZ_NMK2024a, AC_fAstCal68).
- **In known multi-copy gene families:** 3.3–3.7% of coding sequence (NLRs, TRIMs, immune, olfactory and other
  receptors, zinc fingers, histones, tubulins).

**B2. 178 families are built from host genes, and they're a small share of the genome.** Of `RI_v5`'s 5,288 families,
178 are judged gene-derived and tagged in `RI_v6`. The evidence: gene overlap on three genomes, and a host-protein match
covering at least 30% of the family that beats any transposon protein. None has Repbase transposon support.
- **Their footprint:** they mask 5.4–5.7% of coding sequence, but only 1.26% of DT_004f.
- **Counting small gene-family matches too** (under 30% of the family) would add 126 families, mostly LTR and LINE.
  Those mask 0.79% of the genome but little coding sequence, so they behave like transposons carrying a gene-like
  stretch.

**B3. Labels agree with curated Repbase except for LTR and SINE.** Of the 990 families with a Repbase match covering at
least 80% of them, 79.2% share Repbase's class:

| class | same class as Repbase |
|---|---|
| DNA | 99.0% |
| LINE | 98.2% |
| LTR | 81.4% |
| SINE | 50% (7 of 14) |

Another 154 Unknown families have such a Repbase match.

**B4. The library recovers 89% of curated cichlid families.** Measured against Repbase's 165 cichlid entries, in Flynn et
al. 2020's categories:

| class | perfect | good | present | not found | total |
|---|---|---|---|---|---|
| DNA | 65 | 15 | 26 | 9 | 115 |
| LINE | 8 | 2 | 8 | 6 | 24 |
| LTR | 4 | 0 | 15 | 1 | 20 |
| SINE | 1 | 0 | 1 | 1 | 3 |
| Satellite | 0 | 0 | 2 | 1 | 3 |
| **all** | **78** | **17** | **52** | **18** | **165** |

- **147 of 165 (89%) are recovered at least as present,** 95 (58%) as perfect or good.
- **DNA transposons are recovered 92% of the time.**
- **The missing include 6 LINE/L2 entries.**

**B5. Published insertions are detected, and an independent annotation confirms two misclassifications.** The probes
are Carleton et al. 2020's Table S4 sequences; every one aligns end to end at 96–100% identity in all 11 genomes tested.
Each inserted sequence was also annotated with all of Repbase, independently of our library.

| locus | which genomes carry the insertion | Repbase annotation of the inserted sequence | our annotation |
|---|---|---|---|
| *tbx2a* upstream | MZ_NMK2024a only; MZ_MZ4f, also *M. zebra*, lacks it | **hAT-8_AFC (DNA/hAT-Ac), 97% identity over 1,073 bp** (positions 114–1186 of the 1,332 bp probe), as published | the same stretch (114–1201) as **LTR/Gypsy**, by `MZ_MZ4f_ltr-1_family-769`, a composite LTR family (B14) |
| *mitfa* intron 1 | MC_MC1m only, exactly 1,408 bp between the flanks; none in the other 10, including the negative controls (two *M. zebra*, *A. calliptera*) | **Rex1 (LINE/Rex-Babar) over 629–1177**: Rex1-1_PM (lamprey) at 81–84%, Rex1-6_OL (medaka) at 97% over 59 bp, as published; nothing elsewhere in the insertion | 629–1177 as **LTR/Pao** (`MZ_NMetZ_ltr-1_family-392`); 6–617 and 1179–1408 as LTR/Gypsy (`MZ_MZ4f_ltr-1_family-276`), where Repbase finds nothing |

- **Detection is good:** 1,388 of the 1,408 *mitfa* bases and the whole hAT-8 stretch at *tbx2a* are masked.
- **The library already has the right family for hAT-8_AFC:** a perfect match, `YH_YH2f_rnd-5_family-4640`, though
  labelled Unknown. At *tbx2a*, RepeatMasker preferred the composite LTR family.
- **At *rx1*,** 10 of the 11 genomes carry the deletion, like *M. zebra*; AC_fAstCal68 is B12.

**B6. LG3 is the most-masked chromosome, and its length differences are repeat.** In all 11 assemblies, LG3 is masked
63.5–70.5% over non-gap sequence, against 43.5–45.3% genome-wide. Its non-gap length varies from 64.0 to 86.2 Mb, but its
unmasked part stays at 22.9–26.6 Mb.

**B7. A satellite family masks 13–20 Mb per genome, but is labelled Unknown.** The family is `MZ_MZ4f_rnd-5_family-9801`.
- **Its consensus:** 13.4 kb, internally repeated with a 237 bp period.
- **Repbase:** its best match is TZSAT, a satellite, covering 75% of the family.
- **Its arrays:** 99% of its bases lie in arrays of 10 kb or more, the largest 0.4–1.4 Mb. It's present on most
  chromosomes, often near one end.
- **Per genome:** 12.6–20.2 Mb in the four genomes profiled.
- **The landscape spike:** it produces 12.9 of the 15.4 Mb of Unknown at 3–4% divergence in DT_004f.
- **Genome-wide:** of the 40.6 Mb of DT_004f that curated satellite entries mask, `RI_v5` labels 52.3% Unknown, 20.1 Mb of
  it through this family (B13).

**B8. The divergence landscape shows two waves of activity.** Approximate (mismatch-based) landscape of DT_004f:
- **Recent wave:** about half of DNA, LINE and LTR bases lie within 5% of their consensus, and 14–20% within 1%.
- **Older wave:** at 12–26% divergence, holding 34% of DNA bases and about 25% of LINE and LTR bases.
- **Unknown is older** (median divergence 10%), and **SINEs have few young copies** (8% within 1%).

**B9. `RI_v5` masks 43.5–45.3% of each genome's non-gap sequence** across 11 assemblies.

**B11. The family that best matches a curated cichlid family often carries the wrong class.** Of the 147 curated
cichlid families recovered (B4), the family of ours covering most of each one has the same class in 93 (63%).

| curated class | same class / recovered |
|---|---|
| DNA | 58 / 106 |
| LINE | 17 / 18 |
| LTR | 17 / 19 |
| SINE | 1 / 2 |
| Satellite | 0 / 2 |

- **Where the 54 disagreements come from:** 42 are RepeatScout/RECON families, 12 LTR-pipeline families.
- **Not all are errors:** 19 are labelled Unknown, which means unclassified rather than wrong.
- **One example:** 11 LTR-pipeline families labelled LTR best-match curated DNA transposons.
- **How this fits B3:** B3 says that families *labelled* DNA are almost always DNA. B11 says that many curated DNA
  families are best represented by families labelled otherwise. The first is precision, the second recall.
- **The satellite again:** the *O. niloticus* satellite ONSAT is matched best by `MZ_MZ4f_rnd-5_family-9801`, the
  satellite of B7.

**B12. AC_fAstCal68 carries an insertion at *rx1*, containing Rex1-5_AFC.**
- **Size:** 840 bp lie between the flanks: the 413 bp ancestral stretch plus about 427 bp.
- **Repbase annotation:** Rex1-5_AFC (LINE/Rex-Babar) at 265–398 (90% identity) and 428–659 (98%). That is the element
  Carleton et al. 2020 report in the long-palette species' *rx1* insertion.
- **Our annotation:** LINE, with no subclass (`MZ_NMetZ_rnd-5_family-4263`), over 243–659, with an (AC)n between.
- **The other 10 genomes carry the deletion.**
- **Caveat:** Carleton et al. report *A. calliptera* as ancestral, so the state differs between individuals or
  populations of *A. calliptera*. This rests on one assembly.

**B13. Against the curated library, genome-wide, detection is near complete but classes often differ.** DT_004f was
masked with the 165 curated cichlid entries alone, and compared base by base with `RI_v5`.
- **The curated entries alone mask 23.17% of DT_004f:** DNA 10.99%, LINE 6.55%, satellites 4.08%, LTR 1.33%, SINE 0.22%.
- **`RI_v5` masks 98.9–99.5% of those bases in every class.**

| curated class | given the same class by `RI_v5` | given instead |
|---|---|---|
| DNA | 71.5% | Unknown 12.8%, LTR 9.5%, LINE 4.7% |
| LINE | 79.2% | LTR 9.0%, Other 4.3%, Unknown 3.7% |
| LTR | 81.5% | Unknown 7.3%, LINE 7.0%, DNA 4.1% |
| SINE | 50.6% | LINE 15.1%, LTR 12.6%, DNA 11.5% |
| satellites | 39.3% | Unknown 52.3% |

- **The largest single source of disagreement is the satellite family of B7:** Unknown on 20.1 Mb of curated satellite.
- **LTR-pipeline families give 22% of the curated bases that receive another class.**

**B14. 65 families are composite: their consensus contains an element of another class.** A read-only check of every
family against the curated cichlid entries, at 90% identity or more over at least 300 bp, found 243 families carrying
another class's entry:

| status | families | footprint on DT_004f | what it means |
|---|---|---|---|
| **composite** | **65** | 14.67 Mb (1.47%) | a near-complete element of another class inside |
| relabel | 13 | 2.06 Mb | the family *is* that element; one of the 13 (874 kb) is only a naming difference, PLE against LINE/Penelope |
| Unknown with class evidence | 78 | 11.08 Mb | 67 of them DNA |
| partial | 87 | 16.83 Mb | listed only |

- **The composites:** 35 come from the LTR pipeline and 30 from RepeatScout/RECON. Most are LTR or LINE families
  containing DNA transposons.
- **Their consensus sequences are implausibly long:** among the largest, a "SINE" of 11.4 kb and a "LINE/I" of 22.7 kb.
- **Several are among the largest sources of disagreement in B13.**
- **The positive controls:**
  - The *tbx2a* family (769) is flagged for the hAT element its insertion carries, a genuine pass.
  - The *mitfa* family 392 is flagged too, but for another hAT-Ac element. The Rex1 at that site matches Repbase only
    distantly (81–84%), below the check's threshold.
  - Family 276 carries no curated element, and none was found in its part of the insertion either.

**B10. Gaps in assemblies matter for per-chromosome comparisons.** DT_004f is 2.98% gap, including 28.4 Mb (27%) of its
LG3; the other assemblies are 0–1.8% gap. Three assemblies list the mitochondrion as a chromosome.

**B15. On Quah et al.'s own assembly, our masking agrees with Ensembl's published masking and is not above it.** On
fAstCal1.2 (GCF_900246225.1, 880.4 Mb), with our libraries combined with the Repbase subset of B17 (`RI_v9`, `RI_v10`):

| | `RI_v9` | `RI_v10` |
|---|---|---|
| bases masked by Ensembl (release 103) | 42.26% | 42.26% |
| bases masked by our library | 40.86% | 40.77% |
| masked by both | 38.01% | 37.95% |
| of our masked bases, Ensembl also masks | 93.01% | 93.08% |
| of Ensembl's masked bases, we also mask | 89.95% | 89.80% |

- **By class,** the share of our bases Ensembl also masks (`RI_v9`): DNA 95.7%, LINE 95.7%, SINE 93.6%, LTR 90.5%, Unknown
  85.6%, other 85.0%.
- **Caveats:** Ensembl's soft-masking carries no classes and includes its masking of low-complexity and tandem
  sequence; Ensembl's pipeline may itself use Repbase.

**B16. On the same assembly, our TE share is 2.6 points above Quah et al.'s, unevenly by class.** In RepeatMasker's
summary classes, as a share of the whole assembly (Quah et al. 2025: 36.55% TEs, Unknown included):

| class | `RI_v9` | `RI_v10` | Quah et al. |
|---|---|---|---|
| all TEs | 39.21% | 39.12% | 36.55% |
| DNA | 16.82% | 16.82% | 12.09% |
| LINE | 9.71% | 9.70% | 8.32% |
| LTR | 6.39% | 6.47% | 7.38% |
| Unknown | 5.38% | 5.21% | 8.54% |
| SINE, RC and Retroposon together | 0.91% | 0.92% | under 1% |

- **Outside TEs:** simple repeats 1.33–1.34%, low complexity 0.19–0.20%, satellites 0.08%, small RNA 0.04%.
- **Gene-derived families** (tagged in `RI_v10`) mask 1.02% of the assembly.
- **On AC_fAstCal68,** a different assembly, the gap had been 4.7 points (C4).

**B17. Adding Repbase does not change the classes at the published insertions.** The Repbase entries of *A. calliptera*'s
lineage (RepeatMasker's `-species` rule, from its 4.1.0 taxonomy) are 245 of Repbase 20181026's 49,011: Cichlidae 161,
Vertebrata_Metazoa 79, Metazoa 4, Teleostei 1. With them in the library, our own families still win each site:
- ***tbx2a*** (MZ_NMK2024a): family 769, LTR/Gypsy, at 99%. On its own, Repbase's hAT-8_AFC matched the insertion at 97%.
- ***mitfa*** (MC_MC1m): our LTR families, at 100%.
- ***rx1*** (AC_fAstCal68): our LINE/L1 family 10903, at 99%, rather than Repbase's Rex1-5_AFC (LINE/Rex-Babar).

Our families were built from these genomes and match their copies more closely than Repbase consensus sequences built
from other cichlids, and RepeatMasker keeps the best-scoring match. A mislabelled family is not overridden by adding a
correct one.

**B18. Concatenating and merging the libraries give the same result.** On fAstCal1.2, `RI_v9` (the three libraries
concatenated, 7,345 families with Repbase) and `RI_v10` (merged and tagged, 5,533) differ by at most 0.15 points on every
measure: masking 40.86% and 40.77%; TEs 39.21% and 39.12%; agreement with Ensembl within 0.15 points; the same classes at
the three sites. On DT_004f, without Repbase, they had masked 44.00% and 43.91%, with the same class on 97.9% of shared
bases.

**B19. The seven ecogroup builds merge cleanly.** RepeatModeler with `-LTRStruct` (TETools 2.01) gave 2,166–2,443 families
per build, 16,300 in all. Our merge (cd-hit-est 80-80-80, label rules a–d) made 10,120 clusters:
- **conflicting classes:** 43 clusters (0.42%), against 16 of 5,288 (0.30%) with three libraries;
- **classes inherited:** in 69 clusters the representative took the class its members agreed on.

| version | build | families |
|---|---|---|
| `RI_v11` | MZ_NMK2024a | 2,401 |
| `RI_v12` | AC_SAMEA123396441 | 2,319 |
| `RI_v13` | CV_CV1m | 2,166 |
| `RI_v14` | DT_SAMEA123396444 | 2,443 |
| `RI_v15` | MC_MC3m | 2,347 |
| `RI_v16` | RC_005m | 2,245 |
| `RI_v17` | YH_YH1m | 2,379 |

**B20. With seven libraries, concatenating and merging again give the same accuracy.** On fAstCal1.2, each with the
Repbase subset of B17:

| | `RI_v19` (concatenated) | `RI_v21` (merged) |
|---|---|---|
| families | 16,545 | 10,365 |
| masked | 42.67% | 42.53% |
| Ensembl's masked bases we also mask | 91.87% | 91.71% |
| our masked bases Ensembl also masks | 90.99% | 91.12% |
| TEs (Quah et al.: 36.55%) | 41.09% | 40.94% |
| Unknown share of masked bases | 14.70% | 14.04% |

**B21. Seven libraries mask more than three, mostly as Unknown.** Against `RI_v9` and `RI_v10`:
- **masking:** 1.8 points more (40.8–40.9% to 42.5–42.7%), now close to Ensembl's 42.26%;
- **Ensembl's masked bases we also mask:** up from 89.8–90.0% to 91.7–91.9%;
- **our masked bases Ensembl also masks:** down from 93.0–93.1% to 91.0–91.1%;
- **Unknown:** Ensembl confirms 80.6–80.7% of our Unknown bases (85.6% before), and Unknown's share of our masked bases rose
  from 12.8–13.2% to 14.0–14.7%;
- **against Quah et al.:** our TE share is now 4.4–4.5 points above theirs (2.6 with three libraries).

Whether the added Unknown masking is cichlid-specific repeats or false positives is open: the generalist library is now
built from the species of fAstCal1.2.

**B22. At the three published insertions, composite families give the wrong class.** In both seven-library candidates,
the winner at each site is a long consensus of which only a segment is the published element:

| site (published element) | winning family | consensus | segment matching the site | identity |
|---|---|---|---|---|
| *tbx2a* (hAT-8, DNA) | `CV_CV1m_ltr-1_family-534`, LTR/Pao | 7,505 bp | 6,337–7,428 | 98.2% |
| *mitfa*, its Rex1 (LINE) | `MZ_NMK2024a_ltr-1_family-413`, LTR/Pao | 10,121 bp | 7,676–8,221 | 99.8% |
| *rx1* (Rex1-5, LINE) | `MZ_NMK2024a_rnd-5_family-7084`, LTR/Gypsy | 16,255 bp | 458–879 | 99.3% |

- **Not the assemblies, nor polymorphism:** annotated with Repbase alone, the same sequences in our assemblies are the
  published elements (B5, B12).
- **Not one library:** the composites come from two libraries and both RepeatModeler stages.
- **Why they win:** RepeatMasker gives each stretch to its single best-scoring family, and the composites contain
  near-identical copies of the elements.
- **With these three removed from the library:**
  - *mitfa*'s Rex1 goes to `DT_SAMEA123396444_rnd-1_family-185` (LINE/Rex-Babar, 1,823 bp, 99.6%): correct;
  - *tbx2a* goes to `MC_MC3m_rnd-1_family-581` (1,109 bp, 97.7%), the hAT-8 element itself, but labelled Unknown;
  - *rx1* goes to another composite, `RC_005m_ltr-1_family-549` (DNA/PiggyBac, 6,249 bp).
- **With three libraries,** *rx1* had been labelled LINE.

**B23. The *mitfa* insertion is nested: an 842 bp element with a Rex1 inside.** Its outer parts (6–617 and 1179–1408) match
consecutive stretches (231–842 and 3–235) of one 842 bp family, `RC_005m_rnd-4_family-3258` (labelled LTR/Gypsy), and its
middle (633–1178) is Rex1. Carleton et al.'s Rex1 and our earlier LTR label each describe one part of it.

**B24. The merge's longest-member rule keeps sequence no other member supports.** In 737 of 2,448 clusters with more than
one member (30%), the representative is more than 10% longer than any member covers: 0.23 Mb of consensus in all, in
representatives of 9–15 kb at the top. In cluster 552:
- **five libraries** (MZ_NMK2024a, MC_MC3m, RC_005m, YH_YH1m and CV_CV1m itself) built the LTR/Pao element at about 6,407 bp;
- **CV_CV1m's 7,505 bp version,** the same element with the hAT-8 attached at its end, was chosen as representative;
- **so it took the hAT-8 insertion at *tbx2a* (B22).**

Most of the 737 have one member from the same library (RepeatModeler's own redundant versions), where the extra length
may be another element or the element's genuine end.

**B25. The library's false positives are very few.** On fAstCal1.2's longest chromosome (NC_039308.1, 68.4 Mb), `RI_v21`
masked with the genome settings, as a share of non-N bases:

| class | real | dinucleotide-shuffled | reversed |
|---|---|---|---|
| all TEs | 37.62% | 0.051% | 0.399% |
| Unknown | 5.16% | 0.009% | 0.086% |
| simple repeats | 1.34% | 0.015% | 1.80% |

- **Both controls keep the chromosome's composition,** and the reversed one keeps its simple and low-complexity runs, but
  neither contains a transposable element, so any TE annotation on them is false.
- **On shuffled sequence the library masks 0.14% of what it masks on the real chromosome,** and on reversed sequence 1.1%.
- **No family stands out:** the largest TE family on the shuffled control masks 244 bp.
- **Unknown families are no worse than the others.**
- **So the masking that seven libraries add (B21) is not chance matches.**

**B26. Composite families are common.** A self-scan of `RI_v20` (every family searched against every other; a whole guest
at least 80% covered at 95% BLAST identity, on at most 80% of the host):
- **599 of 10,120 families** contain a whole family of another class (479 from RepeatScout/RECON, 120 from the LTR
  pipeline), and 806 more contain only Unknown families.
- **It found** the *mitfa* composite (family 413: a hAT-Ac at 734–2,110 and the Rex1 at 6,392–8,213, both nested) and the
  *rx1* composite (family 7084: Rex1 families at its start, an L1 inside, an LTR piece and a tRNA-labelled family).
- **It missed two things:**
  - the *tbx2a* composite: family 534's hAT-8 tail matches family 581 at 94.8% by BLAST's identity, which counts gap
    columns, but at about 98% over aligned bases;
  - fragments of other elements, such as the Rex1-5 piece in family 549.
- **Of the 737 unsupported representatives (B24),** 28 are explained by an attached whole element (23 of 233 kb).

**B27. Composite families mislabel about 21 Mb of the reference genome.** `RI_v21`'s masking of fAstCal1.2 was relabelled
without masking again: each match was cut where it crosses a classified foreign stretch of its family's consensus, and
each piece took the class of its stretch (the segment map `RI_v20_r2`: 782 of 10,120 families with a classified foreign
stretch, 1,760 kb of consensus).
- **The three published insertions all take the published class:** *tbx2a* DNA (in-sample), *mitfa*'s Rex1 LINE, *rx1*
  LINE.
- **26,980,486 bases change class group,** 3.06% of the assembly and 7.2% of the masked bases; 111,091 of 1,687,691 matches
  are relabelled, 28,862 of them cut into pieces. About 21 Mb come from composite pieces; about 5.5 Mb from Unknown
  families whose consensus Repbase or protein evidence covers at least 80% (Unknown to DNA 4.8 Mb, to LINE 0.75 Mb).
- **The largest flows:** LTR to DNA 5.97 Mb, LINE to DNA 4.43 Mb, LTR to LINE 4.13 Mb, DNA to LINE 2.15 Mb, LINE to LTR
  1.64 Mb.
- **The largest movers are composites and mosaics:** `MC_MC3m_rnd-5_family-2566` (LINE/L2, 12.9 kb) carries four cichlid
  DNA transposons identified by Repbase at 94-96% (piggyBac-N2, DNA20 twice, DNA13) and had captured 508 kb of their
  copies; `YH_YH1m_ltr-1_family-321` (LTR/Gypsy) carries an L1 and a Rex1 (503 kb).
- **The composition after relabelling:** DNA 18.59% (17.21% before), LINE 10.25% (10.20%), LTR 5.82% (6.70%), Unknown 5.33%
  (5.97%); the excess of DNA over Quah et al.'s 12.09% grows to 6.5 points (C4).
- **A first segment map,** which merged overlapping stretches whatever their evidence, had given family 549 a 4.7 kb LINE
  stretch from one 0.4 kb Repbase hit; its counts (2,706 kb) are not used.

**B28. Our composite repair changes labels without changing what is masked; EDTA's nested-insertion cleanup masks a
little less and leaves composites.** Both repaired `RI_v20` (the seven builds merged, no Repbase); the Repbase subset was
then added to each and fAstCal1.2 masked:

| | `RI_v21` (unrepaired) | `RI_v23` (our repair) | `RI_v25` (EDTA's cleanup) |
|---|---|---|---|
| families | 10,365 | 10,355 | 7,355 |
| median family length | 835 bp | 819 bp | 649 bp |
| masked | 42.53% | 42.49% | 42.20% |
| Ensembl's masked bases also masked | 91.71% | 91.67% | 91.22% |
| masked bases Ensembl also masks | 91.12% | 91.16% | 91.35% |
| shuffled / reversed control, TEs | 0.051% / 0.399% | 0.050% / 0.387% | 0.042% / 0.311% |
| families with a classified foreign stretch (segment map without proteins) | 756 (`RI_v20`) | 72 (`RI_v22`) | 348 (`RI_v24`) |
| LTR / DNA / Unknown share of the assembly | 6.70 / 17.21 / 5.97% | 5.76 / 17.83 / 6.24% | 7.61 / 17.06 / 5.56% |

- **Our repair (`repair_library.py`)** cut the classified foreign stretches of 782 families (705 repaired, 77 dropped,
  67 protein-only stretches kept as Unknown families) and relabelled nothing.
- **EDTA's `cleanup_nested.pl`** (EDTA 2.2.0, with EDTA's own options) removes any part of a family that contains 95% or
  more of another, whatever the class, and the redundancy that follows; it left 7,110 of 10,120 families. It reduced
  family 534 to 403 bp and removed family 581, left family 413 whole, and at *rx1* another composite wins.
- **At the published insertions,** `RI_v23` gives *mitfa*'s Rex1 and *rx1* the class LINE/Rex-Babar and *tbx2a* Unknown
  (family 581, not relabelled); `RI_v25` gives *tbx2a* DNA (Repbase's hAT-8_AFC, added after the cleanup) and *mitfa*
  and *rx1* LTR/Pao and DNA/PiggyBac. **These three insertions were used to develop the segment map's rules** (families
  534, 413, 7084, 549 and 581), so they show that the rules do what they were designed to do, not that the repaired
  labels are right elsewhere; that is being tested independently (C6).

**B29. Families from the LTR pipeline that carry a non-LTR label mask 0.71% of the assembly.** In `RI_v23`'s masking of
fAstCal1.2, LTR-pipeline families mask 3.76% labelled LTR, 0.39% labelled LINE, 0.30% labelled DNA and 0.02% other;
RepeatScout/RECON families labelled LTR mask 1.87% and Repbase entries 0.13%. If the LTR-pipeline families with other
labels are LTR elements, the LTR share would be about 6.5% rather than 5.76%.

**B30. The disagreement with Ensembl is mostly boundaries and Ensembl's low-complexity masking, not transposons we miss.**
`RI_v23` against Ensembl's soft-masking of fAstCal1.2, each stretch masked by one pipeline only classed as touching the
other's masking (edge), within 10 bp of it (near), or apart (whole):

| | Ensembl only: 31.0 Mb | ours only: 33.1 Mb |
|---|---|---|
| edge | 15.0 Mb (48%) | 24.1 Mb (73%) |
| near | 0.9 Mb (3%) | 1.1 Mb (3%) |
| whole | 15.2 Mb (49%), 13.7 Mb of it in stretches under 200 bp | 7.9 Mb (24%) |

- **Ensembl's whole stretches are low-complexity, AT-rich sequence:** their median GC is 0.00 and their median DUST score
  2.50, beside 3.11 for our simple-repeat matches and 0.00 for random unmasked stretches of the same lengths. At most
  the 1.4 Mb in stretches over 200 bp could be repeats we miss.
- **Our whole stretches** are mostly families labelled Unknown (3.42 Mb), then Other (1.55 Mb, low-complexity among them),
  DNA (1.52 Mb), LINE (0.70 Mb), LTR (0.64 Mb); the shuffled-chromosome control (B25) rules out chance matches.

**B31. The held-out insertion fails in every library: the AFC-SINE upstream of *fhl2b* is called LTR.** Santos et al.
2014's 18 sequences (9 carriers, 9 not; never used to build or repair a library) were annotated with `RI_v20`, `RI_v22`,
`RI_v21` and `RI_v23`:
- **In all 9 carriers and all four libraries,** the insertion (270-321 bp, found against the non-carriers; 321 bp in
  *H. burtoni*) is fully masked, by `MC_MC3m_ltr-1_family-76` (LTR/Gypsy, 4,253 bp; the insertion matches its positions
  3,857-4,176, 77 bp from its end) in 5 and `DT_SAMEA123396444_ltr-1_family-352` (LTR/Pao, 5,306 bp; at its start) in 4.
  None calls it SINE; the 9 non-carriers have no SINE.
- **The segment map had found both stretches** (76: 3,860-4,189; 352: 89-403) but left them unclassified, and the repair
  did not cut them. Repbase's SINE2AFC is in the lineage subset, but the map counted Repbase matches only from 300 bp;
  in `RI_v21` and `RI_v23` it does not win at the insertion either.
- **The sequence on either side of the insertion** matches consecutive stretches of one family's consensus
  (`YH_YH1m_rnd-2_family-25`, labelled LINE/RTE-BovB: 2,550-2,853 before, 2,849-3,208 after), overlapping by 5 bp, the
  target-site duplication Santos et al. report: the AFC-SINE inserted into an older element.
- **Repbase does not name this insertion a SINE.** Annotated with the 245 Repbase entries of the lineage alone, the
  insertion's first ~190 bp match `DNA33d_AFC` (DNA/CMC-EnSpm; `DNA33b_AFC` in *G. pfefferi*) at 89-90%, its last ~60
  bp the 3' end of `L2-3_AFC` (LINE/L2), and `SINE2AFC` (275 bp) nowhere; the flanking element is `RTE-1_AFC`
  (LINE/RTE-BovB), the class of our family 25, and its two stretches again overlap by 5 bp. Only Santos et al. and our
  family `MC_MC3m_rnd-5_family-2740` (SINE/5S-Deu-L2, matching the insertion in part) call it a SINE, so no curated
  evidence names it, and the repair's rules cannot classify it: a known limitation.

**B32. The fixed repair keeps the masking and improves the labels, by an independent classifier.** The segment map's
fixed rules (`RI_v20_r3`) cut classified foreign stretches from 612 families (none dropped; 51 protein-only stretches
kept as Unknown families; 184 families flagged 'label suspect' rather than cut): `RI_v26`, and with the Repbase subset
`RI_v27`. On fAstCal1.2 `RI_v27` masks 42.50% (`RI_v21` 42.53%), agrees with Ensembl at 91.67% and 91.15%, and masks
0.051% of a shuffled chromosome. TEsorter (TEsorter's own pipeline on REXdb, domain calls only) classifies 17.5% of the
families, those that still encode proteins:

| | `RI_v20` (unrepaired) | `RI_v26` (repaired) |
|---|---|---|
| TEsorter's order agrees with our class | 1,675 of 1,698 (98.6%) | 1,688 of 1,703 (99.1%) |
| disagreements | 23 | 15 |
| mixtures (domains of more than one order) | 51 | 40 |
| the 612 repaired families: mixtures / agreeing / disagreeing | 20 / 256 / 13 | 9 / 269 / 5 |

Of `RI_v27`'s masked bases on fAstCal1.2, 27.5% lie in families TEsorter agrees with and 13.6% in Repbase entries
(41.1% with an independently supported label), 3.5% are simple repeats and low complexity, 0.9% lie in families
TEsorter disagrees with, classes as a mixture or could classify where we say Unknown, and **54.5% (204.0 Mb) lie in
families without protein domains**, which TEsorter cannot judge: 8,197 families, labelled DNA (94.5 Mb), Unknown
(52.5 Mb), LTR (24.6 Mb), LINE (24.5 Mb), SINE (5.2 Mb), other (2.9 Mb); the 100 largest mask 23% of it and the
1,000 largest 60%.

**B33. Most LTR-pipeline families labelled LINE or DNA carry LINE or DNA proteins, not LTR ones.** Of the 29 such
families TEsorter classifies in `RI_v20`, 24 carry domains of their labelled class (LINE 17, DNA 7), 2 carry LTR
domains and 2 are mixtures; so the 0.71% of the assembly these families mask (B29) is mostly not LTR elements under
another label. Four carry Gypsy proteins with a LINE or DNA label: `AC_SAMEA123396441_ltr-1_family-361` (LINE/L2;
Gypsy gag and integrase, a LINE RT), `YH_YH1m_ltr-1_family-699` (LINE/Rex-Babar; Gypsy gag, protease and integrase,
a LINE RT), `MC_MC3m_ltr-1_family-293` (LINE/L1; a mixture) and `RC_005m_ltr-1_family-727` (DNA/Maverick; a mixture).
The families behind the audit's ERV1 reading (359, 619, 120, 7727) carry no domain TEsorter finds.

**B34. About half of the masked bases carry an independently supported label, and 1% a contradicted one.** For each
family of `RI_v26`: protein evidence (TEsorter) and curated evidence (its best match in the full Repbase 20181026,
49,011 entries, counted by the 80-80-80 rule: at least 80% identity over at least 80% of the family). Weighted by
`RI_v27`'s masking of fAstCal1.2 (374.2 Mb):

| the label of a masked base is | Mb | share |
|---|---|---|
| supported: TEsorter or the full Repbase agrees, and neither disagrees | 144.1 | 38.5% |
| a Repbase entry of the library (curated) | 50.7 | 13.6% |
| simple repeats and low complexity | 13.1 | 3.5% |
| without evidence either way | 108.5 | 29.0% |
| Unknown | 54.1 | 14.5% |
| contradicted (58 families) | 3.7 | 1.0% |

- **By family:** 2,452 supported, 4,564 without evidence, 3,095 Unknown, 58 contradicted, 2 conflicting.
- **Of the 204.0 Mb in families without protein domains,** the full Repbase agrees over 41.3 Mb (20.2%), disagrees
  over 2.8 Mb (1.4%), classifies Unknown families over 6.4 Mb (3.1%), matches only in part (below the 80-80-80 rule)
  over 118.4 Mb (58.0%), and not at all over 35.2 Mb (17.2%).
- **Among families matched over 80% of their length** (`repbase_match.py`, by RepeatMasker's top class), Repbase's
  class is ours for 99.5% of DNA, 98.9% of LINE and 83.1% of LTR families.
- Repbase is not wholly independent of RepeatClassifier's labels (its source, Dfam, shares history with Repbase).

**B35. Curating the TEsorter disagreements by hand changes labels, not masking.** `RI_v28` (`RI_v26` with the first
curation table: five families relabelled, family 76's AFC-SINE cut) with the Repbase subset (`RI_v29`) masks 42.50%
of fAstCal1.2, agrees with Ensembl at 91.67% and 91.15%, and masks 0.051% of a shuffled chromosome, as `RI_v27` does;
the insertions at *tbx2a*, *mitfa* and *rx1* are annotated as before. TEsorter now agrees with 99.4% of the labels it
judges (1,694 of 1,704); its 10 remaining disagreements are families the student reviewed and left. On `RI_v28`, the
full Repbase contradicts 45 families by the 80-80-80 rule (2.77 Mb of the masking, all without protein domains); it
never contradicts a label TEsorter supports, and agrees with ours for the two families where TEsorter's call rests
on a short reverse-transcriptase fragment. Of the masked bases in families without protein domains (204.1 Mb), a
partial Repbase match names the same class over 77.4 Mb (37.9%) and another class over 18.6 Mb (9.1%), weaker signals
than the 80-80-80 rule.

**B36. The AFC-SINE has no family of its own, so its copies take the labels of the families that carry them.**
Searched with the 9 insertions of Santos et al. 2014 (blastn in its default megablast mode, which misses divergent
copies: B37 has the fuller count), 46 families of `RI_v28` hold a copy, of every class, none of them SINE-sized but
one: the families labelled SINE that hold one are 0.6-10 kb long (`MC_MC3m_rnd-5_family-2740`, 10,002 bp,
holds it at 7,324-7,640). On fAstCal1.2 at least 1.49 Mb of AFC-SINE copies are labelled another class (LTR 0.62 Mb,
LINE 0.50 Mb, DNA 0.35 Mb, Unknown 0.02 Mb), against 6.2 Mb labelled SINE in all. Cutting the copy out of one family
only moves the copies to the next: after family 76's cut, the five *fhl2b* carriers it held went to families 32
(LTR/Gypsy) and 728 (LINE/Rex-Babar). The full Repbase holds an entry, `SINE_AFC` (SINE/MIR, assigned to
*Lepidiolamprologus elongatus*), that is the best Repbase match of many of these families, and RepeatMasker's species
rule left it out of the lineage subset. Eight families labelled SINE that match the Repbase entries `DNA33a-d_AFC`,
`DNA-4_AFC` or `DNA1_AFC` over their whole length at 84-99.7% carry no AFC-SINE copy, or only a short piece of one: they
are those DNA elements, and the AFC-SINE shares about 190 bp with `DNA33d_AFC` (B31).

**B37. With Repbase's AFC-SINE entry added, the AFC-SINE copies are mostly labelled SINE, and the rest sit in a few
families.** Repbase's `SINE_AFC` (342 bp, SINE/MIR) matches each of the 9 *fhl2b* carriers over 87-100% of the
insertion at 8.6-10.1% divergence, and none of the 9 non-carriers. The second curation (`RI_v30`: 45 families
relabelled where the full Repbase contradicted them; AFC-SINE copies cut from 29 families) with the Repbase subset and
`SINE_AFC` (`RI_v31`) masks 42.49% of fAstCal1.2, agrees with Ensembl at 91.67% and 91.16%, and masks 0.051% of a
shuffled chromosome (no SINE); the insertions at *tbx2a*, *mitfa* and *rx1* are annotated as before, and all 9 *fhl2b*
carriers read SINE, no non-carrier (a development case since B31, so a check of consistency only). Without `SINE_AFC`
(`RI_v30`), the copies of five carriers moved to yet another family (`YH_YH1m_rnd-5_family-15696`, Unknown), and
four carriers read SINE through two of our own long SINE-labelled families (`RC_005m_rnd-4_family-2918`,
`AC_SAMEA123396441_rnd-4_family-2138`). TEsorter agrees with 99.5% of the labels it judges (its 9 disagreements are
families the student reviewed and kept); no family's label is contradicted by the full Repbase (80-80-80); 52.1% of the
masked bases carry a supported label (38.3% by evidence, 13.8% as Repbase entries), 28.6% none either way, 14.5% are
Unknown. The composition moves LTR 5.72% to 5.37% and SINE 0.70% to 0.99% (DNA 17.86%, LINE 10.23%, Unknown 6.18%):
family 406 alone (1.8 Mb) was a SINE labelled LTR. Genome-wide, `SINE_AFC` alone masks 3.87 Mb of fAstCal1.2, of which
`RI_v31` labels 2.55 Mb (65.8%) SINE and 1.32 Mb another class (DNA 0.49, LTR 0.38, LINE 0.22, Unknown 0.21 Mb): 0.92 Mb
of it in 24 families that hold a full copy (at least 200 of the entry's 342 bp) which the megablast search missed,
0.20 Mb in 11 families holding only a partial match, and 0.04 Mb in Repbase's `DNA33d_AFC` and `DNA33a_AFC` and a
simple repeat (segments these share with the AFC-SINE). So `SINE_AFC` run alone also reaches segments the AFC-SINE
shares with other elements, and the 1.32 Mb is an upper bound on the AFC-SINE copies still labelled another class.

**B38. A third curation brings 80% of the AFC-SINE's bases to SINE; the rest sits in families holding only part of
it.** The copies the second round's megablast search missed were found with `SINE_AFC` itself by RepeatMasker and cut
from 35 families (`RI_v32`: 24 keep their label; 11 long SINE-labelled ones become Unknown), and `RI_v33` adds the
Repbase subset and `SINE_AFC`. `RI_v33` masks 42.49% of fAstCal1.2, agrees with Ensembl at 91.66% and 91.17%, masks
0.051% of a shuffled chromosome (no SINE), annotates the three published insertions as before, and reads SINE in all
9 *fhl2b* carriers and in no non-carrier. TEsorter agrees with 99.5% of the labels it judges; the full Repbase
contradicts none; 52.5% of the masked bases carry a supported label (38.2% by evidence, 14.3% as Repbase entries).
Of the 3.87 Mb `SINE_AFC` alone masks, `RI_v33` labels 3.09 Mb (79.8%) SINE (`RI_v31`: 65.8%) and 0.78 Mb another
class (LTR 0.29, LINE 0.25, DNA 0.20, Unknown 0.03 Mb). The copies moved again, to the next families holding an
AFC-SINE-like segment: `AC_SAMEA123396441_ltr-1_family-361` (166 kb) and `CV_CV1m_ltr-1_family-445` (128 kb, from
58 kb) lead, and most of the others hold only a partial match (under 200 of `SINE_AFC`'s 342 bp) or a segment the
AFC-SINE shares with Repbase's `DNA33d_AFC` and `DNA33a_AFC`; without `SINE_AFC` (`RI_v32`) the *fhl2b* carriers go
to three such families (2879, 445, 726). The composition hardly moves (SINE 1.00%, LTR 5.36%, Unknown 6.20%): the
copies SINE gains (about 0.5 Mb) are offset by the remainders of the 11 long families, now Unknown. The remaining 0.78
Mb, about 0.09% of the assembly and an upper bound (`SINE_AFC` alone also reaches segments other elements share with
it), is a known limitation by the student's decision (2026-12-08).

**B39. Three in four families were found by one build only, most likely an effect of discovery, not of ecogroups.**
Tracing each family of `RI_v33` to the builds that contributed a member to its cluster in the merge
(`library_provenance.py`): of its 10,171 families from the builds, 7,789 (77%) were found by one build only, 1,160 by
two, 1,064 by three to six and 158 by all seven. Each build contributed 2,166-2,443 families, of which 1,038-1,160 were
found by it alone, an even spread over the seven ecogroups. The families found by one build mask 45.6% of the masked
bases of fAstCal1.2, one species' genome; those found by all seven are 77% LTR (the LTR pipeline finds full-length
elements by their structure, so it finds the same element in every genome), against 35% Unknown among those found by
one. The merge joins two families only when each covers 80% of the other, so one element represented differently by
two runs (a fragment, another subfamily's consensus) counts as two families found by one build each. So each extra
build added about 1,100 families no other build found (question 1), and which families are specific to an ecogroup
needs every panel genome masked (the distribution table, specification section 7).

**B40. The gene filter tags 300 families of the candidate library, much as in the pilot.** With MZ_NMK2024a's annotation
for both kinds of evidence (decided 2026-12-08), the filter flags 137 families by gene overlap (evidence A) and 220 by a
host-protein match covering at least 30% of the family (strong evidence B); it proposes 301 tags (A and B 46, A only 90,
B only 165), and leaves 628 families with a small host match only and 10 with Repbase transposon support untagged. One
proposed tag was a curated entry, `Repbase_tRNA-Ser-AGY` (a tRNA, B only); curated entries are never tagged (decided
2026-12-09), which leaves 300. Twelve tags fall outside the transposon classes and are kept: 11 families labelled
Satellite whose host match is a zinc finger (7), immune (2) or other (2) protein, that is arrays of repeated gene
domains, which RepeatClassifier calls satellites (the pilot's six such tags were kept); and one SINE/B4 family flagged
by both kinds of evidence. Like for like with the pilot (coverage-only rule):

| | pilot `RI_v6` (evidence A on 3 genomes) | `RI_v34` (evidence A on MZ_NMK2024a) |
|---|---|---|
| families / tagged | 5,288 / 178 (3.4%) | 10,417 / 300 (2.9%) |
| tags on A and B / A only / B only | 31 / 57 / 90 | 46 / 90 / 165 (one B-only tag then exempted) |
| MZ_NMK2024a coding sequence masked by the tagged families / by all | 5.69% / 12.94% | 6.69% / 14.69% |
| genome masked by the tagged families | 1.26% (DT_004f) | 1.39% (MZ_NMK2024a) |

(`RI_v34`'s figures are the filter's report before the exemption of the one tRNA entry.) Without the tagged families,
`RI_v33` masks 8.0% of MZ_NMK2024a's coding sequence. In the pilot's gene table (approximate: each gene's masked bases
credited to the family masking most of it), most of the comparable 7.3% lay in uncharacterized gene models, by
transposon families (3.5 points; mostly models built from transposons), and in simple repeats (0.8 points); about 2.0
points lay in named genes masked by untagged transposon families: 640 genes, among them gene models named after
domesticated transposons (35 ZBED genes, hAT-derived), multi-copy gene families the pilot's three-genome evidence A
missed (NLRs 45, "nuclear factor 7" 25, immunoglobulin-domain proteins, calcium-sensing-receptor-like receptors) and
single genes. Whether the library's level is acceptable is judged against production masking of the same genes
(`cds_masking.py`; specification section 7).

## C. Not yet established

- **C6. Whether the repaired labels are right beyond the families the rules were developed on.** For the families
  that encode proteins, TEsorter supports them (B32). For the rest (54.5% of the masked bases) the evidence is to come
  from the full Repbase (`label_evidence.py`). A reading of a fresh random audit of `RI_v26` (by the assistant; the
  student's review is pending) finds about 24 of 30 families cut as expected, 2-3 likely wrong and 2-3 unsure; the
  likely wrong ones are of two kinds the rules do not handle, left as known limitations by the student's decision
  (2026-12-02): a guest from the LTR pipeline carrying a non-LTR label (P4), and the small-RNA head of a SINE cut as
  foreign (P5). The AFC-SINE upstream of *fhl2b* is a third (B31).
- **C1. What the composite stretches without a class mislabel.** Composite stretches with a class mislabel about 21 Mb
  (B27). Stretches seen only through Unknown families or unconfirmed fragments (1,707) and conflicting ones (137) are
  not measured.
- **C2.** Resolved: now B12.
- **C3. Family 9801 may be SATA,** the centromeric satellite described in tilapias, whose monomer is 237 bp as far as I
  know. Its arrays' positions fit a centromeric satellite, but position alone doesn't prove it.
- **C5.** Resolved: now B23.
- **C4. The gap to Quah et al. 2025 is unexplained, and may be partly classification.** On their own assembly our TE
  share is 2.6 points above theirs with three libraries (B16) and 4.4–4.5 points with seven (B21). It is uneven: with
  seven, DNA +5.1, LINE +1.8 to +1.9, Unknown −2.3 to −2.6, LTR −0.7 to −0.9; so some sequence they left Unknown may be
  what we call DNA. Ensembl masks about as much of the assembly as we do (B15, B21). Without their annotation file the
  class differences cannot be traced.