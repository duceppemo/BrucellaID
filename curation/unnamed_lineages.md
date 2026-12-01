# The read sets reported as *Brucella* sp.: which lineages they are, and whether any has a name

The 2.1.1 sweep of the extended set calls **43 of 4,024** public read sets *Brucella* sp. — inside the
clade, matching no named species. *B. papionis* was found by chasing exactly that kind of call
([`papionis/README.md`](papionis/README.md)), so all 43 were chased the same way: assembled, grouped,
and compared by ANI with the type strains, with the nearest named genomes and with each other.

**Sixteen labels in the reference set were changed on this evidence and three genomes were removed:**
`GCA_900095155.1` is now carried as *Brucella* sp. instead of *B. inopinata*, four genomes that were
*Brucella* sp. now carry the names *Ochrobactrum teleogrylli* and *O. chromiisoli*, eleven more carry
the name of the *Brucella* species whose type strain they match, and three partial genomes are out of
the set, which now holds 429 — see [What was changed](#what-was-changed). What the evidence would
support and was left alone is under
[What was not changed](#what-was-not-changed). Everything between here and those two sections describes
the sweep as it was measured, before any relabel: with them, 41 runs are reported as *Brucella* sp., not
43.

| Verdict | Lineages | Runs |
| --- | --- | --- |
| A named species the set carries only under *Brucella* sp. | *Ochrobactrum teleogrylli* | 3 |
| A lineage with a published name that is not validly published | "*B. nosferati*", the vampire-bat lineage | 22 |
| Unnamed lineages, each already represented in the set | eleven | 18 |
| Within-species variation of a named *Brucella* species | none | 0 |

## The candidates

[`unnamed_lineages/candidates.tsv`](unnamed_lineages/candidates.tsv) has one row per run;
[`unnamed_lineages/make_candidates.py`](unnamed_lineages/make_candidates.py) rebuilds the list from the
sweep output, which is not shipped.

All 43 have a SKESA assembly. Their median is 3.26 Mb in 37 contigs, and 39 are "clean and right-sized"
(at most 150 contigs, within 0.5 Mb of 3.3 Mb). The four that fail are not four bad assemblies: three are
former *Ochrobactrum* genomes of 4.9–5.4 Mb, which is the right size for what they are, and only
`SRR33001687` (230 contigs, from 462,642 reads) is a shallow library.

**The premise that these lineages have no good reference does not hold for most of them.** 37 of the 43
sit within 0.0006 of a genome already in the set, and 40 within 0.0016. They are called *Brucella* sp.
because that reference is itself unnamed, which is what the set is built to do. Only the three former
*Ochrobactrum* runs are far from everything (0.0077, 0.0137, 0.0200).

By closest reference the 43 are: 22 on `GCA_030157885.1`; 3 each on `GCA_017797885.1` and
`GCA_024970695.1`; 2 each on `GCA_000177135.1`, `GCA_000370945.1`, `GCA_014084005.1` and
`GCA_040372265.1`; and one each on seven others. (The tally this work started from had 2 on
`GCA_030157885.1`. It is 22.)

**Independent libraries are fewer than runs.** Several clusters are one strain sequenced more than once,
or reads of the very strain that is the reference, and those corroborate nothing:

* `SRR642174` and `SRR647550` are one BioSample, strain 63/311, which is also the reference.
* `ERR775238` carries the sample alias `BCCN_84_3`, so it is the same dog isolate as `SRR5927194`.
* `SRR4038983` and `SRR13170268` are two laboratories' reads of the one strain BO2.
* `SRR9620238`, `SRR12630907`, `SRR28969979`, `SRR14074356` and `SRR19147302` are reads of strains 2280,
  6810, CVUAS_1139.3, 458 and bbatCR03, each of which is the reference it matches.

## What ANI can and cannot decide here

Every ANI below is fastANI 1.33 on assemblies; where two genomes were compared in both directions the
mean is given. Genome-to-genome Mash distances are at 10,000 hashes, read-to-reference distances are the
sweep's own at 1,000.

In the former *Ochrobactrum* half of the clade, ANI to the type strain decides species, as it did in
[`mislabelled_records.md`](mislabelled_records.md). **In the classical half it decides nothing**, and the
measurements say so directly ([`unnamed_lineages/lineage_matrix.tsv`](unnamed_lineages/lineage_matrix.tsv),
27 genomes all against all):

| Comparison | ANI |
| --- | --- |
| Named species of the classical core, type strain to type strain | 99.53–99.89% |
| *B. inopinata* BO1 to each of those | 97.57–97.70% |
| *B. vulpis* F60 to every other genome, BO1 included | 97.17–97.63% |
| The ten unnamed early-diverging lineages, lineage to lineage | 97.42–98.32% |

Every *Brucella* of the classical clade, named or not, clears 95% against every type strain in it. A
candidate there cannot be assigned to a species by ANI, and it cannot be excluded from one. What ANI and
distance can still show is **relative**: whether a lineage is as far from its nearest named species as
the named species are from each other. That is the criterion that separated *B. papionis*, and it is the
one used for the classical clade below.

## A named species: *Ochrobactrum teleogrylli*

`SRR12605656`, `SRR25828924` and `SRR25828932` are one species, and it has a name — but the name is in
genus *Ochrobactrum*, which NCBI files outside taxon 234, so the collection the reference set was curated
from never contained its type strain. All 126 GenBank assemblies under NCBI taxon 528 were downloaded on
2026-11-12 and compared ([`unnamed_lineages/teleogrylli_ani.tsv`](unnamed_lineages/teleogrylli_ani.tsv)):

| Run | BioSample | Study | Deposited | ANI to its own type | ANI to *O. teleogrylli* (CGMCC 1.13984) | ANI to *O. soli* (BO-7) | Verdict |
| --- | --- | --- | --- | --- | --- | --- | --- |
| `SRR12605656` | `SAMN16077189` | PRJNA662158 | *B. haematophila* | 89.86% (CIP 109452) | **97.99%** | 97.87% | *O. teleogrylli* |
| `SRR25828924` | `SAMN33797214` | PRJNA945449 | *B. anthropi* | 83.00% (ATCC 49188) | 98.14% | **99.05%** | *O. teleogrylli* |
| `SRR25828932` | `SAMN33797175` | PRJNA945449 | *B. anthropi* | 83.03% (ATCC 49188) | 98.14% | **98.95%** | *O. teleogrylli* |

Neither deposited label survives: all three are 8 to 16 ANI points nearer these type strains than their
own. Status: **to report**. Letters to both submitting groups and to the NCBI BioSample team are drafted
in [`correspondence/`](correspondence/README.md) and have not been sent; the two-way ANI against every
deposit of each type strain behind them is
[`unnamed_lineages/teleogrylli_readsets_type_ani.tsv`](unnamed_lineages/teleogrylli_readsets_type_ani.tsv).

*O. teleogrylli* and *O. soli* are one species by the same criterion — their type strains are **98.16%**
apart, and the two deposits of the *teleogrylli* type (LCB8, CGMCC 1.13984) agree at 99.99%. LPSN, read on
2026-11-12, gives *O. teleogrylli* Hu *et al.* 2020 as validly published in IJSEM in 2020 and *O. soli*
Choi *et al.* as effectively published in 2020 but validated only in 2024 (Validation List no. 216), so
*teleogrylli* has priority. LPSN lists both as orphaned species and has no *Brucella* combination for
either.

The set already holds three genomes of this species, all labelled *Brucella* sp.: `GCA_030063905.1` (NM4,
99.17% to the *soli* type), `GCA_040372265.1` (NBRC 113783, 98.99%) and `GCA_040391195.1` (98.90%, though
it is a 2.1 Mb partial genome with 636 of 686 fragments aligned). That is why these runs are reported as
*Brucella* sp. and not as a wrong named species.

Their read distances are large because the species is diverse, not because a reference is missing: its
members here are 97.6–99.5% ANI apart. Adding the type strain would give the species a name in the set
but would bring `SRR12605656` no closer — it is 97.99% from the type against 97.85% from NM4.

This replaces the earlier reading in `mislabelled_records.md`, which held that the submitters of these
three were probably right and the reference side was too thin to say.

## A lineage with a published but not validly published name: "*B. nosferati*"

Twenty-two runs land on `GCA_030157885.1` (*Brucella* sp. bbatCR03): twenty isolates from one colony of
common vampire bats in Costa Rica (PRJNA836284, 2020–2021) and two libraries of BCCN 84-3, from a dog in
Costa Rica in 1984. So there are **two independent sources 36 years apart**, not 22.

| Evidence | Result |
| --- | --- |
| Bat isolates to each other, assemblies | 0.00000–0.00003 |
| Bat isolates to the 1984 dog isolate | 0.00018–0.00030 |
| All 22 runs, nine-locus profile | `26-2-41-2-22-3-23-21-33`, no known ST |
| ANI to the nearest type strain | 99.73% *B. microti* CCM 4915; 99.51–99.71% to the whole classical core |
| bbatCR03 to its nearest named species, genome to genome | 0.00211 *B. microti*, 0.00235 *B. ceti*, 0.00238 *B. amazoniensis* |
| The same measure for named species | 0.00131 *ceti*–*microti*, 0.00147 *pinnipedialis*–*ceti*, 0.00153 *amazoniensis*–*microti*, 0.00200 *papionis*–*microti* |

It is further from every named species than *B. papionis*, *B. ceti*, *B. pinnipedialis* and
*B. amazoniensis* each are from their nearest neighbour, so on the relative criterion it is a lineage of
species rank.

It has been given a name. Hernández-Mora *et al.*, mSphere 2023
([doi:10.1128/msphere.00061-23](https://doi.org/10.1128/msphere.00061-23)) describe *Brucella nosferati*
sp. nov. from these bats, and their abstract places it as the agent of "a reported canine brucellosis
case", which fits BCCN 84-3. **The name is not validly published**: LPSN lists it in quotation marks with
the note that the taxon "lacks a discernible description (protologue)", NCBI Taxonomy has no entry for
it, and `GCA_030157885.1` is still *Brucella* sp. bbatCR03 there.

So this is not the *B. papionis* situation. That was a validly published species whose only genome sat
under an unnamed label. This is an unnamed-in-the-archives lineage whose reference is already in the set
and already catches all 22 runs, 18 of them at a distance of zero.

## Unnamed lineages, each already represented

None of these matches a named species on the relative criterion, each is as distinct from the others as
*B. inopinata* and *B. vulpis* are, and each already has a representative in the set. Nothing needs
adding.

| Lineage, and its reference in the set | Runs | Independent isolates among them | ST | Read distance | Nearest named species, genome to genome |
| --- | --- | --- | --- | --- | --- |
| 63/311, `GCA_000370945.1` | 2 | none: one BioSample, and it is the reference strain | 47 | 0.00017 | 0.00172 *B. microti*, 0.00175 *B. pinnipedialis* |
| 1315 / 2594, `GCA_024970695.1` | 3 | 3, amphibians from California, Massachusetts and Florida, 2018–2022; the reference is from a frog in Vienna | new | 0.00005–0.00012 | 0.0178 *B. pinnipedialis* |
| 458, `GCA_017797885.1` | 3 | 1 beyond the reference strain: two Wisconsin amphibian isolates 0.00001 apart, counted as one | 76 | 0.00010; 0.00144–0.00150 | 0.0169 a genome labelled *inopinata* |
| BO3 / B13-0095, `GCA_014084005.1` | 2 | 2: a patient in France, 2019, and a frog in Texas, 2010 | 80 | 0.00005–0.00029 | 0.0189 a genome labelled *inopinata* |
| BO2, `GCA_000177135.1` | 2 | none: one strain, two laboratories | new | 0.00007–0.00019 | 0.0161 *B. inopinata* |
| 09RB8918, `GCA_009664935.1` | 1 | 1, an amphibian in California, 2017 | 65 | 0.00106 | 0.0176 a genome labelled *inopinata* |
| 191011898, `GCA_903131625.1` | 1 | 1, a marine toad in Michigan, 2020, submitted as *B. inopinata* | new | 0.00043 | 0.0176 a genome labelled *inopinata* |
| NF 2653 / 83/13, `GCA_050410765.1` | 1 | none: strain NF 2653, of which an assembly exists | 50 | 0.00007 | 0.0207 *B. pinnipedialis* |
| 2280, `GCA_009601725.1` | 1 | none: the reference strain | 85 | 0.00014 | 0.0182 *B. inopinata* |
| 6810, `GCA_014495905.1` | 1 | none: the reference strain | 100 | 0.00007 | 0.0201 *B. inopinata* |
| CVUAS_1139.3, `GCA_050600715.1` | 1 | none: the reference strain | new | 0.00005 | 0.0190 *B. inopinata* |

PubMLST records STs 47, 50, 65, 76, 80, 85 and 100 as *Brucella* sp. in every isolate that carries them,
so the second method agrees these are unnamed. All 43 calls are reported as plain `MASH`.

Three of these are worth a sentence each.

**1315 / 2594 is the best-corroborated unnamed lineage in the sweep.** Five isolates from two continents
over seven years — two Austrian assemblies and three American read sets — sit within 0.0002 of each other
with one new nine-locus profile, `28-29-42-22-24-25-25-24-36`. It is 97.53–97.99% from every other genome
in the matrix and nearer the classical core than the other early-diverging lineages are. It is a
candidate for a species description, by someone with the strains.

**The 458 lineage has a second branch.** The two Wisconsin isolates share ST 76 with strain 458 and are
99.92–99.94% ANI from it, but their assemblies are 0.0016 from the reference and their reads match at
0.0014–0.0015, past the 0.001 where the sweep attaches a loose-match note. See below for why that is left
alone.

**09RB8918 and 191011898 are two branches of one group**, 99.43% ANI and 0.0059 apart. Both are in the
set, and each candidate lands on its own branch.

## Two things found on the way

Neither concerns the 43 candidates directly; both came out of the same measurements.

**A genome the set labels *B. inopinata* is not nearer the type strain than the unnamed lineages are.**
`GCA_900095155.1` (strain 141012304) is 97.87% ANI and 0.0212 from BO1. The unnamed BO2, 2280 and BO3
references are 98.24%, 98.08% and 98.01% from BO1, so three genomes the set calls *Brucella* sp. are
closer to the *inopinata* type than a genome it calls *inopinata*. The third *inopinata* genome,
`GCA_030270765.1`, is a real one: 99.88% and 0.0017 from BO1. The label had a consequence in the sweep:
`SRR12224742`, submitted as *Brucella* sp. DSM 103976, was reported as *B. inopinata* at 0.00012 because
`GCA_900095155.1` is what it matches. The genome has since been relabelled; see
[What was changed](#what-was-changed). `SRR31481153`, submitted as *B. inopinata*, is the mirror image —
97.84% from BO1 and 99.98% from the unnamed 191011898. "*inopinata*" is evidently being used in the
archive for early-diverging *Brucella* generally, and the set has inherited one instance of that.

**19 of the set's 25 unnamed former-*Ochrobactrum* references are at or above 95% ANI to a type strain**
([`unnamed_lineages/unnamed_references_vs_types.tsv`](unnamed_lineages/unnamed_references_vs_types.tsv)):
14 to a named *Brucella* species, the three *O. teleogrylli* genomes above, and `GCA_039674265.1` and
`GCA_039674445.1` at 98.5% to the type of *Ochrobactrum chromiisoli*. A read set landing on one of them
is reported as *Brucella* sp. although its species has a name. None of the 4,024 public runs does, so
this cost nothing in the sweep; it is recorded because it is the same cause as the two cutoffs described
under "A note on our own cutoffs" in `mislabelled_records.md` — an absolute distance of 0.004 does not
describe species whose members are 0.02 apart.

## What the evidence does not settle

* **Whether the bat lineage should be called *B. nosferati*.** The genomes say it is a distinct lineage
  of species rank by the clade's own spacing. Whether the name stands is nomenclature, and today it does
  not. The paper itself could not be read from here (the publisher refused the request), so which strain
  it designates as type, and whether bbatCR03 is that strain, is not verified; only the abstract and the
  LPSN record were.
* **Whether any early-diverging lineage is a species.** They are as far apart as *B. inopinata* and
  *B. vulpis*, both of which are validly published, but LPSN gives those two the taxonomic status
  "synonym", and the whole classical clade is one species by the 95% criterion. "As distinct as a named
  species" is the most the data supports.
* **Whether the 458 lineage wants a second representative.** 0.0016 is a tenth of the smallest gap
  between early-diverging lineages (0.0154), and it is also wider than the gap between *B. ceti* and
  *B. microti* (0.0013). Which yardstick applies inside a lineage of three isolates cannot be said from
  three isolates. There is also nothing to add: BioProject PRJNA903886 has no assembly in GenBank, and
  the set takes accessioned genomes only.
* **Whether *O. soli* is a synonym of *O. teleogrylli*.** 98.16% between the type strains says one
  species; nobody has published that, and LPSN lists no synonymy. The three runs are assigned to the
  senior name on that ANI, which is this note's inference.
* **Independence inside PRJNA903886.** Six candidates come from that one submission, and its two
  Wisconsin isolates are 0.00001 apart. They are counted as one source here; the metadata does not say
  whether they are one animal.
* **The assemblies were built from reads subsampled to 100x and are unpolished.** That is ample for ANI
  and for the distances quoted, and none of the verdicts rests on a margin an assembly error could close.

## What was changed

Sixteen labels and three removals, in five steps, set out below in the order they were made. Each
relabel is a row of `brucellaid/data/references_extended.tsv` and a `RELABEL` row in
`scripts/extended_references_curation.tsv`, and needs no new sketch: a label is a row of the table. Each
removal is an `EXCLUDE` row and a rebuilt sketch. The set now holds 429 genomes: 30 named *Brucella*
species, two *Ochrobactrum* species in four genomes, and 31 unnamed genomes.

### `GCA_900095155.1`, from *B. inopinata* to *Brucella* sp.

The set now holds two *B. inopinata* genomes, BO1 and `GCA_030270765.1`.

What it moves was measured before it was made:

| Population | Samples whose call changes |
| --- | --- |
| The 2,022 assemblies of the source collection | one, the genome itself. No other assembly is within 0.005 of it, and its nearest genome in the set is 0.0158 away, so no arbitration between species involves it. |
| The 4,024 public read sets | one, `SRR12224742`. Re-run against the relabelled set it reports *Brucella* sp. with the same reference, distance (0.000119), shared hashes (995 of 1000) and ST 86 as before. |
| The figures `scripts/score_public_sweep.py` and `scripts/recalibrate_loose_distance.py` derive | none. Both print the same output before and after; the run's submitter named no species, so it was never scored right or wrong. |

**What this relabel does not claim.** It does not say `GCA_900095155.1` is mislabelled in NCBI, and it is
not in `mislabelled_records.md`. ANI cannot exclude a classical-clade genome from *B. inopinata*, since
everything there clears 95% against BO1. The claim is narrower: the set should not call one
early-diverging lineage *inopinata* while calling three lineages nearer the type strain *Brucella* sp.
ST 86 does not argue otherwise — PubMLST has three isolates of it, two recorded as *Brucella* sp. and one
as *B. inopinata*.

### Five genomes, from *Brucella* sp. to *Ochrobactrum teleogrylli* and *O. chromiisoli*

| Genome | Strain | Now | ANI to the type strain |
| --- | --- | --- | --- |
| `GCA_030063905.1` | NM4 | *O. teleogrylli* | 99.17% *O. soli* BO-7, 98.15% *O. teleogrylli* CGMCC 1.13984 |
| `GCA_040372265.1` | NBRC 113783 | *O. teleogrylli* | 98.99%, 98.16% |
| `GCA_040391195.1` | — | *O. teleogrylli*, then removed (below) | 98.90%, 98.53%, on 636 and 629 of 686 fragments |
| `GCA_039674265.1` | TWI559 | *O. chromiisoli* | 98.52% *O. chromiisoli* YY2X |
| `GCA_039674445.1` | TWI432 | *O. chromiisoli* | 98.47% |

The alternative considered for the three *teleogrylli* genomes was removing them, since the species is
outside NCBI's genus *Brucella*. The sweep's own distances rule that out: without them the best match for
`SRR25828924`, `SRR25828932` and `SRR12605656` is 94, 93 and 95 of 1000 shared hashes, under the 150
needed to name anything, so three libraries of a species nested in the former *Ochrobactrum* group would
come back as not *Brucella* at all.

*O. chromiisoli* Yang *et al.* 2024 is validly published and, like *O. teleogrylli*, has no *Brucella*
combination (LPSN, 2026-11-12). Its type strain is under 90% ANI from every other type strain of the
clade, so there is no synonymy to weigh. The two genomes were relabelled with the other three so that the
set does not name one such species and leave the other unnamed.

**These are the only names in the set outside genus *Brucella*.** They are carried as published because
no other name exists. A sample matching one of these genomes is reported as *Ochrobactrum teleogrylli* or
*Ochrobactrum chromiisoli*.

| Population | Samples whose call changes |
| --- | --- |
| The 4,024 public read sets | three: `SRR12605656`, `SRR25828924` and `SRR25828932`, each re-run and each reporting *O. teleogrylli* with the reference, distance, shared hashes and alleles it had. No run lands on a *chromiisoli* genome. The only other runs with one of the five at or near the top are unidentified ones sharing 0 to 8 hashes with everything. |
| The 2,022 assemblies, as simulated reads | six, every one labelled *Brucella* sp. in NCBI: the five genomes and `GCA_033799005.1`, a second deposit of NBRC 113783. All 95 unnamed samples were re-run: 50 are reported as *Brucella* sp., 43 under a name and 2 as `ND`, and no distance moved. No sample of a named species has one of the five as its best match or within the close-match margin of it. |
| The figures `scripts/score_public_sweep.py` derives | one line: the three runs are tallied under *O. teleogrylli* instead of *Brucella* sp. among the 89 the vSNP set cannot name. Every count is the same. `scripts/recalibrate_loose_distance.py` prints the same output. |

Re-running the unnamed samples showed that a sentence on the wiki's validation page was stale before any
of this: it gave them as 53 reported *Brucella* sp. and 40 named, where the full run against the
432-genome set had measured 56 and 37. It is corrected there.

### `GCA_040391195.1`, removed

It was relabelled with the other four and then taken out. It is *O. teleogrylli* by ANI, but it is
2.1 Mb of a species of about 5 Mb, and a reference holding two fifths of its genome cannot be matched
closely by a complete library of its own species: the three *O. teleogrylli* runs share 301 to 362 of
1000 hashes with it against 489 to 741 with the genome they do match. The two complete genomes carry the
species.

| Check | Result |
| --- | --- |
| The rebuilt sketch against the one it replaces | 431 genomes, each with the same length and the same 1000 hashes as before; `GCA_040391195.1` is the only difference |
| The 4,024 public read sets | none changes. No run had it as its best match, and the only runs with it near the top are the three above, where it ranked third, and unidentified runs sharing 0 to 8 hashes with everything. The three were run against the new sketch and are identical in every column. |
| The 2,022 assemblies, as simulated reads | one changes, its own: still reported as *O. teleogrylli*, now against `GCA_040372265.1` at 0.031 and 353 of 1000 hashes with a loose-match note, where it matched itself at 0.0003. The 95 unnamed samples are 50, 43 and 2 as before, eight of the 43 now with a note. |
| Figures that count neighbours inside the close-match margin | unchanged, recomputed: 38 references have a second species within the margin, the densest case is 15 and the 99th percentile 12. Its nearest genome in the set was 0.031 away, so it was in nobody's margin. |

A distance between a sample and a reference does not depend on what else the sketch holds, so a removal
can only move a sample that had the removed genome as its best match or inside the margin of it. That is
why two populations of thousands can be cleared by looking for it in their hit lists rather than by
running them again.

### Thirteen genomes, from *Brucella* sp. to a named *Brucella* species, two of them then removed

These are the unnamed former-*Ochrobactrum* references that clear 95% ANI against a type strain, from
[Two things found on the way](#two-things-found-on-the-way). ANI was measured in both directions
([`unnamed_lineages/unnamed_references_two_way_ani.tsv`](unnamed_lineages/unnamed_references_two_way_ani.tsv));
the figure after the slash is the type strain as query.

| Genome | Strain | Now | ANI to the type strain |
| --- | --- | --- | --- |
| `GCA_048799565.1` | — | *B. tritici* | 99.34 / 99.35% DSM 13340 |
| `GCA_025908475.1` | MAB-22 | *B. anthropi* | 98.20 / 98.21% *anthropi* ATCC 49188; 97.55% *lupini*, 95.67% *cytisi* |
| `GCA_026014005.1` | JSBI001 | *B. anthropi* | 98.99 / 99.00% *lupini* CB1; 97.21% *anthropi*, 95.75% *cytisi* |
| `GCA_040370055.1` | NBRC 13694 | *B. anthropi* | 98.94 / 98.94% *lupini* CB1; 97.49% *anthropi*, 95.77% *cytisi* |
| `GCA_052246815.1` | RRSP16 | *B. intermedia* | 97.79 / 97.82% *ciceri* DSM 22292; 97.48 / 97.57% *intermedia* CIP 105838 |
| `GCA_040371715.1` | NBRC 14130 | *B. intermedia* | 97.47 / 97.52% *ciceri*; 97.39 / 97.44% *intermedia* |
| `GCA_031987745.1` | — | *B. haematophila* | 97.42 / 97.33% CIP 109452 |
| `GCA_032085995.1` | — | *B. pseudogrignonensis*, then removed (below) | 98.05 / 97.73% CIP 109451 |
| `GCA_032066345.1` | — | *B. pseudogrignonensis* | 97.53 / 97.52% |
| `GCA_032007605.1` | — | *B. pseudogrignonensis* | 97.41 / 97.36% |
| `GCA_032114075.1` | — | *B. pseudogrignonensis* | 96.80 / 96.72% |
| `GCA_032104425.1` | — | *B. pseudogrignonensis*, then removed (below) | 96.45 / 95.62% |
| `GCA_040369775.1` | NBRC 12953 | *B. pseudogrignonensis* | 96.18 / 96.22% |

**Four of the thirteen take a senior name and not their nearest type strain's.** Two of the *anthropi*
genomes are nearest the *lupini* type and both *intermedia* genomes are nearest the *ciceri* type.
*B. anthropi*, *B. lupini* and *B. cytisi* are one species by the 95% criterion, and so are
*B. intermedia* and *B. ciceri*; inside such a group the senior name has priority, which is the rule
already applied to `GCA_059995225.1` and `GCA_049065255.1` in
[`mislabelled_records.md`](mislabelled_records.md). The set agrees with it independently: the nearest
named genomes to all four are *anthropi* and *intermedia* ones, at 0.0050 to 0.0122.

**Two of the six *pseudogrignonensis* genomes are the weakest evidence here.** `GCA_032104425.1` and
`GCA_040369775.1` are a sub-lineage of their own, 0.0162 from each other and 0.024 or more from any other
genome of the species, at 96.2–96.5% from the type. The first is a 2,927-contig assembly of which only
452 fragments could be compared; the second is a 21-contig assembly that gives the same answer in both
directions, and it is what the pair rests on. The same species was assigned at 96.31% and 96.81% in
`mislabelled_records.md`.

**One was left unnamed.** `GCA_054871705.1` (LJL56) is 95.23% from the *B. pecoris* type strain and
95.22% the other way, and 0.0455 from every *pecoris* genome in the set. That clears the criterion by a
fifth of a point, which is inside what the method can resolve, so it stays *Brucella* sp.

| Population | Samples whose call changes |
| --- | --- |
| The 4,024 public read sets | none. No identified run has any of the thirteen as its best match or within the close-match margin of it. |
| The 2,022 assemblies, as simulated reads | thirteen, their own, every one labelled *Brucella* sp. in NCBI. All 95 unnamed samples were re-run: 37 are reported as *Brucella* sp., 56 under a name and 2 as `ND`, and no distance moved. |
| Genome against genome, a second species inside the close-match margin | **33 of the references across 10 species pairs, where it was 38 across 14.** Four of the fourteen pairs were a named species against one of its own unnamed genomes (*anthropi*, *ciceri*, *haematophila* and *pseudogrignonensis*, each paired with *Brucella* sp.), and five references are no longer counted. The densest case is still 15. |

### `GCA_032085995.1` and `GCA_032104425.1`, removed

Two of the thirteen were partial genomes of *B. pseudogrignonensis*, a species of about 5 Mb the set
holds 29 other genomes of: 3.2 Mb in 488 contigs, and 3.7 Mb in 2,927 contigs. They were named with the
rest and then taken out, for the reason `GCA_040391195.1` was. The sub-lineage `GCA_032104425.1`
belonged to stays in the set as `GCA_040369775.1`, the 21-contig assembly 0.0162 from it.

| Check | Result |
| --- | --- |
| The rebuilt sketch against the one it replaces | 429 genomes, each with the same length and the same 1000 hashes as before; the two removed genomes are the only difference |
| The 4,024 public read sets | none changes. No identified run has either as its best match or within the close-match margin of it. |
| The 2,022 assemblies, as simulated reads | two change, their own, and neither changes species: `GCA_032085995.1` is *B. pseudogrignonensis* against `GCA_062023071.1` at 0.0201 and 488 of 1000 hashes, and `GCA_032104425.1` against `GCA_040369775.1` at 0.0170 and 538, each with a loose-match note. The 95 unnamed samples are 37, 56 and 2 as before, ten of the 56 now with a note. |
| Figures that count neighbours inside the close-match margin | unchanged, recomputed over the 429: 33 references with a second species in reach across 10 pairs, a densest case of 15 and a 99th percentile of 12 |

`GCA_031987745.1`, now *B. haematophila*, is the one fragmented genome left among the eleven: 4.7 Mb in
786 contigs, of a species of about 5.5 Mb, and 84.5% complete by CheckM. It is one of only four genomes
of that species in the set, so it stays; whether 85% is whole enough is a judgement, not a measurement.

## What was not changed

A reference's label decides what a sample is called, so each of these is a release-level decision and
none was made here.

| Change | Evidence | What it would do |
| --- | --- | --- |
| Add the *O. teleogrylli* type strain `GCA_042681285.1` | It would anchor the name on type material | No run changes: `SRR12605656` is 97.99% from the type against 97.85% from NM4. It needs the sketch rebuilt. |
| Label `GCA_030157885.1` as "*B. nosferati*" | A lineage of species rank with a published name | 22 runs would get that name. The set would then carry a name NCBI does not have. *B. amazoniensis* is a partial precedent: LPSN has no entry for it either, but NCBI has a taxon. |
| Name `GCA_054871705.1` as *B. pecoris* | 95.23% to the type strain, 95.22% the other way | No run of the sweep changes. It is too close to the boundary to call. |

## Reproducing the evidence

```bash
export PATH=/home/bioinfo/miniconda3/envs/brucellaid/bin:$PATH

# the candidate list, from the sweep output and the assemblies
python3 -I curation/unnamed_lineages/make_candidates.py > candidates_raw.tsv

# distances between the assemblies, and to all 2,022 assemblies of the source collection
mash sketch -k 21 -s 10000 -l assemblies.txt -o cand
mash dist cand.msh cand.msh > cand_vs_cand.tsv
mash dist all2022.msh cand.msh > cand_vs_2022.tsv

# ANI, in the fastani conda environment (fastANI 1.33)
fastANI --ql assemblies.txt --rl panel.txt -t 48 -o cand_vs_panel.tsv
```

The raw fastANI and Mash output, the sketches, the 126 *Ochrobactrum* assemblies and the scripts that
turned them into the tables below were kept at `/media/8tb/analyses/brucellaid_unnamed_lineages/`, which
is not shipped.

The panel was the type strain of every species of the clade, every genome of *B. pinnipedialis*,
*B. microti*, *B. inopinata*, *B. vulpis*, *B. amazoniensis* and *B. papionis*, all 94 genomes NCBI labels
*Brucella* sp., and the candidates themselves. `GCA_000662015.2` was left out: it is the swapped record
that carries the BO1 label on a *suis*/*canis* genome.

| File in [`unnamed_lineages/`](unnamed_lineages/) | Holds |
| --- | --- |
| `candidates.tsv` | the 43 runs: lineage, BioSample, study, host, the sweep's call, assembly size, ANI to the reference and to the best type strain |
| `candidates_ani.tsv` | each candidate against every type strain and named genome of the panel, and every unnamed genome at 99% or above |
| `lineage_matrix.tsv` | ANI and Mash distance, all against all, for 27 type strains and lineage representatives |
| `teleogrylli_ani.tsv` | the three former *Ochrobactrum* runs and the set's three genomes of that species against the *Ochrobactrum* type strains |
| `teleogrylli_readsets_type_ani.tsv` | the three runs against every deposit of the *O. teleogrylli*, *O. soli*, *B. haematophila* and *B. anthropi* type strains, in both directions: the evidence the letters quote |
| `unnamed_references_vs_types.tsv` | the set's 25 unnamed former-*Ochrobactrum* references against the type strains, as they stood before any relabel |
| `unnamed_references_two_way_ani.tsv` | the fourteen of those that clear 95% to a *Brucella* type strain, in both directions, with what was decided |
| `make_candidates.py` | rebuilds the candidate list |
