# Correspondence

One message per recipient, plain text, ready to send. None carries a `To:` line: neither ENA nor NCBI
publishes submitter email addresses, so the recipient has to be chosen per record — the submitting
organisation, the corresponding author of an associated paper, or the archive itself.

There are two kinds of file here. The `archive_*` letters are addressed to the **curation teams** and
consolidate every record in that archive into one request — use these if you would rather go through the
archive than chase individual submitters. The rest are addressed to the **submitters**, one per
submitting group, and say "your records"; they are not interchangeable with the archive letters.

| To the archives | Records | Status |
| --- | --- | --- |
| `archive_ena_2026-11.txt` | 13 BioSamples to change, 11 to annotate, 1 flagged as a probable mixture | **sent 2026-11-07** via the [ENA support form](https://www.ebi.ac.uk/ena/browser/support) |
| `archive_ncbi_2026-11.txt` | 5 BioSamples to change, 10 to annotate, 3 explicitly needing no action | **sent 2026-11-07** to `biosamplehelp@ncbi.nlm.nih.gov` |
| `archive_ena_followup_2026-11.txt` | `SAMEA114240991`, resolved by type-strain ANI after the first message | **sent 2026-11-07** via the ENA support form |
| `archive_ncbi_followup_2026-11.txt` | `SAMN07581394`, `SAMN13812480`, same | **sent 2026-11-07** to `biosamplehelp@ncbi.nlm.nih.gov` |
| `archive_ncbi_followup2_2026-11.txt` | `SAMN16077189`, `SAMN33797214`, `SAMN33797175`, all *Ochrobactrum teleogrylli* by type-strain ANI | **draft, not sent** — for `biosamplehelp@ncbi.nlm.nih.gov` |

| To the submitters | Records | Submitter | Status |
| --- | --- | --- | --- |
| `genbank_2026-11.txt` | 5 assemblies | GenBank | **sent 2026-11-07** |
| `prjeb30030_2026-11.txt` | 11 BioSamples | Instituto Nacional de Saúde Dr. Ricardo Jorge | **sent 2026-11-07** |
| `prjeb4782_2026-11.txt` | 3 BioSamples + 10 runs | Wellcome Sanger Institute | **sent 2026-11-07** |
| `broad_2026-11.txt` | 2 BioSamples + 8 runs | Broad Institute | **sent 2026-11-07** |
| `single_prjeb22377.txt` | `ERR3218177` | Wellcome Sanger Institute | **sent 2026-11-07** |
| `single_prjna649281.txt` | `SRR31560207` | University of Pretoria | **sent 2026-11-07** |
| `single_prjna610713.txt` | `SRR11526759` | Sardar Vallabhbhai Patel Univ. of Agriculture and Technology | **sent 2026-11-07** |
| `single_prjna1183633.txt` | `SRR31357708` | Institute of Genetics and Developmental Biology | **sent 2026-11-07** |
| `single_prjna1290416.txt` | `SRR35797377` | Shandong Center for Disease Control and Prevention | **sent 2026-11-07** — **not** a correction request |
| `single_prjna945449.txt` | `SRR25828922` | NIAID | **sent 2026-11-07** |
| `single_prjna945449_followup.txt` | `SRR25828924`, `SRR25828932` | NIAID | **draft, not sent** — a second letter to the same group |
| `single_prjna662158.txt` | `SRR12605656` | University of Chinese Academy of Sciences | **draft, not sent** |
| `single_prjeb59403.txt` | `ERR11807265` | Robert Koch Institut | **draft, not sent** — written after ENA's reply, below |

`SRR24420454` (PRJNA966239) gets no message: its library holds a third of a *Brucella* genome at 0.5× and
nothing else, so there is nothing to report beyond insufficient depth.

## How a correction actually gets made

Neither archive lets a third party edit someone else's record, so each message offers the route rather
than assuming the recipient knows it.

* **NCBI** (SRR/SAMN records): organism changes on a BioSample go through `biosamplehelp@ncbi.nlm.nih.gov`,
  with `pd-help@ncbi.nlm.nih.gov` for pathogen data. NCBI notes it often cannot reach the original
  submitter, so the help desk may act directly.
* **ENA** (ERR/SAMEA records): no third-party error channel. The routes are the
  [support form](https://www.ebi.ac.uk/ena/browser/support) and the ELIXIR Clearinghouse, which exists for
  third-party curation of records one did not submit.

## ENA's reply: corrections go through the submitters

ENA answered the two `archive_ena_*` letters (received by 2026-12-01): they will not change the organism
of a record on a third party's word, and the letters have to go to the submitters of the wrongly named
records. So for ENA the per-submitter letters are the route that can actually produce a correction, and
the archive letters stand as a record of the report.

Every ENA record in those two letters already had a submitter letter sent on 2026-11-07 except one:
`SAMEA114240991` (`ERR11807265`, PRJEB59403), which was resolved after the first message and went only to
ENA. `single_prjeb59403.txt` is its submitter letter, to the Robert Koch Institut. With it, every
wrongly named ENA record has been, or is about to be, put to its submitter:

* PRJEB30030, 11 BioSamples: `prjeb30030_2026-11.txt`
* PRJEB4782, 3 BioSamples and 10 runs: `prjeb4782_2026-11.txt`
* PRJEB22377, `ERR3218177`: `single_prjeb22377.txt`
* PRJEB59403, `ERR11807265`: `single_prjeb59403.txt`

## Two messages that are not what they look like

* `single_prjna610713.txt` — the submitter's own project title already says *B. melitensis*; only the
  run's organism field says *abortus*, and our reading agrees with their title. It also flags that
  "strain 2308" is conventionally *B. abortus* 2308, which only their records can settle.
* `single_prjna1290416.txt` — their species is **correct**. The library is mixed, which is why
  sketch-based tools report the run as not identified, and the message explains that rather than asking
  for anything.

## Three drafts of 2026-11-13

`archive_ncbi_followup2_2026-11.txt`, `single_prjna945449_followup.txt` and `single_prjna662158.txt`
cover the three read sets that `../unnamed_lineages.md` resolved to *Ochrobactrum teleogrylli*. They have
**not been sent**, so unlike every other letter here they can still be edited. One choice in them is a
judgement worth a second look before they go: they propose *O. teleogrylli* for all three, on the reading
that it and *O. soli* are one species with *teleogrylli* the senior name. Nobody has published that
synonymy, NCBI holds the two as separate taxa, and the two NIAID isolates are nearer the *O. soli* type
strain (99.0% against 98.1%). Each letter says so and offers *O. soli* as the alternative. Once a draft
is sent, mark it here with the date and route, and it becomes as fixed as the others.

## Every letter sent so far is kept verbatim

The first fourteen went out on 2026-11-07: the five archive and GenBank letters first, then the nine
per-submitter ones. Three of the first five describe a "431-genome reference set", because the set was 431
when they went and is 432 now; the nine that went later were corrected to 432 before they were sent. The
earlier three are left exactly as sent, because that is what their recipients hold.

Do not "fix" a figure in any of these files. They are a record of what was sent, not a description of the
current reference set, and `../mislabelled_records.md` records the date each one went.
