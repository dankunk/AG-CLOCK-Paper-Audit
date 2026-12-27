# Post-publication audit: Liu et al. (2024), "Silencing the rhythm gene AgCLK-1 reduced feeding of *Aphis gossypii*"

*Int. J. Biol. Macromol.* 254:127777. doi:10.1016/j.ijbiomac.2023.127777
GenBank: OR160346–OR160349 (proteins XCD14292.1–XCD14295.1; UniProt A0AAU8BD58, A0AAU8BDF5, A0AAU8BEH4, A0AAU8BDG6)

Audit date: 2026-12-11/12; revised 2026-12-14. Everything below can be rerun from public data with `./run_all.sh` or the individual scripts in `scripts/` (see *Reproducibility*).

---

## Summary

1. **"AgCLK-1" and "AgCLK-2" are not CLOCK.** Both are small (270 and 248 aa) secreted proteins. Each has an N-terminal signal peptide and a single **Haemolymph juvenile-hormone-binding (JHBP / Takeout) domain, PF06585**. Neither has the **bHLH** DNA-binding domain or the **PAS-A/PAS-B** dimerisation domains that define CLOCK. The paper's own Table 2 assigns both to the "Takeout family".
2. **The real *A. gossypii* CLOCK exists and is easy to find.** It is LOC114130778 (RefSeq XP_027851636.1 / XP_050055712.1; UniProt A0A9P0IXZ3), a 606-aa bHLH-PAS-A-PAS-B-PAC transcription factor. It shares no Pfam domain with "AgCLK-1". A HMMER search of the whole proteome with AgCLK-1 does not return it at E ≤ 10⁻³.
3. **The RNAi experiment silenced a Takeout gene.** The 481-bp dsAgCLK-1 trigger shares 461 exact 21-nt matches with XM_027993389.2, the transcript of LOC114128807, and **zero** with either Clock transcript. LOC114128807 is the RefSeq gene model of AgCLK-1 itself (RefSeq name "uncharacterized"; a Takeout-family gene by its domains). Any phenotype seen therefore comes from a Takeout-family gene, not from Clock.
4. **"AgTIM-1" is TIPIN** (Swi3 domain, PF07962), a DNA replication-fork protection factor, not a core clock gene. **"AgTIM-2" is TIMEOUT (TIM-2)**: it sits in the TIMEOUT PANTHER subfamily and is 86% identical to pea aphid TIMEOUT but 27% to pea aphid TIMELESS. **The real *A. gossypii* TIMELESS is a different gene, *tim* (LOC114119016)**, which the paper never studied; none of its qPCR primers can amplify it (`logs/timeless_crosscheck.log`).
5. **Several statements in the paper contradict its own data**: the domain claims, ORF length, molecular mass, phylogeny text, and EPG totals (see Table 2 below).

---

## Figures

| Figure | File | What it shows |
|---|---|---|
| Fig. 1 | `figures/Fig1_domain_architecture.{png,pdf,svg}` | InterPro (precomputed InterProScan) domain architecture of all four paper proteins, side by side with Takeout, the real *A. gossypii* CLOCK, *Dm* CLOCK, TIPIN, TIMEOUT, mouse TIMELESS and the real *A. gossypii* and *Dm* TIMELESS |
| Fig. 2 | `figures/Fig2_structure_comparison.{png,pdf,svg}` | (A) The paper's own Fig. 3 structures of "AgCLK-1" and "AgCLK-2"; (B) AlphaFold DB v6 models of AgCLK-1, AgCLK-2 and *Dm* TAKEOUT (Takeout fold); (C) the real Ag CLOCK and *Dm* CLOCK (CLOCK fold). B and C are coloured by domain, drawn to one scale and superposed to shared views |
| Fig. 3 | `figures/Fig3_hmmer_and_rnai_evidence.{png,pdf,svg}` | (A) Which signature domains HMMER/Pfam finds in each protein (found / not found); (B) transcriptome-wide map of what the dsAgCLK-1 trigger targets |
| Fig. 4 | `figures/Fig4_structure_metrics.{png,pdf,svg}` | (A) AlphaFold confidence (pLDDT) along AgCLK-1, AgCLK-2, *Dm* TAKEOUT and both CLOCK models; (B) schematic of what RMSD measures; (C) CE superposition RMSDs, including positive controls: AgCLK-1 and AgCLK-2 vs the models of the same genes from the UniProt reference proteome (0.2 Å over 224 and 0.8 Å over 168 residues) |

Full figure legends: `figures/FIGURE_LEGENDS.md`.

## Tables

- `tables/Table1_identity_of_paper_genes.tsv`: the actual identity of each paper gene, with the genomic locus and the real gene of the claimed name.
- `tables/Table2_internal_inconsistencies.tsv`: internal contradictions and factual errors in the paper.
- `data/domain_table.tsv`: every domain coordinate used in Fig. 1.
- `data/structure_comparison.tsv`: CE superposition results behind Fig. 4C.
- `data/hmmscan_selected_pfam.tsv`, `data/phmmer_vs_proteome.tsv`, `data/pairwise_identity.tsv`: raw outputs.

---

## 1. What "AgCLK-1" actually is

### 1.1 Domain content
InterPro matches for A0AAU8BD58 (AgCLK-1, identical to XCD14292.1):

| Source | Match | Position |
|---|---|---|
| UniProt (SignalP) | Signal peptide | 1–24 |
| Pfam | PF06585 Haemolymph juvenile hormone binding protein (JHBP) | 17–267 |
| SMART | SM00700 JHBP domain in insects | 30–269 |
| CATH-Gene3D | 3.15.10.30 Haemolymph JH-binding protein | 36–267 |
| InterPro | IPR010562 Haemolymph JH binding | 10–269 |
| InterPro | IPR038606 Takeout superfamily | 36–267 |
| PANTHER | PTHR11008 PROTEIN TAKEOUT-LIKE PROTEIN | 10–268 |

No bHLH (PF00010, SM00353, PS50888), no PAS (PF00989, PF14598, PF08447, SM00091, PS50112) and no PAC motif were found by any member database. AgCLK-2 (A0AAU8BDF5) has the same architecture: signal peptide 1–21, JHBP 12–247.

The real *A. gossypii* CLOCK (A0A9P0IXZ3) has bHLH 28–76, PAS-A 107–166, PAS-B 259–362 and PAC 321–364, and belongs to PANTHER PTHR46055 (CIRCADIAN LOCOMOTER OUTPUT CYCLES PROTEIN KAPUT). Its layout matches *Drosophila* CLOCK (O61735).

### 1.2 Independent confirmation with HMMER
`scripts/hmmer_analysis.py` (pyhmmer 0.12.3, Pfam gathering thresholds; log: `logs/hmmer_analysis.log`):

- AgCLK-1: JHBP i-E = 6 × 10⁻⁵³; **no** HLH, PAS, PAS_3 or PAS_11 hit.
- AgCLK-2: JHBP i-E = 3 × 10⁻⁶³; **no** HLH or PAS hit.
- Real Ag CLOCK: HLH 2 × 10⁻¹², PAS 9 × 10⁻⁹, PAS_3 2 × 10⁻¹⁸, PAS_11 1 × 10⁻²²; **no** JHBP hit.

phmmer of AgCLK-1 against the full *A. gossypii* RefSeq proteome (GCF_020184175.1, 26,009 proteins):
- The top hit is XP_027849190.1 (LOC114128807), identical over all 270 aa. RefSeq names it "uncharacterized protein LOC114128807"; it shares AgCLK-1's UniProt and UniParc record (A0AAU8BD58; UPI00100F8848), so the paper's AgCLK-1 is simply this RefSeq gene. The same gene in the UniProt reference proteome, A0A9P0JFT8 (APHIGO_LOCUS9951), differs at one residue (Val9Leu, in the signal peptide). All 32 hits carry the JHBP/Takeout domain (PF06585 at the Pfam gathering threshold); RefSeq names 17 of the other 31 "takeout-like" or "daywake-like", and the rest "uncharacterized" or "putative beta-carotene-binding".
- The real CLOCK (XP_027851636.1 / XP_050055712.1) is **not** among the hits.
- phmmer of the real CLOCK returns CYCLE, ARNT and other bHLH-PAS proteins, and **no** Takeout/JHBP protein (0 of its 29 hits carries PF06585).

### 1.3 Pairwise identity
Global alignment (BLOSUM62) of AgCLK-1 against the real CLOCK gives 30% identity over aligned columns. That is the background level for unrelated sequences with free end gaps: AgCLK-1 vs *Drosophila* TAKEOUT is also about 30%. Pairwise identity here neither supports nor rejects homology; the domain and HMM evidence above is what decides it. For comparison, the real Ag CLOCK vs *Dm* CLOCK gives 46% (`data/pairwise_identity.tsv`).

### 1.4 Structure
The paper's own Fig. 3 models of "AgCLK-1" and "AgCLK-2" both show an N-terminal helix (the signal peptide) followed by a long α-helix wrapped in a curved β-sheet. This is the characteristic Takeout/JHBP lipid-binding fold. Fig. 2 of this audit shows both next to AlphaFold DB v6 models (`scripts/fig2_structures.py`); Fig. 4 gives the model confidence and CE superposition scores (`scripts/fig4_structure_metrics.py`; Cα atoms with pLDDT > 70):

| Comparison | CE RMSD (Å) | Cα aligned |
|---|---|---|
| AgCLK-1 (paper) vs the same gene in the UniProt reference proteome (A0A9P0JFT8; positive control) | 0.2 | 224 |
| AgCLK-2 (paper) vs the same gene in the UniProt reference proteome (A0A9P0JCB8, N-terminally truncated; positive control) | 0.8 | 168 |
| AgCLK-1 (paper) vs AgCLK-2 (paper; A0AAU8BDF5) | 3.5 | 160 |
| AgCLK-1 (paper) vs *Dm* TAKEOUT (Q9VBV3) | 3.2 | 216 |
| AgCLK-2 (paper) vs *Dm* TAKEOUT | 3.1 | 200 |
| AgCLK-1 (paper) vs real Ag CLOCK (A0A9P0IXZ3) | 6.6 | 72 |
| AgCLK-2 (paper) vs real Ag CLOCK | 6.3 | 72 |
| Real Ag CLOCK vs *Dm* CLOCK (O61735) | 4.2 | 256 |

- **Positive control:** two independent AlphaFold models of the same gene (AgCLK-1 and A0A9P0JFT8, one residue apart) superpose at 0.2 Å, which is what "the same structure" looks like on this scale. The AgCLK-2 control gives 0.8 Å over 168 residues; its reference-proteome gene model (A0A9P0JCB8) is identical to AgCLK-2 but lacks the first 66 residues. In that genome assembly (ENA OU899037, chromosome 4) the AgCLK-1 and AgCLK-2 genes are neighbours on opposite strands, less than 1 kb apart: two adjacent Takeout-family genes.
- **AgCLK-1 superposes on *Drosophila* TAKEOUT over almost its whole folded domain**: 216 of about 245 residues, at 3.2 Å.
- **AgCLK-2 behaves the same way**: 200 residues on *Drosophila* TAKEOUT at 3.1 Å.
- **Against the real CLOCK, CE only forces a short 72-residue partial overlap (6.6 Å for AgCLK-1, 6.3 Å for AgCLK-2).** They share no fold.
- AgCLK-1 and AgCLK-2 superpose on each other at 3.5 Å over 160 residues: the same fold, but no closer than either is to fly TAKEOUT. They are different Takeout-family genes (24.6% identical), not two forms of one gene.
- The real Ag CLOCK model has the expected bHLH helices, PAS-A and PAS-B. Its folded part is residues 20–370 (pLDDT mostly > 80); residues 371–606 are mostly low-confidence.
- The CLOCK–CLOCK RMSD of 4.2 Å is inflated by flexible linkers between the bHLH, PAS-A and PAS-B domains, not by a fold difference.
- The AgCLK-1 and AgCLK-2 AlphaFold models are high-confidence (mean pLDDT 86 and 89), the same level as *Dm* TAKEOUT (91) (Fig. 4A).

## 2. The RNAi experiment targeted a Takeout gene
`scripts/primer_dsrna_check.py` (log: `logs/primer_dsrna_check.log`):

- The dsAgCLK-1 primers (Table 1 of the paper) amplify OR160346 positions 274–754, a 481-bp product.
- All 30,458 RefSeq transcripts were scanned for exact 21-mers shared with the trigger, in either orientation.
- Only one transcript matches: **XM_027993389.2 (LOC114128807), with 461 21-mers.**
- The real Clock transcripts (XM_027995835.2, XM_050199755.1) have **0** matches.

The title claim, "silencing the rhythm gene AgCLK-1", therefore describes silencing of a Takeout-family gene. This does not make the phenotype implausible. In *Drosophila*, *takeout* is a clock-controlled output gene that links circadian timing to feeding (Sarov-Blat et al. 2000, *Cell* 101:647–656). The phenotype, however, cannot be attributed to the CLOCK transcription factor or to the core oscillator. No rhythmic (ZT/CT) sampling is reported either, so the paper also shows no evidence that this aphid gene is clock-controlled.

The knockdown/phenotype relationship has further problems:
- Knockdown was 25–35%, yet active feeding was reported as 0 at 3 and 5 d.
- Only one dsRNA region was used.
- No off-target analysis or rescue was done.
- Fig. 5 calls the RNAi a "knockout".

## 3. The TIM genes: the paper studied TIPIN and TIMEOUT, not TIMELESS
Full record: `logs/timeless_crosscheck.log`.

**What the two "AgTIM" genes are**
- **AgTIM-1 (OR160348)** is identical to XP_027842162.1, *TIMELESS-interacting protein* (LOC114123406). It carries the Swi3/TIPIN domain (PF07962; i-E 2 × 10⁻²⁷) and is 43.8% identical to mouse TIPIN. TIPIN works with TIMELESS in the replication-fork protection complex; it is not a core clock gene. The paper's own Table 2 assigns AgTIM-1 to the "Timeless interacting-related family".
- **AgTIM-2 (OR160349)** is the chromosome-1 gene LOC114122746, *protein timeless homolog* (99.9% identity over its 1261 aa to XP_050054653.1). It is TIMEOUT (TIM-2), not circadian TIMELESS:
  - PANTHER subfamily PTHR22940:SF4 "Protein timeless homolog", with *Drosophila* TIMEOUT and mouse TIMELESS. *Drosophila* circadian TIM is in SF5.
  - 86.4% identical to pea aphid TIMEOUT and 85.6% to *Myzus persicae* TIMEOUT, but 27.0% to pea aphid TIM. It is 36.2% identical to *Dm* TIMEOUT and 37.9% to mouse TIMELESS, against 24.5% to *Dm* TIM.
  - In insects TIMEOUT is mainly linked to chromosome integrity and DNA replication, with only a limited reported circadian (light-entrainment) role in *Drosophila*.
- The genome has a second, near-identical TIMEOUT locus (LOC114122745, on an unplaced scaffold; 98.9% protein identity). It may be a recent duplicate or an uncollapsed haplotype in the assembly; either way it is TIMEOUT.

**The real *A. gossypii* TIMELESS was never studied**
- The circadian TIMELESS ortholog is **LOC114119016**, which NCBI now names ***tim*** ("timeless"; chromosome X; RefSeq XP_050063593.1; UniProt A0A9P0J689; 710 aa, 16 exons). The evidence is independent and consistent:
  - NCBI Orthologs places it in the ortholog group of *Drosophila tim* (GeneID 33571), with *Tribolium* and pea aphid *tim*.
  - PANTHER places it in SF5 "Protein timeless", the subfamily of *Drosophila* circadian TIM.
  - It is 77.7% identical to pea aphid TIM and 27.1% to pea aphid TIMEOUT; 35.0% to *Dm* TIM against 23.5% to *Dm* TIMEOUT.
- It is a complete gene model: the mRNA (XM_050207636.1) has an intact ATG…TGA open reading frame with no internal stops, 5′ and 3′ UTRs, and an AATAAA polyadenylation signal in the 3′ UTR (`logs/timeless_crosscheck.log`). It is short and lacks the C-terminal TIMELESS (PAB) domain, but pea aphid (750 aa) and corn leaf aphid (716 aa) TIM are equally short, so this is a feature of aphid TIMELESS, not a broken annotation.
- A whole-proteome Pfam search finds only these TIMELESS-family genes (one *tim*, two TIMEOUT copies) and one TIPIN, so there is no other candidate.
- AphidBase labels all three TIMELESS-family loci "TIMEOUT/TIMELESS-2" (checked by hand in the AphidBase search, 2026-12-12; not scripted). That is the PANTHER family name, shared even by *Drosophila* circadian TIM, so it cannot tell the genes apart; the subfamily can.

**The paper's measurements**
- The paper's qPCR primers (its Table 1) were mapped exactly against all 30,458 RefSeq transcripts. The AgTIM-1 pair matches only the TIPIN transcript. The AgTIM-2 pair matches all nine transcripts of the two TIMEOUT loci. None of the four primers can amplify *tim* (7–8 mismatches out of 20 each).
- So the paper's "AgTIM-2" expression profiles measure TIMEOUT (both copies together), and nothing in the paper measures the real TIMELESS. Its discussion of *Tim* as a circadian clock gene (for example its role in the *Drosophila* 24-h rhythm) does not apply to either gene it studied.
- The Abstract says all four proteins "contained highly-conserved Swis and TIMELESS domains". Each of those domains occurs in exactly one of the four proteins (Fig. 1, Fig. 3A).

## 4. Phylogeny (paper Fig. 2)
- The tree mixes JHBP/Takeout sequences ("CLK") and Timeless-family sequences ("TIM") in one neighbour-joining analysis. These proteins share no homologous domain, so a joint alignment, and any topology linking the two groups, has no meaning.
- A sequence labelled "BmTIM-2" falls inside the "CLK" clade.
- Reference sequences have no accession numbers, so the analysis cannot be reproduced.
- No bootstrap values are shown, although 1000 replicates were reportedly run.
- Because "AcrCLK", "MpCLK-1" and "DnCLK" cluster with AgCLK-1, they are most likely Takeout-family sequences too.

## 5. Other errors and inconsistencies
Full list in `tables/Table2_internal_inconsistencies.tsv`. Highlights:
- **AgTIM-2 ORF length**: given as 3784 bp, which is not divisible by 3. The GenBank CDS is 3786 bp.
- **AgTIM-2 mass**: stated as 149.96 kDa; the deposited 1261-aa protein computes to 147.15 kDa. The stated mass and pI (149.96 kDa, 5.45) match exactly a different RefSeq isoform of the same TIMEOUT gene, isoform X4 (XP_050054656.1, 1286 aa; `logs/protparam_check.log`). Supplementary Fig. S1 also numbers AgTIM-2 to 1285 aa. So the authors most likely characterised isoform X4 but deposited a shorter 1261-aa sequence.
- **EPG totals**: at 1 d, the treated Np + Pr times sum to 12,380 s. Every other group sums to exactly the 21,600-s (6 h) recording.
- **Contradictory phylogeny text**: in Results, AgTIM-1 is said to be "most closely related" to both an *A. craccivora* and a *T. castaneum* homolog. In the paper's own Fig. 2, AgTIM-1 sits next to *A. craccivora* AcrTIM-1, and it is **AgCLK-2** that sits next to *T. castaneum* TcCLK-1. The Discussion swaps the two, grouping AgCLK-2 with the Aphididae and AgTIM-1 with *T. castaneum*, which contradicts the figure.
- **Taxonomy**: *Tribolium* is placed in "Stegomyidae" (it is Tenebrionidae), and "Aphis cerana" appears for *Apis cerana*.
- **GAPDH** is expanded as "glycerol triphosphate dehydrogenase".
- **Apparent citation mismatches**, judged from the cited titles:
  - [6], on herbicides for *Echinochloa* in rice, is cited for aphid IPM.
  - [9], on RNAi against insecticide resistance in the Colorado potato beetle, is cited for the clock gene *timeless*. Its second use, for RNAi in entomology, fits.
  - [32], on Bt-crop non-target risk, is cited for *Gryllus* tim function.
  - [36], on clock-gene expression in *Helicoverpa armigera* compound eyes, is cited for *Tim* and *Per* cycling in *Drosophila melanogaster*.
  - [37], on *Drosophila* per mRNA, is cited for TIM in "green blind bugs".
  - [45], on four vision-related genes in *Rhopalosiphum padi*, is cited for *Clk* silencing in *R. padi* reducing *Cry2*, *Tim1* and *Cyc* expression.
- **Monarch citations [23] and [43]** are given for "silencing Clk gene inhibits plumage" in *Danaus plexippus*. Neither uses RNAi silencing; both are genome-editing papers. [23] (Markert et al. 2016) does knock out *clk*, with TALENs and CRISPR/Cas9. [43] (Merlin et al. 2013) knocks out *cry2* with zinc-finger nucleases, not *Clk*. "Plumage" is probably a mistranslation of eclosion (adult emergence).
- **Bracketed numbers that are not citations**: in the list of EPG waveforms, item "(3)" is printed as "[23]", and "non-probing [24]" stands where the abbreviation "(Np)" belongs. Both look like reference-formatting slips rather than miscitations.

---

## Reproducibility
Run `./run_all.sh` to recreate the pinned Python environment (`uv.lock`), download the *A. gossypii* RefSeq genome files, rerun all deterministic analyses, and regenerate all figures (use `--refresh` to re-fetch live databases).

All inputs are public and were downloaded on 2026-12-11/12, with additions on 2026-12-14:
- NCBI E-utilities (GenBank OR160346–9, RefSeq proteins, NCBI Gene)
- NCBI Datasets (GCF_020184175.1 proteome and transcriptome; NCBI Orthologs)
- UniProt REST
- InterPro API (precomputed InterProScan matches, PANTHER subfamilies, and Pfam HMMs)
- AlphaFold DB v6 models for A0AAU8BD58, Q9VBV3, A0A9P0IXZ3 and O61735 (downloaded manually from the AlphaFold DB entry pages), and A0A9P0JFT8, A0AAU8BDF5 and A0A9P0JCB8 (same way, 2026-12-14)

| Step | Command |
|---|---|
| Pairwise identities | `.venv/bin/python -I scripts/pairwise_identity.py` → `data/pairwise_identity.tsv` |
| Table 2 mass, pI & isoform check | `.venv/bin/python -I scripts/protparam_check.py` → `logs/protparam_check.log` (Biopython ProtParam) |
| HMMER domain scans and proteome searches | `.venv/bin/python -I scripts/hmmer_analysis.py` → `logs/hmmer_analysis.log`, `data/hmmscan_selected_pfam.tsv`, `data/phmmer_vs_proteome.tsv` |
| Primer and dsRNA mapping | `.venv/bin/python -I scripts/primer_dsrna_check.py` → `logs/primer_dsrna_check.log` |
| TIMELESS cross-check | `.venv/bin/python -I scripts/timeless_crosscheck.py` → `logs/timeless_crosscheck.log` (NCBI Gene/Orthologs, PANTHER, proteome scan, identities, *tim* ORF/UTR check, qPCR primer map) |
| Fig. 1 | `.venv/bin/python -I scripts/fig1_domains.py` → `figures/Fig1_domain_architecture.*`, `data/domain_table.tsv` |
| Fig. 2 | `.venv/bin/python -I scripts/fig2_structures.py` → `figures/Fig2_structure_comparison.*` (AlphaFold DB v6 models in `data/alphafold/`) |
| Fig. 3 | `.venv/bin/python -I scripts/fig3_evidence.py` → `figures/Fig3_hmmer_and_rnai_evidence.*` |
| Fig. 4 | `.venv/bin/python -I scripts/fig4_structure_metrics.py` → `figures/Fig4_structure_metrics.*`, `data/structure_comparison.tsv` (PyMOL `cealign`) |

### Licensing and reuse of the paper's figure
Code in this repository is licensed under the MIT License (`LICENSE`); the report, tables, figures, legends, logs and derived data are under CC BY 4.0 (`LICENSE-CC-BY-4.0`). **Fig. 2, panel A is not covered by either license:** its two pictures are cropped from Fig. 3 of Liu et al. (2024), *Int. J. Biol. Macromol.* 254:127777, doi:10.1016/j.ijbiomac.2023.127777, and are reproduced with attribution only for criticism and comment on that paper (fair use). They remain the work of its authors and publisher, and this repository grants no right to reuse them.
