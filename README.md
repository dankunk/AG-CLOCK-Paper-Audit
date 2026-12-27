# AgCLK-1 audit: reproducible re-analysis of Liu et al. 2024

A post-publication audit of Liu et al. (2024), "Silencing the rhythm gene AgCLK-1 reduced feeding of *Aphis gossypii*", *Int. J. Biol. Macromol.* 254:127777, [doi:10.1016/j.ijbiomac.2023.127777](https://doi.org/10.1016/j.ijbiomac.2023.127777).

**Findings in brief.** The paper's "AgCLK-1/2" are Takeout/JHBP proteins, not CLOCK. "AgTIM-1" is TIPIN and "AgTIM-2" is TIMEOUT. The aphid's real CLOCK (LOC114130778) and real TIMELESS (*tim*, LOC114119016) were never studied, and the dsRNA used in the RNAi experiment targets AgCLK-1's own Takeout-family gene (RefSeq LOC114128807, which NCBI names "uncharacterized").

- Full write-up: [`AUDIT_REPORT.md`](AUDIT_REPORT.md)
- Figure legends: [`figures/FIGURE_LEGENDS.md`](figures/FIGURE_LEGENDS.md)
- Provenance notes: [`logs/README.md`](logs/README.md)

## Reproduce

You need [uv](https://docs.astral.sh/uv/), Linux or macOS, about 1 GB of disk space and an internet connection.

```bash
git clone <this repo> && cd <repo>
./run_all.sh
```

`run_all.sh` does four things:

1. Builds the exact Python environment from `uv.lock` (Python 3.14; versions are pinned in `pyproject.toml`).
2. Downloads the *A. gossypii* RefSeq proteome and transcriptome (NCBI Datasets, GCF_020184175.1), the only input not committed, and checks them against `data/checksums.sha256`.
3. Reruns every analysis.
4. Regenerates all figures.

It takes about two minutes plus the download. Afterwards, `git status` should report no changes, with two caveats: (1) the committed `figures/Fig2_structure_comparison.*` include panel A (the paper's own two structure pictures) under fair use, so running without `source/paper.pdf` replaces them with placeholders and marks those three files modified; (2) byte-identical figures assume `Noto Sans` is installed (other systems fall back to `DejaVu Sans`).

To redo everything against **current** database versions instead of the committed snapshot:

```bash
./run_all.sh --refresh
```

Databases change, so a refreshed run can differ slightly from the committed results; `git diff` shows exactly how.

### Inputs not in the repository

| Input | Why | How it is obtained |
|---|---|---|
| *A. gossypii* RefSeq proteome + transcriptome (~120 MB) | size | `scripts/fetch_data.py` (automatic; checksum-verified) |
| The paper PDF | copyright (Elsevier) | Optional. The committed Fig. 2 already includes panel A (two pictures cropped from the paper's Fig. 3 under fair use; see *License and credits*). If you rerun `./run_all.sh` without putting your own copy at `source/paper.pdf` (needs poppler's `pdfimages`), both pictures are replaced by placeholders and nothing else changes |

### Committed data snapshot (downloaded 2026-12-11/12; AgCLK-2 and genome-model additions 2026-12-14)

| Path | Contents | Source |
|---|---|---|
| `data/paper_genbank.gb`, `data/paper_proteins.fasta` | The paper's deposited sequences (OR160346–9 / XCD14292–5) | NCBI E-utilities |
| `data/refseq_extra.fasta` | Selected *A. gossypii* RefSeq proteins | NCBI E-utilities |
| `data/uniprot/`, `data/interpro/` | UniProt entries and precomputed InterProScan matches | UniProt REST, InterPro API |
| `data/pfam/` | Pfam HMMs (versions in `logs/README.md`) | InterPro API |
| `data/alphafold/` | AlphaFold DB v6 models of A0AAU8BD58, A0AAU8BDF5, A0A9P0JFT8, A0A9P0JCB8, Q9VBV3, A0A9P0IXZ3, O61735 (CC BY 4.0) | Downloaded by hand from alphafold.ebi.ac.uk (the file server refuses scripted downloads) |
| `data/timeless_crosscheck/` | Cached NCBI Gene, NCBI Orthologs and PANTHER answers, and six reference insect TIM/TIMEOUT proteins (RefSeq) | `scripts/timeless_crosscheck.py --refresh` |

`scripts/fetch_data.py --refresh-snapshot` re-downloads all of these except the AlphaFold models.

## Layout

```
AUDIT_REPORT.md          the audit
run_all.sh               one-command rebuild
pyproject.toml, uv.lock  pinned environment
scripts/                 every analysis and figure (each runnable alone: .venv/bin/python -I scripts/<name>.py)
data/                    input snapshot + intermediate tables (*.tsv)
logs/                    analysis logs cited in the report
tables/                  Table 1 (identity of the paper's genes), Table 2 (internal inconsistencies)
figures/                 Fig. 1-4 as PNG / PDF / SVG (editable text) + legends
```

| Script | Output |
|---|---|
| `fetch_data.py` | genome downloads (and, with `--refresh-snapshot`, the data snapshot) |
| `pairwise_identity.py` | `data/pairwise_identity.tsv` |
| `protparam_check.py` | `logs/protparam_check.log` |
| `hmmer_analysis.py` | `logs/hmmer_analysis.log`, `data/hmmscan_selected_pfam.tsv`, `data/phmmer_vs_proteome.tsv` |
| `primer_dsrna_check.py` | `logs/primer_dsrna_check.log` |
| `timeless_crosscheck.py` | `logs/timeless_crosscheck.log` |
| `fig1_domains.py`, `fig2_structures.py`, `fig3_evidence.py`, `fig4_structure_metrics.py` | `figures/Fig1…Fig4.*`, `data/domain_table.tsv` (Fig. 1), `data/structure_comparison.tsv` (Fig. 4) |

## License and credits

This repository is by Daniel Kunk.

- **Code** (`scripts/`, `run_all.sh`, `pyproject.toml`, `uv.lock`): MIT, see [`LICENSE`](LICENSE).
- **Everything else** (report, tables, figures, legends, logs, derived data): [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), see [`LICENSE-CC-BY-4.0`](LICENSE-CC-BY-4.0).

**Fig. 2A is not covered by either license.** Its two pictures are cropped from Fig. 3 of Liu W, Yu Q, Wang C, Zhu X, Wang L, Zhang K, Li D, Ji J, Luo J, Cui J, Gao X (2024). Silencing the rhythm gene AgCLK-1 reduced feeding of *Aphis gossypii*. *International Journal of Biological Macromolecules* 254:127777. [doi:10.1016/j.ijbiomac.2023.127777](https://doi.org/10.1016/j.ijbiomac.2023.127777). They are reproduced with attribution only for criticism and comment on that paper (fair use). They are not ours: they remain the work of their authors and publisher, and this repository grants no right to reuse them.

**Data credits** for the unmodified third-party database records in `data/` (these remain under their original providers' licenses and terms, not re-licensed above):
- NCBI GenBank, RefSeq, Gene and Orthologs (National Center for Biotechnology Information; U.S. government public domain)
- UniProt (UniProt Consortium; [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/))
- InterPro and Pfam (EMBL-EBI; [CC0 1.0](https://creativecommons.org/publicdomain/zero/1.0/))
- PANTHER (accessed through InterPro; [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/))
- AlphaFold Protein Structure Database (Google DeepMind and EMBL-EBI; [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/))
