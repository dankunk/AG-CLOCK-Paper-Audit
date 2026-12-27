"""Recompute molecular mass and pI of the paper's four proteins and compare with its Table 2.
Writes logs/protparam_check.log (Biopython ProtParam)."""
import os
from Bio import SeqIO
from Bio.SeqUtils.ProtParam import ProteinAnalysis

os.chdir(os.path.dirname(os.path.abspath(__file__)) + '/..')
# paper Table 2: name, ORF (bp), mass (kDa), pI
CLAIMS = {'XCD14292.1': ('AgCLK-1', 813, 30.10, 8.79), 'XCD14293.1': ('AgCLK-2', 747, 28.09, 6.16),
          'XCD14294.1': ('AgTIM-1', 684, 26.47, 4.71), 'XCD14295.1': ('AgTIM-2', 3784, 149.96, 5.45)}
CDS = {}  # GenBank CDS length (bp) per protein
for r in SeqIO.parse('data/paper_genbank.gb', 'genbank'):
    for f in r.features:
        if f.type == 'CDS':
            CDS[f.qualifiers['protein_id'][0]] = len(f.location)
lines = ['gene\tclaimed_ORF_bp\tGenBank_CDS_bp\tclaimed_ORF_mod3\taa\tclaimed_kDa\tcomputed_kDa\tclaimed_pI\tcomputed_pI']
for r in SeqIO.parse('data/paper_proteins.fasta', 'fasta'):
    s = str(r.seq).rstrip('*'); pa = ProteinAnalysis(s); n, bp, kd, pi = CLAIMS[r.id]
    lines.append(f'{n}\t{bp}\t{CDS[r.id]}\t{bp % 3}\t{len(s)}\t{kd}\t{pa.molecular_weight() / 1000:.2f}\t{pi}\t{pa.isoelectric_point():.2f}')
open('logs/protparam_check.log', 'w').write('\n'.join(lines) + '\n')
print('\n'.join(lines))

# Where does the paper's AgTIM-2 mass (149.96 kDa, pI 5.45) come from? Check every RefSeq isoform of
# the two TIMEOUT loci (LOC114122746 / LOC114122745, "protein timeless homolog").
PROTEOME = 'data/agos_proteome/ncbi_dataset/data/GCF_020184175.1/protein.faa'
iso = ['', 'AgTIM-2 claim (149.96 kDa, pI 5.45) vs all RefSeq TIMEOUT isoforms:',
       'isoform\taa\tcomputed_kDa\tcomputed_pI\tmatches_paper']
for r in SeqIO.parse(PROTEOME, 'fasta'):
    if 'protein timeless homolog' in r.description:
        pa = ProteinAnalysis(str(r.seq)); kd, pi = pa.molecular_weight() / 1000, pa.isoelectric_point()
        hit = f'{kd:.2f}' == '149.96' and f'{pi:.2f}' == '5.45'
        iso.append(f"{r.id} {r.description.split(' isoform ')[-1].split(' [')[0]}\t{len(r.seq)}\t{kd:.2f}\t{pi:.2f}\t{'YES' if hit else ''}")
open('logs/protparam_check.log', 'a').write('\n'.join(iso) + '\n')
print('\n'.join(iso))
