"""Map the paper's qPCR/dsRNA primers (Table 1) onto their own GenBank sequences and the
A. gossypii RefSeq transcriptome; report which transcripts the dsAgCLK-1 amplicon would target
(exact 21-nt matches, the canonical siRNA length)."""
import os
from Bio import SeqIO
from Bio.Seq import Seq
os.chdir(os.path.dirname(os.path.abspath(__file__)) + '/..')
T7 = 'TAATACGACTCACTATAGG'
primers = {'AgCLK-1': ('AGCAGACTGGCTAAGTACGC','TGGTTCCAACGTGGGTATGT'),
           'AgCLK-2': ('CGACGAATGGAAACGGGTTG','CGCGATTTGGCCATCGATAC'),
           'AgTIM-1': ('TGAACCATCACCCCCTCAGA','CAGCCAACATTCGGTTACGC'),
           'AgTIM-2': ('AATCCGTCGCCATCTTGGAA','CTCAGTGGGTGGCTGTTCAT'),
           'dsAgCLK-1': ('ACTATTTTCGGTGGCACGGT','AGAGCACCATTTTACCGGCT')}
gb = {r.id: str(r.seq).upper() for r in SeqIO.parse('data/paper_genbank.gb', 'genbank')}
name = {'OR160346.1':'AgCLK-1','OR160347.1':'AgCLK-2','OR160348.1':'AgTIM-1','OR160349.1':'AgTIM-2'}
out = open('logs/primer_dsrna_check.log', 'w')
def p(*a): print(*a); print(*a, file=out)
amplicon = None
for pn, (f, r) in primers.items():
    rc = str(Seq(r).reverse_complement())
    for acc, s in gb.items():
        i, j = s.find(f), s.find(rc)
        if i >= 0 or j >= 0:
            p(f'{pn:10s} on {acc} ({name[acc]}): F at {i+1 if i>=0 else "-"}, R(rc) at {j+1 if j>=0 else "-"}, product {j+len(rc)-i if i>=0 and j>=0 else "NA"} bp')
            if pn == 'dsAgCLK-1' and i >= 0 and j >= 0: amplicon = s[i:j+len(rc)]
p(f'\ndsAgCLK-1 amplicon length: {len(amplicon) if amplicon else "not found"}')
rna = 'data/agos_rna/ncbi_dataset/data/GCF_020184175.1/rna.fna'
k = 21
kmers = {amplicon[i:i+k] for i in range(len(amplicon)-k+1)}
kmers |= {str(Seq(x).reverse_complement()) for x in kmers}
hits = []
for rec in SeqIO.parse(rna, 'fasta'):
    s = str(rec.seq).upper()
    n = sum(1 for i in range(len(s)-k+1) if s[i:i+k] in kmers)
    if n: hits.append((n, rec.id, rec.description[len(rec.id)+1:][:80]))
hits.sort(reverse=True)
p(f'Transcripts sharing >=1 exact {k}-mer with dsAgCLK-1 amplicon: {len(hits)}')
for n, i, d in hits[:20]: p(f'  {n:4d} {i}  {d}')
clk = [h for h in hits if 'circadian locomoter' in h[2]]
p(f'Hits on true Clock transcripts: {len(clk)}')
