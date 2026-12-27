"""Independent HMMER (pyhmmer) checks.
1) hmmscan of paper + reference proteins against selected Pfam HMMs (gathering thresholds).
2) phmmer of each paper protein against the A. gossypii RefSeq proteome (GCF_020184175.1).
3) phmmer of true AgCLOCK against the proteome.
Outputs TSVs in data/ and a log in logs/.
"""
import pyhmmer, glob, csv, sys, os
from pyhmmer.easel import SequenceFile, Alphabet, TextSequence
from pyhmmer.plan7 import HMMFile
os.chdir(os.path.dirname(os.path.abspath(__file__)) + '/..')
aa = Alphabet.amino()
S = lambda x: x.decode() if isinstance(x, (bytes, bytearray)) else x

def read_fasta(path, rename=None):
    with SequenceFile(path, digital=True, alphabet=aa) as f:
        seqs = list(f)
    if rename:
        for s in seqs: s.name = rename
    return seqs

queries = {
 'AgCLK-1_paper': 'data/uniprot/A0AAU8BD58.fasta', 'AgCLK-2_paper': 'data/uniprot/A0AAU8BDF5.fasta',
 'AgTIM-1_paper': 'data/uniprot/A0AAU8BEH4.fasta', 'AgTIM-2_paper': 'data/uniprot/A0AAU8BDG6.fasta',
 'AgCLOCK_true': 'data/uniprot/A0A9P0IXZ3.fasta', 'AgCYCLE_true': 'data/uniprot/A0A9P0IUP0.fasta',
 'DmCLOCK': 'data/uniprot/O61735.fasta', 'DmTAKEOUT': 'data/uniprot/Q9VBV3.fasta',
 'DmTIM': 'data/uniprot/P49021.fasta', 'DmTIMEOUT': 'data/uniprot/Q8INH7.fasta',
 'HsTIMELESS': 'data/uniprot/Q9UNS1.fasta', 'HsTIPIN': 'data/uniprot/Q9BVW5.fasta',
 'MmTIMELESS': 'data/uniprot/Q9R1X4.fasta', 'MmTIPIN': 'data/uniprot/Q91WA1.fasta',
 'AgTIM_true': 'data/uniprot/A0A9P0J689.fasta'}  # real A. gossypii TIMELESS (tim, LOC114119016)
Q = {k: read_fasta(v, k)[0] for k, v in queries.items()}

log = open('logs/hmmer_analysis.log', 'w')
def p(*a):
    print(*a); print(*a, file=log)

p(f'pyhmmer {pyhmmer.__version__}')
# 1) hmmscan
with HMMFile('data/pfam/selected.hmm') as hf:
    hmms = list(hf)
p('Pfam HMMs:', ', '.join(f"{S(h.accession)}({S(h.name)})" for h in hmms))
rows = []
for top in pyhmmer.hmmscan(list(Q.values()), hmms, bit_cutoffs='gathering'):
    q = S(top.query.name)
    for hit in top:
        if not hit.included: continue
        for d in hit.domains.included:
            rows.append([q, S(hit.accession), S(hit.name), d.env_from, d.env_to, f'{d.i_evalue:.2e}', f'{d.score:.1f}'])
with open('data/hmmscan_selected_pfam.tsv', 'w') as f:
    w = csv.writer(f, delimiter='\t'); w.writerow(['query','pfam_acc','pfam_name','env_from','env_to','i_evalue','bits']); w.writerows(rows)
p('\n# hmmscan (Pfam gathering thresholds)')
for k in Q:
    hits = [r for r in rows if r[0] == k]
    p(f'{k:15s}', '; '.join(f'{r[2]} {r[3]}-{r[4]} (E={r[5]})' for r in hits) or 'NO bHLH/PAS/JHBP/TIM/Swi3 domain')

# 2/3) phmmer vs proteome
prot = read_fasta('data/agos_proteome/ncbi_dataset/data/GCF_020184175.1/protein.faa')
JHBP = next(h for h in hmms if S(h.name) == 'JHBP')
desc = {S(s.name): S(s.description) for s in prot}
p(f'\nProteome: GCF_020184175.1, {len(prot)} proteins')
out = csv.writer(open('data/phmmer_vs_proteome.tsv', 'w'), delimiter='\t')
out.writerow(['query','rank','hit','description','evalue','bits'])
for qn in ['AgCLK-1_paper','AgCLK-2_paper','AgTIM-1_paper','AgTIM-2_paper','AgCLOCK_true']:
    for top in pyhmmer.phmmer([Q[qn]], prot, E=1e-3):
        hits = sorted([h for h in top if h.included], key=lambda h: h.evalue)
        p(f'\n# phmmer {qn} -> {len(hits)} hits (E<=1e-3)')
        clk_rank = None
        for i, h in enumerate(hits, 1):
            n = S(h.name)
            out.writerow([qn, i, n, desc[n], f'{h.evalue:.2e}', f'{h.score:.1f}'])
            if n.startswith('XP_027851636') or n.startswith('XP_050055712'): clk_rank = (i, h.evalue)
            if i <= 12: p(f'  {i:3d} {n:16s} E={h.evalue:.1e} {h.score:7.1f}  {desc[n][:70]}')
        p(f'  -> true CLOCK (XP_027851636.1/XP_050055712.1) among hits: {clk_rank if clk_rank else "NOT FOUND (E<=1e-3)"}')
        names = [S(h.name) for h in hits]
        tk = [n for n in names if 'takeout' in desc[n].lower() or 'daywake' in desc[n].lower()]
        p(f'  -> hits annotated takeout/daywake: {len(tk)} of {len(hits)}')
        hs = [x for x in prot if S(x.name) in set(names)]   # which hits carry a JHBP/Takeout domain?
        jh = {S(h.name) for top2 in pyhmmer.hmmsearch([JHBP], hs, bit_cutoffs='gathering') for h in top2 if h.included}
        p(f'  -> hits with a JHBP/Takeout domain (PF06585, gathering threshold): {len(jh)} of {len(hits)}')
log.close()
