"""Pairwise global alignment identity (BLOSUM62, gap open -10, extend -0.5; EMBOSS needle-like)."""
import sys, itertools, csv
from Bio import SeqIO
from Bio.Align import PairwiseAligner, substitution_matrices

def load(path):
    r = next(SeqIO.parse(path, 'fasta')); return str(r.seq)

def ident(a, b):
    al = PairwiseAligner(mode='global', substitution_matrix=substitution_matrices.load('BLOSUM62'),
                         open_gap_score=-10, extend_gap_score=-0.5, end_gap_score=0)
    aln = al.align(a, b)[0]
    s1, s2 = aln[0], aln[1]
    cols = [(x, y) for x, y in zip(s1, s2) if not (x == '-' and y == '-')]
    aligned = [(x, y) for x, y in cols if x != '-' and y != '-']
    same = sum(x == y for x, y in aligned)
    return same, len(aligned), 100*same/max(1,len(aligned)), 100*same/min(len(a), len(b)), aln.score


# ---- data/pairwise_identity.tsv -------------------------------------------------------------
PAIRS_SEQ = {  # label -> sequence source (UniProt FASTA, or RefSeq accession in data/refseq_extra.fasta)
    'AgCLK-1(paper)': 'A0AAU8BD58', 'AgCLK-2(paper)': 'A0AAU8BDF5', 'AgTIM-1(paper)': 'A0AAU8BEH4',
    'AgTIM-2(paper)': 'A0AAU8BDG6', 'AgCLOCK(true)': 'A0A9P0IXZ3', 'DmCLOCK': 'O61735', 'DmTAKEOUT': 'Q9VBV3',
    'AgTakeout XP_050060523': 'XP_050060523.1', 'DmTIM': 'P49021', 'DmTIMEOUT': 'Q8INH7',
    'HsTIMELESS': 'Q9UNS1', 'HsTIPIN': 'Q9BVW5', 'MmTIMELESS': 'Q9R1X4', 'MmTIPIN': 'Q91WA1',
    'AgTIM A0A9P0IN11': 'A0A9P0IN11', 'Ag XP_050063593 (timeless 710aa)': 'XP_050063593.1',
    'Ag XP_050054653 (tim homolog)': 'XP_050054653.1', 'Ag XP_050066511 (tim homolog)': 'XP_050066511.1',
    'Ag XP_027849190 (LOC114128807)': 'XP_027849190.1', 'Ag A0A9P0JFT8 (genome model)': 'A0A9P0JFT8',
    'Ag XP_027849189 (AgCLK-2 RefSeq)': 'XP_027849189.2', 'Ag A0A9P0JCB8 (AgCLK-2 genome model)': 'A0A9P0JCB8'}
PAIRS = ([('AgCLK-1(paper)', x) for x in ['AgCLOCK(true)', 'DmCLOCK', 'DmTAKEOUT', 'AgTakeout XP_050060523', 'AgCLK-2(paper)']]
         + [('AgCLK-2(paper)', x) for x in ['AgCLOCK(true)', 'DmCLOCK', 'DmTAKEOUT']]
         + [('AgCLOCK(true)', 'DmCLOCK')]
         + [('AgTIM-1(paper)', x) for x in ['HsTIPIN', 'DmTIM']]
         + [('AgTIM-2(paper)', x) for x in ['DmTIM', 'DmTIMEOUT', 'HsTIMELESS', 'AgTIM A0A9P0IN11', 'Ag XP_050063593 (timeless 710aa)',
                                            'Ag XP_050054653 (tim homolog)', 'Ag XP_050066511 (tim homolog)']]
         + [('Ag XP_050063593 (timeless 710aa)', x) for x in ['DmTIM', 'DmTIMEOUT', 'HsTIMELESS']]
         # mouse references used in the figures (added 2026-12-11)
         + [('AgTIM-1(paper)', 'MmTIPIN'), ('AgTIM-2(paper)', 'MmTIMELESS'), ('Ag XP_050063593 (timeless 710aa)', 'MmTIMELESS')]
         # AgCLK-1 vs the gene models of the same gene: RefSeq and UniProt reference proteome (added 2026-12-14)
         + [('AgCLK-1(paper)', 'Ag XP_027849190 (LOC114128807)'), ('AgCLK-1(paper)', 'Ag A0A9P0JFT8 (genome model)')]
         + [('AgCLK-2(paper)', 'Ag XP_027849189 (AgCLK-2 RefSeq)'), ('AgCLK-2(paper)', 'Ag A0A9P0JCB8 (AgCLK-2 genome model)')])


def main():
    import os
    os.chdir(os.path.dirname(os.path.abspath(__file__)) + '/..')
    extra = {r.id: str(r.seq) for r in SeqIO.parse('data/refseq_extra.fasta', 'fasta')}
    S = {k: extra[v] if v in extra else load(f'data/uniprot/{v}.fasta') for k, v in PAIRS_SEQ.items()}
    with open('data/pairwise_identity.tsv', 'w', newline='') as f:
        w = csv.writer(f, delimiter='\t', lineterminator='\r\n')
        w.writerow(['query', 'subject', 'len_q', 'len_s', 'identical', 'aligned_cols', 'pct_id_aligned', 'pct_id_shorter', 'score'])
        for a, b in PAIRS:
            s, n, p1, p2, sc = ident(S[a], S[b])
            w.writerow([a, b, len(S[a]), len(S[b]), s, n, f'{p1:.1f}', f'{p2:.1f}', f'{sc:.0f}'])
            print(f'{a:34s} {b:34s} id/aligned={p1:5.1f}%')
    print('wrote data/pairwise_identity.tsv')


if __name__ == '__main__':
    main()
