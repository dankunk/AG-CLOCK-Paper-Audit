"""Figure 1: domain architecture of the four proteins in Liu et al. 2024 vs the real proteins.

Domains: Pfam matches from the InterPro API (precomputed InterProScan), the SMART PAC motif,
and UniProt signal peptides (SignalP). Writes figures/Fig1_domain_architecture.{png,pdf,svg}
and data/domain_table.tsv.
"""
import json, os, sys, csv
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figstyle as S
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

os.chdir(os.path.dirname(os.path.abspath(__file__)) + '/..')

DOM = {  # accession -> (label, colour)
    'SIGNAL':  ('Signal peptide (secretory)', '#4D4D4D'),
    'PF06585': ('JHBP / Takeout (PF06585)', '#E8871E'),
    'PF00010': ('bHLH DNA-binding (PF00010)', '#1F5FA8'),
    'PF00989': ('PAS-A (Pfam PF00989 or PROSITE PS50112)', '#2A9D8F'),
    'PS50112': ('PAS-A (Pfam PF00989 or PROSITE PS50112)', '#2A9D8F'),
    'PF14598': ('PAS-B (PF14598)', '#57B65A'),
    'SM00086': ('PAC motif (SM00086)', '#A7D98B'),
    'PF04821': ('TIMELESS N-terminal (PF04821)', '#7B4FA0'),
    'PF27570': ('TOF1-like helical (PF27570)', '#B79FD3'),
    'PF26019': ('TIMELESS HTH (PF26019)', '#D7C7EA'),
    'PF05029': ('TIMELESS PAB / C-term (PF05029)', '#C2408C'),
    'PF07962': ('Swi3 / TIPIN (PF07962)', '#8C5A2B'),
}

ROWS = [  # panel, label, uniprot, kind ('paper'|'true'|'ref'), note
    ('A', 'AgCLK-1  (paper)', 'A0AAU8BD58', 'paper', 'OR160346 · 270 aa'),
    ('A', 'AgCLK-2  (paper)', 'A0AAU8BDF5', 'paper', 'OR160347 · 248 aa'),
    ('A', 'D. melanogaster TAKEOUT', 'Q9VBV3', 'ref', 'Q9VBV3 · 249 aa'),
    ('A', 'A. gossypii CLOCK  (real)', 'A0A9P0IXZ3', 'true', 'A0A9P0IXZ3 / XP_027851636.1 · 606 aa'),
    ('A', 'D. melanogaster CLOCK', 'O61735', 'ref', 'O61735 · 1027 aa'),
    ('B', 'AgTIM-1  (paper)', 'A0AAU8BEH4', 'paper', 'OR160348 · 227 aa'),
    ('B', 'M. musculus TIPIN', 'Q91WA1', 'ref', 'Q91WA1 · 278 aa'),
    ('B', 'AgTIM-2  (paper)', 'A0AAU8BDG6', 'paper', 'OR160349 · 1261 aa'),
    ('B', 'D. melanogaster TIMEOUT (TIM-2)', 'Q8INH7', 'ref', 'Q8INH7 · 1384 aa'),
    ('B', 'M. musculus TIMELESS', 'Q9R1X4', 'ref', 'Q9R1X4 · 1197 aa'),
    ('B', 'A. gossypii TIMELESS  (real)', 'A0A9P0J689', 'true', 'A0A9P0J689 / XP_050063593.1 (gene tim, LOC114119016) · 710 aa'),
    ('B', 'D. melanogaster TIMELESS (circadian)', 'P49021', 'ref', 'P49021 · 1398 aa'),
]

# short display names / legend labels (full names stay in data/domain_table.tsv)
SHOW_NAME = {
    'A0AAU8BD58': 'AgCLK-1 (paper)', 'A0AAU8BDF5': 'AgCLK-2 (paper)', 'Q9VBV3': 'Fly Takeout',
    'A0A9P0IXZ3': 'Aphid CLOCK (real)', 'O61735': 'Fly CLOCK',
    'A0AAU8BEH4': 'AgTIM-1 (paper)', 'Q91WA1': 'Mouse TIPIN', 'A0AAU8BDG6': 'AgTIM-2 (paper)',
    'Q8INH7': 'Fly TIMEOUT', 'Q9R1X4': 'Mouse TIMELESS', 'A0A9P0J689': 'Aphid TIMELESS (real)',
    'P49021': 'Fly TIMELESS (clock)',
}
SHORT = {  # accession -> (legend label, colour); PF27570 + PF26019 shown together
    'SIGNAL': ('Signal peptide', '#4D4D4D'), 'PF06585': ('Takeout', '#E8871E'),
    'PF00010': ('bHLH', '#1F5FA8'), 'PF00989': ('PAS-A', '#2A9D8F'), 'PS50112': ('PAS-A', '#2A9D8F'),
    'PF14598': ('PAS-B', '#57B65A'), 'SM00086': ('PAC', '#A7D98B'),
    'PF04821': ('TIMELESS N-term', '#7B4FA0'), 'PF27570': ('TIMELESS middle', '#C3AEDD'),
    'PF26019': ('TIMELESS middle', '#C3AEDD'), 'PF05029': ('TIMELESS C-term', '#C2408C'),
    'PF07962': ('TIPIN (Swi3)', '#8C5A2B'),
}


def seq_len(acc):
    d = json.load(open(f'data/uniprot/{acc}.json'))
    return d['sequence']['length']


def domains(acc):
    out = []
    d = json.load(open(f'data/uniprot/{acc}.json'))
    for f in d.get('features', []):
        if f['type'] == 'Signal':
            out.append(('SIGNAL', f['location']['start']['value'], f['location']['end']['value']))
    ipr = json.load(open(f'data/interpro/{acc}.json'))
    for r in ipr.get('results', []):
        md = r['metadata']
        if md['accession'] not in DOM:
            continue
        for p in r['proteins']:
            for loc in p['entry_protein_locations']:
                for fr in loc['fragments']:
                    out.append((md['accession'], fr['start'], fr['end']))
    # PROSITE PAS profile only used where no Pfam PAS domain covers that region (e.g. Dm CLOCK PAS-A)
    keep = []
    for d in out:
        if d[0] == 'PS50112' and any(o[0] != 'PS50112' and not (d[2] < o[1] or d[1] > o[2]) for o in out):
            continue
        keep.append(d)
    return sorted(keep, key=lambda x: x[1])


def draw_panel(ax, rows, xmax, legend_loc):
    n = len(rows)
    ax.set_xlim(0, xmax * 1.08)
    ax.set_ylim(n - 0.35, -0.75)
    used = []
    for i, (_, _, acc, kind, _) in enumerate(rows):
        L = seq_len(acc)
        y = i + 0.12
        colr = S.PAPER if kind == 'paper' else (S.TRUE if kind == 'true' else S.INK)
        ax.text(0, y - 0.42, SHOW_NAME[acc], ha='left', va='center', fontsize=S.BODY_PT,
                fontweight='bold' if kind in ('paper', 'true') else 'normal', color=colr)
        ax.plot([1, L], [y, y], color='#A5A5A5', lw=2, solid_capstyle='round', zorder=1)
        for dacc, s, e in domains(acc):
            h = 0.22 if dacc == 'SIGNAL' else 0.36
            ax.add_patch(plt.Rectangle((s, y - h / 2), e - s, h, fc=SHORT[dacc][1], ec='none', zorder=3))
            if SHORT[dacc][0] not in used:
                used.append(SHORT[dacc][0])
        ax.text(L + xmax * 0.012, y, f'{L}', va='center', ha='left', fontsize=S.NOTE_PT, color=S.NOTE)
    ax.set_yticks([])
    for s in ('left', 'right', 'top'):
        ax.spines[s].set_visible(False)
    ax.set_xlabel('Amino acids')
    # legend for this panel only, in the empty space right of the short proteins
    order = [lab for lab, _ in dict.fromkeys(SHORT.values())]
    handles = [Patch(fc=dict(SHORT.values())[lab], ec='none', label=lab) for lab in order if lab in used]
    ax.legend(handles=handles, loc='upper left', bbox_to_anchor=legend_loc, ncol=2, fontsize=S.TICK_PT + 0.5,
              handlelength=1.3, handleheight=0.9, columnspacing=1.2, labelspacing=0.55, borderaxespad=0)


def main():
    S.setup()
    rowsA = [r for r in ROWS if r[0] == 'A']; rowsB = [r for r in ROWS if r[0] == 'B']
    # layout in inches so each panel's row spacing stays fixed when rows are added
    hA = 3.25                                  # panel A axes (5 rows)
    hB = 0.625 * (len(rowsB) + 0.4)            # panel B axes, 0.625 in per row unit
    H = 0.4 + hB + 0.25 + 1.0 + hA + 0.25 + 0.85
    fig = plt.figure(figsize=(S.FIG_W, H))
    S.title(fig, '"AgCLK-1/-2" have no CLOCK domains', y=1 - 0.15 / H)
    yB0 = 0.4; yA0 = yB0 + hB + 0.25 + 1.0
    axA = fig.add_axes([0.04, yA0 / H, 0.92, hA / H])
    axB = fig.add_axes([0.04, yB0 / H, 0.92, hB / H])
    draw_panel(axA, rowsA, 1050, (0.47, 0.80))
    draw_panel(axB, rowsB, 1420, (0.40, 1 - 0.5 / hB))
    S.panel(fig, 0.03, (yA0 + hA + 0.25) / H, 'A', 'The paper\u2019s \u201cCLOCK\u201d genes')
    S.panel(fig, 0.03, (yB0 + hB + 0.25) / H, 'B', 'The paper\u2019s \u201cTIMELESS\u201d genes')
    os.makedirs('figures', exist_ok=True)
    S.save(fig, 'Fig1_domain_architecture')
    # table
    with open('data/domain_table.tsv', 'w') as f:
        w = csv.writer(f, delimiter='\t')
        w.writerow(['protein', 'uniprot', 'length', 'domain', 'start', 'end'])
        for _, label, acc, _, _ in ROWS:
            for d, s, e in domains(acc):
                w.writerow([label.strip(), acc, seq_len(acc), DOM[d][0], s, e])
    print('wrote figures/Fig1_domain_architecture.* and data/domain_table.tsv')


if __name__ == '__main__':
    main()
