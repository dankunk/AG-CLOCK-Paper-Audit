"""Figure 4: how confident the AlphaFold models are, what RMSD measures, and how similar the folds are.

A  AlphaFold per-residue confidence (pLDDT) of AgCLK-1, AgCLK-2, fly TAKEOUT, the real aphid CLOCK and
   fly CLOCK.
B  Schematic of RMSD (root-mean-square deviation) after superposition: identical, similar and
   different backbones (drawn, not real structures).
C  CE superposition (PyMOL cealign) of Ca atoms with pLDDT > 70: RMSD and number of residues matched.
   Row 1 is a positive control: AgCLK-1 against the model of the same gene from the UniProt reference
   proteome (A0A9P0JFT8; 269/270 residues identical). The NCBI RefSeq protein of this gene,
   XP_027849190.1 (LOC114128807), is identical to AgCLK-1 and shares its UniProt entry (A0AAU8BD58),
   so it has no separate AlphaFold model.
   Row 2 is the same control for AgCLK-2: its gene in the reference proteome, A0A9P0JCB8, is an
   N-terminally truncated model (identical to AgCLK-2 residues 67-248). The RefSeq protein,
   XP_027849189.2, is identical to AgCLK-2.
Writes data/structure_comparison.tsv. Legend: figures/FIGURE_LEGENDS.md.

Needs AlphaFold DB v6 models in data/alphafold/ (downloaded by hand from alphafold.ebi.ac.uk):
  A0AAU8BD58, A0AAU8BDF5, A0A9P0JFT8, A0A9P0JCB8, Q9VBV3, A0A9P0IXZ3, O61735
"""
import os, sys, csv
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
os.chdir(HERE + '/..')
import figstyle as S
import numpy as np
import matplotlib.pyplot as plt
from pymol import cmd

AF = 'data/alphafold'
MODELS = {'clk1': 'A0AAU8BD58', 'clk2': 'A0AAU8BDF5', 'clk1_gm': 'A0A9P0JFT8', 'clk2_gm': 'A0A9P0JCB8', 'takeout': 'Q9VBV3', 'clock': 'A0A9P0IXZ3',
          'dmclock': 'O61735'}
pdb = lambda a: f'{AF}/AF-{a}-F1-model_v6.pdb'
have = lambda a: os.path.exists(pdb(a)) and '\nATOM  ' in open(pdb(a)).read()
missing = [a for a in MODELS.values() if not have(a)]
if missing:
    print(f'NOTE: missing AlphaFold models {missing}; download from https://alphafold.ebi.ac.uk/entry/<acc>')


def plddt(acc):
    vals = {}
    for line in open(pdb(acc)):
        if line.startswith('ATOM') and line[12:16].strip() == 'CA':
            vals[int(line[22:26])] = float(line[60:66])
    return [vals[k] for k in sorted(vals)]


# ---- similarity numbers (CE on Ca atoms with pLDDT > 70) --------------------------------
cmd.delete('all')
for obj, acc in MODELS.items():
    if have(acc):
        cmd.load(pdb(acc), obj)
PAIRS = [('clk1', 'clk1_gm', 'AgCLK-1 vs same gene, genome model'),
         ('clk2', 'clk2_gm', 'AgCLK-2 vs same gene, genome model'),
         ('clk1', 'clk2', 'AgCLK-1 vs AgCLK-2'),
         ('clk1', 'takeout', 'AgCLK-1 vs fly Takeout'),
         ('clk2', 'takeout', 'AgCLK-2 vs fly Takeout'),
         ('clk1', 'clock', 'AgCLK-1 vs Aphid CLOCK (real)'),
         ('clk2', 'clock', 'AgCLK-2 vs Aphid CLOCK (real)'),
         ('clock', 'dmclock', 'Aphid CLOCK (real) vs fly CLOCK')]
rows = []
for a, b, lab in PAIRS:
    if not (have(MODELS[a]) and have(MODELS[b])):
        rows.append([lab, 'model missing', 0]); continue
    try:
        r = cmd.cealign(f'{b} and b>70 and name CA', f'{a} and b>70 and name CA')
        rows.append([lab, f"{r['RMSD']:.1f}", r['alignment_length']])
    except Exception:  # CE fails when there is no alignable core
        rows.append([lab, 'no alignment', 0])
with open('data/structure_comparison.tsv', 'w') as f:
    w = csv.writer(f, delimiter='\t'); w.writerow(['comparison', 'CE_RMSD_A', 'aligned_CA']); w.writerows(rows)
print(rows)

# ---- figure ---------------------------------------------------------------------------
S.setup()
FW, X0 = S.FIG_W, 0.2
yA, yB = 0.95, 4.15
yC = yB + 3.35
FH = yC + 3.75
fig = plt.figure(figsize=(FW, FH))
fx = lambda inch: inch / FW
fy = lambda inch: 1 - inch / FH

S.title(fig, 'Scoring the folds: "AgCLK-1/-2" match Takeout, not CLOCK', y=fy(0.15), x=fx(X0))

# A: AlphaFold confidence
S.panel(fig, fx(X0), fy(yA), 'A', 'AlphaFold confidence along each protein')
axp = fig.add_axes([fx(0.85), fy(yA + 2.25), fx(FW - 1.05), 1.7 / FH])
for acc, lab, col, ls in [('A0AAU8BD58', 'AgCLK-1', S.PAPER, '-'), ('A0AAU8BDF5', 'AgCLK-2', '#E39A8F', '-'),
                          ('Q9VBV3', 'Fly Takeout', '#E8871E', '-'), ('A0A9P0IXZ3', 'Aphid CLOCK (real)', S.TRUE, '-'),
                          ('O61735', 'Fly CLOCK', '#5E7FA8', '-')]:
    v = plddt(acc)
    axp.plot(range(1, len(v) + 1), v, color=col, lw=1.1, ls=ls, label=lab)
axp.axhline(70, ls=':', color=S.NOTE, lw=0.9)
axp.set_ylim(0, 100); axp.set_yticks([0, 50, 70, 100]); axp.set_xlim(0, 1040)
axp.set_xlabel('Residue'); axp.set_ylabel('pLDDT')
axp.legend(loc='lower left', ncol=5, bbox_to_anchor=(-0.08, 1.0), handlelength=1.2, columnspacing=0.8,
           fontsize=S.TICK_PT)
axp.spines[['top', 'right']].set_visible(False)

# B: what RMSD measures (schematic backbones)
S.panel(fig, fx(X0), fy(yB), 'B', 'What RMSD measures')
t = np.linspace(0, 1, 13)
base = np.c_[t * 2.0, 0.45 * np.sin(2 * np.pi * 1.1 * t) + 0.12 * np.sin(2 * np.pi * 3 * t)]
rng = np.random.default_rng(7)
similar = base + rng.normal(0, 0.07, base.shape)
different = np.c_[1.0 + 0.62 * np.cos(2 * np.pi * 0.85 * t + 0.6), 0.62 * np.sin(2 * np.pi * 0.85 * t + 0.6)]
P1, P2 = '#1F5FA8', '#E8871E'
cases = [('Identical', 'RMSD = 0 Å', base, base),
         ('Same fold, small shifts', 'RMSD 1–3 Å', base, similar),
         ('Different folds', 'RMSD large', base, different)]
cw = (FW - 2 * X0) / 3
for i, (head, val, p, q) in enumerate(cases):
    ax = fig.add_axes([fx(X0 + i * cw + 0.12), fy(yB + 1.85), fx(cw - 0.24), 1.35 / FH])
    for (x1, y1), (x2, y2) in zip(p, q):
        ax.plot([x1, x2], [y1, y2], color='0.35', lw=0.8, ls=(0, (2, 1.5)), zorder=1)
    for pts, col, z in [(p, P1, 2), (q, P2, 3)]:
        ax.plot(pts[:, 0], pts[:, 1], color=col, lw=2.4, alpha=0.55, solid_capstyle='round', zorder=z)
        ax.scatter(pts[:, 0], pts[:, 1], s=16, color=col, alpha=0.55, lw=0, zorder=z)
    ax.set_xlim(-0.2, 2.2); ax.set_ylim(-0.75, 0.75); ax.set_aspect('equal'); ax.axis('off')
    fig.text(fx(X0 + i * cw + cw / 2), fy(yB + 0.42), head, ha='center', va='baseline', fontsize=S.BODY_PT, color=S.INK)
    fig.text(fx(X0 + i * cw + cw / 2), fy(yB + 2.12), val, ha='center', va='baseline', fontsize=S.BODY_PT,
             color=S.INK, fontweight='bold')
fig.legend(handles=[plt.Line2D([], [], color=P1, lw=2.4, alpha=0.55, label='Protein 1'),
                    plt.Line2D([], [], color=P2, lw=2.4, alpha=0.55, label='Protein 2 (superposed)'),
                    plt.Line2D([], [], color='0.35', lw=0.8, ls=(0, (2, 1.5)), label='distance d between matched atoms')],
           loc='upper left', bbox_to_anchor=(fx(X0), fy(yB + 2.32)), ncol=3, handlelength=1.6, columnspacing=1.2,
           borderaxespad=0, fontsize=S.TICK_PT)
S.note(fig, fx(X0), fy(yB + 2.78),
       'RMSD = square root of the mean of d\u00b2 over the N residues matched; lower = more similar. '
       'Always read it with N.', va='baseline')

# C: similarity table
S.panel(fig, fx(X0), fy(yC), 'C', 'How similar are the folds?')
axt = fig.add_axes([fx(X0), fy(yC + 2.62), fx(FW - 2 * X0), 2.37 / FH]); axt.axis('off')
tab = axt.table(cellText=rows, colLabels=['Pair', 'RMSD (Å)', 'Residues matched'],
                loc='upper left', cellLoc='left', colLoc='left', colWidths=[0.56, 0.18, 0.26])
tab.auto_set_font_size(False); tab.set_fontsize(S.BODY_PT); tab.scale(1, 1.45)
for (i, j), cell in tab.get_celld().items():
    cell.set_edgecolor(S.RULE); cell.set_linewidth(0.6)
    if i == 0:
        cell.set_text_props(fontweight='bold', color=S.INK); cell.set_facecolor('#F4F4F4')
S.note(fig, fx(X0), fy(yC + 2.73),
       'AgCLK-1 = GenBank XCD14292.1 = UniProt A0AAU8BD58, identical to NCBI RefSeq XP_027849190.1 (LOC114128807).\n'
       'AgCLK-2 = GenBank XCD14293.1 = UniProt A0AAU8BDF5, identical to NCBI RefSeq XP_027849189.2.\n'
       'Genome models (UniProt reference proteome): AgCLK-1 gene A0A9P0JFT8 (APHIGO_LOCUS9951), 269 of 270 residues\n'
       'identical; AgCLK-2 gene A0A9P0JCB8 (APHIGO_LOCUS9952), truncated, = AgCLK-2 residues 67\u2013248.',
       va='top')

S.save(fig, 'Fig4_structure_metrics')  # png, pdf and svg; text stays live text (see figstyle)
print('wrote figures/Fig4_structure_metrics.*')
