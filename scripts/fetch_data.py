"""Download the public input data.

Default: fetch only what is NOT committed to the repository, i.e. the A. gossypii RefSeq
proteome and transcriptome (NCBI Datasets, assembly GCF_020184175.1, ~100 MB unpacked), and
check them against data/checksums.sha256.

--refresh-snapshot: also re-download the small committed snapshot (paper GenBank records,
RefSeq extras, UniProt entries, InterPro matches, Pfam HMMs). Databases are updated over time,
so a refreshed snapshot can differ from the one the committed results were built from.

Not handled here (see README): AlphaFold DB models (committed; the AlphaFold file server refuses
scripted downloads), the web lookups of scripts/timeless_crosscheck.py (cached; --refresh) and the
paper PDF (copyrighted, never committed).
"""
import argparse, gzip, hashlib, io, os, sys, time, urllib.request, zipfile

os.chdir(os.path.dirname(os.path.abspath(__file__)) + '/..')
UA = {'User-Agent': 'agclk-audit-fetch/1.0 (python-urllib)'}
EUTILS = 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi'
DATASETS = 'https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/GCF_020184175.1/download'
# UniProt accessions: the list in data/targets.tsv (paper proteins, real A. gossypii clock genes, references)
UNIPROT = [l.split('\t')[1] for l in open('data/targets.tsv').read().splitlines()[1:] if l.strip()]
PFAM = ['PF00010', 'PF00989', 'PF04821', 'PF05029', 'PF06585', 'PF07962', 'PF08447', 'PF12114', 'PF14598']
REFSEQ_EXTRA = ['XP_050063593.1', 'XP_050054653.1', 'XP_050066511.1', 'XP_027851636.1', 'XP_050060523.1',
                'XP_027849190.1', 'XP_027849189.2']


def get(url, tries=4):
    for i in range(tries):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=300) as r:
                return r.read()
        except Exception as e:  # transient network / rate-limit errors
            err = e; time.sleep(3 * (i + 1))
    sys.exit(f'download failed: {url}\n  {err}')


def save(path, data):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    open(path, 'wb').write(data); print(f'  wrote {path} ({len(data):,} bytes)')


def genome(force=False):
    if not force and verify(quiet=True):
        print('genome files present and verified (data/checksums.sha256); use --force to download again'); return
    for kind, folder in (('PROT_FASTA', 'data/agos_proteome'), ('RNA_FASTA', 'data/agos_rna')):
        print(f'NCBI Datasets GCF_020184175.1 {kind}')
        zipfile.ZipFile(io.BytesIO(get(f'{DATASETS}?include_annotation_type={kind}'))).extractall(folder)
    verify()


def verify(quiet=False):
    bad = 0
    for line in open('data/checksums.sha256'):
        digest, path = line.split(maxsplit=1); path = path.strip()
        if not os.path.exists(path):
            bad += 1; quiet or print(f'  MISSING {path}'); continue
        ok = hashlib.sha256(open(path, 'rb').read()).hexdigest() == digest
        bad += not ok; quiet or print(f"  {'ok      ' if ok else 'CHANGED '} {path}")
    if bad and not quiet:
        print('Some genome files are missing or differ from the versions used for the committed results.')
    return bad == 0


def snapshot():
    print('GenBank records of the paper (OR160346-9) and their proteins')
    save('data/paper_genbank.gb', get(f'{EUTILS}?db=nuccore&id=OR160346,OR160347,OR160348,OR160349&rettype=gb&retmode=text'))
    save('data/paper_proteins.fasta', get(f'{EUTILS}?db=protein&id=XCD14292.1,XCD14293.1,XCD14294.1,XCD14295.1&rettype=fasta&retmode=text'))
    save('data/refseq_extra.fasta', get(f"{EUTILS}?db=protein&id={','.join(REFSEQ_EXTRA)}&rettype=fasta&retmode=text"))
    print('UniProt entries and InterPro matches')
    for a in UNIPROT:
        save(f'data/uniprot/{a}.fasta', get(f'https://rest.uniprot.org/uniprotkb/{a}.fasta'))
        save(f'data/uniprot/{a}.json', get(f'https://rest.uniprot.org/uniprotkb/{a}.json'))
        save(f'data/interpro/{a}.json', get(f'https://www.ebi.ac.uk/interpro/api/entry/all/protein/uniprot/{a}/?page_size=200'))
    print('Pfam HMMs (InterPro API)')
    hmms = []
    for p in PFAM:
        gz = get(f'https://www.ebi.ac.uk/interpro/api/entry/pfam/{p}?annotation=hmm')
        save(f'data/pfam/{p}.hmm.gz', gz); hmms.append(gzip.decompress(gz))
    save('data/pfam/selected.hmm', b''.join(hmms))


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--refresh-snapshot', action='store_true', help='also re-download the committed small data')
    ap.add_argument('--verify', action='store_true', help='only check the genome files against data/checksums.sha256')
    ap.add_argument('--force', action='store_true', help='download the genome files even if present')
    a = ap.parse_args()
    if a.verify:
        verify()
    else:
        if a.refresh_snapshot:
            snapshot()
        genome(force=a.force)
