"""Build GenBank TPA submission files for the Triantha occidentalis plastome (FASTA + 5-column feature table)."""
import csv, re, os, sys
SRC = '/home/claude/carnivory-ndh-loss/data/plastomes/new_sequences/TRIOCC_ERR8268345.gb'
EVID = '/home/claude/carnivory-ndh-loss/data/verification/phaseA/pan_gene_evidence.csv'
OUT = sys.argv[1]
os.makedirs(OUT, exist_ok=True)

PRODUCT = {
 'accD': 'acetyl-CoA carboxylase carboxyltransferase beta subunit', 'atpA': 'ATP synthase CF1 alpha subunit', 'atpB': 'ATP synthase CF1 beta subunit',
 'atpE': 'ATP synthase CF1 epsilon subunit', 'atpF': 'ATP synthase CF0 B subunit', 'atpH': 'ATP synthase CF0 C subunit', 'atpI': 'ATP synthase CF0 A subunit',
 'ccsA': 'cytochrome c heme attachment protein', 'cemA': 'envelope membrane protein', 'clpP': 'ATP-dependent Clp protease proteolytic subunit',
 'infA': 'translation initiation factor 1', 'matK': 'maturase K', 'petA': 'cytochrome f', 'petB': 'cytochrome b6', 'petD': 'cytochrome b6/f complex subunit IV',
 'petG': 'cytochrome b6/f complex subunit V', 'petL': 'cytochrome b6/f complex subunit VI', 'petN': 'cytochrome b6/f complex subunit VIII',
 'psaA': 'photosystem I P700 chlorophyll a apoprotein A1', 'psaB': 'photosystem I P700 chlorophyll a apoprotein A2', 'psaC': 'photosystem I subunit VII',
 'psaI': 'photosystem I subunit VIII', 'psaJ': 'photosystem I subunit IX', 'psbA': 'photosystem II protein D1', 'psbB': 'photosystem II CP47 chlorophyll apoprotein',
 'psbC': 'photosystem II CP43 chlorophyll apoprotein', 'psbD': 'photosystem II protein D2', 'psbE': 'cytochrome b559 alpha subunit', 'psbF': 'cytochrome b559 beta subunit',
 'psbH': 'photosystem II protein H', 'psbI': 'photosystem II protein I', 'psbJ': 'photosystem II protein J', 'psbK': 'photosystem II protein K',
 'psbL': 'photosystem II protein L', 'psbM': 'photosystem II protein M', 'psbN': 'photosystem II protein N', 'psbT': 'photosystem II protein T',
 'psbZ': 'photosystem II protein Z', 'rbcL': 'ribulose-1,5-bisphosphate carboxylase/oxygenase large subunit', 'rpoA': 'RNA polymerase alpha subunit',
 'rpoB': 'RNA polymerase beta subunit', 'rpoC1': "RNA polymerase beta' subunit", 'rpoC2': "RNA polymerase beta'' subunit",
 'ycf1': 'hypothetical chloroplast RF19', 'ycf2': 'hypothetical chloroplast RF21', 'ycf3': 'photosystem I assembly protein Ycf3', 'ycf4': 'photosystem I assembly protein Ycf4',
 'ndhA': 'NADH-plastoquinone oxidoreductase subunit 1', 'ndhB': 'NADH-plastoquinone oxidoreductase subunit 2', 'ndhC': 'NADH-plastoquinone oxidoreductase subunit 3',
 'ndhD': 'NADH-plastoquinone oxidoreductase subunit 4', 'ndhE': 'NADH-plastoquinone oxidoreductase subunit 4L', 'ndhF': 'NADH-plastoquinone oxidoreductase subunit 5',
 'ndhG': 'NADH-plastoquinone oxidoreductase subunit 6', 'ndhH': 'NADH-plastoquinone oxidoreductase subunit 7', 'ndhI': 'NADH-plastoquinone oxidoreductase subunit I',
 'ndhJ': 'NADH-plastoquinone oxidoreductase subunit J', 'ndhK': 'NADH-plastoquinone oxidoreductase subunit K',
}
def product(g):
    if g in PRODUCT: return PRODUCT[g]
    m = re.match(r'rpl(\d+)', g)
    if m: return f'ribosomal protein L{m.group(1)}'
    m = re.match(r'rps(\d+)', g)
    if m: return f'ribosomal protein S{m.group(1)}'
    m = re.match(r'rrn([\d.]+)', g)
    if m: return f'{m.group(1)}S ribosomal RNA'
    return None

calls = {r['gene']: r['final'] for r in csv.DictReader(open(EVID)) if r['accession'] == 'TRIOCC_ERR8268345'}

txt = open(SRC).read()
feat_txt = txt.split('FEATURES', 1)[1].split('ORIGIN', 1)[0]
seq = re.sub(r'[^acgtnACGTN]', '', txt.split('ORIGIN', 1)[1]).upper()
feats = []
cur = None
for line in feat_txt.splitlines()[1:]:
    if line[5:6] != ' ' and line[5:21].strip():
        key = line[5:21].strip(); loc = line[21:].strip(); cur = [key, loc, {}]; feats.append(cur)
    elif cur and line.strip().startswith('/'):
        k, _, v = line.strip()[1:].partition('='); cur[2][k] = v.strip('"')
    elif cur and line.strip():
        cur[1] += line.strip()

def spans(loc):
    comp = loc.startswith('complement(')
    inner = loc[len('complement('):-1] if comp else loc
    inner = inner[5:-1] if inner.startswith('join(') else inner
    out = []
    for part in inner.split(','):
        a, b = part.replace('<', '').replace('>', '').split('..')
        out.append((int(a), int(b)))
    if comp:  # complement(join(a..b,c..d)) -> listed from the 5' end of the gene
        return [(b, a) for a, b in reversed(out)]
    return out

lines = ['>Feature TRIOCC_plastome']
gap_start = seq.find('N' * 100) + 1
lines += [f'{gap_start}\t{gap_start + 99}\tassembly_gap', '\t\t\testimated_length\tunknown', '\t\t\tgap_type\twithin scaffold', '\t\t\tlinkage_evidence\tunspecified']
n_cds = n_pseudo = n_rna = 0
for key, loc, q in feats:
    g = q.get('gene', '')
    if key == 'gene': continue
    sp = spans(loc)
    call = calls.get(g, 'F')
    pseudo = call in ('P',) or (g.startswith('ndh') and call != 'F')
    if call == '-':  # deleted genes are not annotated
        continue
    lines.append(f'{sp[0][0]}\t{sp[-1][1]}\tgene')
    lines.append(f'\t\t\tgene\t{g}')
    if pseudo:
        lines.append('\t\t\tpseudogene\tunprocessed'); n_pseudo += 1
        lines.append('\t\t\tnote\tpseudogene: frameshift, premature stop codon or truncated open reading frame; read-confirmed')
        continue
    first = True
    for a, b in sp:
        lines.append(f'{a}\t{b}\t{key}' if first else f'{a}\t{b}'); first = False
    p = product(g)
    if p: lines.append(f'\t\t\tproduct\t{p}')
    if key == 'CDS':
        lines.append(f'\t\t\tgene\t{g}'); n_cds += 1
    else:
        lines.append(f'\t\t\tgene\t{g}'); n_rna += 1
open(f'{OUT}/Triantha_occidentalis_plastome.tbl', 'w').write('\n'.join(lines) + '\n')
with open(f'{OUT}/Triantha_occidentalis_plastome.fsa', 'w') as fh:
    fh.write('>TRIOCC_plastome [organism=Triantha occidentalis] [location=chloroplast] [gcode=11] [topology=linear] '
             '[note=TPA assembly of ENA run ERR8268345; assembled with GetOrganelle v1.8.0.1]\n')
    for i in range(0, len(seq), 70): fh.write(seq[i:i + 70] + '\n')
print('length', len(seq), 'gap at', gap_start, 'CDS', n_cds, 'RNA', n_rna, 'pseudogenes', n_pseudo,
      'deleted', [g for g, c in calls.items() if c == '-'], 'P calls', [g for g, c in calls.items() if c == 'P'])
