#!/usr/bin/env python3
"""Annotates every somatic site of the panel with gene, canonical transcript (GENCODE tag Ensembl_canonical),
codon and amino-acid change. Strain sites (class strain) and the catalogues of other cell lines (classes line_*)
are skipped. The calculation is the same as in the independent checker used during the analysis (not part of
this release), with the CDS sequences fetched in batches.

Usage: annotate_panel.py <panel/sites.tsv> <output.tsv>
Output columns: chrom pos ref alt site_name panel_class gene transcript strand codon_ref codon_alt protein_change
effect; a summary (class, effect, count) goes to stdout.

Environment:
  MC38_REF       reference FASTA with .fai index (required; GRCm39 primary assembly)
  MC38_GTF       gene annotation, gzip-compressed GTF (required; GENCODE vM36 primary assembly)
  MC38_SAMTOOLS  samtools executable (default: samtools on PATH)"""
import gzip, re, subprocess, sys, collections, os
SIT, OUT = sys.argv[1], sys.argv[2]
FA = os.environ['MC38_REF']
GTF = os.environ['MC38_GTF']
SAM = os.environ.get('MC38_SAMTOOLS', 'samtools')
SKIP = ('strain',)
sites = []
for l in open(SIT):
    f = l.rstrip('\n').split('\t')
    if len(f) >= 6 and f[5] not in SKIP and not f[5].startswith('line_'): sites.append((f[0], int(f[1]), f[2], f[3], f[4], f[5]))
bychr = collections.defaultdict(list)
for s in sites: bychr[s[0]].append(s[1])
for c in bychr: bychr[c] = sorted(set(bychr[c]))
import bisect
def has(c, s, e):
    L = bychr.get(c)
    if not L: return False
    i = bisect.bisect_left(L, s); return i < len(L) and L[i] <= e
def attr(s, k):
    m = re.search(k + ' "([^"]+)"', s); return m.group(1) if m else ''
T = {}; keep = set()
with gzip.open(GTF, 'rt') as fh:
    for l in fh:
        if l[0] == '#': continue
        f = l.rstrip('\n').split('\t')
        if f[0] not in bychr: continue
        if f[2] == 'transcript':
            if 'tag "Ensembl_canonical"' in f[8] and attr(f[8], 'transcript_type') == 'protein_coding' and has(f[0], int(f[3]), int(f[4])):
                tid = attr(f[8], 'transcript_id'); keep.add(tid)
                T[tid] = dict(id=tid, chrom=f[0], strand=f[6], cds=[], gene=attr(f[8], 'gene_name'), start=int(f[3]), end=int(f[4]), nf='cds_start_NF' in f[8])
        elif f[2] == 'CDS':
            tid = attr(f[8], 'transcript_id')
            if tid in keep: T[tid]['cds'].append((int(f[3]), int(f[4]), int(f[7])))
regs = sorted({(t['chrom'], s, e) for t in T.values() for s, e, _ in t['cds']}); seqs = {}
for i in range(0, len(regs), 4000):
    blk = regs[i:i + 4000]; open(OUT + '.reg', 'w').write(''.join('%s:%d-%d\n' % r for r in blk))
    txt = subprocess.run([SAM, 'faidx', FA, '-r', OUT + '.reg'], capture_output=True, text=True, check=True).stdout
    for rec in txt.split('>')[1:]:
        h, s = rec.split('\n', 1); c, r = h.rsplit(':', 1); a, b = r.split('-'); seqs[(c, int(a), int(b))] = s.replace('\n', '').upper()
os.remove(OUT + '.reg')
CMP = str.maketrans('ACGTN', 'TGCAN'); rc = lambda s: s.translate(CMP)[::-1]
B = 'TCAG'; AA = 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'
CODE = {a + b + c: AA[16 * i + 4 * j + k] for i, a in enumerate(B) for j, b in enumerate(B) for k, c in enumerate(B)}
def annotate(t, pos, alt):
    neg = t['strand'] == '-'; segs = sorted(t['cds'], reverse=neg)
    if not segs: return None
    seq = ''; idx = None
    for s, e, ph in segs:
        g = seqs[(t['chrom'], s, e)]
        if s <= pos <= e: idx = len(seq) + ((e - pos) if neg else (pos - s))
        seq += rc(g) if neg else g
    if idx is None: return None
    ph0 = segs[0][2]; i = idx - ph0
    if i < 0: return None
    aapos = i // 3 + 1; k = i % 3; cod = seq[ph0 + (aapos - 1) * 3: ph0 + aapos * 3]
    if len(cod) < 3 or 'N' in cod: return None
    a = rc(alt) if neg else alt; mut = cod[:k] + a + cod[k + 1:]
    return cod, mut, CODE[cod], aapos, CODE[mut]
bytx = collections.defaultdict(list)
for t in T.values(): bytx[t['chrom']].append(t)
n = collections.Counter()
with open(OUT, 'w') as o:
    o.write('chrom\tpos\tref\talt\tsite_name\tpanel_class\tgene\ttranscript\tstrand\tcodon_ref\tcodon_alt\tprotein_change\teffect\n')
    for c, p, r, a, name, cl in sites:
        best = None; gene = ''
        for t in bytx[c]:
            if t['start'] <= p <= t['end']:
                gene = gene or t['gene']; x = annotate(t, p, a)
                if x: best = (t, x); break
        if best:
            t, (cod, mut, a1, pos, a2) = best
            eff = 'synonymous' if a1 == a2 else 'nonsense' if a2 == '*' else 'stop_lost' if a1 == '*' else 'missense'
            o.write('\t'.join(map(str, [c, p, r, a, name, cl, t['gene'], t['id'] + ('(cds_start_NF)' if t['nf'] else ''), t['strand'], cod, mut, '%s%d%s' % (a1, pos, a2), eff])) + '\n')
        else:
            eff = 'non_coding_in_canonical_transcript' if gene else 'no_canonical_coding_transcript'
            o.write('\t'.join(map(str, [c, p, r, a, name, cl, gene, '', '', '', '', '', eff])) + '\n')
        n[(cl, eff)] += 1
for k, v in sorted(n.items()): print(k[0], k[1], v)
