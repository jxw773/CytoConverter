import re, sys, csv
src, out = sys.argv[1], sys.argv[2]
lines = [re.sub(r'[\x00-\x08\x0b-\x1f]', '', l) for l in open(src, encoding='utf-8').read().split('\n')]
lines = [re.sub(r'(^|\s)aryotype\b', r'\1Karyotype', l) for l in lines]
chapters = {}
KW = set('idem sl sdl ish nuc arr seq ogm rsa mat pat dmat dpat inh dn chi mos cp con wcp pcp amp dim enh rev neg pos pter qter cen mar der dic inv ins del dup add hsr upd umat upat trp qdp ider idic rob cth cx fra mlpa qpcr sce stk sat var mos xma ' \
         'or with less more and cells nuclei sep'.split())
def is_prose(t):
    words = re.findall(r"(?<![\w(\[;:.,+-])[A-Za-z]{4,}(?![\w)\];:(\[])", t)
    words = [w for w in words if w.lower() not in KW and not re.fullmatch(r'[A-Z0-9]+', w)]
    return len(words) >= 3 or bool(re.match(r'\s*(Karyotype|Shows|A |An |The |This |Note|In |Interphase|Metaphase|Microarray|Sequenc|Genome|Analysis|Results?|Loss|Gain|Female|Male|Copy|Cells?|Nuclear|Mosaic|Constitutional|Prenatal|FISH|Abnormal|Normal|Duplication|Deletion|Two|One|Three|Four|Both|An?\b|Signal|Hybridi|Detected|Clone|Tumor|Neoplas|Bone|Blood|Mixed|Chimer|Fusion|Translocation|Inversion|Insertion|Isochrom|Ring|Polar|Tetraploid|Triploid|Near|Paternal|Maternal|Uniparental|Region|Absence|Presence|Amplif|Homozyg|Heterozyg|Partial|Whole|Complex|Chromo|Break|Unbalanced|Balanced|Derivative|Marker|Additional|Unknown|Variant|Reads?|Methyl|Expansion|Contraction|Repeat|Probes?|Targeted|Optical|Sample|Here|Thus|There|It |If |When|As |For |Also|Because|Since|Due)\b', t))
NUMRE = re.compile(r'^(\s*)([ivxl]{1,6})\.(?:\s+(\S.*?)|(\d\S*.*?))?\s*$')
RULERE = re.compile(r'^(\s*)([a-z])\.\s+(\S.*)$')
SECRE = re.compile(r'^\s*(\d{1,2}(?:\.\d+)+)\s{2,}([A-Z][^\t]*?)\s*$')
CHRE = re.compile(r'^\s*(\d{1,2})\s{3,}([A-Z][A-Za-z ()/,-]+?)\s*$')
def notation_start(t):
    if not t: return True
    tok = t.split()[0]
    if tok.startswith('//') or tok.lower() in ('sseq', 'rsa-ms', 'cht'): return True
    return bool(re.search(r'[\d,(\[]', tok)) or tok.lower() in ('ish','nuc','arr','seq','ogm','rsa','mos','chi','46','45','47','92','69')
used = set(); rows = []; chap = sec = sectitle = ''; rule = ''; cur = None; mode = None
def flush():
    global cur
    if cur:
        cur['notation'] = [n for n in cur['notation'] if n]
        rows.append(cur)
    cur = None
for ln_no, ln in enumerate(lines, 1):
    if 'Cytogenet Genome Res' in ln or 'DOI: 10.1159' in ln or ln.strip() in ('', ):
        if cur and ln.strip() == '' and mode == 'expl': pass
        continue
    if ln_no < 150: continue
    m = CHRE.match(ln)
    if m and int(m.group(1)) <= 12 and not NUMRE.match(ln):
        flush(); chap = m.group(1); chapters[chap] = m.group(2); sec = chap; sectitle = m.group(2); rule = ''; continue
    m = SECRE.match(ln)
    if m and m.group(1).split('.')[0] == chap:
        flush(); sec, sectitle, rule = m.group(1), m.group(2), ''; continue
    m = NUMRE.match(ln)
    if m and m.group(4): m = NUMRE.match(ln.replace(m.group(2) + '.', m.group(2) + '. ', 1))
    head = re.split(r'\t+', m.group(3) or '')[0] if m else ''
    if m and notation_start(head) and not is_prose(head):
        flush()
        first = (m.group(3) or '').strip()
        inline_expl = ''
        if '\t' in first:
            a, b = re.split(r'\t+\s*', first, 1)
            if is_prose(b) or re.match(r'[A-Z][a-z]', b): first, inline_expl = a.strip(), b.strip()
        cur = dict(chapter=chap, chapter_title=chapters.get(chap, ''), section=sec, section_title=sectitle, rule=rule, num=m.group(2), line=ln_no, notation=[[first] if first else []], expl=[inline_expl] if inline_expl else [])
        used.add(ln_no)
        if inline_expl: mode = 'expl'; continue
        mode = 'not'; continue
    m = RULERE.match(ln) if not NUMRE.match(ln) or not cur or (NUMRE.match(ln).group(2) in 'il' and is_prose(NUMRE.match(ln).group(3) or '')) else None
    if m and is_prose(m.group(3)) and (not cur or len(m.group(1)) <= 10):
        flush(); rule = m.group(2); continue
    if cur is None: continue
    t = ln.strip()
    if t == 'or':
        cur['notation'].append([]); mode = 'not'; continue
    if mode == 'not' and not is_prose(t):
        cur['notation'][-1].append(t); used.add(ln_no); continue
    if mode == 'not' and cur['notation'][-1] == []:
        cur['notation'].pop()
    mode = 'expl'; cur['expl'].append(t)
flush()
# ---- inline examples inside rule text (not numbered) ----
KARY = re.compile(r'(?<![\w(\[/.,])((?:mos |chi )?\d{2,3}(?:[~∼–-]\d{2,3})?(?:<\dn>)?,[^\s;]*[XYU(][^\s]*)')
TECH = re.compile(r'^\s*(?:•\s*)?((?:nuc ish|ish|arr|seq|sseq|ogm|rsa(?:-ms)?)(?:\[[^\]]+\])?\s+\S.*?)\s*(?:\(see [^)]*\))?\.?\s*$')
inline = []
cs = cn = st = ''
for ln_no, ln in enumerate(lines, 1):
    if ln_no < 150 or ln_no in used or 'Cytogenet Genome Res' in ln or 'DOI: 10.1159' in ln: continue
    m = CHRE.match(ln)
    if m and int(m.group(1)) <= 12: cn = m.group(1); cs = cn; st = m.group(2); continue
    m = SECRE.match(ln)
    if m and m.group(1).split('.')[0] == cn: cs, st = m.group(1), m.group(2); continue
    if cn in ('', '3'): continue
    m = TECH.match(ln)
    if m and not is_prose(m.group(1)):
        inline.append((cn, cs, st, m.group(1).rstrip('.,'), ln.strip(), ln_no)); continue
    for k in KARY.finditer(ln):
        v = k.group(1).rstrip('.,;')
        while v.endswith(')') and v.count(')') > v.count('('): v = v[:-1].rstrip('.,;')
        if re.search(r'\d', v) and ('(' in v or re.search(r',[XYU]', v)):
            inline.append((cn, cs, st, v, ln.strip(), ln_no))
def join(parts):
    s = ''
    for p in parts:
        if not s: s = p
        elif s.endswith((',', ';', '(', '/', '::', '→', '-', '–', ':')) or p.startswith((',', ')', ';', '/', '::', '→', '[', '(')): s += p
        else: s += ' ' + p
    return s
def norm(s):
    s = re.sub(r'\s*→\s*', '→', s)
    s = re.sub(r',\s+', ',', s) if not s.startswith(('arr', 'seq', 'ogm')) else s
    return s
def ascii_(s):
    for a, b in (('×', 'x'), ('→', '->'), ('′', "'"), ('–', '-'), ('−', '-'), ('∼', '~'), ('~', '~'), ('≥', '>='), ('≤', '<='), ('\u00a0', ' ')):
        s = s.replace(a, b)
    return s
with open(out, 'w', newline='', encoding='utf-8') as f:
    w = csv.writer(f, delimiter='\t', lineterminator='\n')
    w.writerow(['example_id', 'chapter', 'chapter_title', 'section', 'section_title', 'rule', 'example', 'notation', 'alternative_notation', 'technology', 'explanation', 'pdf_text_line', 'notation_ascii'])
    for k, r in enumerate(rows, 1):
        nots = [norm(join(n)) for n in r['notation']]
        main = nots[0] if nots else ''
        tech = 'sequencing' if 'seq[' in main or main.startswith('seq') else 'ogm' if 'ogm' in main else 'microarray' if 'arr' in main else 'rsa' if 'rsa' in main else 'ish' if 'ish' in main else 'karyotype'
        w.writerow([f'ISCN{k:04d}', r['chapter'], r['chapter_title'], r['section'], r['section_title'], r['rule'], r['num'], main, ' | '.join(nots[1:]), tech, ' '.join(r['expl']), r['line'], ascii_(main)])
    n = len(rows)
    for j, (cn, cs, st, v, ctx, ln_no) in enumerate(inline, 1):
        k = ln_no
        while v.count('(') > v.count(')') and k < ln_no + 3:
            nxt = lines[k].strip(); k += 1
            nxt = re.split(r'\s{2,}|\s\(see |(?<=\))\.\s', nxt)[0]
            v = (v + nxt).rstrip('.,;')
        tech = 'sequencing' if v.startswith(('seq', 'sseq')) else 'ogm' if v.startswith('ogm') else 'microarray' if v.startswith('arr') else 'rsa' if v.startswith('rsa') else 'ish' if 'ish' in v else 'karyotype'
        w.writerow([f'ISCN{n + j:04d}', cn, chapters.get(cn, ''), cs, st, '', 'inline', norm(v), '', tech, 'In text: ' + ctx, ln_no, ascii_(norm(v))])
print(len(rows), 'numbered', len(inline), 'inline')
