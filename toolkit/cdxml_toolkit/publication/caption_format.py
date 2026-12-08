"""Typography metrics, rich-text caption/condition formatting, cell sizing, and Markush definition parsing."""
from __future__ import annotations

import re
from PIL import ImageFont
from rdkit import Chem
from ..text_formatting import _ELEMENTS, is_formula_label, subscript_matches


def font_for(style, size=None, bold=False):
    size = size or style['font_size']
    name = style.get('font','Arial')
    plain = (name+'.ttf', name.lower()+'.ttf', 'LiberationSans-Regular.ttf', 'DejaVuSans.ttf')
    heavy = (name+' Bold.ttf', name.lower()+'bd.ttf', name+'-Bold.ttf', 'LiberationSans-Bold.ttf', 'DejaVuSans-Bold.ttf')
    for candidate in (heavy + plain if bold else plain):
        try:
            return ImageFont.truetype(candidate, round(float(size)*8))
        except OSError:
            pass
    return ImageFont.load_default()


def text_width(value, style, size=None, bold=False):
    font = font_for(style,size,bold)
    return max((font.getlength(line)/8 for line in str(value).splitlines()), default=0)


def wrap(value, width, style):
    lines=[]
    for paragraph in str(value).split('\n'):
        line=''
        for char in paragraph:
            if line and text_width(line+char,style)>width:
                lines.append(line.rstrip()); line=''
            line+=char
        lines.append(line)
    return '\n'.join(lines)


def node_text(node):
    return ''.join(s.text or '' for s in node.iter('s')) if node is not None else ''


# Cell geometry, in multiples of the text size (10 pt by default). Journal scope tables hold
# 18 to 22 compounds on a page at body-text size, so a cell spends its height on the structure
# and its lines rather than on padding. Each value is the least that keeps check_pages' boxes
# apart: it pads a structure by 1.2 sizes and draws a caption from 1 size above its baseline to
# 0.3 below.
CELL = {
    'pad': 1.2,               # around the structure's atoms
    'caption_baseline': 2.3,  # from the lowest atom to the first caption baseline
    'line_advance': 1.25,     # from one caption line to the next, plus line_gap points
    'line_gap': 2.0,
    'wrapped_line': 1.5,      # extra advance for each wrapped line inside one caption
    'foot': 0.3,              # below the last baseline, plus foot_gap points
    'foot_gap': 4.0,
}


def _cell_metrics(spec):
    density = spec.get('density')
    if density == 'compact':
        return {
            'pad': 0.72,
            'caption_baseline': 1.85,
            'foot_gap': 3.0,
            'margin': 10.0,
            'gap': 11.0,
            'row_gap': 10.0,
            'min_cell_w': 56.0,
            'compact': True,
        }
    if density == 'balanced':
        return {
            'pad': 1.00,
            'caption_baseline': 2.05,
            'foot_gap': 4.5,
            'margin': 16.0,
            'gap': 24.0,
            'row_gap': 24.0,
            'min_cell_w': 64.0,
            'compact': True,
        }
    return {
        'pad': CELL['pad'],
        'caption_baseline': CELL['caption_baseline'],
        'foot_gap': CELL['foot_gap'],
        'margin': 16.0,
        'gap': 12.0,
        'row_gap': 12.0,
        'min_cell_w': 76.0 if spec.get('columns') else 100.0,
        'compact': False,
    }


# A secondary product shares its main product's cell, "+" between them, its structure grey and
# its number and yield black (Nature Communications PMC13594109, fig. 4: 14a + 14b).
SECONDARY_GAP = 18.0
SECONDARY_COLOR = '#808080'
# A group's name sits on its rule, a short piece before it and the rest after it (fig. 4).
BAND_LEAD = 12.0
BAND_GAP = 4.0
LINE_JOIN = ', '   # "3a, 64%": the number and the values that share its line


_FOOTNOTE = re.compile(r'\^([+-]|[A-Za-z0-9*\u2020\u2021\u00a7]+(?:,[A-Za-z0-9*\u2020\u2021\u00a7]+)*)')
_ITALIC_SPAN = re.compile(r'\*([^*\s][^*\n]*?[^*\s]|[^*\s])\*')
_COLOR_SPAN = re.compile(r'\{(#[0-9A-Fa-f]{6}):([^{}\n]+)\}')


_OPEN_COLOR_TAG = re.compile(r'\{(#[0-9A-Fa-f]{6}):')


def _close_open_color(text):
    active = []
    pos = 0
    while pos < len(text):
        m = _OPEN_COLOR_TAG.match(text, pos)
        if m:
            active.append(m.group(1))
            pos = m.end()
        elif text[pos] == '}' and active:
            active.pop()
            pos += 1
        else:
            pos += 1
    return text + ('}' * len(active)) if active else text


def _balance_color_lines(lines):
    out = []
    active = []
    for ln in lines:
        prefix = ''.join(f'{{{c}:' for c in active)
        pos = 0
        while pos < len(ln):
            m = _OPEN_COLOR_TAG.match(ln, pos)
            if m:
                active.append(m.group(1))
                pos = m.end()
            elif ln[pos] == '}' and active:
                active.pop()
                pos += 1
            else:
                pos += 1
        suffix = '}' * len(active)
        out.append(f'{prefix}{ln}{suffix}')
    return out


def _wrap_caption(value, max_width, style):
    """Wrap caption text by rendered plain width while preserving *italic*, {#RRGGBB:...}, and ^sup markup."""
    s = str(value)
    plain, _ = caption_runs(s)
    if text_width(plain, style) <= max_width:
        return s
    if s.startswith('*') and s.endswith('*') and s.count('*') == 2 and len(s) >= 2:
        wrapped = _wrap_caption(s[1:-1], max_width, style)
        return '\n'.join(f'*{ln}*' if ln else '' for ln in wrapped.splitlines())
    lines = []
    for para in s.split('\n'):
        words = para.split(' ')
        cur = ''
        for word in words:
            cand = f'{cur} {word}'.strip() if cur else word
            cand_plain, _ = caption_runs(_close_open_color(cand))
            if cur and text_width(cand_plain, style) > max_width:
                lines.append(cur)
                cur = word
            else:
                cur = cand
        cur_plain, _ = caption_runs(_close_open_color(cur))
        if ' ' not in cur and text_width(cur_plain, style) > max_width and '^' not in cur and '*' not in cur and '{' not in cur:
            lines.extend(wrap(cur, max_width, style).splitlines())
        else:
            lines.append(cur)
    return '\n'.join(_balance_color_lines(lines))
_FOOTNOTE_LEAD = re.compile(r'^(?:\^([A-Za-z0-9*\u2020\u2021\u00a7]+)|([a-z])(?=\s+[A-Z0-9(\[]))(\s+.*)$')
_LOCANT = re.compile(r'(?:(?<=^)|(?<=[\s(]))(?:(ortho|meta|para|ipso|cis|trans|syn|anti|endo|exo|tert|sec)(?=[-\s])'
                     r'|([NOSCPRZE])(?=-))')
_STEREO_PREFIX = re.compile(r'^(cis|trans|rac|syn|anti|endo|exo|ent|epi|meso|E|Z)(-\s*)(.+)$')


_SUBSCRIPT_SPAN = re.compile(r'([_^])\{([^{}\n]+)\}')


def _chemical_and_sub_runs(text):
    """Expand explicit _{...} subscripts, ^{...} superscripts, and automatic chemical-formula digit subscripts."""
    out = []
    plain_parts = []
    offset = 0
    for m in _SUBSCRIPT_SPAN.finditer(text):
        if m.start() > offset:
            chunk = text[offset:m.start()]
            plain_parts.append(chunk)
            out += chemical_runs(chunk) or [{'text': chunk}]
        marker, inner_txt = m.group(1), m.group(2)
        plain_parts.append(inner_txt)
        if marker == '_':
            out.append({'text': inner_txt, 'subscript': True})
        else:
            out.append({'text': inner_txt, 'superscript': True})
        offset = m.end()
    if offset < len(text):
        tail = text[offset:]
        plain_parts.append(tail)
        out += chemical_runs(tail) or [{'text': tail}]
    return ''.join(plain_parts), out


def _plain_chemical_and_italic_runs(piece):
    """Expand *italic* spans, explicit _{...} subscripts, and chemical formula subscripts inside a single uncolored piece."""
    out = []
    plain_parts = []
    offset = 0
    for m in _ITALIC_SPAN.finditer(piece):
        if m.start() > offset:
            p, r = _chemical_and_sub_runs(piece[offset:m.start()])
            plain_parts.append(p)
            out += r
        inner = m.group(1)
        p_in, r_in = _chemical_and_sub_runs(inner)
        plain_parts.append(p_in)
        for r in r_in:
            out.append({**r, 'italic': True})
        offset = m.end()
    if offset < len(piece):
        p, r = _chemical_and_sub_runs(piece[offset:])
        plain_parts.append(p)
        out += r
    return ''.join(plain_parts), out


def _italic_and_chemical_runs(piece):
    """Expand {#RRGGBB:...} color spans, *italic* spans, and chemical formula subscripts."""
    out = []
    plain_parts = []
    offset = 0
    for m in _COLOR_SPAN.finditer(piece):
        if m.start() > offset:
            p, runs = _plain_chemical_and_italic_runs(piece[offset:m.start()])
            plain_parts.append(p)
            out += runs
        col = m.group(1).upper()
        p_in, r_in = _plain_chemical_and_italic_runs(m.group(2))
        plain_parts.append(p_in)
        for r in r_in:
            out.append({**r, 'color': col})
        offset = m.end()
    if offset < len(piece):
        p, runs = _plain_chemical_and_italic_runs(piece[offset:])
        plain_parts.append(p)
        out += runs
    return ''.join(plain_parts), out


def caption_runs(text, bold=False):
    """(the text as it reads, runs or None) for a caption line.

    ``^b`` marks a footnote letter: it is drawn as an italic superscript and reads back as the
    letter alone ("40%^b" reads "40%b"). ``*text*`` marks an italic span (e.g. "*from thymol*").
    ``{#RRGGBB:text}`` colours an inline span (including nested formulas, italics, or ``^b`` markers).
    The compound label (``bold``) is drawn bold, with leading stereochemical prefixes
    (``cis-3a``, ``rac-2a``, ``E-1a``) in italic and subscripts only when it is a formula
    (``is_formula_label``: PhB(OH)2, not TS2); other lines get formula subscripts (``chemical_runs``).
    """
    color_segs, c_off = [], 0
    for cm in _COLOR_SPAN.finditer(text):
        if cm.start() > c_off:
            color_segs.append((text[c_off:cm.start()], None))
        color_segs.append((cm.group(2), cm.group(1).upper()))
        c_off = cm.end()
    if c_off < len(text):
        color_segs.append((text[c_off:], None))

    runs = []
    plain_parts = []
    for seg, seg_color in color_segs:
        pieces, offset = [], 0
        for m in _FOOTNOTE.finditer(seg):
            pieces += [(seg[offset:m.start()], False), (m.group(1), True)]
            offset = m.end()
        pieces.append((seg[offset:], False))
        for piece, mark in pieces:
            if not piece:
                continue
            seg_runs = []
            if mark:
                if piece in ('+', '-'):
                    sym = '+' if piece == '+' else '\u2212'
                    plain_parts.append(sym)
                    seg_runs.append({'text': sym, 'superscript': True})
                else:
                    plain_parts.append(piece)
                    seg_runs.append({'text': piece, 'superscript': True, 'italic': True})
            elif bold and is_formula_label(piece):
                plain_parts.append(piece)
                seg_runs += [{**r, 'bold': True} for r in chemical_runs(piece)]
            elif bold:
                sm = _STEREO_PREFIX.match(piece)
                if sm:
                    plain_parts.append(piece)
                    seg_runs.append({'text': sm.group(1), 'italic': True})
                    seg_runs.append({'text': sm.group(2)})
                    seg_runs.append({'text': sm.group(3), 'bold': True})
                elif any(tok in piece for tok in ('_{', '^{', '*')):
                    p_text, p_runs = _plain_chemical_and_italic_runs(piece)
                    plain_parts.append(p_text)
                    seg_runs += [{**r, 'bold': True} for r in p_runs]
                else:
                    plain_parts.append(piece)
                    seg_runs.append({'text': piece, 'bold': True})
            else:
                p_text, p_runs = _plain_chemical_and_italic_runs(piece)
                plain_parts.append(p_text)
                seg_runs += p_runs
            if seg_color:
                runs += [{**r, 'color': seg_color} for r in seg_runs]
            else:
                runs += seg_runs
    plain = ''.join(plain_parts)
    if not bold and all(set(r) == {'text'} for r in runs):
        return plain, None
    return plain, runs


def footnote_runs(footer):
    """Format multi-line footnotes with italic superscript leading markers and chemical subscripts."""
    lines = footer.splitlines()
    all_runs = []
    plain_lines = []
    for idx, line in enumerate(lines):
        if idx:
            all_runs.append({'text': '\n'})
        m = _FOOTNOTE_LEAD.match(line)
        if m:
            marker = m.group(1) or m.group(2)
            rest = m.group(3)
            rest_plain, rest_runs = caption_runs(rest, bold=False)
            plain_lines.append(marker + rest_plain)
            all_runs.append({'text': marker, 'superscript': True, 'italic': True})
            all_runs += rest_runs or [{'text': rest_plain}]
        else:
            p, r = caption_runs(line, bold=False)
            plain_lines.append(p)
            all_runs += r or [{'text': p}]
    plain = '\n'.join(plain_lines)
    if all(set(r) == {'text'} for r in all_runs):
        return plain, None
    return plain, all_runs


def heading_runs(text):
    """A group's name with only its locants in italic: *para* substituents, *N*-heterocycles."""
    runs, offset = [], 0
    for m in _LOCANT.finditer(text):
        if m.start() > offset:
            runs.append({'text': text[offset:m.start()]})
        runs.append({'text': m.group(0), 'italic': True})
        offset = m.end()
    if offset < len(text):
        runs.append({'text': text[offset:]})
    return runs


SCRIPT_SCALE = 0.75  # a sub- or superscript is drawn this much smaller than its line


def _runs_width(runs, style):
    size = style['font_size']
    return sum(text_width(r['text'], style, size * SCRIPT_SCALE if r.get('subscript') or r.get('superscript') else None,
                          bold=bool(r.get('bold'))) for r in runs)


def _line_width(keys, texts, style, runs=None, line_join=LINE_JOIN):
    """Width of a shared caption line: each piece as drawn (its subscripts smaller), joined by line_join."""
    runs = runs or {}
    return (sum(_runs_width(runs[k], style) if runs.get(k) else text_width(texts[k], style, bold=k == 'label')
                for k in keys)
            + text_width(line_join, style) * (len(keys) - 1))


def chemical_runs(text):
    """Runs for a caption or conditions line whose formula digits are subscripts.

    The same rule as the scheme conditions (``text_formatting.subscript_matches``): digits
    after a letter or ")" are counts ("C7H15", "Pd2(dba)3"); yields, ratios and compound
    labels such as "L1" are left alone. None when nothing needs a subscript.
    """
    matches = subscript_matches(text)
    if not matches:
        return None
    runs, offset = [], 0
    for m in matches:
        start, end = m.start(2), m.end(2)
        if start > offset:
            runs.append({'text': text[offset:start]})
        runs.append({'text': text[start:end], 'subscript': True})
        offset = end
    if offset < len(text):
        runs.append({'text': text[offset:]})
    return runs


_DEFINITION = re.compile(r"^\s*([A-Za-z][A-Za-z']*)\s*=\s*((?:[A-Z][a-z]?\d*)+)\s*$")
_SHORTHAND_DEF = re.compile(r"^\s*([A-Za-z][A-Za-z']*)\s*=\s*([A-Za-z0-9-]+)\s*$")
_SIMPLE_SHORTHAND_COUNTS = {
    'F': {'F': 1}, 'Cl': {'Cl': 1}, 'Br': {'Br': 1}, 'I': {'I': 1},
    'OH': {'O': 1, 'H': 1}, 'HO': {'O': 1, 'H': 1},
    'NH2': {'N': 1, 'H': 2}, 'H2N': {'N': 1, 'H': 2},
    'SH': {'S': 1, 'H': 1}, 'HS': {'S': 1, 'H': 1},
}
_DEF_SYNONYMS = {
    'COMe': 'Ac', 'COOMe': 'CO2Me', 'COOEt': 'CO2Et',
    'MeO': 'OMe', 'EtO': 'OEt', 'tBuO': 'OtBu',
    'AcHN': 'NHAc', 'TsHN': 'NHTs', 'MeS': 'SMe',
    'F3C': 'CF3', 'F3CO': 'OCF3', 'O2N': 'NO2', 'NC': 'CN',
}


def parse_definition(text):
    """(label, {element: count}) for a definition such as "Alk = C7H15", else None."""
    cleaned = _COLOR_SPAN.sub(r'\2', text or '')
    m = _DEFINITION.match(cleaned)
    if not m:
        return None
    counts = {}
    for symbol, number in re.findall(r'([A-Z][a-z]?)(\d*)', m.group(2)):
        if symbol not in _ELEMENTS:
            return None
        counts[symbol] = counts.get(symbol, 0) + int(number or 1)
    return m.group(1), counts


def _parse_group_definition(text):
    """(label, {element: count}) from a molecular formula or standard substituent shorthand."""
    cleaned = _COLOR_SPAN.sub(r'\2', text or '')
    parsed = parse_definition(cleaned)
    if parsed is not None:
        return parsed
    m = _SHORTHAND_DEF.match(cleaned)
    if not m:
        return None
    label, rhs = m.group(1), m.group(2)
    if rhs in _SIMPLE_SHORTHAND_COUNTS:
        return label, dict(_SIMPLE_SHORTHAND_COUNTS[rhs])
    from .house_styles import resolve_abbreviation
    spec_def = resolve_abbreviation(_DEF_SYNONYMS.get(rhs, rhs))
    if spec_def is None:
        return None
    mol = Chem.MolFromSmiles('*' + spec_def[1])
    if mol is None:
        return None
    counts = {}
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() == 0:
            continue
        sym = atom.GetSymbol()
        counts[sym] = counts.get(sym, 0) + 1
        nh = atom.GetTotalNumHs()
        if nh:
            counts['H'] = counts.get('H', 0) + nh
    return label, counts


def label_group(mol, definition, siblings=None):
    """The substituent a definition names, to be drawn as its label: {label, atoms, outside}.

    The group is the far side of a single, non-ring bond whose atoms (with their hydrogens)
    make exactly the defined formula: "Alk = C7H15" finds the heptyl group. ``atoms`` starts
    with the atom bonded to the rest (``outside``). When multiple sites share the same
    formula (e.g. R = Me alongside an OMe), optional ``siblings`` disambiguate the site
    whose remaining core is present in every sibling.
    """
    parsed = _parse_group_definition(definition)
    if parsed is None or mol is None:
        return None
    label, want = parsed
    if want == {'H': 1}:
        # Markush lead where the varying group is H (e.g. "G = H" alongside "G = OMe", "G = CF3"):
        # infer the exact substitution atom on mol where every sibling carries an extra heavy substituent.
        valid_sibs = [s for s in (siblings or ()) if s is not None]
        if not valid_sibs:
            return None
        candidate_sets = []
        for sib in valid_sibs:
            matches = sib.GetSubstructMatches(mol)
            if not matches:
                continue
            sites = set()
            for m in matches:
                if len(m) != mol.GetNumAtoms():
                    continue
                extra_sites = [
                    i for i in range(mol.GetNumAtoms())
                    if sib.GetAtomWithIdx(m[i]).GetDegree() > mol.GetAtomWithIdx(i).GetDegree()
                ]
                if len(extra_sites) == 1:
                    sites.add(extra_sites[0])
            if sites:
                candidate_sets.append(sites)
        if not candidate_sets:
            return None
        common = set.intersection(*candidate_sets)
        if len(common) == 1:
            site = next(iter(common))
            return {'label': label, 'atoms': (), 'outside': site, 'is_hydrogen': True}
        return None
    found = []
    for bond in mol.GetBonds():
        if bond.IsInRing() or bond.GetBondType() != Chem.BondType.SINGLE:
            continue
        for root, outside in ((bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()),
                              (bond.GetEndAtomIdx(), bond.GetBeginAtomIdx())):
            side, queue = [root], [root]
            while queue:
                for nb in mol.GetAtomWithIdx(queue.pop()).GetNeighbors():
                    k = nb.GetIdx()
                    if k != outside and k not in side:
                        side.append(k); queue.append(k)
            if len(side) >= mol.GetNumAtoms():
                continue
            counts = {}
            for k in side:
                atom = mol.GetAtomWithIdx(k)
                counts[atom.GetSymbol()] = counts.get(atom.GetSymbol(), 0) + 1
                if atom.GetTotalNumHs():
                    counts['H'] = counts.get('H', 0) + atom.GetTotalNumHs()
            if counts == want:
                found.append({'label': label, 'atoms': tuple(side), 'outside': outside})
    if len(found) == 1:
        return found[0]
    if len(found) > 1 and siblings:
        valid_sibs = [s for s in siblings if s is not None]
        if valid_sibs:
            compatible = []
            for cand in found:
                rw = Chem.RWMol(mol)
                for idx in sorted(cand['atoms'], reverse=True):
                    rw.RemoveAtom(idx)
                core = rw.GetMol()
                if all(sib.HasSubstructMatch(core) for sib in valid_sibs):
                    compatible.append(cand)
            if len(compatible) == 1:
                return compatible[0]
            if len(compatible) > 1:
                ranks = list(Chem.CanonicalRankAtoms(mol, breakTies=False))
                if len({ranks[c['outside']] for c in compatible}) == 1:
                    return compatible[0]
    if not found and siblings:
        # Endocyclic single-heteroatom Markush (e.g. "X = S" lead with "X = O" sibling on a fused ring):
        # match a single ring atom whose symbol+H matches `want` and whose wildcard graph matches every sibling.
        heavy_syms = [k for k, v in want.items() if k != 'H' and v == 1]
        want_h = want.get('H', 0)
        if len(heavy_syms) == 1 and sum(v for k, v in want.items() if k != 'H') == 1:
            target_sym = heavy_syms[0]
            valid_sibs = [s for s in siblings if s is not None and s.GetNumAtoms() == mol.GetNumAtoms()]
            if valid_sibs:
                ring_cands = []
                for atom in mol.GetAtoms():
                    if not atom.IsInRing():
                        continue
                    if atom.GetSymbol() != target_sym or atom.GetTotalNumHs() != want_h:
                        continue
                    k = atom.GetIdx()
                    rw = Chem.RWMol(mol)
                    rw.ReplaceAtom(k, Chem.AtomFromSmarts('*'))
                    for b_obj in list(rw.GetAtomWithIdx(k).GetBonds()):
                        rw.ReplaceBond(b_obj.GetIdx(), Chem.BondFromSmarts('~'))
                    q = rw.GetMol()
                    if q is None:
                        continue
                    ok_all = True
                    diff_any = False
                    for sib in valid_sibs:
                        ms = sib.GetSubstructMatches(q)
                        if not ms:
                            ok_all = False
                            break
                        if any(sib.GetAtomWithIdx(m[k]).GetSymbol() != target_sym for m in ms):
                            diff_any = True
                    if ok_all and diff_any:
                        ring_cands.append(k)
                if len(ring_cands) == 1:
                    k = ring_cands[0]
                    return {'label': label, 'atoms': (k,), 'outside': k, 'is_ring_atom': True}
    return None


def _caption_advance(value, size):
    return value.count('\n')*size*CELL['wrapped_line']+size*CELL['line_advance']+CELL['line_gap']

