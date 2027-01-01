r"""Dorabella_mxl2rows.py  -  turn MuseScore files (.mxl or .musicxml) into the four-row melody sheets.

HOW TO RUN
  python Dorabella_mxl2rows.py --selftest                       # checks with a made-up score
  python Dorabella_mxl2rows.py Musical_Scores                   # every opus folder that holds an .mxl
  python Dorabella_mxl2rows.py Musical_Scores\Op_01_Romance     # one folder
Takes a second or two for each file. It needs nothing beyond Python. It only reads your score folders.
Ctrl+C stops; files already written stay, and the same command writes them all again.

WHAT IT WRITES, in the folder mxl_out
  Music_<folder>.csv             the melody rows (notes, lengths, bars, meter) of each piece named in melody_parts.csv
  Music_CHECKED.csv              the melody rows of every piece marked "yes" in the checked column: the file for tunematch
  All_Voices_<folder>.csv        the same rows for every voice or instrument except the keyboard
  mxl_report.txt                 what was read, warnings, and the bars to check against the print

RULES
  Melody    Chosen in writing, before tunematch sees any of it, in melody_parts.csv in the Musical_Scores folder:
              file      the name of the .mxl file (a file may have more than one line in the list)
              parts     the part that has the tune, named as in mxl_report.txt. "Soprano > Alto" means soprano, and
                        alto in the bars where the soprano is silent. SKIP leaves the file out.
              checked   yes, once the bars in the report have been compared with the printed score
              why       the reason for the choice
            A score that is not in the list goes only into All_Voices, and the report says so. --part Tenor
            overrides the list for a quick look.
  Pitch     As it sounds. Parts for clarinet, horn and other transposing instruments are moved to sounding pitch.
  Line      One note at a time: the upper voice and the top note of a chord. In a bar where the upper voice is
            silent and a lower voice of the same part sounds, the lower voice is used.
  Lengths   Ticks, 12 to a quarter note. Lengths that are not whole ticks (32nd notes) are rounded so that each
            bar still adds up, and the report says so.
  Ties      Tied notes inside a bar are one note. Across a barline:
              --ties one     one held note, labelled with the bar it starts in (the default; fixed by Cooper Jager on
                             30 December 2026, before any of these scores was tested: one symbol for each note)
              --ties split   one note in each bar
  Rests     R. Rests side by side in one bar are joined.
  Left out  Grace notes.
  Repeats   Written out as performed (fixed by Cooper Jager on 1 January 2027, before any of these scores was tested:
            that is how the music is sung and heard). Each repeated passage is played the number of times marked, with
            its first ending the first time and its second ending the second. A backward sign with no forward sign
            goes back to the end of the passage before it, or to the last final double bar. Da Capo and Dal Segno
            are followed where the score prints the words, without taking the repeats again, and stop at Fine.
            So the bars row counts bars AS PERFORMED, and the report gives the printed bars they come from.
            The bars to check are still named by their printed numbers.
  Checking  The report prints twelve bars of each melody to compare with the printed score: the first eight that have
            notes, and four drawn at random from the rest, one from each quarter of it, so that they are spread
            over the whole piece (fixed 30 December 2026, before Op. 27 was checked).
            The draw depends only on the file name and the bar numbers, so every run and every computer picks the
            same four, and nobody can choose them. A piece is marked checked only if all twelve agree, and so do
            the bars that the report flags in its notes.
  Bars whose notes do not fill the time signature are marked "free" in the meter row and listed in the report. If a
  note is held into such a bar, its true length is given as a time signature instead (10-16 is ten sixteenths).

WHAT IT CANNOT DO: know whether the person who made the MuseScore file copied Elgar correctly. Check the bars
  listed in the report against the printed score.
"""
import argparse, csv, hashlib, io, re, sys, tempfile, unicodedata, zipfile
import xml.etree.ElementTree as ET
from datetime import datetime
from fractions import Fraction as F
from pathlib import Path

VERSION = 4
KEYBOARD = re.compile(r'piano|organ|harmonium|keyboard|klavier|pianoforte|celesta', re.I)
SEMI = dict(C=0, D=2, E=4, F=5, G=7, A=9, B=11)
SHOW_BARS, RANDOM_BARS = 8, 4
SHARPS = ['C', 'C#', 'D', 'D#', 'E', 'F', 'F#', 'G', 'G#', 'A', 'A#', 'B']


def now(): return datetime.now().astimezone().isoformat(timespec='seconds')


def plain(s):
    s = unicodedata.normalize('NFKD', s or '')
    return re.sub(r'\s+', ' ', ''.join(c for c in s if ord(c) < 128)).strip()


def read_xml(path):
    data = Path(path).read_bytes()
    if data[:2] == b'PK':
        with zipfile.ZipFile(io.BytesIO(data)) as z:
            root = None
            if 'META-INF/container.xml' in z.namelist():
                for e in ET.fromstring(z.read('META-INF/container.xml')).iter():
                    if e.tag.endswith('rootfile') and e.get('full-path'): root = e.get('full-path'); break
            if not root:
                root = next(n for n in z.namelist() if n.endswith(('.xml', '.musicxml')) and not n.startswith('META'))
            data = z.read(root)
    r = ET.fromstring(data)
    if r.tag != 'score-partwise': raise ValueError(f"this is a {r.tag} file; export it from MuseScore as MusicXML")
    return r


def read_parts(root):
    """[(name, [bar, ...])]; bar = dict(sig, events, full, end, raw bar numbers, signature in force). Times are in ticks."""
    names = {s.get('id'): plain(s.findtext('part-name')) or s.get('id') for s in root.iter('score-part')}
    parts = []
    for pt in root.findall('part'):
        div, full, bars, shift, now_sig = 1, None, [], 0, None
        for m in pt.findall('measure'):
            t, prev, ev, sig, end = F(0), F(0), [], None, F(0)
            for e in m:
                if e.tag == 'attributes':
                    if e.findtext('divisions'): div = int(e.findtext('divisions'))
                    if e.findtext('time/beats'):
                        a, b = e.findtext('time/beats'), e.findtext('time/beat-type')
                        sig = now_sig = f'{a}/{b}'; full = F(48 * sum(int(x) for x in a.split('+')), int(b))
                    if e.find('transpose') is not None: shift = int(float(e.findtext('transpose/chromatic') or 0))
                elif e.tag == 'backup': t -= F(12 * int(e.findtext('duration')), div)
                elif e.tag == 'forward': t += F(12 * int(e.findtext('duration')), div)
                elif e.tag == 'note' and e.find('grace') is None and e.find('cue') is None:
                    d = F(12 * int(e.findtext('duration')), div)
                    chord = e.find('chord') is not None
                    p = e.find('pitch')
                    if p is not None:
                        alter = int(float(p.findtext('alter') or 0)); step = p.findtext('step')
                        name = step + ('#' * alter if alter > 0 else 'b' * -alter)
                        high = 12 * int(p.findtext('octave')) + SEMI[step] + alter + shift
                        if shift: name = SHARPS[high % 12]
                    else: name, high = 'R', -1
                    ev.append(dict(t=prev if chord else t, d=d, n=name, h=high, v=int(re.sub(r'\D', '', e.findtext('voice') or '1') or 1),
                                   stop=any(x.get('type') == 'stop' for x in e.findall('tie'))))
                    if not chord: prev = t; t += d
                end = max(end, t)
            bars.append(dict(sig=sig, ev=ev, full=full, end=end, raw=[len(bars)], force=now_sig))
        parts.append((names.get(pt.get('id'), pt.get('id')), bars))
    return parts


def road(root):
    """The bars of the file in the order they are performed: [(bar index from 0, how it was reached), ...] and notes.
    how: '' follows on; 'back' after a repeat, Da Capo or Dal Segno; 'skip' past a first ending."""
    size = max(len(pt.findall('measure')) for pt in root.findall('part')); said = []
    fwd, back, last, fine, capo, segno, sign, ends = set(), {}, set(), set(), set(), None, set(), {}
    for pt in root.findall('part'):
        open_end = None
        for i, m in enumerate(pt.findall('measure')):
            words = ' '.join(w.text or '' for w in m.iter('words')).lower()
            for b in m.findall('barline'):
                r, e = b.find('repeat'), b.find('ending')
                if e is not None and e.get('type') == 'start':
                    open_end = (i, {int(x) for x in re.findall(r'\d+', e.get('number') or '1')}); ends[i] = (i, open_end[1])
                elif e is not None and open_end: ends[open_end[0]] = (i, open_end[1]); open_end = None
                if r is not None and r.get('direction') == 'forward': fwd.add(i)
                elif r is not None: back[i] = int(r.get('times') or 2)
                elif b.findtext('bar-style') == 'light-heavy': last.add(i)
            for x in m.iter('sound'):
                if x.get('segno'): segno = i
                if x.get('fine'): fine.add(i)
                if x.get('dacapo') or x.get('dalsegno'):
                    if re.search(r'd\.? ?[cs]\.?( |$)|da capo|dal segno', words): (capo if x.get('dacapo') else sign).add(i)
                    elif i not in {q[0] for q in said}: said.append((i, 'a jump used only for playback, with no words in the score: not followed'))
    order, i, start, turn, final, how = [], 0, 0, 1, False, ''
    while i < size and len(order) < 20 * size:
        if i in ends and how != 'in':
            stop, which = ends[i]
            if (stop in back) if final else (turn not in which): i = stop + 1; how = 'skip'; continue
        if i in fwd and how != 'back': start, turn = i, 1
        order.append((i, how)); how = ''
        if final and i in fine: break
        if i in back and not final:
            if turn < back[i]: turn += 1; i = start; how = 'back'; continue
            start, turn = i + 1, 1
        elif i in last or (turn > 1 and any(b == i for b, w in ends.values())): start, turn = i + 1, 1
        if (i in capo or i in sign) and not final:
            final = True; how = 'back'; said.append((i, 'Da Capo or Dal Segno, followed'))
            if i in sign and segno is None: said.append((i, 'but the file has no segno: went back to the start'))
            i = segno if i in sign and segno is not None else 0; continue
        i += 1
    return order, said


def perform(parts, order):
    """Every part with its bars in the order performed."""
    got = []
    for name, bars in parts:
        new, before = [], None
        for i, how in order:
            b = dict(bars[i])
            if how == 'back': b['ev'] = [dict(e, stop=False) if e['t'] == 0 else e for e in b['ev']]
            if how and b['force'] != before: b['sig'] = b['force']
            new.append(b); before = b['force']
        got.append((name, new))
    return got


def stretches(order, printed):
    """'1-36, 29-34, 37-187': the performed order in printed bar numbers."""
    runs = []
    for i, how in order:
        k = printed[i]
        if runs and not how and k - runs[-1][1] in (0, 1): runs[-1][1] = k
        else: runs.append([k, k])
    return ', '.join(f'{a}-{b}' if b > a else str(a) for a, b in runs)


def line_of(bars, ties, warn):
    """One melodic line: [(note, ticks, bar number)] and {bar number: meter cell}."""
    out, meter = [], {}
    for k, bar in enumerate(bars, 1):
        if bar['sig']: meter[k] = bar['sig'].replace('/', '-')
        voices = {}
        for e in bar['ev']: voices.setdefault(e['v'], []).append(e)
        sounding = [v for v in sorted(voices) if any(e['n'] != 'R' for e in voices[v])]
        pick = voices[sounding[0]] if sounding else []
        if sounding and sounding[0] != min(voices): warn.append(f'bar {k}: upper voice silent, used the lower voice')
        top = {}
        for e in pick:
            if e['t'] not in top or e['h'] > top[e['t']]['h']: top[e['t']] = e
        size = bar['end'] or bar['full'] or F(48)
        seq, t = [], F(0)                                   # [note, start, end, tied from the note before]
        for s in sorted(top):
            e = top[s]
            if s > t: seq.append(['R', t, s, False])        # a gap in this voice is a rest
            elif s < t and seq: seq[-1][2] = s              # overlapping lengths: cut the note before
            seq.append([e['n'], s, s + e['d'], e['stop']]); t = s + e['d']
        if t < size: seq.append(['R', t, size, False])
        joined = []
        for q in seq:
            if joined and q[0] == joined[-1][0] and (q[0] == 'R' or q[3]): joined[-1][2] = q[2]
            else: joined.append(q)
        if any(q[1].denominator > 1 for q in joined): warn.append(f'bar {k}: very short notes, lengths rounded to whole ticks')
        cells = []
        for q in joined:
            a, b = round(q[1]), round(q[2])
            if b > a: cells.append((q[0], b - a, q[3]))
            else: warn.append(f'bar {k}: {q[0]} is shorter than a tick and was left out')
        bar['fill'] = sum(c[1] for c in cells); bar['free'] = False
        if bar['full'] and bar['fill'] != bar['full']:
            warn.append(f"bar {k}: holds {sum(c[1] for c in cells)} ticks, the time signature wants {bar['full']}")
            if k > 1: bar['free'] = True
        for i, (n, l, tied) in enumerate(cells):
            if ties == 'one' and i == 0 and tied and out and out[-1][0] == n and out[-1][2] < k:
                out[-1] = (n, out[-1][1] + l, out[-1][2])
            else: out.append((n, l, k))
    for k, bar in enumerate(bars, 1):                        # "free" works only if the bar's own notes fill it
        if bar.get('free') and sum(l for n, l, b in out if b == k) == bar['fill']:
            if k in meter: meter.setdefault(k + 1, meter[k])    # a new signature in a bar that does not fill it: it starts
            meter[k] = 'free'                                   # with the next bar, and this one is free
        elif bar.get('free') and bar['fill'] % 3 == 0 and any(b == k for n, l, b in out):
            sig = next((x['sig'] for x in reversed(bars[:k]) if x['sig']), None)      # a note is held into the bar, so
            if sig and k < len(bars): meter.setdefault(k + 1, sig.replace('/', '-'))  # "free" cannot give its length:
            meter[k] = f"{bar['fill'] // 3}-16"                                       # write the length as a signature
    return out, meter


def mend(parts):
    """Put back together a printed bar that the file holds as two short bars (at a repeat or a phrase end), and cut a
    silent bar that is too long to one bar. Done in every part alike. Returns the parts and what was done."""
    said, k = [], 0
    parts = [(n, [dict(b) for b in bars]) for n, bars in parts]
    size = min(len(b) for n, b in parts)
    while k < size:
        here = [b[k] for n, b in parts]; full = here[0]['full']; end = max(b['end'] for b in here)
        silent = all(e['n'] == 'R' for b in here for e in b['ev'])
        if full and silent and end > full:
            for b in here: b['ev'] = [dict(t=F(0), d=full, n='R', h=-1, v=1, stop=False)]; b['end'] = full
            said.append(f'bar {k + 1}: a silent bar {end // full if end % full == 0 else float(end / full)} bars long, cut to one')
        elif full and k and k + 1 < size and 0 < end < full:
            after = [b[k + 1] for n, b in parts]
            if not after[0]['sig'] and end + max(b['end'] for b in after) == full:
                for n, b in parts:
                    a, c = b[k], b.pop(k + 1)
                    a['ev'] = a['ev'] + [dict(e, t=e['t'] + end) for e in c['ev']]; a['raw'] = a['raw'] + c['raw']; a['end'] = full
                size -= 1; said.append(f'bar {k + 1}: two short bars in the file, joined into the one printed bar (later bar numbers go down by 1)')
        k += 1
    return parts, said


def follow(chosen):
    """The first named part, and the next named part in each bar where the ones before it are silent."""
    out, last = [], None
    for k in range(len(chosen[0][1])):
        live = [i for i, (n, b) in enumerate(chosen) if any(e['n'] != 'R' for e in b[k]['ev'])]
        i = live[0] if live else (last or 0)
        bar = dict(chosen[i][1][k], sig=chosen[0][1][k]['sig'])
        if last is not None and i != last: bar['ev'] = [dict(e, stop=False) for e in bar['ev']]
        out.append(bar); last = i
    return out


def bars_to_check(filename, seq):
    """(the first eight bars that have notes, four more drawn at random: one from each quarter of the rest). The draw
    takes the bar with the lowest SHA-256 of file name and bar number, so it is the same on every run and in every
    version of Python."""
    live = sorted({b for n, l, b in seq if n != 'R'})
    rank = lambda k: hashlib.sha256(f'{filename.lower()}|bar {k}'.encode('utf-8')).hexdigest()
    rest = live[SHOW_BARS:]; cut = [len(rest) * i // RANDOM_BARS for i in range(RANDOM_BARS + 1)]
    return live[:SHOW_BARS], [min(rest[a:b], key=rank) for a, b in zip(cut, cut[1:]) if b > a]


def read_list(where):
    """melody_parts.csv from the folder given, or the one above it: {file: [(parts, checked), ...]}"""
    base = where if where.is_dir() else where.parent
    for d in (base, base.resolve().parent):
        f = d / 'melody_parts.csv'
        if f.exists():
            got = {}
            with open(f, newline='', encoding='utf-8-sig') as h:
                table = csv.DictReader(h); gone = [c for c in ('file', 'parts', 'checked') if c not in (table.fieldnames or [])]
                if gone: raise SystemExit(f"{f}: no column headed {' or '.join(gone)}. The first line must read: file,parts,checked,why")
                for r in table:
                    if (r.get('file') or '').strip():
                        got.setdefault(r['file'].strip().lower(), []).append(
                            ((r.get('parts') or '').strip(), (r.get('checked') or '').strip().lower() == 'yes'))
            return f, got
    return None, {}


def rows_of(title, seq, meter):
    sigs, seen, cells = [], set(), []
    for k in sorted(meter):
        if meter[k] != 'free': sigs.append(meter[k].replace('-', '/'))
    pending = None
    for n, l, k in seq:                                      # a new meter goes under the first note at or after it
        due = [meter[b] for b in sorted(meter) if b <= k and b not in seen]
        for b in [b for b in meter if b <= k]: seen.add(b)
        cells.append(due[-1] if due else '.')
    return [[f"{title} ({', '.join(sigs) or '4/4'}) ticks", 'notes'] + [s[0] for s in seq],
            ['', 'lengths'] + [s[1] for s in seq], ['', 'bars'] + [s[2] for s in seq], ['', 'meter'] + cells]


def write_csv(path, sets):
    with open(path, 'w', newline='', encoding='utf-8') as f:
        w = csv.writer(f)
        for i, rows in enumerate(sets):
            if i: w.writerow([])
            w.writerows(rows)


def convert(path, base, picks, ties):
    """([(melody rows, checked), ...], all rows, report lines). picks = [(parts, checked), ...] or None."""
    root = read_xml(path); raw = read_parts(root); parts, said = mend(raw); say = []
    order, jumps = road(root); played = mend(perform(raw, order))[0] if any(h for i, h in order) else parts
    printed = {i: k for k, b in enumerate(parts[0][1], 1) for i in b['raw']}
    title = plain(base); src = [x.text for x in root.iter('source') if x.text]
    who = [f"{x.get('type')}: {plain(x.text)}" for x in root.iter('creator') if x.text]
    say += [f'file: {path}', f'  source: {src[0] if src else "not given"}', f"  credits: {'; '.join(who) or 'none'}"]
    for r in root.iter('rights'): say.append(f'  rights: {plain(r.text)}')
    say += [f'  mended: {x}' for x in said] + [f'  bar {printed[i]}: {x}' for i, x in jumps]
    if played is not parts: say.append(f'  PERFORMED, in printed bar numbers: {stretches(order, printed)}')
    names = [p[0] for p in parts]
    label = lambda ps: [(n if names.count(n) == 1 else f'{n} {names[:i + 1].count(n)}', b) for i, (n, b) in enumerate(ps)]
    labelled, heard = label(parts), dict(label(played))
    usable = [p for p in labelled if not KEYBOARD.search(p[0])] or labelled[:1]
    every = []
    for label_, bars in usable:
        warn = []; bars = heard[label_]; seq, meter = line_of(bars, ties, warn); every.append(rows_of(f'{title} {label_}', seq, meter))
        n = sum(1 for s in seq if s[0] != 'R'); say.append(f'  {label_}: {len(bars)} bars, {n} notes, {len(seq) - n} rests')
    mel = []
    if picks is None: say.append('  !! NOT IN melody_parts.csv: no melody rows written')
    for spec, checked in picks or []:
        if spec.upper() == 'SKIP': say.append('  left out: SKIP in melody_parts.csv'); continue
        want = [w.strip() for w in spec.split('>')]
        chosen = [next((p for p in labelled if p[0].lower() == w.lower()), None) for w in want]
        if None in chosen or not want[0]:
            say.append(f"  !! no part named {[w for w, c in zip(want, chosen) if c is None]}; the parts are {[p[0] for p in labelled]}"); continue
        warn = []; seen, _ = line_of(follow(chosen), ties, warn)          # as printed: for the check against the print
        seq, meter = line_of(follow([(n, heard[n]) for n, b in chosen]), ties, [])      # as performed: for the rows
        rows = rows_of(f"{title} {' then '.join(p[0] for p in chosen)}", seq, meter); mel.append((rows, checked))
        n = sum(1 for s in seq if s[0] != 'R')
        say.append(f"  MELODY: {spec}: {n} notes, {len(seq) - n} rests, {'checked against the print' if checked else 'NOT yet checked against the print'}")
        first, drawn = bars_to_check(Path(path).name, seen)
        for head, ks in (('first bars with notes', first), ('drawn at random, one from each quarter of the rest', drawn)):
            if ks: say.append(f'    CHECK, {head}:')
            for k in ks: say.append(f"      bar {k}: {' '.join(f'{x}{l}' for x, l, b in seen if b == k)}")
        for w in warn: say.append(f'    note: {w}')
    return mel, every, say


def run(where, out, want, ties):
    start = now(); print(f'START {start}'); where = Path(where)
    files = sorted(p for p in ([where] if where.is_file() else where.rglob('*')) if p.suffix.lower() in ('.mxl', '.musicxml'))
    if not files: print(f'No .mxl or .musicxml files under {where}'); print(f'END   {now()}'); return 1
    print(f'{len(files)} score files; about {max(1, len(files))} seconds')
    listed, choices = read_list(where)
    print(f'Melody list: {listed}' if listed else 'No melody_parts.csv found: only the All_Voices files will be written')
    out = Path(out); out.mkdir(parents=True, exist_ok=True)
    log = [f'DORABELLA MXL TO ROWS REPORT, version {VERSION}', f'START {start}', f'ties across barlines: {ties}', '']
    groups, bad, ready = {}, 0, []
    for p in files: groups.setdefault(p.parent, []).append(p)
    for folder, ps in groups.items():
        mel, every = [], []; opus = re.sub(r'^Op_', 'Op ', folder.resolve().name).replace('_', ' ')
        for p in ps:
            base = f'Elgar {opus}' if opus.startswith('Op ') else opus
            words = re.sub(r'[-_]+', ' ', p.stem)
            words = re.sub(r'^from the bavarian highlands|\b(by )?(edward elgar|elgar edward|elgar)\b|\b(op|opus) ?\d+[ab]?\b', ' ', words, flags=re.I)
            words = re.sub(r'\s+', ' ', words).strip().title()
            if len(ps) > 1 or not set(words.lower().split()) & set(opus.lower().split()): base += ' ' + words
            picks = [(want, False)] if want else choices.get(p.name.lower())
            try: m, e, say = convert(p, base, picks, ties)
            except Exception as err:
                bad += 1; say = [f'file: {p}', f'  !! could not be read: {type(err).__name__}: {err}']; print('\n'.join(say))
            else:
                mel += [r for r, c in m]; ready += [r for r, c in m if c]; every += e
                print(f"  {p.name}: {len(m)} melody rows, {len(e)} voices" + ('' if picks else '   <- not in melody_parts.csv'))
            log += say + ['']
        if mel: write_csv(out / f'Music_{folder.resolve().name}.csv', mel)
        if every:
            write_csv(out / f'All_Voices_{folder.resolve().name}.csv', every)
    if ready: write_csv(out / 'Music_CHECKED.csv', ready)
    print(f'{len(ready)} melody rows are checked and ready in Music_CHECKED.csv' if ready else 'Nothing is marked checked yet, so there is no Music_CHECKED.csv')
    log.append(f'END {now()}')
    (out / 'mxl_report.txt').write_text('\n'.join(log), encoding='utf-8')
    print(f'Written to {out.resolve()}' + (f'; {bad} files could not be read' if bad else '')); print(f'END   {now()}')
    return 1 if bad else 0


TEST = """<score-partwise><part-list><score-part id="P1"><part-name>Violin</part-name></score-part>
<score-part id="P2"><part-name>Piano</part-name></score-part></part-list><part id="P1">
<measure number="1"><attributes><divisions>4</divisions><time><beats>3</beats><beat-type>4</beat-type></time></attributes>
{q}{C5}{E5}{chordG5}</measure>
<measure number="2">{tie1}{tie2}{rest}{rest}</measure>
<measure number="3"><attributes><time><beats>2</beats><beat-type>4</beat-type></time></attributes>{Bb}{halfstop}</measure>
</part><part id="P2"><measure number="1"/></part></score-partwise>"""


def selftest():
    def note(step, octv, dur, alter=0, extra='', chord=False):
        return (f"<note>{'<chord/>' if chord else ''}<pitch><step>{step}</step><alter>{alter}</alter><octave>{octv}</octave></pitch>"
                f"<duration>{dur}</duration>{extra}<voice>1</voice></note>")
    rest = '<note><rest/><duration>4</duration><voice>1</voice></note>'
    x = TEST.format(q='<note><grace/><pitch><step>D</step><octave>5</octave></pitch><voice>1</voice></note>',
                    C5=note('C', 5, 6), E5=note('E', 5, 6), chordG5=note('G', 5, 6, 1, '<tie type="start"/>', True),
                    tie1=note('G', 5, 2, 1, '<tie type="stop"/><tie type="start"/>'), tie2=note('G', 5, 2, 1, '<tie type="stop"/>'),
                    rest=rest, Bb=note('B', 4, 4, -1), halfstop=note('B', 4, 4, -1))
    ok = True
    def check(what, got, want):
        nonlocal ok; good = got == want; ok &= good; print(('PASS ' if good else 'FAIL ') + what + ('' if good else f': got {got}, wanted {want}'))
    with tempfile.TemporaryDirectory() as d:
        p = Path(d) / 'a.mxl'
        with zipfile.ZipFile(p, 'w') as z: z.writestr('score.xml', x)
        m, e, _ = convert(p, 'Test', [('Violin', True)], 'split'); m = m[0][0]
        check('piano left out, violin kept', len(e), 1)
        check('name and time signatures', m[0][0], 'Test Violin (3/4, 2/4) ticks')
        check('grace note out, top of chord, ties, repeated notes', m[0][2:], ['C', 'G#', 'G#', 'R', 'Bb', 'Bb'])
        check('lengths', m[1][2:], [18, 18, 12, 24, 12, 12])
        check('bars', m[2][2:], [1, 1, 2, 2, 3, 3])
        check('meter', m[3][2:], ['3-4', '.', '.', '.', '2-4', '.'])
        check('a score missing from the list gives no melody', convert(p, 'Test', None, 'one')[0], [])
        m, _, _ = convert(p, 'Test', [('Violin', True)], 'one'); m = m[0][0]
        check('tie over the barline as one note', (m[0][2:], m[1][2:], m[2][2:]),
              (['C', 'G#', 'R', 'Bb', 'Bb'], [18, 30, 24, 12, 12], [1, 1, 2, 3, 3]))
    def bar(*notes, sig=None):
        t, ev = F(0), []
        for n, h, d in notes: ev.append(dict(t=t, d=F(d), n=n, h=h, v=1, stop=False)); t += d
        return dict(sig=sig, ev=ev, full=F(48), end=t, raw=[0], force=sig)
    top = [bar(('C', 60, 48), sig='4/4'), bar(('R', -1, 48)), bar(('D', 62, 48))]
    low = [bar(('E', 52, 48), sig='4/4'), bar(('F', 53, 24), ('G', 55, 24)), bar(('A', 57, 48))]
    check('soprano, then alto where the soprano is silent', [x[0] for x in line_of(follow([('S', top), ('A', low)]), 'one', [])[0]], ['C', 'F', 'G', 'D'])
    odd = [bar(('C', 60, 48), sig='4/4'), dict(bar(('D', 62, 30), sig='3/4'), full=F(36)), dict(bar(('E', 64, 36)), full=F(36))]
    check('a new time signature in a bar that does not fill it', line_of(odd, 'one', [])[1], {1: '4-4', 2: 'free', 3: '3-4'})
    held = [bar(('C', 60, 48), sig='4/4'), dict(bar(('C', 60, 18), ('D', 62, 12))), bar(('E', 64, 48))]
    held[1]['ev'][0]['stop'] = True
    check('a short bar with a note held into it', line_of(held, 'one', [])[1], {1: '4-4', 2: '10-16', 3: '4-4'})
    x = ET.fromstring('<score-partwise><part-list><score-part id="P1"><part-name>Clarinet</part-name></score-part></part-list><part id="P1">'
                      '<measure number="1"><attributes><divisions>1</divisions><transpose><chromatic>-2</chromatic></transpose></attributes>'
                      '<note><pitch><step>C</step><octave>5</octave></pitch><duration>4</duration></note></measure></part></score-partwise>')
    check('B flat clarinet C sounds B flat', read_parts(x)[0][1][0]['ev'][0]['n'], 'A#')
    halves, _ = mend([('S', [bar(('C', 60, 48), sig='4/4'), bar(('D', 62, 36)), bar(('E', 64, 12)), bar(('F', 65, 48))])])
    check('two halves of one bar joined', [(x[0], x[2]) for x in line_of(halves[0][1], 'one', [])[0]], [('C', 1), ('D', 2), ('E', 2), ('F', 3)])
    def score(*ms):
        """Each bar is (letter, marks); marks: f b = repeat signs, 1 2 = endings, | = final bar, S D F = segno, D.S., Fine."""
        text, was = '', ''
        for i, (step, k) in enumerate(ms):
            left = ('<repeat direction="forward"/>' if 'f' in k else '') + ''.join(f'<ending number="{n}" type="start"/>' for n in '12' if n in k)
            right = ('<repeat direction="backward"/>' if 'b' in k else '') + ''.join(f'<ending number="{n}" type="stop"/>' for n in '12' if n in k)
            text += (f'<measure number="{i + 1}">' + ('<attributes><divisions>1</divisions><time><beats>4</beats><beat-type>4</beat-type></time></attributes>' if not i else '')
                     + (f'<barline location="left">{left}</barline>' if left else '') + ('<sound segno="s"/>' if 'S' in k else '')
                     + ('<direction><direction-type><words>D.S. al Fine</words></direction-type><sound dalsegno="s"/></direction>' if 'D' in k else '')
                     + ('<sound dalsegno="s"/>' if 'd' in k else '') + ('<sound fine="yes"/>' if 'F' in k else '')
                     + f'<note><pitch><step>{step}</step><octave>5</octave></pitch><duration>4</duration></note>'
                     + (f'<barline location="right">{"<bar-style>light-heavy</bar-style>" if "|" in k else ""}{right}</barline>' if right or '|' in k else '') + '</measure>')
        r = ET.fromstring('<score-partwise><part-list><score-part id="P1"><part-name>V</part-name></score-part></part-list><part id="P1">' + text + '</part></score-partwise>')
        o, _ = road(r); return ''.join(x[0] for x in line_of(perform(read_parts(r), o)[0][1], 'one', [])[0]), stretches(o, {i: i + 1 for i in range(len(ms))})
    check('no repeats: left as printed', score(('A', ''), ('B', ''), ('C', '')), ('ABC', '1-3'))
    check('repeat with first and second endings', score(('A', ''), ('B', 'f'), ('C', '1b'), ('D', '2'), ('E', '')), ('ABCBDE', '1-3, 2, 4-5'))
    check('no forward sign: back to the last final bar', score(('A', ''), ('B', '|'), ('C', ''), ('D', 'b'), ('E', ''), ('F', 'b')), ('ABCDCDEFEF', '1-4, 3-6, 5-6'))
    check('Dal Segno al Fine, repeat not taken again', score(('A', ''), ('B', 'S'), ('C', 'fb'), ('D', 'F'), ('E', 'D')), ('ABCCDEBCD', '1-3, 3-5, 2-4'))
    check('a jump with no words in the score is not followed', score(('A', 'S'), ('B', 'd'), ('C', ''))[0], 'ABC')
    tune = [('C', 12, k) for k in range(1, 41)] + [('R', 48, k) for k in range(41, 61)]
    first, drawn = bars_to_check('Some_Tune.mxl', tune)
    check('first eight bars, then one from each quarter of the rest', (first, [(k - 9) // 8 for k in drawn]), (list(range(1, 9)), [0, 1, 2, 3]))
    check('the random draw is the same every time', bars_to_check('Some_Tune.mxl', tune)[1], [14, 23, 32, 34])
    check('a tune of ten bars: the last two are both checked', bars_to_check('x.mxl', tune[:10])[1], [9, 10])
    print('ALL PASS' if ok else 'SOMETHING FAILED'); return 0 if ok else 1


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('where', nargs='?'); ap.add_argument('--selftest', action='store_true'); ap.add_argument('--out', default='mxl_out')
    ap.add_argument('--part', help='use this part and ignore melody_parts.csv, e.g. Tenor'); ap.add_argument('--ties', choices=['split', 'one'], default='one')
    a = ap.parse_args()
    if a.selftest:
        print(f'START {now()}'); code = selftest(); print(f'END   {now()}'); sys.exit(code)
    if not a.where: ap.print_help(); sys.exit(1)
    try: sys.exit(run(a.where, a.out, a.part, a.ties))
    except KeyboardInterrupt: print(f'\nStopped. END {now()}'); sys.exit(130)
