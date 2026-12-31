#!/usr/bin/env python3
"""
Dorabella_tunematch.py  -  is the Dorabella one particular tune, one symbol for each note?

HOW TO RUN
  python Dorabella_tunematch.py --selftest              # checks with made-up tunes
  python Dorabella_tunematch.py melodies.csv            # the run; results in tunematch_out
Each piece is saved as it finishes. Ctrl+C stops; the same command skips pieces already done.

NEEDS numpy. scipy makes it about 20 times faster:  python -m pip install scipy
  The consensus reading of the cipher is written in below, so no other file is needed.

THE IDEA (Cooper W. Jager, 27 December 2026)
  Elgar wrote Dora a one-off code for a piece of music they both knew. Each symbol is one note. The direction
  gives the note's name; the loops may give its length, or something else, or nothing. Then wherever the
  tune repeats a note, the cipher repeats a direction, whatever key or starting note Elgar used.
  Candidates, from Dora's memoir as quoted elsewhere: The Light of Life, Scenes from the Bavarian Highlands and
  Caractacus (played at the rectory in July 1897), King Olaf (1896; Elgar had a mug made with an extract from it),
  The Black Knight (Dora sang in it in 1895).

THE MELODY FILE (a CSV, for example saved from a Google Sheet)
  Two rows for each piece. Column A is the piece's name, column B says "notes" or "lengths", and the
  notes or lengths follow, one to a cell, in order. Column A may be left empty on a lengths row: it then
  belongs to the piece named above it.
      King Olaf opening,notes,D,D,E,F#,G,R,...
      King Olaf opening,lengths,q,q,h,q,q,q,...
  A note is A to G, with # or b after it if sharp or flat; any octave number after that is ignored, so an
  octave leap counts as the same note. R is a rest. Lengths can be written any way you like (q, h, 1/4, 2),
  as long as the same length is always written the same way. The lengths row can be left out.
  Optional third row, "bars": the bar number of each note. With lengths counted in eighth notes (eighth 1,
  quarter 2, half 4, whole 8) and the time signature in the name, e.g. "King Olaf Introduction (4/4)", the
  script checks that every note starts in the bar it is labelled with, which finds a missing or extra note.
  If the meter changes, add a fourth row, "meter": leave it empty (or ".") except under the first note of a bar where a
  new time signature starts, and type it there as 3-4 or '3/4 (a bare 3/4 becomes a date in Google Sheets).
  A piece with sixteenth notes can count its lengths in sixteenths: put the word "sixteenths" in its name.
  A piece with triplets counts in ticks, 12 to a quarter note: put the word "ticks" in its name. Then a whole
  note is 48, half 24, quarter 12, eighth 6, sixteenth 3, dotted quarter 18; a triplet eighth is 4 and a
  triplet quarter 8, so every length is a whole number.
  A fermata changes nothing: count the notes as printed. A bar whose printed notes do not fill its time
  signature (a recitative bar, a cadenza) can be marked "free" in the meter row: its length is then taken
  from the notes written in it, and the meter before it carries on after it.
  Type 100 notes or more if you can: the quotation need not start at the first note.

FOUR CHECKS (fixed 27 December 2026, before any real tune was typed in)
  D14  Neighbours, direction only. The cipher has 14 places where a symbol faces the same way as the one before
       (listed in the report). The tune must repeat a note at those places and nowhere else.
  S4   Neighbours, whole symbol. The cipher repeats a whole symbol 4 times (notes 17-18, 20-21, 40-41, 56-57).
       The tune must repeat note AND length there and nowhere else. Only when lengths are given.
  D8   The whole pattern, direction only. The best one-to-one match between the 8 directions and the notes of
       the tune: how many of the symbols does it get right? Neighbours are only the easy part of this check.
  S24  The whole pattern, whole symbol: 24 symbols against note and length together. Only when lengths are given.
  A piece typed in several parts, named alike apart from "Part 1", "Part 2" and so on (time signatures and
  units may differ), is joined into one movement for these checks, so a quotation that crosses from one part
  into the next is not missed. Each part still gets its own bar check. The joined lengths are used only when
  every part counts in the same unit.
  Every check slides the cipher along the tune, from every starting note (at least 60 notes must overlap, or
  the whole tune if it is shorter),
  and in each of the 5 reading orders. Its best place is reported.
  TWO READINGS (the second fixed 28 December 2026, before any piece outside King Olaf was checked):
  WITH RESTS   each rest uses one symbol, like a note ("R" is a 13th note name; in S4 and S24 a rest goes
               with its length).
  RESTS OUT    rests are taken out of the tune first, so only sounded notes use symbols. Lengths and bars of
               the notes left are unchanged. A piece with no rests has only the first reading.
  The bar check always counts the rests. For King Olaf the rests-out reading came after its first results
  were seen, so there it is exploratory.
  Chance (fixed 29 December 2026, before any piece outside King Olaf was checked): the same sliding search
  with 2,000 PAIR-PRESERVING copies of the cipher in place of the real one. Each copy keeps the cipher's first
  symbol and every one of its 86 neighbour pairs, so its identical-symbol neighbours and same-direction
  neighbours stay as they are, and only the order changes. Each copy is read in the same 5 orders as the real
  cipher, and its best place counts, just as for the real one. (Until then the copies were plain shuffles
  read forward only, which made p too low. King Olaf's results under the new rule are exploratory.)
  A MATCH needs D8, in either reading, to get 95% of the overlap right (a few misread symbols are allowed) AND
  p < 0.0005 against the copies (half the old 0.001, because there are now two readings). Anything less is no match, however close it looks. A match would then be checked by ear and by eye.

WHAT IT CANNOT DO: read music from a picture; find a tune that changes key mid-quotation, uses more than 8 note
  names in the passage, or is written with two symbols to a note.
"""
import argparse
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
import csv
import datetime
import json
import os
import random
import sys
import time

import numpy as np
try:
    from scipy.optimize import linear_sum_assignment
except ImportError:
    linear_sum_assignment = None

CIPHER = [int(x) for x in (
    "23 37 24 33 13 25 11 33 16 22 34 28 18 14 28 35 28 28 25 37 37 28 14 12 22 12 15 34 38 "
    "11 28 11 25 12 33 16 26 33 24 28 28 24 25 15 18 11 28 34 28 25 21 38 18 14 12 16 16 12 34 38 "
    "24 38 25 21 38 24 14 21 31 15 38 24 28 25 21 18 38 15 33 37 15 38 25 33 14 12 33").split()]
SPANS = ((0, 29), (29, 60), (60, 87))
MIN_OVERLAP, SHUFFLES, MATCH_SHARE, MATCH_P = 60, 2000, 0.95, 0.0005
VERSION = 3                                         # state saved by an older version is worked out again
PITCH = {'C': 0, 'D': 2, 'E': 4, 'F': 5, 'G': 7, 'A': 9, 'B': 11}


def iso():
    return datetime.datetime.now().astimezone().isoformat(timespec='seconds')


def orders(seq):
    l = [seq[a:b] for a, b in SPANS]
    return {'forward': list(seq), 'fully reversed': seq[::-1], 'each line reversed': l[0][::-1] + l[1][::-1] + l[2][::-1],
            'boustrophedon A': l[0] + l[1][::-1] + l[2], 'boustrophedon B': l[0][::-1] + l[1] + l[2][::-1]}


def note_value(tok):
    t = tok.strip()
    if t.upper() in ('R', 'REST'):
        return 'R'
    if not t or t[0].upper() not in PITCH:
        raise ValueError(f"not a note: {tok!r}")
    rest = t[1:].rstrip('0123456789')               # an octave number is allowed and ignored
    v = PITCH[t[0].upper()]
    for ch in rest:
        if ch in '#\u266f':
            v += 1
        elif ch in 'b\u266d':
            v -= 1
        elif ch == 'x':
            v += 2
        elif ch in 'n\u266e':
            pass
        else:
            raise ValueError(f"not a note: {tok!r} (use A to G, then # or b, x for a double sharp, n for a natural)")
    return v % 12


def meter_size(text, unit):
    """'3/4', '3-4' or '3:4' to the length of a bar, counted in the piece's unit (8 = eighths)."""
    import re
    m = re.fullmatch(r"'?\s*(\d+)\s*[/:-]\s*(\d+)\s*", text)
    if not m:
        raise ValueError(f"not a time signature: {text!r}")
    return unit * int(m.group(1)) // int(m.group(2))


def column_name(i):
    """0 -> A, 25 -> Z, 26 -> AA: the spreadsheet column of the i-th cell of a row."""
    s, i = '', i + 1
    while i:
        i, rem = divmod(i - 1, 26)
        s = chr(65 + rem) + s
    return s


def load(path):
    """Rows are matched column by column, so a blank column is skipped in every row at once, and a column
    filled in one row but empty in another is reported by its spreadsheet letter."""
    raw = {}
    with open(path, newline='', encoding='utf-8-sig') as fh:
        last = ''
        for row in csv.reader(fh):
            if row and row[0].strip():
                last = row[0].strip()
            if len(row) < 3 or not last:
                continue
            kind = row[1].strip().lower()
            key = ('meters' if kind.startswith(('meter', 'time')) else 'notes' if kind.startswith('note')
                   else 'lengths' if kind.startswith('length') else 'bars' if kind.startswith('bar') else None)
            if key:
                raw.setdefault(last, {})[key] = row
    pieces = {}
    for name, r in raw.items():
        if 'notes' not in r:
            raise SystemExit(f"{name}: no notes row")
        width = max(len(x) for x in r.values())
        cell = {k: [(x[i].strip() if i < len(x) else '') for i in range(width)] for k, x in r.items()}
        if 'meters' in cell:                         # a "." in the meter row marks no change, same as an empty cell
            cell['meters'] = ['' if c == '.' else c for c in cell['meters']]
        main = [k for k in ('notes', 'lengths', 'bars') if k in cell]
        used = [i for i in range(2, width) if any(cell[k][i] for k in main)]
        bad = [i for i in used if not all(cell[k][i] for k in main)]
        if bad:
            show = '; '.join(f"column {column_name(i)}: " + ', '.join(f"{k} {cell[k][i] or 'EMPTY'}" for k in main) for i in bad[:6])
            print(f"WARNING {name}: the rows disagree in {len(bad)} column(s), so its lengths and bars are left out. {show}")
            used = [i for i in used if cell['notes'][i]]
            main = ['notes']
        meter_bad = [i for i in range(2, width) if 'meters' in cell and cell['meters'][i] and i not in used]
        if meter_bad:
            print(f"WARNING {name}: a meter cell sits in a column with no note: column {column_name(meter_bad[0])}")
        try:
            p = {'notes': [note_value(cell['notes'][i]) for i in used]}
        except ValueError as e:
            raise SystemExit(f"{name}: {e}")
        p['names'] = [cell['notes'][i] for i in used]
        p['columns'] = [column_name(i) for i in used]
        for k in ('lengths', 'bars'):
            if k in main:
                p[k] = [cell[k][i] for i in used]
        if 'meters' in cell and 'lengths' in p:
            p['meters'] = [cell['meters'][i] for i in used]
        p['bar_check'] = bar_check(name, p)
        pieces[name] = p
    return pieces


def bar_check(name, p):
    """Does every note start in the bar it is labelled with? Needs lengths, a bars row, and the time signature:
    in the name, such as (4/4), and/or in a "meter" row where it changes. The first bar may be a pickup: its
    length is taken from the notes written in it."""
    import bisect
    import re
    low = name.lower()
    unit, word = (48, 'tick') if 'ticks' in low else (16, 'sixteenth') if 'sixteenth' in low else (8, 'eighth')
    m = re.search(r'\((\d+)\s*/\s*(\d+)', name)
    meters = p.get('meters', [])
    if not ('lengths' in p and 'bars' in p) or not (m or any(c.strip() for c in meters)):
        return f'not checked (needs lengths in {word}s, a bars row, and the time signature in the name or a meter row)'
    try:
        L, B = [int(x) for x in p['lengths']], [int(x) for x in p['bars']]
    except ValueError:
        return 'not checked (lengths and bars must be whole numbers)'
    if len(B) != len(L):
        return f'not checked ({len(L)} lengths but {len(B)} bar numbers)'
    back = [i for i in range(1, len(B)) if B[i] < B[i - 1]]
    if back:
        return f'not checked (bar numbers go backwards at note {back[0] + 1}: {B[back[0] - 1]} then {B[back[0]]})'
    size_from = {}                                   # bar number -> bar length, from that bar on
    free = set()                                     # bars marked "free": as long as what is written in them
    try:
        if m:
            size_from[min(B)] = unit * int(m.group(1)) // int(m.group(2))
        for k, c in enumerate(meters[:len(B)]):
            if c.strip().lower() == 'free':
                free.add(B[k])
            elif c.strip():
                size_from[B[k]] = meter_size(c, unit)
    except ValueError as e:
        return f'not checked ({e})'
    first, top = min(B), max(B) + sum(L) + 2
    if not size_from:
        return 'not checked (no time signature: give one in the name or the meter row)'
    sizes, cur = {}, size_from[min(size_from)]
    for b in range(first, top):
        cur = size_from.get(b, cur)
        sizes[b] = cur
    for b in free:
        sizes[b] = max(1, sum(x for x, bb in zip(L, B) if bb == b))
    def place(pick):
        starts, s = [], 0
        for b in range(first, top):
            starts.append(s)
            s += pick if b == first else sizes[b]
        pos, wrong = 0, []
        for k, (x, b) in enumerate(zip(L, B)):
            at = first + bisect.bisect_right(starts, pos) - 1
            if at != b:
                wrong.append(f"note {k + 1} in column {p['columns'][k]} ({p['names'][k] if p['notes'][k] != 'R' else 'rest'}) "
                             f"labelled bar {b}, starts in bar {at}")
            pos += x
        return wrong
    in_first = sum(x for x, b in zip(L, B) if b == first)
    if in_first <= sizes[first]:                     # bar 1 is as long as what is written in it
        pick = in_first
        wrong = place(pick)
    else:                                            # a long first note or rest: try each pickup, ties to the longest
        pick, wrong = min(((q, place(q)) for q in range(sizes[first], 0, -1)), key=lambda z: len(z[1]))
    bar = sizes[first]
    head = f"bar {first} is a pickup of {pick} {word}{'s' if pick > 1 else ''}" if pick < bar else f"bar {first} is a full bar"
    changes = sorted(b for b in size_from if b != first)
    if changes:
        head += f"; meter changes at bar{'s' if len(changes) > 1 else ''} " + ', '.join(map(str, changes))
    if free:
        head += f"; free bar{'s' if len(free) > 1 else ''} " + ', '.join(map(str, sorted(free)))
    return f"{head}; every note starts in its labelled bar" if not wrong else \
        f"{head}; {len(wrong)} note(s) out of place, first: " + '; '.join(wrong[:3])


# ============================================================== matching
def assign(m):
    """Largest total of a one-to-one choice of cells in a small matrix (rows <= columns made square)."""
    if linear_sum_assignment is not None:
        i, j = linear_sum_assignment(m, maximize=True)
        return int(m[i, j].sum())
    n = max(m.shape)
    a = np.zeros((n, n))
    a[:m.shape[0], :m.shape[1]] = m
    cost = a.max() - a
    u, v, p, way = np.zeros(n + 1), np.zeros(n + 1), np.zeros(n + 1, int), np.zeros(n + 1, int)
    for i in range(1, n + 1):                      # Hungarian method
        p[0], j0 = i, 0
        minv, used = np.full(n + 1, np.inf), np.zeros(n + 1, bool)
        while True:
            used[j0] = True
            i0, delta, j1 = p[j0], np.inf, 0
            for j in range(1, n + 1):
                if not used[j]:
                    cur = cost[i0 - 1, j - 1] - u[i0] - v[j]
                    if cur < minv[j]:
                        minv[j], way[j] = cur, j0
                    if minv[j] < delta:
                        delta, j1 = minv[j], j
            for j in range(n + 1):
                if used[j]:
                    u[p[j]] += delta
                    v[j] -= delta
                else:
                    minv[j] -= delta
            j0 = j1
            if p[j0] == 0:
                break
        while j0:
            j1 = way[j0]
            p[j0], j0 = p[j1], j1
    return int(sum(a[p[j] - 1, j - 1] for j in range(1, n + 1) if p[j]))


def codes(values):
    names = {}
    return np.array([names.setdefault(v, len(names)) for v in values])


def best(sym, tune, kind):
    """Best place for the cipher symbols sym against the tune values: (right, overlap, start, extra)."""
    s, t = codes(sym), codes(tune)
    need = min(MIN_OVERLAP, len(t))
    top = None
    for off in range(-(len(s) - need), len(t) - need + 1):
        a, b = max(0, -off), max(0, off)
        n = min(len(s) - a, len(t) - b)
        if n < need:
            continue
        x, y = s[a:a + n], t[b:b + n]
        if kind == 'neighbours':
            wrong = int(((x[1:] == x[:-1]) != (y[1:] == y[:-1])).sum())
            score = (n - 1 - wrong) / (n - 1)
            res = (score, n - 1 - wrong, n - 1, b + 1, a + 1)
        else:
            m = np.zeros((s.max() + 1, t.max() + 1))
            np.add.at(m, (x, y), 1)
            right = assign(m)
            res = (right / n, right, n, b + 1, a + 1)
        if top is None or res[0] > top[0] or (res[0] == top[0] and res[2] > top[2]):
            top = res
    return top


def doublet_shuffle(seq, rng):
    """Uniform random sequence with the same first symbol and the same multiset of adjacent pairs
    (Altschul-Erickson / Kandel et al.), via a random Eulerian path; same routine as Dorabella_marathon.py."""
    n = len(seq)
    if n < 3:
        return list(seq)
    out_edges = defaultdict(list)
    for a, b in zip(seq, seq[1:]):
        out_edges[a].append(b)
    last = seq[-1]
    in_tree, nxt = {last}, {}
    for v in list(out_edges):
        if v == last:
            continue
        u = v
        while u not in in_tree:
            k = rng.randrange(len(out_edges[u]))
            nxt[u] = k
            u = out_edges[u][k]
        u = v
        while u not in in_tree:
            in_tree.add(u)
            u = out_edges[u][nxt[u]]
    lists = {}
    for v, es in out_edges.items():
        if v == last:
            l = list(es)
            rng.shuffle(l)
        else:
            k = nxt[v]
            l = es[:k] + es[k + 1:]
            rng.shuffle(l)
            l.append(es[k])
        lists[v] = l
    ptr = defaultdict(int)
    out, u = [seq[0]], seq[0]
    for _ in range(n - 1):
        w = lists[u][ptr[u]]
        ptr[u] += 1
        out.append(w)
        u = w
    assert Counter(zip(out, out[1:])) == Counter(zip(seq, seq[1:])), "pair-preserving copy broke"
    return out


def check(sym_by_order, tune, kind):
    out = None
    for o, sym in sym_by_order.items():
        r = best(sym, tune, kind)
        if r and (out is None or r[0] > out[0]):
            out = r + (o,)
    return out


CHECKS = {'D14': ('direction', 'neighbours'), 'S4': ('symbol', 'neighbours'),
          'D8': ('direction', 'pattern'), 'S24': ('symbol', 'pattern')}


def join_parts(pieces):
    """Pieces whose names match apart from "Part 1", "Part 2" ... (and their time signatures and units) are
    joined, in part order, into one movement for the melody test. Each part keeps its own bar check."""
    import re
    groups, out = {}, {}
    for name, p in pieces.items():
        m = re.match(r'^(.*?)\s*\bPart\s+(\d+)\b', name)
        if m:
            groups.setdefault(m.group(1).strip(), []).append((int(m.group(2)), name, p))
        else:
            out[name] = p
    for base, parts in groups.items():
        parts.sort()
        if len(parts) == 1:
            out[parts[0][1]] = parts[0][2]
            continue
        nums = [n for n, _, _ in parts]
        joined = {'notes': [], 'names': [], 'columns': [], 'parts': []}
        units = {('ticks' if 'ticks' in nm.lower() else 'sixteenths' if 'sixteenth' in nm.lower() else 'eighths')
                 for _, nm, _ in parts}
        keep_lengths = all('lengths' in p for _, _, p in parts) and len(units) == 1
        if keep_lengths:
            joined['lengths'] = []
        notes = []
        for n, nm, p in parts:
            joined['notes'] += p['notes']
            joined['names'] += p['names']
            joined['columns'] += [f"Part {n} {c}" for c in p['columns']]
            if keep_lengths:
                joined['lengths'] += p['lengths']
            joined['parts'].append(f"Part {n}: {p['bar_check']}")
        if nums != list(range(nums[0], nums[0] + len(nums))):
            notes.append(f"parts {', '.join(map(str, nums))} are not consecutive, so the join may skip music")
        for (n1, _, p1), (n2, _, p2) in zip(parts, parts[1:]):
            try:
                if 'bars' in p1 and 'bars' in p2 and int(p2['bars'][0]) != int(p1['bars'][-1]) + 1 \
                        and int(p2['bars'][0]) != int(p1['bars'][-1]):
                    notes.append(f"bars jump from {p1['bars'][-1]} at the end of Part {n1} to {p2['bars'][0]} "
                                 f"at the start of Part {n2}")
            except ValueError:
                pass
        if not keep_lengths and len(units) > 1:
            notes.append("the parts count lengths in different units, so the joined test uses notes only")
        name = f"{base} Parts {nums[0]}-{nums[-1]} joined"
        joined['bar_check'] = ' | '.join(joined['parts'] + [f"JOIN: {x}" for x in notes])
        print(f"joined {len(parts)} parts into: {name} ({len(joined['notes'])} notes)")
        for x in notes:
            print(f"  WARNING {x}")
        out[name] = joined
    return out


def run_piece(name, p, shuffles, rng):
    """Both readings: with rests, and with the rests taken out (when the piece has any)."""
    notes, lengths = p['notes'], p.get('lengths')
    res = run_reading(notes, lengths, shuffles, rng)
    if 'R' in notes:
        keep = [i for i, n in enumerate(notes) if n != 'R']
        res['norest'] = run_reading([notes[i] for i in keep], [lengths[i] for i in keep] if lengths else None,
                                    shuffles, rng)
        res['norest']['kept'] = len(keep)
    res['match'] = res['match'] or bool(res.get('norest', {}).get('match'))
    return res


def run_reading(notes, lengths, shuffles, rng):
    res = {}
    for chk, (what, kind) in CHECKS.items():
        if what == 'symbol' and not lengths:
            continue
        tune = notes if what == 'direction' else list(zip(notes, lengths))
        view = (lambda c: [x % 10 for x in c]) if what == 'direction' else (lambda c: list(c))
        real = check({o: view(s) for o, s in orders(CIPHER).items()}, tune, kind)
        null = []
        for _ in range(shuffles):
            c = doublet_shuffle(list(CIPHER), rng)
            null.append(check({o: view(s) for o, s in orders(c).items()}, tune, kind)[0])
        k = sum(v >= real[0] - 1e-12 for v in null)
        res[chk] = dict(share=real[0], right=real[1], of=real[2], tune_from=real[3], cipher_from=real[4], order=real[5],
                        p=(1 + k) / (1 + len(null)), null_mean=float(np.mean(null)), null_max=float(max(null)))
    d = res['D8']
    res['match'] = d['share'] >= MATCH_SHARE and d['p'] < MATCH_P
    return res


# ============================================================== report
def report(state, path):
    rep = [i + 1 for i in range(86) if CIPHER[i] % 10 == CIPHER[i + 1] % 10]
    L = ["DORABELLA TUNE MATCH REPORT: is the cipher one particular tune, one symbol for each note?",
         f"written {iso()}",
         f"MATCH = D8, in either reading, gets {MATCH_SHARE:.0%} of the overlap right AND p < {MATCH_P} against {SHUFFLES:,} pair-preserving copies of the cipher, each read in all 5 orders.",
         "Two readings: WITH RESTS (each rest uses a symbol) and RESTS OUT (rests taken out first). "
         "For King Olaf, rests out is exploratory.",
         "Same direction as the symbol before (D14), at notes: " + ', '.join(f"{i}-{i + 1}" for i in rep),
         "Same whole symbol as the one before (S4), at notes: 17-18, 20-21, 40-41, 56-57", ""]
    for name, r in state.items():
        L.append(f"{name}   {'MATCH: check it by ear and eye' if r['match'] else 'no match'}")
        if r.get('bar_check'):
            for part in r['bar_check'].split(' | '):
                L.append(f"  bars: {part}")
        readings = [('with rests', r)] + ([(f"rests out ({r['norest']['kept']} notes)", r['norest'])]
                                          if 'norest' in r else [])
        if 'norest' not in r:
            L.append("  (no rests, so one reading)")
        for label, rr in readings:
            if len(readings) > 1:
                L.append(f"  {label.upper()}")
            for chk in CHECKS:
                if chk in rr:
                    x = rr[chk]
                    L.append(f"  {chk:4s} {x['right']:3d} of {x['of']:3d} right ({x['share']:.0%}); copies average {x['null_mean']:.0%}, "
                             f"best {x['null_max']:.0%}; p = {x['p']:.4f}; tune note {x['tune_from']} against symbol "
                             f"{x['cipher_from']}, {x['order']}")
        L.append("")
    with open(path, 'w', encoding='utf-8') as fh:
        fh.write('\n'.join(L) + '\n')


def selftest():
    print("SELF-TEST with made-up tunes")
    t0 = time.time()
    rng = random.Random(1)
    sym = orders(CIPHER)['forward']
    dmap = dict(zip(range(1, 9), rng.sample(list(range(12)), 8)))
    lmap = {1: 'q', 2: 'h', 3: 'e'}
    lead = [rng.randrange(12) for _ in range(23)]
    tune = {'notes': lead + [dmap[x % 10] for x in sym] + [rng.randrange(12) for _ in range(10)],
            'lengths': ['q'] * 23 + [lmap[x // 10] for x in sym] + ['q'] * 10}
    r = run_piece('planted', tune, SHUFFLES, rng)
    assert r['match'] and r['D8']['right'] == 87 and r['S24']['right'] == 87 and r['D8']['tune_from'] == 24
    print(f"  a tune that IS the cipher, hidden at note 24: found at note {r['D8']['tune_from']}, 87 of 87, match")
    bad = dict(tune, notes=list(tune['notes']))
    for q in rng.sample(range(24, 110), 3):
        bad['notes'][q] = (bad['notes'][q] + 1) % 12
    r = run_piece('three wrong notes', bad, SHUFFLES, rng)
    print(f"  the same with 3 notes wrong: {r['D8']['right']} of 87, {'match' if r['match'] else 'no match'}")
    assert r['match']
    gappy = {'notes': [], 'lengths': []}
    for k, (n, l) in enumerate(zip(tune['notes'], tune['lengths'])):
        gappy['notes'].append(n)
        gappy['lengths'].append(l)
        if k % 4 == 3:
            gappy['notes'].append('R')
            gappy['lengths'].append('q')
    r = run_piece('rests between', gappy, SHUFFLES, rng)
    print(f"  the hidden tune with a rest after every 4th note: with rests D8 {r['D8']['share']:.0%}, "
          f"rests out {r['norest']['D8']['right']} of 87, {'match' if r['match'] else 'no match'}")
    assert r['match'] and not r['D8']['share'] >= MATCH_SHARE and r['norest']['D8']['right'] == 87
    other = {'notes': [rng.choice((0, 2, 4, 5, 7, 9, 11)) for _ in range(120)]}
    r = run_piece('unrelated', other, SHUFFLES, rng)
    print(f"  an unrelated tune: D8 {r['D8']['share']:.0%}, p = {r['D8']['p']:.3f}, {'match' if r['match'] else 'no match'}")
    assert not r['match']
    print(f"  TIME: these four pieces took {time.time() - t0:.0f} seconds"
          + ("" if linear_sum_assignment else "; install scipy to make it much faster"))


def _work(name, p):
    """One piece, in its own process. Its copies are seeded by its name, so results do not depend on order."""
    return run_piece(name, p, SHUFFLES, random.Random(name))


def main():
    ap = argparse.ArgumentParser(formatter_class=argparse.RawDescriptionHelpFormatter, description=__doc__)
    ap.add_argument('melodies', nargs='?')
    ap.add_argument('--selftest', action='store_true')
    ap.add_argument('--out', default='tunematch_out')
    ap.add_argument('--workers', type=int, default=0, help='processor cores to use (default: all)')
    args = ap.parse_args()
    begin = iso()
    print(f"START {begin}", flush=True)
    if args.selftest or not args.melodies:
        if not args.selftest:
            print("Give the melody file, for example:  python Dorabella_tunematch.py melodies.csv")
        else:
            selftest()
        print(f"START {begin}\nEND   {iso()}")
        return
    pieces = join_parts(load(args.melodies))
    os.makedirs(args.out, exist_ok=True)
    sp, rp, lp = (os.path.join(args.out, x) for x in ('state.json', 'report.txt', 'log.txt'))
    state = json.load(open(sp, encoding='utf-8')) if os.path.exists(sp) else {}

    def log(msg):
        line = f"{iso()} {msg}"
        print(line, flush=True)
        with open(lp, 'a', encoding='utf-8') as fh:
            fh.write(line + '\n')
    todo = []
    for name, p in pieces.items():
        key = json.dumps([p['notes'], p.get('lengths')], default=str)
        if not (name in state and state[name].get('key') == key and state[name].get('version') == VERSION):
            todo.append((name, p, key))
    workers = max(1, min(args.workers or (os.cpu_count() or 1), len(todo) or 1))
    log(f"START, {len(pieces)} pieces in {args.melodies}; {len(todo)} to do, on {workers} processor cores")
    todo.sort(key=lambda x: -len(x[1]['notes']))                    # longest first keeps the cores busy
    est = sum(len(p['notes']) for _, p, _ in todo) * 0.6 / workers
    log(f"TIME ESTIMATE: about {max(1, round(est / 60))} minutes (Ctrl+C stops; the same command goes on)")
    pool = ProcessPoolExecutor(max_workers=workers)
    try:
        futs = {pool.submit(_work, name, p): (name, p, key) for name, p, key in todo}
        for f in as_completed(futs):
            name, p, key = futs[f]
            r = f.result()
            r['notes'] = len(p['notes'])
            r['key'], r['version'] = key, VERSION
            r['bar_check'] = p['bar_check']
            for part in p['bar_check'].split(' | '):
                print(f"  bars: {part}")
            state[name] = r
            nr = r.get('norest')
            log(f"{name}: {len(p['notes'])} notes, D8 {r['D8']['right']} of {r['D8']['of']}, p = {r['D8']['p']:.4f}"
                + (f"; rests out D8 {nr['D8']['right']} of {nr['D8']['of']}, p = {nr['D8']['p']:.4f}" if nr else "; no rests")
                + f", {'MATCH' if r['match'] else 'no match'}")
            with open(sp, 'w', encoding='utf-8') as fh:
                json.dump(state, fh, indent=1)
            report(state, rp)
        pool.shutdown()
    except KeyboardInterrupt:
        pool.shutdown(wait=False, cancel_futures=True)
        log("Stopped by Ctrl+C. Finished pieces are saved; the same command goes on.")
    report(state, rp)
    log("END")
    print(f"START {begin}\nEND   {iso()}\nreport: {rp}")


if __name__ == '__main__':
    main()
