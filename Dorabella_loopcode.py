#!/usr/bin/env python3
"""
Dorabella_loopcode.py  -  is the message only in the number of loops? And is it semaphore?

HOW TO RUN
  python Dorabella_loopcode.py --selftest       # checks, power and a time estimate; the cipher is not scored
  python Dorabella_loopcode.py                  # the run; results in loopcode_out
  python Dorabella_loopcode.py --report-only    # rewrite the report from saved work
Ctrl+C stops and saves. The same command resumes. It stops by itself when it is finished.

NEEDS Dorabella_wheel.py and everything it needs (numpy, numba, english.txt, the transcription).

THE IDEAS (Cooper W. Jager, 26 December 2026)
  1. Elgar seemed surprised that Dora could not read the letter. Perhaps only the NUMBER of loops matters
     and the directions are there to mislead. Three loop counts are enough for Morse: dot, dash and gap.
  2. Semaphore. Each flag is held in one of eight directions 45 degrees apart, and so are the symbols. Two
     flags make a letter, so two symbols would.
  These are fixed, public alphabets. There is no key to search for, so there is very little room to be fooled.

RULES (frozen 26 December 2026, before this script had scored the cipher)
  V  VALID MORSE, ANY LANGUAGE. Do the loops keep Morse's rules, whatever they say? Between two gaps there must be
     a letter or a figure that exists, and there are never more than two gaps together. Statistic: minus
     the number of broken rules, for the best of the 30 readings under M. This would catch Morse in another
     language, in initials, or with its letters enciphered.
  M  MORSE. The three loop counts are dot, dash and gap: 6 ways. One gap ends a letter, two end a word.
     5 reading orders, so 30 readings.
  B  BACON'S TWO-LETTER CIPHER. One loop count against the other two, five symbols to a letter, 17 letters. 3 ways,
     either one as A, 5 starting points, the old 24-letter and new 26-letter alphabets, 5 reading orders: 300.
  S  SEMAPHORE, FROM THE DIRECTIONS. Symbols in pairs, starting at the first or second; the picture turned to any
     of 8 angles, seen from in front or behind; 5 reading orders: 160 readings. 43 letters. Two symbols
     in the same direction are no letter.
  Statistic for M, B and S: the log probability of the best reading as English (each letter given the two before
  it, from english.txt). A group that is no letter costs as much as a 1 in 10,000 event.
  Comparison: 10,000 shuffles of the 87 symbols, and 10,000 pair-preserving copies. The larger p counts.
  Four families, so the line is p < 0.05 / 4 = 0.0125. A pass by M, B or S must also READ as English.
  Power: 200 planted messages, half with 2 misread symbols. Below 50%, a miss is INCONCLUSIVE.
  The consensus transcription is used. The range of p over the readings of the uncertain symbols is given for
  information.

NOT TESTED AGAIN: loop counts read in threes as 27 letters (Dorabella_looptrits.py, October: p = 0.048, 0.26 and
  0.31, line 0.0167; its any-key version had low power).
KNOWN BEFORE WRITING: neighbouring symbols have equal loop counts 27 times in 86, close to the 29 expected by
  chance; the half-turn habit and the posture blocks, which affect the pairs that S reads.
  Power at the line on 400 planted messages (0 misread, 2 misread): V 100%, 54%; M 100%, 92%; B 99%, 57%;
  S 100%, 100%.
LEFT OUT: a test for "any order at all" in the loops. It noticed only 15% of planted Morse messages.
"""
import argparse
import itertools
import json
import math
import os
import random
import re
import statistics
import time

import numpy as np

import Dorabella_wheel as V

Z, H, M = V.Z, V.H, V.M
VERSION, SEED = 1, 1897
FAMILIES = {'V': "loop counts that keep Morse's rules, in any language", 'M': 'Morse in the loop counts',
            'B': "Bacon's cipher in the loop counts", 'S': 'semaphore in the directions'}
LINE = 0.05 / len(FAMILIES)
COPIES, PLANTED, CHUNK = 10000, 200, 100
BAD = math.log(1e-4)
MORSE = {'A': '.-', 'B': '-...', 'C': '-.-.', 'D': '-..', 'E': '.', 'F': '..-.', 'G': '--.', 'H': '....', 'I': '..',
         'J': '.---', 'K': '-.-', 'L': '.-..', 'M': '--', 'N': '-.', 'O': '---', 'P': '.--.', 'Q': '--.-', 'R': '.-.',
         'S': '...', 'T': '-', 'U': '..-', 'V': '...-', 'W': '.--', 'X': '-..-', 'Y': '-.--', 'Z': '--..'}
UNMORSE = {v: k for k, v in MORSE.items()}
FIGURES = {'.' * k + '-' * (5 - k) for k in range(6)} | {'-' * k + '.' * (5 - k) for k in range(6)}
OLD = 'ABCDEFGHIKLMNOPQRSTUWXYZ'
NEW = 'ABCDEFGHIJKLMNOPQRSTUVWXYZ'
# Arm positions: 0 down, then clockwise as the reader sees the signaller: 1 down-left, 2 left, 3 up-left, 4 up ...
SEMAPHORE = {'A': (0, 1), 'B': (0, 2), 'C': (0, 3), 'D': (0, 4), 'E': (0, 5), 'F': (0, 6), 'G': (0, 7), 'H': (1, 2),
             'I': (1, 3), 'J': (4, 6), 'K': (1, 4), 'L': (1, 5), 'M': (1, 6), 'N': (1, 7), 'O': (2, 3), 'P': (2, 4),
             'Q': (2, 5), 'R': (2, 6), 'S': (2, 7), 'T': (3, 4), 'U': (3, 5), 'V': (4, 7), 'W': (5, 6), 'X': (5, 7),
             'Y': (3, 6), 'Z': (6, 7)}
UNSEMA = {frozenset(v): k for k, v in SEMAPHORE.items()}
ORDERS = [(o, Z.known_order(o)) for o in Z.KNOWN_ORDERS]
WAYS = list(itertools.permutations('.-/'))
LM = None
WORDS = None


# ============================================================== English
def setup(corpus):
    """Letter probabilities given the two letters before, and the words of the book."""
    global LM, WORDS
    with open(corpus, encoding='utf-8', errors='ignore') as fh:
        t = fh.read()
    a, b = re.search(r'\*\*\* ?START OF[^\n]*\n', t), re.search(r'\*\*\* ?END OF', t)
    if a and b:
        t = t[a.end():b.start()]
    WORDS = re.findall('[A-Z]+', t.upper().replace("'", '').replace('\u2019', ''))
    x = [H.LIDX[c] for c in H.fold_base(''.join(WORDS))]
    c1 = np.bincount(x, minlength=24) + 1.0
    c2 = np.zeros((24, 24))
    c3 = np.zeros((24, 24, 24))
    x = np.array(x)
    np.add.at(c2, (x[:-1], x[1:]), 1)
    np.add.at(c3, (x[:-2], x[1:-1], x[2:]), 1)
    p1 = c1 / c1.sum()
    p2 = (c2 + 5 * p1) / (c2.sum(1, keepdims=True) + 5)
    p3 = (c3 + 5 * p2[None]) / (c3.sum(2, keepdims=True) + 5)
    LM = (np.log(p1).tolist(), np.log(p2).tolist(), np.log(p3).tolist())


def english(text):
    """Log probability of a text. '?' is a group that is no letter; a space is free."""
    a = b = None
    t = 0.0
    for ch in text:
        if ch == ' ':
            continue
        if ch == '?':
            t += BAD
            a = b = None
            continue
        c = H.LIDX['I' if ch == 'J' else 'U' if ch == 'V' else ch]
        t += LM[0][c] if b is None else LM[1][b][c] if a is None else LM[2][a][b][c]
        a, b = b, c
    return t


# ============================================================== the four readings
def best_valid(l):
    best = None
    for o, R in ORDERS:
        x = [l[i] for i in R]
        for way in WAYS:
            s = ''.join(way[k - 1] for k in x)
            bad = sum(1 for g in s.split('/') if g and g not in UNMORSE and g not in FIGURES) + len(re.findall('(?=///)', s))
            if best is None or -bad > best[0]:
                best = (-bad, morse(x, way), f"{o}; {bad} broken rules")
    return best


def morse(l, way):
    """Loop counts to text. way[k-1] is what k loops mean."""
    out = []
    for group in ''.join(way[k - 1] for k in l).split('/'):
        out.append(' ' if not group else UNMORSE.get(group, '?'))
    return ''.join(out)


def morse_score(text):
    """Spaces come from empty groups. One is a word end; a second in a row should not happen."""
    t = english(text)
    letters = sum(ch != ' ' for ch in text)
    t += letters * math.log(0.8) + text.count(' ') * math.log(0.25)
    return t + 2 * BAD / 4 * len(re.findall('  ', text))


def best_morse(l):
    best = None
    for o, R in ORDERS:
        x = [l[i] for i in R]
        for way in WAYS:
            t = morse(x, way)
            s = morse_score(t)
            if best is None or s > best[0]:
                best = (s, t, f"{o}; 1, 2, 3 loops = {', '.join({'.': 'dot', '-': 'dash', '/': 'gap'}[w] for w in way)}")
    return best


def best_bacon(l):
    best = None
    for o, R in ORDERS:
        for k in (1, 2, 3):
            bits = [int(l[i] == k) for i in R]
            for flip in (0, 1):
                for start in range(5):
                    n = [int(''.join(str(b ^ flip) for b in bits[i:i + 5]), 2) for i in range(start, 83, 5)]
                    for name, abc in (('old', OLD), ('new', NEW)):
                        t = ''.join(abc[v] if v < len(abc) else '?' for v in n)
                        s = english(t) / len(t)
                        if best is None or s > best[0]:
                            best = (s, t, f"{o}; {k} loop{'s' if k > 1 else ''} = {'A' if flip else 'B'}, from symbol {start + 1}, {name} alphabet")
    return best


SEMA_TABLES = []
for _turn in range(8):
    for _side in (1, -1):
        SEMA_TABLES.append((_turn, _side, [[UNSEMA.get(frozenset(((_side * x + _turn) % 8, (_side * y + _turn) % 8)), '?')
                                            for y in range(8)] for x in range(8)]))


def best_semaphore(d):
    """d: directions 1-8 (1 up, clockwise). Position 0 of the table is down."""
    best = None
    for o, R in ORDERS:
        x = [(d[i] - 5) % 8 for i in R]
        for start in (0, 1):
            pairs = list(zip(x[start::2], x[start + 1::2]))
            for turn, side, tab in SEMA_TABLES:
                t = ''.join(tab[a][b] for a, b in pairs)
                s = english(t)
                if best is None or s > best[0]:
                    best = (s, t, f"{o}; from symbol {start + 1}, turned {turn * 45} degrees{', seen from behind' if side < 0 else ''}")
    return best


def stat(fam, codes):
    l = [c // 10 for c in codes]
    return best_valid(l) if fam == 'V' else best_morse(l) if fam == 'M' else best_bacon(l) if fam == 'B' else best_semaphore([c % 10 for c in codes])


# ============================================================== planted messages and copies
def plant(fam, seed, misread):
    rng = random.Random(seed)
    code = 'M' if fam == 'V' else fam
    R = rng.choice(ORDERS)[1]
    if code == 'M':
        way = rng.choice(WAYS)
        back = {w: k + 1 for k, w in enumerate(way)}
        while True:
            i = rng.randrange(len(WORDS) - 60)
            s = '//'.join('/'.join(MORSE[ch] for ch in w) for w in WORDS[i:i + 60])[:87]
            if s[-1] != '/' and s.split('/')[-1] in UNMORSE:
                break
        x = [back[ch] for ch in s]
        plain = morse(x, way)
    else:
        text = ''
        i = rng.randrange(len(WORDS) - 60)
        text = ''.join(WORDS[i:i + 60])
        if code == 'B':
            abc = rng.choice((OLD, NEW))
            text = H.fold_base(text) if abc == OLD else text
            plain = text[:17]
            k, flip, start = rng.choice((1, 2, 3)), rng.randrange(2), rng.randrange(3)
            bits = [rng.randrange(2) for _ in range(start)]
            bits += [int(b) for ch in plain for b in f"{abc.index(ch):05b}"]
            bits += [rng.randrange(2) for _ in range(87 - len(bits))]
            x = [k if b ^ flip else rng.choice([j for j in (1, 2, 3) if j != k]) for b in bits]
        else:
            plain, start, turn, side = text[:43], rng.randrange(2), rng.randrange(8), rng.choice((1, -1))
            x = [rng.randrange(1, 9) for _ in range(start)]
            for ch in plain:
                p = list(SEMAPHORE[ch])
                rng.shuffle(p)
                x += [(side * (v - turn)) % 8 for v in p]
                x[-2:] = [(v + 4) % 8 + 1 for v in x[-2:]]
            x += [rng.randrange(1, 9) for _ in range(87 - len(x))]
    page = [0] * 87
    for v, i in zip(x, R):
        page[i] = v
    for q in rng.sample(range(87), misread):
        page[q] = (rng.choice([j for j in (1, 2, 3) if j != page[q]]) if code != 'S' else (page[q] - 1 + rng.choice((1, -1))) % 8 + 1)
    return ([10 * v + rng.randrange(1, 9) for v in page] if code != 'S' else [10 * rng.randrange(1, 4) + v for v in page]), plain


def copies_job(seq, kind, k):
    """CHUNK copies, all four statistics."""
    rng = random.Random(Z.derive_seed(SEED, 'loopcode', kind, k))
    out = []
    for _ in range(CHUNK):
        c = list(seq)
        if kind == 'shuffle':
            rng.shuffle(c)
        else:
            c = M.doublet_shuffle(c, rng)
        out.append([round(stat(f, c)[0], 5) for f in FAMILIES])
    return out


def plant_job(fam, k):
    c, plain = plant(fam, Z.derive_seed(SEED, 'loopplant', fam, k), 0 if k % 2 == 0 else 2)
    s, text, _ = stat(fam, c)
    return [round(s, 5), text == plain]


def readings_job(codes):
    return [round(stat(f, codes)[0], 5) for f in FAMILIES]


def init_worker(corpus):
    Z.signal.signal(Z.signal.SIGINT, Z.signal.SIG_IGN)
    setup(corpus)


def cipher():
    seq, _ = Z.load_seq()
    seq = list(seq)
    for k, v in V.CONSENSUS.items():
        seq[k - 1] = v
    return seq


def all_readings():
    import Dorabella_language as LANG
    base, alts = LANG.load_cipher()
    alts = dict(alts)
    alts.setdefault(31, 11)
    return [list(s) for s in LANG.all_readings(base, alts)]


# ============================================================== report
def column(state, kind, fam):
    return [r[list(FAMILIES).index(fam)] for r in state[kind]]


def summary(state, fam):
    if fam not in state['real'] or min(len(state['shuffle']), len(state['pairs'])) < CHUNK:
        return None
    a, b = np.array(column(state, 'shuffle', fam)), np.array(column(state, 'pairs', fam))

    def p(x):
        return max((1 + int((v >= x - 1e-9).sum())) / (1 + len(v)) for v in (a, b))
    x = state['real'][fam][0]
    line = max(float(np.quantile(v, 1 - LINE)) for v in (a, b))
    pl = state['planted'][fam]
    hit = [[v[0] > line for v in pl[m::2]] for m in (0, 1)]
    pw = [statistics.fmean(h) if h else 0 for h in hit]
    power = statistics.fmean(pw)
    done = min(len(state['shuffle']), len(state['pairs'])) >= COPIES and len(pl) >= PLANTED
    r = [p(v) for v in {row[list(FAMILIES).index(fam)] for row in state['readings']}] or [p(x)]
    v = ('running' if not done else ('PAST THE LINE' + (': the loops look like Morse' if fam == 'V' else ': read the text')) if p(x) < LINE
         else 'no sign' if power >= 0.5 else 'INCONCLUSIVE (low power)')
    return dict(x=x, p=p(x), mean=float(a.mean()), line=line, power=power, pw=pw, lo=min(r), hi=max(r), verdict=v)


def build_report(state):
    L = ["DORABELLA LOOP CODE REPORT: Morse and Bacon in the loop counts, semaphore in the directions",
         f"started {state['started']}   written {V.iso()}   sessions {state['sessions']}   computing {H.fmt_secs(state['elapsed'])}",
         f"Line: p < {LINE:.4f} (4 families). Copies: {len(state['shuffle']):,} shuffles, {len(state['pairs']):,} pair-preserving.", "",
         "family  cipher    shuffles  line      p        p over readings   power (0 misread, 2 misread)  verdict"]
    for f in FAMILIES:
        s = summary(state, f)
        L.append(f"{f}       waiting" if s is None else
                 f"{f}      {s['x']:8.3f}  {s['mean']:8.3f}  {s['line']:8.3f}  {s['p']:.4f}   {s['lo']:.3f} to {s['hi']:.3f}    "
                 f"{s['power']:4.0%} ({s['pw'][0]:.0%}, {s['pw'][1]:.0%})".ljust(97) + s['verdict'])
    L += [""] + [f"{f}   {d}" for f, d in FAMILIES.items()]
    L += ["", "BEST READINGS OF THE CIPHER (a pass must read as English; ? = no such letter)"]
    for f in 'MBS':
        if f in state['real']:
            L += [f"{f}   {state['real'][f][1]}", f"    {state['real'][f][2]}"]
    l = [c // 10 for c in state['seq']]
    L += ["", "THE LOOP COUNTS"] + [' '.join(map(str, l[a:b])) for a, b in ((0, 29), (29, 60), (60, 87))]
    return '\n'.join(L + ["", "LOG (last 12 lines)"] + ['  ' + x for x in state['log'][-12:]]) + '\n'


# ============================================================== running
def make_pool(corpus, workers):
    return Z.mp.Pool(workers, initializer=init_worker, initargs=(corpus,)) if workers > 1 else None


def selftest(corpus, workers):
    print("SELF-TEST. The cipher is not scored here: planted messages and scrambled copies only.")
    seq = cipher()
    assert len(seq) == 87 and len(MORSE) == len(UNMORSE) == 26 and len(UNSEMA) == 26
    assert morse([1, 2, 3, 1, 3, 3, 2], ('.', '-', '/')) == 'AE T'
    assert best_semaphore([5, 6] * 43 + [1])[0] is not None
    assert UNSEMA[frozenset((2, 6))] == 'R' and UNSEMA[frozenset((0, 4))] == 'D' and UNSEMA[frozenset((4, 6))] == 'J'
    print("  alphabets: 26 Morse letters, 26 semaphore letters, all different, ok")
    pool = make_pool(corpus, workers)
    try:
        t0 = time.time()
        a = [r for x in Z.run_jobs(pool, copies_job, [(seq, 'shuffle', 900000 + i) for i in range(2 * workers)]) for r in x]
        dt = (time.time() - t0) / (2 * workers)
        for f in FAMILIES:
            r = Z.run_jobs(pool, plant_job, [(f, 900000 + i) for i in range(40)])
            q = float(np.quantile([x[list(FAMILIES).index(f)] for x in a], 1 - LINE))
            print(f"  {f}: planted messages past the line {statistics.fmean(x[0] > q for x in r[::2]):.0%} (0 misread), "
                  f"{statistics.fmean(x[0] > q for x in r[1::2]):.0%} (2 misread)"
                  + ('' if f == 'V' else f"; read exactly {statistics.fmean(x[1] for x in r[::2]):.0%}"), flush=True)
        print(f"  TIME on {workers} workers: about {H.fmt_secs(dt * 2 * COPIES / CHUNK + 20)}; allow double")
    finally:
        if pool:
            pool.terminate()
            pool.join()


def main():
    ap = argparse.ArgumentParser(formatter_class=argparse.RawDescriptionHelpFormatter, description=__doc__)
    ap.add_argument('--selftest', action='store_true')
    ap.add_argument('--report-only', action='store_true')
    ap.add_argument('--workers', type=int, default=os.cpu_count() or 1)
    ap.add_argument('--out', default='loopcode_out')
    ap.add_argument('--corpus', default='english.txt')
    args = ap.parse_args()
    args.workers = max(1, args.workers)
    begin = V.iso()
    print(f"START {begin}", flush=True)
    setup(args.corpus)
    if args.selftest:
        selftest(args.corpus, args.workers)
        print(f"START {begin}\nEND   {V.iso()}")
        return
    sp, rp, lp = (os.path.join(args.out, x) for x in ('state.json', 'report.txt', 'log.txt'))
    seq = cipher()
    if os.path.exists(sp):
        with open(sp, encoding='utf-8') as fh:
            state = json.load(fh)
        if state['version'] != VERSION or state['seq'] != seq:
            raise SystemExit(f"{sp} belongs to another version or transcription. Rename the folder {args.out} and run again.")
    elif args.report_only:
        raise SystemExit(f"no saved work in {args.out}")
    else:
        state = dict(version=VERSION, seed=SEED, seq=seq, started=V.iso(), elapsed=0.0, sessions=0, real={}, readings=[],
                     planted={f: [] for f in FAMILIES}, shuffle=[], pairs=[], log=[])
    if args.report_only:
        Z.write_text(rp, build_report(state))
        print(f"wrote {rp}\nSTART {begin}\nEND   {V.iso()}")
        return
    os.makedirs(args.out, exist_ok=True)

    def log(msg):
        line = f"{V.iso()} {msg}"
        print(line, flush=True)
        state['log'] = (state['log'] + [line])[-300:]
        with open(lp, 'a', encoding='utf-8') as fh:
            fh.write(line + '\n')

    state['sessions'] += 1
    log(f"START session {state['sessions']}, workers {args.workers}")
    Z.keep_awake()
    pool = make_pool(args.corpus, args.workers)
    t_begin = time.time()
    try:
        while True:
            t0 = time.time()
            if not state['real']:
                state['real'] = {f: list(stat(f, seq)) for f in FAMILIES}
                msg = "cipher scored"
            elif not state['readings']:
                state['readings'] = Z.run_jobs(pool, readings_job, [(r,) for r in all_readings()])
                msg = f"{len(state['readings']):,} readings of the uncertain symbols scored"
            elif any(len(v) < PLANTED for v in state['planted'].values()):
                f = [f for f, v in state['planted'].items() if len(v) < PLANTED][0]
                state['planted'][f] = Z.run_jobs(pool, plant_job, [(f, i) for i in range(PLANTED)])
                msg = f"{f} planted {PLANTED}/{PLANTED}"
            elif min(len(state['shuffle']), len(state['pairs'])) < COPIES:
                kind = 'shuffle' if len(state['shuffle']) <= len(state['pairs']) else 'pairs'
                k = len(state[kind]) // CHUNK
                n = min(2 * args.workers, COPIES // CHUNK - k)
                state[kind] += [r for x in Z.run_jobs(pool, copies_job, [(seq, kind, k + i) for i in range(n)]) for r in x]
                msg = f"{kind} {len(state[kind]):,}/{COPIES:,}"
            else:
                log("all finished")
                break
            state['elapsed'] += time.time() - t0
            log(msg)
            Z.save_json(sp, state)
            Z.write_text(rp, build_report(state))
    except KeyboardInterrupt:
        log("Stopped by Ctrl+C. Finished work is saved; the same command resumes.")
    finally:
        if pool:
            pool.terminate()
            pool.join()
        log(f"END session, {H.fmt_secs(time.time() - t_begin)}")
        Z.save_json(sp, state)
        Z.write_text(rp, build_report(state))
        print(f"START {begin}\nEND   {V.iso()}\nreport: {rp}")


if __name__ == '__main__':
    Z.mp.freeze_support()
    main()
