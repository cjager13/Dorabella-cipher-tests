#!/usr/bin/env python3
"""
Dorabella_base3.py  -  messages written in threes, with no key to search for (roadmap T1, T3 and T4)

HOW TO RUN
  python Dorabella_base3.py --selftest       # checks, power and a time estimate; the cipher is not scored
  python Dorabella_base3.py                  # the run; results in base3_out
  python Dorabella_base3.py --report-only    # rewrite the report from saved work
Ctrl+C stops and saves. The same command resumes. It stops by itself when it is finished.

NEEDS Dorabella_loopcode.py, Dorabella_wheel.py and everything they need (numpy, numba, english.txt).

THE IDEAS (Cooper W. Jager and Claude, 26 December 2026)
  Something in the cipher that takes three values can carry Morse (dot, dash, gap) or groups of three, which
  give 27 numbers, enough for an alphabet. Three such things have not been read this way:
  T1  the loop counts, in groups of three, with the 24-letter alphabet of Elgar's notebook. In October
      Dorabella_looptrits.py used 26 letters and a space, and took 1, 2, 3 loops as 0, 1, 2 only.
  T3  the TURN from each symbol to the next: right, left, or neither (the same way or half round)
  T4  the CHANGE in the loop count from each symbol to the next, on a ring of three: 0, 1 or 2

RULES (frozen 27 December 2026, before this script had scored the cipher)
  T1    loop counts as groups of three
  T3M   turns as Morse               T3G   turns as groups of three
  T4M   changes as Morse             T4G   changes as groups of three
  Morse: the three values are dot, dash and gap in any of 6 ways; one gap ends a letter, two end a word.
  Groups of three: the three values are the digits 0, 1, 2 in any of 6 ways; the three places count in any of 6
  orders; the alphabet has 24 letters (I with J, U with V) or 26, in order, starting at any of the 27 numbers; the
  next number is a space and the rest are nothing. Groups start at the 1st, 2nd or 3rd value.
  Always the 5 reading orders. So 30 readings for Morse; for groups 29,160, some of them the same.
  Statistic: the log probability of the best reading as English, given the two characters before. The groups use a model
  half with spaces and half without. A group that is no letter costs as much as a 1 in 10,000 event.
  Comparison: 5,000 shuffles of the 87 symbols and 5,000 pair-preserving copies. The larger p counts.
  Five families, so the line is p < 0.05 / 5 = 0.01. A pass must also READ as English.
  Power: 200 planted messages, half with 2 misread symbols (each spoils two turns or changes). Below 50%, a
  miss is INCONCLUSIVE. The consensus transcription; the range of p over the 1,024 readings of the uncertain symbols
  is given for information (these readings never change a loop count, so only T3 can move).

KNOWN BEFORE WRITING: October's results for loop counts in threes (letter-likeness p = 0.048 for groups that start at the first
  symbol, 0.32 and 0.95 for the second and third; counting keys 0.26; any key 0.31, low power). T1 is a follow-up to
  the first of these. Also the half-turn habit: 41 of the 86 turns are "neither".
  Power at the line on 200 planted messages (0 misread, 2 misread):
  T1 100%, 81%; T3M 97%, 78%; T3G 99%, 83%; T4M 100%, 81%; T4G 100%, 77%.
"""
import argparse
import itertools
import json
import math
import os
import random
import statistics
import time

import numpy as np

import Dorabella_loopcode as C               # Morse, reading orders, the cipher, the word list

V, Z, H, M = C.V, C.Z, C.H, C.M
VERSION, SEED = 1, 1897
FAMILIES = {'T1': 'loop counts in groups of three', 'T3M': 'turns (right, left, neither) as Morse',
            'T3G': 'turns in groups of three', 'T4M': 'changes in the loop count as Morse',
            'T4G': 'changes in the loop count in groups of three'}
LINE = 0.05 / len(FAMILIES)
COPIES, PLANTED, CHUNK = 5000, 200, 50
CHARS = 'ABCDEFGHIKLMNOPQRSTUWXYZ ?'            # 24 letters, 24 = space, 25 = nothing
PERMS = list(itertools.permutations(range(3)))
LM3 = START = KEYS = KEYNAME = None


def setup(corpus):
    """English with and without spaces, half each; and every way to turn three digits into a character."""
    global LM3, START, KEYS, KEYNAME
    C.setup(corpus)
    text = ' '.join(C.WORDS)
    c1, c2, c3 = np.ones(25), np.zeros((25, 25)), np.zeros((25, 25, 25))
    for t in (text, text.replace(' ', '')):
        x = np.array([24 if ch == ' ' else H.LIDX[ch] for ch in H.fold_base(t)])
        c1 += np.bincount(x, minlength=25)
        np.add.at(c2, (x[:-1], x[1:]), 1)
        np.add.at(c3, (x[:-2], x[1:-1], x[2:]), 1)
    p1 = c1 / c1.sum()
    p2 = (c2 + 5 * p1) / (c2.sum(1, keepdims=True) + 5)
    p3 = (c3 + 5 * p2[None]) / (c3.sum(2, keepdims=True) + 5)
    LM3 = np.full((26, 26, 26), C.BAD)                               # [two before, one before, this]
    LM3[:25, :25, :25] = np.log(p3)
    LM3[25, :25, :25] = np.log(p2)
    LM3[:, 25, :25] = np.log(p1)
    START = np.full((26, 26), C.BAD)                                 # the first two characters
    START[:25, :25] = np.log(p1)[:, None] + np.log(p2)
    START[25, :25] = C.BAD + np.log(p1)
    START[:25, 25] = np.log(p1) + C.BAD
    START[25, 25] = 2 * C.BAD
    seen, KEYNAME = {}, []
    for digit in PERMS:                                              # value v is the digit digit[v]
        for place in PERMS:
            for size in (24, 26):
                abc = [H.LIDX[ch] for ch in H.fold_base(C.OLD if size == 24 else C.NEW)] + [24] + [25] * (26 - size)
                for r in range(27):
                    row = []
                    for g in range(27):
                        v = (g // 9, g // 3 % 3, g % 3)
                        n = sum(digit[v[place[j]]] * 3 ** (2 - j) for j in range(3))
                        row.append(abc[(n + r) % 27])
                    if tuple(row) not in seen:
                        seen[tuple(row)] = len(KEYNAME)
                        KEYNAME.append(f"values = digits {digit[0]}{digit[1]}{digit[2]}, places {''.join(str(j + 1) for j in place)}, "
                                       f"{size} letters, turned {r}")
    KEYS = np.array(list(seen), np.int64)


# ============================================================== what takes three values
def stream(codes, what):
    """The values 0, 1, 2 along symbols that are already in reading order."""
    if what == 'T1':
        return [c // 10 - 1 for c in codes]
    if what == 'T3':
        t = [(b % 10 - a % 10) % 8 for a, b in zip(codes, codes[1:])]
        return [2 if v in (0, 4) else 0 if v < 4 else 1 for v in t]      # right, left, neither
    return [(b // 10 - a // 10) % 3 for a, b in zip(codes, codes[1:])]


def best_groups(codes, what):
    best = None
    for o, R in C.ORDERS:
        x = np.array(stream([codes[i] for i in R], what))
        for start in range(3):
            n = (len(x) - start) // 3
            y = x[start:start + 3 * n].reshape(n, 3)
            t = KEYS[:, y @ np.array([9, 3, 1])]                         # keys x groups
            s = (START[t[:, 0], t[:, 1]] + LM3[t[:, :-2], t[:, 1:-1], t[:, 2:]].sum(1)) / n
            k = int(s.argmax())
            if best is None or s[k] > best[0]:
                best = (float(s[k]), ''.join(CHARS[v] for v in t[k]), f"{o}; from value {start + 1}; {KEYNAME[k]}")
    return best


def best_morse(codes, what):
    best = None
    for o, R in C.ORDERS:
        x = [v + 1 for v in stream([codes[i] for i in R], what)]
        for way in C.WAYS:
            t = C.morse(x, way)
            s = C.morse_score(t)
            if best is None or s > best[0]:
                names = [{'.': 'dot', '-': 'dash', '/': 'gap'}[w] for w in way]
                a = ('right', 'left', 'neither') if what == 'T3' else ('no change', 'up one', 'up two')
                best = (s, t, f"{o}; " + ', '.join(f"{p} = {q}" for p, q in zip(a, names)))
    return best


def stat(fam, codes):
    return best_morse(codes, fam[:2]) if fam.endswith('M') else best_groups(codes, fam[:2])


# ============================================================== planted messages and copies
def plant(fam, seed, misread):
    rng = random.Random(seed)
    R = rng.choice(C.ORDERS)[1]
    what = fam[:2]
    length = 87 if what == 'T1' else 86
    i = rng.randrange(len(C.WORDS) - 60)
    words = C.WORDS[i:i + 60]
    if fam.endswith('M'):
        way = rng.choice(C.WAYS)
        back = {w: k for k, w in enumerate(way)}
        while True:
            s = '//'.join('/'.join(C.MORSE[ch] for ch in w) for w in words)[:length]
            if s[-1] != '/' and s.split('/')[-1] in C.UNMORSE:
                break
            i = rng.randrange(len(C.WORDS) - 60)
            words = C.WORDS[i:i + 60]
        x = [back[ch] for ch in s]
        plain = C.morse([v + 1 for v in x], way)
    else:
        start = rng.randrange(3)
        n = (length - start) // 3
        text = [CHARS.index(ch) for ch in H.fold_base((' ' if rng.random() < 0.5 else '').join(words))[:n]]
        key = KEYS[rng.randrange(len(KEYS))].tolist()
        x = [rng.randrange(3) for _ in range(start)]
        for v in text:
            g = key.index(v)
            x += [g // 9, g // 3 % 3, g % 3]
        x += [rng.randrange(3) for _ in range(length - len(x))]
        plain = ''.join(CHARS[v] for v in text)
    if what == 'T1':
        seq = [10 * (v + 1) + rng.randrange(1, 9) for v in x]
    elif what == 'T3':
        d = [rng.randrange(8)]
        for v in x:
            d.append((d[-1] + rng.choice(((1, 2, 3), (5, 6, 7), (0, 4))[v])) % 8)
        seq = [10 * rng.randrange(1, 4) + v + 1 for v in d]
    else:
        l = [rng.randrange(3)]
        for v in x:
            l.append((l[-1] + v) % 3)
        seq = [10 * (v + 1) + rng.randrange(1, 9) for v in l]
    page = [0] * 87
    for v, i in zip(seq, R):
        page[i] = v
    assert stream([page[i] for i in R], what) == x
    for q in rng.sample(range(87), misread):
        l, d = page[q] // 10, page[q] % 10
        page[q] = (10 * l + (d - 1 + rng.choice((1, -1))) % 8 + 1 if what == 'T3'
                   else 10 * rng.choice([k for k in (1, 2, 3) if k != l]) + d)
    return page, plain


def copies_job(seq, kind, k):
    rng = random.Random(Z.derive_seed(SEED, 'base3', kind, k))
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
    c, plain = plant(fam, Z.derive_seed(SEED, 'base3plant', fam, k), 0 if k % 2 == 0 else 2)
    s, text, _ = stat(fam, c)
    return [round(s, 5), text == plain]


def readings_job(codes):
    return [round(stat(f, codes)[0], 5) for f in FAMILIES]


def init_worker(corpus):
    Z.signal.signal(Z.signal.SIGINT, Z.signal.SIG_IGN)
    setup(corpus)


# ============================================================== report
def summary(state, fam):
    if fam not in state['real'] or min(len(state['shuffle']), len(state['pairs'])) < CHUNK:
        return None
    j = list(FAMILIES).index(fam)
    a, b = (np.array([r[j] for r in state[k]]) for k in ('shuffle', 'pairs'))

    def p(x):
        return max((1 + int((v >= x - 1e-9).sum())) / (1 + len(v)) for v in (a, b))
    x = state['real'][fam][0]
    line = max(float(np.quantile(v, 1 - LINE)) for v in (a, b))
    pl = state['planted'][fam]
    pw = [statistics.fmean([v[0] > line for v in pl[m::2]] or [0]) for m in (0, 1)]
    power = statistics.fmean(pw)
    done = min(len(state['shuffle']), len(state['pairs'])) >= COPIES and len(pl) >= PLANTED
    r = [p(v) for v in {row[j] for row in state['readings']}] or [p(x)]
    v = ('running' if not done else 'PAST THE LINE: read the text' if p(x) < LINE
         else 'no sign' if power >= 0.5 else 'INCONCLUSIVE (low power)')
    return dict(x=x, p=p(x), mean=float(a.mean()), line=line, power=power, pw=pw, lo=min(r), hi=max(r), verdict=v)


def build_report(state):
    L = ["DORABELLA BASE 3 REPORT: loop counts, turns and changes read in threes and as Morse",
         f"started {state['started']}   written {V.iso()}   sessions {state['sessions']}   computing {H.fmt_secs(state['elapsed'])}",
         f"Line: p < {LINE:.4f} ({len(FAMILIES)} families). Copies: {len(state['shuffle']):,} shuffles, {len(state['pairs']):,} pair-preserving.", "",
         "family  cipher    shuffles  line      p        p over readings   power (0 misread, 2 misread)  verdict"]
    for f in FAMILIES:
        s = summary(state, f)
        L.append(f"{f:6s}  waiting" if s is None else
                 f"{f:6s} {s['x']:8.3f}  {s['mean']:8.3f}  {s['line']:8.3f}  {s['p']:.4f}   {s['lo']:.3f} to {s['hi']:.3f}    "
                 f"{s['power']:4.0%} ({s['pw'][0]:.0%}, {s['pw'][1]:.0%})".ljust(97) + s['verdict'])
    L += [""] + [f"{f:4s} {d}" for f, d in FAMILIES.items()]
    L += ["", "BEST READINGS OF THE CIPHER (a pass must read as English; ? = nothing)"]
    for f in FAMILIES:
        if f in state['real']:
            L += [f"{f:4s} {state['real'][f][1]}", f"     {state['real'][f][2]}"]
    return '\n'.join(L + ["", "LOG (last 12 lines)"] + ['  ' + x for x in state['log'][-12:]]) + '\n'


# ============================================================== running
def make_pool(corpus, workers):
    return Z.mp.Pool(workers, initializer=init_worker, initargs=(corpus,)) if workers > 1 else None


def close(pool):
    if pool:
        try:
            pool.terminate()
            pool.join()
        except KeyboardInterrupt:
            pass


def selftest(corpus, workers):
    print("SELF-TEST. The cipher is not scored here: planted messages and scrambled copies only.")
    seq = C.cipher()
    assert stream([13, 14, 18, 17, 23], 'T3') == [0, 2, 1, 2] and stream([13, 24, 18, 37], 'T4') == [1, 2, 2]
    assert all(set(range(24)) <= set(k) for k in KEYS.tolist())
    print(f"  {len(KEYS):,} different ways to turn three digits into a letter, ok")
    pool = make_pool(corpus, workers)
    try:
        Z.run_jobs(pool, copies_job, [(seq, 'shuffle', 990000 + i) for i in range(workers)])
        t0 = time.time()
        a = [r for x in Z.run_jobs(pool, copies_job, [(seq, k, 900000 + i) for k in ('shuffle', 'pairs') for i in range(workers)]) for r in x]
        dt = (time.time() - t0) / (2 * workers)
        for j, f in enumerate(FAMILIES):
            r = Z.run_jobs(pool, plant_job, [(f, 900000 + i) for i in range(40)])
            q = float(np.quantile([x[j] for x in a], 1 - LINE))
            print(f"  {f:3s}: planted messages past the line {statistics.fmean(x[0] > q for x in r[::2]):.0%} (0 misread), "
                  f"{statistics.fmean(x[0] > q for x in r[1::2]):.0%} (2 misread); read exactly {statistics.fmean(x[1] for x in r[::2]):.0%}", flush=True)
        print(f"  TIME on {workers} workers: about {H.fmt_secs(dt * 2 * COPIES / CHUNK * 1.15)}; allow double")
    finally:
        close(pool)


def main():
    ap = argparse.ArgumentParser(formatter_class=argparse.RawDescriptionHelpFormatter, description=__doc__)
    ap.add_argument('--selftest', action='store_true')
    ap.add_argument('--report-only', action='store_true')
    ap.add_argument('--workers', type=int, default=os.cpu_count() or 1)
    ap.add_argument('--out', default='base3_out')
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
    seq = C.cipher()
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
                state['readings'] = Z.run_jobs(pool, readings_job, [(r,) for r in C.all_readings()])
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
                msg = f"{kind} {len(state[kind]):,}/{COPIES:,}  ({H.fmt_secs(time.time() - t0)})"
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
        close(pool)
        log(f"END session, {H.fmt_secs(time.time() - t_begin)}")
        Z.save_json(sp, state)
        Z.write_text(rp, build_report(state))
        print(f"START {begin}\nEND   {V.iso()}\nreport: {rp}")


if __name__ == '__main__':
    Z.mp.freeze_support()
    main()
