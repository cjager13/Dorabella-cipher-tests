#!/usr/bin/env python3
"""
Dorabella_decoy.py  -  are the half-turned symbols decoys? And did the wheel add anything?

HOW TO RUN (best after Dorabella_wheel2.py has finished; it uses the saved work in wheel2_out)
  python Dorabella_decoy.py --selftest       # checks and a time estimate; the cipher is not scored
  python Dorabella_decoy.py                  # the run; results in decoy_out
  python Dorabella_decoy.py --report-only    # rewrite the report from saved work
Ctrl+C stops and saves. The same command resumes. It stops by itself when it is finished.

NEEDS Dorabella_wheel2.py, Dorabella_wheel.py and everything they need. Without wheel2_out/state.json
the decoy tests still run, and the two wheel questions say "waiting".

THE IDEA
  A decoy is a symbol that means nothing, put in to mislead. Perhaps Elgar followed a letter with the same
  shape turned half round, to hide it. Take the turned symbols out, and an ordinary one-key message is left.

RULES (frozen 26 December 2026, before this script had scored the cipher; settings chosen on planted messages)
  PART 1, DECOYS. No wheel. Any key, one letter for each symbol.
  A   23 decoys: the second symbol of each separate half-turn pair, read from left to right. 64 letters.
  B   13 decoys: as A, for pairs with equal loops only. 74 letters.
  C   27 decoys: every symbol that is a half-turn of the one just before it, also in chains. 60 letters.
  F   23 decoys: as A, but the FIRST symbol of each pair is the decoy. 64 letters.
  N   A, B, C and F read with Elgar's notebook key, from all 24 starting positions. Each way is measured
      against the copies in standard deviations, and the best one counts.
  Statistic: the best average quadgram score. Cipher: median of 5 searches. Comparison: 2,000
  pair-preserving copies with 23 separate half-turns, 13 of them same-loop. The first 1,000 are the same
  copies that Dorabella_wheel2.py used. Five families, so the line is p < 0.05 / 5 = 0.01. A pass must
  also READ as English. Power: 100 planted messages, half with 2 misread symbols. Below 50%, a miss is
  INCONCLUSIVE.

  PART 2, DID THE WHEEL ADD ANYTHING? Wheel tests DS and RS drop the same 23 symbols as A and then turn
  the wheel as well. For the cipher and for each of the 1,000 shared copies: wheel score minus A's score.
  GD  the gain from the A to Z disk (DS minus A)
  GR  the gain from the notebook ring (RS minus A)
  Two questions, so the line is p < 0.05 / 2 = 0.025. If the gain is ordinary, turning the wheel did
  nothing for the cipher that it does not do for scrambled copies, and the low p values of DS and RS come
  from the 64 symbols that were kept.

THIS IS A FOLLOW-UP. It was written because DS (p = 0.049) and RS (p = 0.087) came out low. A shares its
  letters and copies with them, so a low p for A is not separate evidence. A was on the list of tests
  before that (as "half-turns as decoys", with 60 or 74 letters left).
KNOWN BEFORE THE RUN: the results of DS and RS, and the number and places of the half-turns.
  Rough power at the line on 160 planted messages (0 misread, 2 misread): A 99%, 91%; B 100%, 100%;
  C 100%, 84%; F 100%, 96%; N 100%, 100%. On 60 planted wheel messages: GD 93%, 73%; GR 97%, 57%. So part 2 is a
  sharper check on DS than the DS test was (72%, 10%).
"""
import argparse
import json
import os
import random
import statistics
import time

import numpy as np

import Dorabella_wheel2 as W                 # the ring, signals, copies and the compiled search

V, Z, H = W.V, W.Z, W.H
VERSION = 1
SEED = 1897
FAMILIES = {'A': 'second symbol of each separate half-turn pair is a decoy (64 letters)',
            'B': 'as A, pairs with equal loops only (74 letters)',
            'C': 'every symbol that half-turns the one before it is a decoy (60 letters)',
            'F': 'first symbol of each separate half-turn pair is a decoy (64 letters)',
            'N': "A, B, C and F with Elgar's notebook key"}
WAYS = {'A': 64, 'B': 74, 'C': 60, 'F': 64}
GAINS = {'GD': ('DS', 'gain from turning the A to Z disk'), 'GR': ('RS', 'gain from turning the notebook ring')}
LINE, GAIN_LINE = 0.05 / len(FAMILIES), 0.05 / len(GAINS)
TARGET = {'real': 5, 'planted': 100, 'copies': 2000}
SEARCH = (40, 60000)                         # restarts, steps


def drop(c, way):
    """Positions that carry letters once the decoys are out."""
    if way == 'C':
        return [i for i in range(len(c)) if not i or not W.is_signal(c[i - 1], c[i], 'all')]
    sig = W.separate(c, 'same' if way == 'B' else 'all')
    out = set(sig) if way == 'F' else {i + 1 for i in sig}
    return [i for i in range(len(c)) if i not in out]


def hide(sym, way, rng):
    """Put decoys into a finished message: wherever a letter would be misread without one, and at will."""
    which = 'same' if way == 'B' else 'all'
    n = len(sym)
    free = max(0.02, (87 - n - n / (24 if way == 'B' else 8)) / n)

    def turned(a):
        b = (a + 12) % 24
        return b if way == 'B' else b // 3 * 3 + rng.randrange(3)
    c, letters, fresh = [], [], True
    for k, x in enumerate(sym):
        clash = bool(c) and not fresh and W.is_signal(c[-1], x, which)
        made = False
        if k or way == 'F':
            if way == 'F':
                if clash or rng.random() < free:
                    d = turned(x)
                    if not (c and not fresh and W.is_signal(c[-1], d, which)):
                        c.append(d)
                        made = True
            elif clash or (way == 'C' or not fresh) and rng.random() < free:
                c.append(turned(c[-1]))
                made = True
        letters.append(len(c))
        c.append(x)
        fresh = made if way == 'F' else False
    if len(c) == 86 and way != 'F':
        c.append(turned(c[-1]))
    return c if len(c) == 87 and drop(c, way) == letters else None


def plant(fam, seed, misread):
    rng = random.Random(seed)
    way = rng.choice('ABCF') if fam == 'N' else fam
    while True:
        a = rng.randrange(len(V.LETTERS) - 87)
        plain = [int(x) for x in V.LETTERS[a:a + WAYS[way]]]
        if fam == 'N':
            t = rng.randrange(24)
            key = [(x + t) % 24 for x in range(24)]
        else:
            key = rng.sample(range(24), 24)
        c = hide([key[x] for x in plain], way, rng)
        if c is not None:
            break
    clean = list(c)
    for q in rng.sample(range(87), misread):                       # one direction out
        c[q] = (c[q] + rng.choice((3, -3))) % 24
    return c, plain, way, clean, key


def search(c, fam, seed):
    if fam != 'N':
        u = [c[i] for i in drop(c, fam)]
        v, p = W.solve((u, [0] * len(u), 1, None), SEARCH, seed)
        return dict(stat=round(v, 5), text=Z.text_of(p))
    out = {}
    for way in WAYS:
        u = np.array([c[i] for i in drop(c, way)])
        P = (u + np.arange(24)[:, None]) % 24
        sc = V.Q[((P[:, :-3] * 24 + P[:, 1:-2]) * 24 + P[:, 2:-1]) * 24 + P[:, 3:]].sum(1) / (len(u) - 3)
        k = int(sc.argmax())
        out[way] = [round(float(sc[k]), 5), Z.text_of([int(x) for x in P[k]]), f"start {k}"]
    return dict(modes=out)


def the_copy(seq, n):
    return W.copy_of(seq, Z.derive_seed(W.SEED, 'wheel2copy', n))          # the very copies of wheel version 2


def job(fam, kind, n, seq):
    seed, plain = Z.derive_seed(SEED, 'decoy', fam, kind, n), None
    if kind == 'real':
        c = list(seq)
    elif kind == 'copies':
        c = the_copy(seq, n)
    else:
        c, plain = plant(fam, seed, 0 if n % 2 == 0 else 2)[:2]
    r = search(c, fam, seed)
    if plain is not None:
        t = Z.text_of(plain)
        texts = [v[1] for v in r['modes'].values()] if fam == 'N' else [r['text']]
        r['right'] = max(sum(a == b for a, b in zip(x, t)) / len(t) if len(x) == len(t) else 0 for x in texts)
        r['misread'] = 0 if n % 2 == 0 else 2
    if kind == 'copies':
        r.pop('text', None)
    return r


# ============================================================== report
def values(state, fam, kind):
    rows = state['st'][fam][kind]
    if fam != 'N':
        return [r['stat'] for r in rows]
    cop = state['st'][fam]['copies']
    if len(cop) < 10:
        return []
    ref = {}
    for m in WAYS:
        x = [r['modes'][m][0] for r in cop]
        ref[m] = (statistics.fmean(x), statistics.stdev(x))
    return [max((r['modes'][m][0] - a) / b for m, (a, b) in ref.items()) for r in rows]


def summary(state, fam):
    real, cop, pl = (values(state, fam, k) for k in ('real', 'copies', 'planted'))
    if not real or len(cop) < 10:
        return None
    x = statistics.median(real)
    done = all(len(state['st'][fam][k]) >= state['target'][k] for k in TARGET)
    q = float(np.quantile(cop, 1 - LINE))
    pw = {m: [v > q for v, r in zip(pl, state['st'][fam]['planted']) if r['misread'] == m] for m in (0, 2)}
    power = statistics.fmean(pw[0] + pw[2]) if pl else 0.0
    p = V.pval(x, cop)
    v = ('running' if not done else 'PAST THE LINE: read the text' if p < LINE else
         'no sign' if power >= 0.5 else 'INCONCLUSIVE (low power)')
    return dict(x=x, p=p, mean=statistics.fmean(cop), q=q, n=len(cop), power=power, verdict=v,
                p0=statistics.fmean(pw[0]) if pw[0] else 0, p2=statistics.fmean(pw[2]) if pw[2] else 0)


def gain(state, wheel, g):
    """Wheel score minus decoy score, for the cipher and for each shared copy."""
    w = (wheel or {}).get('st', {}).get(GAINS[g][0])
    a = state['st']['A']
    if not w or wheel['seq'] != state['seq'] or len(w['real']) < 5 or len(a['real']) < 5:
        return None
    n = min(len(w['copies']), len(a['copies']))
    if n < 10:
        return None
    x = statistics.median(r['stat'] for r in w['real']) - statistics.median(r['stat'] for r in a['real'])
    d = [w['copies'][i]['stat'] - a['copies'][i]['stat'] for i in range(n)]
    p = V.pval(x, d)
    v = 'running' if n < 1000 else 'the wheel added more than for copies' if p < GAIN_LINE else 'ordinary: the wheel added nothing special'
    return dict(x=x, mean=statistics.fmean(d), q=float(np.quantile(d, 1 - GAIN_LINE)), p=p, n=n, verdict=v)


def build_report(state, wheel):
    L = ["DORABELLA DECOY REPORT: half-turned symbols taken out, and what the wheel added",
         f"started {state['started']}   written {V.iso()}   sessions {state['sessions']}   computing {H.fmt_secs(state['elapsed'])}", "",
         f"PART 1, DECOYS. Line: p < {LINE:.4f} ({len(FAMILIES)} families), against pair-preserving copies.",
         "family  cipher    copies    line      p        copies done  power (0 misread, 2 misread)  verdict"]
    for f in FAMILIES:
        s = summary(state, f)
        L.append(f"{f}       waiting" if s is None else
                 f"{f}      {s['x']:8.3f}  {s['mean']:8.3f}  {s['q']:8.3f}  {s['p']:.4f}   {s['n']:5d}        "
                 f"{s['power']:4.0%} ({s['p0']:.0%}, {s['p2']:.0%})".ljust(94) + s['verdict'])
    L += ["", f"PART 2, WHAT THE WHEEL ADDED (wheel score minus A's score). Line: p < {GAIN_LINE:.4f} (2 questions).",
          "        cipher    copies    line      p        copies       verdict"]
    for g in GAINS:
        s = gain(state, wheel, g)
        L.append(f"{g}      waiting (needs A here, and {GAINS[g][0]} in wheel2_out/state.json)" if s is None else
                 f"{g}     {s['x']:8.3f}  {s['mean']:8.3f}  {s['q']:8.3f}  {s['p']:.4f}   {s['n']:5d}        {s['verdict']}")
    L += [""] + [f"{f}   {d}" for f, d in FAMILIES.items()] + [f"{g}  {d[1]}" for g, d in GAINS.items()]
    L += ["", "BEST READINGS OF THE CIPHER (a pass must read as English)"]
    for f in FAMILIES:
        rows = state['st'][f]['real']
        if rows and f != 'N':
            r = max(rows, key=lambda r: r['stat'])
            L.append(f"{f}   {r['stat']:.3f}  {r['text']}")
        elif rows:
            L += [f"N as {m}  {v[0]:.3f}  {v[1]}  ({v[2]})" for m, v in rows[0]['modes'].items()]
    return '\n'.join(L + ["", "LOG (last 12 lines)"] + ['  ' + x for x in state['log'][-12:]]) + '\n'


# ============================================================== running
def load_wheel(path):
    try:
        with open(path, encoding='utf-8') as fh:
            return json.load(fh)
    except (OSError, ValueError):
        return None


def next_unit(state, only):
    for kind in ('real', 'planted', 'copies'):
        for f in FAMILIES:
            left = state['target'][kind] - len(state['st'][f][kind])
            if f in only and left > 0:
                return f, kind, left
    return None


def selftest(corpus, workers, wheel):
    print("SELF-TEST. The cipher is not scored here: planted messages and scrambled copies only.")
    seq = V.ring_cipher()
    assert {w: len(drop(seq, w)) for w in WAYS} == WAYS
    print("  letters left after taking the decoys out: A 64, B 74, C 60, F 64, ok")
    n = 0
    for f in FAMILIES:
        for i in range(200):
            c, plain, way, clean, key = plant(f, Z.derive_seed('t', f, i), 0)
            inv = Z.inverse(key)
            assert len(c) == 87 and c == clean and [inv[c[j]] for j in drop(c, way)] == plain
            n += 1
    print(f"  {n:,} planted messages hidden among decoys and read back, ok")
    for i in range(20):
        c = the_copy(seq, i)
        assert sorted(zip(c, c[1:])) == sorted(zip(seq, seq[1:])) and {w: len(drop(c, w)) for w in WAYS} == WAYS
    print("  copies keep every neighbouring pair and leave the same number of letters, ok")
    if wheel and wheel['seq'] == seq:
        print("  wheel2_out found: " + ', '.join(f"{f} {len(wheel['st'][f]['copies'])} copies" for f in ('DS', 'RS')))
    else:
        print("  wheel2_out/state.json not found: part 2 will wait for it")
    pool = W.make_pool(corpus, workers)
    try:
        total = 0.0
        for f in FAMILIES:
            Z.run_jobs(pool, job, [(f, 'copies', 900000 + i, seq) for i in range(workers)])       # warms up
            t0 = time.time()
            Z.run_jobs(pool, job, [(f, 'copies', 910000 + i, seq) for i in range(2 * workers)])
            dt = (time.time() - t0) / (2 * workers)
            total += dt * sum(TARGET.values())
            r = Z.run_jobs(pool, job, [(f, 'planted', 920000 + 2 * i, seq) for i in range(4)])
            print(f"  {f}: letters right in 4 planted messages {', '.join(format(x['right'], '.0%') for x in r)}; {dt:.2f}s a copy", flush=True)
        print(f"  TIME on {workers} workers: about {H.fmt_secs(total)} for everything; allow double")
    finally:
        if pool:
            pool.terminate()
            pool.join()


def main():
    ap = argparse.ArgumentParser(formatter_class=argparse.RawDescriptionHelpFormatter, description=__doc__)
    ap.add_argument('--selftest', action='store_true')
    ap.add_argument('--report-only', action='store_true')
    ap.add_argument('--only', nargs='+', choices=list(FAMILIES), default=list(FAMILIES))
    ap.add_argument('--hours', type=float, default=0, help='stop after this many hours')
    ap.add_argument('--workers', type=int, default=os.cpu_count() or 1)
    ap.add_argument('--out', default='decoy_out')
    ap.add_argument('--wheel', default=os.path.join('wheel2_out', 'state.json'), help='saved work of Dorabella_wheel2.py (read only)')
    ap.add_argument('--corpus', default='english.txt')
    args = ap.parse_args()
    args.workers = max(1, args.workers)
    begin = V.iso()
    print(f"START {begin}", flush=True)
    V.setup(args.corpus)
    wheel = load_wheel(args.wheel)
    if args.selftest:
        selftest(args.corpus, args.workers, wheel)
        print(f"START {begin}\nEND   {V.iso()}")
        return
    sp, rp, lp = (os.path.join(args.out, x) for x in ('state.json', 'report.txt', 'log.txt'))
    seq = V.ring_cipher()
    if os.path.exists(sp):
        with open(sp, encoding='utf-8') as fh:
            state = json.load(fh)
        if state['version'] != VERSION or state['seq'] != seq:
            raise SystemExit(f"{sp} belongs to another version or transcription. Rename the folder {args.out} and run again.")
    elif args.report_only:
        raise SystemExit(f"no saved work in {args.out}")
    else:
        state = dict(version=VERSION, seed=SEED, seq=seq, started=V.iso(), elapsed=0.0, sessions=0,
                     target=dict(TARGET), st={f: {k: [] for k in TARGET} for f in FAMILIES}, log=[])
    if args.report_only:
        Z.write_text(rp, build_report(state, wheel))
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
    pool = W.make_pool(args.corpus, args.workers)
    t_begin = time.time()
    try:
        while True:
            if args.hours and time.time() - t_begin > args.hours * 3600:
                log("hour limit reached")
                break
            unit = next_unit(state, args.only)
            if unit is None:
                log("all finished")
                break
            f, kind, left = unit
            size = min(left, (400 if f == 'N' else 10 * args.workers) if kind == 'copies' else 2 * args.workers)
            k = len(state['st'][f][kind])
            t0 = time.time()
            state['st'][f][kind] += Z.run_jobs(pool, job, [(f, kind, k + i, seq) for i in range(size)])
            state['elapsed'] += time.time() - t0
            msg = f"{f} {kind} {k + size}/{state['target'][kind]}  ({H.fmt_secs(time.time() - t0)})"
            s = summary(state, f)
            if s:
                msg += f"  p so far {s['p']:.4f}"
            log(msg)
            Z.save_json(sp, state)
            Z.write_text(rp, build_report(state, wheel))
    except KeyboardInterrupt:
        log("Stopped by Ctrl+C. Finished work is saved; the same command resumes.")
    finally:
        if pool:
            pool.terminate()
            pool.join()
        log(f"END session, {H.fmt_secs(time.time() - t_begin)}")
        Z.save_json(sp, state)
        Z.write_text(rp, build_report(state, wheel))
        print(f"START {begin}\nEND   {V.iso()}\nreport: {rp}")


if __name__ == '__main__':
    Z.mp.freeze_support()
    main()
