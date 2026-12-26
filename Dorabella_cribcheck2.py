#!/usr/bin/env python3
"""
Dorabella_cribcheck2.py  -  is the October crib result (WELLS) still there on the consensus reading?

HOW TO RUN
  python Dorabella_cribcheck2.py --selftest      # checks and a time estimate; the cipher is not scored
  python Dorabella_cribcheck2.py                 # the run; results in cribcheck2_out
  python Dorabella_cribcheck2.py --report-only   # rewrite the report from saved work
Ctrl+C stops and saves. The same command resumes.

NEEDS Dorabella_tolerant.py, Dorabella_tolerant2.py, Dorabella_cribcheck.py and everything they need,
numba, and your private Elgar_letters_to_1897.txt (read only; no text from it is saved).

WHY
  In October a list of 238 religious words, places and names (cribs) passed its line with WELLS
  (p = 0.009). Dorabella_cribcheck.py then asked what the crib itself was worth: the score with a crib
  minus the score of the same search with no crib. With Elgar's own letters as the model that passed
  too (DE, p = 0.002, line 0.025). Both runs had symbol 32 fixed at 18; every published transcription
  reads 11. The crib search on its own was rerun in December and fell to p = 0.12. This is the rerun
  of the crib check.

RULES (frozen 25 December 2026, before this script had scored the cipher)
  D1  CRIB WORTH, DRACULA ENGLISH. The ten uncertain symbols, now with 32 (18 or 11), are chosen in
      the search. Statistic: crib score minus no-crib score. For the cipher, the median over 5 seeds
      of each, then the difference; for each copy, one search of each.
  DE  CRIB WORTH, ELGAR'S VOICE. The same with his own letters as the scoring model.
  Two tests, so the line is p < 0.05 / 2 = 0.025, on 1,000 pair-preserving copies each, no early stop.
  A pass must also READ as English beyond the crib.
  A crib search is a special case of the no-crib search, so it cannot truly score higher. Where it does,
  the no-crib search got stuck, and the no-crib score is raised to the crib score (worth 0). In
  October this was not done, and DE's own value was above 0. The no-crib search is also twice as long.
  Power: 40 planted messages per test, each holding a crib, with 0, 2, 4 or 6 misread symbols.

  For information only, no line: O1 and OE are D1 and DE with symbol 32 fixed at 18, as in October. If
  they are low and D1 and DE are not, symbol 32 made the October result. If they are not low either,
  the scoring text or the stuck searches did (both changed too).
  Known before writing: the crib score alone on the new reading (p = 0.12, best crib POWELL). The
  no-crib score and the worth of a crib had not been computed.
"""
import argparse
import json
import os
import statistics
import sys
import time

import numpy as np

import Dorabella_tolerant2 as T2             # checks for numba; loads the compiled searches
import Dorabella_cribcheck as CC             # October's crib and no-crib searches

T, Z, C, S, H = T2.T, T2.Z, T2.C, T2.S, T2.H
ARMS = {'D1': ('S0', True, "crib worth, Dracula English, symbol 32 open"),
        'DE': ('E3', True, "crib worth, Elgar's voice, symbol 32 open"),
        'O1': ('S0', False, "as D1 with symbol 32 fixed at 18 (information)"),
        'OE': ('E3', False, "as DE with symbol 32 fixed at 18 (information)")}
TESTS = ('D1', 'DE')
LINE, SEED = 0.05 / 2, 1897
TARGET = {'real': 5, 'planted': 40, 'copies': 1000}
NOISE = (0, 2, 4, 6)
P = dict(r1=2, i1=6000, keep=12, r2=10, i2=20000, workers=8)   # October's crib search; 8 fixes the job split
FREE = (60, 50000)
OCTOBER = {'D1': 0.034, 'DE': 0.002}
VERSION = 1
OLD_ALTS = {}


def setup(corpus):
    """Load the cipher and its uncertain symbols (T.OPEN, T.ALTS); nothing is scored."""
    T.CORPUS = corpus
    T.OPEN, alts = S.load_cipher()
    OLD_ALTS.clear()
    OLD_ALTS.update(alts)
    T.ALTS = dict(alts)
    T.ALTS[31] = 11
    S.SEQ, S.ALTS = T.OPEN, T.ALTS
    T.init_tables()


def alts_for(arm):
    return T.ALTS if ARMS[arm][1] else OLD_ALTS


def eligible_cribs():
    """October's rule for which cribs can be tested, on copies only; once for each reading of symbol 32."""
    print("choosing the cribs that can be tested (a few minutes, first run only)...", flush=True)
    by = {k: T.eligible('CB', T.OPEN, T.ALTS if k else OLD_ALTS) for k in (True, False)}
    return {arm: by[ARMS[arm][1]] for arm in ARMS}


def material(arm, kind, n, elig):
    """(symbols, alternates, planted crib) for one search. Arms on the same reading share copies."""
    a = alts_for(arm)
    if kind == 'real':
        return T.OPEN, a, None
    if kind == 'copies':
        return (*S.null_tokens('doublet', T.OPEN, a, Z.derive_seed(SEED, 'cc2', 'copy', ARMS[arm][1], n)), None)
    s, b, _, crib, _ = C.plant_c1(elig[arm], n, NOISE[n % 4], Z.derive_seed(SEED, 'cc2', 'plant', n))
    return s, b, crib


def do_units(pool, state, corpus, arm, kind, count):
    st, style = state['st'][arm][kind], ARMS[arm][0]
    ns = range(len(st), len(st) + count)
    items = [material(arm, kind, n, state['elig']) for n in ns]
    free = C.run(pool, CC.free_job, [(corpus, style, s, a, *FREE, Z.derive_seed(SEED, 'cc2', 'free', arm, kind, n))
                                     for n, (s, a, _) in zip(ns, items)])
    new = []
    for n, (s, a, planted), f in zip(ns, items, free):
        r = CC.crib_search(pool, corpus, style, s, a, state['elig'][arm], P,
                           Z.derive_seed(SEED, 'cc2', 'crib', arm, kind, n))
        rec = dict(crib=round(r['stat'], 5), free=round(f[0], 5), word=r['crib'])
        if kind == 'planted':
            rec.update(hit=r['crib'] == planted, noise=NOISE[n % 4])
        if kind == 'real':
            rec.update(text=r['text'], order=r['order'], free_text=f[1], free_order=f[2])
        new.append(rec)
    st += new


# ============================================================== results
def worth(rec):
    return rec['crib'] - max(rec['free'], rec['crib'])


def real_worth(rs):
    c = statistics.median(r['crib'] for r in rs)
    return c - max(c, statistics.median(max(r['free'], r['crib']) for r in rs))


def pval(x, null):
    return (1 + sum(v >= x - 1e-9 for v in null)) / (1 + len(null))


def blocks(text):
    return [text[i:i + 29] for i in range(0, 87, 29)]


def build_report(state, sd=None):
    L = ["DORABELLA CRIB CHECK 2: the October crib result on the consensus reading",
         f"started {state['started']}   written {T.iso()}",
         f"compute time {H.fmt_secs(state['elapsed'])}   sessions {state['sessions']}",
         f"cribs: {len(state['elig']['D1'])} with symbol 32 open, {len(state['elig']['O1'])} with it fixed at 18",
         "", f"Worth of a crib = score with a crib minus score without one (0 = free). Line p < {LINE} for D1 and DE.",
         "", "arm      worth   copies: mean     95th     best      n       p   October   power at line   verdict"]
    for arm in ARMS:
        st = state['st'][arm]
        if not st['real']:
            L.append(f"{arm:3}  waiting")
            continue
        x = real_worth(st['real'])
        null = [worth(r) for r in st['copies']]
        if not null:
            L.append(f"{arm:3} {x:9.3f}   waiting for copies")
            continue
        p = pval(x, null)
        pw = [pval(worth(r), null) < LINE for r in st['planted']] if len(null) >= 100 else []
        pws = f"{100 * sum(pw) / len(pw):.0f}% of {len(pw)}" if pw else '-'
        done = len(null) >= state['target']['copies'] and len(st['real']) >= state['target']['real']
        v = 'running' if not done else 'information only' if arm not in TESTS else \
            'PAST THE LINE: does it read?' if p < LINE else 'No sign that a crib belongs'
        L.append(f"{arm:3} {x:9.3f}  {np.mean(null):13.3f} {np.quantile(null, .95):8.3f} {max(null):8.3f} {len(null):6d}"
                 f"  {p:.4f}   {OCTOBER.get(arm, '-')!s:>7}   {pws:>13}   {v}")
    L += ["", "FOR INFORMATION: the two scores on their own, and the luck of the search",
          "arm     crib score       p     no-crib score       p     p from single searches, averaged over the 5 seeds"]
    for arm in ARMS:
        st = state['st'][arm]
        if st['real'] and st['copies']:
            c, f = (statistics.median(r[k] for r in st['real']) for k in ('crib', 'free'))
            null = [worth(r) for r in st['copies']]
            avg = statistics.mean(pval(worth(r), null) for r in st['real'])
            L.append(f"{arm:3} {c:12.3f}  {pval(c, [r['crib'] for r in st['copies']]):.4f}  {f:14.3f}  "
                     f"{pval(f, [r['free'] for r in st['copies']]):.4f}     {avg:.4f}")
    for arm in ARMS:
        st = state['st'][arm]
        if not st['real']:
            continue
        L += ["", '-' * 100, f"{arm}  {ARMS[arm][2]}", '-' * 100,
              "crib score by seed:    " + ', '.join(f"{r['crib']:.3f} {r['word']}" for r in st['real']),
              "no-crib score by seed: " + ', '.join(f"{r['free']:.3f}" for r in st['real'])]
        for lab, r, t, o in (("best with a crib", max(st['real'], key=lambda r: r['crib']), 'text', 'order'),
                             ("best with no crib", max(st['real'], key=lambda r: r['free']), 'free_text', 'free_order')):
            L.append(f"{lab} [{r['crib' if t == 'text' else 'free']:.3f}] {r[o]}")
            L += ['    ' + b for b in blocks(r[t])]
            if sd is not None:
                L.append('    words: ' + sd.segment(r[t]))
        if st['copies']:
            words = [r['word'] for r in st['copies']]
            top = sorted(set(words), key=lambda w: (-words.count(w), w))[:6]
            L.append("best crib in the copies: " + ', '.join(f"{w} {words.count(w)}" for w in top) + f"; WELLS {words.count('WELLS')}")
            stuck = sum(r['crib'] > r['free'] for r in st['copies'])
            L.append(f"no-crib search stuck below the crib score: {stuck} of {len(words)} copies, "
                     f"{sum(r['crib'] > r['free'] for r in st['real'])} of {len(st['real'])} cipher searches")
        if st['planted']:
            L.append(f"planted: right crib found in {sum(r['hit'] for r in st['planted'])} of {len(st['planted'])}")
    return '\n'.join(L + ["", "Run log (last 12):"] + ['  ' + x for x in state['log'][-12:]]) + '\n'


# ============================================================== run
def blank():
    elig = eligible_cribs()
    return dict(version=VERSION, seed=SEED, seq=list(T.OPEN), started=T.iso(), elapsed=0.0, sessions=0, target=dict(TARGET),
                elig=elig, st={a: {k: [] for k in TARGET} for a in ARMS}, log=[])


def next_unit(state, only):
    for arm in ARMS:
        if arm in only:
            for kind in TARGET:
                left = state['target'][kind] - len(state['st'][arm][kind])
                if left > 0:
                    return arm, kind, left
    return None


def make_pool(corpus, workers):
    return Z.mp.Pool(workers, initializer=T2.fast_init, initargs=(corpus,)) if workers > 1 else None


def close(pool):
    if pool:
        pool.terminate()
        pool.join()


def selftest(corpus, workers):
    print("SELF-TEST. The cipher is not scored here: planted messages and scrambled copies only.")
    elig = eligible_cribs()
    print(f"  cribs that can fit: {len(elig['D1'])} with symbol 32 open, {len(elig['O1'])} with it fixed at 18 (October had 238)")
    assert len(elig['O1']) == 238
    for n in range(5):
        for arm in ('D1', 'O1'):
            s, _, _ = material(arm, 'copies', n, elig)
            assert len(s) == 87 and s != T.OPEN
        assert material('D1', 'copies', n, elig)[:2] == material('DE', 'copies', n, elig)[:2]
    print("  copies: 87 symbols each, the same for both scoring models, ok")
    assert worth(dict(crib=-11.0, free=-10.5)) == -0.5 and worth(dict(crib=-10.4, free=-10.5)) == 0
    assert pval(0.0, [0.0, -1.0, -2.0]) == 0.5
    print("  arithmetic: worth and p-value, ok")
    s, a, _ = material('D1', 'copies', 0, elig)
    job = (corpus, 'S0', s, a, 1, 4000, 5)
    new = CC.free_job(*job)
    C.anneal_fixed = T2.OLD_FIXED
    old = CC.free_job(*job)
    T2.install()
    assert old == new
    print("  no-crib search: compiled and original give the same answer, ok")
    pool = make_pool(corpus, workers)
    try:
        st = dict(elig=elig, st={a: {k: [] for k in TARGET} for a in ARMS})
        total = 0.0
        for arm in ('D1', 'DE'):
            do_units(pool, st, corpus, arm, 'planted', 1)                     # warms up
            t0 = time.time()
            do_units(pool, st, corpus, arm, 'copies', workers)
            dt = (time.time() - t0) / workers
            total += 2 * dt * sum(TARGET.values())
            r = st['st'][arm]['planted'][0]
            print(f"  {arm}: planted message worth {worth(r):.3f}, right crib {'found' if r['hit'] else 'not found'}; "
                  f"copies {', '.join(f'{worth(x):.3f}' for x in st['st'][arm]['copies'][:4])}; {dt:.1f}s a copy", flush=True)
        print(f"  TIME on {workers} workers: about {H.fmt_secs(total)} for everything, half of that for D1 and DE")
    finally:
        close(pool)


def main():
    ap = argparse.ArgumentParser(formatter_class=argparse.RawDescriptionHelpFormatter, description=__doc__)
    ap.add_argument('--selftest', action='store_true')
    ap.add_argument('--report-only', action='store_true')
    ap.add_argument('--only', nargs='+', choices=list(ARMS), default=list(ARMS))
    ap.add_argument('--hours', type=float, default=0, help='stop after this many hours')
    ap.add_argument('--workers', type=int, default=os.cpu_count() or 1)
    ap.add_argument('--out', default='cribcheck2_out')
    ap.add_argument('--corpus', default='english.txt')
    args = ap.parse_args()
    args.workers = max(1, args.workers)
    begin = T.iso()
    print(f"START {begin}", flush=True)
    if not os.path.exists(CC.ES.LETTERS_FILE):
        raise SystemExit(f"{CC.ES.LETTERS_FILE} is needed next to this script")
    setup(args.corpus)
    T2.install()
    if args.selftest:
        selftest(args.corpus, args.workers)
        print(f"START {begin}\nEND   {T.iso()}")
        return
    sp, rp, lp = (os.path.join(args.out, x) for x in ('state.json', 'report.txt', 'log.txt'))
    if os.path.exists(sp):
        with open(sp, encoding='utf-8') as fh:
            state = json.load(fh)
        if state['version'] != VERSION or state['seq'] != list(T.OPEN):
            raise SystemExit(f"{sp} belongs to another version or transcription. Rename the folder {args.out} and run again.")
    elif args.report_only:
        raise SystemExit(f"no saved work in {args.out}")
    else:
        state = blank()
    sd = S.StyleDict(S.base_dictionary(args.corpus), 'S0')
    if args.report_only:
        S.write_text(rp, build_report(state, sd))
        print(f"wrote {rp}\nSTART {begin}\nEND   {T.iso()}")
        return
    os.makedirs(args.out, exist_ok=True)

    def log(msg):
        line = f"{T.iso()} {msg}"
        print(line, flush=True)
        state['log'] = (state['log'] + [line])[-300:]
        with open(lp, 'a', encoding='utf-8') as fh:
            fh.write(line + '\n')

    state['sessions'] += 1
    log(f"START session {state['sessions']}, workers {args.workers}")
    S.keep_awake()
    pool = make_pool(args.corpus, args.workers)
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
            arm, kind, left = unit
            t0 = time.time()
            do_units(pool, state, args.corpus, arm, kind, min(left, 2 * args.workers if kind == 'copies' else args.workers))
            state['elapsed'] += time.time() - t0
            st = state['st'][arm]
            msg = f"{arm} {kind} {len(st[kind])}/{state['target'][kind]}  ({H.fmt_secs(time.time() - t0)})"
            if kind == 'copies':
                msg += f"  p so far {pval(real_worth(st['real']), [worth(r) for r in st['copies']]):.4f}"
            log(msg)
            S.save_json(sp, state)
            S.write_text(rp, build_report(state, sd))
    except KeyboardInterrupt:
        log("Stopped by Ctrl+C. Finished work is saved; the same command resumes.")
    finally:
        close(pool)
        log(f"END session, {H.fmt_secs(time.time() - t_begin)}")
        S.save_json(sp, state)
        S.write_text(rp, build_report(state, sd))
        print(f"START {begin}\nEND   {T.iso()}\nreport: {rp}")


if __name__ == '__main__':
    Z.mp.freeze_support()
    main()
