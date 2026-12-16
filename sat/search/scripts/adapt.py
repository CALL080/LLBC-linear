# 適応分割の実行器: 根の問い合わせ（gen78.py の roots.tsv）を Kissat --unsat で並列に解き、
# 上限時間を超えた本は窓の条件（split.py）で分けて子の本として投入し直す（再帰的に）。
#
# 使い方（パッケージの最上位で）:
#   python3 scripts/adapt.py run    <作業フォルダ> [--jobs 120] [--limit 10800] [--walltime 秒] [--eager-after 600]
#   python3 scripts/adapt.py status <作業フォルダ> [--all]
#   python3 scripts/adapt.py check  <作業フォルダ> [--samples 3000]     （分割がすき間・重なりなく覆うことの検査）
#
# 木の約束:
#   本は「閉じた」= 自分が解なし（UNSAT）か、子が全部閉じた。根が全部閉じれば R 段 ≤W の特性は（その型の範囲で）無い。
#   分け方は2通り。どちらも子は親の場合をすき間・重なりなく分けたもの（split.py）:
#     * 時間切れの分割: 上限時間（既定 3 時間）を使い切った本を分ける（親は TIMEOUT）
#     * 先回りの分割（--eager-after 秒、0 で使わない）: 空いたコアがあって待っている本が無いとき、
#       その時間以上動いている本のうち一番長いものを、止めずに分けて子も並べて解く。親か子の全部か、先に閉じたほうで閉じる。
#       根が少ないとき（7段 ≤106 は 32 本）に 120 コアを遊ばせない・最後に数本だけ長く残るのを防ぐため
#   閉じた枝で動いている本は止める（CANCELLED。結果には使わない）。
#
# 状態はすべて <作業フォルダ>/journal.tsv（追記だけ）に残す。止めても、ジョブの時間切れで殺されても、次の run で続きから:
#   P <id> <根> <親> <窓の条件> <旗>       本の定義（旗: nolimit = もう分けられないので上限時間なし）
#   R <id> <判定> <秒> <CPU秒> <ホスト> <時刻> <その回の上限>
#        判定: UNSAT / SAT / TIMEOUT（分ける）/ INTERRUPTED（ジョブの終わり・停止。分けずにやり直す）/ CANCELLED / ERR
#   S <id> <鍵> <子の id,...> <eager|->     分割
#
# ソルバーは必ず独立したセッション（start_new_session = setsid）で起動する。手元の PC の WSL で、
# 親を止めた瞬間に子が SIGHUP で消えた（10-19、約10本・最長4.7時間分を失った）。
#   * 手元（WSL）: 実行器を止めても Kissat は動き続け、次の run が引き継ぐ（running.tsv）
#   * バッチ（--walltime を付けたとき）: ジョブの終わりの前に Kissat を止めて INTERRUPTED を記録し、終了コード 3 で抜ける
#     （次のジョブで続きから）。全部終われば終了コード 0。--stop-on-sat で解ありが出たら止めて 4
import argparse, fcntl, os, random, signal, socket, subprocess, sys, time
here = os.path.dirname(os.path.abspath(__file__)); top = os.path.dirname(here)
sys.path.insert(0, here)
import split as SP

DONE = ('UNSAT', 'SAT', 'TIMEOUT', 'CANCELLED')     # やり直さない判定


# ---------------------------------------------------------------- 状態（journal の再生）
class State:
    def __init__(s, D):
        s.D = D; s.roots = {}; s.order = []; s.P = {}; s.res = {}; s.hist = {}; s.kids = {}; s.errs = {}
        for l in open(f'{D}/roots.tsv', encoding='utf8'):
            if not l.strip(): continue
            name, typ, j, R, W, B, L = l.rstrip('\n').split('\t')
            s.roots[name] = dict(type=typ, j=int(j), R=int(R), W=int(W), B=[int(x) for x in B.split(',')], lb=int(L))
            s.order.append(name)
        s.idx = {n: k for k, n in enumerate(s.order)}
        s.jf = f'{D}/journal.tsv'
        if os.path.exists(s.jf):
            for l in open(s.jf, encoding='utf8'):
                f = l.rstrip('\n').split('\t')
                if f[0] == 'P':
                    s.P[f[1]] = dict(root=f[2], parent=None if f[3] == '-' else f[3], wins=SP.parse(f[4]), flags=f[5])
                    if f[5] == 'nolimit': s.res.pop(f[1], None)     # 分けられない本を上限なしでやり直す
                elif f[0] == 'R':
                    s.res[f[1]] = (f[2], float(f[3]), float(f[4]))
                    s.hist.setdefault(f[1], []).append((f[2], float(f[3]), float(f[4])))
                    if f[2] == 'ERR': s.errs[f[1]] = s.errs.get(f[1], 0) + 1
                elif f[0] == 'S': s.kids[f[1]] = (SP.parsekey(f[2]), f[3].split(','), f[4] == 'eager')

    def log(s, *f):
        with open(s.jf, 'a', encoding='utf8') as o: o.write('\t'.join(map(str, f)) + '\n')

    def add_roots(s):
        for n in s.order:
            if n not in s.P:
                s.P[n] = dict(root=n, parent=None, wins={}, flags='-'); s.log('P', n, n, '-', '-', '-')

    def closed(s, i, memo=None):
        if memo is not None and i in memo: return memo[i]
        v = s.res.get(i, ('',))[0] == 'UNSAT' or (i in s.kids and all(s.closed(c, memo) for c in s.kids[i][1]))
        if memo is not None: memo[i] = v
        return v

    def has_sat(s, i):
        return s.res.get(i, ('',))[0] == 'SAT' or (i in s.kids and any(s.has_sat(c) for c in s.kids[i][1]))

    def blocked(s, i, memo=None):
        """祖先のどれかが閉じている（この本の結果はもう要らない）"""
        p = s.P[i]['parent']
        while p is not None:
            if s.closed(p, memo): return True
            p = s.P[p]['parent']
        return False

    def pending(s):
        memo = {}
        out = [i for i in s.P if i not in s.kids and s.res.get(i, ('',))[0] not in DONE
               and s.errs.get(i, 0) < 2 and not s.blocked(i, memo)]
        return sorted(out, key=lambda i: (-i.count('.'), s.idx[s.P[i]['root']], i))

    def leaves(s, i):
        if i not in s.kids: return [i]
        return [x for c in s.kids[i][1] for x in s.leaves(c)]

    def split(s, i, nb, shape, eager=False, max_depth=12):
        """本 i を分けて子の id を返す。分けられなければ None（時間切れなら上限なしの旗を立ててやり直す）。
        深さが max_depth に達した本も分けない（上限時間が1本の最小の所要時間に近いと木が際限なく深くなるため）。"""
        p = s.P[i]; r = s.roots[p['root']]
        c = None if i.count('.') >= max_depth else SP.choose(r['type'], r['W'], r['B'], p['wins'], nb, shape)
        if c is None:
            if not eager:
                s.P[i]['flags'] = 'nolimit'; s.log('P', i, p['root'], p['parent'] or '-', SP.fmt(p['wins']), 'nolimit')
                s.res.pop(i, None)
            return None
        w, rng = c; kids = []
        for k, (lo, hi) in enumerate(rng):
            cid = f'{i}.{k}'; wins = dict(p['wins']); wins[w] = (lo, hi)
            s.P[cid] = dict(root=p['root'], parent=i, wins=wins, flags='-'); s.log('P', cid, p['root'], i, SP.fmt(wins), '-')
            kids.append(cid)
        s.kids[i] = (w, kids, eager); s.log('S', i, SP.keystr(w), ','.join(kids), 'eager' if eager else '-')
        return kids


# ---------------------------------------------------------------- 実行
def alive(pid):
    try: return open(f'/proc/{pid}/stat').read().split(')')[-1].split()[0] != 'Z'
    except (FileNotFoundError, ProcessLookupError): return False


def run(a):
    D = os.path.abspath(a.dir)
    lock = open(f'{D}/lock', 'w')
    try: fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    except BlockingIOError: sys.exit('別の実行器がこの作業フォルダで動いています')
    st = State(D); st.add_roots()
    os.makedirs(f'{D}/run', exist_ok=True); os.makedirs(f'{D}/found', exist_ok=True)
    K = a.kissat or os.environ.get('KISSAT') or os.path.expanduser('~/sat-solvers/kissat/build/kissat')
    if not os.access(K, os.X_OK): sys.exit(f'Kissat が見つかりません: {K}')
    host = socket.gethostname()
    deadline = time.time() + a.walltime - a.margin if a.walltime else None
    batch = a.walltime is not None
    nostart = min(60, a.walltime / 10) if a.walltime else 0   # ジョブの終わりの直前には新しい本を始めない
    logf = open(f'{D}/adapt.log', 'a', encoding='utf8')
    def say(m):
        logf.write(f'{time.strftime("%F %T")} {m}\n'); logf.flush()
        if a.verbose: print(m, flush=True)

    def njobs():
        try: return int(open(f'{D}/jobs.txt').read().split()[0])
        except Exception: return a.jobs

    # 前回の積み残し: 時間切れのまま分けていない本を分ける
    for i in list(st.P):
        if st.res.get(i, ('',))[0] == 'TIMEOUT' and i not in st.kids:
            k = st.split(i, a.nbins, a.shape, max_depth=a.max_depth); say(f'分割（前回の積み残し）{i} -> {k or "上限なしでやり直し"}')

    run_ = {}      # id -> dict(phase gen/sat, pid, t0, lim, own, ...)
    rf = f'{D}/running.tsv'
    if os.path.exists(rf):        # 前の実行器が残した Kissat を引き継ぐ（同じホストで、まだ動いているものだけ）
        for l in open(rf):
            f = l.split()
            if len(f) < 6 or f[0] not in st.P: continue
            i, pid, h, t0, lim, ph = f[0], int(f[1]), f[2], float(f[3]), float(f[4]), f[5]
            if h != host or ph != 'sat' or st.res.get(i, ('',))[0] in DONE: continue
            try: cmd = open(f'/proc/{pid}/cmdline').read() if alive(pid) else ''
            except FileNotFoundError: cmd = ''
            if f'/run/{i}.cnf' in cmd:
                run_[i] = dict(phase='sat', pid=pid, t0=t0, lim=lim, own=False, gen=0.0); say(f'引き継ぎ {i} pid {pid}')
            elif os.path.exists(f'{D}/run/{i}.out'):
                run_[i] = dict(phase='sat', pid=-1, t0=t0, lim=lim, own=False, gen=0.0)   # もう終わっている。下で判定を読む
    def save_running():
        with open(rf + '.tmp', 'w') as o:
            for i, r in run_.items(): o.write(f'{i} {r["pid"]} {host} {r["t0"]} {r["lim"]} {r["phase"]}\n')
        os.replace(rf + '.tmp', rf)

    stopping = [False]
    def on_signal(sig, frm): stopping[0] = True
    signal.signal(signal.SIGTERM, on_signal); signal.signal(signal.SIGINT, on_signal)

    def spawn(cmd):
        return subprocess.Popen(['/bin/sh', '-c', cmd], start_new_session=True, stdin=subprocess.DEVNULL)

    def launch(i):
        p = st.P[i]; r = st.roots[p['root']]
        cnf, mp, gen = f'{D}/run/{i}.cnf', f'{D}/run/{i}.map', f'{D}/run/{i}.gen'
        try: os.remove(f'{D}/run/{i}.out')           # 前の回の出力を読まないように
        except FileNotFoundError: pass
        cmd = (f'exec {sys.executable} {here}/cvc2cnf.py {D}/roots/{p["root"]}.cvc {cnf} --map {mp} '
               f'--matsui {",".join(map(str, r["B"]))}' + (f' --win {SP.fmt(p["wins"])}' if p['wins'] else '') + f' 2> {gen}')
        pr = spawn(cmd); run_[i] = dict(phase='gen', pid=pr.pid, pop=pr, t0=time.time(), lim=0, own=True, gen=0.0)

    def start_sat(i):
        r = run_[i]; lim = 0 if st.P[i]['flags'] == 'nolimit' else a.limit
        cut = False                  # True: 上限がジョブの終わりで決まった（超えても分けずにやり直す）
        if deadline:
            left = deadline - time.time()
            if lim == 0 or left < lim: lim, cut = left, True
        pr = spawn(f'exec {K} -q --unsat {D}/run/{i}.cnf > {D}/run/{i}.out 2>&1')
        r.update(phase='sat', pid=pr.pid, pop=pr, gen=time.time() - r['t0'], t0=time.time(), lim=lim, cut=cut)

    def reap(i):
        """終わっていれば (終了状態, CPU秒) を返す。動いていれば None。"""
        r = run_[i]
        if r['own']:
            pid, status, ru = os.wait4(r['pid'], os.WNOHANG)
            if pid == 0: return None
            r['pop'].returncode = status
            return status, ru.ru_utime + ru.ru_stime
        return None if (r['pid'] > 0 and alive(r['pid'])) else (None, float('nan'))

    def stop(i, why, sig=signal.SIGTERM):
        r = run_[i]
        if not r.get('killed'): r['killed'] = why; r['kt'] = time.time()
        try: os.killpg(r['pid'], sig)
        except (ProcessLookupError, PermissionError): pass

    def finish(i, cpu):
        r = run_.pop(i); wall = time.time() - r['t0']; p = st.P[i]; R = st.roots[p['root']]
        try: out = open(f'{D}/run/{i}.out').read() if r['phase'] == 'sat' else ''
        except FileNotFoundError: out = ''
        k = r.get('killed')
        if '\ns UNSATISFIABLE' in '\n' + out: res = 'UNSAT'
        elif '\ns SATISFIABLE' in '\n' + out: res = 'SAT'
        elif k == 'limit': res = 'TIMEOUT'                        # 上限時間を使い切った → 分ける
        elif k == 'cancel': res = 'CANCELLED'                     # 閉じた枝の本
        elif k in ('deadline', 'stop'): res = 'INTERRUPTED'       # ジョブの終わり・停止 → やり直す
        elif not r['own']: res = 'INTERRUPTED'                    # 引き継いだ本が判定なしで消えた
        else: res = 'ERR'
        st.res[i] = (res, wall, cpu)
        st.log('R', i, res, f'{wall:.1f}', f'{cpu:.1f}', host, int(time.time()), f'{r["lim"]:.0f}')
        if res == 'ERR':
            st.errs[i] = st.errs.get(i, 0) + 1
            try: msg = open(f'{D}/run/{i}.gen').read()[-300:] if r['phase'] == 'gen' else out[-300:]
            except FileNotFoundError: msg = ''
            say(f'!! 失敗 {i}（{r["phase"]}）: {msg}')
        say(f'{i} {res} {wall:.0f}s' + (f'（CNF 生成 {r["gen"]:.0f}s）' if r['phase'] == 'sat' else ''))
        if res == 'SAT':
            m = subprocess.run([sys.executable, f'{here}/cvc2cnf.py', '--decode', f'{D}/run/{i}.map', f'{D}/run/{i}.out'],
                               capture_output=True, text=True).stdout
            open(f'{D}/found/{i}.model', 'w').write(m)
            v = subprocess.run([sys.executable, f'{here}/verify.py', f'{D}/found/{i}.model', str(R['R']), str(R['W'])],
                               capture_output=True, text=True, cwd=top)
            with open(f'{D}/found.txt', 'a', encoding='utf8') as o: o.write(f'== {i}  窓 {SP.fmt(p["wins"])}\n{v.stdout}{v.stderr}\n')
            say(f'!! 解あり {i}: ' + (v.stdout.strip().splitlines() or ['検算の出力なし'])[-1])
            if a.stop_on_sat: found_sat.append(i)
        if res == 'TIMEOUT' and i not in st.kids:
            kd = st.split(i, a.nbins, a.shape, max_depth=a.max_depth); say(f'分割 {i} -> {kd or "これ以上分けない。上限なしでやり直し"}')
        for ext in ('cnf',) + (() if res == 'SAT' else ('map',)):
            try: os.remove(f'{D}/run/{i}.{ext}')
            except FileNotFoundError: pass

    say(f'開始 host={host} jobs={njobs()} limit={a.limit}s walltime={a.walltime} eager_after={a.eager_after} '
        f'未了 {len(st.pending())} 本')
    last_save = 0; noeager = set(); found_sat = []
    while True:
        now = time.time(); late = bool(deadline and now > deadline)
        # 終わった本・止める本
        memo = {}
        for i in list(run_):
            r = run_[i]
            x = reap(i)
            if x is not None:
                if r['phase'] == 'gen' and x[0] == 0 and not r.get('killed') and not stopping[0] and not late:
                    start_sat(i)
                else:
                    finish(i, x[1]); memo = {}
                continue
            if r.get('kt'):
                if now - r['kt'] > 30: stop(i, r['killed'], signal.SIGKILL)
                continue
            if st.blocked(i, memo) or (i in st.kids and st.closed(i, memo)): stop(i, 'cancel')
            elif late or (stopping[0] and (batch or a.kill_on_stop)): stop(i, 'stop' if stopping[0] else 'deadline')
            elif r['phase'] == 'sat' and r['lim'] and now - r['t0'] > r['lim']: stop(i, 'deadline' if r.get('cut') else 'limit')
            elif r['phase'] == 'gen' and stopping[0]: stop(i, 'stop', signal.SIGKILL)
        if found_sat and not stopping[0]:
            say(f'解ありが出たので止める（--stop-on-sat）: {found_sat[0]}'); stopping[0] = True
            for i in list(run_): stop(i, 'stop')
        if stopping[0] and not (batch or a.kill_on_stop) and not found_sat:
            for i in [i for i, r in run_.items() if r['phase'] == 'gen']: run_.pop(i)
            save_running(); say(f'実行器を止めた（Kissat {len(run_)} 本は動かしたまま。次の run で引き継ぐ）'); return 2
        # 待っている本を始める（分割で増えた子は先頭）
        can_start = not stopping[0] and not (deadline and deadline - time.time() < nostart)
        todo = [i for i in st.pending() if i not in run_]
        while todo and len(run_) < njobs() and can_start: launch(todo.pop(0))
        # 先回りの分割: 空きがあって待ちが無ければ、一番長く動いている本を止めずに分ける（1回の見回りで1本）
        if can_start and a.eager_after and not todo and len(run_) < njobs():
            cand = [(now - r['t0'], i) for i, r in run_.items() if r['phase'] == 'sat' and i not in st.kids
                    and i not in noeager and not r.get('kt') and now - r['t0'] >= a.eager_after]
            if cand:
                i = max(cand)[1]; kd = st.split(i, a.nbins, a.shape, eager=True, max_depth=a.max_depth)
                if kd: say(f'先回りの分割 {i}（{max(cand)[0]:.0f}s 動いている）-> {kd}')
                else: noeager.add(i)
        if now - last_save > 10: save_running(); last_save = now
        if not run_ and (not todo or not can_start): break
        time.sleep(a.poll)
    save_running()
    left = len(st.pending())
    say(f'終了 未了 {left} 本' + ('' if left else '（全部済み）'))
    if found_sat: return 4
    return 0 if left == 0 else 3


# ---------------------------------------------------------------- 進み具合
def status(a):
    D = os.path.abspath(a.dir); st = State(D)
    if os.path.exists(f'{D}/assumptions.txt'): print(open(f'{D}/assumptions.txt', encoding='utf8').read().rstrip())
    tot = dict(closed=0, sat=0, open=0); cpu = 0.0; rows = []; memo = {}
    byroot = {}
    for i, p in st.P.items(): byroot.setdefault(p['root'], []).append(i)
    for n in st.order:
        if n not in st.P: rows.append(f'{n:22s} 未着手'); tot['open'] += 1; continue
        allp = byroot.get(n, [])
        c = sum(x[2] if x[2] == x[2] else x[1] for i in allp for x in st.hist.get(i, []))
        cpu += c
        if st.has_sat(n): tag = '解あり！'; tot['sat'] += 1
        elif st.closed(n, memo): tag = '閉じた'; tot['closed'] += 1
        else: tag = '未了'; tot['open'] += 1
        to = sum(1 for i in allp for x in st.hist.get(i, []) if x[0] == 'TIMEOUT')
        rows.append(f'{n:22s} {tag:6s} 本 {len(allp):4d}  時間切れ {to:3d}  CPU {c / 3600:7.2f} h')
    print('\n'.join(r for r in rows if a.all or '閉じた' not in r))
    run_ = {}
    if os.path.exists(f'{D}/running.tsv'):
        for l in open(f'{D}/running.tsv'):
            f = l.split()
            if len(f) >= 6 and f[0] in st.P: run_[f[0]] = time.time() - float(f[3])
    if run_:
        print(f'-- 動いている本 {len(run_)}（running.tsv、最長の5本）')
        for i, e in sorted(run_.items(), key=lambda x: -x[1])[:5]: print(f'   {i}  {e / 3600:.2f} h  窓 {SP.fmt(st.P[i]["wins"])}')
    print(f'== 根 {len(st.order)} 本: 閉じた {tot["closed"]}、解あり {tot["sat"]}、未了 {tot["open"]}  '
          f'（本 {len(st.P)}、待ちの本 {len(st.pending())}、CPU 合計 {cpu / 3600:.1f} h）')
    if os.path.exists(f'{D}/found.txt'): print('!! found.txt に解あり（verify.py の検算つき）。中身を確認すること')
    if tot['closed'] == len(st.order) and len(st.order):
        r = st.roots[st.order[0]]
        print(f'全部の根が閉じた: {r["R"]}段で重み ≤{r["W"]} の特性は（上の型の範囲で）無い。前提は assumptions.txt')


# ---------------------------------------------------------------- 検査（分割の正しさ。分割の規則とは独立に journal だけから）
def check(a):
    D = os.path.abspath(a.dir); st = State(D); bad = 0
    for i, (w, kids, _) in st.kids.items():
        p = st.P[i]; W = st.roots[p['root']]['W']
        plo, phi = p['wins'].get(w, SP.full_range(w, W))
        rng = []
        for c in kids:
            q = st.P[c]['wins']
            if {k: v for k, v in q.items() if k != w} != {k: v for k, v in p['wins'].items() if k != w}:
                print('子の条件が親と違う:', i, c); bad += 1
            rng.append(q[w])
        ok = rng[0][0] == plo and rng[-1][1] == phi and all(u == y + 1 for (x, y), (u, v) in zip(rng, rng[1:])) \
            and all(x <= y for x, y in rng)
        if not ok: print('すき間か重なり:', i, w, (plo, phi), rng); bad += 1
    # 標本: 段ごとの重み・活性数を乱数で作り、各根の葉のうちちょうど1つに入ること
    rnd = random.Random(1)
    for n in st.order:
        if n not in st.P: continue
        r = st.roots[n]; R = r['R']; lv = st.leaves(n)
        if len(lv) == 1: continue
        for _ in range(a.samples):
            wt = {k: 2 * rnd.randint(0, r['W'] // 4) for k in range(1, R + 1)}
            na = {k: rnd.randint(0, 32) for k in range(1, R + 1)}
            if sum(wt.values()) > r['W']: wt = {k: v * rnd.randint(0, 1) for k, v in wt.items()}
            if sum(wt.values()) > r['W']: continue
            hit = [i for i in lv if all(lo <= SP.value(k, wt, na) <= hi for k, (lo, hi) in st.P[i]['wins'].items())]
            if len(hit) != 1: print('標本が', len(hit), '個の葉に入った:', n, wt, na, hit[:3]); bad += 1; break
    print(f'分割 {len(st.kids)} 回（うち先回り {sum(1 for v in st.kids.values() if v[2])}）、本 {len(st.P)}: '
          + ('すき間・重なりなし（OK）' if not bad else f'異常 {bad} 件'))
    return 1 if bad else 0


if __name__ == '__main__':
    ap = argparse.ArgumentParser(); sub = ap.add_subparsers(dest='cmd', required=True)
    r = sub.add_parser('run'); r.add_argument('dir')
    r.add_argument('--jobs', type=int, default=os.cpu_count(), help='同時に解く本数（作業フォルダの jobs.txt で動かしたまま変えられる）')
    r.add_argument('--limit', type=float, default=10800, help='1本の上限時間（秒）。超えたら分ける')
    r.add_argument('--eager-after', type=float, default=600, help='先回りの分割をする本の最短の経過時間（秒）。0 で使わない')
    r.add_argument('--walltime', type=float, help='バッチのジョブの経過時間の上限（秒）。その前に止めて終了コード 3')
    r.add_argument('--margin', type=float, default=300, help='ジョブの終わりの何秒前に止めるか')
    r.add_argument('--max-depth', type=int, default=12, help='これより深くは分けない（上限なしで解く）')
    r.add_argument('--nbins', type=int, default=4); r.add_argument('--shape', default='geo', choices=['geo', 'even'])
    r.add_argument('--kissat'); r.add_argument('--poll', type=float, default=2.0)
    r.add_argument('--kill-on-stop', action='store_true', help='実行器を止めたら Kissat も止める（手元で。バッチでは常に止める）')
    r.add_argument('--stop-on-sat', action='store_true', help='解ありが出たら全部止めて終了コード 4（重みを下から上げて最小を探すとき）')
    r.add_argument('-v', '--verbose', action='store_true')
    s = sub.add_parser('status'); s.add_argument('dir'); s.add_argument('--all', action='store_true')
    c = sub.add_parser('check'); c.add_argument('dir'); c.add_argument('--samples', type=int, default=3000)
    a = ap.parse_args()
    sys.exit({'run': run, 'status': status, 'check': check}[a.cmd](a) or 0)
