#!/usr/bin/env python3
"""Fila que roda depois do benchmark principal (dentro da imagem hpccs:latest).

1. Espera a linha "FIM" de data/progress.log.
2. Versão antiga (v0, commit cbfaa56), 1 core por cálculo, He e N2, 56 moléculas.
   Moléculas pequenas: uma por vez. Proteínas: até WORKERS cálculos ao mesmo tempo, cada um preso
   ao seu core físico. No fim, alguns são repetidos com a máquina livre para medir a interferência.
3. Versão atual, 32 cores, com cada tabela LJ de config/extras.
Retomável: o que está em data/v0.csv e data/tabelas.csv é pulado. Para testes: OUT, ONLY, NOWAIT, CORES, TH.
"""
import csv, glob, hashlib, os, re, shutil, subprocess, sys, tempfile, threading, time
from concurrent.futures import ThreadPoolExecutor, as_completed

SRC, RES, V0 = '/src', '/res', '/v0'
OUT = os.environ.get('OUT', RES + '/data'); ONLY = os.environ.get('ONLY', '')
CORES = [int(c) for c in os.environ.get('CORES', ','.join(map(str, list(range(14)) + list(range(18, 32))))).split(',')]
TH = int(os.environ.get('TH', 32)); IMP, SHORT, NREP = 50, 30.0, 3
GAS = {1: 'He', 2: 'N2'}
TABELAS = ['IUPAC', 'UFF', 'UFFnativo', 'DREIDING', 'OpenKIM']   # OpenKIM por último: é a mais lenta
F = ['phase', 'gas', 'file', 'atoms', 'variant', 'threads', 'rep', 'wall_s', 'ccs', 'sd_pct', 'mobility', 'lost', 'rc', 'when']
lock = threading.Lock()
for d in ('logs_v0', 'logs_tabelas', 'v0_pqr', 'tabelas_usadas'): os.makedirs(f'{OUT}/{d}', exist_ok=True)

def status(m):
    line = time.strftime('%F %T ') + m; print(line, flush=True)
    with lock, open(OUT + '/progress_fila.log', 'a') as f: f.write(line + '\n')
def recs(p): return [l for l in open(p) if l.startswith(('ATOM', 'HETATM'))]
def base(p): return os.path.basename(p)
files = sorted((p for p in glob.glob(SRC + '/pqr_files/extra/*.pqr') if re.search(ONLY, base(p))), key=lambda p: (len(recs(p)), p))
N = {p: len(recs(p)) for p in files}
def load(name):
    p = f'{OUT}/{name}.csv'
    if not os.path.exists(p):
        with open(p, 'w') as f: csv.writer(f).writerow(F)
    return {(r['phase'], r['gas'], r['file'], r['variant'], int(r['rep'])): float(r['wall_s']) for r in csv.DictReader(open(p))}
done = {n: load(n) for n in ('v0', 'tabelas')}
def grab(rx, s):
    m = re.search(rx, s); return m.group(1) if m else ''

def run(db, phase, gas, orig, inp, exe, cfgdir, table, line, variant, th, rep, env, core=None, limit=None):
    """Um cálculo. Devolve o tempo em s."""
    k = (phase, GAS[gas], base(orig), variant, rep)
    if k in done[db]: return done[db][k]
    with tempfile.TemporaryDirectory() as d:
        os.mkdir(d + '/config')
        for c in glob.glob(cfgdir + '/*.csv'): shutil.copy(c, d + '/config')
        if table: shutil.copy(table, f'{d}/config/AtomsMLJ{GAS[gas]}.csv')
        with open(d + '/config/config.in', 'w') as f: f.write(line)
        pin = (lambda: os.sched_setaffinity(0, {core})) if core is not None else None
        with open(d + '/out', 'w+', errors='replace') as o:
            t0 = time.perf_counter()
            try: rc = subprocess.run([exe, inp], cwd=d, env=dict(os.environ, OMP_NUM_THREADS=str(th), OMP_DYNAMIC='false', **env),
                                     stdout=o, stderr=subprocess.STDOUT, timeout=limit, preexec_fn=pin).returncode
            except subprocess.TimeoutExpired: rc = 124
            wall = time.perf_counter() - t0
            o.seek(0); s = o.read()
    open(f'{OUT}/logs_{db}/{phase}_{GAS[gas]}_{variant}_r{rep}_{base(orig)}.log', 'w').write(s[-20000:])
    ccs = grab(r'cross section = (\S+)', s)
    try: valid = float(ccs) > 0
    except ValueError: valid = False
    if rc == 0 and not valid: rc = 98       # a v0 termina com código 0 mesmo sem resultado
    with lock:
        with open(f'{OUT}/{db}.csv', 'a') as f:
            csv.writer(f).writerow([phase, GAS[gas], base(orig), N[orig], variant, th, rep, f'{wall:.4f}', ccs, grab(r'deviation \(percent\) = (\S+)', s),
                grab(r'\) TM mobility = \s*(\S+)', s), grab(r'lost trajectories  = (\d+)', s), rc, time.strftime('%F %T')])
        done[db][k] = wall
    status(f'{db} {phase} {GAS[gas]} {variant} {th}c r{rep} {base(orig)}: {wall:.2f}s CCS={ccs} rc={rc}')
    return wall

def report():
    r = subprocess.run([sys.executable, RES + '/scripts/report_fila.py'], env=dict(os.environ, DATA=OUT), stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
                       preexec_fn=lambda: os.sched_setaffinity(0, {35}) if 35 in os.sched_getaffinity(0) else None)
    if r.returncode: status('relatório: ERRO\n' + r.stdout[-1500:])

def elemento(n):
    n = re.sub(r"[\d'*\"]", '', n)
    return {'MN': 'Mn', 'CL': 'Cl'}.get(n.upper()) or n[0].upper()
def para_v0(p):
    """O leitor da v0 exige 10 colunas (sem cadeia), só lê ATOM e não conhece nomes como C5' ou MN.
    Os arquivos com 11 colunas são reescritos com os mesmos átomos, coordenadas, cargas e ordem."""
    L = [l.split() for l in recs(p)]
    if all(len(t) == 10 and t[0] == 'ATOM' for t in L): return p
    q = f'{OUT}/v0_pqr/{base(p)}'
    with open(q, 'w') as f:
        for i, t in enumerate(L): f.write('\t'.join(['ATOM', str(i + 1), elemento(t[2]), t[3][:3], '1', *t[-5:]]) + '\n')
    return q

def v0_run(phase, gas, p, rep, core, inp=None, limit=None):
    return run('v0', phase, gas, p, inp or para_v0(p), RES + '/build/v0_lto/hpccs', V0 + '/config', None,
               f'1\t10\t20\t{IMP}\t1000\t298.0\t{gas}\n', 'v0', 1, rep, {'OMP_PROC_BIND': 'false'}, core, limit)

def fase_v0():
    small = [p for p in files if N[p] <= 100]; big = [p for p in files if N[p] > 100]
    for p in files:                          # registro do que a v0 faz com o arquivo original
        if para_v0(p) != p: v0_run('original', 1, p, 1, CORES[0], inp=p, limit=60)
    for g in (1, 2):
        for p in small:
            if v0_run('v0', g, p, 1, CORES[0]) < SHORT:
                for r in range(2, NREP + 1): v0_run('v0', g, p, r, CORES[0])
    report()
    jobs = sorted(((g, p) for g in (2, 1) for p in big), key=lambda j: -N[j[1]] * (8 if j[0] == 2 else 1))
    livres = list(CORES)
    def job(g, p):
        with lock: c = livres.pop(0)
        try: return v0_run('v0', g, p, 1, c)
        finally:
            with lock: livres.append(c)
    with ThreadPoolExecutor(len(CORES)) as ex:
        fs = [ex.submit(job, g, p) for g, p in jobs]
        for i, f in enumerate(as_completed(fs), 1):
            f.result()
            if i % 5 == 0 or i > len(fs) - 5: report()
    for g, p in [(1, x) for x in big[:6]] + [(2, x) for x in big[:2]]: v0_run('controle', g, p, 1, CORES[0])
    status('fase v0 concluída'); report()

def fase_tabelas():
    ref = {}
    for r in csv.DictReader(open(RES + '/data/runs.csv')):
        if r['phase'] == 'scaling' and r['threads'] == '32' and r['rep'] == '1': ref[r['gas'], r['file']] = float(r['wall_s'])
    use = OUT + '/tabelas_usadas'
    with open(use + '/md5.txt', 'w') as f:
        for t in sorted(glob.glob(SRC + '/config/extras/*.csv')):
            shutil.copy(t, use); f.write(hashlib.md5(open(t, 'rb').read()).hexdigest() + '  ' + base(t) + '\n')
    for tab in TABELAS:
        for g in (1, 2):
            t = f'{use}/AtomsMLJ{GAS[g]}_{tab}.csv'
            if not os.path.exists(t): status(f'tabela ausente: {t}'); continue
            for p in files:
                lim = max(1800, 20 * ref.get((GAS[g], base(p)), 0))
                def go(r): return run('tabelas', 'tabelas', g, p, p, RES + '/build/default/hpccs', SRC + '/config', t,
                    f'1\t10\t20\t{IMP}\t1000\t298.0\t{g}\t0\t{12 if N[p] > 100 else 0}\n', tab, TH, r, {'OMP_PLACES': 'cores', 'OMP_PROC_BIND': 'close'}, None, lim)
                if go(1) < SHORT:
                    for r in range(2, NREP + 1): go(r)
            status(f'tabela {tab} {GAS[g]} concluída'); report()

def main():
    if not os.environ.get('NOWAIT'):
        status('aguardando o FIM do benchmark principal')
        while True:
            L = open(RES + '/data/progress.log').read().rstrip().splitlines()
            if L and L[-1].endswith(' FIM'): break
            time.sleep(30)
        time.sleep(30)
    status(f'início: {len(files)} arquivos'); fase_v0(); fase_tabelas(); status('FIM DA FILA')
main()
