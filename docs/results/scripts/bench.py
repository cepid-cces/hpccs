#!/usr/bin/env python3
"""Benchmark do HPCCS (roda dentro da imagem hpccs:latest).

Fases: He (32..1 cores), N2 (32..1 cores), extras (32 cores: soma exata, imp=500, campos do PQR).
Uma execução por vez, para não haver disputa por CPU. Retomável: o que já está em runs.csv é pulado.
Variáveis: OUT (pasta de saída), ONLY (regex de arquivos, para teste rápido).
"""
import csv, glob, hashlib, math, os, random, re, shutil, subprocess, sys, tempfile, time

SRC, RES = '/src', '/res'
OUT = os.environ.get('OUT', RES + '/data')
ONLY = os.environ.get('ONLY', '')
HPCCS = RES + '/build/default/hpccs'
THREADS = [32, 16, 8, 4, 2, 1]
GAS = {1: 'He', 2: 'N2'}
CUT = 12
IMP = 50                 # valor do config/config.in do repositório
SHORT, NREP = 30.0, 3    # execuções com menos de SHORT s são repetidas NREP vezes
FIELDS = ['phase', 'gas', 'file', 'atoms', 'cutoff', 'imp', 'threads', 'rep', 'wall_s', 'total_time_s',
          'ccs', 'sd_pct', 'mobility', 'lost', 'notstarted', 'steplimit', 'retried', 'rc', 'when']
os.makedirs(OUT + '/logs', exist_ok=True)
CSV = OUT + '/runs.csv'

def atoms(path):
    return sum(l.startswith(('ATOM', 'HETATM')) for l in open(path))

done = set()
if os.path.exists(CSV):
    for r in csv.DictReader(open(CSV)):
        if r['rc'] == '0':
            done.add((r['phase'], r['gas'], r['file'], int(r['threads']), int(r['rep'])))
else:
    csv.writer(open(CSV, 'w')).writerow(FIELDS)

def status(msg):
    line = time.strftime('%F %T ') + msg
    print(line, flush=True)
    with open(OUT + '/progress.log', 'a') as f: f.write(line + '\n')

def grab(rx, s):
    m = re.search(rx, s)
    return m.group(1) if m else ''

def run(phase, gas, path, cut, imp, th, rep):
    """Retorna o tempo em s, ou None se já estava feito."""
    name = os.path.basename(path)
    if (phase, GAS[gas], name, th, rep) in done: return None
    with tempfile.TemporaryDirectory() as d:
        os.mkdir(d + '/config')
        for c in glob.glob(SRC + '/config/*.csv'): shutil.copy(c, d + '/config')
        with open(d + '/config/config.in', 'w') as f:
            f.write(f'1\t10\t20\t{imp}\t1000\t298.0\t{gas}\t0\t{cut}\n')
        env = dict(os.environ, OMP_NUM_THREADS=str(th), OMP_PLACES='cores', OMP_PROC_BIND='close',
                   OMP_DYNAMIC='false')
        t0 = time.perf_counter()
        try:
            p = subprocess.run([HPCCS, path], cwd=d, env=env, stdout=subprocess.PIPE,
                               stderr=subprocess.STDOUT, text=True, timeout=15 if 'carga_zero' in name else 6 * 3600)
            out, rc = p.stdout, p.returncode
        except subprocess.TimeoutExpired:
            out, rc = 'timeout', 124
        wall = time.perf_counter() - t0
    with open(f'{OUT}/logs/{phase}_{GAS[gas]}_{th:02d}c_r{rep}_{name}.log', 'w') as f: f.write(out)
    ccs = grab(r'cross section = (\S+)', out)
    if rc == 0 and not ccs: rc = 99
    row = [phase, GAS[gas], name, atoms(path), cut, imp, th, rep, f'{wall:.4f}',
           grab(r'Total Time: ([\d.]+)s', out), ccs, grab(r'deviation \(percent\) = (\S+)', out),
           grab(r'\) TM mobility = \s*(\S+)', out), grab(r'lost trajectories  = (\d+)', out),
           grab(r'not started = (\d+)', out), grab(r'pi/2\) = (\d+)', out),
           grab(r'time step = (\d+)', out), rc, time.strftime('%F %T')]
    with open(CSV, 'a') as f: csv.writer(f).writerow(row)
    status(f'{phase} {GAS[gas]} {th:2d}c r{rep} {name}: {wall:.2f}s CCS={ccs} rc={rc}')
    return wall

def cutoff(path): return CUT if atoms(path) > 100 else 0

def report():
    s = RES + '/scripts/report.py'
    if os.path.exists(s) and not ONLY:
        r = subprocess.run([sys.executable, s], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        status('relatório: ' + ('ok' if r.returncode == 0 else 'ERRO\n' + r.stdout))

def variants(path, dst):
    """Cópias do PQR com um só campo alterado (teste de sensibilidade)."""
    rec = [l.split() for l in open(path) if l.startswith(('ATOM', 'HETATM'))]
    # colunas: tipo serial nome residuo resSeq x y z carga raio
    def edit(fn):
        out = []
        for i, t in enumerate(rec):
            t = list(t); fn(i, t); out.append(t)
        return out
    def add(k, v): return lambda i, t: t.__setitem__(k, v(i, t))
    def rot(i, t):
        x, y, z = map(float, t[5:8]); a, b = 0.7, 1.1
        x, y = x*math.cos(a) - y*math.sin(a), x*math.sin(a) + y*math.cos(a)
        y, z = y*math.cos(b) - z*math.sin(b), y*math.sin(b) + z*math.cos(b)
        t[5:8] = [f'{v:.6f}' for v in (x, y, z)]
    def shift(i, t): t[5:8] = [f'{float(v) + 50:.6f}' for v in t[5:8]]
    def scale(i, t): t[5:8] = [f'{float(v) * 1.02:.6f}' for v in t[5:8]]
    shuf = edit(lambda i, t: None); random.Random(1).shuffle(shuf)
    v = {
        'original': edit(lambda i, t: None),
        'tipo_HETATM': edit(add(0, lambda i, t: 'HETATM')),
        'serial': edit(add(1, lambda i, t: str(i + 5001))),
        'residuo': edit(add(3, lambda i, t: 'XYZ')),
        'num_residuo': edit(add(4, lambda i, t: '999')),
        'raio': edit(add(9, lambda i, t: '9.99')),
        'nome_sufixo': edit(add(2, lambda i, t: t[2] + '9')),
        'ordem_linhas': shuf,
        'translacao_50A': edit(shift),
        'rotacao': edit(rot),
        'coords_x1.02': edit(scale),
        'carga_zero': edit(add(8, lambda i, t: '0.0')),
        'carga_x2': edit(add(8, lambda i, t: f'{2 * float(t[8]):.6f}')),
        'nome_C_vira_N': edit(add(2, lambda i, t: 'N' if t[2].upper().startswith('C') and not t[2].upper().startswith('CL') else t[2])),
    }
    files = []
    for k, recs in v.items():
        p = f'{dst}/{k}__{os.path.basename(path)}'
        with open(p, 'w') as f: f.writelines('\t'.join(t) + '\n' for t in recs)
        files.append(p)
    return files

def main():
    files = [f for f in glob.glob(SRC + '/pqr_files/extra/*.pqr') if re.search(ONLY, os.path.basename(f))]
    files.sort(key=lambda f: (atoms(f), f))
    with open(OUT + '/inputs.md5', 'w') as f:
        for p in files: f.write(hashlib.md5(open(p, 'rb').read()).hexdigest() + '  ' + os.path.basename(p) + '\n')
    status(f'início: {len(files)} arquivos')
    for gas in (1, 2):
        for th in THREADS:
            for p in files:
                w = run('scaling', gas, p, cutoff(p), IMP, th, 1)
                if w is not None and w < SHORT:
                    for r in range(2, NREP + 1): run('scaling', gas, p, cutoff(p), IMP, th, r)
        status(f'fase {GAS[gas]} concluída'); report()
    big = [p for p in files if atoms(p) > 100]
    # precisão: todas as moléculas pequenas e as proteínas com mais de um arquivo
    prec = [p for p in files if atoms(p) <= 100 or re.search('1hrc|1dpx', p)]
    vdir = OUT + '/variantes'; os.makedirs(vdir, exist_ok=True)
    var = [v for p in files if re.search('Cinchonine_01|1ubq', p) for v in variants(p, vdir)]
    for gas in (1, 2):
        for p in prec: run('imp500', gas, p, cutoff(p), 500, 32, 1)
        for p in var: run('campos', gas, p, cutoff(p), IMP, 32, 1)
        for p in big: run('exato', gas, p, 0, IMP, 32, 1)
    status('extras concluídos'); report()
    status('FIM')

main()
