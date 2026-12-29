#!/usr/bin/env python3
"""Gera relatorio_benchmark.md, tabelas CSV e gráficos a partir de data/runs.csv.
Pode rodar com o benchmark incompleto: só usa o que já existe."""
import csv, math, os, re, statistics as st, sys
from collections import defaultdict
RES = os.environ.get('RES', '/res'); SRC = os.environ.get('SRC', '/src')
sys.path.insert(0, RES + '/build/pylib'); os.environ.setdefault('MPLCONFIGDIR', '/tmp/mpl')
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, FixedFormatter, NullLocator

FIG = RES + '/figuras'; TAB = RES + '/tabelas'
for d in (FIG, TAB): os.makedirs(d, exist_ok=True)
BLUE, ORANGE, AQUA, INK, MUTE, GRID = '#257de0', '#f47230', '#00b894', '#191919', '#666666', '#e4e4e4'
plt.rcParams.update({'font.size': 10, 'axes.edgecolor': '#bbbbbb', 'axes.labelcolor': MUTE, 'text.color': INK,
    'xtick.color': MUTE, 'ytick.color': MUTE, 'axes.spines.top': False, 'axes.spines.right': False, 'axes.grid': True,
    'grid.color': GRID, 'grid.linewidth': .7, 'axes.axisbelow': True, 'legend.frameon': False, 'lines.linewidth': 2,
    'axes.titlesize': 11, 'axes.titleweight': 'bold', 'axes.titlelocation': 'left', 'figure.dpi': 140})
TH = [1, 2, 4, 8, 16, 32]; GASES = ['He', 'N2']

NAMES = {'01_N-ethyl': 'N-etilanilina', '02_Acet': 'Acetaminofeno', '03_Preg': 'Pregabalina', '04_Ephe': 'Efedrina',
 '05_Phen': 'Fenacetina', '06_Napr': 'Naproxeno', '07_Alpr': 'Alprenolol', '08_5-p': '5-(p-metilfenil)-5-fenil-hidantoína',
 '09_Trim': 'Trimetoprima', '10_Onda': 'Ondansetrona', '11_Cinch': 'Cinchonina', '12_Sulp': 'Sulpirida',
 '13_Cloz': 'N-óxido de clozapina', '14_Cort': 'Cortisona', '15_Tric': 'Triclormetiazida', '16_Amlo': 'Anlodipino',
 '17_Doxa': 'Doxazosina', '18_Vera': 'Verapamil', '19_Sild': 'Sildenafil', '20_Rese': 'Reserpina', '1hrc': 'Citocromo c',
 '1mlt': 'Melitina', '1fd3': 'β-defensina humana 2', '2akq_01': 'β-lactoglobulina A (monômero)',
 '2akq_02': 'β-lactoglobulina A (dímero)', '3bsz': 'Transtirretina (tetrâmero)', '6pti': 'BPTI', '1ubq': 'Ubiquitina',
 '1lds': 'β2-microglobulina', '3v03': 'Albumina sérica bovina', '1tei': 'Concanavalina A (tetrâmero)', '1hfx': 'α-lactalbumina',
 '4ayu': 'SAP (pentâmero)', '1dpx': 'Lisozima', '4w6z': 'Álcool desidrogenase (tetrâmero)', '1aqf': 'Piruvato quinase (tetrâmero)',
 '1cfd': 'Calmodulina', '1vxg': 'Mioglobina', '4avt': 'SAP (decâmero)', '1gzx': 'Hemoglobina (dímero αβ)',
 '1jst': 'CDK2–ciclina A', '1pfh': 'HPr fosforilada', '1bf5': 'STAT1–DNA', '1gpb': 'Glicogênio fosforilase b (dímero)'}
def nm(f): return next((v for k, v in NAMES.items() if k in f), f)
def short(f): return f.replace('.pqr', '')

rows = [r for r in csv.DictReader(open(RES + '/data/runs.csv'))]
ok = [r for r in rows if r['rc'] == '0']
for r in ok:
    for k in ('atoms', 'imp', 'threads', 'rep', 'lost', 'notstarted', 'steplimit', 'retried'): r[k] = int(r[k])
    for k in ('wall_s', 'ccs', 'sd_pct'): r[k] = float(r[k])
atoms = {r['file']: r['atoms'] for r in ok if r['phase'] != 'campos'}
files = sorted(atoms, key=lambda f: (atoms[f], f))
T, C, SE = defaultdict(list), defaultdict(set), {}
for r in ok:
    if r['phase'] == 'scaling':
        k = (r['gas'], r['file'], r['threads'])
        T[k].append(r['wall_s']); C[k].add(r['ccs'])
        SE[r['gas'], r['file']] = r['sd_pct'] / math.sqrt(10)
T = {k: st.median(v) for k, v in T.items()}
one = {(r['phase'], r['gas'], r['file']): r for r in ok if r['phase'] != 'scaling'}
def ccs(g, f):
    s = set().union(*[C.get((g, f, t), set()) for t in TH]); return min(s) if s else None
full = {g: [f for f in files if all((g, f, t) in T for t in TH)] for g in GASES}
total = 56 * 6
prog = {g: sum((g, f, t) in T for f in files for t in TH) for g in GASES}
gm = lambda v: math.exp(sum(map(math.log, v)) / len(v))
def n(x, d=2): return f'{x:.{d}f}'.replace('.', ',')
def table(name, head, body):
    with open(f'{TAB}/{name}.csv', 'w') as f: w = csv.writer(f); w.writerow(head); w.writerows(body)
    return '\n'.join(['| ' + ' | '.join(head) + ' |', '|' + '|'.join(['---'] * len(head)) + '|'] +
                     ['| ' + ' | '.join(map(str, b)) + ' |' for b in body]) + '\n'
def save(fig, name): fig.savefig(f'{FIG}/{name}.png', bbox_inches='tight', facecolor='white'); plt.close(fig)
def coreaxis(ax):
    ax.set_xscale('log', base=2); ax.xaxis.set_major_locator(FixedLocator(TH)); ax.xaxis.set_major_formatter(FixedFormatter([str(t) for t in TH])); ax.set_xlabel('Cores')
CLS = [('até 100 átomos (soma exata)', lambda a: a <= 100, BLUE), ('101 a 5.100 átomos (corte 12 Å)', lambda a: 100 < a <= 5100, ORANGE),
       ('mais de 5.100 átomos (corte 12 Å)', lambda a: a > 5100, AQUA)]
have = [g for g in GASES if full[g]]
o = []; A = o.append

A('# Benchmark do HPCCS: desempenho e corretude em He e N2\n')
if min(prog.values()) < total or not any(k[0] == 'exato' and k[1] == 'N2' for k in one):
    A(f'> **Resultado parcial.** Varredura de cores: He {prog["He"]}/{total}, N2 {prog["N2"]}/{total} combinações de arquivo e cores. '
      'As tabelas de escalabilidade só incluem arquivos já medidos com 1 a 32 cores.\n')
A('## 1. Resumo\n'); summary = len(o); A('')

# --- configuração
A('## 2. Configuração usada\n')
A('```text\n' + open(RES + '/data/ambiente.txt').read().strip() + '\n```\n')
A('**Build:** `cmake -S . -B build && cmake --build build` (Release, padrão do projeto), com `-O3 -ffast-math -march=native -mtune=native -mfma -fopenmp` e sem LTO.\n')
tun = defaultdict(list)
for l in open(RES + '/tuning/variantes.txt'):
    p = l.split()
    if len(p) == 8: tun[p[0], p[1][4:], p[5]].append(float(p[7][:-1]))
cases = sorted({k[1:] for k in tun})
A('Ele foi escolhido depois de medir quatro variantes com 32 cores (menor tempo em s; "–" = não medido):\n')
A(table('variantes_build', ['Build'] + [f'{ {"1":"He","2":"N2"}[g]} {short(f)}' for g, f in cases],
    [[lab] + [n(min(tun[b, g, f])) if (b, g, f) in tun else '–' for g, f in cases] for b, lab in
     (('default', 'padrão (usado)'), ('lto', 'LTO'), ('v512', 'vetores de 512 bits'), ('v512lto', 'vetores de 512 bits + LTO'))]))
A('O LTO empata com o padrão e os vetores de 512 bits são mais lentos nesta CPU.\n')
A('**`config.in`** (campos separados por tabulação; gás 1 = He, 2 = N2):\n')
A('```text\n# até 100 átomos (soma exata)\n1  10  20  50  1000  298.0  <gás>  0  0\n# mais de 100 átomos (corte de 12 Å, octree)\n1  10  20  50  1000  298.0  <gás>  0  12\n```\n')
A(table('configuracao', ['Campo', 'Valor'], [['Conformações', 1], ['Ciclos (itn)', 10], ['Pontos de velocidade (inp)', 20],
   ['Pontos de Monte Carlo (imp)', '50 (500 nas execuções de precisão)'], ['Rotações (ipr, não usado pelo programa)', 1000], ['Temperatura', '298 K'],
   ['Modelo de N2', '0 (MOBCAL)'], ['Corte', '0 até 100 átomos; 12 Å acima disso'], ['Trajetórias por cálculo', '10.000 (100.000 com imp = 500)']]))
A('`imp = 50` é o valor do `config/config.in` do repositório. O README cita 500 como padrão, o que tornaria a varredura cerca de 10 vezes mais longa.\n')
A('**Medição:** uma execução por vez; `OMP_PLACES=cores` e `OMP_PROC_BIND=close`, ou seja, uma thread por core físico. Até 16 cores tudo fica em um soquete; 32 cores usam os dois. '
  'O tempo é o de parede do processo. Execuções com menos de 30 s foram feitas 3 vezes e vale a mediana; as demais, uma vez.\n')

# --- desempenho
A('## 3. Desempenho\n')
res = {}
if have:
    body = []
    for g in have:
        tot = {t: sum(T[g, f, t] for f in full[g]) for t in TH}
        for t in TH:
            s = [T[g, f, 1] / T[g, f, t] for f in full[g]]
            res[g, t] = (tot[t], tot[1] / tot[t], gm(s), min(s), max(s))
            gain = '–' if t == 1 else n((tot[t // 2] / tot[t] - 1) * 100, 1) + '%'
            body.append([g, t, n(tot[t] / 60, 1), n(tot[1] / tot[t]) + 'x', n(100 * tot[1] / tot[t] / t, 1) + '%', gain, n(gm(s)) + 'x', f'{n(min(s))}x a {n(max(s))}x'])
    A('Soma dos tempos dos arquivos. "Ganho" é o aumento de velocidade ao dobrar os cores (ideal: 100%).\n')
    A(table('resumo_escalabilidade', ['Gás', 'Cores', 'Tempo total (min)', 'Speedup do total', 'Eficiência', 'Ganho ao dobrar', 'Speedup médio por arquivo (geom.)', 'Faixa do speedup'], body))
    for kind, title, fn in (('speedup', 'Speedup', lambda s, t: s), ('eficiencia', 'Eficiência paralela (%)', lambda s, t: 100 * s / t)):
        fig, axs = plt.subplots(1, len(have), figsize=(5 * len(have), 4.1), sharey=True, squeeze=False)
        for ax, g in zip(axs[0], have):
            ax.plot(TH, TH if kind == 'speedup' else [100] * 6, color='#aaaaaa', lw=1.2, ls='--', label='ideal')
            for lab, sel, c in CLS:
                fs = [f for f in full[g] if sel(atoms[f])]
                if fs: ax.plot(TH, [fn(gm([T[g, f, 1] / T[g, f, t] for f in fs]), t) for t in TH], color=c, marker='o', ms=6, mec='white', label=f'{lab}, n={len(fs)}')
            coreaxis(ax); ax.set_title(g)
            if kind == 'speedup': ax.set_yscale('log', base=2); ax.yaxis.set_major_locator(FixedLocator(TH)); ax.yaxis.set_major_formatter(FixedFormatter([str(t) for t in TH]))
            else: ax.set_ylim(0, 112)
        axs[0][0].set_ylabel(title + ' (média geométrica)')
        h, l = axs[0][0].get_legend_handles_labels(); fig.legend(h, l, loc='upper center', bbox_to_anchor=(.5, 0), ncol=2)
        save(fig, kind); A(f'![{title} por número de cores](figuras/{kind}.png)\n')
    fig, axs = plt.subplots(1, len(have), figsize=(5 * len(have), 4.1), sharey=True, squeeze=False)
    for ax, g in zip(axs[0], have):
        for t, c in ((1, BLUE), (32, ORANGE)):
            ax.scatter([atoms[f] for f in full[g]], [T[g, f, t] for f in full[g]], s=34, color=c, edgecolor='white', lw=.8, label=f'{t} core' + 's' * (t > 1))
        ax.set_xscale('log'); ax.set_yscale('log'); ax.set_xlabel('Átomos'); ax.set_title(g)
    axs[0][0].set_ylabel('Tempo (s)'); axs[0][0].legend(loc='upper left'); save(fig, 'tempo_por_tamanho')
    A('![Tempo por tamanho da molécula](figuras/tempo_por_tamanho.png)\n')
    if len(have) == 2:
        both = [f for f in full['He'] if f in full['N2']]
        rr = [T['N2', f, 32] / T['He', f, 32] for f in both]
        A(f'Com 32 cores, o N2 custa entre {n(min(rr), 1)} e {n(max(rr), 1)} vezes o tempo do He para o mesmo arquivo (média geométrica: {n(gm(rr), 1)}).\n')
A('### Tempo por arquivo\n')
for g in GASES:
    fs = [f for f in files if any((g, f, t) in T for t in TH)]
    if not fs: continue
    A(f'<details><summary>{g}: tempo em s e speedup com 32 cores</summary>\n')
    A(table(f'tempos_{g}', ['Arquivo', 'Átomos'] + [f'{t} c' for t in TH] + ['Speedup 32 c'],
        [[short(f), atoms[f]] + [n(T[g, f, t]) if (g, f, t) in T else '–' for t in TH] + [n(T[g, f, 1] / T[g, f, 32]) + 'x' if (g, f, 1) in T and (g, f, 32) in T else '–'] for f in fs]))
    A('</details>\n')

# --- corretude
A('## 4. Corretude\n')
A('Não há comparação com valores experimentais: não encontrei uma tabela publicada com acesso aberto. As verificações abaixo mostram que o cálculo é consistente, não que a CCS concorda com o experimento.\n')
A('### 4.1 Mesmo resultado com qualquer número de cores\n')
bad = [(g, f) for g in GASES for f in files if len(set().union(*[C.get((g, f, t), set()) for t in TH])) > 1]
cmpn = sum(1 for g in GASES for f in files if sum((g, f, t) in T for t in TH) > 1)
A(f'{cmpn} pares de gás e arquivo comparados entre números de cores: ' + ('**todos com CCS idêntica** nos 7 algarismos impressos.\n' if not bad else f'**{len(bad)} com diferença**: ' + ', '.join(f'{g} {short(f)}' for g, f in bad) + '.\n'))
if have:
    fig, axs = plt.subplots(1, len(have), figsize=(4.6 * len(have), 4.2), squeeze=False)
    for ax, g in zip(axs[0], have):
        x = [min(C[g, f, 1]) for f in full[g]]; y = [min(C[g, f, 32]) for f in full[g]]; lim = [min(x) * .8, max(x) * 1.25]
        ax.plot(lim, lim, color='#aaaaaa', lw=1.2, ls='--'); ax.scatter(x, y, s=34, color=BLUE, edgecolor='white', lw=.8)
        ax.set_xscale('log'); ax.set_yscale('log'); ax.set_title(g); ax.set_xlabel('CCS com 1 core (Å²)')
    axs[0][0].set_ylabel('CCS com 32 cores (Å²)'); save(fig, 'ccs_1_vs_32'); A('![CCS com 1 e com 32 cores](figuras/ccs_1_vs_32.png)\n')
sc = [r for r in ok if r['phase'] in ('scaling', 'imp500', 'exato')]
A('### 4.2 Trajetórias\n')
scg = {g: [r for r in sc if r['gas'] == g] for g in GASES}; gt = [g for g in GASES if scg[g]]
ntraj = {g: sum(200 * r['imp'] for r in scg[g]) for g in gt}
def trcell(g, k): v = sum(r[k] for r in scg[g]); return [v, f'{100 * v / ntraj[g]:.5f}%'.replace('.', ',')]
A(table('trajetorias', ['Verificação'] + [c for g in gt for c in (f'{g}: trajetórias', f'{g}: fração')], [[l] + [c for g in gt for c in trcell(g, k)] for k, l in
   (('lost', 'Excluídas (energia não conservada)'), ('retried', 'Repetidas com passo menor'), ('steplimit', 'No limite de passos (ângulo = π/2)'), ('notstarted', 'Não iniciadas (potencial desprezível)'))]))
A('Total: ' + '; '.join(f'{g}, {n(ntraj[g] / 1e6, 1)} milhões de trajetórias em {len(scg[g])} execuções' for g in gt) + '.\n')
fails = [r for r in rows if r['rc'] != '0' and 'carga_zero' not in r['file']]
A('Nenhuma execução falhou.\n' if not fails else f'**{len(fails)} execuções falharam:** ' + ', '.join(f"{r['phase']} {r['gas']} {r['file']} (rc={r['rc']})" for r in fails) + '\n')
A('### 4.3 CCS e tamanho\n')
fig, ax = plt.subplots(figsize=(6.4, 4.3)); fits = {}
for g, c in zip(GASES, (BLUE, ORANGE)):
    p = [(atoms[f], ccs(g, f)) for f in files if ccs(g, f)]
    if len(p) < 5: continue
    lx, ly = [math.log(a) for a, _ in p], [math.log(v) for _, v in p]; b, a = st.linear_regression(lx, ly); fits[g] = (b, st.correlation(lx, ly) ** 2)
    ax.scatter(*zip(*p), s=34, color=c, edgecolor='white', lw=.8, label=g); xs = [min(x for x, _ in p), max(x for x, _ in p)]
    ax.plot(xs, [math.exp(a) * x ** b for x in xs], color=c, lw=1.2)
ax.set_xscale('log'); ax.set_yscale('log'); ax.set_xlabel('Átomos'); ax.set_ylabel('CCS (Å²)'); ax.legend(); save(fig, 'ccs_por_tamanho')
A('![CCS por tamanho](figuras/ccs_por_tamanho.png)\n')
A('Para corpos compactos, a CCS deve crescer aproximadamente com N^(2/3). Ajuste obtido: ' + '; '.join(f'{g}, expoente {n(b, 3)} (R² = {n(r, 4)})' for g, (b, r) in fits.items()) + '.\n')
both = [f for f in files if ccs('He', f) and ccs('N2', f)]
if both:
    rt = [ccs('N2', f) / ccs('He', f) for f in both]
    A(f'A CCS em N2 é maior que em He em {sum(r > 1 for r in rt)} de {len(rt)} arquivos, com razão de {n(max(rt))} a {n(min(rt))}. '
      'A diferença relativa é maior nas moléculas pequenas, como esperado: o N2 é maior e mais polarizável.\n')
A('### 4.4 Corte de 12 Å contra a soma exata\n')
ex = {g: [(f, 100 * (ccs(g, f) / one['exato', g, f]['ccs'] - 1), SE[g, f], T.get((g, f, 32)), one['exato', g, f]['wall_s']) for f in files if ('exato', g, f) in one and ccs(g, f)] for g in GASES}
hx = [g for g in GASES if ex[g]]
if hx:
    fig, axs = plt.subplots(1, len(hx), figsize=(5 * len(hx), 3.9), sharey=True, squeeze=False)
    for ax, g in zip(axs[0], hx):
        ax.axhline(0, color='#aaaaaa', lw=1)
        ax.errorbar([atoms[e[0]] for e in ex[g]], [e[1] for e in ex[g]], yerr=[e[2] for e in ex[g]], fmt='o', color=BLUE, ecolor='#b9cfe8', elinewidth=1.2, ms=6, mec='white')
        ax.set_xscale('log'); ax.set_xlabel('Átomos'); ax.set_title(g)
    axs[0][0].set_ylabel('CCS com corte − exata (%)\nbarra: erro padrão de Monte Carlo'); save(fig, 'corte_vs_exato')
    A('![Corte contra soma exata](figuras/corte_vs_exato.png)\n')
    for g in hx:
        q = max(ex[g], key=lambda e: abs(e[1])); fast = [e for e in ex[g] if e[4] > e[3]]
        A(f'- **{g}:** maior diferença {n(abs(q[1]), 3)}% ({nm(q[0])}); {sum(abs(e[1]) <= e[2] for e in ex[g])} de {len(ex[g])} dentro do erro padrão. O corte foi mais rápido em {len(fast)} de {len(ex[g])} arquivos'
          + (f', com ganho máximo de {n(max(e[4] / e[3] for e in ex[g]), 1)}x.' if fast else '.'))
    A(''); A('<details><summary>Tabela: corte e soma exata, 32 cores</summary>\n')
    A(table('corte_vs_exato', ['Gás', 'Arquivo', 'Átomos', 'Diferença na CCS (%)', 'Erro padrão (%)', 'Tempo com corte (s)', 'Tempo exato (s)'],
        [[g, short(e[0]), atoms[e[0]], n(e[1], 3), n(e[2]), n(e[3]), n(e[4])] for g in hx for e in ex[g]])); A('</details>\n')
else: A('_Pendente: roda depois da varredura em N2._\n')
exp = RES + '/data/experimental.csv'
if os.path.exists(exp):
    E = [r for r in csv.DictReader(open(exp)) if ccs(r['gas'], r['file'])]
    A('### 4.5 Comparação com valores experimentais\n')
    A(table('experimental', ['Gás', 'Arquivo', 'Calculada', 'Experimental', 'Diferença', 'Fonte'], [[r['gas'], short(r['file']), n(ccs(r['gas'], r['file']), 1), r['ccs'], n(100 * (ccs(r['gas'], r['file']) / float(r['ccs']) - 1), 1) + '%', r['fonte']] for r in E]))

# --- CCS por molécula
def pqr(f):
    L = [l.split() for l in open(f'{SRC}/pqr_files/extra/{f}') if l.startswith(('ATOM', 'HETATM'))]
    return [(t[2], tuple(map(float, t[-5:-2])), float(t[-2]), t[-1]) for t in L]
Q = {f: pqr(f) for f in files}; q = {f: sum(a[2] for a in Q[f]) for f in files}
A('## 5. CCS por molécula\n')
A('CCS em Å² com imp = 50; ± é o erro padrão da média dos 10 ciclos.\n')
A(table('ccs', ['Molécula', 'Arquivo', 'Átomos', 'Carga'] + [f'CCS {g}' for g in GASES],
   [[nm(f), short(f), atoms[f], n(q[f])] + [f'{n(ccs(g, f), 1)} ± {n(SE[g, f] * ccs(g, f) / 100, 1)}' if ccs(g, f) else '–' for g in GASES] for f in sorted(files, key=lambda f: (nm(f), f))]))

A('### 5.1 Picos de CCS\n')
A('Cada pico é uma gaussiana centrada na CCS calculada, com altura normalizada e desvio padrão igual ao erro padrão da média (o ± da tabela acima). '
  'A largura mostra a incerteza de Monte Carlo do cálculo, **não** a largura de um pico medido por mobilidade iônica, que depende da difusão e da resolução do instrumento. '
  'Em cada gráfico, os arquivos estão em ordem de CCS naquele gás.\n')
def lab(f):
    if sum(nm(x) == nm(f) for x in files) == 1: return nm(f)
    m = re.search(r'carga_(\d+)', f)
    return nm(f) + (f', carga {m.group(1)}' if m else ' ' + short(f)[-2:])
def picos(g, fs, name, title):
    fs = sorted([f for f in fs if ccs(g, f)], key=lambda f: ccs(g, f), reverse=True)
    if not fs: return
    fig, ax = plt.subplots(figsize=(8.6, .36 * len(fs) + 1.3)); vals = []; c = BLUE if g == 'He' else ORANGE
    for i, f in enumerate(fs):
        mu = ccs(g, f); sd = SE[g, f] * mu / 100; vals += [mu - 4 * sd, mu + 4 * sd]
        x = [mu + sd * k / 20 for k in range(-80, 81)]; y = [i + .82 * math.exp(-.5 * (k / 20) ** 2) for k in range(-80, 81)]
        ax.fill_between(x, i, y, color=c, alpha=.3, lw=0); ax.plot(x, y, color=c, lw=1.3)
        ax.annotate(n(mu, 1), (mu + 2 * sd, i + .3), xytext=(4, 0), textcoords='offset points', fontsize=7.5, color=INK, va='center')
    pad = .08 * (max(vals) - min(vals)); ax.set_xlim(min(vals) - pad / 2, max(vals) + pad); ax.set_ylim(-.15, len(fs) + .1)
    ax.set_yticks(range(len(fs)), [lab(f) for f in fs]); ax.tick_params(axis='y', length=0); ax.set_xlabel(f'CCS em {g} (Å²)'); ax.set_title(f'{g}: {title}')
    save(fig, f'{name}_{g}'); A(f'![Picos de CCS em {g}: {title}](figuras/{name}_{g}.png)\n')
for g in GASES:
    A(f'#### {g}\n')
    picos(g, [f for f in files if atoms[f] <= 100], 'picos_ccs_pequenas', 'moléculas até 100 átomos')
    picos(g, [f for f in files if 100 < atoms[f] <= 2600], 'picos_ccs_proteinas', 'proteínas de 101 a 2.600 átomos')
    picos(g, [f for f in files if atoms[f] > 2600], 'picos_ccs_complexos', 'proteínas e complexos com mais de 2.600 átomos')

A('## 6. Mesma molécula: os campos do arquivo mudam o resultado?\n')
A('### 6.1 Arquivos diferentes da mesma molécula\n')
G = defaultdict(list)
for f in files: G[nm(f).split(' (mon')[0].split(' (dím')[0].split(' (pent')[0].split(' (decâ')[0] if ('2akq' in f or '4a' in f) else nm(f)].append(f)
G = {k: v for k, v in G.items() if len(v) > 1}
def val(g, f):
    r = one.get(('imp500', g, f))
    if r: return r['ccs'], r['sd_pct'] / math.sqrt(10), 500
    return (ccs(g, f), SE[g, f], 50) if ccs(g, f) else None
body, pts, sig = [], [], []
for name, fs in G.items():
    fs = sorted(fs); ref = fs[0]; P0 = {a[1] for a in Q[ref]}
    for f in fs:
        same = sum(a[1] in P0 for a in Q[f])
        row = [name, short(f), atoms[f], n(q[f]), '(referência)' if f == ref else f'{same} de {atoms[f]}']
        for g in GASES:
            v, v0 = val(g, f), val(g, ref)
            if not v or not v0: row += ['–', '–']; continue
            row.append(f'{n(v[0], 1)}' + ('' if v[2] == 500 else ' *'))
            if f == ref: row.append('–'); continue
            d = 100 * (v[0] / v0[0] - 1); e = math.hypot(v[1], v0[1]); s = abs(d) > 2 * e
            row.append(f'{n(d)}% ± {n(e)}' + (' **sim**' if s else ' não')); sig.append((g, name, f, d, s))
            if '2akq' not in f and '4a' not in f: pts.append((g, short(f), d, e))
        body.append(row)
A('Diferença em relação ao primeiro arquivo do grupo. "Sim" quer dizer que ela passa de 2 erros padrão combinados. '
  'A coluna "Coordenadas iguais" conta os átomos na mesma posição da referência. CCS com imp = 500, exceto onde há *, que indica imp = 50.\n')
A(table('mesma_molecula', ['Molécula', 'Arquivo', 'Átomos', 'Carga', 'Coordenadas iguais', 'CCS He', 'Δ He', 'CCS N2', 'Δ N2'], body))
if pts:
    hp = [g for g in GASES if any(p[0] == g for p in pts)]
    fig, axs = plt.subplots(1, len(hp), figsize=(4.6 * len(hp), 4.6), sharey=True, squeeze=False); labs = list(dict.fromkeys(p[1] for p in pts))[::-1]
    for ax, g in zip(axs[0], hp):
        pp = [p for p in pts if p[0] == g]; ax.axvline(0, color='#aaaaaa', lw=1)
        ax.errorbar([p[2] for p in pp], [labs.index(p[1]) for p in pp], xerr=[2 * p[3] for p in pp], fmt='o', color=BLUE, ecolor='#9dc0ea', ms=7, mec='white')
        ax.set_title(g); ax.set_xlabel('Δ CCS para o 1º arquivo do grupo (%)'); ax.grid(axis='y', visible=False)
    axs[0][0].set_yticks(range(len(labs)), labs); save(fig, 'mesma_molecula'); A('![Diferença de CCS entre arquivos da mesma molécula](figuras/mesma_molecula.png)\n\nBarras: ± 2 erros padrão combinados.\n')
A('Os dímeros e decâmeros não são o mesmo íon que o monômero ou pentâmero; a diferença neles é de tamanho.\n')

A('### 6.2 Teste controlado: um campo alterado por vez\n')
LAB = {'original': 'Original', 'tipo_HETATM': 'ATOM vira HETATM', 'serial': 'Número do átomo', 'residuo': 'Nome do resíduo', 'num_residuo': 'Número do resíduo', 'raio': 'Raio (última coluna)',
 'nome_sufixo': 'Sufixo no nome do átomo', 'ordem_linhas': 'Ordem das linhas', 'translacao_50A': 'Translação de 50 Å', 'rotacao': 'Rotação da molécula', 'coords_x1.02': 'Coordenadas x 1,02',
 'carga_zero': 'Todas as cargas = 0', 'carga_x2': 'Cargas x 2', 'nome_C_vira_N': 'Carbono renomeado para N'}
cv = {(r['gas'], *r['file'].split('__')): r for r in rows if r['phase'] == 'campos'}
if cv:
    bases = sorted({k[2] for k in cv}); cols = [(g, b) for b in bases for g in GASES if (g, 'original', b) in cv]; body = []
    for k, lab in LAB.items():
        row = [lab]
        for g, b in cols:
            r, r0 = cv.get((g, k, b)), cv[g, 'original', b]
            if not r: row.append('–')
            elif r['rc'] != 0 and r['rc'] != '0': row.append('não termina')
            elif k == 'original': row.append(n(r['ccs'], 2) + ' Å²')
            else: d = 100 * (r['ccs'] / r0['ccs'] - 1); row.append('idêntica' if r['ccs'] == r0['ccs'] else (f'{d:+.4f}%' if abs(d) < .01 else f'{d:+.2f}%').replace('.', ','))
        body.append(row)
    A(table('campos', ['Campo alterado'] + [f'{nm(b)}, {g}' for g, b in cols], body))
    A('Erro padrão de Monte Carlo do original: ' + '; '.join(f'{nm(b)} em {g}, {n(cv[g, "original", b]["sd_pct"] / math.sqrt(10))}%' for g, b in cols) + '.\n')
    A('A rotação não muda a molécula: a variação que ela causa vem da amostragem das orientações e deve ser da ordem do erro padrão.\n')
    z0 = [(f'{nm(b)} em {g}', cv[g, 'carga_zero', b]['rc'] not in (0, '0')) for g, b in cols if (g, 'carga_zero', b) in cv]; hang = [x for x, h in z0 if h]
    if hang: A(f'**Defeito encontrado:** com todas as cargas iguais a zero, o HPCCS pode não terminar. Aconteceu em {len(hang)} de {len(z0)} casos ({", ".join(hang)}), interrompido depois de 15 s; os demais terminaram normalmente. A causa provável está na busca do `b2max`: os laços de `src/gsang.cpp` (linhas 612–623 para He e 848–860 para N2) '
      'detectam que o gás passou da molécula, mas só imprimem "trajectory not started" e continuam, sem sair. O código não foi alterado neste trabalho.\n')
else: A('_Pendente: roda depois da varredura em N2._\n')

A('## 7. Limitações\n')
A('- O erro padrão com imp = 50 vai de ' + f'{n(min(SE.values()))}% a {n(max(SE.values()))}%. Para comparar com experimento, use imp = 500 ou mais.')
A('- Todos os arquivos usam a mesma sequência de números aleatórios, então os erros entre arquivos parecidos são correlacionados e o critério de 2 erros padrão é aproximado.')
A('- Execuções de 30 s ou mais foram medidas uma única vez.')
A('- Os elementos sem parâmetros de Lennard-Jones (Cl e Mn) entram só pela carga; isso afeta clozapina N-óxido, triclormetiazida, anlodipino e CDK2–ciclina A.\n')
A('## 8. Arquivos e como repetir\n')
A('- `data/runs.csv`: todas as execuções; `data/logs/`: saída completa do HPCCS\n- `tabelas/`: tabelas deste relatório em CSV; `figuras/`: gráficos\n- `scripts/bench.py` e `scripts/report.py`: benchmark e relatório\n')
A('Para incluir valores experimentais, crie `data/experimental.csv` com as colunas `gas,file,ccs,fonte` e gere o relatório de novo:\n')
A('```bash\nsudo docker run --rm -u $(id -u):$(id -g) -v /home/opc/hpccs:/src:ro -v /home/opc/hpccs/docs/results:/res hpccs:latest python3 /res/scripts/report.py\n```')

s = []
for g in have:
    r = res[g, 32]; s.append(f'- **{g}, de 1 para 32 cores:** o tempo total cai de {n(res[g, 1][0] / 60, 1)} para {n(r[0] / 60, 1)} min, um speedup de {n(r[1], 1)}x (eficiência de {n(100 * r[1] / 32, 0)}%), em {len(full[g])} arquivos.')
if cmpn: s.append(f'- **Número de cores e CCS:** ' + ('o número de cores não altera o resultado em nenhum dos casos comparados.' if not bad else f'há diferença em {len(bad)} casos (seção 4.1).'))
for g in hx: s.append(f'- **Corte de 12 Å em {g}:** muda a CCS em até {n(max(abs(e[1]) for e in ex[g]), 2)}% em relação à soma exata.')
if sig and any(k[0] == 'imp500' for k in one):
    v = [x for x in sig if '2akq' not in x[2] and '4a' not in x[2]]
    s.append(f'- **Mesma molécula, arquivos diferentes:** {sum(x[4] for x in v)} de {len(v)} comparações passam de 2 erros padrão (seção 6.1).')
if cv and hang: s.append(f'- **Defeito encontrado:** com todas as cargas iguais a zero, o HPCCS pode não terminar: ocorreu em {len(hang)} de {len(z0)} casos testados (seção 6.2).')
o[summary] = '\n'.join(s or ['Ainda sem dados suficientes.']) + '\n'
tmp = RES + '/relatorio_benchmark.md.tmp'
open(tmp, 'w').write('\n'.join(o) + '\n'); os.replace(tmp, RES + '/relatorio_benchmark.md')
print('ok')
