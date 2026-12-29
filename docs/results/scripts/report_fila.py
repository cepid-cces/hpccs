#!/usr/bin/env python3
"""Gera relatorio_versao_antiga.md e relatorio_tabelas_lj.md. Aceita dados parciais.
DATA: pasta com v0.csv e tabelas.csv; REL: pasta de saída (padrão: RES)."""
import csv, math, os, re, statistics as st, sys
from collections import defaultdict
RES = os.environ.get('RES', '/res'); DATA = os.environ.get('DATA', RES + '/data')
REL = os.environ.get('REL') or (RES if DATA == RES + '/data' else DATA)
sys.path.insert(0, RES + '/build/pylib'); os.environ.setdefault('MPLCONFIGDIR', '/tmp/mpl')
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, FixedFormatter, NullLocator
for d in ('figuras', 'tabelas'): os.makedirs(f'{REL}/{d}', exist_ok=True)
BLUE, ORANGE, AQUA, INK, MUTE = '#257de0', '#f47230', '#00b894', '#191919', '#666666'
plt.rcParams.update({'font.size': 10, 'axes.edgecolor': '#bbbbbb', 'axes.labelcolor': MUTE, 'text.color': INK, 'xtick.color': MUTE, 'ytick.color': MUTE,
    'axes.spines.top': False, 'axes.spines.right': False, 'axes.grid': True, 'grid.color': '#e4e4e4', 'grid.linewidth': .7, 'axes.axisbelow': True,
    'legend.frameon': False, 'lines.linewidth': 2, 'axes.titlesize': 11, 'axes.titleweight': 'bold', 'axes.titlelocation': 'left', 'figure.dpi': 140})
TH = [1, 2, 4, 8, 16, 32]; GASES = ['He', 'N2']; TOT = 56
gm = lambda v: math.exp(sum(map(math.log, v)) / len(v))
def n(x, d=2): return f'{x:.{d}f}'.replace('.', ',')
def sg(x, d=2): return f'{x:+.{d}f}'.replace('.', ',')
def short(f): return f.replace('.pqr', '')
def dur(s): return n(s, 2) + ' s' if s < 120 else (n(s / 60, 1) + ' min' if s < 7200 else n(s / 3600, 1) + ' h')
def table(name, head, body):
    with open(f'{REL}/tabelas/{name}.csv', 'w') as f: w = csv.writer(f); w.writerow(head); w.writerows(body)
    return '\n'.join(['| ' + ' | '.join(map(str, r)) + ' |' for r in [head, ['---'] * len(head)] + body]) + '\n'
def save(fig, name): fig.savefig(f'{REL}/figuras/{name}.png', bbox_inches='tight', facecolor='white'); plt.close(fig)
def write(name, o):
    p = f'{REL}/{name}.md'; open(p + '.tmp', 'w').write('\n'.join(o) + '\n'); os.replace(p + '.tmp', p)
def rd(p): return list(csv.DictReader(open(p))) if os.path.exists(p) else []

# --- versão atual (benchmark principal)
atoms, T, C, SE, ex = {}, defaultdict(list), {}, {}, {}
for r in rd(RES + '/data/runs.csv'):
    if r['rc'] != '0': continue
    k = r['gas'], r['file']
    if r['phase'] == 'scaling':
        atoms[r['file']] = int(r['atoms']); T[k + (int(r['threads']),)].append(float(r['wall_s']))
        C[k] = float(r['ccs']); SE[k] = float(r['ccs']) * float(r['sd_pct']) / 100 / math.sqrt(10)
    elif r['phase'] == 'exato': ex[k] = float(r['ccs']), float(r['wall_s'])
T = {k: st.median(v) for k, v in T.items()}
files = sorted(atoms, key=lambda f: (atoms[f], f))
CLS = [('até 100 átomos', lambda a: a <= 100, BLUE), ('101 a 5.100 átomos', lambda a: 100 < a <= 5100, ORANGE), ('mais de 5.100 átomos', lambda a: a > 5100, AQUA)]

# ================= relatório 1: versão antiga =================
def rel_v0():
    R = rd(DATA + '/v0.csv'); t, c, se, lost, orig, ctl = defaultdict(list), {}, {}, {}, [], {}
    for r in R:
        k = r['gas'], r['file']
        if r['phase'] == 'original': orig.append(r)
        elif r['rc'] != '0': continue
        elif r['phase'] == 'controle': ctl[k] = float(r['wall_s'])
        elif r['phase'] == 'v0':
            t[k].append(float(r['wall_s'])); c[k] = float(r['ccs']); se[k] = c[k] * float(r['sd_pct']) / 100 / math.sqrt(10); lost[k] = int(r['lost'] or 0)
    t = {k: st.median(v) for k, v in t.items()}
    if not t: return
    bad = [r for r in R if r['phase'] == 'v0' and r['rc'] != '0']
    full = {g: [f for f in files if (g, f) in t and all((g, f, x) in T for x in TH)] for g in GASES}
    have = [g for g in GASES if full[g]]; o = []; A = o.append; s = []
    A('# HPCCS: versão antiga com 1 core contra a versão atual com 1 a 32 cores\n')
    if min(len(full[g]) for g in GASES) < TOT: A('> **Resultado parcial.** Moléculas comparadas: ' + ', '.join(f'{g} {len(full[g])}/{TOT}' for g in GASES) + '. As maiores proteínas em N2 são as últimas a terminar.\n')
    A('## 1. Resumo\n'); at = len(o); A('')
    A('## 2. O que foi feito\n')
    A('As 56 moléculas do [benchmark da versão atual](relatorio_benchmark.md) foram calculadas em He e N2 com a **versão antiga** (`/home/opc/hpccs-v0/hpccs`, commit `cbfaa56`) usando 1 core. '
      'Os tempos da versão atual são os já medidos com 1, 2, 4, 8, 16 e 32 cores; nada dela foi refeito.\n')
    A(table('v0_configuracao', ['', 'Versão antiga', 'Versão atual'], [
        ['Cores', '1', '1 a 32'], ['Build', '`-O3 -march=native -mfma -ffast-math -flto`', '`-O3 -march=native -mfma -ffast-math`'], ['Compilador', 'GCC 16.0.1 (mesma imagem)', 'GCC 16.0.1'],
        ['`config.in`', '`1 10 20 50 1000 298.0 <gás>`', 'o mesmo, mais modelo N2 = 0 e corte'], ['Soma do potencial', 'exata (não existe corte)', 'exata até 100 átomos; corte de 12 Å acima'],
        ['Tabelas LJ', 'as da própria versão antiga', '`config/`']]))
    tun = defaultdict(list)
    for l in open(RES + '/tuning/variantes_v0.txt'):
        p = l.split()
        if len(p) == 5: tun[p[0], p[1][4:], p[2]].append(float(p[4][:-1]))
    cs = sorted({k[1:] for k in tun})
    A('**Por que essa build:** medi quatro variantes da versão antiga com 1 core (menor tempo em s; "–" = não medido). O LTO empata em He e reduz o tempo do N2 pela metade, então foi usado em tudo. '
      'Os makefiles originais não usam LTO: quem compilar com eles verá, em N2, um tempo maior que o deste relatório.\n')
    A(table('v0_variantes_build', ['Build'] + [f'{ {"1": "He", "2": "N2"}[g]} {f}' for g, f in cs], [[lab] + [n(min(tun[b, g, f])) if (b, g, f) in tun else '–' for g, f in cs] for b, lab in
        (('padrao', '`-O3` (makefile original)'), ('o2', '`-O2`'), ('lto', '`-O3 -flto` (usado)'), ('v512', '`-O3`, vetores de 512 bits'))]))
    A('**Arquivos adaptados:** ' + ', '.join(f'`{short(f)}`' for f in sorted({r['file'] for r in orig})) + ' têm a coluna de cadeia (11 campos), que o leitor antigo não entende. Com os originais, ele '
      + ('termina com código 0 e CCS = 0, sem mensagem de erro clara' if orig and all(r['rc'] == '98' for r in orig) else 'não dá um resultado válido')
      + '. Para comparar, a versão antiga recebeu cópias com os mesmos átomos, coordenadas e cargas, sem a cadeia, com `HETATM` trocado por `ATOM` e o nome do átomo trocado pelo elemento (`data/v0_pqr/`).\n')
    A('**Medição:** moléculas de até 100 átomos rodaram uma por vez. As proteínas rodaram até 28 ao mesmo tempo, cada uma presa a um core físico só dela, porque em sequência levariam vários dias a mais. '
      'Execuções com menos de 30 s em moléculas pequenas foram feitas 3 vezes e vale a mediana; as demais, uma vez.\n')
    if ctl:
        q = [t[k] / v - 1 for k, v in ctl.items() if k in t]
        if q: A(f'Para medir a interferência, {len(q)} cálculos de proteína foram repetidos com a máquina livre: o tempo em paralelo foi de {sg(100 * min(q), 1)}% a {sg(100 * max(q), 1)}% em relação ao isolado (média {sg(100 * st.mean(q), 1)}%). O speedup das proteínas carrega essa margem.\n')
    A('## 3. Speedup\n'); A('Speedup = tempo da versão antiga com 1 core ÷ tempo da versão atual com N cores. "Só paralelismo" é o speedup da versão atual sobre ela mesma com 1 core; a diferença entre os dois é o ganho do código novo.\n')
    body = []
    for g in have:
        tv = sum(t[g, f] for f in full[g]); t1 = sum(T[g, f, 1] for f in full[g])
        body.append([g, 'antiga, 1', dur(tv), '1,00x', '1,00x', '–', '–'])
        for x in TH:
            tn = sum(T[g, f, x] for f in full[g]); q = [t[g, f] / T[g, f, x] for f in full[g]]
            body.append([g, f'atual, {x}', dur(tn), n(tv / tn) + 'x', n(gm(q)) + 'x', f'{n(min(q))}x a {n(max(q))}x', n(t1 / tn) + 'x'])
        t32 = sum(T[g, f, 32] for f in full[g])
        s.append(f'- **{g}:** a versão antiga com 1 core leva {dur(tv)} para {len(full[g])} moléculas; a atual leva {dur(t1)} com 1 core ({n(tv / t1, 1)}x mais rápida) e {dur(t32)} com 32 cores ({n(tv / t32, 1)}x).')
    A(table('v0_speedup_total', ['Gás', 'Versão e cores', 'Tempo total', 'Speedup do total', 'Média por arquivo (geom.)', 'Faixa', 'Só paralelismo'], body))
    A('O total é dominado pelas proteínas grandes; a média geométrica dá o mesmo peso a cada arquivo.\n')
    A('### Por tamanho (média geométrica)\n')
    A(table('v0_speedup_classe', ['Gás', 'Tamanho', 'Arquivos'] + [f'{x} c' for x in TH], [[g, lab, len(fs)] + [n(gm([t[g, f] / T[g, f, x] for f in fs]), 1) + 'x' for x in TH]
        for g in have for lab, sel, _ in CLS for fs in [[f for f in full[g] if sel(atoms[f])]] if fs]))
    fig, axs = plt.subplots(1, len(have), figsize=(5 * len(have), 4.2), sharey=True, squeeze=False)
    for ax, g in zip(axs[0], have):
        for lab, sel, col in CLS:
            fs = [f for f in full[g] if sel(atoms[f])]
            if fs: ax.plot(TH, [gm([t[g, f] / T[g, f, x] for f in fs]) for x in TH], color=col, marker='o', ms=6, mec='white', label=lab)
        ax.set_xscale('log', base=2); ax.set_yscale('log', base=2); ax.xaxis.set_major_locator(FixedLocator(TH)); ax.xaxis.set_major_formatter(FixedFormatter(list(map(str, TH))))
        ax.yaxis.set_major_formatter(lambda v, _: f'{v:g}x'); ax.set_xlabel('Cores da versão atual'); ax.set_title(g)
    axs[0][0].set_ylabel('Speedup sobre a versão antiga (1 core)'); h, l = max((a.get_legend_handles_labels() for a in axs[0]), key=lambda z: len(z[1]))
    fig.legend(h, l, loc='upper center', bbox_to_anchor=(.5, 0), ncol=3); save(fig, 'v0_speedup'); A('![Speedup sobre a versão antiga](figuras/v0_speedup.png)\n')
    A('### Por arquivo\n')
    for g in have:
        A(f'<details><summary>{g}: tempo da versão antiga (s) e speedup da atual</summary>\n')
        A(table(f'v0_speedup_{g}', ['Arquivo', 'Átomos', 'Antiga 1 c (s)', 'Atual 1 c (s)', 'Atual 32 c (s)'] + [f'Speedup {x} c' for x in TH],
            [[short(f), atoms[f], n(t[g, f]), n(T[g, f, 1]), n(T[g, f, 32])] + [n(t[g, f] / T[g, f, x]) + 'x' for x in TH] for f in full[g]])); A('</details>\n')
    A('## 4. CCS\n')
    A('As duas versões sorteiam trajetórias diferentes (o gerador de números aleatórios mudou), então a CCS nunca é idêntica. A diferença é comparada com o erro padrão combinado das duas; "sim" marca as que passam de 2 erros. '
      'Mesmo sem nenhuma mudança real, cerca de 5% das comparações passariam desse limite.\n')
    body, D = [], defaultdict(list)
    for g in GASES:
        for f in files:
            k = g, f
            if k not in c or k not in C: continue
            d = 100 * (C[k] / c[k] - 1); e = 100 * math.hypot(se[k], SE[k]) / c[k]; D[g].append((f, d, e))
            body.append([g, short(f), atoms[f], f'{n(c[k], 1)} ± {n(se[k], 1)}', f'{n(C[k], 1)} ± {n(SE[k], 1)}', sg(d) + '%', n(e) + '%', '**sim**' if abs(d) > 2 * e else 'não'])
    rs = []
    for g in GASES:
        if not D[g]: continue
        ds = [d for _, d, _ in D[g]]; z = sum(abs(d) > 2 * e for _, d, e in D[g]); q = max(D[g], key=lambda v: abs(v[1]))
        rs.append([g, len(ds), sg(st.mean(ds)) + '%', n(st.mean(map(abs, ds))) + '%', f'{sg(q[1])}% ({short(q[0])})', f'{z} de {len(ds)}'])
        s.append(f'- **CCS em {g}:** a atual difere da antiga em {sg(st.mean(ds))}% na média; {z} de {len(ds)} moléculas passam de 2 erros padrão.')
    A(table('v0_ccs_resumo', ['Gás', 'Arquivos', 'Diferença média (atual − antiga)', 'Média em módulo', 'Maior diferença', 'Acima de 2 erros'], rs))
    hd = [g for g in GASES if D[g]]; fig, axs = plt.subplots(1, len(hd), figsize=(5 * len(hd), 4), sharey=True, squeeze=False)
    for ax, g in zip(axs[0], hd):
        ax.axhline(0, color='#aaaaaa', lw=1); ax.errorbar([atoms[v[0]] for v in D[g]], [v[1] for v in D[g]], yerr=[2 * v[2] for v in D[g]], fmt='o', color=BLUE, ecolor='#b9cfe8', elinewidth=1.2, ms=6, mec='white')
        ax.set_xscale('log'); ax.set_xlabel('Átomos'); ax.set_title(g)
    axs[0][0].set_ylabel('CCS atual − antiga (%)\nbarra: ± 2 erros padrão'); save(fig, 'v0_ccs'); A('![Diferença de CCS entre as versões](figuras/v0_ccs.png)\n')
    A('<details><summary>CCS por arquivo (Å²)</summary>\n'); A(table('v0_ccs', ['Gás', 'Arquivo', 'Átomos', 'Antiga', 'Atual', 'Diferença', 'Erro combinado', 'Acima de 2 erros'], body)); A('</details>\n')
    A('### O que mudou no código e pode alterar a CCS\n')
    A('- **Trajetórias que não conservam energia** entravam na média; agora são repetidas com passo menor ou excluídas. Na versão antiga, a contagem de "perdidas" soma também as da busca do `b2max`.\n'
      '- **Fósforo em He** tinha ε = σ = 0 na tabela antiga e agora usa os valores do Si. Só afeta arquivos com P (HPr fosforilada, CDK2–ciclina A, STAT1–DNA e glicogênio fosforilase).\n'
      '- **Manganês** (`21_1jst`) não tem parâmetro LJ em nenhuma das duas.\n- **N2 com constantes do He:** a versão antiga define a massa e a polarizabilidade do gás antes de ler qual é o gás, então o N2 usa os valores do He. '
      'O efeito medido antes na CCS foi pequeno (0,27% na ubiquitina), mas **a mobilidade em N2 sai cerca de 2,6 vezes maior que a correta** e não deve ser usada.\n'
      '- **Corte de 12 Å:** só na versão atual e acima de 100 átomos; o efeito isolado está na seção 4.4 do [relatório principal](relatorio_benchmark.md).\n')
    A('Detalhes de cada correção: [relatorio_correcoes.md](../relatorio_correcoes.md).\n')
    e2 = [(g, f) for g in GASES for f in full[g] if (g, f) in ex]
    if e2:
        A('### Mesma soma exata nas duas versões\n'); A('Comparação sem a vantagem do corte: antiga com 1 core contra atual com soma exata e 32 cores, nas proteínas.\n')
        A(table('v0_exato', ['Gás', 'Arquivos', 'Speedup do total', 'Média por arquivo (geom.)'], [[g, len(fs), n(sum(t[g, f] for f in fs) / sum(ex[g, f][1] for f in fs), 1) + 'x', n(gm([t[g, f] / ex[g, f][1] for f in fs]), 1) + 'x'] for g in GASES for fs in [[f for a, f in e2 if a == g]] if fs]))
    A('## 5. Limitações\n'); A('- Não há comparação com valores experimentais: o relatório mostra se as versões concordam entre si, não qual delas acerta.\n- `imp = 50` dá erro padrão de 1% a 3%; diferenças menores que isso não são detectáveis aqui.\n- Tempos longos foram medidos uma única vez.\n')
    if bad: A('- **Execuções da versão antiga sem resultado:** ' + ', '.join(f'{r["gas"]} {short(r["file"])} (código {r["rc"]})' for r in bad) + '\n')
    A('## 6. Arquivos\n'); A('- `data/v0.csv` e `data/logs_v0/`: execuções e saídas da versão antiga\n- `scripts/bench_fila.py`, `scripts/report_fila.py` e `tuning/build_v0.sh`: execução, relatório e build')
    o[at] = '\n'.join(s) + '\n'; write('relatorio_versao_antiga', o)

# ================= relatório 2: tabelas LJ =================
TAB = ['IUPAC', 'UFF', 'UFFnativo', 'DREIDING', 'OpenKIM']; COL = dict(zip(TAB, ('#7a7a7a', BLUE, AQUA, ORANGE, '#a04bd0')))
def lj(p):
    d = {}
    for l in rd_lines(p):
        q = l.split()
        if len(q) >= 4: d[q[0]] = (float(q[1]), float(q[2]) / 1.380649e-23, float(q[3]) * 1e10, q[4] if len(q) > 4 else '')
    return d
def rd_lines(p): return open(p).read().splitlines() if os.path.exists(p) else []
def rel_tab():
    R = [r for r in rd(DATA + '/tabelas.csv') if r['phase'] == 'tabelas']; t, c, fail = defaultdict(list), {}, {}
    for r in R:
        k = r['variant'], r['gas'], r['file']
        if r['rc'] != '0': fail[k] = r; continue
        t[k].append(float(r['wall_s'])); c[k] = float(r['ccs'])
    if not c: return
    t = {k: st.median(v) for k, v in t.items()}; o = []; A = o.append; s = []
    A('# HPCCS: efeito das novas tabelas de massa e Lennard-Jones na CCS e no tempo\n')
    cnt = {(x, g): sum(k[0] == x and k[1] == g for k in list(c) + list(fail)) for x in TAB for g in GASES}
    if min(cnt.values()) < TOT: A('> **Resultado parcial.** Moléculas processadas: ' + '; '.join(f'{x} He {cnt[x, "He"]}, N2 {cnt[x, "N2"]}' for x in TAB) + f' (de {TOT} cada).\n')
    A('## 1. Resumo\n'); at = len(o); A('')
    A('## 2. O que foi feito\n')
    A('A versão atual do HPCCS rodou as 56 moléculas com 32 cores, em He e N2, trocando **só** a tabela de parâmetros: cada CSV de `config/extras` foi usado no lugar de `AtomsMLJHe.csv` ou `AtomsMLJN2.csv`. '
      'Programa, `config.in`, corte e arquivos PQR são os mesmos do [benchmark principal](relatorio_benchmark.md), cujos resultados com 32 cores são a referência ("atual"). A pasta `config/` não foi alterada.\n')
    A('Como o gerador de números aleatórios repete a mesma sequência, a comparação é pareada: boa parte do ruído de Monte Carlo se cancela, e diferenças menores que o erro padrão (1% a 3%) ainda têm significado.\n')
    A('## 3. Para que servem os novos valores\n')
    A('Cada linha da tabela dá, para um elemento, a massa e dois números da interação de Lennard-Jones entre o átomo do íon e o gás:\n\n- **ε (profundidade):** a força da atração. Maior ε desvia mais o gás e tende a aumentar a CCS.\n'
      '- **σ (distância):** o tamanho aparente do átomo para o gás. Maior σ aumenta a CCS.\n- **massa:** define o centro de massa e a massa reduzida. Quase não afeta a CCS.\n')
    A('As tabelas atuais só têm ε e σ para cerca de 10 elementos. Nos demais o átomo entra só pela carga: aqui isso atinge o **Cl** (clozapina N-óxido, triclormetiazida e anlodipino) e o **Mn** (CDK2–ciclina A). As novas tabelas servem para cobrir esses elementos e para testar quanto a CCS depende da escolha dos parâmetros.\n')
    A(table('lj_origem', ['Tabela', 'De onde vêm ε e σ', 'Para que serve'], [
        ['**atual**', 'MOBCAL (He); `mobcal_N2.f` (N2)', 'Padrão; no He, valores ajustados a CCS medidas'],
        ['**IUPAC**', 'Iguais aos atuais; só as massas mudam (IUPAC 2024)', 'Isola o efeito de atualizar as massas'],
        ['**UFF**', 'Campo de força UFF (Rappé 1992) combinado com He (Hirschfelder 1954) ou N2 (TraPPE 2001), regra de Lorentz–Berthelot', 'Cobre 103 elementos, inclusive metais e halogênios'],
        ['**UFFnativo**', 'UFF também para o gás, com a regra do próprio UFF (média geométrica)', 'Testa a influência da regra de combinação e do gás; em N2 reproduz os valores atuais de Na, Si, P, S e Fe'],
        ['**DREIDING**', 'Campo de força DREIDING (Mayo 1990), mesma combinação do UFF', 'Alternativa para moléculas orgânicas; 25 elementos, sem Mn'],
        ['**OpenKIM**', 'Modelo universal de Elliott e Akerson (2015)', 'Só para comparação: descreve ligação química, não o contato íon–gás. **Não usar em produção**']]))
    A('A última coluna de cada linha dos CSVs registra a origem e é ignorada pelo programa. Exemplo: `IUPAC2024|UFF_Rappe1992:C_3+He_HCB1954+LB` quer dizer massa da IUPAC 2024, carbono do UFF (tipo C_3), combinado com o He de Hirschfelder, Curtiss e Bird (1954) pela regra de Lorentz–Berthelot (`LB`). '
      '`sem_dados_em_<fonte>` marca elementos que a fonte não cobre (ε = σ = 0). A tabela IUPAC não tem essa coluna. A derivação completa está em [relatorio_potenciais_LJ.md](../relatorio_potenciais_LJ.md).\n')
    A('ε/k em K e σ em Å dos elementos presentes nas moléculas testadas:\n')
    for g in GASES:
        L = {'atual': lj(f'/src/config/AtomsMLJ{g}.csv'), **{x: lj(f'{DATA}/tabelas_usadas/AtomsMLJ{g}_{x}.csv') for x in TAB}}; L = {k: v for k, v in L.items() if v}
        A(f'**{g}**\n'); A(table(f'lj_parametros_{g}', ['Elemento'] + list(L), [[e] + [f'{n(v[e][1], 1)} / {n(v[e][2])}' if e in v and v[e][1] else '–' for v in L.values()] for e in ('H', 'C', 'N', 'O', 'S', 'P', 'Cl', 'Mn')]))
    def dl(x, g): return [(f, 100 * (c[x, g, f] / C[g, f] - 1)) for f in files if (x, g, f) in c and (g, f) in C]
    A('## 4. Efeito na CCS\n'); body = []
    for g in GASES:
        for x in TAB:
            d = dl(x, g)
            if not d: continue
            v = [q for _, q in d]; cl = [[q for f, q in d if sel(atoms[f])] for _, sel, _ in CLS]
            body.append([g, x, len(d), sg(st.mean(v)) + '%'] + [sg(st.mean(q)) + '%' if q else '–' for q in cl] + [f'{sg(min(v))}% a {sg(max(v))}%'])
            s.append((g, x, st.mean(v), min(v), max(v)))
    A('Diferença da CCS em relação à tabela atual (média das moléculas):\n'); A(table('lj_ccs_resumo', ['Gás', 'Tabela', 'Moléculas', 'Média'] + [l for l, _, _ in CLS] + ['Faixa'], body))
    fig, axs = plt.subplots(1, 2, figsize=(10.5, 4.3), squeeze=False)
    for ax, g in zip(axs[0], GASES):
        ax.axhline(0, color='#aaaaaa', lw=1)
        for x in TAB[:4]:
            d = dl(x, g)
            if d: ax.scatter([atoms[f] for f, _ in d], [q for _, q in d], s=30, color=COL[x], edgecolor='white', lw=.7, label=x)
        ax.set_xscale('log'); ax.set_xlabel('Átomos'); ax.set_title(g)
    axs[0][0].set_ylabel('Mudança na CCS (%)'); h, l = max((a.get_legend_handles_labels() for a in axs[0]), key=lambda z: len(z[1])); fig.legend(h, l, loc='upper center', bbox_to_anchor=(.5, 0), ncol=4)
    save(fig, 'lj_ccs'); A('![Mudança na CCS por tabela](figuras/lj_ccs.png)\n\nO OpenKIM fica fora do gráfico porque sua escala esconderia as outras.\n')
    A('### Moléculas com Cl e Mn\n'); A('Nestas, UFF, UFFnativo, DREIDING (só Cl) e OpenKIM também passam a dar interação LJ a um átomo que antes só tinha carga.\n')
    sp = [f for f in files if re.search('Clozapine|Trichlor|Amlodipine|1jst', f)]
    A(table('lj_cl_mn', ['Arquivo', 'Gás'] + TAB, [[short(f), g] + [sg(100 * (c[x, g, f] / C[g, f] - 1)) + '%' if (x, g, f) in c and (g, f) in C else '–' for x in TAB] for f in sp for g in GASES]))
    for g in GASES:
        fs = [f for f in files if any((x, g, f) in c for x in TAB)]
        if not fs: continue
        A(f'<details><summary>{g}: CCS por molécula (Å²) e diferença para a atual</summary>\n')
        A(table(f'lj_ccs_{g}', ['Arquivo', 'Átomos', 'Atual'] + TAB, [[short(f), atoms[f], f'{n(C[g, f], 1)} ± {n(SE[g, f], 1)}' if (g, f) in C else '–'] + [f'{n(c[x, g, f], 1)} ({sg(100 * (c[x, g, f] / C[g, f] - 1), 1)}%)' if (x, g, f) in c and (g, f) in C else ('não terminou' if (x, g, f) in fail else '–') for x in TAB] for f in fs])); A('</details>\n')
    A('## 5. Efeito no tempo\n'); A('Tempo com 32 cores. A comparação usa só as moléculas que terminaram com as duas tabelas. O custo por átomo é o mesmo; o tempo muda porque ε e σ alteram a forma das trajetórias, o número de passos e o alcance da busca do parâmetro de impacto.\n'); body = []
    for g in GASES:
        for x in TAB:
            fs = [f for f in files if (x, g, f) in t and (g, f, 32) in T]
            if not fs: continue
            a, b = sum(T[g, f, 32] for f in fs), sum(t[x, g, f] for f in fs); q = [t[x, g, f] / T[g, f, 32] for f in fs]
            body.append([g, x, len(fs), dur(a), dur(b), sg(100 * (b / a - 1), 1) + '%', f'{n(min(q))}x a {n(max(q))}x'])
    A(table('lj_tempo_resumo', ['Gás', 'Tabela', 'Moléculas', 'Tempo com a atual', 'Tempo com a nova', 'Mudança no total', 'Faixa por molécula'], body))
    for g in GASES:
        fs = [f for f in files if any((x, g, f) in t for x in TAB)]
        if not fs: continue
        A(f'<details><summary>{g}: tempo por molécula (s, 32 cores)</summary>\n'); A(table(f'lj_tempos_{g}', ['Arquivo', 'Átomos', 'Atual'] + TAB, [[short(f), atoms[f], n(T[g, f, 32]) if (g, f, 32) in T else '–'] + [n(t[x, g, f]) if (x, g, f) in t else ('não terminou' if (x, g, f) in fail else '–') for x in TAB] for f in fs])); A('</details>\n')
    A('### Execuções sem resultado\n')
    A('Nenhuma até agora.\n' if not fail else 'Limite por cálculo: 30 min ou 20 vezes o tempo com a tabela atual, o que for maior. O programa também para sozinho quando muitas trajetórias não conservam energia.\n\n' + table('lj_falhas', ['Tabela', 'Gás', 'Arquivo', 'Motivo', 'Tempo'], [[k[0], k[1], short(k[2]), 'passou do limite de tempo' if r['rc'] == '124' else f'erro do programa (código {r["rc"]})', dur(float(r['wall_s']))] for k, r in fail.items()]))
    A('## 6. Como usar estes resultados\n')
    A('- **As novas tabelas mostram sensibilidade, não acerto.** Não há CCS experimentais neste trabalho, então uma CCS diferente não é melhor nem pior por si só.\n'
      '- **As tabelas atuais continuam sendo o padrão indicado.** No He, elas foram calibradas contra medidas; UFF e DREIDING são campos de força genéricos e precisariam de recalibração para uso quantitativo.\n'
      '- **UFF ou DREIDING ajudam quando o íon tem um elemento sem parâmetros,** como Cl, Br, I ou metais. Nesse caso, vale completar só o elemento que falta na tabela atual, em vez de trocar tudo, e validar.\n'
      '- **OpenKIM não deve ser usado para CCS.**\n')
    A('Para usar uma tabela, copie o CSV por cima de `config/AtomsMLJHe.csv` ou `config/AtomsMLJN2.csv`, guardando o original.\n')
    A('## 7. Arquivos\n'); A('- `data/tabelas.csv` e `data/logs_tabelas/`: execuções e saídas\n- `data/tabelas_usadas/`: cópia exata dos CSVs usados, com MD5\n- `scripts/bench_fila.py` e `scripts/report_fila.py`: execução e relatório')
    o[at] = '\n'.join([f'- **{x}, {g}:** CCS {sg(m, 1)}% na média ({sg(a, 1)}% a {sg(b, 1)}%).' for g, x, m, a, b in s] + ([f'- **Sem resultado:** {len(fail)} execuções (seção 5).'] if fail else [])) + '\n'
    write('relatorio_tabelas_lj', o)
rel_v0(); rel_tab(); print('ok')
