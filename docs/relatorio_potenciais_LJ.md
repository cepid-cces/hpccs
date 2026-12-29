# Relatório: verificação dos parâmetros Lennard-Jones e novas tabelas (He e N₂)

Data: 2026-12-23 · Branch: `robustness`

Este relatório documenta a verificação dos parâmetros de massa e Lennard-Jones (LJ) de
`config/AtomsMLJHe.csv` e `config/AtomsMLJN2.csv`. Também documenta as novas tabelas
geradas com massas da IUPAC e parâmetros LJ tirados de OpenKIM, UFF e DREIDING, com TraPPE
para o gás N₂ e a literatura clássica para o He. O mapeamento linha a linha de todas as
mudanças está em [`mapa_alteracoes_LJ.csv`](mapa_alteracoes_LJ.csv).

---

## 1. Conclusões

1. **Nenhuma das bases consultadas tem os parâmetros que o HPCCS usa.** O HPCCS usa
   parâmetros **de par íon–gás** (átomo do íon com He, ou átomo do íon com cada sítio N do
   N₂). OpenKIM, UFF, DREIDING e TraPPE publicam parâmetros **de um elemento só**
   (átomo–átomo do mesmo tipo). A comparação só é possível depois de aplicar uma regra de
   combinação. Aqui foi usada a de Lorentz–Berthelot (LB).
2. **Tabela de He (original):** os valores são os do MOBCAL (Mesleh *et al.*, 1996). Eles
   foram **ajustados a CCS experimentais**, e não vêm de um campo de força genérico. Por
   exemplo, para H–He: ε = 0.65 meV (7.54 K) e σ = 2.38 Å. Esses valores diferem bastante
   dos que UFF e DREIDING dão depois da combinação (ε de 1.2 a 2× maior para H, C, N e O). Isso **não indica
   erro**: o MOBCAL usou um valor único de ε e σ para C, N e O e calibrou contra
   experimentos.
3. **Tabela de N₂ (original):** os valores de **Na, Si, P, S e Fe** são reproduzidos quase
   exatamente (ε a 0.3 %, σ a 0.1 %) pelo **UFF com o próprio N do UFF como sítio do gás,
   usando a regra nativa do UFF**, que é média geométrica de ε e de x. Ou seja, esses cinco
   vêm do UFF. **H, C, N, O e F** diferem desse cálculo (H: σ de 1.90 contra 2.90 Å; C, O, F:
   σ cerca de 0.1 Å menor; N: ε 10 % maior e σ 0.3 Å maior). H, C, N, O e F são valores
   ajustados que estão no `mobcal_N2.f` (§2a).
4. **OpenKIM não serve para este uso.** O único modelo LJ do OpenKIM que cobre todos os
   elementos (`LJ_ElliottAkerson_2015_Universal`) define σ a partir do **raio covalente** e
   ε igual à **energia de dissociação da ligação** (H–H: 4.48 eV). Ele descreve ligação
   química, não interação de van der Waals íon–gás. Combinado com He, ele dá poços de 400 a
   1100 K (cerca de 100× o valor físico) e superestima a CCS em 23 a 80 % no He e em mais de 100 % no N₂. Os arquivos
   `*_OpenKIM.csv` foram gerados só para o mapeamento e **não devem ser usados em
   produção**.
5. **NIST SRSW e TraPPE:** o NIST Standard Reference Simulation Website (SRD 173) **não
   publica parâmetros por elemento**. Ele publica resultados de referência (por exemplo, a
   coexistência líquido–vapor do *TraPPE nitrogen*) para validar códigos. O TraPPE só tem
   parâmetros por átomo para moléculas pequenas como o N₂. Para orgânicos ele usa
   *united-atom* (CH₃, CH₂ etc., com H implícito), o que não serve para arquivos PQR com H
   explícito. Por isso, o TraPPE (validado pelo NIST SRSW) foi usado **só para o lado do gás
   N₂**.
6. **Recomendação:** manter `AtomsMLJHe.csv` e `AtomsMLJN2.csv` como padrão. As versões
   `*_UFF.csv` e `*_DREIDING.csv` servem como alternativas para estudo de sensibilidade, ou
   para íons com elementos que hoje têm ε = σ = 0 (Cl, Br, I, metais...; o P no He já foi corrigido, ver §2a). Qualquer
   uso quantitativo exige **recalibrar contra CCS experimentais**, porque essas tabelas
   aumentam a CCS em 5 a 9 % no He e em 10 a 15 % no N₂ (seção 7).

---

## 2. Como o HPCCS usa os parâmetros

- `src/fhandler.cpp` lê a tabela `config/AtomsMLJHe.csv` (gás 1) ou `config/AtomsMLJN2.csv`
  (gás 2). Cada linha tem `elemento massa ε[J] σ[m]`, e tokens extras na linha são
  ignorados. As novas tabelas usam isso para guardar a **fonte de cada valor numa 5ª
  coluna**. Elas são compatíveis com o leitor atual, o que foi testado com o binário
  compilado.
- O potencial é `4ε[(σ/r)¹² − (σ/r)⁶]` somado ao termo íon–dipolo induzido. Para N₂, há dois
  sítios LJ (N) a ±0.5488 Å, cargas parciais e polarizabilidade anisotrópica
  (`src/potentialN2.cpp`). Portanto, para N₂, ε e σ são do par **átomo do íon – átomo N do
  N₂**.
- A polarizabilidade do gás **não está na tabela**: α(He) = 0.204956 Å³ e α(N₂) = 1.641 Å³
  estão em `src/hpccs.cpp`. Ela não foi alterada.

---

## 2a. Origem dos valores originais no código do MOBCAL

Os valores de `AtomsMLJHe.csv` e `AtomsMLJN2.csv` vêm do código Fortran do MOBCAL. Foram
conferidos em `mobcal.f` (versão 06/15/00 do grupo Jarrold) e em `mobcal_N2.f`, na
sub-rotina `fcoord`, onde os parâmetros são escolhidos pela massa inteira do átomo
(`imass`).

### He (`mobcal.f`): valores fixos em meV e Å

```fortran
eolj(iatom) = 0.65d-03*xe          ! ε em eV × carga elementar → J
rolj(iatom) = 2.38d0*1.0d-10       ! σ em Å → m
```

| Elem. | ε (meV) | σ (Å) | Comentário no código |
|---|---|---|---|
| H | 0.65 | 2.38 | "average value of eo from ab initio calculations and ro from fitting mobilities of C6H6 and others" |
| C | 1.34 | 3.043 | "from fitting C60 mobility" |
| N, O | 1.34 | 3.043 | "same as carbon" |
| Na | 0.0278 | 3.97/1.12246 = 3.5369 | Na⁺ ajustado ao potencial de Viehland (*Chem. Phys.* 85, 291, 1984); raio da mobilidade do Na⁺ em He a 300 K |
| Si | 1.35 | 3.5 | "from fitting mobilities of small silicon clusters" |
| S, Fe | 1.35 | 3.5 | "same as silicon" |
| F | – | – | **não existe no `mobcal.f`** |
| P | – | – | **não existe** em nenhuma versão para He; nas versões modificadas o bloco `c phosphorous` está vazio |

O **F** do HPCCS (1.07 meV / 2.43 Å) é o valor arredondado de `1.0720 meV / 2.4344 Å`, que
aparece na versão modificada `mobcal_He_mobil2.f` (P. C. T. de Souza, IQ-Unicamp, 2015).
Nessa versão, H, C, N e O também foram trocados por outros valores (H 0.6175 meV / 2.2610 Å;
C 1.3266 / 3.0126; N 1.4740 / 3.3473; O 1.0720 / 2.4344), mas o HPCCS **não** usa esses: usa
os originais de Mesleh *et al.* (1996). A origem dos valores da versão de 2015 não está
indicada no código.

**Alteração em 2026-12-23 (correção parcial do item 1.11/2.6.1 do [relatório de análise](relatorio_analise_hpccs.md); verificação na seção 8 do [relatório de correções](relatorio_correcoes.md)):** como nenhum MOBCAL para He tem P, o P foi adicionado a
`AtomsMLJHe.csv` e `AtomsMLJHe_IUPAC.csv` com **os valores do Si** (1.35 meV = 2.1629×10⁻²² J;
σ = 3.5 Å). É a mesma convenção que o MOBCAL usa para S e Fe ("same as silicon"). Antes o P
tinha ε = σ = 0, ou seja, não tinha interação LJ. O P do `AtomsMLJN2.csv` **não foi
alterado**, porque já tem valor próprio no `mobcal_N2.f`. As tabelas de campo de força
(`*_UFF`, `*_DREIDING` etc.) não mudaram, e o `mapa_alteracoes_LJ.csv` continua usando como
"original" o valor anterior (0).

### N₂ (`mobcal_N2.f`): regra de combinação do UFF, calculada no código

```fortran
eogas = 0.06900d0                  ! D do N do UFF (kcal/mol)
rogas = 3.6600d0                   ! x do N do UFF (Å)
conve = (4.2d0*0.01036427d0)       ! kcal/mol → eV (o comentário diz "meV", mas é eV)
convr = 0.890898718d0              ! 2^(-1/6): distância do mínimo → σ
eolj(iatom) = dsqrt(eogas*D_i)*conve*xe
rolj(iatom) = dsqrt(rogas*x_i)*convr*1.0d-10
```

Ou seja, ε = sqrt(D_N·D_i) e σ = sqrt(x_N·x_i)·2^(−1/6), com D_i e x_i por elemento:

| Elem. | D_i (kcal/mol) | x_i (Å) | Igual ao UFF? |
|---|---|---|---|
| H | 0.0189 | 1.2409 | não (UFF: 0.044 / 2.886) |
| C | 0.0977 | 3.5814 | não (UFF: 0.105 / 3.851) |
| N | 0.0828 | 4.3920 | não (UFF: 0.069 / 3.660) |
| O | 0.0558 | 3.2550 | não (UFF: 0.060 / 3.500) |
| F | 0.0465 | 3.1285 | não (UFF: 0.050 / 3.364) |
| Na | 0.0300 | 2.9830 | sim |
| Si | 0.4020 | 4.2950 | sim |
| P | 0.305 | 4.1470 | sim |
| S | 0.2740 | 4.0350 | sim |
| Fe | 0.0130 | 2.9120 | sim |

- A tabela `AtomsMLJN2.csv` reproduz esse cálculo com diferença ≤ 0.17 %, que é só
  arredondamento.
- O fator 4.2 (em vez de 4.184 kJ/kcal) deixa ε 0.38 % maior que a conversão exata. Isso
  explica a pequena diferença com o "UFF nativo" da §6.
- H, C, N, O e F são valores ajustados para N₂, provavelmente de Kim *et al.* (*Anal.
  Chem.* 2008, modelo MOBCAL-N₂) e/ou Campuzano *et al.* (*Anal. Chem.* 84, 1026, 2012).
  O código não cita a fonte, então é preciso confirmar nos artigos.
- Os comentários do `mobcal_N2.f` ("from fitting C60 mobility", "Na+ + He", "same as
  carbon") foram **copiados da versão para He** e não descrevem os valores de N₂.

---

## 3. Fontes consultadas

| Fonte | O que oferece | Como foi usada |
|---|---|---|
| **IUPAC/CIAAW**, pesos atômicos padrão | Massas | Coluna de massa de todas as tabelas novas. Para elementos com intervalo, foi usado o valor convencional. |
| **OpenKIM** `LJ_ElliottAkerson_2015_Universal__MO_959249795837_003` (DOI 10.25950/962b4967) | ε (eV) e σ (Å) por elemento, 139 espécies. σ = 2^(−1/6)·r_cov; ε = energia de dissociação (CRC 91ª ed.) | Lado do íon em `*_OpenKIM.csv` (não recomendado; ver §1.4) |
| **UFF**, Rappé *et al.*, *J. Am. Chem. Soc.* 114, 10024 (1992); tabela `UFF.prm` do Open Babel | x_i (Å, distância do mínimo) e D_i (kcal/mol), 103 elementos | Lado do íon em `*_UFF.csv`. Conversão: σ = x/2^(1/6). Foi usado o primeiro tipo de cada elemento (os outros tipos têm os mesmos x e D). |
| **DREIDING**, Mayo, Olafson & Goddard, *J. Phys. Chem.* 94, 8897 (1990); arquivo `dreiding.lt` do moltemplate | ε (kcal/mol) e σ (Å), 25 elementos | Lado do íon em `*_DREIDING.csv`. Foi usado o tipo base de cada elemento (H, não H_HB; C*, não C_3x). |
| **TraPPE** N₂, Potoff & Siepmann, *AIChE J.* 47, 1676 (2001) | Sítio N: ε/k = 36.0 K, σ = 3.31 Å, q = −0.482 e; +0.964 e no centro; ligação de 1.10 Å | Lado do gás em todas as tabelas `AtomsMLJN2_*.csv` |
| **NIST SRSW** (SRD 173), *Benchmark Results for TraPPE Nitrogen* | Dados de referência de simulação, sem parâmetros por elemento | Validação da escolha do modelo TraPPE N₂ |
| **He–He LJ**, Hirschfelder, Curtiss & Bird, *Molecular Theory of Gases and Liquids* (1954) | ε/k = 10.22 K, σ = 2.556 Å | Lado do gás em todas as tabelas `AtomsMLJHe_*.csv`. Nem DREIDING nem TraPPE têm He, e o He do UFF (ε/k ≈ 28 K) não é físico para o gás. |

Links:
- OpenKIM: <https://openkim.org/id/LJ_ElliottAkerson_2015_Universal__MO_959249795837_003>
- UFF (Open Babel): <https://github.com/openbabel/openbabel/blob/master/data/UFF.prm>
- DREIDING (moltemplate): <https://github.com/jewettaij/moltemplate/blob/master/moltemplate/force_fields/dreiding.lt>
- TraPPE: <http://trappe.oit.umn.edu/>
- NIST SRSW, TraPPE N₂: <https://www.nist.gov/mml/csd/chemical-informatics-group/benchmark-results-trappe-nitrogen>
- NIST SRD 173: <https://catalog.data.gov/dataset/nist-standard-reference-simulation-website-srd-173>
- CIAAW: <https://www.ciaaw.org/atomic-weights.htm>

---

## 4. Método

Para cada elemento X da tabela e cada gás G, com a regra de Lorentz–Berthelot (a mesma que
o TraPPE, o driver do OpenKIM e o `dreiding.lt` usam para pares cruzados):

```
ε(X–G) = sqrt( ε_X · ε_G )
σ(X–G) = ( σ_X + σ_G ) / 2
```

- G = He: ε_G/k = 10.22 K, σ_G = 2.556 Å (HCB 1954)
- G = N₂ (por sítio N): ε_G/k = 36.0 K, σ_G = 3.31 Å (TraPPE)

Unidades gravadas nos arquivos, iguais às do original: ε em J, σ em m.
Conversões: 1 kcal/mol = 6.947695×10⁻²¹ J; 1 eV = 1.602176634×10⁻¹⁹ J;
k_B = 1.380649×10⁻²³ J/K.

**Exceção, tabelas `*_UFFnativo.csv`:** usam a regra nativa do UFF e o gás do próprio UFF,
e não o TraPPE/HCB com LB. Para N₂, o sítio é o N do UFF (x = 3.660 Å, D = 0.069 kcal/mol).
Para He, é o He do UFF (x = 2.362 Å, D = 0.056 kcal/mol, ou seja, ε/k ≈ 28 K e σ ≈ 2.10 Å,
bem acima do ε/k = 10.22 K do He real):

```
ε(X–N) = sqrt( D_X · D_N )
σ(X–N) = sqrt( x_X · x_N ) / 2^(1/6)       (para He, troque N por He)
```

No N₂, é a construção que reproduz os valores de Na, Si, P, S e Fe da tabela original de N₂ (§6).

Quando a fonte não tem o elemento, a linha fica com ε = σ = 0, que é a mesma convenção da
tabela original (sem interação LJ), e a 5ª coluna diz `sem_dados_em_<fonte>`.

Formato da 5ª coluna: `<fonte_massa>|<fonte_LJ>:<tipo>+<sítio_gás>+LB`. Exemplo:
`IUPAC2024|UFF_Rappe1992:C_3+N_TraPPE2001+LB`.
- `IUPAC2024`: peso atômico padrão IUPAC/CIAAW.
- `A_mais_estavel`: elemento sem peso padrão (radioativo). Fica o número de massa do
  original.

---

## 5. Arquivos gerados

| Arquivo | Massas | Lado do íon | Lado do gás | Elementos com LJ ≠ 0 |
|---|---|---|---|---|
| `config/AtomsMLJHe.csv` (original) | MOBCAL | MOBCAL (ajustado) | – | 9 |
| `config/AtomsMLJHe_IUPAC.csv` | IUPAC | igual ao original | – | 9 |
| `config/AtomsMLJHe_UFF.csv` | IUPAC | UFF | He HCB | 103 |
| `config/AtomsMLJHe_UFFnativo.csv` | IUPAC | UFF | He do UFF (média geométrica de ε e de x, regra nativa do UFF) | 103 |
| `config/AtomsMLJHe_DREIDING.csv` | IUPAC | DREIDING | He HCB | 25 |
| `config/AtomsMLJHe_OpenKIM.csv` ⚠ | IUPAC | OpenKIM universal | He HCB | 110 |
| `config/AtomsMLJN2.csv` (original) | MOBCAL/Campuzano | Campuzano/UFF | – | 10 |
| `config/AtomsMLJN2_IUPAC.csv` | IUPAC | igual ao original | – | 10 |
| `config/AtomsMLJN2_UFF.csv` | IUPAC | UFF | N TraPPE | 103 |
| `config/AtomsMLJN2_UFFnativo.csv` | IUPAC | UFF | N do UFF (média geométrica de ε e de x, regra nativa do UFF) | 103 |
| `config/AtomsMLJN2_DREIDING.csv` | IUPAC | DREIDING | N TraPPE | 25 |
| `config/AtomsMLJN2_OpenKIM.csv` ⚠ | IUPAC | OpenKIM universal | N TraPPE | 110 |
| `docs/mapa_alteracoes_LJ.csv` | mapa de 880 linhas (8 tabelas × 110 elementos): valor original e novo de massa, ε e σ, em J/m e em K/Å, com a fonte | | | |

O HPCCS lê nomes fixos (`src/fhandler.cpp:208`). Para usar uma tabela nova, copie-a por
cima de `AtomsMLJHe.csv` ou `AtomsMLJN2.csv`, ou altere esse caminho.

---

## 6. Comparação dos elementos que já tinham parâmetros (ε/k em K / σ em Å)

### He

| Elem. | Original (MOBCAL) | UFF nativo (He do UFF, média geom.) | UFF + LB | DREIDING + LB | OpenKIM + LB ⚠ |
|---|---|---|---|---|---|
| H | 7.54 / 2.380 | 24.98 / 2.326 | 15.04 / 2.564 | 8.84 / 2.701 | 728.75 / 1.554 |
| C | 15.55 / 3.043 | 38.59 / 2.687 | 23.24 / 2.993 | 22.12 / 3.014 | 869.15 / 1.955 |
| N | 15.55 / 3.043 | 31.28 / 2.619 | 18.84 / 2.908 | 19.95 / 2.909 | 1075.54 / 1.911 |
| O | 15.55 / 3.043 | 29.17 / 2.562 | 17.57 / 2.837 | 22.19 / 2.795 | 779.74 / 1.866 |
| F | 12.42 / 2.430 | 26.63 / 2.511 | 16.04 / 2.776 | 19.31 / 2.825 | 436.42 / 1.786 |
| Na | 0.32 / 3.537 | 20.63 / 2.365 | 12.42 / 2.607 | 50.71 / 2.678 | 295.60 / 2.757 |
| Si | 15.67 / 3.500 | 75.50 / 2.838 | 45.47 / 3.191 | 39.93 / 3.180 | 613.57 / 2.267 |
| S | 15.67 / 3.500 | 62.33 / 2.750 | 37.54 / 3.075 | 40.57 / 3.073 | 719.85 / 2.213 |
| Fe | 15.67 / 3.500 | 13.58 / 2.336 | 8.18 / 2.575 | 16.82 / 3.300 | 374.79 / 2.454 |

Observações:
- Si, S e Fe no original usam o mesmo par genérico (15.67 K / 3.50 Å). É um valor genérico,
  não específico do elemento.
- Na no original tem ε muito baixo (0.32 K), típico de um íon Na⁺ com nuvem eletrônica
  contraída. UFF e DREIDING descrevem o Na neutro.

### N₂ (por sítio N)

| Elem. | Original | UFF nativo (N do UFF, média geom.) | UFF + LB | DREIDING + LB | OpenKIM + LB ⚠ |
|---|---|---|---|---|---|
| H | 18.25 / 1.899 | 27.73 / 2.895 | 28.23 / 2.941 | 16.59 / 3.078 | 1367.73 / 1.931 |
| C | 41.50 / 3.225 | 42.83 / 3.345 | 43.61 / 3.370 | 41.51 / 3.391 | 1631.24 / 2.332 |
| N | 38.17 / 3.572 | 34.72 / 3.261 | 35.36 / 3.285 | 37.45 / 3.286 | 2018.61 / 2.288 |
| O | 31.36 / 3.075 | 32.38 / 3.189 | 32.97 / 3.214 | 41.64 / 3.172 | 1463.44 / 2.243 |
| F | 28.61 / 3.015 | 29.56 / 3.126 | 30.10 / 3.153 | 36.24 / 3.202 | 819.08 / 2.163 |
| Na | 22.96 / 2.944 | 22.90 / 2.944 | 23.31 / 2.984 | 95.17 / 3.055 | 554.78 / 3.134 |
| Si | 84.02 / 3.530 | 83.81 / 3.532 | 85.34 / 3.568 | 74.94 / 3.557 | 1151.57 / 2.644 |
| P | 73.15 / 3.470 | 73.00 / 3.471 | 74.33 / 3.502 | 76.14 / 3.504 | 1449.67 / 2.608 |
| S | 69.46 / 3.424 | 69.19 / 3.424 | 70.45 / 3.452 | 76.14 / 3.450 | 1351.04 / 2.590 |
| Fe | 15.14 / 2.908 | 15.07 / 2.908 | 15.35 / 2.952 | 31.57 / 3.677 | 703.42 / 2.831 |

Na, Si, P, S e Fe do original coincidem com UFF(elemento) × UFF(N) por média geométrica
(regra nativa do UFF: ε a 0.3 %, σ a 0.1 %; coluna "UFF nativo", arquivo `AtomsMLJN2_UFFnativo.csv`). Com o N do TraPPE e LB, como na coluna "UFF + LB"
acima, a diferença sobe para 1 a 2 %. H, C, N, O e F são os valores ajustados do `mobcal_N2.f` (§2a).

---

## 7. Efeito na CCS (teste rápido)

Configuração: 1 conformação, `itn=10 inp=48 imp=512`, 298 K. Binário compilado de uma cópia
do branch `robustness`. A estatística é limitada (desvio padrão de cerca de 5 a 8 % no
MOBCAL TM), então diferenças abaixo de cerca de 2 % não são significativas.

### He (Å²)

| Molécula | Original | IUPAC | UFF nativo | UFF | DREIDING | OpenKIM ⚠ |
|---|---|---|---|---|---|---|
| Acetaminofeno | 70.55 | 70.55 (0.0 %) | 76.17 (+8.0 %) | 77.16 (+9.4 %) | 76.85 (+8.9 %) | 127.38 (+80.5 %) |
| Sildenafil (01) | 146.64 | 146.64 (0.0 %) | 158.93 (+8.4 %) | 158.95 (+8.4 %) | 158.14 (+7.8 %) | 232.38 (+58.5 %) |
| Melitina 3+ (1mlt) | 626.16 | 626.17 (0.0 %) | 666.33 (+6.4 %) | 663.61 (+6.0 %) | 657.75 (+5.0 %) | 772.98 (+23.4 %) |

### N₂ (Å²)

| Molécula | Original | IUPAC | UFF nativo | UFF | DREIDING | OpenKIM ⚠ |
|---|---|---|---|---|---|---|
| Acetaminofeno | 133.31 | – | 147.41 (+10.6 %) | 149.60 (+12.2 %) | 146.09 (+9.6 %) | 273.65 (+105.3 %) |
| Sildenafil (01) | 217.43 | – | 245.86 (+13.1 %) | 249.93 (+14.9 %) | 244.36 (+12.4 %) | não terminou (limite de 25 min) |

No N₂ cada cálculo leva cerca de 5 minutos, por isso a versão IUPAC e a melitina não foram
rodadas. Pelo resultado em He, a troca de massas não deve alterar a CCS.

Embora a tabela de N₂ original coincida com o UFF para Na, Si, P, S e Fe (§6), a CCS com UFF
fica 12 a 15 % maior. A diferença vem quase toda do **H**: o σ do par H–N vai de 1.90 Å
(ajustado, Campuzano 2012) para 2.94 Å (UFF), e o H é o átomo mais abundante dessas
moléculas. A versão "UFF nativo", que reproduz exatamente Na, Si, P, S e Fe do
original, ainda dá +11 a 13 %, o que confirma que a diferença vem de H, C, N e O (os valores
ajustados).

Leitura dos resultados:
- A troca de massas para IUPAC **não altera** a CCS de forma perceptível.
- UFF e DREIDING aumentam a CCS em 5 a 9 % no He e em 10 a 15 % no N₂: no He porque o ε é
  maior, no N₂ principalmente porque o σ do H é maior. Como os valores do
  MOBCAL foram calibrados contra experimentos, essas tabelas tendem a **piorar** a
  concordância experimental em He, a menos que sejam recalibradas.
- O OpenKIM dá resultados não físicos, como esperado pela §1.4.

---

## 8. Pontos a conferir

1. **Massas, conferidas na CIAAW em 2026-12-23:** as 84 massas com peso padrão foram
   comparadas com as tabelas *Standard Atomic Weights 2024* e *Abridged Standard Atomic
   Weights 2024* (<https://www.ciaaw.org/atomic-weights.htm> e
   <https://www.ciaaw.org/abridged-atomic-weights.htm>). Essas tabelas se baseiam no
   relatório *Atomic Weights 2021*, com as revisões de 2024 de Gd, Lu e Zr.
   - **Os outros 82 elementos** coincidem: com o valor publicado, nos elementos de valor único, ou com
     o valor abreviado dentro do intervalo, nos elementos de intervalo.
   - **O e Tl:** o valor abreviado da CIAAW (O 15.999 ± 0.001; Tl 204.38 ± 0.01) fica, por
     arredondamento, logo abaixo do limite inferior do intervalo (O: [15.99903, 15.99977];
     Tl: [204.382, 204.385]). Por decisão do usuário, foram usados **O = 15.9994** e
     **Tl = 204.383**, que ficam dentro do intervalo, em todas as tabelas novas
     (`*_IUPAC`, `*_UFF`, `*_DREIDING` e `*_OpenKIM`) e no `mapa_alteracoes_LJ.csv`.
   - Os 26 elementos sem peso padrão (Tc, Pm, Po…) aparecem sem valor ("—") na CIAAW e mantêm o número
     de massa do arquivo original.
2. **DREIDING, enxofre:** o `dreiding.lt` do moltemplate dá ε = 0.32 kcal/mol, mas a Tabela
   II do artigo original (Mayo 1990) pode dar 0.344 kcal/mol. Confira no artigo.
3. **Tipos atômicos:** UFF e DREIDING têm tipos por hibridização. Como o PQR só tem o
   elemento, foi usado o tipo base. Para UFF isso não muda nada, porque x e D são iguais
   entre tipos do mesmo elemento. Para DREIDING também não, porque `C*` cobre
   C_1/C_2/C_3/C_R. Os tipos *united-atom* `C_31…C_34` foram ignorados.
4. **Elementos que passaram de 0 para ≠ 0:** nas tabelas UFF e DREIDING, elementos como Cl,
   Br, I, K, Mg, Ca, Zn e Cu passam a ter interação LJ (o P no He também passava, mas desde 2026-12-23 a tabela original já tem P, com os valores do Si). Isso muda a CCS de íons
   que os contêm, mesmo sem mudar os elementos já parametrizados.
5. **Regra de combinação:** o UFF original usa média geométrica também para a distância.
   Aqui foi usada LB para todas as fontes, por consistência. A diferença no σ é menor que
   1 %.

---

## 9. Reprodução

Os arquivos de fonte foram baixados em 2026-12-23:

- `UFF.prm`: Open Babel, branch master
- `dreiding.lt`: moltemplate, branch master
- `LJ_ElliottAkerson_2015_Universal__MO_959249795837_003.txz`: openkim.org/download

O script de geração (rodado numa pasta temporária e não incluído no repositório) aplicou a §4 linha a linha sobre as tabelas originais. Ele manteve a
ordem dos 110 elementos e gravou a fonte na 5ª coluna e no `mapa_alteracoes_LJ.csv`.
