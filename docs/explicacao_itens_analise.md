# Explicação dos itens do relatório de análise do HPCCS

Este documento explica, em linguagem direta, cada item do
[relatório de análise](relatorio_analise_hpccs.md): o que é o problema, por que ele
importa, quando aparece e o que foi feito. Os detalhes técnicos, os testes e os números
estão no [relatório de correções](relatorio_correcoes.md).

Os números de linha citados no relatório de análise se referem ao código original
(commit `cbfaa56`). Aqui, quando necessário, o código é citado pelo nome da função.

**Situação em 2026-12-23:**

| Item | Assunto | Severidade | Situação |
|---|---|---|---|
| [1.1](#11-constantes-do-gás-calculadas-antes-de-ler-o-gás) | Massa do gás calculada antes de ler o gás | Crítico | ✅ corrigido |
| [1.2](#12-posição-inicial-das-trajetórias) | Posição inicial das trajetórias | Médio | ✅ corrigido |
| [1.3](#13-trajetórias-que-não-conservam-energia) | Trajetórias que não conservam energia | Alto | ✅ corrigido |
| [1.4](#14-trajetórias-no-limite-de-passos) | Trajetórias no limite de passos | Alto | ✅ corrigido |
| [1.5](#15-leitura-do-arquivo-pqr) | Leitura do PQR | Alto | ✅ corrigido |
| [1.6](#16-identificação-do-elemento-de-cada-átomo) | Identificação do elemento | Alto | ✅ corrigido |
| [1.7](#17-valores-padrão-do-configin) | Valores-padrão do `config.in` | Médio | ✅ corrigido |
| [1.8](#18-limite-do-array-cosx) | Limite do array `cosx` | Médio | ✅ corrigido |
| [1.9](#19-modelo-de-n₂-força-e-temperatura) | Modelo de N₂: força e temperatura | Médio | ✅ corrigido como opção (padrão inalterado) |
| [1.10](#110-molécula-alinhada-com-o-eixo-x) | Molécula alinhada com o eixo x | Alto | ✅ corrigido |
| [1.11](#111-elementos-sem-parâmetros-lj) | Elementos sem parâmetros LJ | Alto | 🟡 parcial (P em He) |
| [P1](#oportunidades-de-aceleração-p1p10) | Alocação de memória no laço do potencial | Desempenho | ✅ feito (He 5 a 14 % mais rápido) |
| [P2](#oportunidades-de-aceleração-p1p10) | Trabalho repetido no potencial de N₂ | Desempenho | ✅ feito (N₂ cerca de 4× mais rápido) |
| [P3](#oportunidades-de-aceleração-p1p10) | Rotação da molécula a cada trajetória | Desempenho | ✅ P3-A e P3-B feitos (P3-B junto com o P4) |
| [P4](#oportunidades-de-aceleração-p1p10) | Potencial somado sobre todos os átomos | Desempenho | ✅ Feito: laços vetorizados (padrão) e corte opcional com octree (campo 9) |
| [P5](#oportunidades-de-aceleração-p1p10) | Vetorização dependente de `-ffast-math` | Desempenho | ✅ Feito: He vetorizado com quaisquer flags; arrays alinhados |
| [P6](#oportunidades-de-aceleração-p1p10) | Inlining entre arquivos, LTO, PGO | Desempenho | ✅ Feito: templates por gás; LTO opcional; PGO descartado (ganho < 1 %) |
| [P7](#oportunidades-de-aceleração-p1p10) | Busca da posição inicial | Desempenho | Avaliado, não implementado (< 1 % das avaliações) |
| [P8](#oportunidades-de-aceleração-p1p10) | Busca de `b2max` serial | Desempenho | ✅ Feito: início em rmax e lotes paralelos; resultado idêntico, 10_4avt 7–12× mais rápido |
| [P9](#oportunidades-de-aceleração-p1p10) | Paralelismo em nível mais alto | Desempenho | pendente |
| [P10](#oportunidades-de-aceleração-p1p10) | Memória dos números aleatórios | Desempenho (memória) | ✅ Feito: Philox por contador; 9 bytes por trajetória em vez de 76; CCS muda dentro do erro estatístico |

---

## Como o HPCCS calcula a CCS (contexto)

Para entender os itens, ajuda lembrar o que o programa faz:

1. **Entrada:** lê a molécula (arquivo PQR: coordenadas, carga e raio de cada átomo), os
   parâmetros do cálculo (`config/config.in`) e a tabela de parâmetros de Lennard-Jones
   (LJ) do gás (`config/AtomsMLJHe.csv` ou `AtomsMLJN2.csv`).
2. **Potencial:** a interação entre o gás e a molécula é a soma, sobre os átomos, de um
   termo LJ (repulsão de curto alcance e atração de van der Waals) e de um termo
   íon–dipolo induzido (a carga do átomo polariza o gás). No N₂ entram também as cargas
   parciais do N₂.
3. **Trajetórias:** o gás é lançado contra a molécula com velocidade, parâmetro de
   impacto `b` e orientação sorteados. O programa integra a equação de movimento e mede
   o ângulo de desvio.
4. **`b2max`:** antes do Monte Carlo, para cada velocidade o programa procura o maior `b`
   em que ainda há desvio. Trajetórias com `b` maior não são sorteadas.
5. **Média:** a CCS é a média de (1 − cos ângulo) sobre velocidades, `b` e orientações,
   multiplicada pela área sorteada. A mobilidade sai da CCS.

Uma trajetória só é válida se a energia total (cinética + potencial) se conservar: o
programa testa se a razão `erat` entre a energia final e a inicial fica entre 0.99 e
1.01.

---

## 1.1 Constantes do gás calculadas antes de ler o gás

**O problema.** O `main` calculava a massa do gás (`m1`) e a polarizabilidade (`dipol`)
olhando a variável `gas`. Só que `gas` só era lida do `config.in` depois, dentro da
leitura do PQR. Como `gas` começava em 0, o programa caía sempre no ramo do hélio.

**Por que importa.** Com N₂, a massa reduzida e a mobilidade eram calculadas com a massa
do He (4.0026 u em vez de 28.0134 u). A CCS mudava pouco, porque a integração é feita em
energia reduzida, mas a mobilidade saía errada sem nenhum aviso. Era o item mais grave do
relatório.

**O que foi feito.** O `config.in` passou a ser lido antes do cálculo das constantes, e um
`gas` diferente de 1 ou 2 gera erro. Com N₂, a mobilidade da ubiquitina passou a usar
`m1 = 28.0134`.

---

## 1.2 Posição inicial das trajetórias

**O problema.** Cada trajetória começa longe da molécula, num ponto onde o potencial já é
pequeno. Para achar esse ponto, o código precisa saber até onde a molécula se estende no
eixo y (`ymin`, `ymax`). Na versão usada no Monte Carlo, esses valores ficavam fixos em 0.

**Por que importa.** Se em y = 1 Å o potencial já fosse pequeno, o código desistia e
marcava a trajetória como "não iniciada" (ângulo 0), mesmo que a molécula tivesse átomos
em y = 20 Å. Isso subestimava a CCS.

**Quando aparece.** Em moléculas pequenas, alongadas ou pouco carregadas. Na ubiquitina
não fez diferença. Num bastão neutro de 30 carbonos, a CCS em He subiu 21 % com a
correção (2.7 % em N₂).

**O que foi feito.** `ymin` e `ymax` são calculados a partir da molécula já rotacionada,
como no MOBCAL. As trajetórias não iniciadas ganharam um contador próprio, em vez de uma
linha impressa por trajetória.

---

## 1.3 Trajetórias que não conservam energia

**O problema.** Quando uma trajetória não conservava energia, o código contava a falha,
mas usava o ângulo dela na média do mesmo jeito. O contador que deveria limitar as falhas
(`ifailc`) nunca era incrementado.

**Por que importa.** Uma trajetória que não conserva energia é numericamente inválida. O
ângulo dela contaminava a CCS, e a porcentagem de "lost trajectories" não tinha
significado.

**O que foi feito.** A trajetória que falha é repetida com o mesmo `b` e a mesma
orientação, com passo de tempo menor (dt/2, depois dt/4). Se ainda falhar, é excluída e o
bloco dela é renormalizado. Acima de 1 % de falhas o programa avisa; acima de 5 %, para.
Repetir com passo menor foi preferido ao método do MOBCAL (sortear outra trajetória),
porque o MOBCAL acaba descartando justamente as colisões fortes. Sem falhas o resultado é
idêntico ao anterior.

---

## 1.4 Trajetórias no limite de passos

**O problema.** Uma trajetória que passava de 30 000 passos (o gás "orbitando" a molécula)
recebia ângulo π/2, sem teste de energia e sem ser contada. Além disso, as falhas da busca
de `b2max` eram somadas às do Monte Carlo.

**Por que importa.** Cada trajetória dessas contribui com 1 na média de (1 − cos ângulo),
que é o valor máximo de uma trajetória sem retroespalhamento. Num teste com o limite
reduzido, a CCS da ubiquitina subiu 47 % com 103 trajetórias no limite.

**O que foi feito.** O ângulo π/2 só é aceito se a energia for conservada; caso contrário,
a trajetória vira falha de energia (item 1.3). Há um contador próprio para o limite de
passos, e o contador do Monte Carlo não inclui mais a busca de `b2max`.

---

## 1.5 Leitura do arquivo PQR

**O problema.** O PQR era lido separando por espaços, com a cadeia lida como número
inteiro. Num PQR com letra de cadeia (`ATOM 1 N MET A 1 ...`), a leitura falhava e as
coordenadas e cargas ficavam com os valores da linha anterior. `HETATM` (ligantes, íons,
cofatores) era ignorado, e vários modelos eram sobrepostos numa só molécula.

**Por que importa.** A ubiquitina com a letra da cadeia acrescentada dava 176 Å² em vez de
1047 Å², sem nenhum aviso.

**O que foi feito.** Coordenadas, carga e raio são lidos pelo fim da linha, com
validação; `HETATM` é aceito; com vários modelos, só o primeiro é usado, com aviso; erros
mostram o número da linha. Ainda falta calcular uma CCS por modelo.

---

## 1.6 Identificação do elemento de cada átomo

**O problema.** O elemento era deduzido do nome do átomo com uma regra simples ("se o
segundo caractere é maiúsculo, use só o primeiro"). Isso funciona para proteínas (`CA` é
o carbono α), mas transformava `NA` em N, `CL` em C, `ZN` em Z, `FE` em F e o cálcio em C.
Um átomo não encontrado na tabela ficava com massa e parâmetros de lixo de memória.

**Por que importa.** Íons e metais recebiam parâmetros errados, e átomos não reconhecidos
estragavam o centro de massa, a massa do íon e o potencial, sem aviso.

**O que foi feito.** O elemento é identificado por 4 regras em ordem (maiúscula/minúscula
explícita; nome igual ao do resíduo para íons; lista de elementos de duas letras em
`HETATM`; primeira letra). Um elemento ausente da tabela gera erro com a lista dos átomos,
e o programa imprime a composição por elemento.

---

## 1.7 Valores-padrão do `config.in`

**O problema.** O README prometia valores-padrão para os parâmetros do `config.in` (itn 10,
inp 20, imp 500, ipr 1000, 300 K) quando faltassem ou fossem menores que 1, mas o código
só lia os campos, sem testar nada. Além disso, o código lia todas as linhas e ficava com a
última.

```
1    10    20    500    1000    298.0    1     [0]
│    │     │     │      │       │        │      └─ modelo de N₂ (opcional, item 1.9)
│    │     │     │      │       │        └─ gás: 1 = He, 2 = N₂
│    │     │     │      │       └─ temperatura (K)
│    │     │     │      └─ ipr (não usado)
│    │     │     └─ imp: pontos de Monte Carlo
│    │     └─ inp: pontos de velocidade
│    └─ itn: ciclos completos
└─ número de conformações (só a primeira é calculada)
```

**Por que importa.** Com campos faltando ou zerados, o programa dava divisão por zero,
travava (temperatura 0) ou produzia lixo. Uma segunda linha no arquivo substituía a
primeira sem aviso: num teste, o cálculo passou a usar N₂ a 7 K com 60 trajetórias.

**O que foi feito.** A função `readConfig` usa a primeira linha que não é vazia nem
comentário (`#`), aplica os padrões, para com mensagem clara em erros (temperatura ≤ 0,
gás ausente, campo não numérico) e imprime os valores usados. O `output.out` registra os
parâmetros. O README foi corrigido (sem CO₂; `ipr` e conformações documentados como não
usados). Com um `config.in` correto, o resultado é idêntico ao anterior.

---

## 1.8 Limite do array `cosx`

**O problema.** Na busca de `b2max`, o programa aumenta `b` passo a passo e guarda o
desvio de cada passo no array `cosx`, de 2500 posições (0 a 2499). O teste de parada era
`ibst > 2500`, então a última volta escrevia em `cosx[2500]`, uma posição fora do array.
A mensagem de erro dizia "greater than 500".

**Por que importa.** Escrever fora do array é comportamento indefinido: pode corromper
outra variável ou abortar o programa. Só acontece quando a busca não converge até
b ≈ 152 Å, então nenhuma CCS calculada até hoje foi afetada.

**O que foi feito.** `cosx` virou um vetor com tamanho mínimo de 2500 que cresce com a
molécula (b até 3 × (maior distância de um átomo ao centro de massa + alcance do
potencial)). O índice é testado antes de cada escrita, e a mensagem de erro diz a
velocidade, o `b` alcançado e o tamanho da molécula. Os blocos de He e N₂ foram unidos.
No maior complexo da pasta (10_4avt), a busca para em b ≈ 65–68 Å, abaixo de 20 % do
limite antigo.

---

## 1.9 Modelo de N₂: força e temperatura

**Como o N₂ é modelado.** O N₂ tem dois átomos de N a 1.0976 Å, com cargas parciais. Em vez
de sortear a orientação do N₂, o código calcula o potencial com o N₂ alinhado nos eixos x,
y e z (V₁, V₂, V₃) e combina os três com pesos de Boltzmann, dando mais peso à orientação
de menor energia:

```
wᵢ = exp(−Vᵢ/kT) / Σⱼ exp(−Vⱼ/kT)
V  = Σᵢ wᵢ Vᵢ           (potencial usado)
F  = −Σᵢ wᵢ ∇Vᵢ         (força usada)
```

**Problema 1: a força não é o gradiente do potencial.** Os pesos wᵢ dependem da posição.
A derivada correta de V tem um termo a mais, que o código não inclui:

```
∇V = Σᵢ wᵢ ∇Vᵢ  +  Σᵢ Vᵢ ∇wᵢ
                   └── termo que falta
```

Com uma força que não é o gradiente do potencial, a energia não se conserva exatamente,
mesmo com integração perfeita. Diminuir o passo (item 1.3) não resolve esse erro. O termo
que falta é grande perto da molécula e de átomos carregados, onde as três orientações têm
energias bem diferentes.

**Problema 2: `kT` fixo em 500 K.** Os pesos usam sempre 500 K, qualquer que seja a
temperatura do `config.in`. O valor vem do MOBCAL-N₂ original (`xkT=500.d0*xk`), sem
explicação. Com kT maior os pesos ficam mais parecidos; com kT menor, a orientação de
menor energia domina.

**Outras simplificações**, não alteradas: polarizabilidade isotrópica do N₂ (o código
está preparado para a anisotrópica) e só 3 orientações para representar todas as
rotações.

**O que foi feito.** Como os parâmetros LJ de N₂ foram ajustados com o modelo do MOBCAL, o
padrão não mudou. Foi acrescentado um 8º campo opcional no `config.in`:

| Campo 8 | Potencial | kT |
|---|---|---|
| 0 ou ausente (padrão) | V = Σ wᵢ Vᵢ (MOBCAL) | 500 K |
| 1 | V = −kT · ln[(1/3) Σ exp(−Vᵢ/kT)] | 500 K |
| 2 | V = −kT · ln[(1/3) Σ exp(−Vᵢ/kT)] | k · temperatura do `config.in` |

Nos modos 1 e 2, o potencial é uma energia livre cujo gradiente exato é a força que o
código já calculava. Força e potencial ficam consistentes, e a energia passa a ser
conservada pelo modelo. O fator 1/3 faz o potencial tender a zero longe da molécula; sem
ele, o potencial tenderia a −kT · ln 3 e a busca da posição inicial não terminaria. A
força não muda, então o custo também não.

**Resultado dos testes** (acetaminofeno, melitina e ubiquitina em N₂):

- **Modo 0 (padrão):** a CCS é idêntica à da versão anterior.
- **Modo 1:** dá a mesma CCS do modo 0, porque a força, que define a trajetória, é a
  mesma. A mediana do desvio de energia cai de 40 a 200 vezes (de ~1e-8 para ~1e-10).
- **Modo 2 (298 K):** muda a CCS em +3.8 % no acetaminofeno, −1.1 % na melitina e
  −0.13 % na ubiquitina.
- **Falhas:** com kT = 500 K, o erro do modelo do MOBCAL fica cerca de mil vezes abaixo
  do limite de falha, então não causa falhas. Num teste de estresse com kT forçado a
  30 K, o modo 0 teve duas falhas de energia (uma com 8.9 % de erro) e o modo 1 nenhuma.

O padrão só deve mudar depois de comparar com CCS experimentais em N₂. Detalhes na
[seção 11 do relatório de correções](relatorio_correcoes.md#11-correção-do-item-19-modelo-de-n₂-força-consistente-e-kt).

---

## 1.10 Molécula alinhada com o eixo x

**O problema.** Antes do cálculo, a molécula é orientada pelo átomo mais distante do centro
de massa. O código calculava `rzy = √(y² + z²)` desse átomo e depois `acos(z / rzy)`. Se o
átomo estivesse exatamente sobre o eixo x, `rzy = 0` e o resultado era `acos(0/0) = NaN`.

**Por que importa.** O NaN se espalhava pela orientação, a verificação de orientação não o
detectava (comparações com NaN dão sempre falso) e o programa reportava uma CCS sem
sentido: um bastão de 30 carbonos sobre o eixo x deu 3.7 Å², contra 336 a 406 Å² na
diagonal.

**Quando aparece.** É raro em estruturas experimentais, mas possível em geometrias geradas,
simétricas ou já alinhadas por outro programa.

**O que foi feito.** `rzy` e `rxy` são testados antes da divisão (rotação nula quando são
0), o argumento do `acos` é limitado a [−1, 1], a verificação detecta NaN e a falha
retorna um código de erro tratado pelo `main`. O bastão passou para 277 Å² (339 Å² com
40 000 trajetórias, igual às outras orientações).

---

## 1.11 Elementos sem parâmetros LJ

**O problema.** Várias linhas das tabelas tinham ε = σ = 0: em He, P, Cl, K, Ca, Mg, Mn,
Zn, Cu, Ni, Co, Se, Br, I, Cd e Hg; em N₂, os mesmos, menos o P. Um átomo desses não tem
repulsão de curto alcance e interage com o gás só pela carga, pelo termo íon–dipolo
induzido, que é atrativo e cresce como r⁻⁴.

**Por que importa.** Nada impede o gás de chegar arbitrariamente perto de um átomo
carregado sem LJ, e a integração perde a conservação de energia. Átomos neutros desses
elementos ficam invisíveis para o gás. Na ubiquitina com 6 íons, 2.5 % das trajetórias em
He foram excluídas, e em N₂ 11.9 % falharam e o programa parou. O caso mais importante era
o P em He, que afeta ácidos nucleicos, fosfolipídios e resíduos fosforilados.

**O que foi feito.** O P da tabela de He recebeu os valores do Si (1.35 meV, 3.5 Å), a
mesma convenção que o MOBCAL usa para S e Fe. Nenhuma versão do MOBCAL para He tem P. Os
demais elementos continuam sem parâmetros, e o programa avisa quando aparecem. Existem
tabelas alternativas (UFF, DREIDING, UFF nativo) que cobrem quase todos os elementos,
descritas no [relatório de potenciais](relatorio_potenciais_LJ.md), mas elas aumentam a CCS
em 5 a 15 % e precisam ser recalibradas antes de virar padrão.

---

## Outros pontos do relatório (seções 2.8, 2.10 e 2.11)

Itens de severidade média ou baixa que não têm número no resumo:

- **`b2max` (restante do 2.8):** `rmaxx` nunca é calculado, então a busca da maior
  velocidade sempre começa do zero (só custa tempo). O teste de parada usa valores de
  `cosx` calculados para outra velocidade, herança do MOBCAL que pode parar a busca cedo
  demais. `int()` trunca onde o MOBCAL arredonda.
- **Estatística (2.10):** as sementes são fixas, então não dá para fazer réplicas
  independentes (com o Philox do P10, bastaria ler a chave do `config.in`). O `sdevpc` reportado é o desvio-padrão entre ciclos, não o erro-padrão
  da média. `-ffast-math` permite reordenar somas e assume que não há NaN. Alguns pesos da
  integral de velocidade são calculados em precisão simples.
- **Qualidade de código (2.11):** `argv[1]` usado sem testar `argc`; caminhos relativos ao
  diretório atual; pragmas só do compilador Intel; variáveis não usadas; muito código
  duplicado (4 variantes de `gsang` e de `dljpot`), o que obriga a repetir cada correção
  em vários lugares; variáveis globais mutáveis; referência do artigo desatualizada no
  output.

---

## Oportunidades de aceleração (P1–P10)

P1 a P6, P8 e P10 foram implementados; o P7 foi avaliado e não compensa. O custo do programa é: número de trajetórias × passos por
trajetória × avaliações do potencial por passo × número de átomos. Tudo que acelera o
laço do potencial é multiplicado por esse produto.

| Item | Ideia | Por que acelera |
|---|---|---|
| P1 ✅ | Tirar `new`/`delete` da função de potencial e das trajetórias | A alocação acontecia milhões de vezes e disputava memória entre threads. **Feito:** resultado idêntico, He 5 a 14 % mais rápido, N₂ sem mudança ([seção 12 do relatório de correções](relatorio_correcoes.md#12-item-p1-alocação-de-memória-no-laço-do-potencial)) |
| P2 ✅ | No N₂, calcular uma vez só os termos do centro da molécula | Eram recalculados 6 vezes por átomo. **Feito:** um único laço sobre os átomos, potências de 1/r por multiplicação; CCS igual, N₂ cerca de 4× mais rápido ([seção 13 do relatório de correções](relatorio_correcoes.md#13-item-p2-trabalho-redundante-no-potencial-de-n₂)) |
| P3 ✅ | Rotacionar com matriz 3×3 (P3-A) e não rotacionar mais a molécula (P3-B) | **P3-A:** rotação ~20× mais rápida e precisa até 1e-15, sem ganho no tempo total (a rotação era < 1 % do tempo; [seção 14](relatorio_correcoes.md#14-item-p3-a-rotação-da-molécula-por-matriz-33)). **P3-B, feito com o P4:** a molécula fica no próprio referencial; o potencial leva o gás para esse referencial com a matriz R da trajetória e devolve a força no laboratório |
| P4 ✅ | Raio de corte e estrutura espacial no potencial | Os laços exatos foram reescritos para vetorizar (programa completo 1,2 a 2,1× mais rápido, CCS igual). O corte opcional (campo 9 do `config.in`) usa uma octree: átomos próximos exatos, grupos distantes trocados por pseudopartículas que reproduzem carga e dispersão até o quadrupolo, com mistura suave para a força continuar o gradiente exato. Erro de 1e-4 a 1e-3 kT; compensa só em moléculas grandes (10_4avt: He 3× e N₂ 10,8× mais rápido; CCS dentro do erro estatístico em He e em N₂; no 10_4avt em N₂, −1,6 % com 256 trajetórias). Uso: [guia do corte opcional](guia_corte_opcional.md) ([seção 15](relatorio_correcoes.md#15-itens-p3-b-e-p4-molécula-fixa-no-próprio-referencial-raio-de-corte-e-octree)) |
| P5 ✅ | Trocar divisões por multiplicações e usar `omp simd` | **Feito** (a maior parte junto com o P4): `omp simd` também no laço exato do He, `fmin`/`fmax` trocados por ternários, `#pragma vector aligned` removidos, arrays alinhados em 64 bytes. O He tem a mesma velocidade com ou sem `-ffast-math` (sem a flag, ubiquitina 15,6 s → 4,8 s); com os makefiles do projeto, ganho de até ~7 %. O N₂ ainda precisa de `-fno-math-errno` ([seção 16](relatorio_correcoes.md#16-item-p5-vetorização-independente-das-flags-do-compilador)) |
| P6 ✅ | `-flto` e PGO | **Feito, com ganho menor que o previsto:** `diffeq`/`deriv` viraram templates por gás (sem `if (gas == …)` a cada passo) e `pow(-1, j+1)` virou `j & 1`, com CCS idêntica. O `-flto` embutiu o potencial, mas acelerou menos de 1 % mesmo na menor molécula; ficou opcional (hoje `cmake -B build -DHPCCS_LTO=ON`; antes `make LTO=1`). O PGO deixou o programa 7–9 % mais lento e foi descartado ([seção 17](relatorio_correcoes.md#17-item-p6-chamadas-em-volta-do-potencial-lto-e-pgo)) |
| P7 ➖ | Busca da posição inicial por bisseção | **Avaliado, não implementado:** depois do item 1.2 a busca já começa no `ymax` real e responde por 0,3 a 1,1 % das avaliações do potencial. A bisseção mudaria o ponto de partida de todas as trajetórias e poderia começar dentro da região de interação, porque \|V\| não é monótono |
| P8 ✅ | Paralelizar a busca de `b2max` | **Feito:** além de serial, a busca começava em b = 0 (`rmaxx` sempre 0) e atravessava a molécula inteira. Agora começa em b = rmax e calcula lotes de trajetórias em paralelo, decidindo na mesma ordem do código serial. `output.out` idêntico com 1, 4 e 16 threads; 10_4avt de 7 a 12× mais rápido ([seção 18](relatorio_correcoes.md#18-item-p8-busca-de-b2max-mais-curta-e-paralela)) |
| P9 | Paralelismo entre conformações, GPU | Escala para sistemas e lotes grandes |
| P10 ✅ | Gerador aleatório por contador | **Feito com Philox4x32-10:** os 4 números de cada trajetória são calculados no laço paralelo a partir do índice, sem arrays. Ficam 9 bytes por trajetória em vez de 76 (183 MB → 26 MB com 2,4 milhões de trajetórias). A soma por bloco continua em série, então o resultado não depende do número de threads. A sequência aleatória mudou: a CCS difere da versão anterior dentro do erro estatístico ([seção 19](relatorio_correcoes.md#19-item-p10-números-aleatórios-por-contador-philox)) |

**Atenção ao comparar versões:** as trajetórias com várias colisões são caóticas. No
10_4avt com 8 trajetórias, perturbar a orientação em 1e-12 muda a CCS em 7 %. Qualquer
mudança de arredondamento pode mudar algumas trajetórias, então comparações entre
versões precisam de trajetórias suficientes para que a diferença fique abaixo do erro
estatístico.

Os ganhos ainda não medidos são estimativas a confirmar com perfilamento. O corte do P4 muda a
aproximação numérica; ele foi validado contra a soma exata e é opcional (o padrão continua a soma exata).
