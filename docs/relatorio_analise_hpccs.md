# Relatório de análise do código HPCCS (`src/`)

**Escopo:** análise estática de todos os arquivos em `src/` (e dos headers e arquivos de configuração que eles usam), feita no branch `robustness`. **Nenhum código foi alterado.** O código também foi compilado com `-Wall -Wextra` numa pasta temporária, fora do repositório, para conferir os avisos do compilador.

Uma explicação de cada item em linguagem direta, com a situação atual, está em [explicacao_itens_analise.md](explicacao_itens_analise.md).

**Classificação de severidade usada:**

| Nível | Significado |
|---|---|
| **Crítico** | Pode produzir um resultado físico errado sem aviso em casos de uso normais. |
| **Alto** | Produz resultado errado ou falha em entradas comuns, ou desvia do método de referência (MOBCAL) de forma que afeta o valor de CCS. |
| **Médio** | Robustez, casos de borda, comportamento não documentado. |
| **Baixo** | Qualidade de código, legibilidade, avisos. |

---

## 1. Resumo executivo

| # | Problema | Severidade | Onde |
|---|---|---|---|
| 1.1 | Massa do gás (`m1`) e `dipol` calculados **antes** de ler o `config.in`: com N₂ o programa usa a massa do He | **Crítico** — ✅ corrigido | [hpccs.cpp:40-56](../src/hpccs.cpp#L40-L56) |
| 1.2 | Na integração Monte Carlo, a posição inicial da trajetória não considera a extensão da molécula (`ymin = ymax = 0`) | Médio *(era Alto; revisado após testes)* — ✅ corrigido | [gsang.cpp:79-120](../src/gsang.cpp#L79-L120), [gsang.cpp:330-382](../src/gsang.cpp#L330-L382) |
| 1.3 | Trajetórias que não conservam energia são contadas, mas **continuam entrando na média**; `ifailc` nunca é incrementado | **Alto** — ✅ corrigido | [gsang.cpp:267-282](../src/gsang.cpp#L267-L282), [mobil2.cpp:353](../src/mobil2.cpp#L353) |
| 1.4 | Trajetórias "perdidas" (mais de 30000 passos) recebem ângulo π/2 e não são contadas como perdidas | **Alto** — ✅ corrigido | [gsang.cpp:153](../src/gsang.cpp#L153) (e mais 7 lugares) |
| 1.5 | Leitura do PQR por espaços, com `chainId` lido como `int`: um PQR com letra de cadeia gera coordenadas lixo sem aviso | **Alto** — ✅ corrigido | [fhandler.cpp:129](../src/fhandler.cpp#L129) |
| 1.6 | Átomo não encontrado na tabela LJ fica com massa e parâmetros **não inicializados**; íons como `NA`, `CL`, `ZN`, `FE` e `CA` são truncados para N, C, Z, F e C | **Alto** — ✅ corrigido | [fhandler.cpp:131-152](../src/fhandler.cpp#L131-L152) |
| 1.7 | O valor-padrão dos parâmetros descrito no README não está implementado | Médio — ✅ corrigido | [fhandler.cpp:59-67](../src/fhandler.cpp#L59-L67) |
| 1.8 | Acesso fora dos limites de `cosx[2500]` | Médio — ✅ corrigido | [mobil2.cpp:44](../src/mobil2.cpp#L44), [mobil2.cpp:193](../src/mobil2.cpp#L193) |
| 1.9 | Força no modelo de N₂ não é o gradiente exato do potencial (média de Boltzmann), e `kT` está fixo em 500 K | Médio — ✅ corrigido como opção (campo 8 do `config.in`; padrão MOBCAL inalterado) | [potentialN2.cpp:502](../src/potentialN2.cpp#L502), [potentialN2.cpp:640-662](../src/potentialN2.cpp#L640-L662) |
| 1.10 | Molécula cujo átomo mais distante fica exatamente sobre o eixo x: `acos(0/0)` gera NaN na orientação e a CCS sai absurda, sem aviso | **Alto** *(era Médio, dentro de 2.8; revisado após testes)* — ✅ corrigido | [mobil2.cpp:90-92](../src/mobil2.cpp#L90-L92) |
| 1.11 | Elementos sem parâmetros LJ nas tabelas (ε = σ = 0): o gás cai na atração da carga e a energia não é conservada | **Alto** *(novo, encontrado nos testes)* — 🟡 parcialmente corrigido: **P em He corrigido** (valores do Si); Cl, K, Ca, Mg, Mn, Zn, Cu, Ni, Co, Se, Br, I, Cd e Hg continuam com 0 nas duas tabelas (com aviso) | `config/AtomsMLJHe.csv`, `config/AtomsMLJN2.csv` |
| P1 | `new`/`delete` dentro da função de potencial (chamada milhões de vezes) | **Desempenho** — ✅ feito: resultado idêntico, He 5 a 14 % mais rápido, N₂ sem mudança | [potentialHe.cpp:134](../src/potentialHe.cpp#L134) |
| P2 | No N₂, os termos que dependem só do centro da molécula são recalculados 6 vezes por átomo | **Desempenho** — ✅ feito: N₂ cerca de 4× mais rápido, CCS igual em todos os algarismos impressos | [potentialN2.cpp:511-638](../src/potentialN2.cpp#L511-L638) |
| P3 | Rotação da molécula inteira (com `acos`, `cos` e `sin` por átomo) a cada trajetória | Desempenho — ✅ P3-A feito (rotação por matriz, precisa até 1e-15); ✅ P3-B feito com o P4: a molécula não gira mais, cada trajetória carrega só a matriz R | [molframe.cpp](../src/molframe.cpp), [rotate.cpp](../src/rotate.cpp) |
| P4 | Potencial O(N) sem raio de corte nem estrutura espacial | **Desempenho** — ✅ feito: laços exatos vetorizados (padrão) e corte opcional com octree e multipolos (campo 9 do `config.in`), ganho em moléculas grandes | `potentialHe.cpp`, `potentialN2.cpp` |
| P5 | Laço exato do He vetorizado só com `-ffast-math`; `fmin`/`fmax` e `#pragma vector aligned` nos laços | Desempenho — ✅ feito: He com a mesma velocidade com ou sem `-ffast-math`, arrays alinhados em 64 bytes (até ~7 %) | `potentialHe.cpp`, `molframe.hpp` |
| P6 | Potencial em outro arquivo (sem inlining) e teste do gás a cada passo | Desempenho — ✅ feito: templates por gás; LTO opcional e PGO descartado (ganho < 1 %) | `diffeq_deriv.cpp`, makefiles |
| P7 | Busca da posição inicial passo a passo | Desempenho — avaliado, não implementado: < 1 % das avaliações do potencial | `gsang.cpp` |
| P8 | Busca de `b2max` serial, começando em b = 0 | **Desempenho** — ✅ feito: início em rmax e lotes paralelos, resultado idêntico; 10_4avt de 7 a 12× mais rápido | `mobil2.cpp` |
| P10 | Números aleatórios e resultados guardados por trajetória (76 bytes cada) | Memória — ✅ feito: Philox por contador dentro do laço, 9 bytes por trajetória; CCS dentro do erro estatístico da versão anterior | `mobil2.cpp`, `philox.hpp` |

**Revisão de severidades:** as severidades dos itens 1.2 e 1.10 foram revisadas, e o item 1.11 foi acrescentado, depois dos testes registrados no [relatório de correções](relatorio_correcoes.md). Os itens 1.1 a 1.8 e 1.10 já foram corrigidos, o 1.9 ganhou um modelo consistente opcional (o padrão continua o do MOBCAL), e o 1.11 foi corrigido em parte (P em He); os números de linha citados neste relatório referem-se ao código original (commit `cbfaa56`).

---

## 2. Problemas de correção física e numérica

### 2.1 [Crítico] Constantes do gás calculadas antes de o gás ser lido

> **Situação: corrigido.** A configuração passou a ser lida antes do cálculo de `m1` e `dipol`, e um valor de `gas` diferente de 1 ou 2 agora gera erro. Detalhes no [relatório de correções](relatorio_correcoes.md#1-correção-do-item-11-constantes-do-gás).

Em [hpccs.cpp:40-50](../src/hpccs.cpp#L40-L50), `dipol` e `m1` são definidos com base em `gas`. Porém `gas` só é lido de `config/config.in` dentro de `fcoordinates()`, chamado depois, na [linha 56](../src/hpccs.cpp#L56). Como `gas` é uma variável global com valor inicial 0, o programa **sempre entra no ramo do hélio**: `m1 = 4.0026` e a polarizabilidade é a do He.

**Consequências quando `gas = 2` (N₂):**
- `mu` (massa reduzida) e `mconst` são calculados com a massa do He.
- A **mobilidade** (`mob`, "Average TM mobility") sai errada, por dois motivos: o fator `sqrt(1/m1 + 1/m2)` em `mconst` e o fator de correção de segunda ordem `f`, que depende de `m1/m2` ([mobil2.cpp:404-409](../src/mobil2.cpp#L404-L409)).
- A **CCS** é pouco afetada, porque a integração é feita em energia reduzida (`e0 = g*² · eo` não depende de `mu`). Mesmo assim, o passo de tempo (`dt1` depende de `v`) e a dinâmica numérica mudam, então a CCS pode variar um pouco.
- `dipol` não é usado no potencial de N₂, que tem a própria polarizabilidade, então esse erro específico não afeta o N₂.

**Melhoria:** ler a configuração antes de calcular as constantes, ou separar a leitura do `config.in` de `fcoordinates()`. Também vale imprimir no `output.out` o gás, `m1`, `m2` e a temperatura usados, para conferir.

**Ganho esperado:** mobilidade correta para N₂. É o item mais importante do relatório, porque o resultado sai errado sem nenhum aviso.

---

### 2.2 [Médio] Posição inicial da trajetória no Monte Carlo ignora a extensão da molécula

> **Revisão após testes:** severidade rebaixada de **Alto** para **Médio**. Na ubiquitina (com carga +4 e com cargas zeradas) nenhuma trajetória chegou ao ramo com o erro, e a CCS ficou idêntica antes e depois da correção: a soma do LJ sobre mais de mil átomos já passa o limiar em `y = 1 Å`. O viés aparece em moléculas pequenas, alongadas ou pouco carregadas: num bastão neutro de 30 carbonos (cerca de 90 Å), a CCS em He subiu **21%** com a correção (2,7% em N₂). **Situação: corrigido**; detalhes no [relatório de correções](relatorio_correcoes.md#2-correção-do-item-12-posição-inicial-das-trajetórias-com-contador-de-não-iniciadas).

Na versão "rotacionada" de `gsangHe` e `gsangN2`, usada em **todas** as trajetórias de Monte Carlo ([gsang.cpp:79-86](../src/gsang.cpp#L79-L86) e [gsang.cpp:330-337](../src/gsang.cpp#L330-L337)), `ymin` e `ymax` ficam fixos em 0. Na versão não rotacionada, usada só no cálculo de `b2max`, eles são calculados corretamente a partir das coordenadas dos átomos ([gsang.cpp:591-603](../src/gsang.cpp#L591-L603)), como no MOBCAL original.

**Efeito:**
- A busca começa em `y = +1 Å`. Se lá `|pot/e0| > sw1`, o código sobe de 10 em 10 Å e depois desce até o limiar, o que funciona.
- Se em `y = +1 Å` o potencial for pequeno, o código só testa `y = 0` e `y = −1 Å` (`iymin = −1`) e devolve `ang = 0` ("trajectory not started"). A trajetória nunca chega a varrer a região onde a molécula realmente está, por exemplo átomos em `y = +15 Å` ou `y = −20 Å` depois da rotação aleatória.
- Isso **subestima a CCS** quando o termo de longo alcance (íon–dipolo induzido) é fraco: íons pouco carregados, moléculas alongadas e parâmetros de impacto perto de `b2max`.
- A mensagem é impressa com `cout` dentro da região paralela do OpenMP, o que deixa a saída intercalada e lenta.

**Melhoria:** calcular `ymin` e `ymax` a partir de `fy[]` já rotacionado, como na versão não rotacionada. Além disso, contar as trajetórias "não iniciadas" num contador próprio em vez de imprimir uma linha para cada.

**Ganho esperado:** comportamento igual ao do MOBCAL e eliminação de um viés sistemático para baixo na CCS. O tamanho do viés depende do sistema e precisa ser medido comparando antes e depois.

---

### 2.3 [Alto] Trajetórias com falha de conservação de energia entram na média

> **Situação: corrigido.** Uma trajetória que não conserva energia é repetida com os mesmos `b` e orientação e passo de tempo menor (`dt/2`, depois `dt/4`). Se ainda falhar, é excluída e o bloco dela é renormalizado. O limite de falhas passou a ser uma fração: aviso acima de 1%, erro acima de 5%. Essa abordagem foi preferida à do MOBCAL (sortear novos `b` e orientação), porque não descarta justamente as colisões fortes. Sem falhas o resultado é idêntico bit a bit; com o passo 4× maior que o normal, todas as falhas foram recuperadas e a CCS ficou a 0,1% da referência. Detalhes no [relatório de correções](relatorio_correcoes.md#4-correção-dos-itens-13-e-14-trajetórias-com-falha-de-energia-e-no-limite-de-passos).

Em [gsang.cpp:267-282](../src/gsang.cpp#L267-L282), quando `erat` está fora de [0.99, 1.01], o código incrementa `trajlost` mas **devolve o ângulo calculado do mesmo jeito**, e esse ângulo entra na integral de Ω(1,1). No MOBCAL, uma trajetória que falha é descartada e refeita com novos números aleatórios, até um limite de `ifail` falhas.

Além disso, `ifailc` nunca é incrementado em nenhum lugar, então a verificação `if(ifailc < ifail)` em [mobil2.cpp:353](../src/mobil2.cpp#L353) é sempre verdadeira e não tem efeito. Também não é reiniciada entre amostras.

**Melhoria:**
1. Devolver também `erat` (ou um status) de `gsang*`.
2. Rejeitar as trajetórias que falham e reamostrar, ou pelo menos excluí-las e renormalizar.
3. Abortar ou avisar quando a fração de falhas passar de um limite.

**Ganho esperado:** a CCS deixa de ser contaminada por trajetórias numericamente inválidas, e a porcentagem de "lost trajectories" passa a ter significado físico.

---

### 2.4 [Alto] Trajetórias que estouram o limite de passos não são contabilizadas

> **Situação: corrigido.** No limite de passos, o ângulo π/2 (convenção do MOBCAL) só é aceito se a energia for conservada; caso contrário, a trajetória é tratada como falha de energia (item 2.3). Essas trajetórias têm agora um contador próprio, impresso no output. O contador de trajetórias perdidas passou a contar só o Monte Carlo: no bastão de teste em He, 7 das 9 "lost" da versão anterior vinham da busca de `b2max`. Um teste com o limite de passos reduzido mostrou que a convenção π/2 pode mudar muito a CCS (+47% na ubiquitina com 103 trajetórias no limite), então um valor alto nesse contador merece atenção. Detalhes no [relatório de correções](relatorio_correcoes.md#4-correção-dos-itens-13-e-14-trajetórias-com-falha-de-energia-e-no-limite-de-passos).

Quando `ns > 29999` (8 lugares em `gsang.cpp`, por exemplo a [linha 153](../src/gsang.cpp#L153)), o código devolve `ang = π/2` **sem** testar `erat` e **sem** incrementar `trajlost`. Assim, uma trajetória "orbitante" contribui `1 − cos(π/2) = 1` para Ω(1,1) e não aparece na estatística final.

Além disso, o cálculo de `b2max` usa as versões não rotacionadas, que também incrementam `trajlost`. Como `trajlost = 0` é feito **antes** do cálculo de `b2max` ([mobil2.cpp:55](../src/mobil2.cpp#L55)), essas falhas são somadas à porcentagem de trajetórias Monte Carlo perdidas, que fica inflada.

**Melhoria:** usar contadores separados (falhas de energia, limite de passos, "não iniciadas", falhas durante o `b2max`), reportar cada um e zerar o contador do Monte Carlo logo antes do laço paralelo.

---

### 2.5 [Alto] Leitura do arquivo PQR frágil

> **Situação: corrigido.** Os campos `x y z carga raio` passaram a ser lidos pelo fim da linha, com validação numérica; `HETATM` é aceito; com vários modelos só o primeiro é usado, com aviso; erros de leitura têm mensagem com o número da linha. O problema foi confirmado antes da correção: a ubiquitina só com a letra da cadeia acrescentada dava **176 Å² em vez de 1047 Å²**, sem aviso. Depois da correção, todas as variações de formato testadas dão 1047.412 Å². O cálculo de uma CCS por modelo continua pendente. Detalhes no [relatório de correções](relatorio_correcoes.md#5-correção-dos-itens-15-e-16-leitura-do-pqr-e-identificação-do-elemento).

Em [fhandler.cpp:129](../src/fhandler.cpp#L129):

```cpp
sstream >> recordName >> serial >> atomName >> residueName >> chainId >> x >> y >> z >> charges >> radius;
```

- `chainId` é um `int`. Num PQR padrão do PDB2PQR, com cadeia (`ATOM 1 N MET A 1 ...`), a leitura de `A` como `int` falha, o stream entra em estado de erro e **`x`, `y`, `z` e `charges` mantêm os valores da linha anterior**, ou valores não inicializados na primeira linha. O resultado é uma geometria e cargas erradas, sem nenhum aviso. O arquivo de exemplo em `pqr_files/` não tem cadeia, por isso funciona.
- Campos colados (coordenadas negativas grandes como `-100.123-200.456`, que o formato de colunas fixas permite) quebram a leitura por espaços.
- `HETATM` é ignorado: ligantes, íons metálicos e cofatores somem do cálculo, e a massa e a carga total ficam erradas.
- Registros `MODEL`/`ENDMDL` são ignorados: um arquivo com várias conformações vira **uma única molécula sobreposta**. O parâmetro "Number of Conformations" é lido ([fhandler.cpp:64](../src/fhandler.cpp#L64)) mas nunca usado, e `samples = 1` está fixo no código ([hpccs.cpp:33](../src/hpccs.cpp#L33)).

**Melhoria:** verificar o estado do stream depois de cada linha e abortar com a linha problemática; ler `chainId` como `string` ou detectar se a coluna existe; aceitar `HETATM`; tratar `MODEL`/`ENDMDL` para várias conformações; relatar o número de átomos lidos e a carga total.

---

### 2.6 [Alto] Mapeamento de nome de átomo para parâmetros LJ

> **Situação: corrigido.** O elemento é identificado por 4 regras em ordem (maiúscula e minúscula explícitas; nome igual ao do resíduo para íons; lista de elementos de duas letras em `HETATM`; primeira letra). Elemento ausente da tabela gera erro listando os átomos. A tabela passou a ser dinâmica. O programa imprime a composição por elemento. Íons (`NA`, `CL`, `CA`, `ZN`, `K`, `MG`), heme, halogênios em ligantes e resíduos modificados foram testados. Detalhes no [relatório de correções](relatorio_correcoes.md#5-correção-dos-itens-15-e-16-leitura-do-pqr-e-identificação-do-elemento).

Em [fhandler.cpp:131-152](../src/fhandler.cpp#L131-L152):

- A regra "se o 2º caractere for maiúsculo, usa só o 1º" faz `CA` (Cα) virar C, o que está correto para proteínas. Mas também faz `NA` virar N, `CL` virar C, `ZN` virar Z (inexistente), `FE` virar F, `MG` virar M (inexistente) e `CA` (cálcio) virar C. **Íons e metais recebem os parâmetros errados.** O correto seria usar a coluna de elemento ou o nome do resíduo.
- Se nenhum elemento da tabela corresponder, `xmass`, `eox4`, `ro6lj` etc. **ficam com lixo de memória**, porque `new double[size]` não inicializa. Isso afeta o centro de massa, `m2`, a mobilidade e o potencial, sem aviso.
- A tabela tem tamanho fixo (`atomsMLJCount = 110`, [fhandler.cpp:41](../src/fhandler.cpp#L41)): um CSV com mais de 110 linhas escreve fora do array.
- `romax` é o maior σ entre os átomos **encontrados**, e é usado como critério de fim de trajetória.

**Melhoria:** usar a coluna de elemento ou um dicionário de nomes; inicializar os arrays com zero e **abortar** se algum átomo não for reconhecido, listando os nomes; usar `std::vector` ou `std::unordered_map` para a tabela.

#### 2.6.1 [Alto] Elementos sem parâmetros LJ nas tabelas

> **Item novo**, encontrado durante os testes da correção do 2.6. **Situação: parcialmente corrigido (2026-12-23).** O P da tabela de He recebeu os parâmetros do Si. Os outros elementos continuam sem parâmetros, e o programa avisa quando eles aparecem. Detalhes no [relatório de correções](relatorio_correcoes.md#8-correção-parcial-do-item-261-p-na-tabela-de-he).

Várias linhas de `config/AtomsMLJHe.csv` e `config/AtomsMLJN2.csv` tinham ε = σ = 0 (situação no commit `cbfaa56`):

| Tabela | Elementos de interesse com ε = σ = 0 | Situação em 2026-12-23 |
|---|---|---|
| He | **P**, Cl, K, Ca, Mg, Mn, Zn, Cu, Ni, Co, Se, Br, I, Cd, Hg | **P corrigido** (1.35 meV / 3.5 Å, valores do Si); os demais continuam com 0 |
| N₂ | Cl, K, Ca, Mg, Mn, Zn, Cu, Ni, Co, Se, Br, I, Cd, Hg | sem mudança (o P do N₂ já tinha valor, vindo do `mobcal_N2.f`) |

Um átomo desses fica **sem repulsão de curto alcance**: interage com o gás só pela carga, pelo termo íon–dipolo induzido, que é atrativo e cresce como r⁻⁴. Nada impede o gás de chegar arbitrariamente perto, e a integração perde a conservação de energia. Átomos neutros desses elementos ficam simplesmente invisíveis para o gás.

Num teste com a ubiquitina mais 6 íons (Na, Cl, Ca, Zn, K, Mg), 2,5% das trajetórias em He foram excluídas por falha de energia, e em N₂ **11,9% falharam e o programa abortou**. Antes da correção do item 2.3, esse caso teria produzido uma CCS sem aviso.

O caso mais relevante era **P na tabela de He**: afeta qualquer ácido nucleico, fosfolipídio ou resíduo fosforilado. O commit `aa1e59d` tinha atualizado Si e P só na tabela de N₂. Nenhuma versão do MOBCAL para He tem P (no `mobcal.f` original ele não existe, e nas versões modificadas o bloco `c phosphorous` está vazio). Por isso foram usados os valores do Si, a mesma convenção que o MOBCAL usa para S e Fe.

**Melhoria (restante):** definir ε e σ para os demais elementos a partir da literatura, por exemplo os parâmetros de outros programas de CCS (IMoS, Collidoscope) ou regras de combinação a partir de um campo de força. Já existem tabelas alternativas com UFF e DREIDING para quase todos os elementos (`config/AtomsMLJ*_UFF.csv`, `*_DREIDING.csv`, `*_UFFnativo.csv`), descritas em [relatorio_potenciais_LJ.md](relatorio_potenciais_LJ.md). Elas aumentam a CCS em 5 a 15 %, então só devem virar padrão depois de recalibradas contra experimentos. Enquanto isso, o programa imprime um aviso para cada elemento sem parâmetros presente na molécula.

---

### 2.7 [Médio] Valores-padrão descritos no README não estão implementados

> **Situação: corrigido (2026-12-23).** O `config.in` agora é lido e validado por `readConfig` ([fhandler.cpp:207](../src/fhandler.cpp#L207)). Os padrões documentados são aplicados, os erros param o programa com mensagem clara, e os valores usados são impressos e gravados no `output.out`. O README e o `config/Readme.txt` foram corrigidos (sem CO₂; `ipr` e número de conformações documentados como não usados). Detalhes e testes no [relatório de correções](relatorio_correcoes.md#9-correção-do-item-17-27-leitura-e-validação-do-configin). A parte do `gas` já tinha sido corrigida antes (seção 1 do relatório de correções).

O README diz que `itn`, `inp`, `imp`, `ipr` e a temperatura têm valores-padrão (10, 20, 500, 1000, 300 K) quando ausentes ou menores que 1. Não existe essa lógica no código ([fhandler.cpp:59-67](../src/fhandler.cpp#L59-L67)). Com `config.in` ausente ou incompleto:
- `itn`, `inp` e `imp` ficam em 0, e `percent` divide por zero ([hpccs.cpp:78](../src/hpccs.cpp#L78)).
- `gas = 0`: nenhum dos ramos `gas == 1` ou `gas == 2` em [mobil2.cpp:303-317](../src/mobil2.cpp#L303-L317) é executado, então CCS = 0 e mobilidade = ∞. Em `deriv` ([diffeq_deriv.cpp:371-372](../src/diffeq_deriv.cpp#L371-L372)) o potencial e as forças ficam não inicializados.
- `ipr` é lido mas não é usado.

**Melhoria (feita):** validar todos os parâmetros, aplicar os valores-padrão documentados e abortar com mensagem clara se `gas` não for 1 ou 2.

Durante a correção apareceu um problema a mais: o código lia **todas** as linhas do arquivo e ficava com a **última**. Uma segunda linha no `config.in` substituía a primeira sem aviso (no teste, o cálculo passou a usar N₂ a 7 K com 60 trajetórias).

---

### 2.8 [Médio] Cálculo de `b2max`

- **Estouro de array:** `cosx` tem 2500 posições ([mobil2.cpp:44](../src/mobil2.cpp#L44)), mas o teste é `ibst > 2500`, então `cosx[2500]` é acessado. A mensagem também diz "greater than 500". **✅ Corrigido (2026-12-23):** o `cosx` virou um `std::vector` com tamanho mínimo de 2500 que cresce com o tamanho da molécula (b até 3·(rmax + romax)). O índice é testado **antes** de cada escrita, e a mensagem de erro informa a velocidade, o b alcançado e o tamanho da molécula. Os dois blocos iguais (He e N₂) foram unidos num só. Detalhes no [relatório de correções](relatorio_correcoes.md#10-correção-do-item-18-limite-do-array-cosx-na-busca-de-b2max).
- **`rmaxx` nunca é calculado** (fica 0, [mobil2.cpp:72](../src/mobil2.cpp#L72)). No MOBCAL ele vem do perfil de potencial ao longo dos eixos. Aqui a busca da maior velocidade sempre começa em `ibst = 0`. Não muda o resultado, mas gasta várias trajetórias a mais.
- **Valores `cosx` de outra velocidade:** quando `ibst` começa em `b2max[ig+1]/dbst2 − 6`, o teste usa `cosx[ibst-1..ibst-4]`, que foram calculados para a velocidade anterior. Isso foi herdado do MOBCAL, mas pode fazer `b2max` parar cedo demais em algumas velocidades.
- `int()` trunca, enquanto o MOBCAL usa `nint` (arredonda).
- Se `mobil2()` retornar 1 (falha em `b2max`) ou 0 depois de "Problem orientating along x axis", `main` ignora o retorno e imprime `mob = 0`, `1/mob = inf` e a CCS do lixo anterior. **✅ Corrigido** junto com o item 2.8.1: a falha de orientação retorna 2 e o `main` aborta com mensagem quando o retorno não é 0.
- O caso de divisão por zero na orientação (`rzy = 0`) foi separado na subseção 2.8.1, com severidade maior.

**Melhoria:** ~~corrigir o limite do array~~ (feito), calcular `rmaxx` e recalcular os 5 pontos do teste para cada velocidade. (O tratamento dos códigos de retorno já foi feito.)

#### 2.8.1 [Alto] Molécula alinhada com o eixo x gera NaN na orientação

> **Revisão após testes:** severidade elevada de **Médio** para **Alto**. Antes era só um tópico de 2.8.
>
> **Situação: corrigido.** `rzy` e `rxy` são testados antes da divisão (rotação nula quando são 0), o argumento do `acos` é limitado a [−1, 1], a verificação de orientação passou a detectar NaN e a falha retorna um código de erro que o `main` trata. O bastão sobre o eixo x passou de 3,7 Å² para 277 Å² (339 Å² com 40 000 trajetórias, igual às outras orientações dentro do erro estatístico); a ubiquitina ficou idêntica. Detalhes no [relatório de correções](relatorio_correcoes.md#3-correção-do-item-281-molécula-alinhada-com-o-eixo-x).

Em [mobil2.cpp:90-92](../src/mobil2.cpp#L90-L92), a orientação da molécula calcula `rzy = sqrt(oy² + oz²)` para o átomo mais distante do centro de massa e depois `acos(oz / rzy)`. Se esse átomo estiver exatamente sobre o eixo x, `rzy = 0` e o resultado é `acos(0/0) = NaN`, que se espalha pela orientação.

A verificação "Problem orientating along x axis" **não detecta** o caso, porque toda comparação com NaN dá falso. O programa termina normalmente e reporta uma CCS sem sentido. Num teste com um bastão de 30 carbonos sobre o eixo x, a CCS saiu **3,7 Å²**; o mesmo bastão na diagonal deu 336 a 406 Å² (ver o [relatório de correções](relatorio_correcoes.md#3-correção-do-item-281-molécula-alinhada-com-o-eixo-x)).

É raro em estruturas experimentais, mas possível em geometrias geradas, simétricas ou já alinhadas por outro programa.

**Melhoria:** se `rzy` for zero ou muito pequeno, pular a primeira rotação, porque o átomo já está no plano certo. Testar `rzy` **antes** da divisão, em vez de procurar NaN depois: com `-ffast-math`, o compilador pode remover verificações com `std::isnan`. Também vale abortar com mensagem se a orientação falhar, e fazer `main` tratar o código de retorno de `mobil2()`.

---

### 2.9 [Médio] Modelo de N₂

> **Situação: corrigido como opção (2026-12-23).** O `config.in` aceita um 8º campo opcional: 0 (padrão) mantém o modelo do MOBCAL; 1 usa o potencial consistente `V = −kT·ln[(1/3) Σ exp(−Vᵢ/kT)]` com kT = 500 K; 2 usa o mesmo potencial com kT = k·T do `config.in`. A força não mudou: é o gradiente exato desse potencial. Nos testes, o modelo do MOBCAL não causou falhas com kT = 500 K (desvio de energia máximo de cerca de 3e-5); o modo 1 dá a mesma CCS e reduz a mediana do desvio de energia de 40 a 200 vezes. Com kT forçado a 30 K, o modo 0 teve falhas de energia e o modo 1 não. O padrão só deve mudar depois de comparar com CCS experimentais em N₂. Detalhes no [relatório de correções](relatorio_correcoes.md#11-correção-do-item-19-modelo-de-n₂-força-consistente-e-kt) e explicação no [documento de explicações](explicacao_itens_analise.md#19-modelo-de-n₂-força-e-temperatura).

Em [potentialN2.cpp](../src/potentialN2.cpp), o modelo segue o MOBCAL-N₂ (Kim et al.), com 3 orientações e média de Boltzmann:

- **Força não conservativa:** o potencial efetivo é `V = Σ wᵢ Vᵢ` com `wᵢ = exp(−Vᵢ/kT)/Z`, mas a força é `−Σ wᵢ ∇Vᵢ` ([linhas 640-662](../src/potentialN2.cpp#L640-L662)). Falta o termo `−Σ Vᵢ ∇wᵢ`. Isso viola a conservação de energia e contribui para as falhas de `erat` (ver 2.3). Com a correção do 2.3 essas falhas são repetidas com passo menor, mas uma força não conservativa pode continuar falhando mesmo com passo pequeno; o contador de trajetórias excluídas mostra se isso acontece. O mais consistente é usar `V_eff = −kT·ln Σ exp(−Vᵢ/kT)`, cujo gradiente exato é `Σ wᵢ ∇Vᵢ`.
- **`xkT = 500 K` fixo** ([linha 502](../src/potentialN2.cpp#L502)), sem relação com a temperatura do `config.in`. Se for intencional (é o valor do MOBCAL-N₂), deve ser documentado ou parametrizado.
- `dipolxx = dipolzz`: a polarizabilidade é tratada como isotrópica, embora o código esteja preparado para anisotropia.
- Só 3 orientações (eixos x, y e z) representam a rotação do N₂. Essa aproximação vem do método e deve ser documentada.

---

### 2.10 [Médio] Estatística e reprodutibilidade

- **Sementes fixas** (hoje a chave do Philox, [mobil2.cpp:278](../src/mobil2.cpp#L278), item P10): toda execução dá exatamente o mesmo resultado. Não é possível estimar a variabilidade entre execuções nem fazer réplicas independentes. **Melhoria:** semente configurável, impressa no output.
- `sdevpc` é o **desvio-padrão** de Ω(1,1) entre os `itn` ciclos, não o **erro-padrão da média** (σ/√itn). Isso vem do MOBCAL, mas o rótulo pode induzir a interpretação errada. **Melhoria:** reportar os dois.
- **`-ffast-math`** no Makefile: permite reordenar somas (o resultado varia entre compiladores e versões) e assume que não existem NaN nem Inf. Mas o código pode gerar NaN (`acos` com argumento um pouco acima de 1 em [gsang.cpp:260](../src/gsang.cpp#L260), `rzy = 0`) e Inf (r⁻¹² com r muito pequeno na busca inicial), e com `-ffast-math` os testes de NaN podem ser eliminados. **Melhoria:** limitar o argumento de `acos` a [−1, 1] e avaliar `-O3 -march=native` sem `-ffast-math`, ou com `-fno-finite-math-only`.
- Conversões `float(...)` e `sqrt(float(i))` ([mobil2.cpp:139-148](../src/mobil2.cpp#L139-L148)) fazem os pesos da integral de velocidade em precisão simples (cerca de 1e-7 relativo). O efeito é pequeno, mas é desnecessário.
- `itn * inp * imp` em `int` pode estourar para valores grandes.

---

### 2.11 [Baixo] Qualidade de código e robustez geral

- `argv[1]` é usado sem verificar `argc`: o programa trava se for executado sem argumento.
- Se o PQR não abrir (`status = 1`), o programa termina em silêncio, sem mensagem de erro. **✅ Corrigido** junto com o item 2.5: agora há mensagem e código de saída 1.
- Os caminhos `config/...` e `output.out` são relativos ao diretório atual. O README já avisa, mas uma opção de linha de comando ou uma variável de ambiente resolveria.
- `__attribute__((aligned(16)))` aplicado a **ponteiros** alinha o ponteiro, não os dados apontados ([molecule.hpp](../headers/molecule.hpp)). Os `new double[]` não têm alinhamento garantido além de 16 bytes.
- `#pragma vector aligned` é exclusivo do compilador Intel. Em [mobil2.cpp:115](../src/mobil2.cpp#L115) está fora do `#if`, e o GCC avisa "unknown pragma".
- Variáveis não usadas (`q1st`, `q2st`, `hold2`, `ddd`, `irn`, `ipr` e várias em `potentialN2.cpp`), apontadas pelo `-Wall`.
- Muito código duplicado: `gsangHe` e `gsangN2` (versões rotacionada e não rotacionada) são quase idênticas, cerca de 1000 linhas, e o mesmo vale para as 4 variantes de `dljpot*` e as 2 de `diffeq`. Qualquer correção (como as dos itens 2.2 a 2.4) precisa ser repetida em 4 lugares, e isso já gerou divergências, por exemplo a chamada duplicada de `dljpotN2` em [gsang.cpp:379](../src/gsang.cpp#L379), que não existe na versão He.
- Variáveis globais mutáveis (`hvar`, `hcvar`, `theta`, `phi`, `agamma`, `trajlost`) dificultam o paralelismo e os testes.
- O texto do output cita "Zanotto et al. (2017) submitted"; o artigo já foi publicado (JCC 2018, DOI 10.1002/jcc.25199).

---

## 3. Oportunidades de aceleração

O custo é dominado por: número de trajetórias (`itn·inp·imp`) × passos por trajetória (centenas a milhares) × avaliações de potencial por passo (cerca de 2 no Adams-Moulton e cerca de 10 no Runge-Kutta-Gill inicial) × **N átomos**. Toda otimização no laço interno do potencial é multiplicada por esse fator. Os ganhos estimados abaixo são **ordens de grandeza a confirmar com perfilamento** (`perf`, `gprof` ou VTune), não medições.

### P1. Remover alocação dinâmica do laço quente (ganho alto, esforço baixo)

> **Situação: feito (2026-12-23).** A menor distância passou a ser calculada no próprio laço do potencial de He, e `fx`, `fy` e `fz` viraram buffers por thread. O `output.out` ficou idêntico em 24 de 24 testes. O ganho medido foi de 5 a 14 % em He e nenhum em N₂, menor do que o estimado aqui. Detalhes no [relatório de correções](relatorio_correcoes.md#12-item-p1-alocação-de-memória-no-laço-do-potencial).

- [potentialHe.cpp:134](../src/potentialHe.cpp#L134) e [potentialHe.cpp:218](../src/potentialHe.cpp#L218) fazem `rxyz_vec = new double[numberOfAtoms]` **a cada avaliação do potencial**, só para calcular a distância mínima num segundo laço. Com OpenMP, o `malloc` global também gera disputa entre threads.
  **Melhoria:** calcular `r2min = min(r2min, r2)` no próprio laço e fazer um único `sqrt` no final. Isso elimina a alocação, o segundo laço e N acessos à memória.
- [gsang.cpp:51-53](../src/gsang.cpp#L51-L53) e [gsang.cpp:304-306](../src/gsang.cpp#L304-L306) alocam e liberam `fx`, `fy` e `fz` a cada trajetória.
  **Melhoria:** um buffer por thread, alocado uma vez fora do laço paralelo.

### P2. Eliminar trabalho redundante no potencial de N₂ (ganho alto: cerca de 2 a 3× no N₂)

> **Situação: feito (2026-12-23).** Um único laço sobre os átomos, termos de centro calculados uma vez, posições dos 6 sítios numa tabela, potências de 1/r por multiplicação e as 4 variantes num núcleo comum. Potencial e força iguais à versão anterior até o arredondamento (≤ 1.5e-11 kT); `output.out` igual em 12 de 12 testes; N₂ de 3.6 a 4.5× mais rápido. Detalhes no [relatório de correções](relatorio_correcoes.md#13-item-p2-trabalho-redundante-no-potencial-de-n₂).

Em [potentialN2.cpp:511-638](../src/potentialN2.cpp#L511-L638), o laço sobre átomos fica dentro de `isamp` (3) × `ibatom` (2), ou seja, 6 passagens por átomo. Mas os termos de **centro** (`rxyz_center`, `rx/ry/rz`, `sum1..sum6`, `qpol` do centro) **não dependem de `isamp` nem de `ibatom`**: são calculados 6 vezes, quando bastaria uma.
- Calcular os termos de centro uma vez e as contribuições dos dois átomos de N (para as 3 orientações) no mesmo laço: um único laço sobre átomos com 6 posições de N.
- Tirar os `if (isamp == …)` de dentro do laço sobre átomos.
- `const_k = charge·e²/(4πε₀)` ([linha 612](../src/potentialN2.cpp#L612)) tem uma divisão por átomo e por passagem. Pode ser pré-calculado uma vez em `fhandler`.

### P3. Rotação: matriz 3×3 ou rotacionar a trajetória (ganho médio a alto)

> **Revisão após medição (2026-12-23):** o ganho foi **superestimado**. A rotação ocupa menos de 1 % do tempo total (0.7 % no acetaminofeno em He; menos de 0.01 % na ubiquitina em N₂), porque roda uma vez por trajetória, enquanto o potencial roda milhares de vezes. **P3-A feito:** a matriz deixou a rotação ~20× mais rápida e mais precisa (erro de 1e-15 contra 2.4e-10 da versão com `acos` no 10_4avt), mas o tempo total não mudou. O P3-B só se justifica como pré-requisito do P4. Detalhes no [relatório de correções](relatorio_correcoes.md#14-item-p3-a-rotação-da-molécula-por-matriz-33).
>
> **P3-B feito junto com o P4:** a molécula fica no próprio referencial e o potencial recebe a matriz R da trajetória. Ver a [seção 15 do relatório de correções](relatorio_correcoes.md#15-itens-p3-b-e-p4-molécula-fixa-no-próprio-referencial-raio-de-corte-e-octree).

[rotate.cpp](../src/rotate.cpp) faz, para cada átomo e cada trajetória, 3 `sqrt`, 3 `acos`, 3 `cos` e 3 `sin`.
- **Opção A (simples):** montar uma vez a matriz de rotação a partir de `(rnt, rnp, rng)` e aplicar 9 multiplicações por átomo. O resultado é idêntico, com uma ordem de grandeza menos operações transcendentes, e vetoriza bem.
- **Opção B (estrutural):** **não rotacionar a molécula**. Aplicar a rotação inversa à posição e à velocidade inicial do gás e trabalhar no referencial da molécula. A rotação passa a custar O(1) por trajetória em vez de O(N), dispensa os buffers `fx/fy/fz` por trajetória (P1) e é o pré-requisito para P4.

### P4. Estrutura espacial no cálculo do potencial (maior ganho em proteínas grandes)

> **Feito (2026-12-23), com resultado diferente do previsto.** Detalhes na [seção 15 do relatório de correções](relatorio_correcoes.md#15-itens-p3-b-e-p4-molécula-fixa-no-próprio-referencial-raio-de-corte-e-octree).
> - O ganho maior veio de **vetorizar os laços exatos** (N₂ 2,7× mais rápido que no P2; programa completo 1,2 a 2,1× mais rápido, com resultado igual).
> - **Só o raio de corte quase não acelera,** porque o campo elétrico continua O(N). O corte foi implementado com uma **octree (Barnes-Hut)** com pseudopartículas que reproduzem carga e c6 até o quadrupolo e mistura suave entre "aberto" e "multipolo", o que mantém a força como gradiente exato. Erro típico de 1e-4 a 1e-3 kT.
> - O corte é **opcional** (campo 9, padrão = soma exata). Compensa em moléculas grandes: 10_4avt (32 774 átomos) 3× mais rápido em He e 10,8× em N₂ no programa completo. Em moléculas pequenas é mais lento que o laço exato vetorizado.
> - A grade com interpolação de **E** não foi usada: a octree com mistura suave dá força consistente sem o custo de memória da grade.

Antes do P4, cada avaliação somava sobre **todos** os N átomos.
- **LJ (curto alcance):** com raio de corte de cerca de 10 a 12 Å e uma grade de células ou lista de vizinhos no referencial da molécula (exige P3-B), só uns poucos átomos contribuem por avaliação. Para uma proteína com 10⁴ a 10⁵ átomos, o custo do LJ cai uma ou duas ordens de grandeza.
- **Íon–dipolo induzido (longo alcance, depende do campo elétrico **E**):** como a molécula fica fixa no próprio referencial (P3-B), dá para pré-calcular **E** e ∂**E** numa grade 3D e interpolar, ou usar uma expansão em multipolos para os átomos distantes (estilo Barnes-Hut ou FMM).
- Na fase longe da molécula (início e fim da trajetória, quando `dmax` é grande), uma expansão em multipolos do íon inteiro (carga + dipolo) basta.

Isso muda a aproximação numérica. É necessário validar contra a soma exata, com tolerância controlada.

### P5. Micro-otimizações no laço do potencial He (ganho médio)

> **Feito (2026-12-23).** A maior parte veio com o P4 (potências de 1/r por multiplicação e `omp simd` no N₂ e na octree). O P5 completou o resto: `omp simd` no laço exato do He, `fmin`/`fmax` trocados por ternários (sem `-ffast-math` eles impediam a vetorização), remoção dos 24 `#pragma vector aligned` e arrays alinhados em 64 bytes. O He agora tem a mesma velocidade com ou sem `-ffast-math`; o N₂ ainda precisa de `-fno-math-errno`. Ganho com os makefiles do projeto: até ~7 %. Ver a [seção 16 do relatório de correções](relatorio_correcoes.md#16-item-p5-vetorização-independente-das-flags-do-compilador). As linhas citadas abaixo são da versão antiga.

Em [potentialHe.cpp:136-180](../src/potentialHe.cpp#L136-L180):
- Calcular `inv_r2 = 1/r2` e `inv_r = sqrt(inv_r2)` (ou `1/sqrt`), e derivar `r⁻³`, `r⁻⁵`, `r⁻⁶`, `r⁻⁸`, `r⁻¹²` e `r⁻¹⁴` por multiplicações. Hoje há cerca de 6 divisões por átomo, e divisão custa muito mais que multiplicação.
- Usar `#pragma omp simd reduction(+:e00,de00x,…) reduction(min:r2min)`, que é portável para GCC, Clang e Intel, no lugar de `#pragma vector aligned`, que só o Intel reconhece.
- Juntar os parâmetros por átomo numa estrutura compacta, ou manter o SoA alocado com `aligned_alloc(64, …)`, para AVX2/AVX-512.

### P6. Inlining entre arquivos (ganho baixo a médio, esforço mínimo)

> **Feito (2026-12-23), ganho menor que o previsto.** `diffeq`/`deriv` viraram templates por gás e `pow(-1, j+1)` virou `j & 1`, com CCS idêntica. O `-flto` embutiu o potencial em `deriv`, mas o ganho foi menor que 1 % mesmo no acetaminofeno, e por isso ficou opcional (hoje `cmake -B build -DHPCCS_LTO=ON`; antes `make LTO=1`). O PGO deixou o programa 7–9 % mais lento e foi descartado. Ver a [seção 17 do relatório de correções](relatorio_correcoes.md#17-item-p6-chamadas-em-volta-do-potencial-lto-e-pgo).

`deriv()` ([diffeq_deriv.cpp:345](../src/diffeq_deriv.cpp#L345)) chama `dljpot*` (outro arquivo) e testa `gas` a cada chamada; `diffeq` chama `deriv` (mesmo arquivo).
- Compilar com **`-flto`** (link-time optimization) permite que o compilador faça inlining entre arquivos.
- Escolher a função de potencial uma vez (template ou ponteiro de função) em vez de `if (gas == …)` a cada passo.
- `pow(-1, j+1) > 0` ([diffeq_deriv.cpp:260](../src/diffeq_deriv.cpp#L260)) pode virar `(j & 1)`.
- **PGO** (`-fprofile-generate` / `-fprofile-use`) costuma ajudar em códigos com muitos desvios como `gsang`.

### P7. Busca da posição inicial (ganho médio)

> **Avaliado (2026-12-23), não implementado.** Depois do item 1.2 a busca já começa no `ymax` real. Contando as avaliações do potencial, ela responde por 0,3 a 1,1 % das avaliações (24 % só no bastão sobre o eixo x, um caso de teste em que a maioria das trajetórias nem começa), e são avaliações mais baratas (sem gradiente). A bisseção mudaria o ponto de partida de todas as trajetórias e, como |V| não é monótono ao longo de y, poderia começar dentro da região de interação.

A busca em [gsang.cpp:88-120](../src/gsang.cpp#L88-L120) avalia o potencial completo (O(N)) a cada 1 Å. Depois de corrigir 2.2, começar do `ymax` real da molécula rotacionada (que custa O(N) uma única vez) e usar bisseção reduz bastante o número de avaliações por trajetória.

### P8. Parte serial: cálculo de `b2max` (ganho relevante com muitos núcleos)

> **Feito (2026-12-23).** A medição mostrou duas causas: a primeira velocidade começava em b = 0 (`rmaxx` sempre 0), atravessando a molécula inteira, e a busca era serial. Agora ela começa em b = rmax e calcula lotes de trajetórias em paralelo, decidindo na mesma ordem do código serial. O `output.out` ficou idêntico com 1, 4 e 16 threads, e o 10_4avt ficou de 7 a 12× mais rápido. Ver a [seção 18 do relatório de correções](relatorio_correcoes.md#18-item-p8-busca-de-b2max-mais-curta-e-paralela).

O cálculo de `b2max` ([mobil2.cpp:161-239](../src/mobil2.cpp#L161-L239)) é **serial**: `inp` velocidades × dezenas a centenas de trajetórias. Pela lei de Amdahl, com 32 a 64 threads essa parte pode dominar o tempo total.
- Calcular `rmaxx` (2.8), para começar mais perto de `b2max`.
- Paralelizar a avaliação dos pontos `ibst` de cada velocidade (as trajetórias são independentes), ou paralelizar entre velocidades usando uma estimativa inicial.

### P9. Paralelismo em nível mais alto

- **Várias conformações:** depois de implementar 2.5, as conformações são independentes e podem rodar em paralelo, com MPI entre nós ou processos separados.
- **GPU:** com P3-B e P5 implementados, cada trajetória vira um laço sobre átomos sem dependências, bom candidato para CUDA, HIP ou OpenMP offload, com um warp por trajetória ou uma thread por trajetória e átomos na memória compartilhada.
- `schedule(dynamic)` sem tamanho de bloco ([mobil2.cpp:304](../src/mobil2.cpp#L304)) é adequado, porque as trajetórias têm custo muito variável. `schedule(dynamic, 4)` ou `guided` reduz um pouco a sobrecarga.

### P10. Memória dos números aleatórios (ganho baixo)

> **Feito (2026-12-23), com Philox.** Os números de cada trajetória vêm de um gerador baseado em contador (Philox4x32-10), calculado dentro do laço paralelo a partir do índice da trajetória. Ficam só 9 bytes por trajetória em vez de 76 (2,4 milhões de trajetórias: 183 MB → 26 MB), e o resultado continua idêntico com qualquer número de threads. A redução com `reduction` do OpenMP não foi usada, porque tornaria o último bit da CCS dependente das threads. A sequência aleatória mudou, então a CCS difere da versão anterior dentro do erro estatístico. Ver a [seção 19 do relatório de correções](relatorio_correcoes.md#19-item-p10-números-aleatórios-por-contador-philox).

São 4 arrays de `total` doubles para números aleatórios, mais 5 arrays de `total` para resultados intermediários ([mobil2.cpp:255-285](../src/mobil2.cpp#L255-L285)). Para `total` muito grande isso pesa. Um gerador por thread com *skip-ahead*, ou um gerador baseado em contador (Philox, Random123), dá números reproduzíveis independentemente do número de threads, sem pré-alocar nada. A redução poderia ser feita diretamente com `reduction` do OpenMP sobre arrays por (ic, ig).

---

## 4. Roteiro sugerido

| Fase | Itens | Motivo |
|---|---|---|
| **1. Correções que mudam o resultado** | ~~2.1~~ ✅, ~~2.2~~ ✅, ~~2.3~~ ✅, ~~2.4~~ ✅, ~~2.8.1~~ ✅ | Afetam diretamente CCS e mobilidade. **Fase concluída.** |
| **2. Validação de entrada** | ~~2.5~~ ✅, ~~2.6~~ ✅, **2.6.1** 🟡, ~~2.7~~ ✅, 2.8 | Evitam resultados errados sem aviso com entradas reais. 2.5, 2.6 e 2.7 já foram corrigidos; 2.6.1 foi corrigido em parte (P em He) e o restante depende de definir parâmetros LJ nas tabelas. |
| **3. Desempenho de baixo risco** | ~~P1~~ ✅, ~~P2~~ ✅, ~~P3-A~~ ✅, ~~P5~~ ✅, ~~P6~~ ✅ | Ganho imediato sem mudar a física. Resultado idêntico ou equivalente até o arredondamento. |
| **4. Refatoração** | Unificar as 4 variantes de `gsang`/`dljpot`, remover globais | Reduz duplicação e facilita as próximas fases. |
| **5. Desempenho estrutural** | ~~P3-B~~ ✅, ~~P4~~ ✅, P7 (avaliado: não compensa), ~~P8~~ ✅, P9, ~~P10~~ ✅ | Ganho grande em sistemas grandes. Exige validação numérica. |

### Validação recomendada antes e depois de cada fase

1. **Casos de referência:** pelo menos uma molécula pequena (ex.: C₆₀ ou um peptídeo) e uma proteína (ex.: ubiquitina, que já está em `pqr_files/`), comparadas com MOBCAL, IMoS ou Collidoscope e com valores experimentais conhecidos em He e N₂.
2. **Regressão numérica:** com semente fixa, as fases de desempenho de baixo risco devem reproduzir a CCS até cerca de 1e-10 relativo (ou dentro do ruído de `-ffast-math`).
3. **Diagnóstico:** reportar a fração de trajetórias com falha de energia, com limite de passos e não iniciadas. Depois das correções de 2.2 a 2.4, todas devem ser pequenas (menores que 1%).
4. **Convergência:** variar `itn`, `inp` e `imp` e a semente, e reportar CCS ± erro-padrão.
5. **Escalabilidade:** medir o tempo com 1, 2, 4, … threads antes e depois de P8 para quantificar a parte serial.
