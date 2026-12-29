# Relatório de correções do HPCCS

**Branch:** `robustness` (seções 1 a 19) e `cmake` (seção 20)
**Referência:** os números dos itens seguem o [relatório de análise](relatorio_analise_hpccs.md).
**Testes:** todos rodaram em cópias temporárias do código, fora do repositório.

---

## Resumo

| Item | Problema | Severidade | Situação |
|---|---|---|---|
| 1.1 | Massa (`m1`) e polarizabilidade (`dipol`) do gás calculadas antes de ler o `config.in`: com N₂ o programa usava os valores do He | **Crítico** | ✅ Corrigido e verificado (seção 1) |
| 2.7 (parcial) | Um valor de `gas` inválido ou ausente no `config.in` fazia o programa travar ou imprimir CCS = 0 | Médio | ✅ Corrigido e verificado (seção 1); só a parte de `gas` |
| 1.7 / 2.7 | Valores-padrão do README não implementados; `config.in` ausente, incompleto ou com zeros causava divisão por zero, travamento ou resultado sem sentido; a última linha do arquivo substituía a primeira | Médio | ✅ Corrigido e verificado (seção 9) |
| 1.8 / 2.8 (parcial) | `cosx[2500]` escrito uma posição além do fim quando a busca de `b2max` não converge; mensagem "greater than 500" errada; limite fixo de b ≈ 152 Å | Médio | ✅ Corrigido e verificado (seção 10) |
| 1.9 / 2.9 | No N₂, a força não é o gradiente do potencial (média de Boltzmann das 3 orientações) e `kT` está fixo em 500 K | Médio | ✅ Corrigido como opção (seção 11): campo 8 do `config.in`; o padrão continua o modelo do MOBCAL |
| P1 | `new`/`delete` de um vetor de N doubles a cada avaliação do potencial de He; `fx`, `fy`, `fz` alocados e liberados a cada trajetória | Desempenho | ✅ Feito e verificado (seção 12): resultado idêntico, He de 5 a 14 % mais rápido |
| P2 | No N₂, os termos do centro da molécula recalculados nas 6 passagens (3 orientações × 2 sítios) sobre todos os átomos | Desempenho | ✅ Feito e verificado (seção 13): CCS igual em todos os algarismos impressos, N₂ cerca de 4× mais rápido |
| P3-A | Rotação da molécula por coordenadas polares (3 `sqrt`, 3 `acos`, 3 `cos`, 3 `sin` por átomo e por trajetória) | Desempenho / precisão | ✅ Feito e verificado (seção 14): matriz 3×3, rotação ~20× mais rápida e precisa até 1e-15; tempo total sem mudança mensurável |
| P3-B / P4 | A molécula inteira era rotacionada a cada trajetória, e cada avaliação do potencial somava todos os termos sobre todos os átomos | Desempenho | ✅ Feito e verificado (seção 15): molécula fixa, laços vetorizados (modo exato 1,2 a 2,1× mais rápido, CCS igual ou dentro do arredondamento) e corte opcional com octree (campo 9 do `config.in`; 10_4avt: He 3×, N₂ 10,8× mais rápido; CCS dentro do erro estatístico onde foi possível medir) |
| P5 | O laço exato do He só vetorizava com `-ffast-math`; `fmin`/`fmax` impediam a vetorização sem essa flag; 24 `#pragma vector aligned` sem efeito e arriscados no compilador Intel | Desempenho | ✅ Feito e verificado (seção 16): He com a mesma velocidade com ou sem `-ffast-math` (sem a flag, ubiquitina 15,6 s → 4,8 s); arrays alinhados em 64 bytes (até 7 %); CCS igual ou dentro do arredondamento |
| P6 | Potencial em outro arquivo (sem inlining), teste do gás a cada passo, `pow(-1, j+1)` no integrador | Desempenho | ✅ Feito e verificado (seção 17): templates por gás e `j & 1`, CCS idêntica; LTO opcional (hoje `-DHPCCS_LTO=ON`, seção 20) e PGO descartado, porque nenhum dos dois acelerou de forma mensurável (ganho < 1 %; PGO 7–9 % mais lento) |
| P8 | A busca de `b2max` era serial e começava em b = 0 (`rmaxx` sempre 0), atravessando a molécula inteira | Desempenho | ✅ Feito e verificado (seção 18): início em b = rmax e lotes paralelos com a mesma ordem de decisão; `output.out` idêntico com 1, 4 e 16 threads; 10_4avt de 7 a 12× mais rápido |
| P10 | 4 arrays de números aleatórios gerados em série, mais 6 arrays por trajetória (76 bytes por trajetória) | Desempenho (memória) | ✅ Feito e verificado (seção 19): gerador Philox4x32-10 baseado em contador, chamado dentro do laço paralelo; 9 bytes por trajetória (2,4 milhões de trajetórias: 183 MB → 26 MB); `output.out` idêntico com 1, 4 e 16 threads. **Muda a sequência aleatória:** CCS diferente da versão anterior, dentro do erro estatístico |
| — | Três makefiles com as mesmas regras; caminho fixo `INC_DIR = $HOME/HPCCS` que precisava ser editado; build Intel preso ao AVX2 | Manutenção (build) | ✅ Feito e verificado (seção 20): CMake no lugar dos makefiles, com as opções `HPCCS_LTO`, `HPCCS_NATIVE` e `HPCCS_FAST_MATH`; mesma CCS do build antigo; testado com GCC 15.2 e icpx 2025.2 |
| 1.2 | Posição inicial das trajetórias de Monte Carlo ignorava a extensão da molécula (`ymin = ymax = 0`) | Médio (era Alto, ver seção 2.5) | ✅ Corrigido e verificado (seção 2) |
| — | `cout` dentro da região paralela do OpenMP para cada trajetória "não iniciada" | Baixo | ✅ Trocado por um contador (seção 2) |
| — | Chamada duplicada de `dljpotN2` na busca da posição inicial | Baixo (desempenho) | ✅ Removida (seção 2) |
| 2.8.1 | Molécula alinhada exatamente com o eixo x gera NaN na orientação e uma CCS absurda, sem aviso | **Alto** (era Médio) | ✅ Corrigido e verificado (seção 3) |
| 2.8 (parcial) | `main` ignorava o código de retorno de `mobil2()` e imprimia resultado lixo quando a orientação ou a busca de `b2max` falhavam | Médio | ✅ Corrigido (seção 3); caminho de erro não exercitado em teste |
| 1.3 | Trajetórias que não conservavam energia entravam na média; `ifailc` nunca era incrementado | **Alto** | ✅ Corrigido e verificado (seção 4) |
| 1.4 | Trajetórias no limite de passos recebiam π/2 sem verificação de energia e sem contagem; falhas da busca de `b2max` somadas ao contador do Monte Carlo | **Alto** | ✅ Corrigido e verificado (seção 4) |
| 1.5 | Leitura do PQR: `chainId` lido como `int` gerava coordenadas lixo sem aviso; `HETATM` e vários modelos ignorados | **Alto** | ✅ Corrigido e verificado (seção 5) |
| 1.6 | Íons e metais com o elemento errado (`NA` → N, `FE` → F...); átomo desconhecido com parâmetros não inicializados; tabela de tamanho fixo | **Alto** | ✅ Corrigido e verificado (seção 5) |
| 2.6.1 | Elementos sem parâmetros LJ nas tabelas (ε = σ = 0), incluindo **P em He** | **Alto** (novo) | 🟡 **Parcialmente corrigido**: P em He corrigido e verificado (seção 8); os demais elementos continuam com 0 e com aviso (seção 5.7) |
| Carga zero | Íon sem carga podia travar o programa: a busca de `b2max` não terminava quando o potencial era fraco demais em todas as posições iniciais | Médio | ✅ Corrigido e verificado (seção 21) |

Os demais itens do relatório de análise continuam pendentes (seção 7).

---

## 1. Correção do item 1.1: constantes do gás

### 1.1 Problema

Em `src/hpccs.cpp`, `dipol` e `m1` eram definidos por um `if (gas == …)` **antes** da chamada a `fcoordinates()`, que é a função que lê `config/config.in`. Como `gas` é uma variável global com valor inicial 0, o programa sempre entrava no ramo `else` (hélio):

```cpp
// ANTES
if (gas == 2){                 // gas ainda vale 0 aqui
    dipol = (1.641e-30 / ...) * (xe * xe);
    m1 = 28.0134;
}else if (gas == 3){
}else{                         // sempre executado
    dipol = (0.204956e-30 / ...) * (xe * xe);
    m1 = 4.0026;
}
status = fcoordinates(argv[1]); // só aqui o gas é lido
```

Com `gas = 2` (N₂), a massa reduzida `mu`, a constante `mconst` e o fator de correção de segunda ordem eram calculados com a massa do He. A **mobilidade** reportada para N₂ estava errada.

### 1.2 Correção

A leitura (`fcoordinates()`) passou a acontecer **antes** da definição das constantes, e cada gás tem o seu próprio ramo:

```cpp
// DEPOIS
status = fcoordinates(argv[1]);   // lê config.in (gas) e o PQR

if (gas == 1){                    // Hélio
    dipol = (0.204956e-30 / (2.0 * 4.0 * pi * xeo)) * (xe * xe);
    m1 = 4.0026;
}
else if (gas == 2){               // Nitrogênio
    dipol = (1.641e-30 / (2.0 * 4.0 * pi * xeo)) * (xe * xe);
    m1 = 28.0134;
}else{
    cerr << "Error: gas must be 1 (He) or 2 (N2) in config/config.in\n";
    return 1;
}
```

O `else` final também resolve a parte do item 2.7 que trata de `gas`: com um valor diferente de 1 ou 2, o programa termina com uma mensagem de erro e código de saída 1, em vez de rodar com constantes inválidas.

### 1.3 Arquivos alterados

| Arquivo | Alteração |
|---|---|
| [src/hpccs.cpp](../src/hpccs.cpp) | `fcoordinates()` movido para antes da definição de `m1` e `dipol`; ramos explícitos para `gas == 1` e `gas == 2`; erro para outros valores. Removido `#include <headers/molecule.hpp>`, que é redundante porque `globals.hpp` já o inclui. |
| [src/fhandler.cpp](../src/fhandler.cpp) | Removido `#include <headers/constants.hpp>`, que não era usado no arquivo. `#include <headers/fhandler.hpp>` foi mantido, para o compilador conferir a definição de `fcoordinates` contra a declaração. |

### 1.4 Verificação

O código original (commit `cbfaa56`) e o código corrigido foram compilados com GCC (`-O2 -std=c++11 -fopenmp`) e executados com a ubiquitina de `pqr_files/04_1ubq_carga_4_min.pqr`, usando parâmetros reduzidos para um teste rápido:

```
config.in: 1  2  4  20  1000  298.0  <gas>
           (itn=2, inp=4, imp=20 → 160 trajetórias)
```

Para conferir os valores internos, uma cópia temporária de cada versão (fora do repositório) foi alterada para imprimir `gas`, `m1` e `dipol`.

| Gás | Versão | `m1` usado | `dipol` usado | Mobilidade | CCS (Å²) |
|---|---|---|---|---|---|
| He (1) | original | 4.0026 | 2.364e-59 | 5.118106e-05 | 1047.41 |
| He (1) | corrigida | 4.0026 | 2.364e-59 | 5.118106e-05 | 1047.41 |
| N₂ (2) | original | **4.0026** ❌ | 2.364e-59 ❌ | 3.627571e-05 | 1477.78 |
| N₂ (2) | corrigida | **28.0134** ✅ | 1.893e-58 ✅ | 1.369370e-05 | 1481.84 |

| Valor de `gas` no `config.in` | Original | Corrigida |
|---|---|---|
| `3` | Usava as constantes do He e travou (interrompido depois de 60 s) | Mensagem de erro, código de saída 1 |
| ausente | Usava as constantes do He e travou (interrompido depois de 60 s) | Mensagem de erro, código de saída 1 |

### 1.5 Interpretação

- **He:** o resultado é idêntico ao original, bit a bit no output. A correção não altera cálculos com hélio.
- **N₂, mobilidade:** caiu por um fator de **2,65**. Esse fator bate com a previsão teórica, porque a mobilidade é proporcional a √(1/m₁ + 1/m₂):

  √[(1/4.0026 + 1/m₂) / (1/28.0134 + 1/m₂)] ≈ **2,64**, para m₂ ≈ 8,6 kDa (ubiquitina).

  Ou seja, **a mobilidade reportada para N₂ pela versão original estava superestimada em cerca de 2,6 vezes** para essa molécula. O fator exato depende da massa do íon.
- **N₂, CCS:** variou só **0,27%**. A integração das trajetórias é feita em energia reduzida (`e0 = g*²·ε₀`, que não depende da massa), então a CCS é pouco sensível a `m1`. A pequena diferença vem da mudança no passo de tempo e na dinâmica numérica. CCS de N₂ calculadas com a versão original devem estar próximas das corretas, mas **mobilidades de N₂ calculadas com a versão original precisam ser recalculadas**.

---

## 2. Correção do item 1.2: posição inicial das trajetórias, com contador de "não iniciadas"

### 2.1 Problema

Nas versões rotacionadas de `gsangHe` e `gsangN2`, usadas em **todas** as trajetórias de Monte Carlo, `ymin` e `ymax` ficavam fixos em 0. Com isso:

- A busca do ponto de partida começava em `y = +1 Å`.
- Se o potencial ali fosse pequeno, o código testava só `y = 0` e `y = −1 Å` e declarava a trajetória "não iniciada" (ângulo 0), sem varrer a região onde a molécula realmente estava depois da rotação. O resultado era uma **CCS subestimada**.
- Cada trajetória nesse caso imprimia uma linha com `cout` de dentro da região paralela do OpenMP. As linhas de threads diferentes saíam misturadas, e todas as threads disputavam o mesmo `cout`.

A versão não rotacionada, usada só no cálculo de `b2max`, já calculava `ymin` e `ymax` corretamente.

### 2.2 Correção

**a) `ymin`/`ymax` calculados a partir da molécula rotacionada**, em [src/gsang.cpp](../src/gsang.cpp), tanto em `gsangHe` quanto em `gsangN2`, logo depois de `rotate(...)`:

```cpp
// ANTES
ymin = 0.0;
ymax = 0.0;
ymax /= 1.0e-10;
ymin /= 1.0e-10;

// DEPOIS
ymin = 0.0;
ymax = 0.0;
for (unsigned int i = 0; i < totalAtoms; i++){
    if (fy[i] > ymax) ymax = fy[i];
    if (fy[i] < ymin) ymin = fy[i];
}
ymax /= 1.0e-10;   // converte de metros para Å
ymin /= 1.0e-10;
```

As duas divisões por `1.0e-10` precisam ficar **depois** do laço. Sem elas, `ymax` fica em metros (por exemplo 2e-9), `int(ymax)` dá 0 e a correção deixa de ter efeito. Esse erro chegou a aparecer numa primeira versão da correção e foi detectado na revisão.

**b) `cout` trocado por um contador atômico.** Nas duas versões rotacionadas:

```cpp
// ANTES
if(id2 < iymin){
    cout << "trajectory not started - potential too small" << "\n";
    ...

// DEPOIS
if(id2 < iymin){
    #pragma omp atomic
    trajnotstarted++;
    ...
```

> **Atualização (seção 4):** o `#pragma omp atomic` foi depois substituído: o `gsang` passou a informar `TRAJ_NOT_STARTED` pelo parâmetro `status`, e o contador é somado no laço do Monte Carlo com `reduction` do OpenMP.

Os `cout` das versões não rotacionadas foram mantidos: elas só rodam no cálculo de `b2max`, que é serial, e ali a mensagem ajuda a diagnosticar.

**c) Contador global novo**, `trajnotstarted`, separado de `trajlost`. São problemas diferentes: "não iniciada" quer dizer que o potencial era fraco demais no ponto de partida, e "perdida" quer dizer que a energia não foi conservada.
- É zerado em `mobil2.cpp` logo antes do laço paralelo do Monte Carlo, para não misturar o que acontece no cálculo de `b2max`.
- É impresso na tela e no `output.out` como `Number of trajectories not started = N`.

**d) Chamada duplicada removida.** No ramo `else` da busca em `gsangN2`, `dljpotN2` era chamada duas vezes seguidas com os mesmos argumentos. A segunda chamada foi removida, como já tinha sido feito em `gsangHe`. O resultado não muda; só deixa de calcular o potencial uma vez a mais por passo da busca.

### 2.3 Arquivos alterados

| Arquivo | Alteração |
|---|---|
| [src/gsang.cpp](../src/gsang.cpp) | Cálculo de `ymin`/`ymax` a partir de `fy[]` rotacionado (He e N₂); `cout` trocado por `#pragma omp atomic` + `trajnotstarted++`; chamada duplicada de `dljpotN2` removida. |
| [headers/globals.hpp](../headers/globals.hpp) | Declaração `extern int trajnotstarted;`. |
| [src/globals.cpp](../src/globals.cpp) | Definição `int trajnotstarted;`. |
| [src/mobil2.cpp](../src/mobil2.cpp) | `trajnotstarted = 0;` antes do laço paralelo do Monte Carlo. |
| [src/hpccs.cpp](../src/hpccs.cpp) | Linha "Number of trajectories not started" na tela e no `output.out`. |

### 2.4 Verificação

Todos os testes compararam o código com a correção 1.1 só ("antes") e com as correções 1.1 e 1.2 juntas ("depois"), com GCC `-O2 -std=c++11 -fopenmp`.

**a) Regressão com a ubiquitina** (itn=2, inp=4, imp=20; 160 trajetórias). "Neutra" é a mesma molécula com todas as cargas zeradas, para testar o pior caso, com só o LJ.

| Caso | CCS antes (Å²) | CCS depois (Å²) | Não iniciadas (depois) |
|---|---|---|---|
| He, carga +4 | 1047.412 | 1047.412 | 0 |
| He, neutra | 1008.164 | 1008.164 | 0 |
| N₂, carga +4 | 1481.841 | 1481.841 | 0 |
| N₂, neutra | 1273.141 | 1273.141 | 0 |

Os resultados são idênticos até o último dígito impresso. Na ubiquitina, a soma do LJ sobre mais de mil átomos já passa o limiar em `y = 1 Å`, então o ramo com o erro nunca era atingido. Um fragmento neutro com os 20 primeiros átomos da ubiquitina também não atingiu esse ramo.

**b) Caso que provoca o erro:** um bastão linear de 30 carbonos neutros, com cerca de 90 Å de comprimento, na diagonal (itn=2, inp=4, imp=200; 1600 trajetórias).

| Gás | Antes | Depois | Variação da CCS |
|---|---|---|---|
| He | 336.1 Å² (1200 linhas "not started" impressas) | 406.5 Å² (contador = 1080) | **+21%** |
| N₂ | 541.4 Å² (994 linhas impressas) | 555.9 Å² (contador = 851) | **+2,7%** |

### 2.5 Interpretação

- **O viés existia e era para baixo**, como previsto no relatório de análise. No bastão em He, cerca de 120 trajetórias eram declaradas "não iniciadas" sem que a busca chegasse à molécula. Agora elas são integradas, e a CCS subiu 21%.
- **Para proteínas globulares, como a ubiquitina, o efeito foi nulo.** Por isso a severidade do item 1.2 foi rebaixada de **Alto** para **Médio**: o problema afeta principalmente moléculas pequenas, alongadas ou pouco carregadas.
- **O contador inclui casos legítimos.** No bastão, a maior parte das cerca de 1000 trajetórias "não iniciadas" que restaram depois da correção passa de fato longe da molécula naquela orientação. Para elas, ângulo 0 é o resultado correto, e o MOBCAL faz o mesmo. Um valor diferente de zero no contador não é erro por si só: ele mostra quantas trajetórias passaram longe da molécula.

---

## 3. Correção do item 2.8.1: molécula alinhada com o eixo x

### 3.1 Problema

O problema apareceu durante os testes do item 1.2. Com um bastão de carbonos colocado exatamente sobre o eixo x (todos os átomos com `y = z = 0`), o programa terminou normalmente, sem nenhum aviso, e reportou uma **CCS de 3,7 Å²**, um valor fisicamente absurdo. Com o mesmo bastão na diagonal, a CCS foi de 336 a 406 Å².

**Causa**, confirmada com prints de depuração numa cópia temporária do código:

1. Em `mobil2.cpp`, a orientação da molécula calcula `rzy = sqrt(oy² + oz²)` para o átomo mais distante do centro de massa e depois `phi = acos(oz / rzy)`. Com `rzy = 0`, isso dá `acos(0/0) = NaN`.
2. O NaN chega às coordenadas por arredondamento. No primeiro passo de `rotate()`, `sin(π)·r` dá cerca de 1e-25 em vez de 0, então o código não entra no ramo `rxy == 0` (que evitaria usar `phi`) e calcula `ophi + phi = NaN`. Todas as coordenadas orientadas viram NaN.
3. A verificação "Problem orientating along x axis" **não detecta** o caso, porque toda comparação com NaN dá falso.
4. Com a geometria em NaN, `b2max` fica no valor mínimo (0.1) em todas as velocidades, e a CCS sai com cerca de 1% do valor correto.
5. Mesmo quando a verificação falhava, `mobil2()` retornava 0 (o mesmo código do sucesso), e o `main` não conferia o retorno de qualquer forma.

### 3.2 Correção

Em [src/mobil2.cpp](../src/mobil2.cpp):

```cpp
// ANTES
phi = acos(molecule->oz[ihold] / rzy);
...
agamma = acos(molecule->fx[ihold] / rxy);
...
hold = molecule->fx[ihold] / rmax;
if(hold < 0.9999999999 || hold > 1.0000000001
|| molecule->fy[ihold] > 1.0e-20 || molecule->fz[ihold] > 1.0e-20
|| molecule->fy[ihold] < -1.0e-20 || molecule->fz[ihold] < -1.0e-20){
    ...
    return 0;
}

// DEPOIS
if (rzy > 0.0){
    phi = acos(fmax(-1.0, fmin(1.0, molecule->oz[ihold] / rzy)));
    ...
} else {
    phi = 0.0;          // átomo já está sobre o eixo x: rotação desnecessária
}
...
if (rxy > 0.0){
    agamma = acos(fmax(-1.0, fmin(1.0, molecule->fx[ihold] / rxy)));
    ...
} else {
    agamma = 0.0;       // só ocorre com rmax = 0 (um único átomo)
}
...
hold = (rmax > 0.0) ? molecule->fx[ihold] / rmax : 1.0;
if(!(hold >= 0.9999999999 && hold <= 1.0000000001
&& fabs(molecule->fy[ihold]) <= 1.0e-20 && fabs(molecule->fz[ihold]) <= 1.0e-20)){
    ...
    return 2;           // falha de orientação
}
```

- **Divisões protegidas:** `rzy` e `rxy` são testados **antes** da divisão. Isso funciona mesmo com `-ffast-math`, que pode eliminar verificações do tipo `std::isnan` feitas depois.
- **Argumento do `acos` limitado a [−1, 1]**, porque o arredondamento pode empurrar a razão um pouco para fora do intervalo.
- **Verificação reescrita como "não (tudo OK)"**, para que um NaN também conte como falha. Com `rmax = 0` (um único átomo) não há o que orientar, e a verificação é pulada.
- **Falha de orientação retorna 2**, distinto do sucesso (0) e da falha na busca de `b2max` (1).

Em [src/hpccs.cpp](../src/hpccs.cpp), o `main` passou a conferir o retorno:

```cpp
// 0 = success; 1 = b2max search failed; 2 = orientation failed
if (mobil2() != 0){
    cerr << "Error: mobility calculation failed, no result written\n";
    delete molecule;
    return 1;
}
```

Isso também resolve um tópico do item 2.8 do relatório de análise: quando a busca de `b2max` falhava ("ibst greater than 500"), o programa imprimia uma CCS inválida como se fosse um resultado. Agora ele termina com erro e não escreve o `output.out`.

### 3.3 Arquivos alterados

| Arquivo | Alteração |
|---|---|
| [src/mobil2.cpp](../src/mobil2.cpp) | Proteção de `rzy = 0` e `rxy = 0`; `acos` com argumento limitado; verificação de orientação que detecta NaN e trata `rmax = 0`; retorno 2 em caso de falha. |
| [src/hpccs.cpp](../src/hpccs.cpp) | Conferência do retorno de `mobil2()`, com mensagem de erro e código de saída 1. |

### 3.4 Verificação

Compilado de duas formas: `-O2 -std=c++11 -fopenmp` e com as flags do Makefile (`-O3 -march=native -mfma -ffast-math`). **As duas deram resultados idênticos** em todos os casos abaixo. Bastão neutro de 30 carbonos (cerca de 90 Å), He, itn=2, inp=4, imp=200 (1600 trajetórias):

| Caso | Antes | Depois |
|---|---|---|
| Bastão sobre o eixo x | **3,7 Å²**, sem aviso | 276,9 Å² |
| Bastão sobre o eixo y | — | 404,3 Å² |
| Bastão sobre o eixo z | — | 302,8 Å² |
| Bastão na diagonal | 406,5 Å² | 406,5 Å² (idêntico) |
| Átomo único, fora da origem | — | 25,0 Å², sem erro |

Os bastões são a mesma molécula em orientações diferentes, então a CCS deveria ser a mesma a menos do ruído estatístico. A variação de 277 a 406 Å² com 1600 trajetórias foi investigada repetindo o teste com **40 000 trajetórias** (itn=10, inp=4, imp=1000):

| Orientação | CCS (Å²) | Desvio entre ciclos |
|---|---|---|
| Eixo x | 339,3 | 8,5% |
| Eixo y | 351,1 | 10,0% |
| Eixo z | 355,4 | 8,3% |
| Diagonal | 356,3 | 6,0% |

Os quatro valores ficam dentro de cerca de 5% entre si, compatível com o erro-padrão da média (cerca de 3% com 10 ciclos). A diferença maior com 1600 trajetórias era ruído de amostragem: num bastão fino, cerca de 2/3 das trajetórias passam longe da molécula, o que aumenta muito a variância.

**Regressão com a ubiquitina** (itn=2, inp=4, imp=20): He 1047,412 Å² e N₂ 1481,841 Å², **idênticos** aos valores anteriores, com mobilidades também idênticas.

### 3.5 Interpretação e limitações

- A correção elimina o resultado absurdo e não altera nenhum caso que já funcionava.
- O caminho de erro novo (retorno 2 seguido da mensagem no `main`) **não foi exercitado**: com a correção, não foi encontrada nenhuma entrada que faça a orientação falhar. O caminho de falha de `b2max` (retorno 1) também não foi provocado nos testes.

---

## 4. Correção dos itens 1.3 e 1.4: trajetórias com falha de energia e no limite de passos

### 4.1 Problema

**Item 1.3:** nas versões rotacionadas de `gsangHe`/`gsangN2` (usadas no Monte Carlo), quando a energia não era conservada dentro de 1% (`erat` fora de [0.99, 1.01]), o código incrementava `trajlost` mas **devolvia o ângulo do mesmo jeito**, e a trajetória entrava na média de Ω(1,1). Quem chamava a função não tinha como saber que ela tinha falhado. O controle `if(ifailc < ifail)` em `mobil2.cpp` não tinha efeito, porque `ifailc` nunca era incrementado.

**Item 1.4:** quando a trajetória passava de 30 000 passos (8 lugares em `gsang.cpp`), o código devolvia ângulo π/2 **sem verificar a energia e sem contar** a trajetória em nenhum lugar. No MOBCAL, essas trajetórias também têm a energia verificada.

Também no item 1.4 (seção 2.4 do relatório de análise): `trajlost` era zerado antes da busca de `b2max`, então as falhas dessa busca entravam na porcentagem de trajetórias perdidas do Monte Carlo.

### 4.2 Abordagem escolhida

Foram consideradas três opções para tratar uma trajetória que falha:

| Opção | Como funciona | Viés |
|---|---|---|
| A. Excluir e renormalizar | Dividir cada bloco pelo número de trajetórias válidas | Pequeno, para baixo: as falhas costumam ser colisões fortes, de ângulo grande |
| B. Como o MOBCAL | Descartar e sortear um novo `b` e uma nova orientação | O mesmo da A, e mais complexa (exige números aleatórios extras) |
| **C. Repetir com passo menor** ✅ | Integrar de novo **a mesma** trajetória (mesmos `b` e orientação) com `dt/2` e depois `dt/4`; se ainda falhar, excluir como na A | Praticamente nenhum, porque a trajetória difícil é resolvida em vez de descartada |

A opção C foi a escolhida. Ela trata a causa (passo grande demais para aquela colisão), continua determinística (usa os mesmos números aleatórios) e custa pouco (só as trajetórias que falham são repetidas).

### 4.3 Correção

**a) `gsang` informa o resultado.** As versões rotacionadas ganharam dois parâmetros ([headers/gsang.hpp](../headers/gsang.hpp)):

```cpp
enum TrajStatus {
    TRAJ_OK = 0,        // terminou e conservou energia
    TRAJ_ENERGY_FAIL,   // energia não conservada dentro de 1%
    TRAJ_STEP_LIMIT,    // limite de passos; ângulo = pi/2 (convenção do MOBCAL)
    TRAJ_NOT_STARTED    // potencial pequeno demais em todas as posições iniciais; ângulo = 0
};

double gsangHe(double v, double x, double rnt, double rnp, double rng,
               unsigned int totalAtoms, double dtscale, int *status);
```

- `dtscale` multiplica o passo de tempo (`dt1 = top·dtsf1·1e-11·dtscale/v`). O limite de passos é escalado na mesma proporção (`nsmax = int(29999/dtscale)`), para que o tempo máximo simulado não mude. Com `dtscale = 1` o comportamento é idêntico ao original.
- Os contadores (`trajlost++` e `trajnotstarted++` com `#pragma omp atomic`) saíram de dentro das funções.

**b) Item 1.4:** nos 8 pontos de limite de passos, o ângulo π/2 só é aceito se a energia for conservada:

```cpp
*status = (erat < 1.01 && erat > 0.99) ? TRAJ_STEP_LIMIT : TRAJ_ENERGY_FAIL;
```

Uma trajetória no limite de passos que não conserva energia é tratada como qualquer outra falha de energia (repetida com passo menor). A convenção π/2 foi mantida: ela corresponde a um espalhamento isotrópico (1 − cos θ = 1, em média) para trajetórias "orbitantes", em que o gás fica preso por muito tempo perto da molécula.

**c) Repetição e exclusão no Monte Carlo** ([src/mobil2.cpp](../src/mobil2.cpp)). Um único laço atende He e N₂, usando um ponteiro de função:

```cpp
#pragma omp parallel for private(id,ang) schedule(dynamic) reduction(+:nretried,nfail,nsteplimit,nnotstarted)
for (id = 0; id < total; ++id){
    int st;
    double dtscale = 1.0;
    ang = gsang(v_vec[id], b_vec[id], rng2[id], rng3[id], rng4[id], numberOfAtoms, dtscale, &st);
    for (int k = 0; k < maxretry && st == TRAJ_ENERGY_FAIL; ++k){
        dtscale *= 0.5;
        ang = gsang(..., dtscale, &st);
    }
    ...
    if (st == TRAJ_ENERGY_FAIL){ nfail++; ok_vec[id] = 0; /* contribuição 0 */ }
    else                       { ok_vec[id] = 1; /* contribuição normal */ }
}
```

Na soma de cada bloco (ic, ig), quando há trajetórias excluídas o bloco é renormalizado:

```cpp
if (nok > 0 && nok < imp){
    count  *= float(imp) / nok;
    count1 *= float(imp) / nok;
}
```

A contribuição de cada trajetória continua sendo calculada como antes (`x·b2max/imp`), e a renormalização só é aplicada quando `nok < imp`. Por isso, **sem exclusões o resultado é idêntico bit a bit** ao da versão anterior.

**d) Contadores somados com `reduction` do OpenMP**, que é mais barato que `atomic`. Depois do laço:
- `trajlost` = trajetórias **excluídas** depois das repetições. Agora conta só o Monte Carlo, o que resolve a contaminação do contador descrita no item 1.4.
- `trajretried` = trajetórias repetidas com passo menor (novo).
- `trajsteplimit` = trajetórias que terminaram no limite de passos com π/2 (novo).
- `trajnotstarted` = mesmo significado de antes (seção 2), agora também somado por `reduction`.

**e) Limite de falhas por fração**, no lugar do `ifail = 100` absoluto do MOBCAL, que não acompanha o número de trajetórias ([headers/constants.hpp](../headers/constants.hpp)):

```cpp
const int    maxretry = 2;     // repetições: dt/2 e dt/4
const double failwarn = 0.01;  // acima de 1% de exclusões: aviso
const double failmax  = 0.05;  // acima de 5% de exclusões: erro
```

Acima de `failmax`, `mobil2()` retorna 3 e o `main` termina com erro, sem escrever o `output.out`.

**f) Saída:** duas linhas novas na tela e no `output.out`:

```
Number of trajectories at step limit (angle = pi/2) = N
Number of trajectories repeated with smaller time step = N
```

A linha `Number of lost trajectories  = N = X%` manteve o texto, para não quebrar scripts que leem o output, mas agora N é o número de trajetórias **excluídas** do Monte Carlo.

### 4.4 Arquivos alterados

| Arquivo | Alteração |
|---|---|
| [headers/gsang.hpp](../headers/gsang.hpp) | `enum TrajStatus`; parâmetros `dtscale` e `status` nas versões rotacionadas. |
| [src/gsang.cpp](../src/gsang.cpp) | Passo e limite de passos escalados por `dtscale`; `status` em todos os pontos de saída; verificação de energia no limite de passos; contadores removidos das versões rotacionadas. |
| [src/mobil2.cpp](../src/mobil2.cpp) | Laço único com repetição e exclusão; `ok_vec`; renormalização por bloco; contadores por `reduction`; limite de falhas por fração; retorno 3. |
| [headers/constants.hpp](../headers/constants.hpp) | `ifail` substituído por `maxretry`, `failwarn` e `failmax`. |
| [headers/globals.hpp](../headers/globals.hpp), [src/globals.cpp](../src/globals.cpp) | Contadores `trajretried` e `trajsteplimit`. |
| [src/hpccs.cpp](../src/hpccs.cpp) | Novas linhas na saída; comentário do código de retorno 3. |

### 4.5 Verificação

Compilado com `-O2 -std=c++11 -fopenmp` e com as flags do Makefile (`-O3 -march=native -mfma -ffast-math`). **As duas compilações deram resultados idênticos** em todos os casos da regressão.

**a) Regressão** (ubiquitina: itn=2, inp=4, imp=20; bastão: imp=200):

| Caso | Antes | Depois | Excluídas | Repetidas | Limite de passos |
|---|---|---|---|---|---|
| Ubiquitina He | 1047.412 Å² | 1047.412 Å² (idêntico) | 0 | 0 | 0 |
| Ubiquitina N₂ | 1481.841 Å² | 1481.841 Å² (idêntico) | 0 | 0 | 0 |
| Bastão He | 406.483 Å², "lost" = 9 | 406.434 Å² (−0,01%) | 0 | 2 | 0 |
| Bastão N₂ | 555.901 Å² | 555.901 Å² (idêntico) | 0 | 0 | 0 |

No bastão em He, a versão anterior mostrava 9 trajetórias "lost". Na versão nova, só 2 trajetórias do Monte Carlo falharam, e as duas foram recuperadas com passo menor. **As outras 7 vinham da busca de `b2max`**, o que confirma a contaminação do contador descrita no item 1.4: o contador antigo estava inflado.

**b) Testes forçados**, em cópias temporárias com constantes alteradas:

| Teste | Repetidas | Excluídas | CCS | Comportamento |
|---|---|---|---|---|
| Passo 4× maior (`dtsf1 = 2.0`), bastão He | 38 | 0 | 406.52 Å² (+0,02%) | Todas recuperadas |
| Passo 4× maior, ubiquitina He | 40 | 0 | 1048.59 Å² (+0,11%) | Todas recuperadas |
| Passo 16× maior (`dtsf1 = 8.0`), bastão He | 131 | 38 (2,4%) | 229.2 Å² | **Aviso** emitido |
| Passo 64× maior (`dtsf1 = 32.0`), bastão He | — | 126 (7,9%) | — | **Erro**, código de saída 1, sem `output.out` |
| Limite de 300 passos, bastão He | 2 | 0 | 518.2 Å² | 35 trajetórias no limite, contadas |
| Limite de 300 passos, ubiquitina He | 0 | 0 | 1543.5 Å² | 103 trajetórias no limite, contadas |

### 4.6 Interpretação

- **Sem falhas, nada muda.** A ubiquitina dá o mesmo resultado bit a bit. A correção só age quando há trajetórias com problema.
- **A repetição funciona.** Com o passo 4× maior que o normal, todas as falhas (38 e 40) foram recuperadas com `dt/2` ou `dt/4`, e a CCS ficou a 0,1% do valor de referência.
- **O aviso e o erro funcionam** e impedem que um resultado com muitas exclusões passe despercebido. Com o passo 16× maior, a CCS cai muito (229 contra 406 Å²), mas não por causa das exclusões: o passo grande também afeta a busca de `b2max` e a precisão de todas as trajetórias. O teste serve só para exercitar o aviso.
- **A convenção π/2 pesa muito quando é usada.** Com o limite de passos reduzido para 300, a CCS da ubiquitina subiu 47%, porque 103 trajetórias passaram a contribuir com 1 − cos(π/2) = 1. Com o limite normal (30 000 passos), nenhuma trajetória chegou ao limite nos testes. Agora, se isso ocorrer numa execução real, o contador mostra, e um valor alto indica que o resultado depende dessa convenção.

### 4.7 Limitações

- As versões não rotacionadas de `gsang`, usadas na busca de `b2max`, não foram alteradas: ainda incrementam `trajlost` (o valor é sobrescrito depois do Monte Carlo) e não repetem trajetórias com passo menor.
- No N₂, a força do modelo não é o gradiente exato do potencial (item 1.9). Isso pode gerar falhas de energia que a redução do passo não resolve. Nos testes com N₂ não houve nenhuma falha.
- Os valores de `failwarn` e `failmax` (1% e 5%) são escolhas razoáveis, mas não foram calibrados com sistemas reais.

---

## 5. Correção dos itens 1.5 e 1.6: leitura do PQR e identificação do elemento

### 5.1 Problema

**Item 1.5, leitura do PQR.** Em `src/fhandler.cpp`, cada linha era lida com:

```cpp
sstream >> recordName >> serial >> atomName >> residueName >> chainId >> x >> y >> z >> charges >> radius;
```

- `chainId` era lido como `int`. Num PQR com a letra da cadeia (`ATOM 1 N MET A 1 ...`), a leitura de `A` falhava, o stream entrava em erro e **`x`, `y`, `z` e a carga mantinham os valores da linha anterior**, ou ficavam sem valor na primeira linha. Sem nenhum aviso.
- Arquivo **sem** cadeia mas com código de inserção (`52A`), ou com qualquer outro número de colunas, também desalinhava os campos.
- Registros `HETATM` (íons, ligantes, cofatores, águas) eram ignorados.
- Registros `MODEL`/`ENDMDL` eram ignorados: um arquivo com vários modelos virava uma única molécula com todos os átomos sobrepostos.
- O arquivo era lido duas vezes (uma para contar átomos, outra para ler), com critérios que precisavam bater.
- Se o arquivo não abrisse, o programa terminava em silêncio, com código de saída 0.

**Teste que confirma o problema:** a ubiquitina de `pqr_files/`, só com a letra da cadeia `A` acrescentada em cada linha, deu **CCS de 176 Å² em vez de 1047 Å²**, sem nenhuma mensagem.

**Item 1.6, identificação do elemento.** O nome do átomo era convertido em elemento pela regra "se a 2ª letra for maiúscula, usar só a 1ª", e procurado numa tabela de tamanho fixo:

- `CA` (carbono alfa) virava C, o que é correto, mas **`NA` (sódio) virava N, `CL` virava C, `ZN` virava Z (inexistente), `FE` virava F, `MG` virava M (inexistente) e `CA` (cálcio) virava C**.
- Se o elemento não fosse encontrado, a massa e os parâmetros LJ do átomo **ficavam com memória não inicializada**, o que afetava o centro de massa, `m2`, a mobilidade e o potencial, sem aviso.
- A tabela era um array fixo de 110 posições: um CSV com mais linhas escreveria fora do array.

### 5.2 Correção da leitura (item 1.5)

**a) Campos numéricos lidos pelo fim da linha.** O número de colunas do PQR varia, mas os **5 últimos campos** são sempre `x y z carga raio`:

```cpp
static bool parsePQRLine(const std::string &line, PQRAtom &atom){
    // separa a linha em campos
    ...
    // registro, serial, nome, resíduo, resSeq + x y z carga raio
    if (tok.size() + shift < 10) return false;
    atom.name    = tok[2 - shift];
    atom.residue = tok[3 - shift];
    size_t n = tok.size();
    return toDouble(tok[n-5], atom.x) && toDouble(tok[n-4], atom.y) &&
           toDouble(tok[n-3], atom.z) && toDouble(tok[n-2], atom.charge) &&
           toDouble(tok[n-1], radius);
}
```

- Cada número é convertido com `strtod` e só é aceito se a string **inteira** for um número.
- `shift` trata o registro colado ao número de série (`HETATM12345`, `ATOM100000`), que acontece com arquivos grandes.
- Os campos que não são usados no cálculo (`serial`, `chainId`, `resSeq`) deixaram de ser convertidos.

**b) `HETATM` aceito**, com contagem separada de águas (`HOH`, `WAT`).

**c) Vários modelos (versão mínima):** só o primeiro modelo é usado. A leitura para no primeiro `ENDMDL` ou no segundo `MODEL`, e um aviso informa quantos modelos foram ignorados. O cálculo de uma CCS por modelo continua pendente.

**d) Leitura única:** o arquivo é lido uma vez para um `std::vector<PQRAtom>`, e o número de átomos é o tamanho desse vetor. Não há mais dois laços que precisem concordar.

**e) Erros com mensagem**, todos terminando com código de saída 1 (o `main` agora confere o retorno de `fcoordinates`):

| Situação | Mensagem |
|---|---|
| Arquivo não abre | `Error: cannot open PQR file <nome>` |
| Linha com campos inválidos | Número e conteúdo da linha, formato esperado e sugestão de usar `--whitespace` no PDB2PQR (para campos numéricos colados, como `-100.123-200.456`) |
| Nenhum `ATOM`/`HETATM` | `Error: no ATOM/HETATM records found` |

**f) Resumo impresso antes do cálculo**, para conferência rápida:

```
PQR file: 1235 atoms read (1235 ATOM, 0 HETATM), total charge = 4
Elements: C 378 H 633 N 105 O 118 S 1
```

### 5.3 Correção da identificação do elemento (item 1.6)

**a) Tabela de parâmetros dinâmica:** um `std::vector<AtomMLJ>` com índice `std::map` por símbolo. Aceita qualquer número de linhas, ignora linhas em branco e dá erro com a linha se ela não tiver 4 campos válidos. O arquivo de tabela ausente também passou a dar erro (antes, a tabela ficava vazia sem aviso).

**b) Regras de identificação**, aplicadas nesta ordem (função `identifyElement`). Primeiro são removidos do nome os caracteres que não são letras (`HG1` → `HG`, `Na+` → `Na`, `H5'` → `H`):

| # | Regra | Exemplos |
|---|---|---|
| 1 | Maiúscula e minúscula explícitas: as duas letras são o elemento (estilo AMBER/H++) | `Na`, `Cl`, `Fe`, `Na+` |
| 2 | Nome do átomo igual ao do resíduo: é um íon, o nome inteiro é o elemento | `NA NA`, `CL CL`, `CA CA`, `ZN ZN`, `K K` |
| 3 | `HETATM` cujo nome começa com `CL`, `BR`, `FE`, `ZN`, `MG`, `MN`, `CU` ou `SE` | `FE` no heme, `CL1` e `BR` num ligante, `SE` na selenometionina |
| 4 | Nos demais casos, a primeira letra (convenção de biomoléculas) | `CA` → C, `HG` → H, `NE` → N, `OD1` → O, `SG` → S |

`CD`, `CO`, `NI` e `HG` ficaram **fora** da regra 3 de propósito: em resíduos modificados (`HETATM`) eles costumam ser nomes de carbono, nitrogênio ou hidrogênio, como `CD1` numa fosfotirosina. Esses elementos são reconhecidos pelas regras 1 ou 2.

**c) Elemento desconhecido é erro.** Se o elemento não estiver na tabela, o programa lista até 10 átomos (número, nome, resíduo) e termina, em vez de usar memória não inicializada.

**d) Aviso para elementos sem parâmetros LJ** (ε ou σ = 0 na tabela; ver seção 5.7):

```
Warning: 1 atom(s) of element Zn have no LJ parameters in config/AtomsMLJHe.csv (epsilon or sigma = 0); they interact only through their charge
```

### 5.4 Arquivos alterados

| Arquivo | Alteração |
|---|---|
| [src/fhandler.cpp](../src/fhandler.cpp) | Funções `parsePQRLine`, `isAtomRecord`, `toDouble`, `identifyElement` e auxiliares; leitura única do PQR com `HETATM` e primeiro modelo; tabela de parâmetros em `vector` + `map`; erros com mensagem; resumo e avisos. Removidos o array fixo de 110 posições e as variáveis não usadas (`serial`, `chainId`, `residueName`, `radius`). |
| [src/hpccs.cpp](../src/hpccs.cpp) | Conferência do retorno de `fcoordinates()`: termina com código 1 se a leitura falhar. |

### 5.5 Verificação

Compilado com `-O2 -std=c++11 -fopenmp -Wall -Wextra` (sem avisos em `fhandler.cpp`) e com as flags do Makefile (`-ffast-math`). Ubiquitina, He, itn=2, inp=4, imp=20. Os arquivos de teste foram gerados a partir de `pqr_files/04_1ubq_carga_4_min.pqr` em uma pasta temporária.

**a) Leitura (item 1.5):**

| Teste | Antes | Depois |
|---|---|---|
| t01: arquivo original (tabulações, sem cadeia) | 1047.412 Å² | **1047.412 Å²** (idêntico) |
| t02: com cadeia `A` | **176.486 Å²**, sem aviso | **1047.412 Å²** |
| t03: formato de colunas do PDB2PQR (espaços, com cadeia) | — | 1047.412 Å² |
| t04: com código de inserção (`52A`) | — | 1047.412 Å² |
| t05: coordenada `abc` na linha 100 | — | Erro indicando a linha 100 |
| t06: 2 modelos (o 2º deslocado 50 Å) | — | Aviso "2 models; only the first one was used"; 1047.412 Å² |
| t07: íon `HETATM NA NA` | — | 1236 átomos, carga +5 |
| t08: água com registro colado (`HETATM12345 O HOH`) | — | 1236 átomos, "1 water" |
| t09: arquivo sem átomos | — | Erro |
| Arquivo inexistente | Terminava em silêncio, código 0 | Erro, código 1 |

**b) Identificação do elemento (item 1.6):**

| Teste | Elementos identificados |
|---|---|
| t07: `NA NA` | **Na** (antes: N) |
| t10: `NA NA`, `CL CL`, `CA CA`, `ZN ZN`, `K K`, `MG MG` | Na, Cl, Ca, Zn, K, Mg |
| t11: `Na+ Na+`, `Cl- Cl-` (estilo AMBER, como `ATOM`) | Na, Cl |
| t12: heme: `FE HEM`, `NA HEM`, `CHA HEM` | Fe, **N** (nitrogênio da porfirina), C |
| t13: ligante: `CL1 LIG`, `BR LIG`, `C1 LIG` | Cl, Br, C |
| t14: resíduos modificados: `SE MSE`, `CA MSE`, `CD1 PTR`, `HG PTR` | Se, C, C, H |
| t15: nomes de proteína: `HG CYS`, `CA GLY`, `NE ARG`, `OD1 ASP` | H, C, N, O |
| t16: `X1 UNK`, `D1 UNK` | Erro listando os 2 átomos |

**c) Regressão:** a ubiquitina deu os mesmos valores de antes em He (1047.412 Å², também com `-ffast-math`) e em N₂ (1481.841 Å², mobilidade 1.369370e-05).

### 5.6 Interpretação

- **O item 1.5 produzia resultados muito errados sem aviso** com arquivos comuns: a CCS da ubiquitina caiu para 17% do valor correto só por causa da letra da cadeia. Resultados antigos calculados com PQR que tenham cadeia, código de inserção ou número de colunas diferente do esperado devem ser recalculados.
- **O item 1.6 afetava íons e metais.** Para proteínas sem íons, como a ubiquitina deste repositório, o resultado não muda.
- O resumo "PQR file" e "Elements" permite conferir rapidamente se o arquivo foi lido como esperado (número de átomos, carga total, composição).

### 5.7 Achado novo: elementos sem parâmetros LJ nas tabelas

Durante os testes, verificou-se que **várias linhas das tabelas têm ε = σ = 0**:

| Tabela | Elementos de interesse com ε = σ = 0 |
|---|---|
| `config/AtomsMLJHe.csv` | **P**, Cl, K, Ca, Mg, Mn, Zn, Cu, Ni, Co, Se, Br, I, Cd, Hg |
| `config/AtomsMLJN2.csv` | Cl, K, Ca, Mg, Mn, Zn, Cu, Ni, Co, Se, Br, I, Cd, Hg |

Um átomo desses **não tem repulsão de curto alcance**: interage com o gás só pela carga (termo íon–dipolo induzido, que é atrativo e vai com r⁻⁴). Sem a repulsão do LJ, nada impede o gás de chegar arbitrariamente perto da carga, e a integração perde a conservação de energia.

**Teste (t10, 6 íons sem LJ):**
- He: 4 de 160 trajetórias (2,5%) excluídas por não conservar energia, com aviso.
- N₂: 19 de 160 (11,9%) → **o programa abortou** pelo limite de 5% do item 1.3.

Antes das correções do item 1.3, esse caso teria produzido uma CCS sem nenhum aviso.

**Situação:** registrado como item novo no relatório de análise (2.6.1, severidade **Alta**). Neste momento **as tabelas não foram alteradas**, porque escolher parâmetros LJ é uma decisão científica. Depois, o P da tabela de He foi corrigido (seção 8). Recomenda-se definir ε e σ para esses elementos, principalmente **P na tabela de He**, que afeta qualquer ácido nucleico ou resíduo fosforilado (o commit `aa1e59d` atualizou Si e P só na tabela de N₂).

### 5.8 Limitações

- A regra 3 usa uma lista fixa de elementos de duas letras. Um `HETATM` com outro elemento de duas letras e nome diferente do resíduo (por exemplo `CO1` para cobalto num ligante) seria lido pela primeira letra (C). Nesses casos, basta escrever o nome com maiúscula e minúscula (`Co1`); a linha "Elements" permite conferir.
- `HETATM` inclui águas presentes no arquivo. O programa informa quantas foram lidas, mas não as remove.
- Vários modelos: só o primeiro é calculado. O cálculo por modelo (parâmetro "Number of Conformations" do `config.in`, laço `samples`) continua pendente.
- Campos numéricos colados (`-100.123-200.456`) continuam não suportados; agora dão erro com mensagem em vez de resultado errado.

---

## 6. Limitações dos testes

- Os testes usaram poucas trajetórias (160 a 40 000) e servem como **regressão e comparação entre versões**. Eles não são uma validação estatística da CCS. Antes de publicar resultados, recomenda-se rodar com os parâmetros de produção (por exemplo `10 20 500`) e comparar com valores de referência (MOBCAL, IMoS, valores experimentais).
- O bastão de carbonos é uma geometria artificial, escolhida para provocar os erros dos itens 1.2 e 2.8.1.
- Os testes forçados da seção 4 alteram constantes (`dtsf1`, limite de passos) só em cópias temporárias, para exercitar caminhos que não ocorrem com os parâmetros normais.
- Moléculas alongadas e pouco carregadas têm variância alta (muitas trajetórias passam longe da molécula). Comparações entre versões só são válidas com a mesma semente e a mesma entrada, como foi feito aqui.
- Os testes de leitura da seção 5 usam variações artificiais de um único arquivo (ubiquitina). Recomenda-se testar também arquivos reais gerados pelo PDB2PQR e pelo H++ com cadeias, ligantes e íons.

---

## 7. Pendências

- **Item 2.6.1 (restante):** o P em He foi corrigido (seção 8). Falta definir ε e σ para Cl, K, Ca, Mg, Mn, Zn, Cu, Ni, Co, Se, Br, I, Cd e Hg nas duas tabelas. É uma decisão científica, com prioridade alta para sistemas com íons e metais. As tabelas alternativas UFF e DREIDING (`docs/relatorio_potenciais_LJ.md`) cobrem esses elementos, mas precisam de recalibração.
- **Item 1.5 (restante):** cálculo de uma CCS por modelo em arquivos com vários modelos.
- **Item 1.9 (modelo de N₂):** o modelo consistente existe como opção (seção 11). Falta decidir o padrão (0, 1 ou 2) comparando CCS calculadas em N₂ com valores experimentais. A polarizabilidade isotrópica e as 3 orientações fixas continuam como aproximações do método.
- **Busca de `b2max`:** as versões não rotacionadas de `gsang` ainda não informam status nem repetem trajetórias com passo menor (melhoria, não um item do relatório de análise).
- **Item 2.8 (restante):** o teste de `b2max` com valores de `cosx` de outra velocidade continua pendente (mantido para não mudar o resultado, seção 18.5). O `rmaxx` nunca calculado foi resolvido no P8: a busca começa em b = rmax e a variável foi removida (seção 18). O acesso fora dos limites de `cosx` foi corrigido (seção 10).
- **Saída (restante):** o `output.out` já registra `itn`, `inp`, `imp`, temperatura, gás e `m1` (seção 9). Falta a massa do íon (`m2`).
- **`ipr` e número de conformações:** são lidos e validados, mas não são usados pelo cálculo (seção 9).

---

## 8. Correção parcial do item 2.6.1: P na tabela de He

**Data:** 2026-12-23.

### 8.1 Problema

O P tinha ε = σ = 0 em `config/AtomsMLJHe.csv`. Sem repulsão de curto alcance, um átomo
de P interage com o He só pela carga (seção 5.7). Isso afeta ácidos nucleicos,
fosfolipídios, resíduos fosforilados e cofatores como ATP e PLP.

### 8.2 Origem do problema

Nenhuma versão do MOBCAL para He tem P:

- no `mobcal.f` original (grupo Jarrold, versão 06/15/00), os elementos são só H, C, N, O,
  Na, Si, S e Fe;
- nas versões modificadas (`mobcal_He_mobil2.f`, `mobcalHENew.f90` e cópias), o bloco
  `c phosphorous` existe, mas está vazio.

O `mobcal_N2.f` tem P (UFF combinado com o N do UFF), e por isso a tabela de N₂ já tinha
valor. A origem de todos os parâmetros está descrita em
[relatorio_potenciais_LJ.md](relatorio_potenciais_LJ.md), seção 2a.

### 8.3 Correção

O P da tabela de He recebeu **os valores do Si**: ε = 1.35 meV = 2.1629393955×10⁻²² J e
σ = 3.5 Å. É a mesma convenção que o MOBCAL usa para S e Fe ("same as silicon"). A massa
não mudou.

| Arquivo | Linha do P antes | Linha do P depois |
|---|---|---|
| `config/AtomsMLJHe.csv` | `P 30.9738 0 0` | `P 30.9738 2.1629393955E-022 3.5E-010` |
| `config/AtomsMLJHe_IUPAC.csv` | `P 30.973761998 0 0` | `P 30.973761998 2.1629393955E-022 3.5E-010` |

O P de `config/AtomsMLJN2.csv` **não foi alterado**.

### 8.4 Verificação

**a) Leitura e aviso.** ATP isolado tirado de `pqr_files/21_1jst_pH7.pqr` (43 átomos,
3 P, carga −4). He, 1 conformação, `itn=10 inp=48 imp=512`:

| Tabela | Aviso de P sem LJ | CCS (Å²) | Perdidas | Repetidas com passo menor |
|---|---|---|---|---|
| Antes (P = 0) | sim ("3 atom(s) of element P have no LJ parameters") | 177.09 | 0 | 0 |
| Depois (P = Si) | não | 177.53 (+0.25 %) | 0 | 0 |

No ATP, os P ficam cercados pelos O do fosfato, e o He quase não chega neles. Por isso a
diferença na CCS é pequena e não houve falhas de energia nem antes. O efeito deve ser
maior quando o P está exposto ou carregado.

**b) Proteínas fosforiladas.** Os quatro PQR novos com P (`pqr_files/21` a `24`, ver
`pqr_files/DESCRICAO_PQR.md`) são lidos sem aviso para o P. O `22_1pfh_pH7.pqr` (1 P)
rodou em He sem trajetórias perdidas (CCS = 1161.6 Å²).

### 8.5 Limitações

- O valor do Si é uma convenção e não um ajuste para o P. Os campos de força dão para o
  par P–He um ε cerca de 2.5× maior (UFF + He: 3.41 meV / 3.125 Å; DREIDING + He:
  3.50 meV / 3.127 Å).
- Não houve teste de um caso com P exposto e carregado, nem comparação com CCS
  experimental de uma molécula com P.
- Os outros 14 elementos sem parâmetros continuam pendentes (seção 7).

---

## 9. Correção do item 1.7 (2.7): leitura e validação do `config.in`

**Data:** 2026-12-23.

### 9.1 Problema

O README promete valores-padrão para os parâmetros do `config/config.in`, mas o código só
fazia `sstream >> numberOfConformations >> itn >> inp >> imp >> ipr >> temperature >> gas`
para **cada linha** do arquivo, sem nenhuma validação. Como consequência:

- os valores-padrão do README (10, 20, 500, 1000, 300 K) não existiam;
- campos ausentes ou com zero ficavam com 0, o que causava divisão por zero ou
  travamento;
- a **última** linha do arquivo era a que valia, então uma segunda linha substituía a
  primeira sem aviso;
- texto num campo numérico interrompia a leitura em silêncio.

A parte do `gas` já tinha sido corrigida (seção 1).

### 9.2 Correção

Nova função `readConfig` ([src/fhandler.cpp:207](../src/fhandler.cpp#L207), declarada em
`headers/fhandler.hpp`), chamada no início de `fcoordinates`, que retorna o novo status 4
em caso de erro:

| Situação | Comportamento |
|---|---|
| Arquivo ausente | Erro: `cannot open config/config.in` |
| Sem linha de parâmetros (vazio, só comentários ou linhas em branco) | Erro |
| Linhas em branco e linhas começando com `#` | Ignoradas |
| Mais de uma linha de parâmetros | Vale a **primeira**, com aviso |
| Mais de 7 campos | Só os 7 primeiros são usados, com aviso |
| Campo não numérico, ou decimal em campo inteiro (`abc`, `10.5`) | Erro, indicando o campo |
| `conformations`, `itn`, `inp`, `imp` ausentes ou < 1 | Padrões 1, 10, 20, 500 |
| `ipr` ausente ou negativo | Padrão 1000 (`ipr = 0` é válido) |
| Temperatura ausente | Padrão 300 K (na prática nunca acontece: ver 9.4) |
| Temperatura ≤ 0 | Erro |
| `gas` ausente | Erro; valores diferentes de 1 e 2 continuam sendo erro em `main` |
| `conformations` > 1 | Aviso: só a primeira conformação é calculada |
| Separadores | Tabulação ou espaço; final de linha CRLF (Windows) aceito |

Os valores usados são impressos no início, por exemplo:

```
Parameters (config/config.in): conformations = 1, itn = 10, inp = 20, imp = 500, ipr = 0, temperature = 298 K, gas = 1
Default value used for: conformations (was 0), itn (was 0), inp (was 0), imp (was 0)
```

O `output.out` passou a ter uma linha com os parâmetros do cálculo:

```
Parameters: itn = 5, inp = 10, imp = 50, temperature = 298.00 K, gas = N2 (m1 = 28.0134 u)
```

O `README.md` e o `config/Readme.txt` foram atualizados:
- foi removido o CO₂ (gás 3), que não está implementado;
- `ipr` e o número de conformações estão documentados como lidos mas não usados;
- a temperatura está documentada como obrigatória na prática;
- foram documentados os erros e os avisos.

Arquivos alterados: `src/fhandler.cpp`, `headers/fhandler.hpp`, `src/hpccs.cpp`,
`README.md`, `config/Readme.txt`.

### 9.3 Verificação

Os testes usaram uma cópia compilada (`makefilegcc`, sem avisos de compilação), o
acetaminofeno em He e o binário anterior para comparar.

**Casos de erro.** Todos terminam com código de saída 1 e a mensagem indicada:

| # | `config.in` | Binário anterior | Binário novo |
|---|---|---|---|
| 1 | ausente | "gas must be 1 or 2" (mensagem enganosa) | `Error: cannot open config/config.in` |
| 2 | vazio | (não testado) | `Error: config/config.in has no parameter line` |
| 3 | só comentário e linhas em branco | (não testado) | `Error: … has no parameter line` |
| 4 | `1 10 20` (incompleto) | "gas must be 1 or 2" | `Error: … field 7 (gas) is missing` |
| 5 | `inp = abc` | (não testado) | `Error: … field 3 (inp) is not a valid integer: "abc"` |
| 6 | `itn = 10.5` | (não testado) | `Error: … field 2 (itn) is not a valid integer: "10.5"` |
| 7 | temperatura 0 | **travou** (interrompido após 120 s) | `Error: … temperature must be > 0 K, got 0` |
| 8 | temperatura −5 | (não testado) | `Error: … temperature must be > 0 K, got -5` |
| 9 | gás 3 | (erro já existente) | `Error: gas must be 1 (He) or 2 (N2)` |
| 10 | gás 0 | (erro já existente) | `Error: gas must be 1 (He) or 2 (N2)` |

**Casos válidos:**

| # | `config.in` | Binário anterior | Binário novo |
|---|---|---|---|
| 11 | `1 5 10 50 1000 298.0 1` | CCS 72.90802 Å² | CCS 72.90802 Å² (**idêntica**) |
| 12 | `0 0 0 0 0 298.0 1` | **floating point exception** (exit 136) | padrões itn 10, inp 20, imp 500, ipr 0 → 100000 trajetórias, CCS 70.566 Å² |
| 13 | comentário + linha em branco + linha válida | — | igual ao caso 11 |
| 14 | linha com CRLF | — | igual ao caso 11 |
| 15 | espaços em vez de tab, 9 campos | — | igual ao 11, com aviso de campos extras |
| 16 | linha válida + segunda linha `2 3 4 5 6 7 2` | **usou a 2ª linha sem aviso**: N₂, 7 K, 60 trajetórias, CCS 2141.6 Å² | usou a 1ª, com aviso → igual ao caso 11 |
| 17 | conformações 3, `ipr = −1` | — | ipr → 1000 (padrão), aviso de conformações > 1 |

Com um `config.in` correto (caso 11), o resultado é idêntico bit a bit ao da versão
anterior.

### 9.4 Limitações

- Os campos são posicionais. Como o gás (campo 7) é obrigatório, não dá para omitir a
  temperatura (campo 6) e informar o gás. O padrão de 300 K só se aplicaria a uma linha
  que termina no campo 5, que é rejeitada por falta do gás. O README foi ajustado para
  dizer isso.
- `ipr` e o número de conformações são validados, mas continuam sem uso no cálculo.
- Não há limite superior para `itn`, `inp` e `imp`. Valores muito grandes só aumentam o
  tempo de cálculo.


---

## 10. Correção do item 1.8: limite do array `cosx` na busca de `b2max`

### 10.1 Problema

Em [src/mobil2.cpp](../src/mobil2.cpp), a busca do parâmetro de impacto máximo
(`b2max`) aumenta `b` em passos de `dbst2` e guarda o cosseno do ângulo de
espalhamento em `double cosx[2500]`. Na versão anterior:

- **Escrita fora do array:** se o gás ainda era desviado depois de 2500 pontos, o laço
  escrevia em `cosx[2500]`, uma posição além do fim. Isso é estouro de buffer na pilha
  (comportamento indefinido).
- **Mensagem errada:** a mensagem de erro dizia "greater than 500", mas o limite real era
  2500 pontos.
- **Limite fixo:** o limite valia b ≈ √(2500·dbst2)·ro ≈ 152 Å, independente do tamanho
  da molécula. Moléculas muito grandes poderiam não convergir.
- **Código duplicado:** os blocos de He e N₂ eram cópias, mudando só a função de
  espalhamento.

### 10.2 Correção

- Um bloco único para He e N₂, que escolhe `gsangHe` ou `gsangN2` por ponteiro de função.
- `cosx` passou a ser `std::vector<double>` com tamanho calculado (parte opcional):
  ```cpp
  const double bLimit = fmax(sqrt(2500.0 * dbst2) * ro, 3.0 * (rmax + romax));
  const int maxbst = std::max(2500, (int)ceil((bLimit / ro) * (bLimit / ro) / dbst2));
  std::vector<double> cosx(maxbst, 0.0);
  ```
  O limite é o maior entre o antigo (≈ 152 Å) e 3 × (maior distância de um átomo ao
  centro de massa + alcance do potencial). Para moléculas pequenas e médias,
  `maxbst = 2500`, igual ao antigo.
- O índice é verificado antes de escrever (`ibst >= maxbst`). Se a busca não converge, o
  programa para com uma mensagem que diz o ponto de velocidade, o `b` alcançado, o limite
  e o `rmax`, e `mobil2` retorna 1:
  ```
  Error: b2max search did not converge for velocity point 1 of 4: the gas is still
  deflected at b = … A (limit of … points; largest distance of an atom from the center
  of mass = … A)
  ```

### 10.3 Verificação

**a) Regressão:** a CCS é idêntica à da versão anterior:

| Molécula | Gás | `config.in` | Anterior | Nova |
|---|---|---|---|---|
| Acetaminofeno | He | `1 5 10 50` | 72.90802 Å² | 72.90802 Å² |
| Acetaminofeno | N₂ | `1 5 10 50` | 163.2513 Å² | 163.2513 Å² |
| Ubiquitina | He | `1 2 4 20` | 1047.412 Å² | 1047.412 Å² |
| 10_4avt (carga 31) | He | `1 1 4 2` | 11839.86 Å² | 11839.86 Å² |

**b) Margem da busca** (cópia de diagnóstico que imprime `maxbst` e o ponto onde a busca
para):

| Molécula | `rmax` | `maxbst` | Busca parou em | b correspondente |
|---|---|---|---|---|
| Acetaminofeno | — | 2500 | ibst = 18 | — |
| Ubiquitina | — | 2500 | ibst = 97 | — |
| 10_4avt | 60.1 Å | **3934** (limite 190.8 Å) | ibst = 459 a 498 | 65.2 a 67.9 Å |

Mesmo na maior molécula testada, a busca para em menos de 20 % do limite antigo. O
estouro do array não acontece com as moléculas atuais. A correção protege contra casos
extremos e o limite novo cresce com a molécula.

O tempo do 10_4avt foi o mesmo nas duas versões (2 min 17 s e 2 min 18 s), sem
trajetórias perdidas.

**c) AddressSanitizer, com o limite forçado para 8 pontos:**

| Versão | Resultado |
|---|---|
| Anterior | `stack-buffer-overflow` (WRITE) em `mobil2.cpp:230` |
| Nova | mensagem de erro clara, código de saída 1, sem erro do ASan |

As cópias de diagnóstico e de ASan ficaram fora do repositório. O código do repositório
não tem nenhuma das duas modificações.

### 10.4 Limitações

- O limite de 3 × (rmax + romax) é uma margem empírica. Ele não é derivado do alcance
  real do potencial.
- Se a busca não converge, o cálculo inteiro para. Não há tentativa de continuar com um
  limite maior.
- A forma da busca (passos em b² com `cmin = 0.0005`) é a mesma do MOBCAL e não mudou.

---

## 11. Correção do item 1.9: modelo de N₂, força consistente e `kT`

### 11.1 Problema

O potencial de N₂ ([src/potentialN2.cpp](../src/potentialN2.cpp)) é calculado com o N₂
alinhado nos eixos x, y e z (V₁, V₂, V₃) e combinado com pesos de Boltzmann
wᵢ = exp(−Vᵢ/kT) / Σ exp(−Vⱼ/kT):

- **Força inconsistente:** o potencial usado é V = Σ wᵢVᵢ, mas a força é −Σ wᵢ∇Vᵢ. Como
  os pesos dependem da posição, falta o termo Σ Vᵢ∇wᵢ. A força não é o gradiente do
  potencial, e a energia não é conservada exatamente nem com integração perfeita.
- **`kT` fixo:** `xkT = 500.0 * xk` nas 4 variantes de `dljpotN2`, independente da
  temperatura do `config.in`. Vem do `mobcal_N2.f` (`xkT=500.d0*xk`), sem justificativa
  documentada.

### 11.2 Correção

Os parâmetros LJ de N₂ foram ajustados com o modelo do MOBCAL, então **o padrão não
mudou**. Foi acrescentado um 8º campo, opcional, ao `config.in`:

| Campo 8 | Potencial | Força | kT |
|---|---|---|---|
| 0 ou ausente (padrão) | Σ wᵢVᵢ (MOBCAL) | −Σ wᵢ∇Vᵢ | 500 K |
| 1 | −kT·ln[(1/3) Σ exp(−Vᵢ/kT)] | −Σ wᵢ∇Vᵢ (igual) | 500 K |
| 2 | −kT·ln[(1/3) Σ exp(−Vᵢ/kT)] | −Σ wᵢ∇Vᵢ (igual) | k·T do `config.in` |

- Nos modos 1 e 2, o potencial é uma energia livre cujo gradiente exato é Σ wᵢ∇Vᵢ, a
  força que o código já calculava. Força e potencial ficam consistentes, sem custo extra.
- **O fator 1/3 é necessário.** Longe da molécula, os três Vᵢ tendem a 0. Sem o fator, o
  potencial tenderia a −kT·ln 3 em vez de 0. Na primeira versão da correção, sem o fator,
  a busca da posição inicial não terminava; o problema apareceu nos testes e foi
  corrigido antes da medição abaixo.
- No código, a mudança é uma linha por variante de `dljpotN2`:
  `if (n2model != 0) pot = pot_min - xkT * log(Ptfn / 3.0);` (`Ptfn` já é
  Σ exp(−(Vᵢ − V_min)/kT)). `xkT` vem da global `n2xkT`, definida em `readConfig`. Depois do item P2
  (seção 13), essa linha fica numa função única, `n2Combine`, usada pelas 4 variantes.
- Validação: valores diferentes de 0, 1 e 2 são erro. Com He, um valor diferente de 0 gera
  aviso e é ignorado. O modelo é impresso no início e gravado no `output.out`
  (`N2 model = 0 (kT = 500.00 K)`).
- README e `config/Readme.txt` documentam o campo 8.

### 11.3 Verificação

Config `1 2 4 20 1000 298.0 2` (160 trajetórias de Monte Carlo). O `erat` final de cada
trajetória foi registrado numa cópia de diagnóstico, fora do repositório.

**a) Regressão:** com o campo 8 ausente ou igual a 0, a CCS é idêntica à da versão
anterior (build da seção 10):

| Molécula | Anterior | Nova (campo 8 ausente) | Nova, modo 0 |
|---|---|---|---|
| Acetaminofeno | 163.2513 Å² | 163.2513 Å² | 163.2513 Å² |
| Melitina (carga +3) | 1006.112 Å² | 1006.112 Å² | 1006.112 Å² |
| Ubiquitina (carga +4) | 1481.841 Å² | 1481.841 Å² | 1481.841 Å² |
| Acetaminofeno em He (`1 5 10 50`) | 72.90802 Å² | 72.90802 Å² | — |

**b) CCS nos três modos:**

| Molécula | Modo 0 | Modo 1 | Modo 2 (298 K) | Modo 2 vs 0 |
|---|---|---|---|---|
| Acetaminofeno | 163.2513 | 163.2513 | 169.4579 | +3.8 % |
| Melitina | 1006.112 | 1006.112 | 995.076 | −1.1 % |
| Ubiquitina | 1481.841 | 1481.841 | 1479.985 | −0.13 % |

O modo 1 dá a mesma CCS do modo 0 (7 algarismos), porque a força, que define a
trajetória, é a mesma. O potencial só entra no teste de energia e nos critérios de início
e fim da trajetória. O modo 2 muda os pesos, e com eles a força. O efeito é maior em
moléculas pequenas, onde mais trajetórias passam perto dos átomos. O tempo de cálculo foi
o mesmo nos três modos.

**c) Conservação de energia, |erat − 1|:**

| Molécula | Modo | Mediana | p90 | Máximo | > 1e-2 (falha) |
|---|---|---|---|---|---|
| Acetaminofeno | 0 | 1.3e-8 | 4.6e-7 | 1.4e-5 | 0 |
| Acetaminofeno | 1 | 3.0e-10 | 5.8e-7 | 1.4e-5 | 0 |
| Acetaminofeno | 2 | 2.0e-10 | 7.0e-7 | 4.0e-5 | 0 |
| Melitina | 0 | 4.6e-9 | 6.3e-7 | 2.7e-5 | 0 |
| Melitina | 1 | 2.0e-11 | 6.8e-7 | 2.7e-5 | 0 |
| Melitina | 2 | 2.0e-11 | 7.0e-7 | 1.8e-4 | 0 |
| Ubiquitina | 0 | 8.0e-9 | 4.0e-6 | 1.6e-5 | 0 |
| Ubiquitina | 1 | 2.0e-10 | 4.1e-6 | 1.6e-5 | 0 |
| Ubiquitina | 2 | 3.0e-10 | 5.6e-6 | 4.4e-5 | 0 |

- A mediana cai de 40 a 200 vezes nos modos 1 e 2: é a parte do erro que vinha do termo
  que faltava na força.
- A cauda (p90, máximo) quase não muda: ela vem do erro de integração, que é o mesmo nos
  dois modos.
- Com kT = 500 K, o erro do modelo do MOBCAL fica cerca de mil vezes abaixo do limite de
  falha (1e-2). Isso confirma a severidade média: a inconsistência existe, mas não causa
  falhas nesses casos.

**d) Estresse com kT baixo** (melitina; kT forçado por variável de ambiente numa cópia de
diagnóstico). Com kT pequeno os pesos mudam bruscamente entre as orientações, e o termo
que falta fica grande:

| kT | Modo | Mediana | Máximo | Falhas de energia (repetidas com dt/2) | CCS |
|---|---|---|---|---|---|
| 100 K | 0 | 2.3e-8 | 1.6e-3 | 0 | 1072.57 Å² |
| 100 K | 1 | 2.0e-11 | 1.6e-3 | 0 | 1072.53 Å² |
| 30 K | 0 | 7.0e-8 | **8.9e-2** | **2** | 1042.87 Å² |
| 30 K | 1 | 2.0e-11 | 7.8e-3 | 0 | 1030.65 Å² |

A 30 K, o modelo do MOBCAL teve duas trajetórias fora do limite de energia (uma com 8.9 %
de erro), recuperadas pela repetição com passo menor. Com o potencial consistente, nenhuma
falhou. Nos dois modos nenhuma trajetória foi excluída.

**e) Validação do campo 8:** `3`, `-1` e `abc` dão erro com mensagem; `2` com He dá aviso e
é ignorado; um 9º campo dá aviso.

### 11.4 Limitações

- A escolha do padrão é científica: a CCS em N₂ só muda no modo 2, e os parâmetros LJ de
  N₂ foram ajustados com o modo 0. Antes de mudar o padrão, é preciso comparar com CCS
  experimentais em N₂.
- O modo 2 usa a mesma temperatura para a distribuição de velocidades e para os pesos das
  orientações. Isso é coerente fisicamente, mas o kT = 500 K do MOBCAL pode ter sido
  escolhido de propósito para suavizar os pesos.
- A opção 2 da explicação (manter V = Σ wᵢVᵢ e corrigir a força) não foi implementada: ela
  mudaria a trajetória e a CCS também no kT padrão.
- A polarizabilidade isotrópica do N₂ e as 3 orientações fixas continuam como
  aproximações do método.

---

## 12. Item P1: alocação de memória no laço do potencial

### 12.1 Problema

- **Potencial de He:** as duas variantes de `dljpotHe` que calculam também a força
  (chamadas por `deriv()` em todo passo do integrador) faziam
  `rxyz_vec = new double[numberOfAtoms]`, guardavam a distância de cada átomo e, num
  segundo laço, procuravam a menor (`dmax`), liberando o vetor no fim. Isso dava centenas
  de milhões de `new`/`delete` por cálculo, N escritas e N leituras extras e um segundo
  laço sobre os átomos.
- **`gsangHe`/`gsangN2`:** cada trajetória alocava `fx`, `fy` e `fz` (as coordenadas da
  molécula rotacionada) e os liberava em cada uma das 6 saídas da função.

### 12.2 Correção

- **[src/potentialHe.cpp](../src/potentialHe.cpp):** a menor distância é atualizada no
  próprio laço, `if (rxyz[1] < dmaxx) dmaxx = rxyz[1];`, com a mesma comparação e o mesmo
  valor inicial (`2·romax`) de antes. O vetor, o segundo laço e o `delete` foram
  removidos. O potencial de N₂ já calculava `dmax` sem vetor auxiliar.
- **[src/gsang.cpp](../src/gsang.cpp):** `fx`, `fy` e `fz` apontam para três
  `static thread_local std::vector<double>`, dimensionados na primeira trajetória de cada
  thread e reaproveitados nas seguintes. Os 36 `delete[]` (12 saídas × 3 vetores) foram
  removidos; não há mais como vazar memória ao acrescentar uma saída.

### 12.3 Verificação

**a) Resultado idêntico:** o `output.out` completo (CCS, mobilidade, desvio, contadores)
é igual ao da versão anterior (build da seção 11) em **24 de 24 pares** de execução:
acetaminofeno, melitina, ubiquitina e 10_4avt em He; acetaminofeno e ubiquitina em N₂;
com 1 e 16 threads.

**b) Tempo** (16 núcleos, média de 3 execuções, exceto o 10_4avt com 1):

| Molécula | Gás | `config.in` | Threads | Antes | Depois | Ganho |
|---|---|---|---|---|---|---|
| Acetaminofeno (20 átomos) | He | `1 10 20 200` | 1 | 3.68 s | 3.45 s | 6 % |
| Acetaminofeno | He | `1 10 20 200` | 16 | 0.59 s | 0.51 s | 14 % |
| Ubiquitina (1231 átomos) | He | `1 5 10 200` | 16 | 8.38 s | 7.81 s | 7 % |
| 10_4avt (~32 mil átomos) | He | `1 1 4 2` | 16 | 137.6 s | 130.2 s | 5 % |
| Acetaminofeno | N₂ | `1 5 10 100` | 1 | 18.2 s | 18.3 s | 0 |
| Ubiquitina | N₂ | `1 2 4 20` | 16 | 42.3 s | 42.3 s | 0 |

- O ganho em He é de 5 a 14 %. É maior com muitas threads numa molécula pequena, onde o
  custo fixo e a disputa pelo alocador pesavam mais em relação ao cálculo.
- Em N₂ não há ganho mensurável: o potencial de N₂ não tinha o vetor auxiliar, e a
  alocação por trajetória era desprezível diante do custo do potencial. O ganho em N₂
  depende do item P2.
- O relatório de análise estimava "alto ganho". O ganho medido é moderado: o laço do
  potencial é dominado pelas contas (`sqrt`, divisões), não pela alocação.

**c) AddressSanitizer** (com detecção de vazamentos; acetaminofeno e melitina, He e N₂, 4
threads): nenhum erro de memória e nenhum vazamento.

### 12.4 Limitações

- Os buffers `thread_local` ficam alocados até o fim de cada thread (3 × N doubles por
  thread, cerca de 770 KB por thread no 10_4avt).
- A solução estrutural, rotacionar a trajetória em vez da molécula, continua no item P3-B.

---

## 13. Item P2: trabalho redundante no potencial de N₂

### 13.1 Problema

Cada uma das 4 variantes de `dljpotN2` fazia 6 passagens completas sobre os átomos (3
orientações × 2 sítios de N). Dentro de cada passagem, recalculava os termos que dependem
só do centro do N₂: a distância ao centro (com `sqrt`), o campo elétrico e suas derivadas
(`rx`, `ry`, `rz`, `sum1` a `sum6`), o termo da carga do centro e `const_k`, com umas 5
divisões por átomo. Também havia 3 `if (isamp == …)` no laço mais interno, e os dados de
cada átomo eram lidos 6 vezes.

### 13.2 Correção

[src/potentialN2.cpp](../src/potentialN2.cpp) foi reescrito (de 680 para 217 linhas):

- **Núcleo único:** `n2Orientations<FORCE>` é um template, com e sem força. Ele percorre
  os átomos **uma vez**. Os termos de centro são calculados uma vez por átomo. Só a parte
  dos sítios (distância, LJ, carga do sítio, `dmax`) é repetida para os 6 sítios, cujas
  posições ficam numa tabela constante, sem `if`.
- **Potências por multiplicação:** um `sqrt` e uma divisão por distância. r⁻², r⁻⁶, r⁻⁸,
  r⁻¹² e r⁻¹⁴ saem por multiplicação, no lugar das 4 divisões do LJ e das 3 da carga.
- **Combinação:** a polarizabilidade de cada orientação e a soma dos 2 sítios são feitas
  depois do laço, mantendo o fator 2 dos termos de centro do modelo original (eles entram
  em cada um dos dois sítios).
- **Pesos de Boltzmann e modos do item 1.9:** ficam numa função única, `n2Combine`.
- **Assinaturas:** as 4 de `dljpotN2` não mudaram. Elas viraram funções de poucas linhas,
  então quem as chama (`gsang`, `deriv`) não foi alterado.
- **Constantes:** passaram a ser constantes do arquivo (ligação, cargas,
  polarizabilidade isotrópica, e²/4πε₀). A anisotropia continua suportada: basta mudar
  `N2_DIPOLXX`.

### 13.3 Verificação

**a) Potencial e força, ponto a ponto:** um programa de teste, fora do repositório, chamou
a versão antiga e a nova em 20 000 pontos aleatórios, a 1.5–10 Å de átomos sorteados, para
as 4 variantes e os 3 modos de N₂:

| Molécula | Maior \|ΔV\| (pontos com \|V\| < 50 kT) | Maior diferença na força (relativa a \|∇V\|) | `dmax` |
|---|---|---|---|
| Acetaminofeno | 1.7e-13 kT | 3.6e-13 | 2.2e-16 |
| Ubiquitina | 1.0e-12 kT | 1.1e-12 | 2.2e-16 |
| 10_4avt | 1.5e-11 kT | 1.1e-11 | 2.2e-16 |

As diferenças são de arredondamento (ordem diferente das somas), e crescem com o número
de átomos somados. Em pontos dentro de outro átomo (V ≈ 10⁹ kT), a diferença relativa
fica em 2e-15.

**b) Programa completo:** em **12 de 12 pares** de execução, o `output.out` (CCS,
mobilidade, desvio, contadores) é igual ao da versão anterior em todos os algarismos
impressos. Os testes cobriram acetaminofeno, melitina, ubiquitina, os modos 0, 1 e 2,
1 e 16 threads, e o He (inalterado).

**c) Tempo do programa completo em N₂** (16 núcleos, exceto onde indicado):

| Molécula | `config.in` | Antes | Depois | Ganho |
|---|---|---|---|---|
| Acetaminofeno, 1 thread | `1 5 10 100` | 18.1 s | 4.6 s | 3.9× |
| Acetaminofeno | `1 5 10 100` | 3.14 s | 0.87 s | 3.6× |
| Melitina | `1 2 4 20` | 19.6 s | 4.6 s | 4.3× |
| Ubiquitina | `1 2 4 20` | 42.8 s | 9.9 s | 4.3× |
| Melitina, modo 2 | `1 2 4 20` | 18.5 s | 4.3 s | 4.3× |

**d) Tempo por avaliação do potencial** (variante com força, 1 thread):

| Molécula | Átomos | Antes | Depois | Ganho |
|---|---|---|---|---|
| Acetaminofeno | 21 | 1.55 µs | 0.39 µs | 4.0× |
| Ubiquitina | 1 231 | 89.0 µs | 19.7 µs | 4.5× |
| 10_4avt | ~32 800 | 2379 µs | 555 µs | 4.3× |

O custo por átomo caiu de ~73 ns para ~17 ns. O ganho é maior do que os 2–3× estimados no
relatório de análise, porque, além de tirar o recálculo dos termos de centro, a
reorganização também trocou as divisões por multiplicações.

**e) AddressSanitizer + UndefinedBehaviorSanitizer** (acetaminofeno e melitina, modos 0, 1
e 2, 4 threads): nenhum erro e nenhum vazamento.

### 13.4 Limitações

- O resultado não é idêntico bit a bit, só até o arredondamento. Nos testes, isso não
  mudou nenhum algarismo impresso, mas, como as trajetórias são sensíveis, outros sistemas
  podem mostrar diferenças no último algarismo.
- O laço interno ainda não é vetorizado entre átomos: os 6 sítios são desenrolados por
  átomo. Vetorizar (P5) e usar raio de corte (P4) são os próximos passos.

---

## 14. Item P3-A: rotação da molécula por matriz 3×3

### 14.1 Problema

[src/rotate.cpp](../src/rotate.cpp) gira a molécula com 3 giros sucessivos (z por θ,
plano (z, y) por φ, z por γ). Cada giro convertia cada átomo para coordenadas polares e
de volta: por átomo e por trajetória, 3 `sqrt`, 3 `acos`, 3 `cos`, 3 `sin`, 3 divisões e
6 desvios condicionais. O mesmo código, repetido, existia na versão sem argumentos,
usada para orientar a molécula ao longo de x em `mobil2`.

### 14.2 Correção

- A rotação é a mesma para todos os átomos. A matriz 3×3 é montada **uma vez** aplicando
  os 3 giros aos vetores unitários dos eixos, o que garante a mesma convenção de ordem e
  sinais. Cada átomo custa 9 multiplicações.
- As duas versões de `rotate` (trajetória e orientação inicial) usam a mesma função,
  `rotateMatrix`. O arquivo passou de 140 para 78 linhas, e as assinaturas não mudaram.
- O sorteio da orientação (`asin(2·rnp − 1) + π/2`, uniforme na esfera) não mudou.

### 14.3 Verificação

**a) Rotação, ponto a ponto** (2000 orientações aleatórias por molécula, nas duas versões
de `rotate`), comparando com uma referência calculada em `long double`:

| Molécula | Átomos | Erro da versão antiga | Erro da versão nova |
|---|---|---|---|
| Acetaminofeno | 21 | 4.2e-13 | 8.4e-16 |
| Ubiquitina | 1 235 | 5.0e-12 | 6.9e-16 |
| 10_4avt | 32 774 | **2.4e-10** | 8.7e-16 |
| Bastão sobre o eixo x | 30 | 8.4e-14 | 8.5e-16 |

(Erro relativo ao raio da molécula.) A versão nova tem precisão de máquina. A antiga
perdia precisão no `acos` com argumento perto de ±1, e o erro crescia com o tamanho da
molécula.

**b) Tempo da rotação** (uma chamada):

| Molécula | Antes | Depois | Ganho |
|---|---|---|---|
| Acetaminofeno | 0.58 µs | 0.025 µs | 23× |
| Ubiquitina | 27.5 µs | 1.1 µs | 25× |
| 10_4avt | 734 µs | 35 µs | 21× |

**c) Programa completo** (comparado com o build da seção 13):

| Caso | `config.in` | Antes | Depois | CCS |
|---|---|---|---|---|
| Acetaminofeno He, 1 thread | `1 10 20 200` | 3.47 s | 3.42 s | idêntica (`output.out` igual) |
| Acetaminofeno He, 16 threads (×3) | `1 10 20 200` | 0.50 s | 0.51 s | idêntica |
| Ubiquitina He (×2) | `1 5 10 200` | 7.74 s | 7.80 s | 1032.139 → 1032.117 Å² (−0.002 %) |
| Bastão sobre x, He | `1 2 4 200` | 0.03 s | 0.03 s | idêntica |
| Bastão na diagonal, He | `1 2 4 200` | 0.06 s | 0.04 s | idêntica |
| Acetaminofeno N₂ | `1 5 10 100` | 0.87 s | 0.88 s | idêntica |
| Ubiquitina N₂ | `1 2 4 20` | 9.90 s | 9.88 s | idêntica |
| Bastões sobre x e na diagonal, N₂ | `1 2 4 20` | 0.16 s | 0.16 s | idêntica |
| 10_4avt He | `1 1 4 2` (8 trajetórias) | 128.8 s | 129.6 s | 11839.9 → **12704.3 Å² (+7.3 %)** |

Em 10 de 13 pares o `output.out` é igual. **O tempo total não mudou de forma mensurável**,
como previsto na explicação do item: a rotação ocupava menos de 1 % do tempo.

**d) A diferença no 10_4avt é caos, não erro.** O `b2max` e os parâmetros de impacto são
iguais nas duas versões. Das 8 trajetórias, 6 dão o mesmo ângulo, e 2 (b ≈ 26 Å, dentro
de uma molécula de 60 Å de raio, com várias colisões) dão ângulos diferentes. Para
confirmar, a **versão antiga** foi rodada com a orientação perturbada:

| Versão antiga com rnt × (1 + ε) | CCS | Trajetórias que mudam muito |
|---|---|---|
| ε = 0 | 11839.9 Å² | — |
| ε = 1e-12 | 11030.3 Å² (−6.8 %) | as mesmas 2 |
| ε = 1e-9 | 12389.0 Å² (+4.6 %) | as mesmas 2 |

Uma perturbação de 1e-12 já muda a CCS em 7 % com 8 trajetórias. As trajetórias com
múltiplas colisões são caóticas: o erro de 2.4e-10 da rotação antiga, ou qualquer
arredondamento, se amplifica até mudar o ângulo final. O valor novo está dentro da faixa
de variação. Com muitas trajetórias o efeito some na média (ubiquitina: −0.002 % com
10 000 trajetórias).

**e) AddressSanitizer + UndefinedBehaviorSanitizer** (acetaminofeno e bastão sobre o eixo
x, He e N₂): nenhum erro. Nenhum caso deu "Problem orientating along x axis".

### 14.4 Limitações e consequência para os testes

- O ganho de tempo é desprezível. O item vale como simplificação e ganho de precisão. O
  P3-B (rotacionar o gás em vez da molécula) só se justifica junto com o P4.
- **Para comparar versões do programa**, a igualdade bit a bit só é esperada quando nada
  muda na conta. Qualquer mudança de arredondamento (P2, P3-A, compilador, `-ffast-math`)
  pode mudar trajetórias caóticas. Em moléculas grandes, a comparação precisa de
  trajetórias suficientes para que a diferença fique abaixo do erro estatístico. Com
  `itn = 1` o programa reporta desvio-padrão 0, que não representa o erro real
  (item 2.10).

---

## 15. Itens P3-B e P4: molécula fixa no próprio referencial, raio de corte e octree

### 15.1 Problema

- **P3-B:** a cada trajetória a molécula inteira era rotacionada (O(N) por trajetória) e
  copiada para os buffers `fx`, `fy`, `fz`. Com a molécula girando, nenhuma estrutura
  espacial sobre os átomos podia ser montada uma vez só.
- **P4:** cada avaliação do potencial somava todos os termos (L-J, campo elétrico e, no
  N₂, as cargas dos sítios) sobre **todos** os N átomos. Em proteínas grandes quase todos
  esses átomos estão longe do gás e contribuem pouco.

### 15.2 Correção

**a) P3-B: a molécula não gira mais.** As coordenadas ficam no referencial da molécula
(`molecule->ox/oy/oz`). Cada trajetória carrega só a matriz R (laboratório = R ·
molécula), em [headers/molframe.hpp](../headers/molframe.hpp) e
[src/molframe.cpp](../src/molframe.cpp):

- o potencial leva a posição do gás para o referencial da molécula, q = Rᵀp, e devolve o
  gradiente no laboratório, R·∇;
- no N₂ os 3 eixos de orientação do laboratório viram as linhas de R. O campo elétrico
  volta ao laboratório (E = R e, ∂E = R J Rᵀ), o que mantém o suporte a polarizabilidade
  anisotrópica;
- a trajetória (início ao longo de y, ângulo de espalhamento) não mudou. `rotate()` só
  calcula a orientação ao longo de x em `mobil2`. A versão por trajetória e os buffers
  `thread_local` do P1 foram removidos;
- `gsang`, `diffeq` e `deriv` recebem `const MolFrame &` no lugar de `fx/fy/fz`.

**b) Laços exatos reescritos para vetorizar** (o padrão, sem corte):

- **He:** um único laço com potências de 1/r por multiplicação.
- **N₂:** os 6 sítios usam |c ∓ s|² = c² + s² ∓ 2c·s. O gradiente de cada orientação é
  acumulado como V + W·s (coeficientes de c e de s), só com escalares, e o laço sobre os
  átomos vetoriza (`omp simd`). O N₂ exato ficou 2,7× mais rápido que no P2.

**c) P4: campo 9 do `config.in`, raio de corte em Å** (0 ou ausente = soma exata, o
padrão). Com rc > 0, em `setupPotentialData()`, chamada uma vez em `mobil2`:

- **Octree sobre os átomos** (folhas de até 16 átomos). Cada nó interno tem 14
  pseudopartículas (6 centros de face e 8 vértices do cubo) com pesos de norma mínima, que
  reproduzem até o quadrupolo a carga (campo elétrico) e o c6 = 4εσ⁶ (cauda da dispersão)
  dos seus átomos.
- **Abertura dos nós:** um nó de raio a é aberto se d < dopen = max(a/θ, rc + a), com
  θ = 0,35. Vira pseudopartículas se d > dfar = 1,15·dopen. Entre os dois, as duas formas
  são somadas com peso suave w(d) (*smoothstep*), e o gradiente de w entra na força. Por
  isso o potencial e a força continuam contínuos e a força é o gradiente exato do
  potencial aproximado. Como dopen ≥ rc + a, todo átomo a menos de rc do gás está numa
  folha aberta.
- **He:** os átomos das folhas abertas entram com o L-J e o campo exatos; as
  pseudopartículas, com o campo e −c6/r⁶. Não precisa de função de chaveamento.
- **N₂:** os termos exatos dos sítios (L-J e cargas dos 2 N e do centro) são somados sobre
  as células de tamanho rc em volta do gás, com peso S(r) (chaveamento do CHARMM entre
  rc − 2 Å e rc). A octree dá o campo e, com peso 1 − S(r), as expansões dos termos dos
  sítios em s/r:
  - carga: pc·K·q·(3(c·s)² − c²s²)/c⁵ (os monopolos dos sítios e do centro se cancelam);
  - L-J: 2c12/c¹² − c6(2/c⁶ − 6s²/c⁸ + 48(c·s)²/c¹⁰).
- **Avaliação:** o percurso da árvore só junta as fontes (átomos das folhas e
  pseudopartículas) num buffer por thread; um único laço vetorizado faz a conta.
- **Validação:** rc tem que ser ≥ 2·σmax (+ 0,55 Å no N₂) + 0,1 Å, para o `dmax` continuar
  exato. Um valor menor é erro (`mobil2` retorna 4 e o programa sai com código 1). Um
  valor negativo ou não numérico é erro na leitura do `config.in`.
- **Registro:** a tela mostra o modo do potencial, e o `output.out` registra
  `L-J cutoff = … A (octree)` ou `exact potential (no cutoff)`.

### 15.3 Arquivos alterados

| Arquivo | Alteração |
|---|---|
| [headers/molframe.hpp](../headers/molframe.hpp), [src/molframe.cpp](../src/molframe.cpp) | **Novos:** `MolFrame` e orientações; `PotData` (átomos por célula, octree, pseudopartículas); chaveamento; percurso com mistura suave; `setupPotentialData()` |
| [src/potentialHe.cpp](../src/potentialHe.cpp), [src/potentialN2.cpp](../src/potentialN2.cpp) | Reescritos: referencial da molécula, laços vetorizados, caminho com octree |
| [headers/potentialHe.hpp](../headers/potentialHe.hpp), [headers/potentialN2.hpp](../headers/potentialN2.hpp) | Assinaturas com `const MolFrame &` |
| [src/gsang.cpp](../src/gsang.cpp), [src/diffeq_deriv.cpp](../src/diffeq_deriv.cpp), [headers/diffeq_deriv.hpp](../headers/diffeq_deriv.hpp) | `MolFrame` no lugar de `fx/fy/fz`; `ymin/ymax` a partir de R |
| [src/rotate.cpp](../src/rotate.cpp), [headers/rotate.hpp](../headers/rotate.hpp) | Só a orientação ao longo de x |
| [src/mobil2.cpp](../src/mobil2.cpp) | `orientFrame` e `setupPotentialData()` depois da orientação (retorno 4 em erro) |
| [src/fhandler.cpp](../src/fhandler.cpp), [src/globals.cpp](../src/globals.cpp), [headers/globals.hpp](../headers/globals.hpp) | Campo 9 (`ljcutoff`) |
| [src/hpccs.cpp](../src/hpccs.cpp) | Corte registrado no `output.out`; código de retorno 4 |
| `Makefile`, `makefilegcc`, `makefileintel` | `molframe.o` |
| [README.md](../README.md), [config/Readme.txt](../config/Readme.txt) | Campo 9 |

### 15.4 Verificação

**a) Ponto a ponto, modo exato contra a versão antiga** (molécula rotacionada, potenciais
do P3-A). Pontos aleatórios a 2–15 Å de um átomo, orientações aleatórias:

| Molécula | Gás | \|ΔV\| máx. | Gradiente (relativo) | `dmax` |
|---|---|---|---|---|
| Acetaminofeno (21 átomos) | He / N₂ | 1e-13 kT | 2e-14 / 6e-13 | 1e-15 |
| Ubiquitina (1 235) | He / N₂ | 4e-13 / 2e-12 kT | 3e-14 / 9e-12 | 3e-15 |
| 10_4avt (32 774) | He / N₂ | 1e-12 / 3e-11 kT | 2e-13 / 2e-11 | 2e-14 |

**b) Erro do corte (rc = 12 Å)** contra a soma exata, nos pontos com |V| < 50 kT:

| Molécula | Gás | \|ΔV\| mediana | \|ΔV\| p99 | \|ΔF\| mediana | \|ΔF\| p99 |
|---|---|---|---|---|---|
| Acetaminofeno | He | 4e-18 kT (exato: tudo dentro de rc) | 3e-14 kT | — | — |
| Ubiquitina | He | 7e-5 kT | 7e-4 kT | 7e-5 kT/Å | 5e-4 kT/Å |
| 10_4avt | He | 3e-4 kT | 4e-3 kT | 5e-4 kT/Å | 3e-3 kT/Å |
| Acetaminofeno | N₂ | 6e-6 kT | 6e-5 kT | 7e-6 kT/Å | 4e-5 kT/Å |
| Ubiquitina | N₂ | 6e-4 kT | 5e-3 kT | 5e-4 kT/Å | 2e-2 kT/Å |
| 10_4avt | N₂ | 2e-3 kT | 2e-2 kT | 3e-3 kT/Å | 2e-2 kT/Å |

O potencial típico nesses pontos é de 1 a 5 kT. Antes da octree (só o corte, sem o rabo
do L-J) o erro era 40 a 100× maior (5e-3 kT na ubiquitina em He, 8e-2 kT no 10_4avt em N₂).

**c) Força = gradiente do potencial:** diferenças finitas centradas contra o gradiente
analítico dão erro relativo de 1e-7 a 5e-7, com e sem corte (com n2model = 1; com
n2model = 0 a diferença de 2 a 3 é a inconsistência conhecida do item 1.9).

**d) Ajuste de θ e da faixa de mistura** (10_4avt, µs por avaliação a 3–6 Å da superfície;
mediana de \|ΔV\| em kT):

| θ / mistura | He: tempo | He: erro | N₂: tempo | N₂: erro |
|---|---|---|---|---|
| 0,35 / 0,30 | 59 | 2e-4 | 128 | 2e-3 |
| **0,35 / 0,15 (escolhido)** | **45** | **3e-4** | **101** | **2e-3** |
| 0,50 / 0,15 | 30 | 6e-4 | 72 | 5e-3 |
| 0,70 / 0,15 | 25 | 1e-3 | 66 | 7e-3 |

**e) Tempo por avaliação** (1 thread, pontos a 3–6 Å da superfície, o pior caso para a
árvore):

| Molécula | He: exato | He: rc 12 | N₂: exato | N₂: rc 12 |
|---|---|---|---|---|
| Acetaminofeno | 0,07 µs | 0,14 µs | 0,29 µs | 0,51 µs |
| Ubiquitina | 2,2 µs | 6 µs | 9,2 µs | 19 µs |
| 10_4avt | 65 µs | 45 µs | 235 µs | 101 µs |

Referência: no P2 o N₂ custava 555 µs por avaliação no 10_4avt (seção 13), e o laço exato
novo custa 235 µs.

**f) Programa completo, modo exato, P3 contra P4** (16 threads):

| Caso | `config.in` | P3 | P4 | CCS |
|---|---|---|---|---|
| Acetaminofeno He | `1 10 20 200` | 0,51 s | 0,43 s | idêntica (`output.out` igual) |
| Acetaminofeno N₂ | `1 5 10 100` | 0,88 s | 0,67 s | idêntica |
| Ubiquitina He | `1 5 10 200` | 7,82 s | 4,74 s | 1032,117 → 1032,120 Å² (+3e-6) |
| Ubiquitina N₂ | `1 2 4 20` | 9,81 s | 4,65 s | idêntica |
| Bastões sobre x e na diagonal, He e N₂ | `1 2 4 200` / `1 2 4 20` | 0,03–0,16 s | 0,03–0,14 s | idênticas |
| 10_4avt He | `1 2 4 4` | 130,3 s | 78,3 s | 11796,6 → 11789,9 Å² (−0,06 %) |

Em 7 de 9 pares o `output.out` é igual. As duas diferenças são de arredondamento
amplificado por trajetórias caóticas (seção 14.3 d). O modo exato ficou de 1,2 a 2,1× mais
rápido: sem a rotação por trajetória e com os laços vetorizados.

**g) Programa completo, corte de 12 Å contra exato** (mesma semente; o erro estatístico é
o desvio-padrão dividido por √itn):

| Caso | `config.in` (trajetórias) | Exato | rc = 12 Å | Diferença | Erro estatístico | Tempo exato → corte |
|---|---|---|---|---|---|---|
| Ubiquitina He | `1 10 20 300` (60 000) | 1053,02 Å² | 1053,22 Å² | +0,02 % | 0,75 % | 26,7 s → 43,1 s |
| Ubiquitina N₂ | `1 10 10 20` (2 000) | 1372,27 Å² | 1384,52 Å² | +0,9 % | 2,2 % | 22,1 s → 14,9 s |
| 10_4avt He | `1 4 4 16` (256) | 11418,5 Å² | 11467,2 Å² | +0,4 % | 4 % | 85,4 s → 27,6 s |
| 10_4avt N₂ | `1 1 4 4` (16) | 13935,5 Å² | 13167,6 Å² | −5,5 % | não estimável (itn = 1) | **1207 s → 112 s (10,8×)** |
| 10_4avt N₂ (depois do P8) | `1 4 4 16` (256) | 12619,1 Å² | 12420,6 Å² | −1,6 % | 5,4 % (corte), 8,4 % (exato) | 277 s → 24,6 s (11,3×) |

Nas três primeiras linhas as diferenças ficam dentro do erro estatístico. No 10_4avt em
N₂ há só 16 trajetórias e `itn = 1`, então a diferença de −5,5 % não pode ser separada do
caos (no 10_4avt em He, 8 trajetórias já variam 7 % com uma perturbação de 1e-12, seção
14.3 d). Essa linha mede o tempo, não a precisão. A validação com 256 trajetórias, feita depois do P8 (última linha, seção 18.4 d), deu −1,6 %, dentro do erro estatístico. Em nenhum caso houve trajetória
perdida ou não iniciada. No programa completo o ganho do corte é maior que no
microbenchmark, porque a busca de `b2max` e o começo e o fim das trajetórias acontecem
longe da molécula, onde quase tudo vira pseudopartícula.

**h) Entradas inválidas:** campo 9 = 3 (abaixo do mínimo de 7,8 Å para o acetaminofeno em
N₂), −1 ou `abc` dão mensagem de erro e código de saída 1.

**i) AddressSanitizer + UndefinedBehaviorSanitizer** (acetaminofeno, bastão sobre x e
ubiquitina; He e N₂; com e sem corte; 4 threads): nenhum erro.

### 15.5 Limitações e recomendação

Como usar e como funciona, para quem roda o programa: [guia do corte opcional](guia_corte_opcional.md).


- **O corte só compensa em moléculas grandes.** No He o laço exato vetorizado custa
  ~2 ns por átomo, e a árvore só ganha a partir de algumas dezenas de milhares de átomos.
  Na ubiquitina em He o corte é 1,6× **mais lento**. No N₂ ganha a partir de ~1000 átomos
  (ubiquitina: 1,5×; 10_4avt: 10,8×). Por isso o padrão continua a soma exata.
- **É uma aproximação controlada,** não exata: erro típico de 1e-4 a 1e-3 kT no
  potencial, com força consistente (a energia continua conservada pelo modelo).
- **No N₂, os termos dos sítios além de rc usam a expansão até s²/r²** (s = 0,55 Å). O
  erro relativo desse termo é ~(s/r)² < 0,2 % para r > 12 Å.
- **Parâmetros fixos no código** (θ = 0,35, mistura 0,15, folhas de 16 átomos, faixa do
  chaveamento de 2 Å), escolhidos pela tabela d.
- **CCS com corte no N₂ em molécula grande:** validada depois do P8 com `1 4 4 16` no
  10_4avt (256 trajetórias): −1,6 %, dentro do erro estatístico de 5 a 8 % (tabela g e
  seção 18.4 d).
- **O P5 (vetorização com `omp simd`, divisões trocadas por multiplicações) foi coberto em
  boa parte** pelos laços novos do He e do N₂.

---

## 16. Item P5: vetorização independente das flags do compilador

### 16.1 Problema

O P4 já tinha feito a maior parte do P5: potências de 1/r por multiplicação e `omp simd`
nos laços do N₂ e nos kernels da octree. Restavam três pontos:

- **O laço exato do He não tinha `omp simd`.** Ele só vetorizava porque os makefiles usam
  `-ffast-math`, que autoriza o compilador a reordenar somas. Sem essa flag o laço voltava
  a ser escalar.
- **`fmin`/`fmax` nos laços vetorizados** (menor distância e chaveamento). Sem
  `-ffast-math`, essas funções têm de tratar NaN e o compilador as transforma em chamadas,
  o que derruba a vetorização. No He sem `-ffast-math`, só colocar `omp simd` deixava o
  laço **mais lento** (8,4 → 11,5 µs na ubiquitina) por causa disso.
- **24 `#pragma vector aligned`** (compilador Intel) em `diffeq_deriv.cpp`, `fhandler.cpp`,
  `gsang.cpp` e `mobil2.cpp`. Estavam em laços de 5 ou 6 elementos ou de preparação, sem
  ganho. Além disso, o pragma afirma que os dados estão alinhados, o que não era garantido:
  no Intel isso pode gerar leituras alinhadas sobre dados desalinhados.

### 16.2 Correção

- **Laço exato do He com `#pragma omp simd reduction(+:...) reduction(min:r2min)`.** A
  menor distância é guardada como r² e a raiz é tirada uma vez no fim. Quando nenhum átomo
  está mais perto que 2·romax, o valor inicial 2·romax é devolvido sem passar por
  sqrt(x²), para não mudar o último bit.
- **`fmin`/`fmax` trocados por ternários** (`a < b ? a : b`) em todos os laços vetorizados:
  laço exato e kernel da octree do He, sítios do N₂ e chaveamento.
- **Os 24 `#pragma vector aligned` removidos.**
- **Arrays do potencial alinhados em 64 bytes** (uma linha de cache, a largura do
  AVX-512), com um alocador `AlignedAlloc` (`posix_memalign`) em
  [headers/molframe.hpp](../headers/molframe.hpp): átomos (`pd.x` … `pd.dro12`), árvore
  (`pd.tx` … `pd.tc12`) e o buffer de fontes da octree.
- **README e `config/Readme.txt`:** quem mudar as flags deve manter ao menos
  `-fno-math-errno`.

### 16.3 Arquivos alterados

| Arquivo | Alteração |
|---|---|
| [src/potentialHe.cpp](../src/potentialHe.cpp) | `omp simd` no laço exato; mínimo de r² por redução; ternários no lugar de `fmin` |
| [src/potentialN2.cpp](../src/potentialN2.cpp) | Ternários no lugar de `fmin`; `dmax` padrão sem sqrt(x²) |
| [headers/molframe.hpp](../headers/molframe.hpp) | `AlignedAlloc`/`AVec`; chaveamento com ternários |
| [src/diffeq_deriv.cpp](../src/diffeq_deriv.cpp), [src/fhandler.cpp](../src/fhandler.cpp), [src/gsang.cpp](../src/gsang.cpp), [src/mobil2.cpp](../src/mobil2.cpp) | `#pragma vector aligned` removidos |
| [README.md](../README.md), [config/Readme.txt](../config/Readme.txt) | Nota sobre `-fno-math-errno` |

### 16.4 Verificação

**a) Tempo por avaliação** (µs, 1 thread, pontos a 3–6 Å da superfície; exato / corte de
12 Å), antes e depois do P5, com 3 conjuntos de flags:

| Molécula | Gás | Flags | Antes do P5 | Depois do P5 |
|---|---|---|---|---|
| Ubiquitina | He | `-O3 -march=native -ffast-math` (makefiles) | 2,26 / 5,71 | 2,21 / 5,71 |
| Ubiquitina | He | `-O3 -march=native` (sem `-ffast-math`) | 8,40 / 16,6 | **2,14 / 5,76** |
| Ubiquitina | He | `-O2` | 12,6 / 17,9 | 6,29 / 9,99 |
| 10_4avt | He | makefiles | 64,7 / 45,6 | 64,5 / 44,5 |
| 10_4avt | He | sem `-ffast-math` | 234 / 117 | **66,8 / 43,9** |
| 10_4avt | He | `-O2` | 341 / 126 | 178 / 72 |
| Ubiquitina | N₂ | makefiles | 9,42 / 18,4 | 9,22 / 17,8 |
| Ubiquitina | N₂ | sem `-ffast-math` | 33,8 / 58,1 | 29,1 / 34,0 |
| 10_4avt | N₂ | makefiles | 234 / 97,9 | 235 / 97,4 |
| 10_4avt | N₂ | sem `-ffast-math` | 914 / 284 | 799 / 143 |

O He passou a ter a mesma velocidade com ou sem `-ffast-math`. No N₂ a diferença que sobra
vem do `errno`. O N₂ calcula 7 `sqrt` por átomo; sem `-fno-math-errno` cada uma tem de
preservar o `errno` para argumentos negativos. Com só `-fno-math-errno` acrescentado, a
ubiquitina em N₂ cai de 29,0 para 9,0 µs, igual ao build com `-ffast-math`. Isso não tem
solução portável no código, por isso ficou como nota no README.

**b) Alinhamento de 64 bytes** (makefiles, mesma medida, 2 repetições): He no 10_4avt
64,3 → 60,5 µs (exato) e 44,6 → 43,6 µs (corte); ubiquitina e N₂ dentro do ruído. Ganho
pequeno, de 0 a 7 %.

**c) Ponto a ponto contra a versão antiga:** os mesmos números da seção 15.4 a
(\|ΔV\| ≤ 3e-11 kT, `dmax` ≤ 2e-14). As diferenças finitas também ficaram iguais.

**d) Programa completo, P4 contra P5** (makefiles, 16 threads, com e sem corte, 17 pares):
- **CCS igual em 15 pares.** Só a linha `Total Time` do `output.out` difere.
- **As duas exceções vêm da ordem das somas nas reduções SIMD,** que muda o arredondamento
  e, por caos, algumas trajetórias:

| Caso | P4 | P5 | Com mais trajetórias |
|---|---|---|---|
| Ubiquitina He, exato, `1 5 10 200` | 1032,120 | 1032,090 (−3e-5) | `1 10 20 300`: 1053,020 = 1053,020 |
| 10_4avt He, rc = 12, `1 2 4 4` | 11732,9 | 12156,6 (+3,6 %, 32 trajetórias) | `1 4 4 16`: 11467,2 → 11497,5 (+0,26 %, erro estatístico 5 %) |

**e) Programa completo compilado sem `-ffast-math`** (ubiquitina, modo exato):

| Flags | Gás | Antes do P5 | Depois do P5 |
|---|---|---|---|
| `-O3 -march=native` | He | 15,6 s | **4,8 s** (= build dos makefiles, 4,7 s) |
| `-O3 -march=native` | N₂ | 17,1 s | 14,5 s |
| `-O2` | He | 23,7 s | 12,9 s |
| `-O2` | N₂ | 22,8 s | 21,0 s |

**f) AddressSanitizer + UndefinedBehaviorSanitizer** (acetaminofeno, bastão sobre x e
ubiquitina; He e N₂; com e sem corte): nenhum erro.

### 16.5 Limitações

- **Com os makefiles do projeto o ganho é pequeno:** até ~7 % no He em moléculas grandes,
  por causa do alinhamento. O valor do item é a robustez: o He não depende mais de
  `-ffast-math`.
- **O N₂ ainda precisa de `-fno-math-errno`** (ou `-ffast-math`) para a velocidade total.
- **O alocador usa `posix_memalign`**, disponível em Linux e macOS, mas não no Windows nativo.

---

## 17. Item P6: chamadas em volta do potencial, LTO e PGO

### 17.1 Problema

A cada passo da integração, `diffeq` chama `deriv`, que chama `dljpotHe` ou `dljpotN2`:

- O potencial fica em outro arquivo, e o compilador, que otimiza cada `.cpp` separadamente,
  não consegue embutir o potencial em `deriv`.
- `deriv` testava `if (gas == 2) … if (gas == 1) …` a cada chamada, para um valor que nunca
  muda durante a execução.
- O integrador usava `pow(-1, j+1) > 0` (4 vezes) só para saber se `j` é ímpar.

### 17.2 Correção

- **`diffeq` e `deriv` viraram templates no gás** (`GAS` = 1 He, 2 N₂), com instanciação
  explícita em [src/diffeq_deriv.cpp](../src/diffeq_deriv.cpp). `gsangHe` chama
  `diffeq<1>`/`deriv<1>`, e `gsangN2` chama `diffeq<2>`/`deriv<2>`. O teste do gás saiu do
  laço.
- **`pow(-1, j+1) > 0` virou `j & 1`.** É a mesma condição: j + 1 par é o mesmo que j ímpar.
- **LTO opcional nos 3 makefiles:** `make LTO=1` acrescenta `-flto=auto` (GCC) ou `-ipo`
  (Intel). Fica desligado por padrão (ver 17.4). Desde a seção 20 o build é feito pelo
  CMake, e a opção equivalente é `-DHPCCS_LTO=ON`.
- **PGO não foi adotado** (ver 17.4).

### 17.3 Arquivos alterados

| Arquivo | Alteração |
|---|---|
| [src/diffeq_deriv.cpp](../src/diffeq_deriv.cpp), [headers/diffeq_deriv.hpp](../headers/diffeq_deriv.hpp) | Templates por gás; `j & 1` |
| [src/gsang.cpp](../src/gsang.cpp) | Chamadas `diffeq<1>`/`deriv<1>` (He) e `diffeq<2>`/`deriv<2>` (N₂) |
| `Makefile`, `makefilegcc`, `makefileintel` | Opção `LTO=1` |
| [README.md](../README.md), [config/Readme.txt](../config/Readme.txt) | Nota sobre `LTO=1` |

### 17.4 Verificação

**a) Tempo do programa completo**, molécula pequena e 1 thread, onde o custo das chamadas
mais pesa (3 repetições para o He, 2 para o N₂):

| Build | Acetaminofeno He `1 10 20 200` | Acetaminofeno N₂ `1 5 10 100` | CCS |
|---|---|---|---|
| P5 | 2,85 s | 3,34 s | — |
| P6 (templates + `j & 1`) | 2,83 s | 3,31 s | idêntica ao P5 |
| P6 + `-flto` | 2,82 s | 3,31 s | idêntica ao P5 |
| P6 + `-flto` + PGO | 3,10 s (**+9 %**) | 3,55 s (**+7 %**) | He difere no arredondamento |

**b) Moléculas maiores** (16 threads):

| Caso | P5 | P6 | P6 + `-flto` |
|---|---|---|---|
| Ubiquitina He, exato, `1 5 10 200` | 4,70 s | 4,73 s | 4,70 s (CCS −3e-5 vs. P5, arredondamento) |
| Ubiquitina N₂, exato, `1 2 4 20` | 4,61 s | 4,61 s | 4,62 s |
| 10_4avt He, rc = 12, `1 2 4 4` | 23,6 s | 23,3 s | 23,2 s (CCS −3,6 %, 32 trajetórias, caos) |
| Bastão sobre x, N₂ | 0,11 s | 0,11 s | 0,11 s |

O P6 sem LTO deu CCS idêntica ao P5 em todos os casos.

**c) O LTO fez o inlining previsto:** no binário com `-flto` os símbolos de `dljpotHe` e
`dljpotN2` desaparecem, porque foram embutidos em `deriv`. Mesmo assim o ganho foi menor que
1 %. O custo de uma chamada (alguns ns) é pequeno até contra o potencial do acetaminofeno
(~70 ns em He), e o resto do integrador também pesa pouco.

**d) Por isso:**
- os templates e o `j & 1` ficaram: são mais simples e dão o mesmo resultado;
- o LTO ficou opcional (`LTO=1`): não acelera de forma mensurável, deixa o link mais lento e
  muda o arredondamento, o que por caos muda a CCS de amostras pequenas;
- o PGO não entrou: deixou o programa mais lento nesta máquina e complicaria o build (passo
  de treino, perfil dependente de máquina e compilador).

**e) AddressSanitizer + UndefinedBehaviorSanitizer** (acetaminofeno, bastão sobre x e
ubiquitina; He e N₂; com e sem corte): nenhum erro. Os builds `make`,
`make -f makefilegcc` e `make -f makefilegcc LTO=1` compilam sem avisos.

### 17.5 Limitações

- A estimativa da análise, de 5 a 15 % em moléculas pequenas, não se confirmou: o ganho foi
  de cerca de 1 %. Depois do P2, P4 e P5, o tempo está quase todo dentro dos laços sobre os
  átomos.
- O `-ipo` do Intel não foi testado, porque não há compilador Intel nesta máquina. Depois
  ele foi testado com o icpx 2025.2 (`-DHPCCS_LTO=ON`, seção 20): compila sem avisos e dá a
  mesma CCS.

---

## 18. Item P8: busca de `b2max` mais curta e paralela

### 18.1 Problema

Antes do Monte Carlo, para cada uma das `inp` velocidades, o programa procura `b2max`
calculando trajetórias com a molécula orientada ao longo de x, numa thread só:

- varre b² em passos de `dbst2` até achar 5 pontos seguidos com 1 − cos(ângulo) < `cmin`;
- refina em passos de `dbst2/10`;
- começa a velocidade seguinte em `b2max` anterior − 6 passos.

Medição antes da correção (16 threads):

| Caso | Total | Busca de `b2max` | Monte Carlo |
|---|---|---|---|
| Ubiquitina N₂ `1 10 10 20` | 21,6 s | 7,5 s (35 %) | 14,1 s |
| 10_4avt He, rc = 12, `1 4 4 16` | 26,0 s | 22,3 s (86 %) | 3,6 s |
| 10_4avt N₂, rc = 12, `1 1 4 4` | 110 s | 108,8 s (99 %) | 1,0 s |

Duas causas:

1. **A primeira velocidade começava em b = 0.** O início era `int(rmaxx / ro) − 6`, com
   `rmaxx` sempre 0. A fórmula também estava dimensionalmente errada: `ibst` indexa
   b²/ro², então deveria ser (rmax/ro)²/`dbst2`. A busca atravessava a molécula inteira
   calculando as trajetórias mais caras. No 10_4avt em He, a primeira velocidade fazia 469 das
   559 trajetórias e ocupava 20,6 dos 22,3 s.
2. **A busca era serial,** embora as trajetórias sejam independentes: mesma orientação, b
   diferente, sem números aleatórios.

### 18.2 Correção

Em [src/mobil2.cpp](../src/mobil2.cpp):

- **A primeira velocidade começa em b = rmax** (a maior distância de um átomo ao centro de
  massa, `B2MAX_START = 1,0`), ou seja, em b² = (rmax/ro)². Dentro da molécula o desvio é
  grande, e a busca não para ali. A variável `rmaxx` foi removida.
- **Lotes paralelos:** a cada rodada são calculadas, em paralelo, tantas trajetórias
  consecutivas quantas forem as threads. Depois a janela de 5 pontos é verificada **na mesma
  ordem** da busca serial. O refinamento usa lotes do mesmo jeito.
- **Resultado igual ao serial e independente do número de threads:**
  - os mesmos valores de b são calculados e as decisões são tomadas na mesma ordem;
  - os valores de `cosx` calculados além do ponto de parada são restaurados, porque a
    velocidade seguinte lê `cosx` abaixo do seu início, como no código serial;
  - os valores de b² do refinamento são acumulados passo a passo (`volatile`), porque com
    `-ffast-math` o compilador trocava a soma acumulada por b² + (k+1)·`dbst22`, que arredonda
    de outro jeito e mudava o último bit de `b2max`.
- **Estado do integrador local à trajetória:** a versão sem rotação de `diffeq`, usada na
  busca, guardava o estado nas globais `hvar`/`hcvar`, o que não é seguro com threads. Agora
  ele é passado por ponteiro, como na versão do Monte Carlo, e as globais foram removidas.

### 18.3 Arquivos alterados

| Arquivo | Alteração |
|---|---|
| [src/mobil2.cpp](../src/mobil2.cpp) | Início em rmax; lotes paralelos; refinamento em lotes; `rmaxx` removida |
| [src/diffeq_deriv.cpp](../src/diffeq_deriv.cpp), [headers/diffeq_deriv.hpp](../headers/diffeq_deriv.hpp) | `diffeq` sem rotação recebe `phvar`/`phcvar` |
| [src/gsang.cpp](../src/gsang.cpp) | `gsangHe(v, x)`/`gsangN2(v, x)` com estado local |
| [src/globals.cpp](../src/globals.cpp), [headers/globals.hpp](../headers/globals.hpp) | `hvar`, `hcvar` removidas |

### 18.4 Verificação

**a) Resultado idêntico ao código anterior** (build do P6). Foram comparados 11 casos: acetaminofeno,
melitina (01_1mlt), ubiquitina, bastão sobre x e bastão na diagonal (He e N₂), mais o 10_4avt
em He com corte. Também foram testadas uma variante só com os lotes (início antigo em b = 0) e
a versão final, com 16, 4 e 1 threads:

| Build | Threads | `output.out` igual ao anterior (fora a linha de tempo) |
|---|---|---|
| Só lotes paralelos | 16 | 11/11 |
| Final (início em rmax + lotes) | 16 | 11/11 |
| Final | 4 | 10/10 |
| Final | 1 | 8/8 (ubiquitina omitida) |

Portanto o início em rmax não mudou o `b2max` em nenhum caso, nem nos bastões. A primeira
versão, sem o `volatile`, mudava o último bit do `b2max` da ubiquitina em He (por exemplo,
97,499999999999972 → 97,5), e a CCS em 1,5e-5. Isso foi corrigido antes dos testes acima.

**b) Tempo do programa completo** (16 threads):

| Caso | Antes | Só lotes | Final | Ganho |
|---|---|---|---|---|
| Acetaminofeno N₂ `1 5 10 100` | 0,64 s | 0,55 s | 0,56 s | 1,1× |
| Melitina N₂ `1 2 4 20` | 2,14 s | 0,75 s | 0,68 s | 3,1× |
| Ubiquitina He `1 5 10 200` | 4,71 s | 4,29 s | 4,21 s | 1,1× |
| Ubiquitina N₂ `1 2 4 20` | 4,60 s | 2,04 s | 1,86 s | 2,5× |
| Ubiquitina N₂ `1 10 10 20` | 21,6 s | — | 16,1 s | 1,3× |
| 10_4avt He, rc = 12, `1 2 4 4` | 23,5 s | 5,39 s | 1,93 s | **12×** |
| 10_4avt He, rc = 12, `1 4 4 16` | 26,0 s | — | 4,56 s | 5,7× |
| 10_4avt N₂, rc = 12, `1 1 4 4` | 110 s | 20,7 s | 10,8 s | **10×** |
| 10_4avt N₂, exato, `1 1 4 4` | 1207 s | — | 170 s | 7,1× |

Nas moléculas grandes a busca deixou de dominar o tempo. As duas partes da correção
contribuem: os lotes dão até 4–5×, e o início em rmax acrescenta mais 2–3×.

**d) Validação do corte no N₂ que estava pendente no P4** (10_4avt, `1 4 4 16`, 256
trajetórias, 16 threads, mesma semente). O P8 tornou essa corrida viável: a soma exata levou
277 s, contra cerca de 1 h estimada antes.

| Potencial | CCS | Desvio-padrão entre ciclos | Erro estatístico (÷ √4) | Tempo |
|---|---|---|---|---|
| Exato | 12619,1 Å² | 16,9 % | 8,4 % | 277 s |
| Corte de 12 Å | 12420,6 Å² | 10,8 % | 5,4 % | 24,6 s |

A diferença de −1,6 % fica bem dentro do erro estatístico, e nenhuma trajetória foi perdida
ou deixou de iniciar. Com isso o corte fica validado em He e em N₂, tanto na ubiquitina
quanto no 10_4avt (seção 15.4 g).

**c) AddressSanitizer + UndefinedBehaviorSanitizer** (acetaminofeno e bastão sobre x; He e
N₂; com e sem corte; 4 threads): nenhum erro.

### 18.5 Observações e limitações

- **O ganho dos lotes depende do número de threads.** Com 1 thread o tempo é o do código
  serial, menos o trecho economizado pelo início em rmax.
- **Herdado do MOBCAL, mantido para não mudar o resultado:** a janela de 5 pontos da
  velocidade seguinte usa, nos pontos abaixo do seu início, valores de `cosx` calculados na
  velocidade anterior (mais rápida). O refinamento compensa em boa parte, porque recalcula o
  desvio com a velocidade certa. Pode ser revisto como um item de física separado.
- **ThreadSanitizer não foi usado,** porque gera falsos positivos com o OpenMP da libgomp.
  Cada iteração paralela escreve só na sua posição de `cosx` ou do lote, e `gsang` já rodava
  em paralelo no Monte Carlo.

---

## 19. Item P10: números aleatórios por contador (Philox)

### 19.1 Problema

Antes do Monte Carlo, `mobil2` reservava 10 arrays de `total = itn × inp × imp` posições:

- `rng1`–`rng4`: os 4 números aleatórios de cada trajetória (parâmetro de impacto e 3 ângulos
  de orientação), gerados em série por 4 Mersenne Twister com sementes fixas;
- `v_vec`, `b_vec`, `b2max_vec`: velocidade, b e b2max de cada trajetória;
- `temp_vec`, `temp1_vec`, `ok_vec`: contribuição de cada trajetória às integrais e se ela foi
  válida.

São 76 bytes por trajetória: 15 MB com 200 mil trajetórias e 183 MB com 2,4 milhões. A
geração em série custa pouco, mas cresce com `total`.

### 19.2 Correção

- **Gerador Philox4x32-10** ([headers/philox.hpp](../headers/philox.hpp), novo): é o gerador
  da biblioteca Random123 (Salmon et al., *Parallel random numbers: as easy as 1, 2, 3*,
  SC'11). Ele transforma um par (contador, chave) em 4 palavras de 32 bits, sem estado
  interno. A trajetória `id` usa os contadores `(id, 0, 0, 0)` e `(id, 1, 0, 0)` com a chave
  `(5013486, 0)`. As 8 palavras viram 4 números em [0, 1) com 53 bits, pela mesma construção do
  `genrand_res53` do Mersenne Twister: `u[0]` vai para o parâmetro de impacto e `u[1..3]`
  para a orientação.
- **Tudo é calculado dentro do laço paralelo,** a partir de `id`: o bloco `ig = (id / imp) %
  inp`, a velocidade, b e os 4 números. Por depender só do índice, o resultado não depende de
  qual thread calcula cada trajetória, nem do número de threads.
- **Por trajetória ficam só o ângulo de desvio e um indicador de validade** (`ang_vec`,
  double, e `ok_vec`, `unsigned char`): 9 bytes em vez de 76.
- **As somas por bloco continuam em série e na ordem original.** As contribuições
  `(1 − cos ang)·b2max/imp` e `1,5·sin² ang·b2max/imp` são calculadas nessa soma, com as
  mesmas expressões de antes, e as trajetórias excluídas são puladas, o que equivale a somar
  zero. A renormalização dos blocos com exclusões (itens 1.3 e 1.4) não mudou. A redução por
  `reduction` do OpenMP sugerida no relatório de análise não foi usada: a ordem das parcelas
  passaria a depender das threads, e o último bit da CCS mudaria de uma execução para outra.
- **O Mersenne Twister saiu da compilação:** `mt.o` foi removido dos 3 makefiles.
  `src/mt.cc` e `headers/mt.h` continuam no repositório, sem uso.

### 19.3 Arquivos alterados

- `headers/philox.hpp` (novo): Philox4x32-10 e `uniform4`.
- `src/mobil2.cpp`: os 4 Mersenne Twister, os arrays `rng1`–`rng4`, `v_vec`, `b_vec`,
  `b2max_vec`, `temp_vec` e `temp1_vec` foram removidos. O laço paralelo calcula v, b e os
  números aleatórios. A soma por bloco calcula as contribuições a partir de `ang_vec`.
- `Makefile`, `makefilegcc`, `makefileintel`: sem `mt.o`.

### 19.4 Verificação

**a) Gerador:** os 3 vetores de teste oficiais do Random123 para Philox4x32-10 (contador e
chave zerados, tudo `0xffffffff`, e os dígitos de π) foram reproduzidos exatamente. Num
milhão de chamadas de `uniform4`, a média é 0,50013 e a variância 0,08339 (esperado: 1/2 e
1/12 = 0,08333), sem valores fora de [0, 1).

**b) Independência do número de threads:** acetaminofeno (He e N₂), melitina (He e N₂ com
corte de 12 Å), bastão sobre x (He) e bastão na diagonal (N₂). O `output.out` com 4 e com 1
thread foi idêntico ao de 16 threads nos 6 casos.

**c) Equivalência estatística com o Mersenne Twister.** O erro de cada CCS é o desvio-padrão
entre ciclos dividido por √itn, e o erro combinado é a soma em quadratura dos dois:

| Caso | `config.in` | Mersenne Twister | Philox | Diferença | Erro combinado | Diferença / erro |
|---|---|---|---|---|---|---|
| Acetaminofeno He | `1 10 40 500` | 70,65 Å² | 70,91 Å² | +0,36 % | 0,47 % | 0,8 |
| Acetaminofeno N₂ | `1 10 20 200` | 132,33 Å² | 133,41 Å² | +0,82 % | 1,50 % | 0,5 |
| Melitina He | `1 10 20 200` | 613,88 Å² | 617,29 Å² | +0,56 % | 1,47 % | 0,4 |
| Melitina N₂ | `1 10 10 100` | 843,71 Å² | 858,42 Å² | +1,74 % | 3,62 % | 0,5 |
| Ubiquitina He | `1 10 20 300` | 1053,02 Å² | 1049,69 Å² | −0,32 % | 1,02 % | −0,3 |
| Bastão diagonal N₂ | `1 10 20 100` | 481,81 Å² | 513,32 Å² | +6,54 % | 3,59 % | 1,8 |
| Bastão diagonal N₂ | `1 20 40 400` | 499,28 Å² | 504,37 Å² | +1,02 % | 1,32 % | 0,8 |
| Bastão sobre x He | `1 20 40 400` | 365,67 Å² | 365,53 Å² | −0,04 % | 1,24 % | 0,0 |

Todas as diferenças ficam dentro de 2 erros combinados. O único valor perto de 2, no bastão
na diagonal com 16 mil trajetórias, caiu para 0,8 com 320 mil trajetórias: era flutuação
estatística.

**d) Memória e tempo** (bastão sobre x, He, `1 10 48 5000` = 2,4 milhões de trajetórias):

| Build | Threads | Tempo | Memória de pico (RSS) |
|---|---|---|---|
| Mersenne Twister (P8) | 16 | 4,73 s | 183 MB |
| Philox (P10) | 16 | 4,63 s | 26 MB |
| Mersenne Twister (P8) | 1 | 32,3 s | 183 MB |
| Philox (P10) | 1 | 32,2 s | 26 MB |

**e) AddressSanitizer + UndefinedBehaviorSanitizer** (acetaminofeno e bastão sobre x; He e
N₂; com e sem corte; 4 threads): nenhum erro.

### 19.5 Observações e limitações

- **Os valores de CCS mudaram em relação às versões anteriores,** porque a sequência
  aleatória é outra. A mudança fica dentro do erro estatístico (tabela c), mas as
  comparações bit a bit com resultados antigos, inclusive as das seções 1 a 18, valem só
  para builds com o Mersenne Twister. A partir daqui, a referência para comparações exatas
  é o build do P10.
- **A chave continua fixa** (`RNG_KEY0 = 5013486`), então toda execução repete o mesmo
  resultado. O Philox facilita o item 2.10 (réplicas independentes): basta ler a chave do
  `config.in`, e cada chave dá uma sequência independente sem nenhuma outra mudança.
- **Várias conformações (item 2.5):** quando forem calculadas, o índice da conformação pode
  entrar na terceira palavra do contador, e cada conformação terá números próprios sem
  arrays adicionais.
- **O ganho de tempo é nulo,** como o relatório de análise previa: gerar 4 números custa
  nanossegundos, contra milissegundos por trajetória. O ganho é de memória, e só pesa em
  configurações com milhões de trajetórias.


---

## 20. Build com CMake no lugar dos makefiles

### 20.1 Problema

- Havia três makefiles (`Makefile`, `makefilegcc` e `makefileintel`) com as mesmas regras
  repetidas para cada arquivo. Cada mudança no build (o `LTO=1` da seção 17, a saída do
  `mt.o` na seção 19) tinha de ser feita nos três.
- O caminho dos headers era fixo (`INC_DIR = ${HOME}/HPCCS`). Com o repositório clonado em
  outra pasta, era preciso editar o makefile antes de compilar.
- O `makefileintel` fixava `-xCORE-AVX2`, que não usa AVX-512 nas CPUs que o têm. Ele
  também usava o `icpc`, que saiu do oneAPI em 2024.

### 20.2 Correção

O projeto passou a compilar só com CMake (3.16 ou mais recente):

```bash
cmake -B build                  # Release por padrão
cmake --build build -j
./build/hpccs arquivo.pqr       # da raiz do repositório, porque o programa lê config/
```

- **Flags:** com GCC e Clang são as do `makefilegcc` (`-O3 -ffast-math -march=native
  -mtune=native -mfma`, C++11, OpenMP). Com Intel são as do `makefileintel`, com
  `-xHost` no lugar de `-xCORE-AVX2`. São aceitos o icpx (oneAPI) e o icpc clássico.
- **Sem `INC_DIR`:** a raiz do repositório entra como diretório de include.
- **Sem `-DNDEBUG`:** o CMake o acrescenta por padrão no Release, mas os makefiles não o
  usavam, e por isso ele é retirado.
- **Opções**, passadas a `cmake -B build`:

  | Opção | Padrão | Efeito |
  |---|---|---|
  | `-DHPCCS_LTO=ON` | `OFF` | LTO (`-flto=auto` no GCC, `-ipo` no Intel); substitui o `make LTO=1` |
  | `-DHPCCS_NATIVE=OFF` | `ON` | Binário portável, sem `-march=native -mtune=native -mfma` / `-xHost` |
  | `-DHPCCS_FAST_MATH=OFF` | `ON` | Sem `-ffast-math` / `-fp-model fast`; no GCC/Clang mantém `-fno-math-errno`, de que o N₂ precisa (seção 16.5) |
  | `-DCMAKE_BUILD_TYPE=Debug` | `Release` | Build de depuração (`-g`, sem otimização) |

- **Intel sem `setvars.sh` na execução:** o caminho da `libiomp5.so` fica gravado no
  executável (RPATH). O `setvars.sh` só é necessário para compilar.
- **`.gitignore`** com `build/` e `output.out`.

### 20.3 Arquivos alterados

| Arquivo | Alteração |
|---|---|
| [CMakeLists.txt](../CMakeLists.txt) (novo) | Build, flags por compilador e opções |
| `Makefile`, `makefilegcc`, `makefileintel` | Removidos |
| [.gitignore](../.gitignore) (novo) | `build/` e `output.out` |
| [README.md](../README.md), [config/Readme.txt](../config/Readme.txt) | Instruções de compilação e execução com CMake |

### 20.4 Verificação

Release, 16 threads, i7-11700K. GCC 15.2 e icpx 2025.2.

**a) Mesmo build que os makefiles:** com GCC, as flags geradas pelo CMake são as do
`makefilegcc`, conferidas no `flags.make`. O acetaminofeno em He deu a mesma CCS do `make`
(71,60144 Å²) e o mesmo tempo (0,10 s). As medições das seções 1 a 19 valem para o build
padrão do CMake.

**b) GCC contra Intel:**

| Molécula | Gás | CCS GCC | CCS icpx | Tempo GCC | Tempo icpx |
|---|---|---|---|---|---|
| Acetaminofeno | He | 71,60144 | 71,60144 | 0,12 s | 0,10 s |
| Melitina (01_1mlt) | He | 624,2094 | 624,2093 | ~1,19 s | 1,21 s |
| Acetaminofeno | N₂ | 131,8474 | 131,8475 | 1,14 s | 1,00 s |

As diferenças no último dígito vêm do fast-math, que arredonda de forma diferente em cada
compilador.

**c) `-xHost` contra `-xCORE-AVX2`** (icpx, melitina em He, 3 repetições):

| Flags | Tempo |
|---|---|
| `-O2 -xCORE-AVX2` (como no `makefileintel`) | 1,46 s |
| `-O3 -xCORE-AVX2` | 1,46 s |
| `-O2 -xHost` | 1,20 s |
| `-O3 -xHost` | 1,20 s |

O ganho de ~20 % vem do AVX-512. Trocar `-O2` por `-O3` não mudou nada, e o `-O2` ficou.

**d) Opções:** `HPCCS_LTO=ON` e `HPCCS_NATIVE=OFF` + `HPCCS_FAST_MATH=OFF` compilam com GCC e
com icpx e dão a mesma CCS na melitina (624,2093 Å² no icpx). Nos testes com GCC nenhum
build deu aviso.

**e) RPATH:** o binário do icpx rodou numa shell limpa, sem o `setvars.sh`.

**f) Versão do GCC.** O README recomendava o GCC 7.2 "por causa do alinhamento de memória".
A recomendação é da versão original, quando o alinhamento dependia do compilador
(`#pragma vector aligned`, removidos no P5). Desde a seção 16 os arrays dos laços quentes
são alinhados em 64 bytes pelo próprio código (`posix_memalign`). Comparação com as mesmas
flags do build padrão, 3 repetições (GCC 7.2 num container Docker `gcc:7.2`, na mesma CPU):

| Caso | GCC 7.2 | GCC 13.3 | GCC 15.2 | GCC 15.2 + `-mprefer-vector-width=512` |
|---|---|---|---|---|
| Melitina He | 1,08 s | 1,17 s | 1,16 s | 1,08 s |
| Acetaminofeno N₂ | 1,59 s | 1,03 s | 1,08 s | 1,42 s |
| Acetaminofeno He | 0,18–0,21 s | 0,11–0,18 s | 0,11–0,15 s | — |

- Os três compilam sem avisos e dão a mesma CCS, a menos do último dígito (fast-math).
- O GCC 7.2 não conhece o i7-11700K (Rocket Lake): o `-march=native` dele escolhe `knl`
  (Xeon Phi). No N₂ isso o deixa cerca de 50 % mais lento.
- No He o GCC 7.2 é cerca de 7 % mais rápido só porque usa vetores de 512 bits. Os GCC
  recentes preferem 256 bits nessa CPU. Com `-mprefer-vector-width=512`, o GCC 15 empata
  no He, mas o N₂ fica 35 % mais lento, e por isso a opção não entrou no build padrão.
- O README passou a recomendar um GCC mais novo que a CPU, em vez do 7.2.

### 20.5 Limitações

- O icpc clássico não foi testado: ele não faz parte do oneAPI 2025.2. O ramo dele no
  `CMakeLists.txt` mantém as flags do `makefileintel`, trocando só `-xCORE-AVX2` por `-xHost`.
- O executável fica em `build/` e precisa ser chamado da raiz do repositório, porque o
  programa abre `config/config.in` e as tabelas de LJ por caminho relativo.
- Com `HPCCS_NATIVE=ON` (o padrão), o binário só roda em CPUs com as mesmas instruções da
  máquina onde foi compilado. Para levar a outro computador, use `-DHPCCS_NATIVE=OFF`.

## 21. Correção do travamento com carga zero

### 21.1 Problema

Com todas as cargas iguais a zero, `11_Cinchonine_01` em He não terminava (interrompido após 300 s),
repetindo na tela `trajectory not started - potential too small`.

As trajetórias da busca de `b2max` (`gsangHe` e `gsangN2` sem rotação, em `src/gsang.cpp`) procuram a
posição inicial descendo em y até o potencial passar de `sw1`. Sem carga, longe da molécula ele nunca
passa. O código detectava o fim da molécula e imprimia o aviso, mas não saía do laço. As versões do
Monte Carlo já tinham o `return` nesse ponto. O defeito existia nos dois gases.

### 21.2 Correção

- **`src/gsang.cpp`:** as duas funções retornam deflexão 0 nesse caso. O aviso na tela foi removido (a
  seção 2 o mantinha), porque a situação é normal em um íon neutro. Saiu também um cálculo repetido do
  potencial no mesmo laço.
- **`src/mobil2.cpp`:** se nenhuma trajetória for desviada (sem carga e sem parâmetros LJ), a CCS seria 0
  e a mobilidade, infinita. Agora `mobil2()` retorna 5, e o programa termina com mensagem de erro, código
  de saída 1 e sem `output.out`.

### 21.3 Verificação

GCC 16.0.1, `imp = 50`, soma exata até 100 átomos e corte de 12 Å acima.

| Caso sem carga | Gás | Antes | Depois |
|---|---|---|---|
| `11_Cinchonine_01` | He | não terminava | 104,81 Å² em 0,05 s (32 threads); igual com 8 |
| `11_Cinchonine_01` | N₂ | 153,02 Å² | 153,02 Å² |
| `04_1ubq_carga_4_min` | He | 1008,3 Å² | 1008,3 Å² |
| `04_1ubq_carga_4_min` | N₂ | 1195,5 Å² | 1195,5 Å² |
| Dois Cl neutros (sem LJ nas tabelas) | He e N₂ | não testado | erro claro, código 1 |

**Íons com carga:** CCS e desvio padrão idênticos aos do benchmark em 73 de 73 cálculos (43 em He, até
2.500 átomos; 30 em N₂: as 28 moléculas pequenas, melitina e ubiquitina). As proteínas maiores não foram
repetidas.
