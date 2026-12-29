# Corte opcional do potencial (campo 9 do `config.in`)

Este guia explica como funciona o corte opcional do potencial introduzido nos itens P3-B e
P4, e como ativá-lo ou não. Os detalhes da implementação e todos os testes estão na
[seção 15 do relatório de correções](relatorio_correcoes.md#15-itens-p3-b-e-p4-molécula-fixa-no-próprio-referencial-raio-de-corte-e-octree).

Resumo: sem corte, cada avaliação do potencial soma todos os termos sobre todos os átomos
(soma exata, o padrão). Com o corte, os átomos próximos do gás são somados exatamente e os
grupos de átomos distantes são aproximados por poucas partículas equivalentes, sem saltos
no potencial nem na força.

---

## 1. Como usar

### 1.1 Sem corte (soma exata, o padrão)

Basta deixar a linha de parâmetros do `config/config.in` com 7 ou 8 campos, como antes:

```
1	10	20	500	1000	298.0	2	1
```

Colocar `0` no 9º campo dá o mesmo resultado:

```
1	10	20	500	1000	298.0	2	1	0
```

### 1.2 Com corte

O 9º campo recebe o raio de corte em Å. 12 é um bom valor:

```
1	10	20	500	1000	298.0	2	1	12
```

Com He, o 8º campo (modelo do N₂) é ignorado, mas precisa existir para que o 9º seja
lido. Qualquer valor válido serve, por exemplo `0`:

```
1	10	20	500	1000	298.0	1	0	12
```

Os campos, na ordem:

| Campo | Significado |
|---|---|
| 1 | Número de conformações |
| 2 | itn |
| 3 | inp |
| 4 | imp |
| 5 | ipr |
| 6 | Temperatura (K) |
| 7 | Gás: 1 = He, 2 = N₂ |
| 8 | Modelo do N₂: 0, 1 ou 2 (item 1.9) |
| 9 | Raio de corte em Å; 0 ou ausente = soma exata |

### 1.3 Como conferir o modo usado

Na tela, no início da execução, aparece uma destas linhas:

```
Potential: exact sum over every atom
Potential: exact L-J ... within rc = 12 A ... (octree, N nodes)
```

No `output.out`, a linha `Parameters:` termina com `exact potential (no cutoff)` ou com
`L-J cutoff = 12.00 A (octree)`.

### 1.4 Quando usar

| Situação | Recomendação |
|---|---|
| Molécula pequena ou média (até alguns milhares de átomos) em He | Sem corte: o laço exato é mais rápido |
| N₂ com mais de cerca de 1 000 átomos | Corte de 12 Å (ubiquitina, 1 235 átomos: 1,5× mais rápido) |
| Moléculas grandes (dezenas de milhares de átomos), He ou N₂ | Corte de 12 Å (10_4avt, 32 774 átomos: 3× em He, 10,8× em N₂) |
| Resultado de referência ou comparação com o MOBCAL | Sem corte |

### 1.5 Cuidados

- **Valor mínimo:** 2 × o maior σ da molécula (+ 0,55 Å no N₂) + 0,1 Å, em geral de 7 a
  8 Å. Um valor menor, negativo ou não numérico encerra o programa com uma mensagem de
  erro que informa o mínimo.
- **Raio maior que 12 Å** reduz pouco o erro e deixa o cálculo mais lento.
- **Moléculas grandes em N₂:** a CCS com corte foi validada no 10_4avt (256 trajetórias:
  −1,6 %, dentro do erro estatístico). Num estudo novo com outro tipo de molécula, ainda vale
  rodar uma vez com e uma vez sem corte, com itn ≥ 4, e comparar.

---

## 2. Como funciona

### 2.1 O problema

Cada avaliação do potencial soma três tipos de termo sobre todos os átomos da molécula:

- **Lennard-Jones (L-J):** cai rápido (1/r⁶ e 1/r¹²); átomos distantes quase não
  contribuem.
- **Campo elétrico (íon–dipolo induzido):** cai devagar (1/r²); átomos distantes ainda
  contam.
- **No N₂, as cargas dos sítios com as cargas da molécula:** também de longo alcance.

Por causa do campo elétrico, simplesmente ignorar os átomos além de um raio rc não
funciona: o erro seria grande e o potencial daria um salto toda vez que um átomo cruzasse rc.

### 2.2 A octree

Uma vez, no início do cálculo (`setupPotentialData`, chamada em `mobil2`), a molécula é
dividida numa árvore de cubos:

- o cubo inicial contém a molécula inteira;
- cada cubo com mais de 16 átomos é dividido em 8 subcubos, e assim por diante até as
  folhas.

Como a molécula não gira mais (P3-B: cada trajetória carrega só a matriz de rotação), a
mesma árvore serve para todas as trajetórias.

### 2.3 Pseudopartículas: um grupo distante visto de longe

Cada cubo interno recebe 14 pseudopartículas: 6 nos centros das faces e 8 nos vértices.
Os pesos delas são escolhidos para reproduzir, até o quadrupolo:

- **a carga** dos átomos do cubo, para o campo elétrico;
- **o c6 = 4εσ⁶**, para a cauda atrativa do L-J (−c6/r⁶).

Visto de longe, um cubo com centenas de átomos parece essas 14 partículas, com erro que
cai rapidamente com a distância. O termo repulsivo c12/r¹² é desprezado nas
pseudopartículas, porque é desprezível além de rc.

### 2.4 O percurso da árvore em cada avaliação

Para cada posição do gás, a árvore é percorrida a partir da raiz. Sendo d a distância do
gás ao centro do cubo e a o raio do cubo:

| Situação | O que se faz |
|---|---|
| d < dopen (perto) | O cubo é aberto: desce para os filhos; numa folha, os átomos são somados exatamente |
| d > dfar (longe) | Usam-se as 14 pseudopartículas do cubo, sem olhar os átomos |
| dopen < d < dfar | As duas formas são calculadas e misturadas com um peso suave w(d) |

- **dopen** = maior entre a/θ (θ = 0,35, o critério clássico de Barnes-Hut) e rc + a. O
  segundo termo garante que todo átomo a menos de rc do gás esteja numa folha aberta e seja
  somado exatamente.
- **dfar** = 1,15 × dopen.

**Por que a mistura é importante.** Sem ela, quando o gás se move e um cubo passa de
"aberto" para "pseudopartículas", o potencial daria um pequeno salto. O integrador sentiria
isso como um impulso, e a energia da trajetória deixaria de se conservar. Com o peso suave
(*smoothstep*), a derivada de w entra na força. Assim a força continua sendo o gradiente
exato do potencial aproximado. Isso foi conferido com diferenças finitas, com erro de
cerca de 1e-7.

### 2.5 Diferenças entre He e N₂

- **He:** os átomos das folhas abertas recebem o L-J completo e o campo exato; as
  pseudopartículas dão o campo e a cauda −c6/r⁶.
- **N₂:** a molécula de N₂ tem 2 sítios a ±0,55 Å do centro, com cargas, e 3 orientações,
  o que torna cada átomo mais caro. Por isso:
  - **perto (r < rc):** os termos exatos dos 6 sítios são somados com uma grade de células
    de tamanho rc;
  - **longe:** esses termos são trocados por uma expansão em s/r (s = 0,55 Å). Na parte das
    cargas sobra só o termo de quadrupolo, porque as cargas dos sítios e do centro se
    cancelam. No L-J entra a expansão até segunda ordem. O erro relativo é de cerca de
    (s/r)², menos de 0,2 % além de 12 Å;
  - **entre rc − 2 Å e rc:** uma função de chaveamento S(r) passa suavemente do exato
    (peso S) para a expansão (peso 1 − S).

### 2.6 Por que fica rápido

O percurso da árvore só junta as fontes que entram na conta (átomos das folhas e
pseudopartículas) num buffer contíguo por thread. Depois um único laço vetorizado (SIMD)
calcula tudo.

- **Perto da superfície** do 10_4avt: cerca de 10 mil fontes em vez de 32 mil átomos.
- **Longe da molécula**, onde ficam a busca de `b2max` e o começo e o fim das trajetórias:
  sobram poucas dezenas de pseudopartículas.

Por isso o ganho no programa completo (3× em He, 10,8× em N₂ no 10_4avt) é maior que o
medido perto da superfície.

### 2.7 Precisão medida (corte de 12 Å)

**Erro no potencial:** cerca de 1e-4 a 1e-3 kT em He e cerca de 1e-3 kT em N₂, para
potenciais típicos de 1 a 5 kT.

**CCS com corte e sem corte**, com a mesma semente:

| Caso | Trajetórias | Diferença na CCS | Erro estatístico | Tempo exato → corte |
|---|---|---|---|---|
| Ubiquitina, He | 60 000 | +0,02 % | 0,75 % | 27 s → 43 s |
| Ubiquitina, N₂ | 2 000 | +0,9 % | 2,2 % | 22 s → 15 s |
| 10_4avt, He | 256 | +0,4 % | 4 % | 85 s → 28 s |
| 10_4avt, N₂ | 16 | −5,5 % (não conclusivo, itn = 1) | — | 1207 s → 112 s |
| 10_4avt, N₂ (depois do P8) | 256 | −1,6 % | 5–8 % | 277 s → 25 s |

Nos três primeiros casos a diferença fica dentro do erro estatístico. Na quarta linha há
poucas trajetórias para separar a diferença do caos das trajetórias com várias colisões. Com
256 trajetórias (última linha) a diferença cai para −1,6 %, dentro do erro estatístico.

### 2.8 Parâmetros fixos no código

Em [src/molframe.cpp](../src/molframe.cpp) e [headers/molframe.hpp](../headers/molframe.hpp):

| Parâmetro | Valor | Efeito |
|---|---|---|
| θ (`TREE_THETA`) | 0,35 | Menor = mais preciso e mais lento |
| Faixa de mistura (`TREE_BLEND`) | 0,15 | dfar = (1 + 0,15) × dopen |
| Folha (`TREE_LEAF`) | 16 átomos | Tamanho máximo de uma folha |
| Faixa do chaveamento (N₂) | 2 Å | De rc − 2 Å até rc |

Esses valores foram escolhidos medindo erro e tempo (tabela d da seção 15.4 do relatório
de correções). θ maior acelera, mas aumenta o erro do N₂ de 3 a 4 vezes.
