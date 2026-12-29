# HPCCS: efeito das novas tabelas de massa e Lennard-Jones na CCS e no tempo

## 1. Resumo

- **IUPAC, He:** CCS +0,0% na média (-0,1% a +0,3%).
- **UFF, He:** CCS +6,6% na média (+0,2% a +21,6%).
- **UFFnativo, He:** CCS +6,6% na média (+1,0% a +20,0%).
- **DREIDING, He:** CCS +6,0% na média (-0,1% a +22,1%).
- **OpenKIM, He:** CCS +61,8% na média (+14,2% a +84,0%).
- **IUPAC, N2:** CCS +0,0% na média (-0,3% a +0,3%).
- **UFF, N2:** CCS +9,4% na média (+0,3% a +20,6%).
- **UFFnativo, N2:** CCS +8,2% na média (-0,5% a +18,9%).
- **DREIDING, N2:** CCS +7,5% na média (-0,6% a +21,0%).
- **OpenKIM, N2:** CCS +92,7% na média (+78,7% a +106,0%).
- **Sem resultado:** 64 execuções (seção 5).

## 2. O que foi feito

A versão atual do HPCCS rodou as 56 moléculas com 32 cores, em He e N2, trocando **só** a tabela de parâmetros: cada CSV de `config/extras` foi usado no lugar de `AtomsMLJHe.csv` ou `AtomsMLJN2.csv`. Programa, `config.in`, corte e arquivos PQR são os mesmos do [benchmark principal](relatorio_benchmark.md), cujos resultados com 32 cores são a referência ("atual"). A pasta `config/` não foi alterada.

Como o gerador de números aleatórios repete a mesma sequência, a comparação é pareada: boa parte do ruído de Monte Carlo se cancela, e diferenças menores que o erro padrão (1% a 3%) ainda têm significado.

## 3. Para que servem os novos valores

Cada linha da tabela dá, para um elemento, a massa e dois números da interação de Lennard-Jones entre o átomo do íon e o gás:

- **ε (profundidade):** a força da atração. Maior ε desvia mais o gás e tende a aumentar a CCS.
- **σ (distância):** o tamanho aparente do átomo para o gás. Maior σ aumenta a CCS.
- **massa:** define o centro de massa e a massa reduzida. Quase não afeta a CCS.

As tabelas atuais só têm ε e σ para cerca de 10 elementos. Nos demais o átomo entra só pela carga: aqui isso atinge o **Cl** (clozapina N-óxido, triclormetiazida e anlodipino) e o **Mn** (CDK2–ciclina A). As novas tabelas servem para cobrir esses elementos e para testar quanto a CCS depende da escolha dos parâmetros.

| Tabela | De onde vêm ε e σ | Para que serve |
| --- | --- | --- |
| **atual** | MOBCAL (He); `mobcal_N2.f` (N2) | Padrão; no He, valores ajustados a CCS medidas |
| **IUPAC** | Iguais aos atuais; só as massas mudam (IUPAC 2024) | Isola o efeito de atualizar as massas |
| **UFF** | Campo de força UFF (Rappé 1992) combinado com He (Hirschfelder 1954) ou N2 (TraPPE 2001), regra de Lorentz–Berthelot | Cobre 103 elementos, inclusive metais e halogênios |
| **UFFnativo** | UFF também para o gás, com a regra do próprio UFF (média geométrica) | Testa a influência da regra de combinação e do gás; em N2 reproduz os valores atuais de Na, Si, P, S e Fe |
| **DREIDING** | Campo de força DREIDING (Mayo 1990), mesma combinação do UFF | Alternativa para moléculas orgânicas; 25 elementos, sem Mn |
| **OpenKIM** | Modelo universal de Elliott e Akerson (2015) | Só para comparação: descreve ligação química, não o contato íon–gás. **Não usar em produção** |

A última coluna de cada linha dos CSVs registra a origem e é ignorada pelo programa. Exemplo: `IUPAC2024|UFF_Rappe1992:C_3+He_HCB1954+LB` quer dizer massa da IUPAC 2024, carbono do UFF (tipo C_3), combinado com o He de Hirschfelder, Curtiss e Bird (1954) pela regra de Lorentz–Berthelot (`LB`). `sem_dados_em_<fonte>` marca elementos que a fonte não cobre (ε = σ = 0). A tabela IUPAC não tem essa coluna. A derivação completa está em [relatorio_potenciais_LJ.md](../relatorio_potenciais_LJ.md).

ε/k em K e σ em Å dos elementos presentes nas moléculas testadas:

**He**

| Elemento | atual | IUPAC | UFF | UFFnativo | DREIDING | OpenKIM |
| --- | --- | --- | --- | --- | --- | --- |
| H | 7,5 / 2,38 | 7,5 / 2,38 | 15,0 / 2,56 | 25,0 / 2,33 | 8,8 / 2,70 | 728,7 / 1,55 |
| C | 15,6 / 3,04 | 15,6 / 3,04 | 23,2 / 2,99 | 38,6 / 2,69 | 22,1 / 3,01 | 869,1 / 1,96 |
| N | 15,6 / 3,04 | 15,6 / 3,04 | 18,8 / 2,91 | 31,3 / 2,62 | 20,0 / 2,91 | 1075,5 / 1,91 |
| O | 15,6 / 3,04 | 15,6 / 3,04 | 17,6 / 2,84 | 29,2 / 2,56 | 22,2 / 2,79 | 779,7 / 1,87 |
| S | 15,7 / 3,50 | 15,7 / 3,50 | 37,5 / 3,08 | 62,3 / 2,75 | 40,6 / 3,07 | 719,9 / 2,21 |
| P | 15,7 / 3,50 | 15,7 / 3,50 | 39,6 / 3,13 | 65,8 / 2,79 | 40,6 / 3,13 | 772,4 / 2,23 |
| Cl | – | – | 34,2 / 3,04 | 56,7 / 2,72 | 38,2 / 3,04 | 729,2 / 2,19 |
| Mn | – | – | 8,2 / 2,60 | 13,6 / 2,36 | – | 266,7 / 2,52 |

**N2**

| Elemento | atual | IUPAC | UFF | UFFnativo | DREIDING | OpenKIM |
| --- | --- | --- | --- | --- | --- | --- |
| H | 18,3 / 1,90 | 18,3 / 1,90 | 28,2 / 2,94 | 27,7 / 2,90 | 16,6 / 3,08 | 1367,7 / 1,93 |
| C | 41,5 / 3,23 | 41,5 / 3,23 | 43,6 / 3,37 | 42,8 / 3,34 | 41,5 / 3,39 | 1631,2 / 2,33 |
| N | 38,2 / 3,57 | 38,2 / 3,57 | 35,4 / 3,29 | 34,7 / 3,26 | 37,4 / 3,29 | 2018,6 / 2,29 |
| O | 31,4 / 3,08 | 31,4 / 3,08 | 33,0 / 3,21 | 32,4 / 3,19 | 41,6 / 3,17 | 1463,4 / 2,24 |
| S | 69,5 / 3,42 | 69,5 / 3,42 | 70,5 / 3,45 | 69,2 / 3,42 | 76,1 / 3,45 | 1351,0 / 2,59 |
| P | 73,2 / 3,47 | 73,2 / 3,47 | 74,3 / 3,50 | 73,0 / 3,47 | 76,1 / 3,50 | 1449,7 / 2,61 |
| Cl | – | – | 64,1 / 3,41 | 63,0 / 3,39 | 71,6 / 3,41 | 1368,6 / 2,56 |
| Mn | – | – | 15,3 / 2,97 | 15,1 / 2,93 | – | 500,6 / 2,89 |

## 4. Efeito na CCS

Diferença da CCS em relação à tabela atual (média das moléculas):

| Gás | Tabela | Moléculas | Média | até 100 átomos | 101 a 5.100 átomos | mais de 5.100 átomos | Faixa |
| --- | --- | --- | --- | --- | --- | --- | --- |
| He | IUPAC | 56 | +0,00% | -0,00% | +0,00% | +0,01% | -0,13% a +0,27% |
| He | UFF | 56 | +6,63% | +10,50% | +3,50% | +1,46% | +0,15% a +21,57% |
| He | UFFnativo | 56 | +6,56% | +9,97% | +3,97% | +1,68% | +1,00% a +19,96% |
| He | DREIDING | 56 | +6,03% | +9,83% | +2,92% | +0,96% | -0,11% a +22,07% |
| He | OpenKIM | 31 | +61,84% | +66,48% | +18,54% | – | +14,23% a +83,98% |
| N2 | IUPAC | 56 | +0,01% | -0,00% | -0,03% | +0,13% | -0,34% a +0,32% |
| N2 | UFF | 56 | +9,37% | +14,57% | +5,23% | +2,24% | +0,34% a +20,62% |
| N2 | UFFnativo | 56 | +8,16% | +12,74% | +4,58% | +1,80% | -0,45% a +18,87% |
| N2 | DREIDING | 56 | +7,54% | +11,86% | +4,08% | +1,65% | -0,56% a +21,04% |
| N2 | OpenKIM | 17 | +92,73% | +92,73% | – | – | +78,74% a +106,02% |

![Mudança na CCS por tabela](figuras/lj_ccs.png)

O OpenKIM fica fora do gráfico porque sua escala esconderia as outras.

### Moléculas com Cl e Mn

Nestas, UFF, UFFnativo, DREIDING (só Cl) e OpenKIM também passam a dar interação LJ a um átomo que antes só tinha carga.

| Arquivo | Gás | IUPAC | UFF | UFFnativo | DREIDING | OpenKIM |
| --- | --- | --- | --- | --- | --- | --- |
| 15_Trichlormethiazide_01 | He | -0,00% | +20,72% | +19,44% | +20,95% | +83,75% |
| 15_Trichlormethiazide_01 | N2 | -0,02% | +17,56% | +16,29% | +17,45% | +98,21% |
| 15_Trichlormethiazide_02 | He | +0,00% | +21,57% | +19,96% | +22,07% | +83,98% |
| 15_Trichlormethiazide_02 | N2 | -0,02% | +20,62% | +18,87% | +21,04% | +103,11% |
| 13_Clozapine_N-oxide | He | +0,00% | +15,74% | +14,51% | +15,12% | +73,99% |
| 13_Clozapine_N-oxide | N2 | +0,04% | +17,68% | +15,72% | +15,62% | +96,91% |
| 16_Amlodipine | He | -0,00% | +10,46% | +10,26% | +9,57% | +58,96% |
| 16_Amlodipine | N2 | -0,02% | +15,83% | +14,10% | +11,98% | – |
| 21_1jst_pH7 | He | +0,07% | +2,52% | +2,53% | +2,36% | – |
| 21_1jst_pH7 | N2 | +0,14% | +2,59% | +2,38% | +1,37% | – |

<details><summary>He: CCS por molécula (Å²) e diferença para a atual</summary>

| Arquivo | Átomos | Atual | IUPAC | UFF | UFFnativo | DREIDING | OpenKIM |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 01_N-ethylaniline_mulliken | 21 | 66,6 ± 1,8 | 66,7 (+0,0%) | 74,9 (+12,4%) | 74,1 (+11,2%) | 74,0 (+11,0%) | 120,4 (+80,6%) |
| 02_Acetaminophen | 21 | 71,6 ± 1,8 | 71,6 (+0,0%) | 78,6 (+9,8%) | 77,3 (+8,0%) | 78,2 (+9,2%) | 126,3 (+76,3%) |
| 05_Phenacetin | 27 | 82,8 ± 1,6 | 82,8 (+0,0%) | 92,6 (+11,8%) | 92,2 (+11,4%) | 92,3 (+11,4%) | 146,7 (+77,1%) |
| 04_Ephedrine | 28 | 77,7 ± 1,9 | 77,7 (-0,0%) | 86,7 (+11,5%) | 86,3 (+11,0%) | 86,0 (+10,6%) | 135,4 (+74,1%) |
| 03_Pregabalin | 29 | 76,8 ± 1,8 | 76,8 (-0,0%) | 83,7 (+9,0%) | 83,1 (+8,2%) | 82,9 (+8,0%) | 133,1 (+73,4%) |
| 15_Trichlormethiazide_01 | 29 | 94,2 ± 2,7 | 94,2 (-0,0%) | 113,8 (+20,7%) | 112,6 (+19,4%) | 114,0 (+20,9%) | 173,2 (+83,7%) |
| 15_Trichlormethiazide_02 | 29 | 92,9 ± 2,2 | 92,9 (+0,0%) | 112,9 (+21,6%) | 111,4 (+20,0%) | 113,4 (+22,1%) | 170,9 (+84,0%) |
| 06_Naproxen | 32 | 96,3 ± 2,1 | 96,3 (-0,0%) | 104,8 (+8,9%) | 103,4 (+7,4%) | 104,3 (+8,4%) | 161,2 (+67,4%) |
| 08_5-p-Methylphenyl-5-phenylhydantoin_01 | 35 | 101,6 ± 2,4 | 101,6 (+0,0%) | 111,2 (+9,5%) | 111,0 (+9,2%) | 110,7 (+9,0%) | 169,9 (+67,2%) |
| 08_5-p-Methylphenyl-5-phenylhydantoin_02 | 35 | 102,5 ± 2,1 | 102,5 (+0,0%) | 112,2 (+9,5%) | 112,5 (+9,8%) | 111,8 (+9,0%) | 171,2 (+66,9%) |
| 09_Trimethoprim | 40 | 112,1 ± 2,4 | 112,1 (-0,0%) | 120,9 (+7,9%) | 120,6 (+7,5%) | 120,1 (+7,1%) | 180,8 (+61,2%) |
| 07_Alprenolol | 42 | 100,5 ± 2,2 | 100,5 (+0,0%) | 111,9 (+11,3%) | 111,8 (+11,3%) | 110,8 (+10,3%) | 167,0 (+66,2%) |
| 10_Ondansetron | 42 | 106,9 ± 2,0 | 106,9 (-0,0%) | 118,2 (+10,6%) | 117,9 (+10,3%) | 117,1 (+9,5%) | 177,0 (+65,6%) |
| 13_Clozapine_N-oxide | 44 | 111,6 ± 2,5 | 111,6 (+0,0%) | 129,2 (+15,7%) | 127,8 (+14,5%) | 128,5 (+15,1%) | 194,2 (+74,0%) |
| 11_Cinchonine_01 | 45 | 107,0 ± 2,6 | 107,0 (-0,0%) | 118,5 (+10,7%) | 117,9 (+10,2%) | 117,4 (+9,7%) | 183,2 (+71,1%) |
| 11_Cinchonine_02 | 45 | 109,0 ± 2,5 | 109,0 (+0,0%) | 121,1 (+11,1%) | 119,8 (+9,9%) | 120,1 (+10,2%) | 183,5 (+68,4%) |
| 11_Cinchonine_03 | 45 | 106,9 ± 2,8 | 106,9 (+0,0%) | 118,2 (+10,6%) | 117,7 (+10,1%) | 117,3 (+9,7%) | 182,1 (+70,4%) |
| 12_Sulpiride_01 | 47 | 121,6 ± 2,6 | 121,6 (+0,0%) | 131,4 (+8,0%) | 130,8 (+7,6%) | 130,4 (+7,3%) | 191,2 (+57,3%) |
| 12_Sulpiride_02 | 47 | 126,5 ± 2,9 | 126,5 (+0,0%) | 136,4 (+7,8%) | 136,2 (+7,7%) | 135,7 (+7,3%) | 200,9 (+58,8%) |
| 14_Cortisone | 53 | 119,3 ± 2,8 | 119,3 (+0,0%) | 125,9 (+5,5%) | 125,3 (+5,0%) | 124,9 (+4,7%) | 195,5 (+63,9%) |
| 16_Amlodipine | 54 | 124,8 ± 2,5 | 124,8 (-0,0%) | 137,8 (+10,5%) | 137,6 (+10,3%) | 136,7 (+9,6%) | 198,3 (+59,0%) |
| 17_Doxazosin | 59 | 151,6 ± 3,7 | 151,6 (-0,0%) | 166,1 (+9,6%) | 166,4 (+9,7%) | 165,0 (+8,8%) | 251,9 (+66,1%) |
| 19_Sildenafil_01 | 64 | 145,6 ± 3,2 | 145,6 (-0,0%) | 157,2 (+8,0%) | 157,0 (+7,9%) | 156,2 (+7,3%) | 228,6 (+57,1%) |
| 19_Sildenafil_02 | 64 | 150,6 ± 3,5 | 150,6 (-0,0%) | 162,7 (+8,0%) | 163,2 (+8,3%) | 162,3 (+7,7%) | 239,0 (+58,7%) |
| 19_Sildenafil_03 | 64 | 155,1 ± 2,2 | 155,1 (+0,0%) | 167,6 (+8,1%) | 167,2 (+7,8%) | 166,5 (+7,4%) | 241,0 (+55,4%) |
| 19_Sildenafil_04 | 64 | 155,4 ± 2,4 | 155,4 (+0,0%) | 167,5 (+7,8%) | 167,1 (+7,5%) | 166,6 (+7,2%) | 241,9 (+55,7%) |
| 18_Verapamil | 72 | 155,7 ± 3,3 | 155,7 (-0,0%) | 170,5 (+9,5%) | 170,6 (+9,6%) | 169,4 (+8,8%) | 232,1 (+49,1%) |
| 20_Reserpine | 85 | 199,9 ± 4,2 | 199,9 (+0,0%) | 217,3 (+8,7%) | 216,8 (+8,4%) | 216,0 (+8,0%) | 305,5 (+52,8%) |
| 01_1mlt_carga_3_min | 432 | 624,7 ± 13,2 | 624,7 (-0,0%) | 657,1 (+5,2%) | 656,0 (+5,0%) | 654,4 (+4,7%) | 768,8 (+23,1%) |
| 02_1fd3_carga_3_min | 607 | 734,6 ± 8,9 | 734,5 (-0,0%) | 774,1 (+5,4%) | 779,2 (+6,1%) | 770,0 (+4,8%) | 869,2 (+18,3%) |
| 03_6pti_carga_4_min | 880 | 915,0 ± 18,1 | 915,1 (+0,0%) | 954,0 (+4,3%) | 960,9 (+5,0%) | 943,3 (+3,1%) | não terminou |
| 04_1ubq_carga_4_min | 1235 | 1029,6 ± 12,1 | 1029,2 (-0,0%) | 1057,9 (+2,8%) | 1062,6 (+3,2%) | 1056,8 (+2,6%) | não terminou |
| 22_1pfh_pH7 | 1297 | 1141,0 ± 11,4 | 1141,5 (+0,0%) | 1182,2 (+3,6%) | 1170,2 (+2,6%) | 1178,7 (+3,3%) | não terminou |
| 05_1lds_carga_6_min | 1595 | 1411,7 ± 25,0 | 1412,4 (+0,0%) | 1446,4 (+2,5%) | 1452,2 (+2,9%) | 1439,6 (+2,0%) | 1612,6 (+14,2%) |
| 06_1hrc_carga_3_min | 1666 | 1294,9 ± 15,5 | 1294,8 (-0,0%) | 1345,7 (+3,9%) | 1351,8 (+4,4%) | 1338,6 (+3,4%) | não terminou |
| 06_1hrc_carga_5_min | 1668 | 1294,8 ± 15,4 | 1294,7 (-0,0%) | 1353,1 (+4,5%) | 1365,3 (+5,4%) | 1341,6 (+3,6%) | não terminou |
| 01_1hrc_carga_6_min | 1671 | 1286,4 ± 13,2 | 1286,5 (+0,0%) | 1330,9 (+3,5%) | 1346,5 (+4,7%) | 1323,9 (+2,9%) | não terminou |
| 08_1dpx_carga_5_min | 1957 | 1493,5 ± 26,5 | 1493,1 (-0,0%) | 1547,2 (+3,6%) | 1551,5 (+3,9%) | 1537,2 (+2,9%) | não terminou |
| 08_1dpx_carga_6_min | 1958 | 1499,2 ± 27,3 | 1498,9 (-0,0%) | 1547,3 (+3,2%) | 1555,3 (+3,7%) | 1532,6 (+2,2%) | não terminou |
| 08_1dpx_carga_8_min | 1960 | 1504,2 ± 30,4 | 1504,0 (-0,0%) | 1560,5 (+3,7%) | 1565,3 (+4,1%) | 1547,3 (+2,9%) | não terminou |
| 07_1hfx_carga_6_min | 1970 | 1522,4 ± 17,5 | 1522,2 (-0,0%) | 1548,8 (+1,7%) | 1562,2 (+2,6%) | 1547,1 (+1,6%) | não terminou |
| 09_1cfd_carga_7_min | 2293 | 2085,0 ± 35,9 | 2084,2 (-0,0%) | 2133,2 (+2,3%) | 2134,9 (+2,4%) | 2119,9 (+1,7%) | não terminou |
| 10_1vxg_carga_4_min | 2461 | 1691,2 ± 10,6 | 1690,9 (-0,0%) | 1762,5 (+4,2%) | 1779,5 (+5,2%) | 1745,0 (+3,2%) | não terminou |
| 02_2akq_01_carga_7_min | 2508 | 1760,6 ± 25,3 | 1760,0 (-0,0%) | 1801,8 (+2,3%) | 1796,0 (+2,0%) | 1798,9 (+2,2%) | não terminou |
| 11_1gzx_carga_13_min | 4392 | 2829,1 ± 34,7 | 2831,6 (+0,1%) | 2924,9 (+3,4%) | 2970,6 (+5,0%) | 2921,7 (+3,3%) | não terminou |
| 02_2akq_02_carga_11_min | 5010 | 2989,3 ± 70,8 | 2991,1 (+0,1%) | 3078,8 (+3,0%) | 3087,4 (+3,3%) | 3053,2 (+2,1%) | não terminou |
| 03_3bsz_carga_14_min | 7293 | 3730,7 ± 36,4 | 3729,0 (-0,0%) | 3816,3 (+2,3%) | 3829,1 (+2,6%) | 3811,0 (+2,2%) | não terminou |
| 21_1jst_pH7 | 9091 | 4484,9 ± 57,3 | 4488,3 (+0,1%) | 4598,0 (+2,5%) | 4598,6 (+2,5%) | 4590,6 (+2,4%) | não terminou |
| 05_3v03_carga_14_min | 9223 | 4938,6 ± 84,0 | 4932,1 (-0,1%) | 4998,3 (+1,2%) | 4992,8 (+1,1%) | 4975,6 (+0,7%) | não terminou |
| 06_1tei_carga_20_min | 14295 | 6240,9 ± 44,2 | 6238,6 (-0,0%) | 6374,7 (+2,1%) | 6362,0 (+1,9%) | 6283,4 (+0,7%) | não terminou |
| 07_4ayu_carga_22_min | 16385 | 7437,0 ± 80,1 | 7439,1 (+0,0%) | 7530,6 (+1,3%) | 7604,6 (+2,3%) | 7498,1 (+0,8%) | não terminou |
| 23_1bf5_pH7 | 19091 | 10200,2 ± 115,7 | 10193,0 (-0,1%) | 10355,3 (+1,5%) | 10303,6 (+1,0%) | 10327,6 (+1,2%) | não terminou |
| 08_4w6z_carga_23_min | 20642 | 9334,5 ± 156,7 | 9359,8 (+0,3%) | 9460,3 (+1,3%) | 9466,9 (+1,4%) | 9406,2 (+0,8%) | não terminou |
| 24_1gpb_pH7 | 26736 | 9978,6 ± 120,1 | 9966,1 (-0,1%) | 10131,6 (+1,5%) | 10130,6 (+1,5%) | 10041,1 (+0,6%) | não terminou |
| 09_1aqf_carga_31_min | 32170 | 11548,3 ± 91,0 | 11544,8 (-0,0%) | 11565,9 (+0,2%) | 11710,4 (+1,4%) | 11535,3 (-0,1%) | não terminou |
| 10_4avt_carga_31_min | 32774 | 11367,8 ± 93,9 | 11389,2 (+0,2%) | 11436,3 (+0,6%) | 11481,2 (+1,0%) | 11408,7 (+0,4%) | não terminou |

</details>

<details><summary>N2: CCS por molécula (Å²) e diferença para a atual</summary>

| Arquivo | Átomos | Atual | IUPAC | UFF | UFFnativo | DREIDING | OpenKIM |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 01_N-ethylaniline_mulliken | 21 | 125,8 ± 2,7 | 125,8 (-0,0%) | 146,1 (+16,2%) | 144,5 (+14,9%) | 141,8 (+12,8%) | 259,1 (+106,0%) |
| 02_Acetaminophen | 21 | 131,8 ± 2,2 | 131,8 (+0,0%) | 151,1 (+14,6%) | 147,9 (+12,2%) | 147,2 (+11,6%) | 267,8 (+103,1%) |
| 05_Phenacetin | 27 | 145,3 ± 2,6 | 145,3 (-0,0%) | 169,7 (+16,8%) | 166,2 (+14,4%) | 164,9 (+13,5%) | 292,4 (+101,2%) |
| 04_Ephedrine | 28 | 144,4 ± 2,9 | 144,5 (+0,0%) | 164,4 (+13,8%) | 161,6 (+11,9%) | 159,0 (+10,0%) | 276,4 (+91,3%) |
| 03_Pregabalin | 29 | 135,9 ± 2,9 | 135,9 (+0,0%) | 153,9 (+13,3%) | 152,1 (+11,9%) | 149,8 (+10,2%) | 265,2 (+95,1%) |
| 15_Trichlormethiazide_01 | 29 | 166,0 ± 5,1 | 166,0 (-0,0%) | 195,2 (+17,6%) | 193,1 (+16,3%) | 195,0 (+17,4%) | 329,1 (+98,2%) |
| 15_Trichlormethiazide_02 | 29 | 160,6 ± 4,1 | 160,6 (-0,0%) | 193,8 (+20,6%) | 191,0 (+18,9%) | 194,4 (+21,0%) | 326,3 (+103,1%) |
| 06_Naproxen | 32 | 162,8 ± 2,9 | 162,8 (+0,0%) | 185,4 (+13,9%) | 183,1 (+12,4%) | 181,7 (+11,6%) | 320,0 (+96,5%) |
| 08_5-p-Methylphenyl-5-phenylhydantoin_01 | 35 | 169,6 ± 3,5 | 169,6 (-0,0%) | 190,3 (+12,2%) | 186,9 (+10,2%) | 186,4 (+9,9%) | 318,3 (+87,7%) |
| 08_5-p-Methylphenyl-5-phenylhydantoin_02 | 35 | 174,9 ± 3,7 | 174,8 (-0,0%) | 195,0 (+11,5%) | 191,7 (+9,6%) | 191,3 (+9,4%) | 319,1 (+82,5%) |
| 09_Trimethoprim | 40 | 190,7 ± 5,3 | 190,7 (-0,0%) | 209,1 (+9,6%) | 205,4 (+7,7%) | 204,3 (+7,1%) | 340,9 (+78,7%) |
| 07_Alprenolol | 42 | 162,4 ± 3,2 | 162,4 (+0,0%) | 192,2 (+18,4%) | 189,2 (+16,5%) | 186,2 (+14,7%) | não terminou |
| 10_Ondansetron | 42 | 180,2 ± 2,8 | 180,2 (-0,0%) | 205,8 (+14,2%) | 202,3 (+12,3%) | 199,1 (+10,4%) | não terminou |
| 13_Clozapine_N-oxide | 44 | 180,2 ± 3,1 | 180,3 (+0,0%) | 212,1 (+17,7%) | 208,5 (+15,7%) | 208,3 (+15,6%) | 354,8 (+96,9%) |
| 11_Cinchonine_01 | 45 | 177,2 ± 3,0 | 177,2 (+0,0%) | 207,3 (+17,0%) | 203,2 (+14,7%) | 200,5 (+13,1%) | 345,9 (+95,2%) |
| 11_Cinchonine_02 | 45 | 182,4 ± 3,8 | 182,4 (+0,0%) | 210,0 (+15,1%) | 206,5 (+13,2%) | 203,5 (+11,6%) | 344,6 (+88,9%) |
| 11_Cinchonine_03 | 45 | 178,1 ± 3,9 | 178,1 (+0,0%) | 204,9 (+15,0%) | 201,7 (+13,2%) | 200,2 (+12,4%) | não terminou |
| 12_Sulpiride_01 | 47 | 192,0 ± 5,3 | 192,0 (-0,0%) | 215,2 (+12,1%) | 212,5 (+10,6%) | 211,6 (+10,2%) | não terminou |
| 12_Sulpiride_02 | 47 | 200,9 ± 5,3 | 200,9 (-0,0%) | 228,5 (+13,7%) | 225,8 (+12,4%) | 223,9 (+11,4%) | 367,6 (+83,0%) |
| 14_Cortisone | 53 | 192,8 ± 3,2 | 192,8 (+0,0%) | 220,1 (+14,2%) | 216,3 (+12,2%) | 213,7 (+10,9%) | 355,5 (+84,4%) |
| 16_Amlodipine | 54 | 199,4 ± 4,2 | 199,4 (-0,0%) | 231,0 (+15,8%) | 227,5 (+14,1%) | 223,3 (+12,0%) | não terminou |
| 17_Doxazosin | 59 | 240,7 ± 5,4 | 240,7 (+0,0%) | 272,0 (+13,0%) | 267,3 (+11,0%) | 265,3 (+10,2%) | 443,9 (+84,4%) |
| 19_Sildenafil_01 | 64 | 217,3 ± 4,8 | 217,4 (+0,0%) | 247,0 (+13,7%) | 241,5 (+11,2%) | 240,1 (+10,5%) | não terminou |
| 19_Sildenafil_02 | 64 | 228,0 ± 5,0 | 228,1 (+0,1%) | 258,9 (+13,5%) | 254,4 (+11,6%) | 252,5 (+10,7%) | não terminou |
| 19_Sildenafil_03 | 64 | 240,1 ± 3,7 | 239,9 (-0,1%) | 268,5 (+11,9%) | 264,5 (+10,2%) | 260,9 (+8,7%) | não terminou |
| 19_Sildenafil_04 | 64 | 240,3 ± 3,8 | 240,2 (-0,0%) | 268,6 (+11,8%) | 263,9 (+9,8%) | 262,0 (+9,1%) | não terminou |
| 18_Verapamil | 72 | 232,8 ± 4,1 | 232,8 (+0,0%) | 269,6 (+15,8%) | 265,6 (+14,1%) | 263,7 (+13,3%) | não terminou |
| 20_Reserpine | 85 | 298,4 ± 5,6 | 298,4 (-0,0%) | 343,3 (+15,0%) | 338,7 (+13,5%) | 336,2 (+12,7%) | não terminou |
| 01_1mlt_carga_3_min | 432 | 865,7 ± 20,6 | 865,2 (-0,1%) | 930,8 (+7,5%) | 923,6 (+6,7%) | 912,2 (+5,4%) | não terminou |
| 02_1fd3_carga_3_min | 607 | 983,4 ± 18,2 | 983,2 (-0,0%) | 1040,5 (+5,8%) | 1031,2 (+4,9%) | 1030,0 (+4,7%) | não terminou |
| 03_6pti_carga_4_min | 880 | 1157,1 ± 17,2 | 1158,1 (+0,1%) | 1227,3 (+6,1%) | 1215,8 (+5,1%) | 1218,5 (+5,3%) | não terminou |
| 04_1ubq_carga_4_min | 1235 | 1322,0 ± 14,0 | 1322,6 (+0,0%) | 1387,3 (+4,9%) | 1387,0 (+4,9%) | 1383,6 (+4,7%) | não terminou |
| 22_1pfh_pH7 | 1297 | 1513,9 ± 15,4 | 1511,6 (-0,1%) | 1564,4 (+3,3%) | 1558,7 (+3,0%) | 1548,5 (+2,3%) | não terminou |
| 05_1lds_carga_6_min | 1595 | 1762,8 ± 30,3 | 1765,7 (+0,2%) | 1859,4 (+5,5%) | 1862,7 (+5,7%) | 1838,8 (+4,3%) | não terminou |
| 06_1hrc_carga_3_min | 1666 | 1604,9 ± 26,2 | 1604,1 (-0,1%) | 1726,2 (+7,6%) | 1700,4 (+6,0%) | 1696,4 (+5,7%) | não terminou |
| 06_1hrc_carga_5_min | 1668 | 1610,4 ± 25,2 | 1609,2 (-0,1%) | 1724,1 (+7,1%) | 1710,5 (+6,2%) | 1691,7 (+5,0%) | não terminou |
| 01_1hrc_carga_6_min | 1671 | 1600,5 ± 22,1 | 1601,4 (+0,1%) | 1679,3 (+4,9%) | 1668,2 (+4,2%) | 1657,4 (+3,6%) | não terminou |
| 08_1dpx_carga_5_min | 1957 | 1837,3 ± 27,3 | 1839,0 (+0,1%) | 1922,7 (+4,6%) | 1902,0 (+3,5%) | 1905,2 (+3,7%) | não terminou |
| 08_1dpx_carga_6_min | 1958 | 1846,4 ± 37,5 | 1848,2 (+0,1%) | 1950,0 (+5,6%) | 1947,1 (+5,5%) | 1930,4 (+4,5%) | não terminou |
| 08_1dpx_carga_8_min | 1960 | 1869,5 ± 41,2 | 1870,8 (+0,1%) | 1961,9 (+4,9%) | 1962,7 (+5,0%) | 1942,1 (+3,9%) | não terminou |
| 07_1hfx_carga_6_min | 1970 | 1872,6 ± 30,2 | 1870,5 (-0,1%) | 1970,8 (+5,2%) | 1950,8 (+4,2%) | 1954,6 (+4,4%) | não terminou |
| 09_1cfd_carga_7_min | 2293 | 2492,5 ± 34,1 | 2484,2 (-0,3%) | 2603,1 (+4,4%) | 2590,5 (+3,9%) | 2584,1 (+3,7%) | não terminou |
| 10_1vxg_carga_4_min | 2461 | 2066,0 ± 20,1 | 2061,6 (-0,2%) | 2140,3 (+3,6%) | 2135,8 (+3,4%) | 2123,8 (+2,8%) | não terminou |
| 02_2akq_01_carga_7_min | 2508 | 2122,1 ± 34,6 | 2120,0 (-0,1%) | 2211,8 (+4,2%) | 2212,9 (+4,3%) | 2201,5 (+3,7%) | não terminou |
| 11_1gzx_carga_13_min | 4392 | 3401,8 ± 36,0 | 3401,9 (+0,0%) | 3592,8 (+5,6%) | 3572,7 (+5,0%) | 3567,9 (+4,9%) | não terminou |
| 02_2akq_02_carga_11_min | 5010 | 3610,6 ± 56,3 | 3607,2 (-0,1%) | 3722,8 (+3,1%) | 3654,8 (+1,2%) | 3643,7 (+0,9%) | não terminou |
| 03_3bsz_carga_14_min | 7293 | 4295,9 ± 33,8 | 4295,4 (-0,0%) | 4486,4 (+4,4%) | 4482,0 (+4,3%) | 4432,1 (+3,2%) | não terminou |
| 21_1jst_pH7 | 9091 | 5205,6 ± 72,4 | 5212,7 (+0,1%) | 5340,4 (+2,6%) | 5329,4 (+2,4%) | 5277,0 (+1,4%) | não terminou |
| 05_3v03_carga_14_min | 9223 | 5641,9 ± 66,8 | 5656,0 (+0,3%) | 5920,9 (+4,9%) | 5849,5 (+3,7%) | 5867,3 (+4,0%) | não terminou |
| 06_1tei_carga_20_min | 14295 | 7039,6 ± 78,4 | 7050,0 (+0,1%) | 7158,6 (+1,7%) | 7108,9 (+1,0%) | 7149,2 (+1,6%) | não terminou |
| 07_4ayu_carga_22_min | 16385 | 8436,2 ± 88,5 | 8432,5 (-0,0%) | 8585,4 (+1,8%) | 8632,6 (+2,3%) | 8532,0 (+1,1%) | não terminou |
| 23_1bf5_pH7 | 19091 | 11830,8 ± 220,7 | 11863,5 (+0,3%) | 11871,1 (+0,3%) | 11777,0 (-0,5%) | 11764,0 (-0,6%) | não terminou |
| 08_4w6z_carga_23_min | 20642 | 10672,3 ± 191,6 | 10636,3 (-0,3%) | 10910,5 (+2,2%) | 10812,0 (+1,3%) | 10828,6 (+1,5%) | não terminou |
| 24_1gpb_pH7 | 26736 | 11033,3 ± 117,6 | 11064,1 (+0,3%) | 11136,6 (+0,9%) | 11157,9 (+1,1%) | 11173,6 (+1,3%) | não terminou |
| 09_1aqf_carga_31_min | 32170 | 12660,8 ± 130,4 | 12701,0 (+0,3%) | 12915,3 (+2,0%) | 12803,4 (+1,1%) | 12921,0 (+2,1%) | não terminou |
| 10_4avt_carga_31_min | 32774 | 12679,8 ± 117,8 | 12716,0 (+0,3%) | 12865,4 (+1,5%) | 12829,2 (+1,2%) | 12817,5 (+1,1%) | não terminou |

</details>

## 5. Efeito no tempo

Tempo com 32 cores. A comparação usa só as moléculas que terminaram com as duas tabelas. O custo por átomo é o mesmo; o tempo muda porque ε e σ alteram a forma das trajetórias, o número de passos e o alcance da busca do parâmetro de impacto.

| Gás | Tabela | Moléculas | Tempo com a atual | Tempo com a nova | Mudança no total | Faixa por molécula |
| --- | --- | --- | --- | --- | --- | --- |
| He | IUPAC | 56 | 3,4 min | 3,4 min | +0,6% | 0,97x a 1,80x |
| He | UFF | 56 | 3,4 min | 3,5 min | +2,7% | 0,97x a 1,81x |
| He | UFFnativo | 56 | 3,4 min | 3,8 min | +10,1% | 0,99x a 1,81x |
| He | DREIDING | 56 | 3,4 min | 3,6 min | +4,2% | 0,95x a 1,81x |
| He | OpenKIM | 31 | 6,26 s | 24,41 s | +289,6% | 2,34x a 4,44x |
| N2 | IUPAC | 56 | 21,7 min | 22,1 min | +1,8% | 0,98x a 1,14x |
| N2 | UFF | 56 | 21,7 min | 21,9 min | +0,9% | 0,96x a 1,32x |
| N2 | UFFnativo | 56 | 21,7 min | 22,3 min | +3,0% | 0,96x a 1,69x |
| N2 | DREIDING | 56 | 21,7 min | 21,2 min | -2,1% | 0,94x a 1,14x |
| N2 | OpenKIM | 17 | 8,56 s | 30,93 s | +261,1% | 2,95x a 4,05x |

<details><summary>He: tempo por molécula (s, 32 cores)</summary>

| Arquivo | Átomos | Atual | IUPAC | UFF | UFFnativo | DREIDING | OpenKIM |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 01_N-ethylaniline_mulliken | 21 | 0,05 | 0,06 | 0,06 | 0,06 | 0,06 | 0,11 |
| 02_Acetaminophen | 21 | 0,04 | 0,06 | 0,06 | 0,06 | 0,06 | 0,11 |
| 05_Phenacetin | 27 | 0,05 | 0,06 | 0,06 | 0,06 | 0,06 | 0,16 |
| 04_Ephedrine | 28 | 0,05 | 0,06 | 0,06 | 0,06 | 0,06 | 0,11 |
| 03_Pregabalin | 29 | 0,05 | 0,06 | 0,06 | 0,06 | 0,06 | 0,16 |
| 15_Trichlormethiazide_01 | 29 | 0,05 | 0,06 | 0,06 | 0,06 | 0,06 | 0,11 |
| 15_Trichlormethiazide_02 | 29 | 0,05 | 0,06 | 0,06 | 0,06 | 0,06 | 0,16 |
| 06_Naproxen | 32 | 0,05 | 0,06 | 0,06 | 0,06 | 0,06 | 0,11 |
| 08_5-p-Methylphenyl-5-phenylhydantoin_01 | 35 | 0,06 | 0,06 | 0,06 | 0,06 | 0,06 | 0,16 |
| 08_5-p-Methylphenyl-5-phenylhydantoin_02 | 35 | 0,06 | 0,06 | 0,06 | 0,06 | 0,06 | 0,16 |
| 09_Trimethoprim | 40 | 0,05 | 0,06 | 0,06 | 0,06 | 0,06 | 0,16 |
| 07_Alprenolol | 42 | 0,06 | 0,11 | 0,11 | 0,11 | 0,11 | 0,21 |
| 10_Ondansetron | 42 | 0,07 | 0,11 | 0,11 | 0,11 | 0,11 | 0,21 |
| 13_Clozapine_N-oxide | 44 | 0,06 | 0,06 | 0,06 | 0,06 | 0,06 | 0,16 |
| 11_Cinchonine_01 | 45 | 0,06 | 0,06 | 0,11 | 0,11 | 0,11 | 0,21 |
| 11_Cinchonine_02 | 45 | 0,06 | 0,11 | 0,11 | 0,11 | 0,11 | 0,21 |
| 11_Cinchonine_03 | 45 | 0,06 | 0,11 | 0,11 | 0,11 | 0,11 | 0,21 |
| 12_Sulpiride_01 | 47 | 0,07 | 0,11 | 0,11 | 0,11 | 0,11 | 0,21 |
| 12_Sulpiride_02 | 47 | 0,07 | 0,11 | 0,11 | 0,11 | 0,11 | 0,21 |
| 14_Cortisone | 53 | 0,07 | 0,11 | 0,11 | 0,11 | 0,11 | 0,21 |
| 16_Amlodipine | 54 | 0,07 | 0,11 | 0,11 | 0,11 | 0,11 | 0,21 |
| 17_Doxazosin | 59 | 0,07 | 0,11 | 0,11 | 0,11 | 0,11 | 0,21 |
| 19_Sildenafil_01 | 64 | 0,07 | 0,11 | 0,11 | 0,11 | 0,11 | 0,21 |
| 19_Sildenafil_02 | 64 | 0,07 | 0,11 | 0,11 | 0,11 | 0,11 | 0,21 |
| 19_Sildenafil_03 | 64 | 0,07 | 0,11 | 0,11 | 0,11 | 0,11 | 0,21 |
| 19_Sildenafil_04 | 64 | 0,07 | 0,11 | 0,11 | 0,11 | 0,11 | 0,21 |
| 18_Verapamil | 72 | 0,08 | 0,11 | 0,11 | 0,11 | 0,11 | 0,26 |
| 20_Reserpine | 85 | 0,08 | 0,11 | 0,11 | 0,11 | 0,11 | 0,26 |
| 01_1mlt_carga_3_min | 432 | 0,62 | 0,61 | 0,66 | 0,66 | 0,66 | 2,17 |
| 02_1fd3_carga_3_min | 607 | 1,10 | 1,11 | 1,17 | 1,17 | 1,17 | 4,47 |
| 03_6pti_carga_4_min | 880 | 1,70 | 1,72 | 1,77 | 1,77 | 1,72 | não terminou |
| 04_1ubq_carga_4_min | 1235 | 2,15 | 2,17 | 2,22 | 2,27 | 2,22 | não terminou |
| 22_1pfh_pH7 | 1297 | 2,62 | 2,62 | 2,67 | 2,72 | 2,67 | não terminou |
| 05_1lds_carga_6_min | 1595 | 2,82 | 2,82 | 2,92 | 2,92 | 2,87 | 12,53 |
| 06_1hrc_carga_3_min | 1666 | 2,96 | 2,97 | 3,07 | 3,12 | 3,07 | não terminou |
| 06_1hrc_carga_5_min | 1668 | 3,19 | 3,22 | 3,32 | 3,37 | 3,27 | não terminou |
| 01_1hrc_carga_6_min | 1671 | 3,68 | 3,67 | 3,77 | 3,82 | 3,72 | não terminou |
| 08_1dpx_carga_5_min | 1957 | 3,08 | 3,12 | 3,22 | 3,27 | 3,17 | não terminou |
| 08_1dpx_carga_6_min | 1958 | 3,21 | 3,22 | 3,37 | 3,37 | 3,32 | não terminou |
| 08_1dpx_carga_8_min | 1960 | 3,60 | 3,62 | 3,72 | 3,77 | 3,67 | não terminou |
| 07_1hfx_carga_6_min | 1970 | 3,96 | 3,97 | 4,02 | 4,07 | 4,02 | não terminou |
| 09_1cfd_carga_7_min | 2293 | 3,19 | 3,22 | 3,27 | 3,32 | 3,27 | não terminou |
| 10_1vxg_carga_4_min | 2461 | 4,73 | 4,77 | 4,82 | 5,87 | 4,77 | não terminou |
| 02_2akq_01_carga_7_min | 2508 | 4,48 | 4,52 | 4,62 | 4,67 | 4,57 | não terminou |
| 11_1gzx_carga_13_min | 4392 | 6,97 | 6,97 | 7,07 | 7,17 | 7,02 | não terminou |
| 02_2akq_02_carga_11_min | 5010 | 5,45 | 5,47 | 5,62 | 5,67 | 5,57 | não terminou |
| 03_3bsz_carga_14_min | 7293 | 9,72 | 9,88 | 10,03 | 10,43 | 9,83 | não terminou |
| 21_1jst_pH7 | 9091 | 8,48 | 8,53 | 8,78 | 9,08 | 8,58 | não terminou |
| 05_3v03_carga_14_min | 9223 | 10,89 | 10,53 | 10,63 | 11,68 | 10,43 | não terminou |
| 06_1tei_carga_20_min | 14295 | 14,32 | 14,33 | 14,74 | 17,04 | 17,59 | não terminou |
| 07_4ayu_carga_22_min | 16385 | 16,03 | 15,74 | 15,54 | 15,89 | 15,19 | não terminou |
| 23_1bf5_pH7 | 19091 | 8,95 | 8,98 | 9,23 | 14,64 | 9,18 | não terminou |
| 08_4w6z_carga_23_min | 20642 | 13,70 | 13,43 | 13,53 | 13,98 | 13,63 | não terminou |
| 24_1gpb_pH7 | 26736 | 14,06 | 15,09 | 15,29 | 16,54 | 14,43 | não terminou |
| 09_1aqf_carga_31_min | 32170 | 18,96 | 18,89 | 19,44 | 20,04 | 22,65 | não terminou |
| 10_4avt_carga_31_min | 32774 | 29,11 | 29,01 | 29,86 | 31,36 | 29,26 | não terminou |

</details>

<details><summary>N2: tempo por molécula (s, 32 cores)</summary>

| Arquivo | Átomos | Atual | IUPAC | UFF | UFFnativo | DREIDING | OpenKIM |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 01_N-ethylaniline_mulliken | 21 | 0,35 | 0,36 | 0,36 | 0,36 | 0,36 | 1,07 |
| 02_Acetaminophen | 21 | 0,34 | 0,36 | 0,36 | 0,36 | 0,36 | 1,02 |
| 05_Phenacetin | 27 | 0,46 | 0,46 | 0,46 | 0,46 | 0,46 | 1,52 |
| 04_Ephedrine | 28 | 0,36 | 0,41 | 0,41 | 0,41 | 0,41 | 1,22 |
| 03_Pregabalin | 29 | 0,44 | 0,46 | 0,46 | 0,46 | 0,46 | 1,42 |
| 15_Trichlormethiazide_01 | 29 | 0,44 | 0,46 | 0,46 | 0,46 | 0,46 | 1,42 |
| 15_Trichlormethiazide_02 | 29 | 0,46 | 0,46 | 0,46 | 0,46 | 0,46 | 1,42 |
| 06_Naproxen | 32 | 0,43 | 0,46 | 0,46 | 0,46 | 0,46 | 1,52 |
| 08_5-p-Methylphenyl-5-phenylhydantoin_01 | 35 | 0,54 | 0,56 | 0,56 | 0,56 | 0,56 | 2,02 |
| 08_5-p-Methylphenyl-5-phenylhydantoin_02 | 35 | 0,55 | 0,56 | 0,56 | 0,56 | 0,56 | 2,02 |
| 09_Trimethoprim | 40 | 0,45 | 0,46 | 0,46 | 0,46 | 0,46 | 1,72 |
| 07_Alprenolol | 42 | 0,60 | 0,61 | 0,61 | 0,61 | 0,61 | não terminou |
| 10_Ondansetron | 42 | 0,61 | 0,61 | 0,61 | 0,61 | 0,61 | não terminou |
| 13_Clozapine_N-oxide | 44 | 0,55 | 0,56 | 0,56 | 0,56 | 0,56 | 2,17 |
| 11_Cinchonine_01 | 45 | 0,61 | 0,61 | 0,61 | 0,61 | 0,61 | 2,37 |
| 11_Cinchonine_02 | 45 | 0,61 | 0,61 | 0,61 | 0,61 | 0,61 | 2,47 |
| 11_Cinchonine_03 | 45 | 0,60 | 0,61 | 0,61 | 0,61 | 0,61 | não terminou |
| 12_Sulpiride_01 | 47 | 0,65 | 0,66 | 0,66 | 0,66 | 0,66 | não terminou |
| 12_Sulpiride_02 | 47 | 0,60 | 0,61 | 0,61 | 0,61 | 0,61 | 2,27 |
| 14_Cortisone | 53 | 0,67 | 0,71 | 0,71 | 0,71 | 0,71 | 2,52 |
| 16_Amlodipine | 54 | 0,70 | 0,71 | 0,71 | 0,71 | 0,71 | não terminou |
| 17_Doxazosin | 59 | 0,69 | 0,71 | 0,71 | 0,71 | 0,71 | 2,82 |
| 19_Sildenafil_01 | 64 | 0,75 | 0,76 | 0,76 | 0,76 | 0,76 | não terminou |
| 19_Sildenafil_02 | 64 | 0,75 | 0,76 | 0,76 | 0,76 | 0,76 | não terminou |
| 19_Sildenafil_03 | 64 | 0,74 | 0,76 | 0,76 | 0,76 | 0,76 | não terminou |
| 19_Sildenafil_04 | 64 | 0,74 | 0,76 | 0,76 | 0,76 | 0,76 | não terminou |
| 18_Verapamil | 72 | 0,82 | 0,86 | 0,86 | 0,86 | 0,86 | não terminou |
| 20_Reserpine | 85 | 0,93 | 0,96 | 0,96 | 0,96 | 0,96 | não terminou |
| 01_1mlt_carga_3_min | 432 | 5,06 | 5,07 | 5,17 | 5,12 | 5,12 | não terminou |
| 02_1fd3_carga_3_min | 607 | 7,36 | 7,37 | 7,57 | 7,52 | 7,52 | não terminou |
| 03_6pti_carga_4_min | 880 | 12,99 | 13,03 | 12,78 | 12,78 | 12,73 | não terminou |
| 04_1ubq_carga_4_min | 1235 | 16,66 | 16,69 | 16,69 | 16,74 | 16,59 | não terminou |
| 22_1pfh_pH7 | 1297 | 16,49 | 16,49 | 16,54 | 16,54 | 16,49 | não terminou |
| 05_1lds_carga_6_min | 1595 | 16,75 | 16,79 | 16,84 | 16,84 | 16,74 | não terminou |
| 06_1hrc_carga_3_min | 1666 | 16,83 | 16,89 | 17,09 | 16,99 | 16,89 | não terminou |
| 06_1hrc_carga_5_min | 1668 | 18,75 | 18,84 | 18,89 | 18,74 | 18,74 | não terminou |
| 01_1hrc_carga_6_min | 1671 | 24,95 | 25,05 | 24,25 | 24,40 | 24,25 | não terminou |
| 08_1dpx_carga_5_min | 1957 | 19,51 | 19,49 | 19,64 | 19,54 | 19,44 | não terminou |
| 08_1dpx_carga_6_min | 1958 | 20,95 | 20,89 | 20,89 | 20,84 | 20,74 | não terminou |
| 08_1dpx_carga_8_min | 1960 | 22,48 | 22,50 | 22,50 | 22,45 | 22,30 | não terminou |
| 07_1hfx_carga_6_min | 1970 | 26,51 | 26,50 | 25,75 | 25,95 | 25,95 | não terminou |
| 09_1cfd_carga_7_min | 2293 | 24,29 | 24,35 | 24,00 | 23,95 | 23,80 | não terminou |
| 10_1vxg_carga_4_min | 2461 | 30,24 | 30,26 | 29,51 | 29,36 | 29,26 | não terminou |
| 02_2akq_01_carga_7_min | 2508 | 25,04 | 24,95 | 24,85 | 24,85 | 24,75 | não terminou |
| 11_1gzx_carga_13_min | 4392 | 47,56 | 47,53 | 46,98 | 47,13 | 46,53 | não terminou |
| 02_2akq_02_carga_11_min | 5010 | 33,66 | 33,66 | 33,56 | 33,56 | 33,41 | não terminou |
| 03_3bsz_carga_14_min | 7293 | 55,84 | 55,94 | 55,04 | 55,04 | 54,99 | não terminou |
| 21_1jst_pH7 | 9091 | 57,68 | 56,60 | 57,95 | 60,40 | 54,09 | não terminou |
| 05_3v03_carga_14_min | 9223 | 65,70 | 65,91 | 63,86 | 63,71 | 63,05 | não terminou |
| 06_1tei_carga_20_min | 14295 | 86,97 | 95,76 | 115,13 | 83,48 | 83,69 | não terminou |
| 07_4ayu_carga_22_min | 16385 | 92,43 | 92,55 | 91,10 | 90,59 | 89,74 | não terminou |
| 23_1bf5_pH7 | 19091 | 68,49 | 69,21 | 67,11 | 68,66 | 67,76 | não terminou |
| 08_4w6z_carga_23_min | 20642 | 90,13 | 88,89 | 86,84 | 88,59 | 87,24 | não terminou |
| 24_1gpb_pH7 | 26736 | 81,62 | 80,93 | 81,08 | 138,11 | 81,38 | não terminou |
| 09_1aqf_carga_31_min | 32170 | 130,61 | 144,13 | 127,45 | 127,95 | 127,70 | não terminou |
| 10_4avt_carga_31_min | 32774 | 168,77 | 170,61 | 166,56 | 163,20 | 165,81 | não terminou |

</details>

### Execuções sem resultado

Limite por cálculo: 30 min ou 20 vezes o tempo com a tabela atual, o que for maior. O programa também para sozinho quando muitas trajetórias não conservam energia.

| Tabela | Gás | Arquivo | Motivo | Tempo |
| --- | --- | --- | --- | --- |
| OpenKIM | He | 03_6pti_carga_4_min | erro do programa (código 1) | 6,97 s |
| OpenKIM | He | 04_1ubq_carga_4_min | erro do programa (código 1) | 9,73 s |
| OpenKIM | He | 22_1pfh_pH7 | erro do programa (código 1) | 11,43 s |
| OpenKIM | He | 06_1hrc_carga_3_min | erro do programa (código 1) | 14,84 s |
| OpenKIM | He | 06_1hrc_carga_5_min | erro do programa (código 1) | 15,24 s |
| OpenKIM | He | 01_1hrc_carga_6_min | erro do programa (código 1) | 17,49 s |
| OpenKIM | He | 08_1dpx_carga_5_min | erro do programa (código 1) | 15,29 s |
| OpenKIM | He | 08_1dpx_carga_6_min | erro do programa (código 1) | 15,99 s |
| OpenKIM | He | 08_1dpx_carga_8_min | erro do programa (código 1) | 16,24 s |
| OpenKIM | He | 07_1hfx_carga_6_min | erro do programa (código 1) | 18,59 s |
| OpenKIM | He | 09_1cfd_carga_7_min | erro do programa (código 1) | 13,93 s |
| OpenKIM | He | 10_1vxg_carga_4_min | erro do programa (código 1) | 25,50 s |
| OpenKIM | He | 02_2akq_01_carga_7_min | erro do programa (código 1) | 22,55 s |
| OpenKIM | He | 11_1gzx_carga_13_min | erro do programa (código 1) | 32,91 s |
| OpenKIM | He | 02_2akq_02_carga_11_min | erro do programa (código 1) | 29,06 s |
| OpenKIM | He | 03_3bsz_carga_14_min | erro do programa (código 1) | 55,55 s |
| OpenKIM | He | 21_1jst_pH7 | erro do programa (código 1) | 52,44 s |
| OpenKIM | He | 05_3v03_carga_14_min | erro do programa (código 1) | 61,05 s |
| OpenKIM | He | 06_1tei_carga_20_min | erro do programa (código 1) | 89,45 s |
| OpenKIM | He | 07_4ayu_carga_22_min | erro do programa (código 1) | 93,00 s |
| OpenKIM | He | 23_1bf5_pH7 | erro do programa (código 1) | 45,18 s |
| OpenKIM | He | 08_4w6z_carga_23_min | erro do programa (código 1) | 76,78 s |
| OpenKIM | He | 24_1gpb_pH7 | erro do programa (código 1) | 110,13 s |
| OpenKIM | He | 09_1aqf_carga_31_min | erro do programa (código 1) | 2,2 min |
| OpenKIM | He | 10_4avt_carga_31_min | erro do programa (código 1) | 3,0 min |
| OpenKIM | N2 | 07_Alprenolol | erro do programa (código 1) | 2,27 s |
| OpenKIM | N2 | 10_Ondansetron | erro do programa (código 1) | 2,47 s |
| OpenKIM | N2 | 11_Cinchonine_03 | erro do programa (código 1) | 2,27 s |
| OpenKIM | N2 | 12_Sulpiride_01 | erro do programa (código 1) | 2,47 s |
| OpenKIM | N2 | 16_Amlodipine | erro do programa (código 1) | 2,77 s |
| OpenKIM | N2 | 19_Sildenafil_01 | erro do programa (código 1) | 3,12 s |
| OpenKIM | N2 | 19_Sildenafil_02 | erro do programa (código 1) | 3,12 s |
| OpenKIM | N2 | 19_Sildenafil_03 | erro do programa (código 1) | 3,07 s |
| OpenKIM | N2 | 19_Sildenafil_04 | erro do programa (código 1) | 3,17 s |
| OpenKIM | N2 | 18_Verapamil | erro do programa (código 1) | 3,57 s |
| OpenKIM | N2 | 20_Reserpine | erro do programa (código 1) | 4,27 s |
| OpenKIM | N2 | 01_1mlt_carga_3_min | erro do programa (código 1) | 34,81 s |
| OpenKIM | N2 | 02_1fd3_carga_3_min | erro do programa (código 1) | 57,70 s |
| OpenKIM | N2 | 03_6pti_carga_4_min | erro do programa (código 1) | 90,69 s |
| OpenKIM | N2 | 04_1ubq_carga_4_min | erro do programa (código 1) | 2,3 min |
| OpenKIM | N2 | 22_1pfh_pH7 | erro do programa (código 1) | 2,4 min |
| OpenKIM | N2 | 05_1lds_carga_6_min | erro do programa (código 1) | 2,3 min |
| OpenKIM | N2 | 06_1hrc_carga_3_min | erro do programa (código 1) | 3,0 min |
| OpenKIM | N2 | 06_1hrc_carga_5_min | erro do programa (código 1) | 2,8 min |
| OpenKIM | N2 | 01_1hrc_carga_6_min | erro do programa (código 1) | 3,4 min |
| OpenKIM | N2 | 08_1dpx_carga_5_min | erro do programa (código 1) | 3,0 min |
| OpenKIM | N2 | 08_1dpx_carga_6_min | erro do programa (código 1) | 3,0 min |
| OpenKIM | N2 | 08_1dpx_carga_8_min | erro do programa (código 1) | 3,0 min |
| OpenKIM | N2 | 07_1hfx_carga_6_min | erro do programa (código 1) | 3,7 min |
| OpenKIM | N2 | 09_1cfd_carga_7_min | erro do programa (código 1) | 3,1 min |
| OpenKIM | N2 | 10_1vxg_carga_4_min | erro do programa (código 1) | 4,9 min |
| OpenKIM | N2 | 02_2akq_01_carga_7_min | erro do programa (código 1) | 3,7 min |
| OpenKIM | N2 | 11_1gzx_carga_13_min | erro do programa (código 1) | 6,3 min |
| OpenKIM | N2 | 02_2akq_02_carga_11_min | erro do programa (código 1) | 5,0 min |
| OpenKIM | N2 | 03_3bsz_carga_14_min | erro do programa (código 1) | 8,6 min |
| OpenKIM | N2 | 21_1jst_pH7 | erro do programa (código 1) | 10,3 min |
| OpenKIM | N2 | 05_3v03_carga_14_min | erro do programa (código 1) | 11,0 min |
| OpenKIM | N2 | 06_1tei_carga_20_min | erro do programa (código 1) | 13,8 min |
| OpenKIM | N2 | 07_4ayu_carga_22_min | erro do programa (código 1) | 14,5 min |
| OpenKIM | N2 | 23_1bf5_pH7 | erro do programa (código 1) | 8,9 min |
| OpenKIM | N2 | 08_4w6z_carga_23_min | erro do programa (código 1) | 12,7 min |
| OpenKIM | N2 | 24_1gpb_pH7 | erro do programa (código 1) | 18,6 min |
| OpenKIM | N2 | 09_1aqf_carga_31_min | erro do programa (código 1) | 19,0 min |
| OpenKIM | N2 | 10_4avt_carga_31_min | erro do programa (código 1) | 26,1 min |

## 6. Como usar estes resultados

- **As novas tabelas mostram sensibilidade, não acerto.** Não há CCS experimentais neste trabalho, então uma CCS diferente não é melhor nem pior por si só.
- **As tabelas atuais continuam sendo o padrão indicado.** No He, elas foram calibradas contra medidas; UFF e DREIDING são campos de força genéricos e precisariam de recalibração para uso quantitativo.
- **UFF ou DREIDING ajudam quando o íon tem um elemento sem parâmetros,** como Cl, Br, I ou metais. Nesse caso, vale completar só o elemento que falta na tabela atual, em vez de trocar tudo, e validar.
- **OpenKIM não deve ser usado para CCS.**

Para usar uma tabela, copie o CSV por cima de `config/AtomsMLJHe.csv` ou `config/AtomsMLJN2.csv`, guardando o original.

## 7. Arquivos

- `data/tabelas.csv` e `data/logs_tabelas/`: execuções e saídas
- `data/tabelas_usadas/`: cópia exata dos CSVs usados, com MD5
- `scripts/bench_fila.py` e `scripts/report_fila.py`: execução e relatório
