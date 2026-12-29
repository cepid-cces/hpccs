# HPCCS: versão antiga com 1 core contra a versão atual com 1 a 32 cores

## 1. Resumo

- **He:** a versão antiga com 1 core leva 6,8 h para 56 moléculas; a atual leva 98,3 min com 1 core (4,1x mais rápida) e 3,4 min com 32 cores (118,6x).
- **N2:** a versão antiga com 1 core leva 152,6 h para 56 moléculas; a atual leva 11,0 h com 1 core (13,8x mais rápida) e 21,7 min com 32 cores (422,3x).
- **CCS em He:** a atual difere da antiga em +0,63% na média; 0 de 56 moléculas passam de 2 erros padrão.
- **CCS em N2:** a atual difere da antiga em +0,37% na média; 0 de 56 moléculas passam de 2 erros padrão.

## 2. O que foi feito

As 56 moléculas do [benchmark da versão atual](relatorio_benchmark.md) foram calculadas em He e N2 com a **versão antiga** (`/home/opc/hpccs-v0/hpccs`, commit `cbfaa56`) usando 1 core. Os tempos da versão atual são os já medidos com 1, 2, 4, 8, 16 e 32 cores; nada dela foi refeito.

|  | Versão antiga | Versão atual |
| --- | --- | --- |
| Cores | 1 | 1 a 32 |
| Build | `-O3 -march=native -mfma -ffast-math -flto` | `-O3 -march=native -mfma -ffast-math` |
| Compilador | GCC 16.0.1 (mesma imagem) | GCC 16.0.1 |
| `config.in` | `1 10 20 50 1000 298.0 <gás>` | o mesmo, mais modelo N2 = 0 e corte |
| Soma do potencial | exata (não existe corte) | exata até 100 átomos; corte de 12 Å acima |
| Tabelas LJ | as da própria versão antiga | `config/` |

**Por que essa build:** medi quatro variantes da versão antiga com 1 core (menor tempo em s; "–" = não medido). O LTO empata em He e reduz o tempo do N2 pela metade, então foi usado em tudo. Os makefiles originais não usam LTO: quem compilar com eles verá, em N2, um tempo maior que o deste relatório.

| Build | He 01_1mlt_carga_3_min | He 20_Reserpine | N2 01_1mlt_carga_3_min | N2 20_Reserpine |
| --- | --- | --- | --- | --- |
| `-O3` (makefile original) | 18,62 | 3,39 | 755,80 | 121,50 |
| `-O2` | 22,61 | 4,08 | – | 123,13 |
| `-O3 -flto` (usado) | 18,63 | 3,42 | 352,38 | 58,42 |
| `-O3`, vetores de 512 bits | 19,65 | 3,78 | – | 122,56 |

**Arquivos adaptados:** `21_1jst_pH7`, `22_1pfh_pH7`, `23_1bf5_pH7`, `24_1gpb_pH7` têm a coluna de cadeia (11 campos), que o leitor antigo não entende. Com os originais, ele termina com código 0 e CCS = 0, sem mensagem de erro clara. Para comparar, a versão antiga recebeu cópias com os mesmos átomos, coordenadas e cargas, sem a cadeia, com `HETATM` trocado por `ATOM` e o nome do átomo trocado pelo elemento (`data/v0_pqr/`).

**Medição:** moléculas de até 100 átomos rodaram uma por vez. As proteínas rodaram até 28 ao mesmo tempo, cada uma presa a um core físico só dela, porque em sequência levariam vários dias a mais. Execuções com menos de 30 s em moléculas pequenas foram feitas 3 vezes e vale a mediana; as demais, uma vez.

Para medir a interferência, 8 cálculos de proteína foram repetidos com a máquina livre: o tempo em paralelo foi de -0,1% a +0,1% em relação ao isolado (média +0,1%). O speedup das proteínas carrega essa margem.

## 3. Speedup

Speedup = tempo da versão antiga com 1 core ÷ tempo da versão atual com N cores. "Só paralelismo" é o speedup da versão atual sobre ela mesma com 1 core; a diferença entre os dois é o ganho do código novo.

| Gás | Versão e cores | Tempo total | Speedup do total | Média por arquivo (geom.) | Faixa | Só paralelismo |
| --- | --- | --- | --- | --- | --- | --- |
| He | antiga, 1 | 6,8 h | 1,00x | 1,00x | – | – |
| He | atual, 1 | 98,3 min | 4,13x | 1,72x | 0,99x a 8,90x | 1,00x |
| He | atual, 2 | 49,2 min | 8,26x | 3,42x | 1,96x a 17,73x | 2,00x |
| He | atual, 4 | 24,6 min | 16,50x | 6,79x | 3,91x a 35,37x | 3,99x |
| He | atual, 8 | 12,4 min | 32,82x | 13,33x | 7,78x a 70,23x | 7,95x |
| He | atual, 16 | 6,5 min | 62,87x | 25,28x | 14,95x a 134,70x | 15,22x |
| He | atual, 32 | 3,4 min | 118,60x | 45,54x | 27,61x a 255,65x | 28,72x |
| N2 | antiga, 1 | 152,6 h | 1,00x | 1,00x | – | – |
| N2 | atual, 1 | 11,0 h | 13,82x | 3,56x | 1,76x a 26,60x | 1,00x |
| N2 | atual, 2 | 5,5 h | 27,52x | 7,09x | 3,49x a 53,02x | 1,99x |
| N2 | atual, 4 | 2,8 h | 54,98x | 14,14x | 6,96x a 105,98x | 3,98x |
| N2 | atual, 8 | 83,6 min | 109,47x | 28,09x | 13,79x a 211,16x | 7,92x |
| N2 | atual, 16 | 42,3 min | 216,65x | 54,58x | 26,42x a 418,83x | 15,68x |
| N2 | atual, 32 | 21,7 min | 422,35x | 103,96x | 48,95x a 824,13x | 30,56x |

O total é dominado pelas proteínas grandes; a média geométrica dá o mesmo peso a cada arquivo.

### Por tamanho (média geométrica)

| Gás | Tamanho | Arquivos | 1 c | 2 c | 4 c | 8 c | 16 c | 32 c |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| He | até 100 átomos | 28 | 1,4x | 2,8x | 5,6x | 10,9x | 20,4x | 35,2x |
| He | 101 a 5.100 átomos | 18 | 1,3x | 2,6x | 5,3x | 10,4x | 20,1x | 37,7x |
| He | mais de 5.100 átomos | 10 | 4,6x | 9,2x | 18,3x | 36,4x | 69,7x | 131,4x |
| N2 | até 100 átomos | 28 | 2,1x | 4,1x | 8,1x | 16,1x | 30,8x | 57,4x |
| N2 | 101 a 5.100 átomos | 18 | 3,8x | 7,5x | 15,0x | 29,9x | 59,2x | 114,9x |
| N2 | mais de 5.100 átomos | 10 | 14,9x | 29,8x | 59,4x | 118,4x | 234,5x | 458,0x |

![Speedup sobre a versão antiga](figuras/v0_speedup.png)

### Por arquivo

<details><summary>He: tempo da versão antiga (s) e speedup da atual</summary>

| Arquivo | Átomos | Antiga 1 c (s) | Atual 1 c (s) | Atual 32 c (s) | Speedup 1 c | Speedup 2 c | Speedup 4 c | Speedup 8 c | Speedup 16 c | Speedup 32 c |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 01_N-ethylaniline_mulliken | 21 | 1,34 | 1,07 | 0,05 | 1,26x | 2,47x | 4,87x | 9,36x | 17,46x | 28,83x |
| 02_Acetaminophen | 21 | 1,30 | 1,03 | 0,04 | 1,26x | 2,49x | 4,88x | 9,38x | 17,43x | 29,01x |
| 05_Phenacetin | 27 | 1,55 | 1,25 | 0,05 | 1,24x | 2,44x | 4,81x | 9,33x | 17,46x | 30,00x |
| 04_Ephedrine | 28 | 1,48 | 1,06 | 0,05 | 1,40x | 2,76x | 5,41x | 10,41x | 19,38x | 32,21x |
| 03_Pregabalin | 29 | 1,74 | 1,32 | 0,05 | 1,32x | 2,60x | 5,12x | 9,92x | 18,64x | 32,12x |
| 15_Trichlormethiazide_01 | 29 | 1,46 | 1,14 | 0,05 | 1,28x | 2,54x | 5,00x | 9,63x | 18,01x | 30,11x |
| 15_Trichlormethiazide_02 | 29 | 1,52 | 1,18 | 0,05 | 1,29x | 2,55x | 5,02x | 9,70x | 18,16x | 30,71x |
| 06_Naproxen | 32 | 1,61 | 1,13 | 0,05 | 1,43x | 2,83x | 5,56x | 10,74x | 19,92x | 33,76x |
| 08_5-p-Methylphenyl-5-phenylhydantoin_01 | 35 | 1,94 | 1,51 | 0,06 | 1,29x | 2,54x | 5,02x | 9,76x | 18,36x | 32,13x |
| 08_5-p-Methylphenyl-5-phenylhydantoin_02 | 35 | 1,94 | 1,53 | 0,06 | 1,27x | 2,54x | 5,02x | 9,74x | 18,34x | 31,77x |
| 09_Trimethoprim | 40 | 1,78 | 1,18 | 0,05 | 1,50x | 2,97x | 5,84x | 11,29x | 20,84x | 34,85x |
| 07_Alprenolol | 42 | 2,26 | 1,62 | 0,06 | 1,40x | 2,77x | 5,47x | 10,64x | 20,02x | 35,14x |
| 10_Ondansetron | 42 | 2,29 | 1,63 | 0,07 | 1,41x | 2,79x | 5,50x | 10,72x | 20,08x | 35,09x |
| 13_Clozapine_N-oxide | 44 | 2,10 | 1,38 | 0,06 | 1,52x | 3,01x | 5,92x | 11,48x | 21,36x | 37,02x |
| 11_Cinchonine_01 | 45 | 2,33 | 1,58 | 0,06 | 1,47x | 2,92x | 5,76x | 11,22x | 20,96x | 37,21x |
| 11_Cinchonine_02 | 45 | 2,34 | 1,59 | 0,06 | 1,47x | 2,92x | 5,77x | 11,23x | 21,04x | 36,81x |
| 11_Cinchonine_03 | 45 | 2,31 | 1,57 | 0,06 | 1,47x | 2,92x | 5,78x | 11,23x | 21,04x | 36,58x |
| 12_Sulpiride_01 | 47 | 2,43 | 1,73 | 0,07 | 1,40x | 2,78x | 5,49x | 10,68x | 20,16x | 35,09x |
| 12_Sulpiride_02 | 47 | 2,28 | 1,62 | 0,07 | 1,41x | 2,79x | 5,50x | 10,69x | 20,07x | 34,77x |
| 14_Cortisone | 53 | 2,56 | 1,70 | 0,07 | 1,51x | 2,99x | 5,89x | 11,50x | 21,61x | 37,55x |
| 16_Amlodipine | 54 | 2,80 | 1,88 | 0,07 | 1,49x | 2,95x | 5,83x | 11,35x | 21,32x | 37,42x |
| 17_Doxazosin | 59 | 2,39 | 1,62 | 0,07 | 1,48x | 2,92x | 5,76x | 11,21x | 21,05x | 36,48x |
| 19_Sildenafil_01 | 64 | 2,91 | 1,77 | 0,07 | 1,64x | 3,25x | 6,40x | 12,47x | 23,38x | 40,62x |
| 19_Sildenafil_02 | 64 | 2,91 | 1,78 | 0,07 | 1,64x | 3,25x | 6,41x | 12,49x | 23,33x | 41,09x |
| 19_Sildenafil_03 | 64 | 2,88 | 1,75 | 0,07 | 1,64x | 3,25x | 6,42x | 12,49x | 23,40x | 40,66x |
| 19_Sildenafil_04 | 64 | 2,88 | 1,76 | 0,07 | 1,64x | 3,25x | 6,42x | 12,49x | 23,44x | 41,01x |
| 18_Verapamil | 72 | 3,26 | 1,96 | 0,08 | 1,66x | 3,30x | 6,52x | 12,69x | 23,92x | 42,23x |
| 20_Reserpine | 85 | 3,43 | 2,06 | 0,08 | 1,66x | 3,30x | 6,52x | 12,72x | 23,90x | 42,16x |
| 01_1mlt_carga_3_min | 432 | 18,63 | 17,03 | 0,62 | 1,09x | 2,20x | 4,41x | 8,71x | 16,54x | 30,07x |
| 02_1fd3_carga_3_min | 607 | 30,40 | 30,61 | 1,10 | 0,99x | 1,96x | 3,91x | 7,78x | 14,95x | 27,61x |
| 03_6pti_carga_4_min | 880 | 51,94 | 48,31 | 1,70 | 1,08x | 2,14x | 4,27x | 8,47x | 16,31x | 30,62x |
| 04_1ubq_carga_4_min | 1235 | 73,06 | 61,74 | 2,15 | 1,18x | 2,35x | 4,69x | 9,34x | 18,00x | 33,94x |
| 22_1pfh_pH7 | 1297 | 82,41 | 74,13 | 2,62 | 1,11x | 2,21x | 4,40x | 8,76x | 16,95x | 31,49x |
| 05_1lds_carga_6_min | 1595 | 100,66 | 80,34 | 2,82 | 1,25x | 2,51x | 4,98x | 9,90x | 19,03x | 35,68x |
| 06_1hrc_carga_3_min | 1666 | 96,70 | 83,41 | 2,96 | 1,16x | 2,30x | 4,59x | 9,15x | 17,53x | 32,71x |
| 06_1hrc_carga_5_min | 1668 | 111,91 | 90,18 | 3,19 | 1,24x | 2,47x | 4,92x | 9,77x | 18,76x | 35,04x |
| 01_1hrc_carga_6_min | 1671 | 130,49 | 106,57 | 3,68 | 1,22x | 2,44x | 4,87x | 9,69x | 18,71x | 35,46x |
| 08_1dpx_carga_5_min | 1957 | 113,31 | 87,93 | 3,08 | 1,29x | 2,57x | 5,12x | 10,20x | 19,60x | 36,85x |
| 08_1dpx_carga_6_min | 1958 | 123,58 | 91,81 | 3,21 | 1,35x | 2,67x | 5,33x | 10,59x | 20,43x | 38,48x |
| 08_1dpx_carga_8_min | 1960 | 147,53 | 103,93 | 3,60 | 1,42x | 2,84x | 5,64x | 11,25x | 21,70x | 40,97x |
| 07_1hfx_carga_6_min | 1970 | 138,29 | 114,35 | 3,96 | 1,21x | 2,41x | 4,80x | 9,56x | 18,44x | 34,96x |
| 09_1cfd_carga_7_min | 2293 | 148,26 | 90,84 | 3,19 | 1,63x | 3,25x | 6,48x | 12,87x | 24,78x | 46,52x |
| 10_1vxg_carga_4_min | 2461 | 159,08 | 136,46 | 4,73 | 1,17x | 2,31x | 4,60x | 9,19x | 17,71x | 33,60x |
| 02_2akq_01_carga_7_min | 2508 | 185,49 | 128,46 | 4,48 | 1,44x | 2,86x | 5,73x | 11,39x | 21,97x | 41,39x |
| 11_1gzx_carga_13_min | 4392 | 440,25 | 202,22 | 6,97 | 2,18x | 4,34x | 8,68x | 17,25x | 33,33x | 63,15x |
| 02_2akq_02_carga_11_min | 5010 | 393,40 | 157,58 | 5,45 | 2,50x | 5,02x | 10,04x | 19,90x | 38,29x | 72,21x |
| 03_3bsz_carga_14_min | 7293 | 761,26 | 283,07 | 9,72 | 2,69x | 5,41x | 10,84x | 21,58x | 41,52x | 78,32x |
| 21_1jst_pH7 | 9091 | 631,93 | 249,37 | 8,48 | 2,53x | 5,05x | 10,21x | 20,30x | 39,15x | 74,50x |
| 05_3v03_carga_14_min | 9223 | 877,47 | 301,21 | 10,89 | 2,91x | 5,82x | 11,60x | 22,96x | 43,55x | 80,58x |
| 06_1tei_carga_20_min | 14295 | 1624,02 | 414,70 | 14,32 | 3,92x | 7,84x | 15,69x | 31,28x | 60,02x | 113,39x |
| 07_4ayu_carga_22_min | 16385 | 1964,79 | 445,97 | 16,03 | 4,41x | 8,76x | 17,48x | 34,57x | 65,63x | 122,60x |
| 23_1bf5_pH7 | 19091 | 2288,00 | 257,22 | 8,95 | 8,90x | 17,73x | 35,37x | 70,23x | 134,70x | 255,65x |
| 08_4w6z_carga_23_min | 20642 | 2275,10 | 380,15 | 13,70 | 5,98x | 11,93x | 23,78x | 47,12x | 89,23x | 166,03x |
| 24_1gpb_pH7 | 26736 | 1983,10 | 403,63 | 14,06 | 4,91x | 9,76x | 19,59x | 38,81x | 74,39x | 141,09x |
| 09_1aqf_carga_31_min | 32170 | 4230,16 | 552,92 | 18,96 | 7,65x | 15,52x | 30,67x | 61,48x | 117,22x | 223,10x |
| 10_4avt_carga_31_min | 32774 | 5122,54 | 863,12 | 29,11 | 5,93x | 11,99x | 23,96x | 47,94x | 91,95x | 175,96x |

</details>

<details><summary>N2: tempo da versão antiga (s) e speedup da atual</summary>

| Arquivo | Átomos | Antiga 1 c (s) | Atual 1 c (s) | Atual 32 c (s) | Speedup 1 c | Speedup 2 c | Speedup 4 c | Speedup 8 c | Speedup 16 c | Speedup 32 c |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 01_N-ethylaniline_mulliken | 21 | 18,20 | 9,84 | 0,35 | 1,85x | 3,69x | 7,34x | 14,50x | 28,20x | 52,48x |
| 02_Acetaminophen | 21 | 17,69 | 9,67 | 0,34 | 1,83x | 3,63x | 7,23x | 14,29x | 27,37x | 51,39x |
| 05_Phenacetin | 27 | 23,49 | 12,91 | 0,46 | 1,82x | 3,62x | 7,21x | 14,28x | 27,40x | 51,21x |
| 04_Ephedrine | 28 | 20,96 | 10,04 | 0,36 | 2,09x | 4,15x | 8,26x | 16,34x | 31,08x | 57,54x |
| 03_Pregabalin | 29 | 24,26 | 12,23 | 0,44 | 1,98x | 3,94x | 7,85x | 15,55x | 29,73x | 55,33x |
| 15_Trichlormethiazide_01 | 29 | 21,65 | 12,31 | 0,44 | 1,76x | 3,50x | 6,98x | 13,79x | 26,42x | 48,95x |
| 15_Trichlormethiazide_02 | 29 | 22,37 | 12,74 | 0,46 | 1,76x | 3,49x | 6,96x | 13,79x | 26,44x | 49,14x |
| 06_Naproxen | 32 | 25,15 | 12,09 | 0,43 | 2,08x | 4,13x | 8,21x | 16,33x | 31,17x | 58,07x |
| 08_5-p-Methylphenyl-5-phenylhydantoin_01 | 35 | 29,21 | 15,25 | 0,54 | 1,92x | 3,81x | 7,58x | 15,02x | 28,75x | 53,65x |
| 08_5-p-Methylphenyl-5-phenylhydantoin_02 | 35 | 29,39 | 15,31 | 0,55 | 1,92x | 3,80x | 7,58x | 15,03x | 28,74x | 53,58x |
| 09_Trimethoprim | 40 | 26,62 | 12,23 | 0,45 | 2,18x | 4,32x | 8,60x | 16,99x | 32,27x | 59,44x |
| 07_Alprenolol | 42 | 33,77 | 16,76 | 0,60 | 2,02x | 4,01x | 7,98x | 15,82x | 30,20x | 56,39x |
| 10_Ondansetron | 42 | 33,93 | 16,94 | 0,61 | 2,00x | 3,98x | 7,93x | 15,70x | 29,98x | 55,85x |
| 13_Clozapine_N-oxide | 44 | 33,26 | 15,24 | 0,55 | 2,18x | 4,35x | 8,67x | 17,12x | 32,56x | 60,73x |
| 11_Cinchonine_01 | 45 | 36,16 | 17,21 | 0,61 | 2,10x | 4,17x | 8,34x | 16,48x | 31,39x | 58,84x |
| 11_Cinchonine_02 | 45 | 35,91 | 17,15 | 0,61 | 2,09x | 4,17x | 8,32x | 16,48x | 31,35x | 58,51x |
| 11_Cinchonine_03 | 45 | 35,43 | 16,83 | 0,60 | 2,11x | 4,19x | 8,36x | 16,56x | 31,49x | 58,82x |
| 12_Sulpiride_01 | 47 | 37,29 | 18,36 | 0,65 | 2,03x | 4,04x | 8,05x | 15,93x | 30,55x | 57,04x |
| 12_Sulpiride_02 | 47 | 33,85 | 16,54 | 0,60 | 2,05x | 4,06x | 8,09x | 16,02x | 30,65x | 56,60x |
| 14_Cortisone | 53 | 40,20 | 18,67 | 0,67 | 2,15x | 4,29x | 8,54x | 16,96x | 32,28x | 59,82x |
| 16_Amlodipine | 54 | 40,54 | 19,42 | 0,70 | 2,09x | 4,17x | 8,31x | 16,47x | 31,36x | 57,93x |
| 17_Doxazosin | 59 | 40,45 | 19,56 | 0,69 | 2,07x | 4,12x | 8,21x | 16,28x | 31,12x | 58,21x |
| 19_Sildenafil_01 | 64 | 47,59 | 20,85 | 0,75 | 2,28x | 4,53x | 9,04x | 17,90x | 33,94x | 63,56x |
| 19_Sildenafil_02 | 64 | 47,81 | 20,97 | 0,75 | 2,28x | 4,53x | 9,03x | 17,86x | 33,89x | 63,57x |
| 19_Sildenafil_03 | 64 | 47,29 | 20,66 | 0,74 | 2,29x | 4,54x | 9,06x | 17,96x | 34,06x | 63,85x |
| 19_Sildenafil_04 | 64 | 47,30 | 20,77 | 0,74 | 2,28x | 4,52x | 9,02x | 17,90x | 34,03x | 63,97x |
| 18_Verapamil | 72 | 53,33 | 23,01 | 0,82 | 2,32x | 4,61x | 9,17x | 18,22x | 34,43x | 64,84x |
| 20_Reserpine | 85 | 58,43 | 25,71 | 0,93 | 2,27x | 4,51x | 9,00x | 17,80x | 33,75x | 63,12x |
| 01_1mlt_carga_3_min | 432 | 352,43 | 149,34 | 5,06 | 2,36x | 4,70x | 9,31x | 18,62x | 36,59x | 69,71x |
| 02_1fd3_carga_3_min | 607 | 546,72 | 221,11 | 7,36 | 2,47x | 4,93x | 9,83x | 19,61x | 38,71x | 74,27x |
| 03_6pti_carga_4_min | 880 | 1071,35 | 390,87 | 12,99 | 2,74x | 5,47x | 10,89x | 21,63x | 42,91x | 82,49x |
| 04_1ubq_carga_4_min | 1235 | 1479,40 | 511,34 | 16,66 | 2,89x | 5,78x | 11,54x | 23,04x | 45,64x | 88,82x |
| 22_1pfh_pH7 | 1297 | 1543,66 | 502,04 | 16,49 | 3,07x | 6,13x | 12,26x | 24,43x | 48,26x | 93,62x |
| 05_1lds_carga_6_min | 1595 | 2025,79 | 512,57 | 16,75 | 3,95x | 7,92x | 15,83x | 31,50x | 62,13x | 120,97x |
| 06_1hrc_carga_3_min | 1666 | 1609,80 | 507,85 | 16,83 | 3,17x | 6,32x | 12,60x | 25,03x | 49,44x | 95,67x |
| 06_1hrc_carga_5_min | 1668 | 2117,21 | 573,42 | 18,75 | 3,69x | 7,39x | 14,76x | 29,33x | 58,09x | 112,93x |
| 01_1hrc_carga_6_min | 1671 | 2582,26 | 761,77 | 24,95 | 3,39x | 6,78x | 13,51x | 26,92x | 53,44x | 103,49x |
| 08_1dpx_carga_5_min | 1957 | 2266,44 | 595,60 | 19,51 | 3,81x | 7,56x | 15,13x | 30,17x | 59,73x | 116,19x |
| 08_1dpx_carga_6_min | 1958 | 2597,34 | 642,24 | 20,95 | 4,04x | 7,97x | 16,08x | 32,08x | 63,53x | 123,95x |
| 08_1dpx_carga_8_min | 1960 | 3274,66 | 692,06 | 22,48 | 4,73x | 9,47x | 18,92x | 37,76x | 74,65x | 145,70x |
| 07_1hfx_carga_6_min | 1970 | 2888,50 | 806,40 | 26,51 | 3,58x | 7,14x | 14,26x | 28,41x | 56,19x | 108,94x |
| 09_1cfd_carga_7_min | 2293 | 3284,14 | 745,00 | 24,29 | 4,41x | 8,82x | 17,58x | 34,99x | 69,43x | 135,21x |
| 10_1vxg_carga_4_min | 2461 | 2978,44 | 924,52 | 30,24 | 3,22x | 6,41x | 12,78x | 25,49x | 50,56x | 98,50x |
| 02_2akq_01_carga_7_min | 2508 | 3787,13 | 764,20 | 25,04 | 4,96x | 9,86x | 19,74x | 39,30x | 77,56x | 151,25x |
| 11_1gzx_carga_13_min | 4392 | 10000,98 | 1461,44 | 47,56 | 6,84x | 13,64x | 27,25x | 54,29x | 107,66x | 210,28x |
| 02_2akq_02_carga_11_min | 5010 | 8748,02 | 1034,95 | 33,66 | 8,45x | 16,88x | 33,76x | 67,27x | 132,69x | 259,92x |
| 03_3bsz_carga_14_min | 7293 | 16922,98 | 1712,07 | 55,84 | 9,88x | 19,68x | 39,34x | 78,24x | 154,73x | 303,09x |
| 21_1jst_pH7 | 9091 | 11219,77 | 1778,30 | 57,68 | 6,31x | 12,58x | 25,19x | 50,08x | 99,92x | 194,51x |
| 05_3v03_carga_14_min | 9223 | 19331,83 | 2018,87 | 65,70 | 9,58x | 19,07x | 38,09x | 75,97x | 150,34x | 294,26x |
| 06_1tei_carga_20_min | 14295 | 37880,93 | 2661,50 | 86,97 | 14,23x | 28,32x | 56,41x | 112,40x | 222,37x | 435,59x |
| 07_4ayu_carga_22_min | 16385 | 45102,37 | 2850,18 | 92,43 | 15,82x | 31,62x | 63,19x | 125,61x | 249,05x | 487,94x |
| 23_1bf5_pH7 | 19091 | 56442,27 | 2121,83 | 68,49 | 26,60x | 52,97x | 105,98x | 211,16x | 418,83x | 824,13x |
| 08_4w6z_carga_23_min | 20642 | 52301,82 | 2707,85 | 90,13 | 19,31x | 38,31x | 76,54x | 153,02x | 300,95x | 580,31x |
| 24_1gpb_pH7 | 26736 | 33522,93 | 2508,05 | 81,62 | 13,37x | 26,65x | 53,32x | 106,33x | 210,95x | 410,72x |
| 09_1aqf_carga_31_min | 32170 | 106625,16 | 4009,09 | 130,61 | 26,60x | 53,02x | 105,68x | 210,79x | 417,40x | 816,38x |
| 10_4avt_carga_31_min | 32774 | 115892,32 | 5127,38 | 168,77 | 22,60x | 44,83x | 89,64x | 177,63x | 351,85x | 686,70x |

</details>

## 4. CCS

As duas versões sorteiam trajetórias diferentes (o gerador de números aleatórios mudou), então a CCS nunca é idêntica. A diferença é comparada com o erro padrão combinado das duas; "sim" marca as que passam de 2 erros. Mesmo sem nenhuma mudança real, cerca de 5% das comparações passariam desse limite.

| Gás | Arquivos | Diferença média (atual − antiga) | Média em módulo | Maior diferença | Acima de 2 erros |
| --- | --- | --- | --- | --- | --- |
| He | 56 | +0,63% | 1,37% | +5,41% (09_Trimethoprim) | 0 de 56 |
| N2 | 56 | +0,37% | 1,60% | +6,04% (09_Trimethoprim) | 0 de 56 |

![Diferença de CCS entre as versões](figuras/v0_ccs.png)

<details><summary>CCS por arquivo (Å²)</summary>

| Gás | Arquivo | Átomos | Antiga | Atual | Diferença | Erro combinado | Acima de 2 erros |
| --- | --- | --- | --- | --- | --- | --- | --- |
| He | 01_N-ethylaniline_mulliken | 21 | 64,8 ± 1,5 | 66,6 ± 1,8 | +2,92% | 3,57% | não |
| He | 02_Acetaminophen | 21 | 69,6 ± 1,7 | 71,6 ± 1,8 | +2,87% | 3,64% | não |
| He | 05_Phenacetin | 27 | 82,0 ± 1,8 | 82,8 ± 1,6 | +0,99% | 2,90% | não |
| He | 04_Ephedrine | 28 | 75,4 ± 2,2 | 77,7 ± 1,9 | +3,15% | 3,92% | não |
| He | 03_Pregabalin | 29 | 75,8 ± 1,8 | 76,8 ± 1,8 | +1,30% | 3,42% | não |
| He | 15_Trichlormethiazide_01 | 29 | 93,6 ± 2,1 | 94,2 ± 2,7 | +0,68% | 3,67% | não |
| He | 15_Trichlormethiazide_02 | 29 | 92,7 ± 2,0 | 92,9 ± 2,2 | +0,17% | 3,19% | não |
| He | 06_Naproxen | 32 | 93,2 ± 2,1 | 96,3 ± 2,1 | +3,31% | 3,18% | não |
| He | 08_5-p-Methylphenyl-5-phenylhydantoin_01 | 35 | 100,1 ± 2,5 | 101,6 ± 2,4 | +1,49% | 3,41% | não |
| He | 08_5-p-Methylphenyl-5-phenylhydantoin_02 | 35 | 100,7 ± 2,6 | 102,5 ± 2,1 | +1,84% | 3,30% | não |
| He | 09_Trimethoprim | 40 | 106,4 ± 2,6 | 112,1 ± 2,4 | +5,41% | 3,31% | não |
| He | 07_Alprenolol | 42 | 99,6 ± 1,9 | 100,5 ± 2,2 | +0,82% | 2,95% | não |
| He | 10_Ondansetron | 42 | 105,1 ± 2,4 | 106,9 ± 2,0 | +1,71% | 2,99% | não |
| He | 13_Clozapine_N-oxide | 44 | 110,4 ± 2,8 | 111,6 ± 2,5 | +1,06% | 3,42% | não |
| He | 11_Cinchonine_01 | 45 | 108,1 ± 2,6 | 107,0 ± 2,6 | -0,94% | 3,35% | não |
| He | 11_Cinchonine_02 | 45 | 110,1 ± 2,6 | 109,0 ± 2,5 | -0,99% | 3,27% | não |
| He | 11_Cinchonine_03 | 45 | 108,0 ± 2,9 | 106,9 ± 2,8 | -1,03% | 3,71% | não |
| He | 12_Sulpiride_01 | 47 | 120,2 ± 2,8 | 121,6 ± 2,6 | +1,11% | 3,20% | não |
| He | 12_Sulpiride_02 | 47 | 125,7 ± 2,1 | 126,5 ± 2,9 | +0,64% | 2,89% | não |
| He | 14_Cortisone | 53 | 116,5 ± 2,0 | 119,3 ± 2,8 | +2,39% | 2,97% | não |
| He | 16_Amlodipine | 54 | 124,5 ± 2,9 | 124,8 ± 2,5 | +0,19% | 3,06% | não |
| He | 17_Doxazosin | 59 | 152,6 ± 4,2 | 151,6 ± 3,7 | -0,65% | 3,69% | não |
| He | 19_Sildenafil_01 | 64 | 143,9 ± 3,6 | 145,6 ± 3,2 | +1,14% | 3,32% | não |
| He | 19_Sildenafil_02 | 64 | 153,3 ± 3,6 | 150,6 ± 3,5 | -1,76% | 3,30% | não |
| He | 19_Sildenafil_03 | 64 | 153,4 ± 3,4 | 155,1 ± 2,2 | +1,12% | 2,67% | não |
| He | 19_Sildenafil_04 | 64 | 152,2 ± 3,5 | 155,4 ± 2,4 | +2,12% | 2,79% | não |
| He | 18_Verapamil | 72 | 151,8 ± 2,5 | 155,7 ± 3,3 | +2,57% | 2,73% | não |
| He | 20_Reserpine | 85 | 197,0 ± 4,1 | 199,9 ± 4,2 | +1,50% | 2,96% | não |
| He | 01_1mlt_carga_3_min | 432 | 612,4 ± 13,8 | 624,7 ± 13,2 | +2,01% | 3,12% | não |
| He | 02_1fd3_carga_3_min | 607 | 729,5 ± 12,8 | 734,6 ± 8,9 | +0,69% | 2,13% | não |
| He | 03_6pti_carga_4_min | 880 | 917,6 ± 16,7 | 915,0 ± 18,1 | -0,28% | 2,68% | não |
| He | 04_1ubq_carga_4_min | 1235 | 1031,1 ± 20,2 | 1029,6 ± 12,1 | -0,15% | 2,28% | não |
| He | 22_1pfh_pH7 | 1297 | 1153,9 ± 16,6 | 1141,0 ± 11,4 | -1,12% | 1,75% | não |
| He | 05_1lds_carga_6_min | 1595 | 1434,8 ± 31,0 | 1411,7 ± 25,0 | -1,61% | 2,78% | não |
| He | 06_1hrc_carga_3_min | 1666 | 1305,4 ± 25,0 | 1294,9 ± 15,5 | -0,81% | 2,25% | não |
| He | 06_1hrc_carga_5_min | 1668 | 1297,2 ± 25,5 | 1294,8 ± 15,4 | -0,18% | 2,30% | não |
| He | 01_1hrc_carga_6_min | 1671 | 1307,3 ± 18,1 | 1286,4 ± 13,2 | -1,60% | 1,72% | não |
| He | 08_1dpx_carga_5_min | 1957 | 1466,7 ± 29,1 | 1493,5 ± 26,5 | +1,83% | 2,68% | não |
| He | 08_1dpx_carga_6_min | 1958 | 1470,9 ± 27,4 | 1499,2 ± 27,3 | +1,92% | 2,63% | não |
| He | 08_1dpx_carga_8_min | 1960 | 1470,8 ± 26,8 | 1504,2 ± 30,4 | +2,27% | 2,76% | não |
| He | 07_1hfx_carga_6_min | 1970 | 1542,0 ± 24,2 | 1522,4 ± 17,5 | -1,27% | 1,94% | não |
| He | 09_1cfd_carga_7_min | 2293 | 2087,5 ± 39,6 | 2085,0 ± 35,9 | -0,12% | 2,56% | não |
| He | 10_1vxg_carga_4_min | 2461 | 1700,7 ± 28,9 | 1691,2 ± 10,6 | -0,56% | 1,81% | não |
| He | 02_2akq_01_carga_7_min | 2508 | 1773,7 ± 39,4 | 1760,6 ± 25,3 | -0,74% | 2,64% | não |
| He | 11_1gzx_carga_13_min | 4392 | 2811,5 ± 37,3 | 2829,1 ± 34,7 | +0,63% | 1,81% | não |
| He | 02_2akq_02_carga_11_min | 5010 | 3059,9 ± 62,0 | 2989,3 ± 70,8 | -2,31% | 3,08% | não |
| He | 03_3bsz_carga_14_min | 7293 | 3742,3 ± 54,8 | 3730,7 ± 36,4 | -0,31% | 1,76% | não |
| He | 21_1jst_pH7 | 9091 | 4520,1 ± 76,6 | 4484,9 ± 57,3 | -0,78% | 2,12% | não |
| He | 05_3v03_carga_14_min | 9223 | 4920,9 ± 70,2 | 4938,6 ± 84,0 | +0,36% | 2,23% | não |
| He | 06_1tei_carga_20_min | 14295 | 6182,1 ± 94,2 | 6240,9 ± 44,2 | +0,95% | 1,68% | não |
| He | 07_4ayu_carga_22_min | 16385 | 7410,4 ± 64,3 | 7437,0 ± 80,1 | +0,36% | 1,39% | não |
| He | 23_1bf5_pH7 | 19091 | 9763,0 ± 239,1 | 10200,2 ± 115,7 | +4,48% | 2,72% | não |
| He | 08_4w6z_carga_23_min | 20642 | 9471,7 ± 151,9 | 9334,5 ± 156,7 | -1,45% | 2,30% | não |
| He | 24_1gpb_pH7 | 26736 | 10030,6 ± 120,5 | 9978,6 ± 120,1 | -0,52% | 1,70% | não |
| He | 09_1aqf_carga_31_min | 32170 | 11605,0 ± 191,2 | 11548,3 ± 91,0 | -0,49% | 1,82% | não |
| He | 10_4avt_carga_31_min | 32774 | 11502,5 ± 82,8 | 11367,8 ± 93,9 | -1,17% | 1,09% | não |
| N2 | 01_N-ethylaniline_mulliken | 21 | 125,1 ± 2,7 | 125,8 ± 2,7 | +0,52% | 3,03% | não |
| N2 | 02_Acetaminophen | 21 | 132,4 ± 2,8 | 131,8 ± 2,2 | -0,45% | 2,70% | não |
| N2 | 05_Phenacetin | 27 | 141,1 ± 2,5 | 145,3 ± 2,6 | +2,95% | 2,53% | não |
| N2 | 04_Ephedrine | 28 | 143,2 ± 3,5 | 144,4 ± 2,9 | +0,88% | 3,18% | não |
| N2 | 03_Pregabalin | 29 | 136,1 ± 2,5 | 135,9 ± 2,9 | -0,16% | 2,77% | não |
| N2 | 15_Trichlormethiazide_01 | 29 | 170,1 ± 3,8 | 166,0 ± 5,1 | -2,41% | 3,76% | não |
| N2 | 15_Trichlormethiazide_02 | 29 | 167,8 ± 3,2 | 160,6 ± 4,1 | -4,25% | 3,09% | não |
| N2 | 06_Naproxen | 32 | 161,4 ± 2,5 | 162,8 ± 2,9 | +0,87% | 2,36% | não |
| N2 | 08_5-p-Methylphenyl-5-phenylhydantoin_01 | 35 | 163,8 ± 3,7 | 169,6 ± 3,5 | +3,58% | 3,14% | não |
| N2 | 08_5-p-Methylphenyl-5-phenylhydantoin_02 | 35 | 168,6 ± 3,0 | 174,9 ± 3,7 | +3,71% | 2,81% | não |
| N2 | 09_Trimethoprim | 40 | 179,9 ± 4,5 | 190,7 ± 5,3 | +6,04% | 3,87% | não |
| N2 | 07_Alprenolol | 42 | 161,1 ± 4,1 | 162,4 ± 3,2 | +0,82% | 3,21% | não |
| N2 | 10_Ondansetron | 42 | 177,1 ± 3,5 | 180,2 ± 2,8 | +1,76% | 2,56% | não |
| N2 | 13_Clozapine_N-oxide | 44 | 178,0 ± 3,2 | 180,2 ± 3,1 | +1,22% | 2,51% | não |
| N2 | 11_Cinchonine_01 | 45 | 177,0 ± 3,6 | 177,2 ± 3,0 | +0,13% | 2,68% | não |
| N2 | 11_Cinchonine_02 | 45 | 179,2 ± 3,9 | 182,4 ± 3,8 | +1,78% | 3,05% | não |
| N2 | 11_Cinchonine_03 | 45 | 177,3 ± 4,1 | 178,1 ± 3,9 | +0,46% | 3,20% | não |
| N2 | 12_Sulpiride_01 | 47 | 187,9 ± 4,3 | 192,0 ± 5,3 | +2,20% | 3,63% | não |
| N2 | 12_Sulpiride_02 | 47 | 198,6 ± 2,7 | 200,9 ± 5,3 | +1,15% | 3,01% | não |
| N2 | 14_Cortisone | 53 | 191,2 ± 4,2 | 192,8 ± 3,2 | +0,83% | 2,76% | não |
| N2 | 16_Amlodipine | 54 | 192,2 ± 4,7 | 199,4 ± 4,2 | +3,76% | 3,28% | não |
| N2 | 17_Doxazosin | 59 | 240,8 ± 6,5 | 240,7 ± 5,4 | -0,04% | 3,49% | não |
| N2 | 19_Sildenafil_01 | 64 | 210,7 ± 4,9 | 217,3 ± 4,8 | +3,12% | 3,26% | não |
| N2 | 19_Sildenafil_02 | 64 | 230,4 ± 4,4 | 228,0 ± 5,0 | -1,04% | 2,90% | não |
| N2 | 19_Sildenafil_03 | 64 | 233,7 ± 6,9 | 240,1 ± 3,7 | +2,73% | 3,36% | não |
| N2 | 19_Sildenafil_04 | 64 | 232,3 ± 6,0 | 240,3 ± 3,8 | +3,45% | 3,06% | não |
| N2 | 18_Verapamil | 72 | 229,6 ± 3,0 | 232,8 ± 4,1 | +1,39% | 2,23% | não |
| N2 | 20_Reserpine | 85 | 296,1 ± 4,2 | 298,4 ± 5,6 | +0,80% | 2,38% | não |
| N2 | 01_1mlt_carga_3_min | 432 | 843,9 ± 24,0 | 865,7 ± 20,6 | +2,59% | 3,75% | não |
| N2 | 02_1fd3_carga_3_min | 607 | 973,8 ± 26,7 | 983,4 ± 18,2 | +0,98% | 3,32% | não |
| N2 | 03_6pti_carga_4_min | 880 | 1179,1 ± 21,4 | 1157,1 ± 17,2 | -1,87% | 2,32% | não |
| N2 | 04_1ubq_carga_4_min | 1235 | 1349,9 ± 26,1 | 1322,0 ± 14,0 | -2,07% | 2,20% | não |
| N2 | 22_1pfh_pH7 | 1297 | 1530,7 ± 21,7 | 1513,9 ± 15,4 | -1,10% | 1,74% | não |
| N2 | 05_1lds_carga_6_min | 1595 | 1805,7 ± 42,3 | 1762,8 ± 30,3 | -2,38% | 2,88% | não |
| N2 | 06_1hrc_carga_3_min | 1666 | 1639,3 ± 35,5 | 1604,9 ± 26,2 | -2,10% | 2,69% | não |
| N2 | 06_1hrc_carga_5_min | 1668 | 1627,8 ± 34,6 | 1610,4 ± 25,2 | -1,07% | 2,63% | não |
| N2 | 01_1hrc_carga_6_min | 1671 | 1621,1 ± 20,7 | 1600,5 ± 22,1 | -1,27% | 1,87% | não |
| N2 | 08_1dpx_carga_5_min | 1957 | 1796,5 ± 32,2 | 1837,3 ± 27,3 | +2,27% | 2,35% | não |
| N2 | 08_1dpx_carga_6_min | 1958 | 1826,9 ± 31,6 | 1846,4 ± 37,5 | +1,07% | 2,68% | não |
| N2 | 08_1dpx_carga_8_min | 1960 | 1881,1 ± 32,5 | 1869,5 ± 41,2 | -0,62% | 2,79% | não |
| N2 | 07_1hfx_carga_6_min | 1970 | 1903,9 ± 31,4 | 1872,6 ± 30,2 | -1,64% | 2,29% | não |
| N2 | 09_1cfd_carga_7_min | 2293 | 2522,2 ± 52,5 | 2492,5 ± 34,1 | -1,18% | 2,48% | não |
| N2 | 10_1vxg_carga_4_min | 2461 | 2074,0 ± 29,4 | 2066,0 ± 20,1 | -0,38% | 1,72% | não |
| N2 | 02_2akq_01_carga_7_min | 2508 | 2136,6 ± 34,2 | 2122,1 ± 34,6 | -0,68% | 2,28% | não |
| N2 | 11_1gzx_carga_13_min | 4392 | 3482,1 ± 66,2 | 3401,8 ± 36,0 | -2,30% | 2,16% | não |
| N2 | 02_2akq_02_carga_11_min | 5010 | 3540,6 ± 66,6 | 3610,6 ± 56,3 | +1,98% | 2,46% | não |
| N2 | 03_3bsz_carga_14_min | 7293 | 4311,0 ± 53,4 | 4295,9 ± 33,8 | -0,35% | 1,47% | não |
| N2 | 21_1jst_pH7 | 9091 | 5312,7 ± 60,9 | 5205,6 ± 72,4 | -2,02% | 1,78% | não |
| N2 | 05_3v03_carga_14_min | 9223 | 5741,8 ± 116,7 | 5641,9 ± 66,8 | -1,74% | 2,34% | não |
| N2 | 06_1tei_carga_20_min | 14295 | 7014,9 ± 124,0 | 7039,6 ± 78,4 | +0,35% | 2,09% | não |
| N2 | 07_4ayu_carga_22_min | 16385 | 8420,4 ± 92,1 | 8436,2 ± 88,5 | +0,19% | 1,52% | não |
| N2 | 23_1bf5_pH7 | 19091 | 11635,3 ± 226,5 | 11830,8 ± 220,7 | +1,68% | 2,72% | não |
| N2 | 08_4w6z_carga_23_min | 20642 | 10702,0 ± 170,0 | 10672,3 ± 191,6 | -0,28% | 2,39% | não |
| N2 | 24_1gpb_pH7 | 26736 | 11070,0 ± 142,6 | 11033,3 ± 117,6 | -0,33% | 1,67% | não |
| N2 | 09_1aqf_carga_31_min | 32170 | 12805,5 ± 225,6 | 12660,8 ± 130,4 | -1,13% | 2,04% | não |
| N2 | 10_4avt_carga_31_min | 32774 | 12892,4 ± 115,2 | 12679,8 ± 117,8 | -1,65% | 1,28% | não |

</details>

### O que mudou no código e pode alterar a CCS

- **Trajetórias que não conservam energia** entravam na média; agora são repetidas com passo menor ou excluídas. Na versão antiga, a contagem de "perdidas" soma também as da busca do `b2max`.
- **Fósforo em He** tinha ε = σ = 0 na tabela antiga e agora usa os valores do Si. Só afeta arquivos com P (HPr fosforilada, CDK2–ciclina A, STAT1–DNA e glicogênio fosforilase).
- **Manganês** (`21_1jst`) não tem parâmetro LJ em nenhuma das duas.
- **N2 com constantes do He:** a versão antiga define a massa e a polarizabilidade do gás antes de ler qual é o gás, então o N2 usa os valores do He. O efeito medido antes na CCS foi pequeno (0,27% na ubiquitina), mas **a mobilidade em N2 sai cerca de 2,6 vezes maior que a correta** e não deve ser usada.
- **Corte de 12 Å:** só na versão atual e acima de 100 átomos; o efeito isolado está na seção 4.4 do [relatório principal](relatorio_benchmark.md).

Detalhes de cada correção: [relatorio_correcoes.md](../relatorio_correcoes.md).

### Mesma soma exata nas duas versões

Comparação sem a vantagem do corte: antiga com 1 core contra atual com soma exata e 32 cores, nas proteínas.

| Gás | Arquivos | Speedup do total | Média por arquivo (geom.) |
| --- | --- | --- | --- |
| He | 28 | 48,4x | 54,2x |
| N2 | 28 | 70,1x | 70,2x |

## 5. Limitações

- Não há comparação com valores experimentais: o relatório mostra se as versões concordam entre si, não qual delas acerta.
- `imp = 50` dá erro padrão de 1% a 3%; diferenças menores que isso não são detectáveis aqui.
- Tempos longos foram medidos uma única vez.

## 6. Arquivos

- `data/v0.csv` e `data/logs_v0/`: execuções e saídas da versão antiga
- `scripts/bench_fila.py`, `scripts/report_fila.py` e `tuning/build_v0.sh`: execução, relatório e build
