# Benchmark do HPCCS: desempenho e corretude em He e N2

## 1. Resumo

- **He, de 1 para 32 cores:** o tempo total cai de 98,3 para 3,4 min, um speedup de 28,7x (eficiência de 90%), em 56 arquivos.
- **N2, de 1 para 32 cores:** o tempo total cai de 662,5 para 21,7 min, um speedup de 30,6x (eficiência de 96%), em 56 arquivos.
- **Número de cores e CCS:** o número de cores não altera o resultado em nenhum dos casos comparados.
- **Corte de 12 Å em He:** muda a CCS em até 0,35% em relação à soma exata.
- **Corte de 12 Å em N2:** muda a CCS em até 0,95% em relação à soma exata.
- **Mesma molécula, arquivos diferentes:** 16 de 24 comparações passam de 2 erros padrão (seção 6.1).
- **Defeito encontrado:** com todas as cargas iguais a zero, o HPCCS pode não terminar: ocorreu em 1 de 4 casos testados (seção 6.2).

## 2. Configuração usada

```text
CPU: Intel(R) Xeon(R) Gold 6354 CPU @ 3.00GHz, 2 soquetes x 18 cores, SMT ligado (72 CPUs lógicas)
Governador de frequência: performance
Memória: 503 GiB
Sistema: Oracle Linux Server 9.9, kernel 6.12.0-209.119.7.3.el9uek.x86_64
Imagem: hpccs:latest (sha256:d6aabb283c22), Ubuntu 26.04
Compilador: GCC 16.0.1 20260322 (experimental), CMake 3.31.9
Commit do HPCCS: 3b86a9b (branch robustness)
```

**Build:** `cmake -S . -B build && cmake --build build` (Release, padrão do projeto), com `-O3 -ffast-math -march=native -mtune=native -mfma -fopenmp` e sem LTO.

Ele foi escolhido depois de medir quatro variantes com 32 cores (menor tempo em s; "–" = não medido):

| Build | He 03_3bsz_carga_14_min | He 04_1ubq_carga_4_min | He 20_Reserpine | N2 03_3bsz_carga_14_min | N2 04_1ubq_carga_4_min | N2 20_Reserpine |
|---|---|---|---|---|---|---|
| padrão (usado) | 9,67 | 2,11 | 0,65 | 55,90 | 16,66 | 8,37 |
| LTO | 9,60 | 2,11 | 0,65 | 55,91 | 16,69 | 8,30 |
| vetores de 512 bits | 11,64 | 2,43 | 0,67 | 59,61 | 17,27 | 9,51 |
| vetores de 512 bits + LTO | 11,45 | 2,39 | 0,67 | – | 17,29 | 9,48 |

O LTO empata com o padrão e os vetores de 512 bits são mais lentos nesta CPU.

**`config.in`** (campos separados por tabulação; gás 1 = He, 2 = N2):

```text
# até 100 átomos (soma exata)
1  10  20  50  1000  298.0  <gás>  0  0
# mais de 100 átomos (corte de 12 Å, octree)
1  10  20  50  1000  298.0  <gás>  0  12
```

| Campo | Valor |
|---|---|
| Conformações | 1 |
| Ciclos (itn) | 10 |
| Pontos de velocidade (inp) | 20 |
| Pontos de Monte Carlo (imp) | 50 (500 nas execuções de precisão) |
| Rotações (ipr, não usado pelo programa) | 1000 |
| Temperatura | 298 K |
| Modelo de N2 | 0 (MOBCAL) |
| Corte | 0 até 100 átomos; 12 Å acima disso |
| Trajetórias por cálculo | 10.000 (100.000 com imp = 500) |

`imp = 50` é o valor do `config/config.in` do repositório. O README cita 500 como padrão, o que tornaria a varredura cerca de 10 vezes mais longa.

**Medição:** uma execução por vez; `OMP_PLACES=cores` e `OMP_PROC_BIND=close`, ou seja, uma thread por core físico. Até 16 cores tudo fica em um soquete; 32 cores usam os dois. O tempo é o de parede do processo. Execuções com menos de 30 s foram feitas 3 vezes e vale a mediana; as demais, uma vez.

## 3. Desempenho

Soma dos tempos dos arquivos. "Ganho" é o aumento de velocidade ao dobrar os cores (ideal: 100%).

| Gás | Cores | Tempo total (min) | Speedup do total | Eficiência | Ganho ao dobrar | Speedup médio por arquivo (geom.) | Faixa do speedup |
|---|---|---|---|---|---|---|---|
| He | 1 | 98,3 | 1,00x | 100,0% | – | 1,00x | 1,00x a 1,00x |
| He | 2 | 49,2 | 2,00x | 100,0% | 100,1% | 1,99x | 1,97x a 2,03x |
| He | 4 | 24,6 | 3,99x | 99,9% | 99,7% | 3,94x | 3,87x a 4,04x |
| He | 8 | 12,4 | 7,95x | 99,3% | 98,9% | 7,75x | 7,45x a 8,08x |
| He | 16 | 6,5 | 15,22x | 95,1% | 91,6% | 14,69x | 13,84x a 15,49x |
| He | 32 | 3,4 | 28,72x | 89,7% | 88,6% | 26,46x | 22,95x a 29,65x |
| N2 | 1 | 662,5 | 1,00x | 100,0% | – | 1,00x | 1,00x a 1,00x |
| N2 | 2 | 332,7 | 1,99x | 99,6% | 99,1% | 1,99x | 1,97x a 2,00x |
| N2 | 4 | 166,5 | 3,98x | 99,5% | 99,8% | 3,97x | 3,94x a 4,01x |
| N2 | 8 | 83,6 | 7,92x | 99,0% | 99,1% | 7,89x | 7,81x a 7,98x |
| N2 | 16 | 42,3 | 15,68x | 98,0% | 97,9% | 15,33x | 14,83x a 15,84x |
| N2 | 32 | 21,7 | 30,56x | 95,5% | 94,9% | 29,19x | 27,31x a 30,98x |

![Speedup por número de cores](figuras/speedup.png)

![Eficiência paralela (%) por número de cores](figuras/eficiencia.png)

![Tempo por tamanho da molécula](figuras/tempo_por_tamanho.png)

Com 32 cores, o N2 custa entre 5,6 e 11,4 vezes o tempo do He para o mesmo arquivo (média geométrica: 7,8).

### Tempo por arquivo

<details><summary>He: tempo em s e speedup com 32 cores</summary>

| Arquivo | Átomos | 1 c | 2 c | 4 c | 8 c | 16 c | 32 c | Speedup 32 c |
|---|---|---|---|---|---|---|---|---|
| 01_N-ethylaniline_mulliken | 21 | 1,07 | 0,54 | 0,28 | 0,14 | 0,08 | 0,05 | 22,95x |
| 02_Acetaminophen | 21 | 1,03 | 0,52 | 0,27 | 0,14 | 0,07 | 0,04 | 23,04x |
| 05_Phenacetin | 27 | 1,25 | 0,63 | 0,32 | 0,17 | 0,09 | 0,05 | 24,27x |
| 04_Ephedrine | 28 | 1,06 | 0,54 | 0,27 | 0,14 | 0,08 | 0,05 | 23,05x |
| 03_Pregabalin | 29 | 1,32 | 0,67 | 0,34 | 0,18 | 0,09 | 0,05 | 24,39x |
| 15_Trichlormethiazide_01 | 29 | 1,14 | 0,57 | 0,29 | 0,15 | 0,08 | 0,05 | 23,52x |
| 15_Trichlormethiazide_02 | 29 | 1,18 | 0,60 | 0,30 | 0,16 | 0,08 | 0,05 | 23,81x |
| 06_Naproxen | 32 | 1,13 | 0,57 | 0,29 | 0,15 | 0,08 | 0,05 | 23,65x |
| 08_5-p-Methylphenyl-5-phenylhydantoin_01 | 35 | 1,51 | 0,76 | 0,39 | 0,20 | 0,11 | 0,06 | 24,99x |
| 08_5-p-Methylphenyl-5-phenylhydantoin_02 | 35 | 1,53 | 0,76 | 0,39 | 0,20 | 0,11 | 0,06 | 24,92x |
| 09_Trimethoprim | 40 | 1,18 | 0,60 | 0,30 | 0,16 | 0,09 | 0,05 | 23,17x |
| 07_Alprenolol | 42 | 1,62 | 0,82 | 0,41 | 0,21 | 0,11 | 0,06 | 25,11x |
| 10_Ondansetron | 42 | 1,63 | 0,82 | 0,42 | 0,21 | 0,11 | 0,07 | 24,93x |
| 13_Clozapine_N-oxide | 44 | 1,38 | 0,70 | 0,35 | 0,18 | 0,10 | 0,06 | 24,40x |
| 11_Cinchonine_01 | 45 | 1,58 | 0,80 | 0,40 | 0,21 | 0,11 | 0,06 | 25,26x |
| 11_Cinchonine_02 | 45 | 1,59 | 0,80 | 0,41 | 0,21 | 0,11 | 0,06 | 24,98x |
| 11_Cinchonine_03 | 45 | 1,57 | 0,79 | 0,40 | 0,21 | 0,11 | 0,06 | 24,94x |
| 12_Sulpiride_01 | 47 | 1,73 | 0,88 | 0,44 | 0,23 | 0,12 | 0,07 | 25,01x |
| 12_Sulpiride_02 | 47 | 1,62 | 0,82 | 0,41 | 0,21 | 0,11 | 0,07 | 24,69x |
| 14_Cortisone | 53 | 1,70 | 0,86 | 0,44 | 0,22 | 0,12 | 0,07 | 24,85x |
| 16_Amlodipine | 54 | 1,88 | 0,95 | 0,48 | 0,25 | 0,13 | 0,07 | 25,14x |
| 17_Doxazosin | 59 | 1,62 | 0,82 | 0,42 | 0,21 | 0,11 | 0,07 | 24,72x |
| 19_Sildenafil_01 | 64 | 1,77 | 0,90 | 0,45 | 0,23 | 0,12 | 0,07 | 24,79x |
| 19_Sildenafil_02 | 64 | 1,78 | 0,90 | 0,45 | 0,23 | 0,12 | 0,07 | 25,08x |
| 19_Sildenafil_03 | 64 | 1,75 | 0,89 | 0,45 | 0,23 | 0,12 | 0,07 | 24,79x |
| 19_Sildenafil_04 | 64 | 1,76 | 0,89 | 0,45 | 0,23 | 0,12 | 0,07 | 25,01x |
| 18_Verapamil | 72 | 1,96 | 0,99 | 0,50 | 0,26 | 0,14 | 0,08 | 25,38x |
| 20_Reserpine | 85 | 2,06 | 1,04 | 0,53 | 0,27 | 0,14 | 0,08 | 25,38x |
| 01_1mlt_carga_3_min | 432 | 17,03 | 8,48 | 4,22 | 2,14 | 1,13 | 0,62 | 27,49x |
| 02_1fd3_carga_3_min | 607 | 30,61 | 15,48 | 7,77 | 3,91 | 2,03 | 1,10 | 27,80x |
| 03_6pti_carga_4_min | 880 | 48,31 | 24,30 | 12,16 | 6,13 | 3,19 | 1,70 | 28,48x |
| 04_1ubq_carga_4_min | 1235 | 61,74 | 31,05 | 15,56 | 7,82 | 4,06 | 2,15 | 28,68x |
| 22_1pfh_pH7 | 1297 | 74,13 | 37,31 | 18,73 | 9,40 | 4,86 | 2,62 | 28,33x |
| 05_1lds_carga_6_min | 1595 | 80,34 | 40,18 | 20,20 | 10,16 | 5,29 | 2,82 | 28,47x |
| 06_1hrc_carga_3_min | 1666 | 83,41 | 41,97 | 21,05 | 10,57 | 5,52 | 2,96 | 28,21x |
| 06_1hrc_carga_5_min | 1668 | 90,18 | 45,37 | 22,75 | 11,45 | 5,97 | 3,19 | 28,23x |
| 01_1hrc_carga_6_min | 1671 | 106,57 | 53,57 | 26,79 | 13,46 | 6,97 | 3,68 | 28,96x |
| 08_1dpx_carga_5_min | 1957 | 87,93 | 44,13 | 22,12 | 11,11 | 5,78 | 3,08 | 28,60x |
| 08_1dpx_carga_6_min | 1958 | 91,81 | 46,20 | 23,17 | 11,66 | 6,05 | 3,21 | 28,59x |
| 08_1dpx_carga_8_min | 1960 | 103,93 | 52,02 | 26,16 | 13,12 | 6,80 | 3,60 | 28,86x |
| 07_1hfx_carga_6_min | 1970 | 114,35 | 57,49 | 28,81 | 14,46 | 7,50 | 3,96 | 28,90x |
| 09_1cfd_carga_7_min | 2293 | 90,84 | 45,65 | 22,90 | 11,52 | 5,98 | 3,19 | 28,51x |
| 10_1vxg_carga_4_min | 2461 | 136,46 | 68,99 | 34,55 | 17,31 | 8,98 | 4,73 | 28,82x |
| 02_2akq_01_carga_7_min | 2508 | 128,46 | 64,79 | 32,37 | 16,28 | 8,44 | 4,48 | 28,66x |
| 11_1gzx_carga_13_min | 4392 | 202,22 | 101,43 | 50,73 | 25,52 | 13,21 | 6,97 | 29,01x |
| 02_2akq_02_carga_11_min | 5010 | 157,58 | 78,29 | 39,18 | 19,77 | 10,28 | 5,45 | 28,92x |
| 03_3bsz_carga_14_min | 7293 | 283,07 | 140,75 | 70,20 | 35,27 | 18,34 | 9,72 | 29,12x |
| 21_1jst_pH7 | 9091 | 249,37 | 125,05 | 61,87 | 31,12 | 16,14 | 8,48 | 29,40x |
| 05_3v03_carga_14_min | 9223 | 301,21 | 150,86 | 75,64 | 38,22 | 20,15 | 10,89 | 27,66x |
| 06_1tei_carga_20_min | 14295 | 414,70 | 207,06 | 103,48 | 51,92 | 27,06 | 14,32 | 28,96x |
| 07_4ayu_carga_22_min | 16385 | 445,97 | 224,24 | 112,43 | 56,84 | 29,94 | 16,03 | 27,83x |
| 23_1bf5_pH7 | 19091 | 257,22 | 129,02 | 64,69 | 32,58 | 16,99 | 8,95 | 28,74x |
| 08_4w6z_carga_23_min | 20642 | 380,15 | 190,76 | 95,69 | 48,29 | 25,50 | 13,70 | 27,74x |
| 24_1gpb_pH7 | 26736 | 403,63 | 203,28 | 101,23 | 51,10 | 26,66 | 14,06 | 28,72x |
| 09_1aqf_carga_31_min | 32170 | 552,92 | 272,49 | 137,93 | 68,81 | 36,09 | 18,96 | 29,16x |
| 10_4avt_carga_31_min | 32774 | 863,12 | 427,38 | 213,78 | 106,85 | 55,71 | 29,11 | 29,65x |

</details>

<details><summary>N2: tempo em s e speedup com 32 cores</summary>

| Arquivo | Átomos | 1 c | 2 c | 4 c | 8 c | 16 c | 32 c | Speedup 32 c |
|---|---|---|---|---|---|---|---|---|
| 01_N-ethylaniline_mulliken | 21 | 9,84 | 4,93 | 2,48 | 1,25 | 0,65 | 0,35 | 28,37x |
| 02_Acetaminophen | 21 | 9,67 | 4,87 | 2,45 | 1,24 | 0,65 | 0,34 | 28,10x |
| 05_Phenacetin | 27 | 12,91 | 6,49 | 3,26 | 1,64 | 0,86 | 0,46 | 28,14x |
| 04_Ephedrine | 28 | 10,04 | 5,05 | 2,54 | 1,28 | 0,67 | 0,36 | 27,56x |
| 03_Pregabalin | 29 | 12,23 | 6,16 | 3,09 | 1,56 | 0,82 | 0,44 | 27,89x |
| 15_Trichlormethiazide_01 | 29 | 12,31 | 6,19 | 3,10 | 1,57 | 0,82 | 0,44 | 27,83x |
| 15_Trichlormethiazide_02 | 29 | 12,74 | 6,41 | 3,21 | 1,62 | 0,85 | 0,46 | 28,00x |
| 06_Naproxen | 32 | 12,09 | 6,08 | 3,06 | 1,54 | 0,81 | 0,43 | 27,90x |
| 08_5-p-Methylphenyl-5-phenylhydantoin_01 | 35 | 15,25 | 7,66 | 3,85 | 1,94 | 1,02 | 0,54 | 28,01x |
| 08_5-p-Methylphenyl-5-phenylhydantoin_02 | 35 | 15,31 | 7,72 | 3,88 | 1,95 | 1,02 | 0,55 | 27,93x |
| 09_Trimethoprim | 40 | 12,23 | 6,16 | 3,10 | 1,57 | 0,82 | 0,45 | 27,31x |
| 07_Alprenolol | 42 | 16,76 | 8,43 | 4,23 | 2,13 | 1,12 | 0,60 | 27,98x |
| 10_Ondansetron | 42 | 16,94 | 8,52 | 4,28 | 2,16 | 1,13 | 0,61 | 27,88x |
| 13_Clozapine_N-oxide | 44 | 15,24 | 7,65 | 3,84 | 1,94 | 1,02 | 0,55 | 27,82x |
| 11_Cinchonine_01 | 45 | 17,21 | 8,67 | 4,34 | 2,19 | 1,15 | 0,61 | 28,01x |
| 11_Cinchonine_02 | 45 | 17,15 | 8,61 | 4,31 | 2,18 | 1,15 | 0,61 | 27,94x |
| 11_Cinchonine_03 | 45 | 16,83 | 8,46 | 4,24 | 2,14 | 1,12 | 0,60 | 27,94x |
| 12_Sulpiride_01 | 47 | 18,36 | 9,22 | 4,63 | 2,34 | 1,22 | 0,65 | 28,09x |
| 12_Sulpiride_02 | 47 | 16,54 | 8,33 | 4,19 | 2,11 | 1,10 | 0,60 | 27,66x |
| 14_Cortisone | 53 | 18,67 | 9,37 | 4,71 | 2,37 | 1,25 | 0,67 | 27,78x |
| 16_Amlodipine | 54 | 19,42 | 9,71 | 4,88 | 2,46 | 1,29 | 0,70 | 27,75x |
| 17_Doxazosin | 59 | 19,56 | 9,83 | 4,93 | 2,48 | 1,30 | 0,69 | 28,15x |
| 19_Sildenafil_01 | 64 | 20,85 | 10,51 | 5,27 | 2,66 | 1,40 | 0,75 | 27,84x |
| 19_Sildenafil_02 | 64 | 20,97 | 10,55 | 5,30 | 2,68 | 1,41 | 0,75 | 27,88x |
| 19_Sildenafil_03 | 64 | 20,66 | 10,41 | 5,22 | 2,63 | 1,39 | 0,74 | 27,90x |
| 19_Sildenafil_04 | 64 | 20,77 | 10,45 | 5,24 | 2,64 | 1,39 | 0,74 | 28,09x |
| 18_Verapamil | 72 | 23,01 | 11,57 | 5,81 | 2,93 | 1,55 | 0,82 | 27,98x |
| 20_Reserpine | 85 | 25,71 | 12,95 | 6,49 | 3,28 | 1,73 | 0,93 | 27,77x |
| 01_1mlt_carga_3_min | 432 | 149,34 | 75,00 | 37,87 | 18,93 | 9,63 | 5,06 | 29,54x |
| 02_1fd3_carga_3_min | 607 | 221,11 | 110,86 | 55,62 | 27,88 | 14,12 | 7,36 | 30,04x |
| 03_6pti_carga_4_min | 880 | 390,87 | 196,02 | 98,41 | 49,53 | 24,97 | 12,99 | 30,10x |
| 04_1ubq_carga_4_min | 1235 | 511,34 | 256,13 | 128,15 | 64,20 | 32,42 | 16,66 | 30,70x |
| 22_1pfh_pH7 | 1297 | 502,04 | 251,83 | 125,93 | 63,20 | 31,99 | 16,49 | 30,45x |
| 05_1lds_carga_6_min | 1595 | 512,57 | 255,73 | 127,97 | 64,32 | 32,60 | 16,75 | 30,61x |
| 06_1hrc_carga_3_min | 1666 | 507,85 | 254,82 | 127,76 | 64,31 | 32,56 | 16,83 | 30,18x |
| 06_1hrc_carga_5_min | 1668 | 573,42 | 286,52 | 143,47 | 72,18 | 36,45 | 18,75 | 30,58x |
| 01_1hrc_carga_6_min | 1671 | 761,77 | 381,09 | 191,18 | 95,94 | 48,32 | 24,95 | 30,53x |
| 08_1dpx_carga_5_min | 1957 | 595,60 | 299,61 | 149,83 | 75,12 | 37,95 | 19,51 | 30,53x |
| 08_1dpx_carga_6_min | 1958 | 642,24 | 326,00 | 161,48 | 80,95 | 40,88 | 20,95 | 30,65x |
| 08_1dpx_carga_8_min | 1960 | 692,06 | 345,71 | 173,05 | 86,73 | 43,87 | 22,48 | 30,79x |
| 07_1hfx_carga_6_min | 1970 | 806,40 | 404,74 | 202,58 | 101,68 | 51,41 | 26,51 | 30,41x |
| 09_1cfd_carga_7_min | 2293 | 745,00 | 372,51 | 186,80 | 93,85 | 47,30 | 24,29 | 30,67x |
| 10_1vxg_carga_4_min | 2461 | 924,52 | 464,82 | 232,97 | 116,85 | 58,91 | 30,24 | 30,57x |
| 02_2akq_01_carga_7_min | 2508 | 764,20 | 384,07 | 191,81 | 96,37 | 48,83 | 25,04 | 30,52x |
| 11_1gzx_carga_13_min | 4392 | 1461,44 | 733,17 | 366,94 | 184,23 | 92,89 | 47,56 | 30,73x |
| 02_2akq_02_carga_11_min | 5010 | 1034,95 | 518,39 | 259,12 | 130,04 | 65,93 | 33,66 | 30,75x |
| 03_3bsz_carga_14_min | 7293 | 1712,07 | 859,89 | 430,22 | 216,28 | 109,37 | 55,84 | 30,66x |
| 21_1jst_pH7 | 9091 | 1778,30 | 891,60 | 445,38 | 224,03 | 112,29 | 57,68 | 30,83x |
| 05_3v03_carga_14_min | 9223 | 2018,87 | 1013,76 | 507,59 | 254,48 | 128,59 | 65,70 | 30,73x |
| 06_1tei_carga_20_min | 14295 | 2661,50 | 1337,70 | 671,51 | 337,03 | 170,35 | 86,97 | 30,60x |
| 07_4ayu_carga_22_min | 16385 | 2850,18 | 1426,19 | 713,76 | 359,06 | 181,10 | 92,43 | 30,83x |
| 23_1bf5_pH7 | 19091 | 2121,83 | 1065,45 | 532,60 | 267,30 | 134,76 | 68,49 | 30,98x |
| 08_4w6z_carga_23_min | 20642 | 2707,85 | 1365,27 | 683,35 | 341,81 | 173,79 | 90,13 | 30,04x |
| 24_1gpb_pH7 | 26736 | 2508,05 | 1257,89 | 628,70 | 315,28 | 158,91 | 81,62 | 30,73x |
| 09_1aqf_carga_31_min | 32170 | 4009,09 | 2011,08 | 1008,95 | 505,83 | 255,45 | 130,61 | 30,70x |
| 10_4avt_carga_31_min | 32774 | 5127,38 | 2585,13 | 1292,82 | 652,43 | 329,38 | 168,77 | 30,38x |

</details>

## 4. Corretude

Não há comparação com valores experimentais: não encontrei uma tabela publicada com acesso aberto. As verificações abaixo mostram que o cálculo é consistente, não que a CCS concorda com o experimento.

### 4.1 Mesmo resultado com qualquer número de cores

112 pares de gás e arquivo comparados entre números de cores: **todos com CCS idêntica** nos 7 algarismos impressos.

![CCS com 1 e com 32 cores](figuras/ccs_1_vs_32.png)

### 4.2 Trajetórias

| Verificação | He: trajetórias | He: fração | N2: trajetórias | N2: fração |
|---|---|---|---|---|
| Excluídas (energia não conservada) | 5258 | 0,04317% | 8270 | 0,07657% |
| Repetidas com passo menor | 5465 | 0,04487% | 8466 | 0,07839% |
| No limite de passos (ângulo = π/2) | 23 | 0,00019% | 447 | 0,00414% |
| Não iniciadas (potencial desprezível) | 4186 | 0,03437% | 0 | 0,00000% |

Total: He, 12,2 milhões de trajetórias em 912 execuções; N2, 10,8 milhões de trajetórias em 774 execuções.

Nenhuma execução falhou.

### 4.3 CCS e tamanho

![CCS por tamanho](figuras/ccs_por_tamanho.png)

Para corpos compactos, a CCS deve crescer aproximadamente com N^(2/3). Ajuste obtido: He, expoente 0,697 (R² = 0,9979); N2, expoente 0,630 (R² = 0,9964).

A CCS em N2 é maior que em He em 56 de 56 arquivos, com razão de 1,89 a 1,10. A diferença relativa é maior nas moléculas pequenas, como esperado: o N2 é maior e mais polarizável.

### 4.4 Corte de 12 Å contra a soma exata

![Corte contra soma exata](figuras/corte_vs_exato.png)

- **He:** maior diferença 0,350% (STAT1–DNA); 28 de 28 dentro do erro padrão. O corte foi mais rápido em 12 de 28 arquivos, com ganho máximo de 5,3x.
- **N2:** maior diferença 0,952% (β-lactoglobulina A (monômero)); 28 de 28 dentro do erro padrão. O corte foi mais rápido em 28 de 28 arquivos, com ganho máximo de 11,8x.

<details><summary>Tabela: corte e soma exata, 32 cores</summary>

| Gás | Arquivo | Átomos | Diferença na CCS (%) | Erro padrão (%) | Tempo com corte (s) | Tempo exato (s) |
|---|---|---|---|---|---|---|
| He | 01_1mlt_carga_3_min | 432 | 0,084 | 2,12 | 0,62 | 0,36 |
| He | 02_1fd3_carga_3_min | 607 | 0,030 | 1,21 | 1,10 | 0,57 |
| He | 03_6pti_carga_4_min | 880 | -0,039 | 1,97 | 1,70 | 0,95 |
| He | 04_1ubq_carga_4_min | 1235 | -0,012 | 1,17 | 2,15 | 1,32 |
| He | 22_1pfh_pH7 | 1297 | -0,306 | 1,00 | 2,62 | 1,51 |
| He | 05_1lds_carga_6_min | 1595 | -0,126 | 1,77 | 2,82 | 1,85 |
| He | 06_1hrc_carga_3_min | 1666 | 0,001 | 1,20 | 2,96 | 1,76 |
| He | 06_1hrc_carga_5_min | 1668 | 0,056 | 1,19 | 3,19 | 2,04 |
| He | 01_1hrc_carga_6_min | 1671 | -0,000 | 1,03 | 3,68 | 2,35 |
| He | 08_1dpx_carga_5_min | 1957 | -0,026 | 1,77 | 3,08 | 2,04 |
| He | 08_1dpx_carga_6_min | 1958 | 0,032 | 1,82 | 3,21 | 2,22 |
| He | 08_1dpx_carga_8_min | 1960 | 0,002 | 2,02 | 3,60 | 2,63 |
| He | 07_1hfx_carga_6_min | 1970 | -0,031 | 1,15 | 3,96 | 2,46 |
| He | 09_1cfd_carga_7_min | 2293 | -0,032 | 1,72 | 3,19 | 2,62 |
| He | 10_1vxg_carga_4_min | 2461 | 0,132 | 0,63 | 4,73 | 2,86 |
| He | 02_2akq_01_carga_7_min | 2508 | 0,013 | 1,43 | 4,48 | 3,34 |
| He | 11_1gzx_carga_13_min | 4392 | 0,166 | 1,23 | 6,97 | 7,65 |
| He | 02_2akq_02_carga_11_min | 5010 | 0,265 | 2,37 | 5,45 | 7,01 |
| He | 03_3bsz_carga_14_min | 7293 | 0,032 | 0,98 | 9,72 | 13,46 |
| He | 21_1jst_pH7 | 9091 | 0,080 | 1,28 | 8,48 | 10,92 |
| He | 05_3v03_carga_14_min | 9223 | 0,322 | 1,70 | 10,89 | 14,95 |
| He | 06_1tei_carga_20_min | 14295 | -0,075 | 0,71 | 14,32 | 28,48 |
| He | 07_4ayu_carga_22_min | 16385 | 0,006 | 1,08 | 16,03 | 37,93 |
| He | 23_1bf5_pH7 | 19091 | -0,350 | 1,13 | 8,95 | 35,47 |
| He | 08_4w6z_carga_23_min | 20642 | -0,266 | 1,68 | 13,70 | 40,75 |
| He | 24_1gpb_pH7 | 26736 | 0,059 | 1,20 | 14,06 | 42,87 |
| He | 09_1aqf_carga_31_min | 32170 | 0,057 | 0,79 | 18,96 | 100,41 |
| He | 10_4avt_carga_31_min | 32774 | 0,018 | 0,83 | 29,11 | 131,12 |
| N2 | 01_1mlt_carga_3_min | 432 | -0,298 | 2,38 | 5,06 | 5,19 |
| N2 | 02_1fd3_carga_3_min | 607 | -0,048 | 1,85 | 7,36 | 7,94 |
| N2 | 03_6pti_carga_4_min | 880 | -0,502 | 1,49 | 12,99 | 15,35 |
| N2 | 04_1ubq_carga_4_min | 1235 | 0,103 | 1,06 | 16,66 | 21,30 |
| N2 | 22_1pfh_pH7 | 1297 | -0,338 | 1,02 | 16,49 | 21,93 |
| N2 | 05_1lds_carga_6_min | 1595 | 0,626 | 1,72 | 16,75 | 29,18 |
| N2 | 06_1hrc_carga_3_min | 1666 | -0,514 | 1,63 | 16,83 | 22,88 |
| N2 | 06_1hrc_carga_5_min | 1668 | 0,323 | 1,57 | 18,75 | 30,10 |
| N2 | 01_1hrc_carga_6_min | 1671 | 0,598 | 1,38 | 24,95 | 36,96 |
| N2 | 08_1dpx_carga_5_min | 1957 | 0,906 | 1,49 | 19,51 | 32,58 |
| N2 | 08_1dpx_carga_6_min | 1958 | -0,203 | 2,03 | 20,95 | 37,46 |
| N2 | 08_1dpx_carga_8_min | 1960 | -0,876 | 2,21 | 22,48 | 47,47 |
| N2 | 07_1hfx_carga_6_min | 1970 | -0,298 | 1,62 | 26,51 | 41,38 |
| N2 | 09_1cfd_carga_7_min | 2293 | -0,439 | 1,37 | 24,29 | 46,71 |
| N2 | 10_1vxg_carga_4_min | 2461 | -0,051 | 0,97 | 30,24 | 41,77 |
| N2 | 02_2akq_01_carga_7_min | 2508 | -0,952 | 1,63 | 25,04 | 53,98 |
| N2 | 11_1gzx_carga_13_min | 4392 | 0,161 | 1,06 | 47,56 | 139,80 |
| N2 | 02_2akq_02_carga_11_min | 5010 | 0,001 | 1,56 | 33,66 | 125,02 |
| N2 | 03_3bsz_carga_14_min | 7293 | 0,627 | 0,79 | 55,84 | 241,29 |
| N2 | 21_1jst_pH7 | 9091 | 0,473 | 1,39 | 57,68 | 156,68 |
| N2 | 05_3v03_carga_14_min | 9223 | -0,731 | 1,18 | 65,70 | 270,28 |
| N2 | 06_1tei_carga_20_min | 14295 | -0,945 | 1,11 | 86,97 | 556,47 |
| N2 | 07_4ayu_carga_22_min | 16385 | 0,363 | 1,05 | 92,43 | 653,00 |
| N2 | 23_1bf5_pH7 | 19091 | 0,174 | 1,87 | 68,49 | 741,63 |
| N2 | 08_4w6z_carga_23_min | 20642 | 0,601 | 1,80 | 90,13 | 750,40 |
| N2 | 24_1gpb_pH7 | 26736 | 0,094 | 1,07 | 81,62 | 440,86 |
| N2 | 09_1aqf_carga_31_min | 32170 | 0,263 | 1,03 | 130,61 | 1536,52 |
| N2 | 10_4avt_carga_31_min | 32774 | 0,190 | 0,93 | 168,77 | 1718,63 |

</details>

## 5. CCS por molécula

CCS em Å² com imp = 50; ± é o erro padrão da média dos 10 ciclos.

| Molécula | Arquivo | Átomos | Carga | CCS He | CCS N2 |
|---|---|---|---|---|---|
| 5-(p-metilfenil)-5-fenil-hidantoína | 08_5-p-Methylphenyl-5-phenylhydantoin_01 | 35 | 1,00 | 101,6 ± 2,4 | 169,6 ± 3,5 |
| 5-(p-metilfenil)-5-fenil-hidantoína | 08_5-p-Methylphenyl-5-phenylhydantoin_02 | 35 | 1,00 | 102,5 ± 2,1 | 174,9 ± 3,7 |
| Acetaminofeno | 02_Acetaminophen | 21 | 1,00 | 71,6 ± 1,8 | 131,8 ± 2,2 |
| Albumina sérica bovina | 05_3v03_carga_14_min | 9223 | 14,00 | 4938,6 ± 84,0 | 5641,9 ± 66,8 |
| Alprenolol | 07_Alprenolol | 42 | 1,00 | 100,5 ± 2,2 | 162,4 ± 3,2 |
| Anlodipino | 16_Amlodipine | 54 | 1,00 | 124,8 ± 2,5 | 199,4 ± 4,2 |
| BPTI | 03_6pti_carga_4_min | 880 | 4,00 | 915,0 ± 18,1 | 1157,1 ± 17,2 |
| CDK2–ciclina A | 21_1jst_pH7 | 9091 | -1,00 | 4484,9 ± 57,3 | 5205,6 ± 72,4 |
| Calmodulina | 09_1cfd_carga_7_min | 2293 | 7,00 | 2085,0 ± 35,9 | 2492,5 ± 34,1 |
| Cinchonina | 11_Cinchonine_01 | 45 | 1,00 | 107,0 ± 2,6 | 177,2 ± 3,0 |
| Cinchonina | 11_Cinchonine_02 | 45 | 1,00 | 109,0 ± 2,5 | 182,4 ± 3,8 |
| Cinchonina | 11_Cinchonine_03 | 45 | 1,00 | 106,9 ± 2,8 | 178,1 ± 3,9 |
| Citocromo c | 01_1hrc_carga_6_min | 1671 | 5,66 | 1286,4 ± 13,2 | 1600,5 ± 22,1 |
| Citocromo c | 06_1hrc_carga_3_min | 1666 | 3,00 | 1294,9 ± 15,5 | 1604,9 ± 26,2 |
| Citocromo c | 06_1hrc_carga_5_min | 1668 | 5,00 | 1294,8 ± 15,4 | 1610,4 ± 25,2 |
| Concanavalina A (tetrâmero) | 06_1tei_carga_20_min | 14295 | 20,00 | 6240,9 ± 44,2 | 7039,6 ± 78,4 |
| Cortisona | 14_Cortisone | 53 | 1,13 | 119,3 ± 2,8 | 192,8 ± 3,2 |
| Doxazosina | 17_Doxazosin | 59 | 1,00 | 151,6 ± 3,7 | 240,7 ± 5,4 |
| Efedrina | 04_Ephedrine | 28 | 1,00 | 77,7 ± 1,9 | 144,4 ± 2,9 |
| Fenacetina | 05_Phenacetin | 27 | 1,00 | 82,8 ± 1,6 | 145,3 ± 2,6 |
| Glicogênio fosforilase b (dímero) | 24_1gpb_pH7 | 26736 | -4,00 | 9978,6 ± 120,1 | 11033,3 ± 117,6 |
| HPr fosforilada | 22_1pfh_pH7 | 1297 | -4,00 | 1141,0 ± 11,4 | 1513,9 ± 15,4 |
| Hemoglobina (dímero αβ) | 11_1gzx_carga_13_min | 4392 | 13,00 | 2829,1 ± 34,7 | 3401,8 ± 36,0 |
| Lisozima | 08_1dpx_carga_5_min | 1957 | 5,00 | 1493,5 ± 26,5 | 1837,3 ± 27,3 |
| Lisozima | 08_1dpx_carga_6_min | 1958 | 6,00 | 1499,2 ± 27,3 | 1846,4 ± 37,5 |
| Lisozima | 08_1dpx_carga_8_min | 1960 | 8,00 | 1504,2 ± 30,4 | 1869,5 ± 41,2 |
| Melitina | 01_1mlt_carga_3_min | 432 | 3,00 | 624,7 ± 13,2 | 865,7 ± 20,6 |
| Mioglobina | 10_1vxg_carga_4_min | 2461 | 4,00 | 1691,2 ± 10,6 | 2066,0 ± 20,1 |
| N-etilanilina | 01_N-ethylaniline_mulliken | 21 | 1,00 | 66,6 ± 1,8 | 125,8 ± 2,7 |
| N-óxido de clozapina | 13_Clozapine_N-oxide | 44 | 1,00 | 111,6 ± 2,5 | 180,2 ± 3,1 |
| Naproxeno | 06_Naproxen | 32 | 1,00 | 96,3 ± 2,1 | 162,8 ± 2,9 |
| Ondansetrona | 10_Ondansetron | 42 | 1,00 | 106,9 ± 2,0 | 180,2 ± 2,8 |
| Piruvato quinase (tetrâmero) | 09_1aqf_carga_31_min | 32170 | 31,00 | 11548,3 ± 91,0 | 12660,8 ± 130,4 |
| Pregabalina | 03_Pregabalin | 29 | 1,00 | 76,8 ± 1,8 | 135,9 ± 2,9 |
| Reserpina | 20_Reserpine | 85 | 1,00 | 199,9 ± 4,2 | 298,4 ± 5,6 |
| SAP (decâmero) | 10_4avt_carga_31_min | 32774 | 31,00 | 11367,8 ± 93,9 | 12679,8 ± 117,8 |
| SAP (pentâmero) | 07_4ayu_carga_22_min | 16385 | 22,00 | 7437,0 ± 80,1 | 8436,2 ± 88,5 |
| STAT1–DNA | 23_1bf5_pH7 | 19091 | -31,00 | 10200,2 ± 115,7 | 11830,8 ± 220,7 |
| Sildenafil | 19_Sildenafil_01 | 64 | 1,00 | 145,6 ± 3,2 | 217,3 ± 4,8 |
| Sildenafil | 19_Sildenafil_02 | 64 | 1,00 | 150,6 ± 3,5 | 228,0 ± 5,0 |
| Sildenafil | 19_Sildenafil_03 | 64 | 1,00 | 155,1 ± 2,2 | 240,1 ± 3,7 |
| Sildenafil | 19_Sildenafil_04 | 64 | 1,00 | 155,4 ± 2,4 | 240,3 ± 3,8 |
| Sulpirida | 12_Sulpiride_01 | 47 | 1,00 | 121,6 ± 2,6 | 192,0 ± 5,3 |
| Sulpirida | 12_Sulpiride_02 | 47 | 1,00 | 126,5 ± 2,9 | 200,9 ± 5,3 |
| Transtirretina (tetrâmero) | 03_3bsz_carga_14_min | 7293 | 14,00 | 3730,7 ± 36,4 | 4295,9 ± 33,8 |
| Triclormetiazida | 15_Trichlormethiazide_01 | 29 | 1,00 | 94,2 ± 2,7 | 166,0 ± 5,1 |
| Triclormetiazida | 15_Trichlormethiazide_02 | 29 | 1,00 | 92,9 ± 2,2 | 160,6 ± 4,1 |
| Trimetoprima | 09_Trimethoprim | 40 | 1,00 | 112,1 ± 2,4 | 190,7 ± 5,3 |
| Ubiquitina | 04_1ubq_carga_4_min | 1235 | 4,00 | 1029,6 ± 12,1 | 1322,0 ± 14,0 |
| Verapamil | 18_Verapamil | 72 | 1,00 | 155,7 ± 3,3 | 232,8 ± 4,1 |
| Álcool desidrogenase (tetrâmero) | 08_4w6z_carga_23_min | 20642 | 23,00 | 9334,5 ± 156,7 | 10672,3 ± 191,6 |
| α-lactalbumina | 07_1hfx_carga_6_min | 1970 | 6,00 | 1522,4 ± 17,5 | 1872,6 ± 30,2 |
| β-defensina humana 2 | 02_1fd3_carga_3_min | 607 | 3,00 | 734,6 ± 8,9 | 983,4 ± 18,2 |
| β-lactoglobulina A (dímero) | 02_2akq_02_carga_11_min | 5010 | 11,00 | 2989,3 ± 70,8 | 3610,6 ± 56,3 |
| β-lactoglobulina A (monômero) | 02_2akq_01_carga_7_min | 2508 | 7,00 | 1760,6 ± 25,3 | 2122,1 ± 34,6 |
| β2-microglobulina | 05_1lds_carga_6_min | 1595 | 6,00 | 1411,7 ± 25,0 | 1762,8 ± 30,3 |

### 5.1 Picos de CCS

Cada pico é uma gaussiana centrada na CCS calculada, com altura normalizada e desvio padrão igual ao erro padrão da média (o ± da tabela acima). A largura mostra a incerteza de Monte Carlo do cálculo, **não** a largura de um pico medido por mobilidade iônica, que depende da difusão e da resolução do instrumento. Em cada gráfico, os arquivos estão em ordem de CCS naquele gás.

#### He

![Picos de CCS em He: moléculas até 100 átomos](figuras/picos_ccs_pequenas_He.png)

![Picos de CCS em He: proteínas de 101 a 2.600 átomos](figuras/picos_ccs_proteinas_He.png)

![Picos de CCS em He: proteínas e complexos com mais de 2.600 átomos](figuras/picos_ccs_complexos_He.png)

#### N2

![Picos de CCS em N2: moléculas até 100 átomos](figuras/picos_ccs_pequenas_N2.png)

![Picos de CCS em N2: proteínas de 101 a 2.600 átomos](figuras/picos_ccs_proteinas_N2.png)

![Picos de CCS em N2: proteínas e complexos com mais de 2.600 átomos](figuras/picos_ccs_complexos_N2.png)

## 6. Mesma molécula: os campos do arquivo mudam o resultado?

### 6.1 Arquivos diferentes da mesma molécula

Diferença em relação ao primeiro arquivo do grupo. "Sim" quer dizer que ela passa de 2 erros padrão combinados. A coluna "Coordenadas iguais" conta os átomos na mesma posição da referência. CCS com imp = 500, exceto onde há *, que indica imp = 50.

| Molécula | Arquivo | Átomos | Carga | Coordenadas iguais | CCS He | Δ He | CCS N2 | Δ N2 |
|---|---|---|---|---|---|---|---|---|
| Triclormetiazida | 15_Trichlormethiazide_01 | 29 | 1,00 | (referência) | 92,8 | – | 164,4 | – |
| Triclormetiazida | 15_Trichlormethiazide_02 | 29 | 1,00 | 0 de 29 | 92,1 | -0,79% ± 0,88 não | 161,6 | -1,72% ± 0,70 **sim** |
| 5-(p-metilfenil)-5-fenil-hidantoína | 08_5-p-Methylphenyl-5-phenylhydantoin_01 | 35 | 1,00 | (referência) | 102,8 | – | 170,1 | – |
| 5-(p-metilfenil)-5-fenil-hidantoína | 08_5-p-Methylphenyl-5-phenylhydantoin_02 | 35 | 1,00 | 0 de 35 | 103,8 | 0,90% ± 0,87 não | 174,3 | 2,43% ± 0,70 **sim** |
| Cinchonina | 11_Cinchonine_01 | 45 | 1,00 | (referência) | 109,2 | – | 180,5 | – |
| Cinchonina | 11_Cinchonine_02 | 45 | 1,00 | 0 de 45 | 110,7 | 1,40% ± 0,69 **sim** | 183,9 | 1,85% ± 0,75 **sim** |
| Cinchonina | 11_Cinchonine_03 | 45 | 1,00 | 0 de 45 | 108,8 | -0,37% ± 0,64 não | 179,1 | -0,82% ± 0,66 não |
| Sulpirida | 12_Sulpiride_01 | 47 | 1,00 | (referência) | 121,2 | – | 191,8 | – |
| Sulpirida | 12_Sulpiride_02 | 47 | 1,00 | 0 de 47 | 126,4 | 4,24% ± 0,65 **sim** | 200,7 | 4,66% ± 0,67 **sim** |
| Sildenafil | 19_Sildenafil_01 | 64 | 1,00 | (referência) | 146,7 | – | 219,3 | – |
| Sildenafil | 19_Sildenafil_02 | 64 | 1,00 | 0 de 64 | 155,8 | 6,23% ± 0,77 **sim** | 233,4 | 6,44% ± 0,59 **sim** |
| Sildenafil | 19_Sildenafil_03 | 64 | 1,00 | 0 de 64 | 155,9 | 6,28% ± 0,73 **sim** | 236,9 | 8,04% ± 0,52 **sim** |
| Sildenafil | 19_Sildenafil_04 | 64 | 1,00 | 0 de 64 | 155,4 | 5,95% ± 0,75 **sim** | 238,3 | 8,68% ± 0,55 **sim** |
| Citocromo c | 01_1hrc_carga_6_min | 1671 | 5,66 | (referência) | 1310,3 | – | 1636,1 | – |
| Citocromo c | 06_1hrc_carga_3_min | 1666 | 3,00 | 0 de 1666 | 1327,9 | 1,35% ± 0,54 **sim** | 1650,0 | 0,85% ± 0,49 não |
| Citocromo c | 06_1hrc_carga_5_min | 1668 | 5,00 | 0 de 1668 | 1329,2 | 1,45% ± 0,56 **sim** | 1665,9 | 1,82% ± 0,49 **sim** |
| Lisozima | 08_1dpx_carga_5_min | 1957 | 5,00 | (referência) | 1495,1 | – | 1841,6 | – |
| Lisozima | 08_1dpx_carga_6_min | 1958 | 6,00 | 1957 de 1958 | 1497,0 | 0,13% ± 0,64 não | 1852,5 | 0,59% ± 0,51 não |
| Lisozima | 08_1dpx_carga_8_min | 1960 | 8,00 | 1957 de 1960 | 1501,7 | 0,44% ± 0,63 não | 1895,7 | 2,94% ± 0,42 **sim** |
| β-lactoglobulina A | 02_2akq_01_carga_7_min | 2508 | 7,00 | (referência) | 1760,6 * | – | 2122,1 * | – |
| β-lactoglobulina A | 02_2akq_02_carga_11_min | 5010 | 11,00 | 0 de 5010 | 2989,3 * | 69,79% ± 2,77 **sim** | 3610,6 * | 70,14% ± 2,26 **sim** |
| SAP | 07_4ayu_carga_22_min | 16385 | 22,00 | (referência) | 7437,0 * | – | 8436,2 * | – |
| SAP | 10_4avt_carga_31_min | 32774 | 31,00 | 0 de 32774 | 11367,8 * | 52,85% ± 1,36 **sim** | 12679,8 * | 50,30% ± 1,40 **sim** |

![Diferença de CCS entre arquivos da mesma molécula](figuras/mesma_molecula.png)

Barras: ± 2 erros padrão combinados.

Os dímeros e decâmeros não são o mesmo íon que o monômero ou pentâmero; a diferença neles é de tamanho.

### 6.2 Teste controlado: um campo alterado por vez

| Campo alterado | Ubiquitina, He | Ubiquitina, N2 | Cinchonina, He | Cinchonina, N2 |
|---|---|---|---|---|
| Original | 1029,56 Å² | 1321,97 Å² | 107,04 Å² | 177,19 Å² |
| ATOM vira HETATM | idêntica | idêntica | idêntica | idêntica |
| Número do átomo | idêntica | idêntica | idêntica | idêntica |
| Nome do resíduo | idêntica | idêntica | idêntica | idêntica |
| Número do resíduo | idêntica | idêntica | idêntica | idêntica |
| Raio (última coluna) | idêntica | idêntica | idêntica | idêntica |
| Sufixo no nome do átomo | idêntica | idêntica | idêntica | idêntica |
| Ordem das linhas | idêntica | -0,01% | idêntica | idêntica |
| Translação de 50 Å | +0,0002% | +0,02% | idêntica | idêntica |
| Rotação da molécula | +0,85% | +2,76% | +1,68% | +1,61% |
| Coordenadas x 1,02 | +3,68% | +2,68% | +2,21% | +0,63% |
| Todas as cargas = 0 | -2,07% | -9,56% | não termina | -13,64% |
| Cargas x 2 | +6,41% | +21,41% | +8,34% | +38,27% |
| Carbono renomeado para N | +0,18% | +1,49% | +0,0047% | +8,15% |

Erro padrão de Monte Carlo do original: Ubiquitina em He, 1,17%; Ubiquitina em N2, 1,06%; Cinchonina em He, 2,39%; Cinchonina em N2, 1,72%.

A rotação não muda a molécula: a variação que ela causa vem da amostragem das orientações e deve ser da ordem do erro padrão.

**Defeito encontrado:** com todas as cargas iguais a zero, o HPCCS pode não terminar. Aconteceu em 1 de 4 casos (Cinchonina em He), interrompido depois de 15 s; os demais terminaram normalmente. A causa provável está na busca do `b2max`: os laços de `src/gsang.cpp` (linhas 612–623 para He e 848–860 para N2) detectam que o gás passou da molécula, mas só imprimem "trajectory not started" e continuam, sem sair. O código não foi alterado neste trabalho.

## 7. Limitações

- O erro padrão com imp = 50 vai de 0,63% a 3,09%. Para comparar com experimento, use imp = 500 ou mais.
- Todos os arquivos usam a mesma sequência de números aleatórios, então os erros entre arquivos parecidos são correlacionados e o critério de 2 erros padrão é aproximado.
- Execuções de 30 s ou mais foram medidas uma única vez.
- Os elementos sem parâmetros de Lennard-Jones (Cl e Mn) entram só pela carga; isso afeta clozapina N-óxido, triclormetiazida, anlodipino e CDK2–ciclina A.

## 8. Arquivos e como repetir

- `data/runs.csv`: todas as execuções; `data/logs/`: saída completa do HPCCS
- `tabelas/`: tabelas deste relatório em CSV; `figuras/`: gráficos
- `scripts/bench.py` e `scripts/report.py`: benchmark e relatório

Para incluir valores experimentais, crie `data/experimental.csv` com as colunas `gas,file,ccs,fonte` e gere o relatório de novo:

```bash
sudo docker run --rm -u $(id -u):$(id -g) -v /home/opc/hpccs:/src:ro -v /home/opc/hpccs/docs/results:/res hpccs:latest python3 /res/scripts/report.py
```
