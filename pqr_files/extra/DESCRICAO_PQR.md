# Arquivos PQR de teste do HPCCS

Atualizado em 2026-12-23.

Esta pasta guarda as estruturas usadas para testar e validar o HPCCS: proteínas e
complexos, de peptídeos até um decâmero de 237 kDa, e moléculas pequenas do tipo
fármaco. Este documento descreve cada arquivo, o que ele contém e para que serve. A
seção 4 descreve os quatro arquivos fosforilados adicionados agora (21 a 24), com a
procedência e o processo de conversão.

Formato: PQR separado por tabulação. Cada linha tem `ATOM/HETATM`, número, nome do
átomo, resíduo, número do resíduo (os arquivos 21 a 24 também têm a cadeia), x y z,
carga parcial (e) e raio (Å). O HPCCS usa as coordenadas, a carga e o elemento, que ele
deduz do nome do átomo. O raio não é usado.

---

## 1. Convenção de nomes

| Parte | Significado |
|---|---|
| `NN_` | Número do conjunto (01 a 24). O mesmo número aparece numa proteína e numa molécula pequena porque as duas listas foram numeradas separadamente. |
| `1hrc`, `3v03`… | Código PDB da estrutura de origem |
| `_carga_N` | Estado de carga do íon na fase gasosa (N+), como medido em IM-MS |
| `_min` | Estrutura minimizada depois de ajustar a protonação para esse estado de carga |
| `_01`, `_02`… | Variantes do mesmo íon: protômero (H⁺ em outro átomo) e/ou confôrmero |
| `_mulliken` | Cargas parciais de Mulliken |
| `_pH7` | Protonação em solução a pH 7.0 (PROPKA), e não um estado de carga da fase gasosa. Vale para os arquivos 21 a 24. |

Os arquivos 01 a 20 não trazem cabeçalho com a procedência. O que está abaixo sobre eles
foi deduzido do conteúdo:

- **Proteínas:** os resíduos `CYX`, `CYM`, `ASH` e `GLH` e os valores das cargas indicam
  campo de força AMBER. A preparação deve ter sido feita com PDB2PQR/H++, que o
  `README.md` recomenda, seguida de ajuste para o estado de carga e minimização.
- **Moléculas pequenas:** são todas íons [M+H]⁺ (carga +1), com cargas parciais de
  cálculo quântico. O método só está indicado na N-etilanilina (Mulliken).

---

## 2. Proteínas e complexos (estados de carga da fase gasosa)

Fonte das descrições: RCSB PDB (<https://www.rcsb.org/structure/XXXX>), consultado em
2026-12-23. "Forma no arquivo" é o que está no PQR, que pode diferir da unidade
assimétrica do PDB.

| Arquivo | PDB | Molécula (organismo) | Forma no arquivo | Carga | Átomos | Para que serve |
|---|---|---|---|---|---|---|
| `01_1hrc_carga_6_min.pqr` | 1HRC | Citocromo c (cavalo, *Equus caballus*) | monômero, sem heme | +5.66 ⚠ | 1671 | Proteína pequena clássica de IM-MS; série de estados de carga com o 06 |
| `06_1hrc_carga_3_min.pqr` | 1HRC | Citocromo c | monômero, sem heme | +3 | 1666 | Efeito do estado de carga na CCS |
| `06_1hrc_carga_5_min.pqr` | 1HRC | Citocromo c | monômero, sem heme | +5 | 1668 | Efeito do estado de carga na CCS |
| `01_1mlt_carga_3_min.pqr` | 1MLT (substituído pelo 2MLT) | Melitina (veneno de abelha, 26 aa) | monômero | +3 | 432 | Peptídeo pequeno; teste rápido |
| `02_1fd3_carga_3_min.pqr` | 1FD3 | β-defensina humana 2 | monômero (41 aa) | +3 | 607 | Peptídeo pequeno com pontes S–S |
| `02_2akq_01_carga_7_min.pqr` | 2AKQ | β-lactoglobulina A (bovina) | monômero | +7 | 2508 | Proteína média; monômero |
| `02_2akq_02_carga_11_min.pqr` | 2AKQ | β-lactoglobulina A (bovina) | dímero | +11 | 5010 | Dímero nativo; comparação monômero × dímero |
| `03_3bsz_carga_14_min.pqr` | 3BSZ | Transtirretina (humana), do complexo TTR–RBP–Fab | tetrâmero de TTR | +14 | 7293 | Complexo médio (cerca de 55 kDa) |
| `03_6pti_carga_4_min.pqr` | 6PTI | Inibidor de tripsina pancreática bovina (BPTI) | monômero | +4 | 880 | Proteína pequena rígida, com 3 pontes S–S |
| `04_1ubq_carga_4_min.pqr` | 1UBQ | Ubiquitina (humana) | monômero | +4 | 1235 | Referência mais usada em IM-MS; teste padrão |
| `05_1lds_carga_6_min.pqr` | 1LDS | β2-microglobulina (humana) | monômero | +6 | 1595 | Proteína pequena (amiloidogênica) |
| `05_3v03_carga_14_min.pqr` | 3V03 | Albumina sérica bovina (BSA) | monômero | +14 | 9223 | Proteína grande de uma cadeia (cerca de 66 kDa) |
| `06_1tei_carga_20_min.pqr` | 1TEI | Concanavalina A (*Canavalia ensiformis*) | tetrâmero, sem açúcar e sem íons | +20 | 14295 | Complexo grande (cerca de 104 kDa) |
| `07_1hfx_carga_6_min.pqr` | 1HFX | α-lactalbumina (porquinho-da-índia) | monômero | +6 | 1970 | Proteína pequena |
| `07_4ayu_carga_22_min.pqr` | 4AYU | Componente P do amiloide sérico (SAP, humano) | pentâmero, sem ligante e sem Ca | +22 | 16385 | Anel pentamérico (cerca de 125 kDa) |
| `08_1dpx_carga_5_min.pqr` | 1DPX | Lisozima de clara de ovo (galinha) | monômero | +5 | 1957 | Série de estados de carga (5+, 6+, 8+) |
| `08_1dpx_carga_6_min.pqr` | 1DPX | Lisozima | monômero | +6 | 1958 | Série de estados de carga |
| `08_1dpx_carga_8_min.pqr` | 1DPX | Lisozima | monômero | +8 | 1960 | Série de estados de carga |
| `08_4w6z_carga_23_min.pqr` | 4W6Z | Álcool desidrogenase I (levedura) | tetrâmero, sem cofatores e sem Zn | +23 | 20642 | Complexo grande (cerca de 147 kDa) |
| `09_1aqf_carga_31_min.pqr` | 1AQF | Piruvato quinase (músculo de coelho) | tetrâmero, sem Mg, K e fosfolactato | +31 | 32170 | Complexo grande (cerca de 230 kDa); teste de desempenho |
| `09_1cfd_carga_7_min.pqr` | 1CFD | Calmodulina sem cálcio (*Xenopus*), RMN | monômero | +7 | 2293 | Proteína flexível, em halteres |
| `10_1vxg_carga_4_min.pqr` | 1VXG | Mioglobina (cachalote) | monômero, sem heme | +4 | 2461 | Proteína pequena globular |
| `10_4avt_carga_31_min.pqr` | 4AVT | SAP ligado a CPHPC (humano) | decâmero (2 pentâmeros), sem ligante | +31 | 32774 | Maior sistema da pasta (cerca de 237 kDa); teste de desempenho |
| `11_1gzx_carga_13_min.pqr` | 1GZX | Hemoglobina humana, oxi, estado T | dímero αβ, sem heme | +13 | 4392 | Heterodímero |

Uso geral: validar a CCS calculada contra valores experimentais de IM-MS nativa e medir
o desempenho do código ao longo de uma faixa grande de tamanhos (432 a 32774 átomos).

⚠ `01_1hrc_carga_6_min.pqr` tem carga total +5.66 e não +6. Isso provavelmente vem da
preparação, e vale conferir.

Nenhum desses arquivos tem metais, cofatores ou ligantes (não há Fe, Zn, Mg, Ca nem P),
mesmo quando o PDB tem. Por exemplo, os hemes do citocromo c, da mioglobina e da
hemoglobina não estão nos arquivos.

---

## 3. Moléculas pequenas (íons [M+H]⁺)

Todas têm carga +1 e resíduo `LIG`. As descrições farmacológicas são gerais. O conjunto
parece ser o de fármacos com CCS experimental em N₂ de Campuzano *et al.*, *Anal. Chem.*
84, 1026 (2012); confirme no artigo.

| Arquivo | Molécula | O que é | Átomos | Observação |
|---|---|---|---|---|
| `01_N-ethylaniline_mulliken.pqr` | N-etilanilina | Amina aromática simples | 21 | Cargas de Mulliken |
| `02_Acetaminophen.pqr` | Acetaminofeno (paracetamol) | Analgésico e antipirético | 21 | |
| `03_Pregabalin.pqr` | Pregabalina | Anticonvulsivante, usada para dor neuropática | 29 | |
| `04_Ephedrine.pqr` | Efedrina | Simpaticomimético | 28 | |
| `05_Phenacetin.pqr` | Fenacetina | Analgésico antigo, análogo do paracetamol | 27 | |
| `06_Naproxen.pqr` | Naproxeno | Anti-inflamatório não esteroide | 32 | |
| `07_Alprenolol.pqr` | Alprenolol | β-bloqueador | 42 | |
| `08_5-p-Methylphenyl-5-phenylhydantoin_01/02.pqr` | 5-(p-metilfenil)-5-fenil-hidantoína | Hidantoína análoga da fenitoína | 35 | 2 confôrmeros (mesma protonação) |
| `09_Trimethoprim.pqr` | Trimetoprima | Antibacteriano (inibidor de DHFR) | 40 | |
| `10_Ondansetron.pqr` | Ondansetrona | Antiemético (antagonista 5-HT₃) | 42 | |
| `11_Cinchonine_01/02/03.pqr` | Cinchonina | Alcaloide da cinchona | 45 | No `_02`, o H⁺ está no O em vez do N |
| `12_Sulpiride_01/02.pqr` | Sulpirida | Antipsicótico (antagonista D₂) | 47 | Geometrias bem diferentes (confôrmeros) |
| `13_Clozapine_N-oxide.pqr` | N-óxido de clozapina | Metabólito da clozapina | 44 | Tem Cl |
| `14_Cortisone.pqr` | Cortisona | Corticosteroide | 53 | ⚠ Carga total +1.13, e não +1 |
| `15_Trichlormethiazide_01/02.pqr` | Triclormetiazida | Diurético tiazídico | 29 | Tem 3 Cl. No `_02`, o H⁺ está num O |
| `16_Amlodipine.pqr` | Anlodipino | Bloqueador de canal de cálcio | 54 | Tem Cl |
| `17_Doxazosin.pqr` | Doxazosina | Bloqueador α₁ | 59 | |
| `18_Verapamil.pqr` | Verapamil | Bloqueador de canal de cálcio | 72 | |
| `19_Sildenafil_01…04.pqr` | Sildenafil | Inibidor de PDE5 | 64 | 4 variantes; no `_03`, o H⁺ está num O |
| `20_Reserpine.pqr` | Reserpina | Alcaloide anti-hipertensivo | 85 | Muito usada como padrão de calibração |

Uso: validar a CCS de íons pequenos, onde o potencial íon–gás pesa mais, e comparar
protômeros e confôrmeros.

Os arquivos com **Cl** (13, 15 e 16) usam um elemento que tem ε = σ = 0 nas tabelas
originais `AtomsMLJHe.csv` e `AtomsMLJN2.csv`. O HPCCS avisa, e o Cl entra só pela carga.

---

## 4. Proteínas fosforiladas (21 a 24): novas, convertidas em 2026-12-23

Essas quatro estruturas foram escolhidas porque **todas têm fósforo**, em fosfo-resíduos,
nucleotídeo, cofator ou DNA. Nenhum dos arquivos 01 a 20 tem P. Elas servem para testar
os parâmetros LJ do P (ver `docs/relatorio_potenciais_LJ.md`) e sistemas com muita carga
negativa.

| Arquivo | PDB | Molécula (organismo) | Forma no arquivo | Onde está o P | Carga (pH 7) | Átomos | Para que serve |
|---|---|---|---|---|---|---|---|
| `21_1jst_pH7.pqr` | [1JST](https://www.rcsb.org/structure/1JST) | CDK2 fosforilada ligada à ciclina A (humana). Raio X, 2.6 Å | 1 heterodímero CDK2 (cadeia A, resíduos 1 a 298) + ciclina A (cadeia B, resíduos 175 a 432), com ATP e Mn²⁺ | pThr160 (TPO) + ATP: **4 P** | −1 | 9091 | Quinase ativa: fosfo-resíduo + nucleotídeo + íon metálico |
| `22_1pfh_pH7.pqr` | [1PFH](https://www.rcsb.org/structure/1PFH) | Proteína HPr fosforilada (*E. coli*), RMN | monômero (85 aa), **modelo 1 de 20** | N(δ1)-fosfo-His15: **1 P** | −4 | 1297 | Proteína pequena com 1 P; teste rápido do P |
| `23_1bf5_pH7.pqr` | [1BF5](https://www.rcsb.org/structure/1BF5) | Dímero de STAT1 fosforilado em tirosina ligado a DNA (humano). Raio X, 2.9 Å | **montagem biológica 1**: 2 STAT1 (cadeias A e D, resíduos 136 a 710) + DNA dupla fita de 18 pb (cadeias B e C) | pTyr701 × 2 + esqueleto do DNA: **36 P** | −31 | 19091 | Complexo proteína–DNA muito negativo, com muitos P |
| `24_1gpb_pH7.pqr` | [1GPB](https://www.rcsb.org/structure/1GPB) | Glicogênio fosforilase b (músculo de coelho). Raio X, 1.9 Å | **montagem biológica 1**: dímero (cadeias A e B, resíduos 19 a 841) | PLP ligado à Lys680 × 2: **2 P** | −4 | 26736 | Enzima grande com cofator fosforilado |

### 4.1 Procedência

Baixados do RCSB PDB em 2026-12-23:

| PDB | Arquivo baixado | Referência primária |
|---|---|---|
| 1JST | <https://files.rcsb.org/download/1JST.pdb> | Russo, Jeffrey & Pavletich, *Nat. Struct. Biol.* 3, 696 (1996). "Structural basis of cyclin-dependent kinase activation by phosphorylation" |
| 1PFH | <https://files.rcsb.org/download/1PFH.pdb> | van Nuland, Boelens, Scheek & Robillard, *J. Mol. Biol.* 246, 180 (1995). Estrutura de alta resolução da HPr fosforilada por RMN |
| 1BF5 | <https://files.rcsb.org/download/1BF5.pdb1> (montagem 1) | Chen, Vinkemeier, Zhao, Jeruzalmi *et al.*, *Cell* 93, 827 (1998). "Crystal structure of a tyrosine phosphorylated STAT-1 dimer bound to DNA" |
| 1GPB | <https://files.rcsb.org/download/1GPB.pdb1> (montagem 1) | Acharya, Stuart, Varvill & Johnson (1991). "Glycogen Phosphorylase B: Description of the Protein Structure" |

Os metadados (título, método, resolução, citação) vêm da API do RCSB
(`https://data.rcsb.org/rest/v1/core/entry/<ID>`).

### 4.2 Conversão para PQR

Script: [`scripts/converter_pqr_fosforilados.py`](../scripts/converter_pqr_fosforilados.py).
Ele baixa os PDB do RCSB e reproduz os quatro arquivos byte a byte (conferido em 2026-12-23).

```bash
pip install pdb2pqr openbabel-wheel          # de preferência num ambiente virtual
python3 scripts/converter_pqr_fosforilados.py                     # gera 21 a 24 em pqr_files/
python3 scripts/converter_pqr_fosforilados.py 1PFH --out /tmp/x   # só um, em outra pasta
```

Ferramentas: PDB2PQR 3.8.0, PROPKA 3.5.1 e Open Babel 3.1.1 (openbabel-wheel 3.1.1.23).

1. **Seleção:**
   - 1JST: cadeias A e B. A unidade assimétrica tem 2 complexos iguais (A+B e C+D).
   - 1PFH: modelo 1.
   - 1BF5 e 1GPB: as duas cópias da montagem biológica. A cópia de simetria do STAT1
     virou a cadeia D, e a do 1GPB virou a cadeia B.
   - Águas removidas. Os hidrogênios originais do 1PFH foram removidos, e os H foram
     reconstruídos.
2. **Resíduos padrão e DNA:** `pdb2pqr30 --ff AMBER --ffout AMBER
   --titration-state-method propka --with-ph 7.0 --keep-chain --drop-water`. Cargas e
   raios do AMBER ff99. Protonação por PROPKA a pH 7.0.
3. **Fosfo-resíduos:** o pdb2pqr descartaria esses átomos sem avisar.
   - TPO (pThr), PTR (pTyr) e HIP (fosfo-His) passaram pelo pdb2pqr como o resíduo de
     origem (THR, TYR e HIS).
   - Depois, o H da hidroxila (HG1 ou HH) foi removido e a carga dele passada ao O.
   - O grupo PO₃ (P, O1P, O2P e O3P) foi recolocado com cargas de Gasteiger (Open Babel),
     deslocadas para que o grupo tenha **−2** (diânion, a forma predominante a pH 7).
   - No 1PFH, a His15 ficou na forma HIE (H em Nε2), porque o fosfato está em Nδ1.
   - ⚠ No 1PFH, o resíduo fosforilado continua com o nome `HIP`, igual ao do PDB. No
     AMBER, `HIP` significa "histidina protonada", então não reprocesse este arquivo com
     pdb2pqr ou tleap sem renomear o resíduo.
4. **Ligantes:**
   - ATP (1JST) e PLP (1GPB): Open Babel, com H a pH 7.0 e cargas de Gasteiger, ajustadas
     para a carga inteira mais próxima (ATP −4, PLP −2).
   - O PLP está ligado à Lys680 por base de Schiff (C4A=NZ). Por isso, a Lys foi
     incluída no cálculo do PLP, e o HZ da Lys680 mais próximo do C4A foi removido.
   - Mn²⁺ (1JST): carga +2.
5. **Átomos pesados ausentes no cristal:** o pdb2pqr reconstruiu as cadeias laterais
   incompletas (48 resíduos no 1BF5, 4 no 1GPB). **Alças ausentes não foram modeladas**:
   - 1BF5: faltam os resíduos 183 a 196 e 684 a 699 de cada STAT1.
   - 1GPB: faltam os resíduos 1 a 18 e o 842.
   - 1JST: a ciclina A começa no resíduo 175.

### 4.3 Diferenças em relação aos arquivos 01 a 20

- **Carga:** os arquivos 21 a 24 têm a protonação **em solução a pH 7**, por isso são
  neutros ou negativos. Os arquivos 01 a 20 têm **estados de carga positivos da fase
  gasosa** (ESI positivo). Para comparar com um experimento de IM-MS, é preciso ajustar a
  protonação para o estado de carga medido e minimizar, como foi feito nos arquivos
  `_carga_N_min`.
- **Minimização:** os arquivos 21 a 24 **não foram minimizados**. São as coordenadas
  cristalográficas ou de RMN, mais os H adicionados.
- **Cadeia e HETATM:** eles têm coluna de cadeia e usam HETATM para ATP, PLP e Mn. O
  leitor do HPCCS aceita os dois formatos.
- **Mn sem LJ:** o Mn do 1JST não tem parâmetros LJ nas tabelas. O HPCCS avisa, e o Mn
  entra só pela carga.

### 4.4 Teste no HPCCS

Feito em 2026-12-23, em He, com a tabela `AtomsMLJHe.csv` atual (P com os parâmetros
do Si, correção parcial do item 1.11 do `docs/relatorio_analise_hpccs.md`). Nenhum dos quatro
arquivos gera aviso de P sem parâmetros LJ.

| Arquivo | Leitura | Elementos identificados | CCS He (Å²) |
|---|---|---|---|
| `21_1jst_pH7.pqr` | ok | C 2919, H 4573, Mn 1, N 752, O 823, P 4, S 19 | não terminou em 20 min |
| `22_1pfh_pH7.pqr` | ok | C 401, H 653, N 107, O 133, P 1, S 2 | 1161.6 |
| `23_1bf5_pH7.pqr` | ok | C 6060, H 9435, N 1662, O 1860, P 36, S 38 | não rodado (muito grande) |
| `24_1gpb_pH7.pqr` | ok | C 8556, H 13308, N 2360, O 2450, P 2, S 60 | não rodado (muito grande) |

O 1PFH levou cerca de 3.5 min em He (1 conformação, `itn=10 inp=48 imp=512`).

---

## 5. Outros arquivos

- `MANIFEST.TXT`: lista dos arquivos 01 a 20 com o tamanho de cada um. Não foi atualizado
  com os arquivos 21 a 24.
