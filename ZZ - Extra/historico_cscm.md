# Comparação com a literatura: Clustered Simple Cell Mapping (CSCM)

**Data:** 20/11/2026
**Escopo:** teste pontual, não um benchmarking completo como o das milestones.
- Compara o CSCM de Gyebrószki & Csernák (2017) com o SCM do projeto e com o PoliBoA original, em 4 casos: HD 200×222 e 1000×1111, pêndulo 200×200 e SC 200×200.
- Nenhum arquivo existente do repositório foi alterado. Só foram criados arquivos novos em `ZZ - Extra/`.

## Fontes

Todo número abaixo indica a fonte entre colchetes.

| Marcador | Arquivo / origem | O que contém |
|---|---|---|
| `[artigo]` | Gyebrószki, G.; Csernák, G. *Clustered Simple Cell Mapping: An extension to the Simple Cell Mapping method.* Commun. Nonlinear Sci. Numer. Simulat. 42 (2017) 607–622 | Lidos: Seção 1.1, Seção 2 (Algs. 1–7), Seção 3.1, Seção 4.2 (Tabelas 1 e 2) e Apêndice A (Alg. 8). O PDF ficou fora do repositório e nenhum trecho foi copiado |
| `[lit_cscm]` | `lit_cscm.log`, gerado por `lit_cscm.jl` (que usa `cscm.jl`) | Protocolo completo: 4 casos × k = 1, 2, 4; aquecimento + 3 repetições; `julia -t 4` |
| `[k4_diag]` | `lit_cscm_k4_diag.log`, gerado por `lit_cscm_k4_diag.jl` | Diagnóstico dos 5 atratores do HD 1000×1111 com k = 4 |
| `[fig]` | `lit_cscm_hd_200x222_k4.png` | Bacias do CSCM, HD 200×222, k = 4, fronteiras entre regiões tracejadas, dpi 300 |
| `[hist_GCM]` | `historico_GCM.md` (Anexo A) | Efeito da tolerância do integrador do original (reltol 1e-3) |
| `(derivado)` | — | Calculado a partir de números citados, com a conta indicada |

---

## 1. O método `[artigo]`

- **Divisão em regiões:** cada região, um sub-retângulo da região de análise, tem a própria solução SCM completa, isto é, mapa + detecção.
  - Fora da região fica o **sumidouro** (grupo 0).
  - As células que caem nele formam a **bacia do sumidouro**.
- **Junção de duas soluções (Alg. 7):** só reprocessa as células da bacia do sumidouro de cada região.
  - **Etapa 1 (Alg. 5):** segue as sequências dessas células. Se saem para a outra região e chegam a uma célula de grupo > 0, herdam esse grupo (Caso 1.b). Se saem das duas regiões, vão para o **sumidouro reduzido** (Caso 1.a). Se chegam à bacia do sumidouro da outra região, viram **árvores de células** pendentes (Caso 2).
  - **Etapa 2 (Alg. 6):** aplica o SCM às árvores: a imagem de uma árvore é a célula em que ela desemboca. Uma sequência de árvores ou herda um destino conhecido ou fecha um ciclo, que é um **grupo periódico novo** na fronteira entre as regiões.
- **Custo da junção:** linear no número de células das bacias do sumidouro, O(n_sink + m_sink) (Seção 3.1).
- **Tempo total, como os autores medem (Seção 4.2):** t_total = max(t_SCM das regiões) + t_junção, com as regiões calculadas em paralelo.
  - No micro-chaos map, com 8 000 000 células: t_SCM1 = 6638 ms, t_SCM2 = 6720 ms, t_junção = 1935 ms, t_total = 8655 ms, contra 13 389 ms do SCM na região inteira (Tabela 1).
  - A junção pesa 1935/8655 = 22% do total (derivado).
  - Os autores observam que, quando a imagem de cada célula é cara (fluxos), a junção pesa relativamente menos.

---

## 2. Implementação

### 2.1 Arquivos e o que é reaproveitado

| Arquivo novo | Conteúdo |
|---|---|
| `cscm.jl` | Implementação do CSCM. Usa os arquivos do SCM sem alterá-los |
| `lit_cscm.jl` | Protocolo de teste, referências (SCM serial, PoliBoA original) e figura |
| `lit_cscm_k4_diag.jl` | Diagnóstico do caso HD 1000×1111, k = 4 (§3.2) |

- **Mapa de cada região:** `process_cell_range` (`milestone4.jl`), **sem alteração**. Cada região tem o próprio integrador, com o mesmo integrador, transiente e tolerância do SCM.
- **Detecção em cada região:** `find_attractors_from_scm_region`, uma **cópia** de `find_attractors_from_scm` (`milestone2.jl`) com duas diferenças:
  - sem o `merge_clustered_attractors!` final, porque o CSCM não tem agrupamento;
  - devolve as células de cada atrator em vez de objetos `Attractor`, para renumerá-las no índice global.
- **Agrupamento (Hsu §8.2):** `merge_clustered_attractors!` (`milestone2.jl`) é aplicado **ao resultado final da junção**, sem alteração. A assinatura permitiu isso.
- **Saída:** um `BasinResult` comum, comparável com `compare_basins`.

### 2.2 Escolhas de implementação e ambiguidades do artigo

1. **Regiões:** k blocos contíguos de linhas **ao longo de x₂**, que não é cíclico em nenhum sistema. Assim, a junção nunca atravessa o x₁ cíclico do SC e do pêndulo.
   - Com `round(j·n₂/k)`, o HD 222 linhas com k = 4 vira 56/55/55/56 linhas.
   - As regiões são juntadas uma por vez: o cluster das regiões 1..r−1 é tratado como uma solução, cuja bacia do sumidouro são as células de grupo 0, e é juntado com a região r. O artigo diz que o cluster "pode ser estendido da mesma forma".
2. **Alg. 5, linha 44 (recálculo do destino):** o artigo recalcula a imagem integrando de novo o centro da célula. Aqui o destino de cada célula é guardado **em índice global** durante a construção da região e reaproveitado na junção, sem reintegrar.
3. **cmid:** os grupos recebem números globais únicos (0 = sumidouro), o que dispensa o cmid. Os ramos das linhas 22–27 e 33–39 do Alg. 5 viram um só: "célula já processada → herda o grupo dela", inclusive o grupo 0 do sumidouro reduzido.
4. **Alg. 4, linha 4:** devolve `{sinkDoA1, sinkDoA1}`. É erro de digitação, lido como `{sinkDoA1, sinkDoA2}`.
5. **Alg. 5, linha 55 (Caso 2):** manda "atribuir novo grupo g e cmid cm", mas g e cm não estão definidos ali, e o índice da árvore nova não é atribuído. Interpretação mais simples: cria-se uma árvore nova, as células ficam *under_processing* com esse índice e o grupo continua 0 até a Etapa 2.
6. **Alg. 6, linhas 11–15:** usa a imagem de `cellTrees[i]`, a primeira árvore da sequência, e não encerra o laço. Lido como: se a imagem da árvore **atual** é uma célula já processada, toda a sequência herda o grupo dela e o laço termina.
7. **Alg. 6, linha 23:** `cellState[ctImage]` é erro de digitação, lido como `cellTrees[ctImage].state`.
8. **Grupo novo da Etapa 2:** as células periódicas são obtidas seguindo o mapa a partir da imagem da árvore até repetir uma célula, o que dá o ciclo exato. As demais células das árvores são transientes do mesmo grupo.
9. **Números de passo** (step numbers): não são calculados. O resultado usado é só a partição em bacias, como no SCM do projeto.
10. **Seção 4.2:** a fórmula impressa é t_total = max(t_SCM1, t_SCM1) + t_junção, e foi lida como max(t_SCM1, t_SCM2) + t_junção.
11. **O que entra em t_junção:** inclui a montagem dos arranjos globais a partir das soluções das regiões (pré-processamento). Por isso t_junção > 0 mesmo com k = 1 (§4).
12. **Detecção das regiões:** é a do SCM do projeto, que conta visitas até `attractor_tolerance`, e não o Alg. 8 de Hsu do artigo. As duas dão a mesma partição quando os ciclos são curtos, que é o caso de todos os sistemas aqui.

### 2.3 O que foi pulado e por quê

- **Escolha adaptativa da região vizinha (Seção 3.2):** as regiões são fixas e cobrem a mesma região de análise do SCM, porque a comparação exige o mesmo grid.
- **Teste de "panning" (Tabela 2):** não se aplica à comparação.
- **Descarregar soluções internas em disco:** é otimização de memória, fora do escopo.
- **Implementação C++ dos autores:** não usada. Tudo foi escrito a partir do texto e dos pseudocódigos.

---

## 3. Verificação de correção

### 3.1 CSCM × SCM sobre o mesmo mapa (teste do algoritmo de junção)

Para isolar a junção, o SCM do projeto (`find_attractors_from_scm`) foi rodado sobre o **mesmo mapa global** montado pelas regiões do CSCM.

**Resultado:** **concordância 1,0000 nos 12 casos** (4 sistemas × k = 1, 2, 4), sempre com o mesmo número de atratores `[lit_cscm]`. A junção reproduz exatamente as bacias do SCM.

### 3.2 CSCM × SCM serial: diferença vem do mapa, não da junção

| Caso | k | CSCM × SCM serial | Destinos do mapa diferentes do serial | Fonte |
|---|---|---|---|---|
| HD 200×222 | 1 / 2 / 4 | 1,0000 / 0,9268 / 0,9001 | 0 / 11 512 (25,93%) / 16 034 (36,11%) | `[lit_cscm]` |
| Pêndulo 200×200 | 1 / 2 / 4 | 1,0000 / 0,8623 / 0,7671 | 0 / 17 086 (42,72%) / 26 346 (65,86%) | `[lit_cscm]` |
| SC 200×200 | 1 / 2 / 4 | 1,0000 / 0,8660 / 0,8379 | 0 / 11 879 (29,70%) / 15 218 (38,05%) | `[lit_cscm]` |
| HD 1000×1111 | 1 / 2 / 4 | 1,0000 / 0,9291 / 0,8987 | 0 / 383 296 (34,50%) / 544 970 (49,05%) | `[lit_cscm]` |

**Por que a diferença aparece com k > 1:**
- Com k = 1, o mapa é idêntico ao serial (0 destinos diferentes) e a concordância é 1,0000.
- Com k > 1, cada região começa com um integrador novo. O SCM reaproveita o passo adaptativo da célula anterior, e com a tolerância do original (reltol 1e-3) isso muda destinos `[hist_GCM]`.
- É o mesmo efeito do SCM com k partições: CSCM × SCM com k partições dá **1,0000 sempre que as fronteiras coincidem** (pêndulo e SC com k = 2 e 4; HD 200×222 com k = 2) `[lit_cscm]`.
- Quando as fronteiras não coincidem, a concordância cai: 0,9252 no HD 200×222 com k = 4, e 0,9286 / 0,8992 no HD 1000×1111 com k = 2 / 4 `[lit_cscm]`. A partição do `build_scmap_parallel` corta linhas no meio; a do CSCM, não.

**HD 1000×1111 com k = 4: 5 atratores, em vez de 4** `[lit_cscm]`, `[k4_diag]`.
- O SCM sobre o mesmo mapa dá o mesmo resultado (1,0000), então **não é erro da junção**.
- Os atratores #1, em (−0,74235; −0,48605), e #3, em (−0,73155; −0,48875), estão a cerca de 4 células de distância em x₁ (derivado). São o mesmo atrator (o "amarelo" do HD). As bacias somam 0,1108 + 0,0046 = 0,1154 (derivado).
- Os dois ficam na região 2 (linhas 375–376), longe das fronteiras entre regiões (linhas 278/279, 556/557 e 833/834).
- **Por que o agrupamento (Hsu §8.2) não os uniu:** a trajetória contínua de cada um termina na **própria** bacia, nas células 373 175 e 374 174.
- ⚠ **Interpretação:** com o integrador do original (reltol 1e-3), o ponto final da trajetória contínua oscila ~1 célula em torno do ponto fixo `[hist_GCM]`. Num mapa em que o ponto fixo gera dois ciclos vizinhos, cada trajetória pode acabar no próprio ciclo. É uma limitação do agrupamento com essa tolerância, não do CSCM. No mapa serial do mesmo grid, o SCM dá 4 atratores `[lit_cscm]`.

---

## 4. Resultados (1 thread por região/partição; média ± desvio de 3 repetições) `[lit_cscm]`

**Definições:**
- **CSCM:** t_reg = máx(t das regiões) e t_total = t_reg + t_junção, como no artigo. t_real é o tempo de relógio com as regiões em paralelo, incluindo junção e etapa final.
- **SCM:** `build_scmap_parallel` com k partições + detecção serial.
- **Memória:** bytes alocados (`@timed`).

| Caso | k | CSCM t_reg | t_junção | **t_total** | t_real | Mem CSCM | SCM mapa | SCM detecção | **SCM total** | Mem SCM |
|---|---|---|---|---|---|---|---|---|---|---|
| HD 200×222 | 1 | 1,447 ± 0,009 s | 0,016 s | **1,463 s** | 1,465 s | 47,0 MB | 1,431 s | 0,011 s | **1,442 s** | 31,0 MB |
| HD 200×222 | 2 | 0,728 ± 0,005 s | 0,015 s | **0,743 s** | 0,745 s | 45,1 MB | 0,711 s | 0,011 s | **0,722 s** | 31,3 MB |
| HD 200×222 | 4 | 0,390 ± 0,002 s | 0,013 s | **0,403 s** | 0,405 s | 45,1 MB | 0,378 s | 0,011 s | **0,389 s** | 32,1 MB |
| Pêndulo 200×200 | 1 | 1,598 ± 0,003 s | 0,015 s | **1,613 s** | 1,614 s | 42,5 MB | 1,563 s | 0,010 s | **1,573 s** | 28,0 MB |
| Pêndulo 200×200 | 2 | 0,819 ± 0,020 s | 0,012 s | **0,831 s** | 0,833 s | 40,9 MB | 0,784 s | 0,010 s | **0,794 s** | 28,4 MB |
| Pêndulo 200×200 | 4 | 0,427 ± 0,007 s | 0,013 s | **0,439 s** | 0,442 s | 41,0 MB | 0,399 s | 0,010 s | **0,410 s** | 29,1 MB |
| SC 200×200 | 1 | 8,553 ± 0,082 s | 0,014 s | **8,567 s** | 8,569 s | 42,7 MB | 8,665 s | 0,010 s | **8,674 s** | 28,3 MB |
| SC 200×200 | 2 | 4,378 ± 0,057 s | 0,012 s | **4,389 s** | 4,391 s | 40,6 MB | 4,206 s | 0,010 s | **4,216 s** | 28,7 MB |
| SC 200×200 | 4 | 2,258 ± 0,009 s | 0,013 s | **2,271 s** | 2,273 s | 41,6 MB | 2,423 s | 0,009 s | **2,432 s** | 29,4 MB |
| HD 1000×1111 | 1 | 35,563 ± 0,118 s | 0,600 s | **36,163 s** | 36,183 s | 1178,4 MB | 35,440 s | 0,256 s | **35,695 s** | 777,3 MB |
| HD 1000×1111 | 2 | 17,846 ± 0,056 s | 0,562 s | **18,409 s** | 18,433 s | 1131,5 MB | 17,820 s | 0,281 s | **18,101 s** | 786,2 MB |
| HD 1000×1111 | 4 | 10,666 ± 0,023 s | 0,393 s | **11,060 s** | 11,079 s | 1131,4 MB | 10,418 s | 0,286 s | **10,704 s** | 804,0 MB |

**Junção, Etapa 2 e concordância** `[lit_cscm]`:

| Caso | k | Atratores CSCM / SCM k part. | Grupos novos (Etapa 2) | Árvores de células | CSCM × original |
|---|---|---|---|---|---|
| HD 200×222 | 1 / 2 / 4 | 4/4, 4/4, 4/4 | 0 / 0 / 0 | 0 / 430 / 1134 | 0,8677 / 0,8653 / 0,8660 |
| Pêndulo 200×200 | 1 / 2 / 4 | 2/2, 2/2, 2/2 | 0 / 0 / 0 | 0 / 26 / 2057 | 0,7137 / 0,7153 / 0,7141 |
| SC 200×200 | 1 / 2 / 4 | 2/2, 2/2, 2/2 | 0 / 0 / 0 | 0 / 5446 / 10 210 | 0,2726 / 0,2725 / 0,2732 |
| HD 1000×1111 | 1 / 2 / 4 | 4/4, 4/4, **5**/4 | 0 / 0 / 0 | 0 / 11 101 / 28 112 | 0,8717 / 0,8721 / 0,8687 |

**Referências medidas uma vez, 1 thread** `[lit_cscm]`:

| Caso | SCM serial (atratores; tempo) | Original (atratores; tempo) | SCM serial × original |
|---|---|---|---|
| HD 200×222 | 4; 5,69 s | 4; 1,68 s | 0,8677 |
| Pêndulo 200×200 | 2; 1,77 s | 2; 1,48 s | 0,7137 |
| SC 200×200 | 2; 8,50 s | 1; 8,41 s | 0,2726 |
| HD 1000×1111 | 4; 35,08 s | 4; 32,21 s | 0,8717 |

⚠ No HD 200×222, que foi o primeiro caso, os tempos de referência incluem a compilação do Julia. Use os tempos das tabelas acima.

### Leitura dos resultados

- **Tempo:**
  - o CSCM gasta praticamente o mesmo que o SCM com k partições: de −7% a +7% (derivado, t_total/SCM total). No HD 1000×1111 com k = 4, por exemplo, 11,060 s contra 10,704 s (+3,3%);
  - o ganho com k vem da construção do mapa em paralelo, que é comum aos dois métodos;
  - speedup do CSCM no HD 1000×1111: 36,163/18,409 = 1,96× com k = 2 e 36,163/11,060 = 3,27× com k = 4. No SCM: 1,97× e 3,33× (derivado).
- **Junção:**
  - pesa 0,393/11,060 = 3,6% do total no HD 1000×1111 com k = 4 e 0,013/0,403 = 3,2% no HD 200×222 com k = 4 (derivado). É bem menos que os ~22% do micro-chaos map `[artigo]`, como os autores previam para fluxos;
  - ⚠ t_junção inclui a montagem dos arranjos globais (escolha 11), que domina com k = 1.
- **Memória:** o CSCM aloca de 1,4 a 1,5× o que o SCM aloca (derivado: 47,0/31,0 = 1,52; 1131,4/804,0 = 1,41).
  - ⚠ **Interpretação:** o `process_cell_range` reaproveitado aloca um vetor de destinos do tamanho do grid inteiro por região, e a junção usa quatro arranjos globais (destino, grupo, estado, árvore).
- **Atratores na fronteira:** nenhum grupo novo surgiu na Etapa 2 em nenhum caso. Os atratores destes sistemas não ficam sobre as fronteiras ao longo de x₂, mas a Etapa 2 foi exercitada em todos os casos com k > 1: de 26 a 28 112 árvores.
- **CSCM × original:** fica no mesmo nível do SCM serial × original nos quatro sistemas, ~0,87 no HD, ~0,71 no pêndulo e ~0,27 no SC. O SC é limitado pela faixa da região [−3,14; 3,14] no original (`historico_GCM.md`, §4.6).

---

## 5. Para o relatório

### (a) Tabela-resumo `[lit_cscm]`

| Sistema | k | Atratores (CSCM) | CSCM × SCM (mesmo mapa / serial) | CSCM × PoliBoA | t_total CSCM | Tempo SCM (k partições) | Memória CSCM / SCM |
|---|---|---|---|---|---|---|---|
| HD 200×222 | 1 | 4 | 1,0000 / 1,0000 | 0,8677 | 1,463 s | 1,442 s | 47,0 / 31,0 MB |
| HD 200×222 | 2 | 4 | 1,0000 / 0,9268 | 0,8653 | 0,743 s | 0,722 s | 45,1 / 31,3 MB |
| HD 200×222 | 4 | 4 | 1,0000 / 0,9001 | 0,8660 | 0,403 s | 0,389 s | 45,1 / 32,1 MB |
| Pêndulo 200×200 | 1 | 2 | 1,0000 / 1,0000 | 0,7137 | 1,613 s | 1,573 s | 42,5 / 28,0 MB |
| Pêndulo 200×200 | 2 | 2 | 1,0000 / 0,8623 | 0,7153 | 0,831 s | 0,794 s | 40,9 / 28,4 MB |
| Pêndulo 200×200 | 4 | 2 | 1,0000 / 0,7671 | 0,7141 | 0,439 s | 0,410 s | 41,0 / 29,1 MB |
| SC 200×200 | 1 | 2 | 1,0000 / 1,0000 | 0,2726 | 8,567 s | 8,674 s | 42,7 / 28,3 MB |
| SC 200×200 | 2 | 2 | 1,0000 / 0,8660 | 0,2725 | 4,389 s | 4,216 s | 40,6 / 28,7 MB |
| SC 200×200 | 4 | 2 | 1,0000 / 0,8379 | 0,2732 | 2,271 s | 2,432 s | 41,6 / 29,4 MB |
| HD 1000×1111 | 1 | 4 | 1,0000 / 1,0000 | 0,8717 | 36,163 s | 35,695 s | 1178,4 / 777,3 MB |
| HD 1000×1111 | 2 | 4 | 1,0000 / 0,9291 | 0,8721 | 18,409 s | 18,101 s | 1131,5 / 786,2 MB |
| HD 1000×1111 | 4 | 5 (§3.2) | 1,0000 / 0,8987 | 0,8687 | 11,060 s | 10,704 s | 1131,4 / 804,0 MB |

### (b) Parágrafo

> Para situar a ferramenta na literatura, implementou-se o Clustered Simple Cell Mapping (Gyebrószki e Csernák, 2017), que resolve o SCM em regiões independentes e une as soluções reprocessando apenas as bacias do sumidouro. Sobre o mesmo mapa, o CSCM reproduziu exatamente as bacias do SCM proposto (concordância de 100% nos quatro casos e em k = 1, 2 e 4 regiões). O custo foi equivalente: no Helmholtz-Duffing 1000×1111, 11,1 s com quatro regiões contra 10,7 s do SCM com quatro partições, e a junção respondeu por 3,6% do tempo. A paralelização por partição do SCM obtém, portanto, o mesmo ganho do CSCM com menor uso de memória (cerca de 30% a menos), sem exigir a etapa de junção.

---

## 6. Arquivos

**Criados em `ZZ - Extra/`:**
- `cscm.jl`, `lit_cscm.jl` e `lit_cscm_k4_diag.jl`: scripts;
- `lit_cscm.log` e `lit_cscm_k4_diag.log`: logs;
- `lit_cscm_hd_200x222_k4.png`: figura;
- `historico_cscm.md`: este documento.

**Nenhum arquivo existente foi alterado.** O PDF do artigo continua só em `Downloads/` e não foi copiado.
