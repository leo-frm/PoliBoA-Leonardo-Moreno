# PoliBoA — módulos SCM e GCM

Código da pesquisa de Iniciação Científica **"Ferramentas numéricas baseadas no método Cell-to-Cell para a obtenção de bacias de atração em sistemas dinâmicos não-lineares com um grau de liberdade"** (Escola Politécnica da USP).

- **Aluno:** Leonardo Franco Moreno
- **Orientador:** Prof. Dr. Rodrigo Provasi Correia
- **Vigência:** 01/01/2026 a 10/01/2027

O repositório traz dois métodos de solução baseados em *Cell-to-Cell Mapping* para o PoliBoA (Bernardino e Provasi, 2022): o *Simple Cell Mapping* (SCM) e o *Generalized Cell Mapping* (GCM), ambos com construção paralela do mapa. Os dois foram validados contra o PoliBoA original em três sistemas: o oscilador de Helmholtz-Duffing, o Spring-Column e o pêndulo amortecido forçado.

## Apoio

Esta pesquisa foi financiada pela Fundação de Amparo à Pesquisa do Estado de São Paulo (FAPESP), processo nº 2025/11057-0.

As opiniões, hipóteses e conclusões ou recomendações expressas neste material são de responsabilidade do(s) autor(es) e não necessariamente refletem a visão da FAPESP.

## Estrutura

| Pasta | Conteúdo |
|---|---|
| `desenvolvimento_scm/` | Módulo SCM: estruturas (`structures.jl`), utilitários (`utils.jl`), construção do mapa (`milestone1.jl`), detecção de atratores e bacias (`milestone2.jl`), construção paralela (`milestone4.jl`), métricas de comparação (`milestone5.jl`) e os testes de cada etapa (`tests_milestone*.jl`). `poliboa_original.jl` reúne as funções do PoliBoA original usadas como grupo de controle. |
| `desenvolvimento_gcm/` | Módulo GCM, com a mesma organização: mapa probabilístico em formato CSR, análise por cadeia de Markov (Hsu, 1987), construção paralela, métricas e testes. As figuras `gcm_basin_*.png` são saídas dos testes. |
| `ZZ - Poli BoA og/` | PoliBoA original, sem alterações, usado como referência nas comparações. |
| `ZZ - Extra/` | Scripts e logs de validação citados no relatório: pêndulo forçado (`pend_*`), bacia de referência de alta precisão (`pend_diag_bacias.jl`), atratores do pêndulo (`pend_diag_atratores.jl`), comparação com o *Clustered SCM* de Gyebrószki e Csernák, 2017 (`cscm.jl`, `lit_cscm*.jl`) e logs dos testes oficiais (`m1b.log`, `m4b.log`, `m5b.log`). Os testes do pêndulo gravam suas figuras nesta pasta. |

## Requisitos

Julia 1.11 (os resultados do relatório usaram a 1.11.6) com os pacotes:

```julia
using Pkg
Pkg.add(["Accessors", "DifferentialEquations", "ProgressMeter", "Plots", "PlotThemes",
         "LaTeXStrings", "Colors", "DelimitedFiles"])
```

## Como executar

Cada arquivo de teste inclui o que precisa e roda ao ser executado. Rode a partir da pasta do arquivo:

```bash
cd desenvolvimento_scm
julia --threads 4 tests_milestone1.jl   # atratores e bacias (SCM)
julia --threads 4 tests_milestone4.jl   # construção paralela, 1 e 4 threads
julia --threads 4 tests_milestone5.jl   # tempo, memória, speedup e concordância com o PoliBoA

cd ../desenvolvimento_gcm
julia --threads 4 tests_milestone1_gcm.jl
julia --threads 4 tests_milestone4_gcm.jl
julia --threads 4 tests_milestone5_gcm.jl   # inclui o GCM em grid grosseiro frente ao SCM refinado
```

Os scripts de `ZZ - Extra/` rodam do mesmo modo (`julia --threads 4 "ZZ - Extra/lit_cscm.jl"`, por exemplo). Os tempos medidos dependem da máquina; os do relatório foram obtidos em um Intel Core i5-11400F.

## Referências

- Bernardino, J. P. S.; Provasi, R., 2022. Ferramentas numéricas para dinâmica não-linear: obtenção de bacias de atração para sistemas de um grau de liberdade usando processamento paralelo.
- Gyebrószki, G.; Csernák, G., 2017. Clustered Simple Cell Mapping: an extension to the Simple Cell Mapping method. *Communications in Nonlinear Science and Numerical Simulation*, 42, 607–622.
- Hsu, C. S., 1987. *Cell-to-Cell Mapping: A Method of Global Analysis for Nonlinear Systems*. New York: Springer-Verlag.
