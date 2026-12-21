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

| Caminho | Conteúdo |
|---|---|
| `desenvolvimento_scm/` | Módulo SCM: estruturas (`structures.jl`), utilitários (`utils.jl`), milestones 1, 2, 4 e 5 (`milestone*.jl`), testes (`tests_milestone*.jl`). |
| `desenvolvimento_gcm/` | Módulo GCM, com a mesma organização. |
| `poliboa.jl` | PoliBoA original, sem alterações, usado como referência nos testes de comparação (`tests_milestone5*.jl`). |

As figuras `.png` de cada pasta são as bacias geradas pelos testes.

A numeração segue o plano original de cinco milestones. A milestone 3 (*lazy evaluation*) foi descartada, porque a classificação de todas as células exige o mapa completo, como registrado nos relatórios parcial e final.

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

Os tempos medidos dependem da máquina; os do relatório foram obtidos em um Intel Core i5-11400F.

## Referências

- Bernardino, J. P. S.; Provasi, R., 2022. Ferramentas numéricas para dinâmica não-linear: obtenção de bacias de atração para sistemas de um grau de liberdade usando processamento paralelo.
- Hsu, C. S., 1987. *Cell-to-Cell Mapping: A Method of Global Analysis for Nonlinear Systems*. New York: Springer-Verlag.
