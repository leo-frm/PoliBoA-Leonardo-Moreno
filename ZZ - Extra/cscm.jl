# Clustered Simple Cell Mapping (CSCM), Gyebrószki & Csernák (2017),
# Commun. Nonlinear Sci. Numer. Simulat. 42, 607–622.
#
# Implementado a partir das Seções 1.1, 2 (Algoritmos 3–7) e 3.1 do artigo, para a
# comparação pontual com o SCM do projeto. Depende dos arquivos do SCM, que devem
# ser incluídos antes (structures.jl, utils.jl, milestone2.jl, milestone4.jl):
#   - process_cell_range (milestone4.jl) constrói o mapa de cada região, sem alteração;
#   - find_attractors_from_scm_region é uma CÓPIA de find_attractors_from_scm
#     (milestone2.jl) sem a análise de agrupamento final, que o CSCM não tem;
#   - merge_clustered_attractors! (milestone2.jl) é aplicado opcionalmente ao
#     resultado final da junção, sem alteração.
#
# Escolhas de implementação (registradas também em historico_cscm.md):
#   - as regiões são blocos contíguos de linhas ao longo de x2 (não cíclico);
#   - o destino de cada célula é guardado em índice GLOBAL durante a construção da
#     região e reaproveitado na junção, sem reintegrar (Alg. 5, linha 44);
#   - os grupos recebem números globais únicos (0 = sumidouro), o que torna o cmid
#     do artigo desnecessário: as linhas 22–27 e 33–39 do Alg. 5 viram um único caso
#     ("célula já processada → herda o grupo dela");
#   - os números de passo (step numbers) não são calculados: o resultado usado é só
#     a partição em bacias (BasinResult), igual à do SCM do projeto.

const UNTOUCHED = UInt8(0)
const UNDER_PROCESSING = UInt8(1)
const PROCESSED = UInt8(2)

# Árvore de células (Seção 2.2): sequência de células que sai da sua região e entra
# numa célula da bacia do sumidouro da outra solução. image é essa célula de destino.
mutable struct CellTree
    cells :: Vector{Int64} #Células da árvore (índices globais)
    image :: Int64 #Célula da outra solução onde a árvore desemboca
end

# Estado da junção, com arranjos sobre o índice global das células
mutable struct CscmState
    target :: Vector{Int64} #Destino global de cada célula (-1 fora da região de análise)
    group :: Vector{Int64} #Grupo de cada célula; 0 = bacia do sumidouro da solução atual
    state :: Vector{UInt8} #untouched / under_processing / processed (Seção 2)
    tree_of :: Vector{Int64} #Árvore a que a célula pertence durante a junção
    next_group :: Int64 #Próximo número de grupo livre
    cycles :: Dict{Int64, Tuple{Vector{Int64}, AttractorType}} #Células periódicas de cada grupo
    new_groups :: Int64 #Grupos novos criados na Etapa 2 (atratores na fronteira)
end

# Divide as linhas de x2 em k blocos contíguos, o mais iguais possível.
# Devolve, para cada bloco, (primeira linha, última linha, faixa de células global).
function cscm_row_blocks(bp::BasinProblem, k::Int)
    n1, n2 = bp.region.elements
    edges = [round(Int, j * n2 / k) for j in 0:k]
    return [(edges[r] + 1, edges[r + 1], (edges[r] * n1 + 1):(edges[r + 1] * n1)) for r in 1:k]
end

# Sub-problema de uma região: mesma dinâmica, faixa de x2 restrita às linhas do bloco
function cscm_sub_problem(bp::BasinProblem, first_row::Int, last_row::Int)
    r = bp.region
    h2 = (r.range[2][2] - r.range[2][1]) / r.elements[2]
    sub_region = BasinRegion(
        [r.range[1], [r.range[2][1] + (first_row - 1) * h2, r.range[2][1] + last_row * h2]],
        [r.elements[1], last_row - first_row + 1],
        r.is_cyclic,
        r.extended_range,
    )
    return BasinProblem(bp.f, bp.params, bp.period, bp.transient_cycles, bp.maximum_cycles,
        bp.maximum_extended_cycles, bp.attractor_tolerance, sub_region, 1)
end

# CÓPIA de find_attractors_from_scm (milestone2.jl), com duas diferenças:
#   1. sem merge_clustered_attractors! no final (o CSCM não tem agrupamento);
#   2. devolve as células de cada atrator (índices locais) em vez de objetos Attractor,
#      para que possam ser renumeradas no índice global.
function find_attractors_from_scm_region(scm::SimpleCellMap, bp::BasinProblem)
    grid = zeros(Int64, Tuple(bp.region.elements))
    cycles = Tuple{Vector{Int64}, AttractorType}[]
    next_attractor_id = 1
    total_cells = prod(bp.region.elements)

    for start_cell in 1:total_cells
        if grid[start_cell] != 0
            continue
        end

        trajectory = Int64[]
        attractor_candidate_cells = Int64[]
        current = start_cell
        max_steps = bp.maximum_cycles
        found = false

        for step in 1:max_steps
            push!(trajectory, current)

            if grid[current] != 0
                attractor_id = grid[current]
                for c in trajectory
                    grid[c] = attractor_id
                end
                found = true
                break
            end

            next_cell = scm.target[current]

            # Destino fora da região: a trajetória pertence à bacia do sumidouro
            if next_cell < 0
                foreach(c -> grid[c] = -1, trajectory)
                found = true
                break
            end

            occurrences = count(==(next_cell), trajectory)

            if occurrences == bp.attractor_tolerance
                push!(attractor_candidate_cells, next_cell)
            elseif occurrences > bp.attractor_tolerance
                attractor_type = length(attractor_candidate_cells) < 20 ? regular : quasi_periodic
                push!(cycles, (copy(attractor_candidate_cells), attractor_type))
                foreach(c -> grid[c] = next_attractor_id, trajectory)
                next_attractor_id += 1
                found = true
                break
            end

            current = next_cell
        end

        if !found && length(trajectory) > 0 && grid[trajectory[1]] == 0
            half = ceil(Int64, length(trajectory) / 2)
            foreach(c -> grid[c] = next_attractor_id, trajectory)
            push!(cycles, (trajectory[half:end], quasi_periodic))
            next_attractor_id += 1
        end
    end

    return grid, cycles
end

# Solução SCM completa de uma região: mapa (process_cell_range, com o próprio
# integrador) e detecção com sumidouro próprio. Devolve os destinos globais da faixa,
# a grade local de grupos e as células periódicas de cada grupo local.
function cscm_region_solution(bp::BasinProblem, block)
    first_row, last_row, cells = block
    offset = first(cells) - 1
    n_local = length(cells)

    # Mapa: destinos em índice global (sem alterar o SCM)
    scm_global = process_cell_range(cells, bp)
    target = scm_global.target[cells]

    # Mapa local: destino fora da faixa → sumidouro da região (-1)
    sub_bp = cscm_sub_problem(bp, first_row, last_row)
    scm_local = SimpleCellMap(sub_bp.region)
    for i in 1:n_local
        t = target[i]
        scm_local.target[i] = (offset < t <= offset + n_local) ? t - offset : -1
    end

    grid, cycles = find_attractors_from_scm_region(scm_local, sub_bp)
    return (cells = cells, target = target, grid = vec(grid),
            cycles = [(c .+ offset, kind) for (c, kind) in cycles])
end

# Etapa 1 da junção (Alg. 5): percorre as sequências da bacia do sumidouro da
# solução X. Cada sequência termina num destino conhecido (grupo > 0 ou sumidouro
# reduzido) ou vira uma árvore de células pendente (Caso 2).
function cscm_stage1!(st::CscmState, trees::Vector{CellTree}, X::UnitRange{Int64}, Y::UnitRange{Int64})
    seq = Int64[]
    for z0 in X
        if st.group[z0] != 0 || st.state[z0] != UNTOUCHED
            continue
        end

        empty!(seq)
        push!(seq, z0)
        z = z0
        while true
            img = st.target[z]

            if img in X
                if st.state[img] == UNDER_PROCESSING
                    # Encosta numa árvore já formada: a sequência é anexada a ela
                    t = st.tree_of[img]
                    for c in seq
                        st.state[c] = UNDER_PROCESSING
                        st.tree_of[c] = t
                    end
                    append!(trees[t].cells, seq)
                    break
                elseif st.state[img] == PROCESSED
                    # Encosta numa célula já resolvida nesta etapa: herda o grupo dela
                    # (grupo > 0 da outra solução, Caso 1.b, ou 0 = sumidouro reduzido)
                    g = st.group[img]
                    for c in seq
                        st.group[c] = g
                        st.state[c] = PROCESSED
                    end
                    break
                else
                    # Célula ainda não examinada da mesma bacia do sumidouro: continua
                    push!(seq, img)
                    z = img
                    length(seq) > length(X) && error("CSCM: ciclo dentro da bacia do sumidouro")
                end
            else
                if img in Y
                    if st.group[img] != 0
                        # Entra na outra solução numa célula de grupo > 0 (Caso 1.b)
                        g = st.group[img]
                        for c in seq
                            st.group[c] = g
                            st.state[c] = PROCESSED
                        end
                    else
                        # Entra na bacia do sumidouro da outra solução (Caso 2): árvore pendente
                        push!(trees, CellTree(copy(seq), img))
                        t = length(trees)
                        for c in seq
                            st.state[c] = UNDER_PROCESSING
                            st.tree_of[c] = t
                        end
                    end
                else
                    # Sai das duas regiões: sumidouro reduzido (Caso 1.a), grupo continua 0
                    for c in seq
                        st.state[c] = PROCESSED
                    end
                end
                break
            end
        end
    end
end

# Ciclo exato a partir de uma célula: segue o mapa até repetir uma célula
function cscm_cycle_from(st::CscmState, start::Int64)
    seen = Dict{Int64, Int64}()
    path = Int64[]
    c = start
    while !haskey(seen, c)
        seen[c] = length(path) + 1
        push!(path, c)
        c = st.target[c]
    end
    return path[seen[c]:end]
end

# Etapa 2 da junção (Alg. 6): o SCM aplicado às árvores de células. Uma sequência
# de árvores termina num destino conhecido ou fecha um ciclo, que é um grupo
# periódico NOVO, na fronteira entre as regiões.
function cscm_stage2!(st::CscmState, trees::Vector{CellTree})
    tree_state = fill(UNTOUCHED, length(trees))
    tree_group = zeros(Int64, length(trees))
    tree_seq = Int64[]

    function assign!(g)
        for t in tree_seq
            for c in trees[t].cells
                st.group[c] = g
                st.state[c] = PROCESSED
            end
            tree_state[t] = PROCESSED
            tree_group[t] = g
        end
    end

    for i in eachindex(trees)
        tree_state[i] != UNTOUCHED && continue

        empty!(tree_seq)
        push!(tree_seq, i)
        tree_state[i] = UNDER_PROCESSING
        current = i
        while true
            img = trees[current].image
            if st.state[img] == PROCESSED
                # A imagem é uma célula resolvida (na Etapa 1 ou numa árvore já processada)
                assign!(st.group[img])
                break
            end

            t = st.tree_of[img]
            if tree_state[t] == PROCESSED
                assign!(tree_group[t])
                break
            elseif tree_state[t] == UNDER_PROCESSING
                # A sequência de árvores fecha um ciclo: novo grupo periódico
                g = st.next_group
                st.next_group += 1
                cycle = cscm_cycle_from(st, img)
                st.cycles[g] = (cycle, length(cycle) < 20 ? regular : quasi_periodic)
                st.new_groups += 1
                assign!(g)
                break
            else
                push!(tree_seq, t)
                tree_state[t] = UNDER_PROCESSING
                current = t
            end
        end
    end
end

# Junção de duas soluções (Alg. 7): A é o cluster já formado, B a região nova
function cscm_join!(st::CscmState, A::UnitRange{Int64}, B::UnitRange{Int64})
    # Pré-processamento (Algs. 3 e 4): a bacia do sumidouro de cada solução volta a untouched
    for c in A
        st.state[c] = st.group[c] == 0 ? UNTOUCHED : PROCESSED
    end
    for c in B
        st.state[c] = st.group[c] == 0 ? UNTOUCHED : PROCESSED
    end

    trees = CellTree[]
    cscm_stage1!(st, trees, A, B)
    cscm_stage1!(st, trees, B, A)
    cscm_stage2!(st, trees)
    return length(trees)
end

# BasinResult do cluster final: grupo 0 (sumidouro reduzido) vira -1 e os grupos são
# renumerados 1..n. Opcionalmente aplica a análise de agrupamento do SCM (Hsu §8.2).
function cscm_result(st::CscmState, bp::BasinProblem; merge::Bool = true)
    gids = sort(unique(filter(>(0), st.group)))
    number = Dict(g => k for (k, g) in enumerate(gids))
    grid = reshape([g == 0 ? -1 : number[g] for g in st.group], Tuple(bp.region.elements))

    attractors = Attractor[]
    for g in gids
        cells, kind = st.cycles[g]
        push!(attractors, make_attractor_from_cells(cells, number = number[g], type = kind, region = bp.region))
    end

    if merge
        attractors = merge_clustered_attractors!(grid, attractors, bp)
    end
    return BasinResult(grid, attractors, bp.region)
end

"""
    cscm(bp, k; parallel=true, merge=true) -> (result, info)

Clustered SCM com k regiões ao longo de x2: resolve cada região (em paralelo, uma
tarefa por região) e junta as soluções uma por vez, como no artigo. info traz os
tempos de cada região, da junção e da etapa final, o mapa global montado e o número
de grupos novos criados na Etapa 2.
"""
function cscm(bp::BasinProblem, k::Int; parallel::Bool = true, merge::Bool = true)
    blocks = cscm_row_blocks(bp, k)

    solve_region(block) = (t = @elapsed s = cscm_region_solution(bp, block); (s, t))
    if parallel
        tasks = [Threads.@spawn solve_region(b) for b in blocks]
        outs = fetch.(tasks)
    else
        outs = [solve_region(b) for b in blocks]
    end
    sols = first.(outs)
    t_regions = last.(outs)

    t_join = @elapsed begin
        N = prod(bp.region.elements)
        st = CscmState(zeros(Int64, N), zeros(Int64, N), fill(PROCESSED, N), zeros(Int64, N),
            1, Dict{Int64, Tuple{Vector{Int64}, AttractorType}}(), 0)

        # Monta os arranjos globais a partir das soluções das regiões
        for s in sols
            local_to_global = Dict{Int64, Int64}()
            for (j, (cells, kind)) in enumerate(s.cycles)
                local_to_global[j] = st.next_group
                st.cycles[st.next_group] = (cells, kind)
                st.next_group += 1
            end
            for (i, c) in enumerate(s.cells)
                st.target[c] = s.target[i]
                st.group[c] = s.grid[i] == -1 ? 0 : local_to_global[s.grid[i]]
            end
        end

        # Junção sequencial: cluster (regiões 1..r-1) + região r
        n_trees = 0
        for r in 2:k
            A = first(blocks[1][3]):last(blocks[r - 1][3])
            n_trees += cscm_join!(st, A, blocks[r][3])
        end
    end

    t_final = @elapsed result = cscm_result(st, bp; merge = merge)

    return result, (t_regions = t_regions, t_join = t_join, t_final = t_final,
                    target = st.target, new_groups = st.new_groups, n_trees = n_trees)
end
