# Comparação pontual com a literatura: Clustered SCM (Gyebrószki & Csernák, 2017)
# × SCM do projeto × PoliBoA original. Não altera nenhum arquivo do repositório.
#
#   - CSCM: k regiões ao longo de x2, uma tarefa por região (Threads.@spawn), junção
#     sequencial; t_total = max(t_regiões) + t_junção, como na Seção 4.2 do artigo.
#   - SCM: build_scmap_parallel com k partições + detecção serial (find_attractors_from_scm).
#   - Protocolo da M5: aquecimento + 3 repetições, 1 thread por região/partição.
#
# Rodar da raiz do repositório:  julia -t 4 "ZZ - Extra/lit_cscm.jl" > "ZZ - Extra/lit_cscm.log"

using Accessors
using DifferentialEquations
using Plots
using PlotThemes
using Plots.PlotMeasures
using LaTeXStrings
using Printf
using Colors
using Statistics
using ProgressMeter

const REPO = joinpath(@__DIR__, "..")
include(joinpath(REPO, "desenvolvimento_scm", "structures.jl"))
include(joinpath(REPO, "desenvolvimento_scm", "utils.jl"))
include(joinpath(REPO, "desenvolvimento_scm", "milestone1.jl"))
include(joinpath(REPO, "desenvolvimento_scm", "milestone2.jl"))
include(joinpath(REPO, "desenvolvimento_scm", "milestone4.jl"))
include(joinpath(REPO, "desenvolvimento_scm", "milestone5.jl"))
include(joinpath(REPO, "desenvolvimento_scm", "poliboa_original.jl"))
include(joinpath(@__DIR__, "cscm.jl"))

# Sistemas (mesmas configurações dos make_*_bp da M5)
function helmholtz_duffing!(du, u, (a,b,c,d,e,ω), t)
    du[1] = u[2]
    du[2] = -a*u[2] - b*u[1] - c*u[1]^2 - d*u[1]^3 + e*sin(ω*t)
end

function spring_column!(dx, x, (c, p, alpha, q, q1, omega), t)
    dx[1] = x[2]
    dx[2] = -c * x[2] + p * sin(x[1]) - (1 - 1 / sqrt(1 + alpha * sin(x[1])) - (q + q1 * sin(omega * t))) * cos(x[1])
end

function pendulum!(dx, x, (c, F, Ω), t)
    dx[1] = x[2]
    dx[2] = -c * x[2] - sin(x[1]) + F * cos(Ω * t)
end

make_helmduff_bp(divs; threads=1) = BasinProblem(helmholtz_duffing!, [0.1, -1.2, -0.3, 2.0, 0.077, 1.17], 2*pi/1.17, 10, 1000, 20, 80,
    BasinRegion([[-1.2, 1.5], [-1.5, 1.5]], [divs, floor(Int64, (3.0/2.7) * divs)], [false, false], [[-2.0, 2.5], [-2.0, 2.0]]), threads)
make_spring_column_bp(divs; threads=1) = BasinProblem(spring_column!, [0.01, 0.05, 0.8, 0.01, 0.05, 0.0], 7.853981634, 100, 1000, 20, 80,
    BasinRegion([[-3.14, 3.14], [-1.3, 1.3]], [divs, divs], [true, false], [[-3.14, 3.14], [-2.0, 2.0]]), threads)
make_pendulum_bp(divs; threads=1) = BasinProblem(pendulum!, [0.5, 1.07, 2/3], 2*pi/(2/3), 10, 1000, 20, 80,
    BasinRegion([[-pi, pi], [-3.0, 3.0]], [divs, divs], [true, false], [[-pi, pi], [-5.0, 5.0]]), threads)

# Visualização (cópia do plotbasins dos testes), com as fronteiras entre regiões
function plotbasins(result::BasinResult)
    theme(:juno)
    colors = [colorant"black", colorant"white", colorant"red",
    colorant"yellow", colorant"blue", colorant"green",
    colorant"cyan", colorant"purple", colorant"brown",
    colorant"pink", colorant"aquamarine4", colorant"goldenrod",
    colorant"ivory4", colorant"salmon2", colorant"midnightblue",
    colorant"magenta", colorant"rosybrown4", colorant"teal"]
    x1 = collect(LinRange(result.region.range[1][1], result.region.range[1][2], result.region.elements[1]))
    x2 = collect(LinRange(result.region.range[2][1], result.region.range[2][2], result.region.elements[2]))
    basin = transpose(reshape(result.cells,(result.region.elements[1], result.region.elements[2])))
    colorgrid = map(c -> colors[c + 2], basin)
    xformatter(x) = string(round(x, digits=2))
    yformatter(y) = string(round(y, digits=2))
    plt = heatmap(x1, x2, colorgrid, size = (1100, 900), legend = :false, left_margin = [5mm 0mm],
        tickfontsize = 18, framestyle = :box, xformatter = xformatter, yformatter = yformatter,
        yflip=false, aspect_ratio = :none)
    for attr in result.attractors
        u1 = map(u -> u[1], attr.points)
        u2 = map(u -> u[2], attr.points)
        plot!(plt, u1, u2, seriestype = :scatter, markershape = :cross, markercolor = :white, markersize = 16, legend = false)
    end
    xlabel!(L"x_1(0)", xguidefontsize = 18)
    ylabel!(L"x_2(0)", yguidefontsize = 18)
    return plt
end

function region_boundaries(bp, k)
    r = bp.region
    h2 = (r.range[2][2] - r.range[2][1]) / r.elements[2]
    return [r.range[2][1] + (last_row) * h2 for (first_row, last_row, cells) in cscm_row_blocks(bp, k)[1:end-1]]
end

ms(v) = @sprintf("%.3f ± %.3f", mean(v), length(v) > 1 ? std(v) : 0.0)

const SUMMARY = []

function run_system(label, make_bp, divs; ks=(1, 2, 4), trials=3, figure=nothing)
    bp1 = make_bp(divs)
    grid_str = join(bp1.region.elements, "×")
    println("\n" * "▓" ^ 70)
    println("▓  $label  ·  grid $grid_str")
    println("▓" ^ 70)

    # Referências: SCM serial (build_scmap) e PoliBoA original, 1 thread
    t_ser = @elapsed scm_serial = build_scmap(bp1)
    r_serial = find_attractors_from_scm(scm_serial, bp1)
    t_og = @elapsed r_og = populate_basins(bp1)
    @printf("  Referência SCM serial: %d atratores, %.2f s | PoliBoA original: %d atratores, %.2f s\n",
        length(r_serial.attractors), t_ser, length(r_og.attractors), t_og)
    @printf("  SCM serial × original: %.4f\n", compare_basins(r_serial, r_og))

    for k in ks
        bpk = make_bp(divs; threads=k)

        # CSCM: aquecimento + repetições
        cscm(bp1, k)
        t_reg = Float64[]; t_join = Float64[]; t_fin = Float64[]; t_wall = Float64[]; bytes = Int64[]
        local res, info
        for _ in 1:trials
            GC.gc()
            stats = @timed cscm(bp1, k)
            res, info = stats.value
            push!(t_reg, maximum(info.t_regions)); push!(t_join, info.t_join); push!(t_fin, info.t_final)
            push!(t_wall, stats.time); push!(bytes, stats.bytes)
        end
        t_total = t_reg .+ t_join

        # SCM do projeto: k partições + detecção serial
        run_scm() = begin
            tm = @elapsed s = build_scmap_parallel(bpk)
            td = @elapsed r = find_attractors_from_scm(s, bpk)
            (s, r, tm, td)
        end
        run_scm()
        s_map = Float64[]; s_det = Float64[]; s_tot = Float64[]; s_bytes = Int64[]
        local scm_k, r_k
        for _ in 1:trials
            GC.gc()
            stats = @timed run_scm()
            scm_k, r_k, tm, td = stats.value
            push!(s_map, tm); push!(s_det, td); push!(s_tot, stats.time); push!(s_bytes, stats.bytes)
        end

        # Verificação: o SCM sobre o MESMO mapa do CSCM tem que dar as mesmas bacias
        scm_same = SimpleCellMap(bp1.region); scm_same.target .= info.target
        r_same = find_attractors_from_scm(scm_same, bp1)
        n_diff = count(info.target .!= scm_serial.target)

        m_same = compare_basins(res, r_same)
        m_ser = compare_basins(res, r_serial)
        m_k = compare_basins(res, r_k)
        m_og = compare_basins(res, r_og)

        println("\n  ── k = $k regiões ──")
        @printf("  CSCM: t_regiões %s s (máx) | t_junção %s s | t_final (rótulos + agrupamento) %s s\n", ms(t_reg), ms(t_join), ms(t_fin))
        @printf("        t_total = máx(t_regiões) + t_junção = %s s | tempo real (regiões em paralelo) %s s | memória %.1f MB\n",
            ms(t_total), ms(t_wall), mean(bytes) / 1e6)
        @printf("        t de cada região (última repetição): %s s\n", join([@sprintf("%.3f", t) for t in info.t_regions], " / "))
        @printf("        atratores %d | grupos novos na Etapa 2: %d | árvores de células: %d\n",
            length(res.attractors), info.new_groups, info.n_trees)
        @printf("  SCM (%d partições): mapa %s s | detecção %s s | total %s s | memória %.1f MB | atratores %d\n",
            k, ms(s_map), ms(s_det), ms(s_tot), mean(s_bytes) / 1e6, length(r_k.attractors))
        @printf("  Concordância: CSCM × SCM mesmo mapa %.4f | CSCM × SCM serial %.4f | CSCM × SCM %d partições %.4f | CSCM × original %.4f\n",
            m_same, m_ser, k, m_k, m_og)
        @printf("  Destinos do mapa do CSCM diferentes do mapa serial: %d de %d (%.2f%%)\n",
            n_diff, length(info.target), 100 * n_diff / length(info.target))

        push!(SUMMARY, (label = label, grid = grid_str, k = k, attr = length(res.attractors), new = info.new_groups,
            m_same = m_same, m_ser = m_ser, m_og = m_og, t_total = mean(t_total), t_wall = mean(t_wall),
            t_scm = mean(s_tot), mem_cscm = mean(bytes) / 1e6, mem_scm = mean(s_bytes) / 1e6))

        if figure !== nothing && k == figure.k
            plt = plotbasins(res)
            hline!(plt, region_boundaries(bp1, k), color = :white, linestyle = :dash, linewidth = 2, legend = false)
            plot!(plt, dpi = 300)
            savefig(plt, joinpath(@__DIR__, figure.name))
            println("  Figura: ", figure.name)
        end
    end
end

println("CSCM × SCM × PoliBoA original — Threads.nthreads() = ", Threads.nthreads())

run_system("Helmholtz-Duffing", make_helmduff_bp, 200; figure = (k = 4, name = "lit_cscm_hd_200x222_k4.png"))
run_system("Pêndulo forçado", make_pendulum_bp, 200)
run_system("Spring Column", make_spring_column_bp, 200)
run_system("Helmholtz-Duffing", make_helmduff_bp, 1000)

println("\n" * "=" ^ 150)
println("RESUMO")
println("=" ^ 150)
@printf("  %-18s %-10s %2s | %9s %6s | %10s %10s %10s | %12s %12s %12s | %10s %10s\n",
    "Sistema", "Grid", "k", "Atratores", "Novos", "×SCM mapa", "×SCM ser.", "×Original",
    "t_total CSCM", "t_real CSCM", "t SCM", "Mem CSCM", "Mem SCM")
println("-" ^ 150)
for s in SUMMARY
    @printf("  %-18s %-10s %2d | %9d %6d | %10.4f %10.4f %10.4f | %10.3f s %10.3f s %10.3f s | %7.1f MB %7.1f MB\n",
        s.label, s.grid, s.k, s.attr, s.new, s.m_same, s.m_ser, s.m_og, s.t_total, s.t_wall, s.t_scm, s.mem_cscm, s.mem_scm)
end
println("=" ^ 150)
println("Done.")
