# Por que o CSCM (k = 4) dá 5 atratores no HD 1000×1111?
using Accessors, DifferentialEquations, Printf, Statistics, ProgressMeter
const REPO = joinpath(@__DIR__, "..")
for f in ("structures.jl", "utils.jl", "milestone1.jl", "milestone2.jl", "milestone4.jl", "milestone5.jl")
    include(joinpath(REPO, "desenvolvimento_scm", f))
end
include(joinpath(@__DIR__, "cscm.jl"))
helmholtz_duffing!(du, u, (a,b,c,d,e,ω), t) = (du[1] = u[2]; du[2] = -a*u[2] - b*u[1] - c*u[1]^2 - d*u[1]^3 + e*sin(ω*t))
bp = BasinProblem(helmholtz_duffing!, [0.1, -1.2, -0.3, 2.0, 0.077, 1.17], 2*pi/1.17, 10, 1000, 20, 80,
    BasinRegion([[-1.2, 1.5], [-1.5, 1.5]], [1000, 1111], [false, false], [[-2.0, 2.5], [-2.0, 2.0]]), 1)
res, info = cscm(bp, 4)
res_nm, _ = cscm(bp, 4; merge=false)
N = length(res.cells)
@printf("CSCM k=4: %d atratores com agrupamento, %d sem agrupamento\n", length(res.attractors), length(res_nm.attractors))
println("Blocos de linhas: ", [(b[1], b[2]) for b in cscm_row_blocks(bp, 4)])
for a in res.attractors
    cells = [get_cell_number(p, bp.region) for p in a.points]
    final = continuous_trajectory_cell(a.points[1], bp)
    @printf("  #%d: %2d células, bacia %.4f | 1º ponto (%.5f, %.5f) | trajetória contínua termina na célula %d (bacia %d) | linha(s) %s\n",
        a.number, length(a.points), count(==(a.number), res.cells) / N, a.points[1][1], a.points[1][2],
        final, final > 0 ? res.cells[final] : -9, string(unique([div(c - 1, 1000) + 1 for c in cells])))
end
