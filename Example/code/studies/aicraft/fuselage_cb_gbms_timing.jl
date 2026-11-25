# Timing-only comparison of the aircraft fuselage FRF kernel with CB vs GBMS.
#
# This does not run the complete FRF sweep/assembly.  It reuses the aircraft WFE
# cell, times the CB setup, times the extra GBMS/L-CC setup, then times a few
# periodic_dsm calls that are the expensive WFE part used by the FRF script.

using LinearAlgebra
using SparseArrays
using Printf

include(joinpath(@__DIR__, "fuselage_cell.jl"))
using PeriodicStructures
using PeriodicStructures: cms_reduce_cell, gbms_reduce_cell, periodic_dsm

# =============================================================================
# 1. TIMING PARAMETERS AND RUN SETTINGS
# =============================================================================

const ETA = 0.01
const PITCH = 0.4

# =============================================================================
# 2. DOF MAPPING AND REDUCTION CELL
# =============================================================================

function vd6(nodes)
    out = Vector{Int}(undef, 6 * length(nodes))
    k = 1
    for n in nodes
        base = 6 * (n - 1)
        for d in 1:6
            out[k] = base + d
            k += 1
        end
    end
    return out
end

yz_key(nodes, n) = (round(Int, nodes[n, 2] * 1e5), round(Int, nodes[n, 3] * 1e5))

function build_reduction_cell()
    c = build_fuselage_cell()
    cn = c.nodes

    front_by_yz = Dict(yz_key(cn, n) => n for n in c.ind_FRONT)
    back_nodes = collect(c.ind_BACK)
    front_nodes = [front_by_yz[yz_key(cn, n)] for n in back_nodes]

    dL = vd6(back_nodes)
    dR = vd6(front_nodes)
    dI = vd6(c.ind_I)

    nL = length(dL)
    nI = length(dI)
    perm = vcat(dL, dR, dI)

    Kp = sparse(Matrix(c.K)[perm, perm])
    Mp = sparse(Matrix(c.M)[perm, perm])

    master = collect(1:(2 * nL))
    internal = collect((2 * nL + 1):(2 * nL + nI))

    KMM = Kp[master, master]
    MMM = Mp[master, master]
    KMI = Kp[master, internal]
    KIM = Kp[internal, master]
    KII = Kp[internal, internal]
    MMI = Mp[master, internal]
    MIM = Mp[internal, master]
    MII = Mp[internal, internal]

    cell = (
        K = Kp,
        M = Mp,
        dofL = collect(1:nL),
        dofR = collect((nL + 1):(2 * nL)),
        dofI = internal,
        master = master,
        KMM = KMM,
        MMM = MMM,
        KMI = KMI,
        KIM = KIM,
        KII = KII,
        MMI = MMI,
        MIM = MIM,
        MII = MII,
        KII_factor = factorize(KII),
        params = merge(c.params, (L = PITCH,)),
    )

    meta = (
        n_nodes = size(c.nodes, 1),
        n_elements = size(c.elements, 1),
        n_back_nodes = length(back_nodes),
        n_internal_nodes = length(c.ind_I),
        nL = nL,
        nI = nI,
    )

    return cell, meta
end

# =============================================================================
# 3. DAMPED REDUCED CELL AND SIZE METRICS
# =============================================================================

to_complex_mass(A) = ComplexF64.(A)
to_damped_stiffness(A, eta) = (1 + im * eta) .* ComplexF64.(A)

function damped_cell(cell; eta = ETA)
    KII_d = to_damped_stiffness(cell.KII, eta)
    return merge(cell, (
        K = to_damped_stiffness(cell.K, eta),
        M = to_complex_mass(cell.M),
        KMM = to_damped_stiffness(cell.KMM, eta),
        MMM = to_complex_mass(cell.MMM),
        KMI = to_damped_stiffness(cell.KMI, eta),
        KIM = to_damped_stiffness(cell.KIM, eta),
        KII = KII_d,
        MMI = to_complex_mass(cell.MMI),
        MIM = to_complex_mass(cell.MIM),
        MII = to_complex_mass(cell.MII),
        KII_factor = isempty(cell.dofI) ? nothing : factorize(KII_d),
    ))
end

function cell_total_dof(cell)
    return length(cell.master) + length(cell.dofI)
end

# =============================================================================
# 4. DSM TIMING RECORDS
# =============================================================================

function time_periodic_dsm(label, cell, setup_total_s, setup_cb_s, setup_lcc_s,
                           freqs, ncells, nrepeat, condtol, warmup)
    dcell = damped_cell(cell)
    rows = NamedTuple[]

    if warmup
        periodic_dsm(dcell, 2pi * first(freqs), ncells;
                     symmetry = nothing, cond_tol = condtol)
    end

    for f in freqs
        times = Float64[]
        dsm_size = 0
        for _ in 1:nrepeat
            GC.gc()
            local D
            t = @elapsed D = periodic_dsm(dcell, 2pi * f, ncells;
                                          symmetry = nothing, cond_tol = condtol)
            push!(times, t)
            dsm_size = size(D, 1)
        end

        push!(rows, (
            case = label,
            frequency_Hz = f,
            n_cells = ncells,
            setup_total_s = setup_total_s,
            setup_cb_s = setup_cb_s,
            setup_lcc_s = setup_lcc_s,
            n_left = length(cell.dofL),
            n_boundary = length(cell.master),
            n_internal = length(cell.dofI),
            n_total = cell_total_dof(cell),
            dsm_size = dsm_size,
            dsm_time_min_s = minimum(times),
            dsm_time_mean_s = sum(times) / length(times),
            nrepeat = nrepeat,
        ))
    end

    return rows
end

function setup_row(label, cell, setup_total_s, setup_cb_s, setup_lcc_s)
    return (
        case = label,
        frequency_Hz = NaN,
        n_cells = 0,
        setup_total_s = setup_total_s,
        setup_cb_s = setup_cb_s,
        setup_lcc_s = setup_lcc_s,
        n_left = length(cell.dofL),
        n_boundary = length(cell.master),
        n_internal = length(cell.dofI),
        n_total = cell_total_dof(cell),
        dsm_size = 0,
        dsm_time_min_s = NaN,
        dsm_time_mean_s = NaN,
        nrepeat = 0,
    )
end

# =============================================================================
# 5. TIMING REPORT SERIALIZATION
# =============================================================================

function csv_value(x::AbstractString)
    return "\"" * replace(x, "\"" => "\"\"") * "\""
end

function csv_value(x::Real)
    return isfinite(x) ? @sprintf("%.10g", x) : string(x)
end

csv_value(x) = string(x)

function write_csv(path, rows)
    cols = (
        :case,
        :frequency_Hz,
        :n_cells,
        :setup_total_s,
        :setup_cb_s,
        :setup_lcc_s,
        :n_left,
        :n_boundary,
        :n_internal,
        :n_total,
        :dsm_size,
        :dsm_time_min_s,
        :dsm_time_mean_s,
        :nrepeat,
    )

    open(path, "w") do io
        println(io, join(string.(cols), ","))
        for row in rows
            println(io, join((csv_value(getproperty(row, c)) for c in cols), ","))
        end
    end
end

function row_time(rows, label, f)
    for row in rows
        row.case == label && row.frequency_Hz == f && return row.dsm_time_mean_s
    end
    return NaN
end

# =============================================================================
# 6. TIMING ORCHESTRATION
# =============================================================================

function main(; nfixed_req::Int = 80,
                fmax::Float64 = 200.0,
                nbar::Float64 = 1.5,
                mac::Float64 = 0.6,
                freqs::AbstractVector{<:Real} = [20.0, 100.0, 180.0],
                ncells::Int = 30,
                nrepeat::Int = 1,
                condtol::Float64 = 1e6,
                warmup::Bool = true,
                run_dsm::Bool = true,
                verbose::Bool = false,
                initial_lcc_modes::Union{Nothing,Int} = nothing,
                max_lcc_modes::Union{Nothing,Int} = nothing)
    isempty(freqs) && error("freqs ne peut pas etre vide")

    println("[timing] construction cellule fuselage")
    flush(stdout)
    cell0, meta = build_reduction_cell()
    nfixed = min(nfixed_req, length(cell0.dofI))

    @printf("[timing] cellule: nodes=%d elems=%d nL=%d boundary=%d internal=%d total=%d\n",
            meta.n_nodes, meta.n_elements, length(cell0.dofL), length(cell0.master),
            length(cell0.dofI), cell_total_dof(cell0))
    @printf("[timing] params: nfixed=%d fmax=%.1fHz nbar=%.2f mac=%.2f freqs=%s ncells=%d nrep=%d\n",
            nfixed, fmax, nbar, mac, join(string.(freqs), ";"), ncells, nrepeat)
    flush(stdout)

    cb = nothing
    println("[timing] setup CB")
    flush(stdout)
    GC.gc()
    t_cb = @elapsed cb = cms_reduce_cell(cell0;
                                         nfixed = nfixed,
                                         solver = :auto,
                                         iterative_solver = :arnoldi,
                                         storage = :sparse,
                                         verbose = verbose)
    @printf("[timing] CB: %.3fs | nL=%d boundary=%d internal=%d total=%d\n",
            t_cb, length(cb.cell.dofL), length(cb.cell.master),
            length(cb.cell.dofI), cell_total_dof(cb.cell))
    flush(stdout)

    gbms = nothing
    println("[timing] setup GBMS/L-CC depuis la CB")
    flush(stdout)
    GC.gc()
    t_gbms_extra = @elapsed gbms = gbms_reduce_cell(cell0;
                                                    cb = cb,
                                                    nfixed = nfixed,
                                                    fmax = fmax,
                                                    n_bar = nbar,
                                                    mac_threshold = mac,
                                                    initial_lcc_modes = initial_lcc_modes,
                                                    max_lcc_modes = max_lcc_modes,
                                                    verbose = verbose)

    gbms_total = t_cb + t_gbms_extra
    @printf("[timing] GBMS: extra %.3fs | total avec CB %.3fs | nL=%d boundary=%d internal=%d total=%d\n",
            t_gbms_extra, gbms_total, length(gbms.cell.dofL), length(gbms.cell.master),
            length(gbms.cell.dofI), cell_total_dof(gbms.cell))
    flush(stdout)

    rows = NamedTuple[]
    if run_dsm
        append!(rows, time_periodic_dsm("CB", cb.cell, t_cb, t_cb, 0.0,
                                        freqs, ncells, nrepeat, condtol, warmup))
        append!(rows, time_periodic_dsm("GBMS", gbms.cell, gbms_total, t_cb, t_gbms_extra,
                                        freqs, ncells, nrepeat, condtol, warmup))
    else
        push!(rows, setup_row("CB", cb.cell, t_cb, t_cb, 0.0))
        push!(rows, setup_row("GBMS", gbms.cell, gbms_total, t_cb, t_gbms_extra))
    end

    figdir = joinpath(@__DIR__, "figure", "fig12")
    mkpath(figdir)
    csvpath = joinpath(figdir, "fuselage_cb_gbms_timing.csv")
    write_csv(csvpath, rows)

    println("\ncase    setup(s)  nL   boundary  internal  total")
    @printf("%-6s  %8.3f  %3d  %8d  %8d  %5d\n",
            "CB", t_cb, length(cb.cell.dofL), length(cb.cell.master),
            length(cb.cell.dofI), cell_total_dof(cb.cell))
    @printf("%-6s  %8.3f  %3d  %8d  %8d  %5d\n",
            "GBMS", gbms_total, length(gbms.cell.dofL), length(gbms.cell.master),
            length(gbms.cell.dofI), cell_total_dof(gbms.cell))

    if run_dsm
        println("\nfreq(Hz)  CB_DSM(s)  GBMS_DSM(s)  speedup")
        for f in freqs
            tcb = row_time(rows, "CB", f)
            tgb = row_time(rows, "GBMS", f)
            speed = isfinite(tcb) && isfinite(tgb) && tgb > 0 ? tcb / tgb : NaN
            @printf("%8.2f  %9.4f  %11.4f  %7.2fx\n", f, tcb, tgb, speed)
        end
    else
        println("\n[timing] DSM desactive: run_dsm=false")
    end

    println("\n[timing] CSV -> ", csvpath)
end

main()
