using LinearAlgebra, Serialization, DelimitedFiles, Printf
function spectral_response(hz, values, pin, pout, eta)
    den = (1 + eta * im) * values .- (2pi * hz)^2
    ai = -(2pi * hz)^2 * sum(pin ./ den)
    ao = -(2pi * hz)^2 * sum(pout ./ den)
    (ai, ao, 20log10(abs(ao / ai)), rad2deg(angle(ao / ai)))
end

function default_solid_levels(;
    study_dir = @__DIR__,
    root = raw"D:\Logiciels\labyrinth_gbms_work\refinement",
)
    levels = [
        (174498, joinpath(study_dir, "results", "guided_174498")),
        (311368, joinpath(root, "guided_311368")),
        (469737, joinpath(root, "guided_469737")),
    ]
    plateinfo = joinpath(root, "mesh_h2_plate2p8", "nodes.txt")
    isfile(plateinfo) && push!(
        levels,
        (parse(Int, strip(read(plateinfo, String))), joinpath(root, "guided_plate_refined")),
    )
    return levels
end

function evaluate_solid_convergence(;
    levels = default_solid_levels(),
    frequencies = 20.0:0.5:2000.0,
    loss_factor = nothing,
)
    for (nodes, path) in levels
        isfile(joinpath(path, "reduced.jls")) || continue
        nodes == 174498 || isfile(joinpath(path, "basis_converged.txt")) || continue
        r = deserialize(joinpath(path, "reduced.jls"))
        eta =
            isnothing(loss_factor) ? (hasproperty(r, :loss_factor) ? r.loss_factor : 0.1) :
            loss_factor
        e = eigen(Symmetric(r.Kr), Symmetric(r.Mr))
        pin = (transpose(r.cir)*e.vectors)[:] .* (e.vectors' * r.fr)
        pout = (transpose(r.cor)*e.vectors)[:] .* (e.vectors' * r.fr)
        old = readdlm(joinpath(path, "transfer.csv"), ',', Float64; skipstart = 1)
        err = 0.0
        for row in eachrow(old)
            err = max(err, abs(spectral_response(row[1], e.values, pin, pout, eta)[3] - row[6]))
        end
        err < 1e-5 || error("Spectral response check failed: $nodes / $err dB")
        open(joinpath(path, "transfer_dense.csv"), "w") do io
            println(io, "frequency_Hz,ain_real,ain_imag,aout_real,aout_imag,TF_dB,phase_deg")
            for hz in frequencies
                ai, ao, db, phase = spectral_response(hz, e.values, pin, pout, eta)
                println(io, join([hz, real(ai), imag(ai), real(ao), imag(ao), db, phase], ','))
            end
        end
        println("$nodes frequency grid: $frequencies; max spectral check error=$err dB")
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    BLAS.set_num_threads(2)
    evaluate_solid_convergence()
end
