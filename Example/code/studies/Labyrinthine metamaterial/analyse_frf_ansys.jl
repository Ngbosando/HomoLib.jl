using CairoMakie
using Printf

function read_ansys_frf(path)
    rows = NTuple{5,Float64}[]
    for (offset, line) in enumerate(readlines(path)[2:end])
        line_number = offset + 1
        isempty(strip(line)) && continue
        fields = split(line, '\t')
        length(fields) == 5 || error("Ligne $line_number invalide dans $path")
        push!(rows, ntuple(i -> parse(Float64, replace(strip(fields[i]), ',' => '.')), 5))
    end
    return (
        frequency = getindex.(rows, 1),
        amplitude = getindex.(rows, 2),
        phase_deg = getindex.(rows, 3),
        response = complex.(getindex.(rows, 4), getindex.(rows, 5)),
    )
end

"""Rapport complexe OUT/IN sur une grille commune, sans effet de bord."""
function ansys_transmission(frf_in, frf_out)
    length(frf_in.frequency) == length(frf_out.frequency) || error("Tailles IN/OUT differentes")
    isapprox(frf_in.frequency, frf_out.frequency; rtol = 0, atol = 1e-9) ||
        error("Frequences IN/OUT differentes")
    any(iszero, frf_in.response) && error("Une reponse d'entree est nulle")

    frequency = frf_in.frequency
    transfer = frf_out.response ./ frf_in.response
    transfer_amplitude = abs.(transfer)
    transfer_db = 20 .* log10.(transfer_amplitude)
    transfer_phase_deg = rad2deg.(angle.(transfer))

    return (; frequency, transfer, transfer_amplitude, transfer_db, transfer_phase_deg)
end

function analyse_ansys_frf(;
    input_path = joinpath(@__DIR__, "FRF_IN.txt"),
    output_path = joinpath(@__DIR__, "FRF_OUT.txt"),
    output_dir = @__DIR__,
    make_plot = true,
)
    result = ansys_transmission(read_ansys_frf(input_path), read_ansys_frf(output_path))
    (; frequency, transfer, transfer_amplitude, transfer_db, transfer_phase_deg) = result
    mkpath(output_dir)
    output_table = joinpath(output_dir, "FRF_transfer_Y.txt")
    open(output_table, "w") do io
        println(io, "Frequency_Hz\tAmplitude_ratio\tMagnitude_dB\tPhase_deg\tReal\tImaginary")
        for i in eachindex(frequency)
            @printf(
                io,
                "%.10g\t%.10g\t%.10g\t%.10g\t%.10g\t%.10g\n",
                frequency[i],
                transfer_amplitude[i],
                transfer_db[i],
                transfer_phase_deg[i],
                real(transfer[i]),
                imag(transfer[i])
            )
        end
    end

    if make_plot
        fig = Figure(size = (1100, 760))
        ax1 = Axis(
            fig[1, 1],
            xlabel = "Frequence (Hz)",
            ylabel = "20 log10(|Yout / Yin|) (dB)",
            title = "Transmission mecanique suivant Y - ANSYS",
        )
        lines!(ax1, frequency, transfer_db; color = :royalblue, linewidth = 2)
        hlines!(ax1, [0.0]; color = :gray55, linestyle = :dash)
        xlims!(ax1, min(0, first(frequency)), last(frequency))

        ax2 = Axis(fig[2, 1], xlabel = "Frequence (Hz)", ylabel = "Phase OUT - IN (deg)")
        lines!(ax2, frequency, transfer_phase_deg; color = :darkorange, linewidth = 1.5)
        xlims!(ax2, min(0, first(frequency)), last(frequency))
        ylims!(ax2, -180, 180)

        output_figure = joinpath(output_dir, "FRF_transfer_Y.png")
        save(output_figure, fig; px_per_unit = 2)
    end

    step = length(frequency) > 1 ? frequency[2] - frequency[1] : NaN
    imin = argmin(transfer_db)
    @printf("Nombre de frequences : %d\n", length(frequency))
    @printf("Plage : %.6g a %.6g Hz ; pas : %.6g Hz\n", first(frequency), last(frequency), step)
    @printf("Minimum : %.3f dB a %.6g Hz\n", transfer_db[imin], frequency[imin])
    println("Tableau : $output_table")
    make_plot && println("Figure  : $(joinpath(output_dir,"FRF_transfer_Y.png"))")

    return result
end

if abspath(PROGRAM_FILE) == @__FILE__
    analyse_ansys_frf()
end
