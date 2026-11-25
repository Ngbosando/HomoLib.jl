function plot_frf_comparison(output,full,reduced,relative)
    frequencies = full.frequencies
    fig = Figure(size=(1200,760))
    ax = Axis(fig[1,1];xlabel="Frequency [Hz]",ylabel="Mobility [dB re 1 m/s/N]")
    for (result,label,color) in ((full,"FE full",:black),(reduced,"GBMS super-elements",:darkorange))
        mobility = 20log10.(max.(2pi .* frequencies .* abs.(result.response),eps()))
        lines!(ax,frequencies,mobility;label,color)
    end
    Legend(fig[0,1],ax;orientation=:horizontal,framevisible=false)
    error_axis = Axis(fig[2,1];xlabel="Frequency [Hz]",ylabel="Complex FRF relative error [%]")
    lines!(error_axis,frequencies,relative;color=:firebrick)
    save(joinpath(output,"full_vs_gbms_frf_error.png"),fig)
    return nothing
end
