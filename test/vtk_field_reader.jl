module VTKFieldReader
using WriteVTK
const LX = WriteVTK.LightXML
const CZ = Base.require(WriteVTK,:CodecZlib)
export vtk_fields

function vtk_fields(path)
    prefix,payload = open(path) do io
        header = IOBuffer()
        while !eof(io)
            line = readline(io;keep=true)
            write(header,line)
            occursin("<AppendedData",line) && break
        end
        @assert read(io,UInt8) == UInt8('_')
        (String(take!(header)),read(io))
    end
    document = LX.parse_string(prefix*"</AppendedData></VTKFile>")
    root = LX.root(document)
    @assert LX.attribute(root,"header_type") == "UInt64"
    wanted = Set(("Points","reference_position","displacement_display","displacement",
        "displacement_real","displacement_imag","display_deformation_scale",
        "geometry_predeformed","time_s","phase_rad"))
    types = Dict("Float32"=>Float32,"Float64"=>Float64,"Int64"=>Int64)
    result = Dict{String,Any}()
    pending = [root]
    while !isempty(pending)
        element = pop!(pending)
        append!(pending,collect(LX.child_elements(element)))
        LX.name(element) == "DataArray" || continue
        name = LX.attribute(element,"Name")
        name in wanted || continue
        io = IOBuffer(payload)
        seek(io,parse(Int,LX.attribute(element,"offset")))
        n = Int(read(io,UInt64))
        blocksize,lastsize = Int(read(io,UInt64)),Int(read(io,UInt64))
        sizes = [Int(read(io,UInt64)) for _ in 1:n]
        raw = UInt8[]
        for size in sizes
            append!(raw,CZ.transcode(CZ.ZlibDecompressor,read(io,size)))
        end
        @assert length(raw) == (n-1)*blocksize+lastsize
        result[name] = copy(reinterpret(types[LX.attribute(element,"type")],raw))
    end
    LX.free(document)
    return result
end
end
