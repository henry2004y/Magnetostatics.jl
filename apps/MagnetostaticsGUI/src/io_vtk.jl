function _xml_esc(s::AbstractString)::String
    io = IOBuffer()
    for ch in s
        if ch == '&'
            write(io, "&amp;")
        elseif ch == '<'
            write(io, "&lt;")
        elseif ch == '>'
            write(io, "&gt;")
        elseif ch == '"'
            write(io, "&quot;")
        else
            write(io, ch)
        end
    end
    return String(take!(io))
end

function write_field_vti(
        path::String,
        scene::TopologyScene,
        dims::NTuple{3, Int} = (25, 25, 25),
    )::Bool
    nx, ny, nz = dims
    (nx >= 2 && ny >= 2 && nz >= 2) || return false
    parent = dirname(abspath(path))
    isdir(parent) || mkpath(parent)
    ox, oy, oz = scene.bmin.x, scene.bmin.y, scene.bmin.z
    dx = (scene.bmax.x - ox) / Float64(nx - 1)
    dy = (scene.bmax.y - oy) / Float64(ny - 1)
    dz = (scene.bmax.z - oz) / Float64(nz - 1)
    ext = "0 $(nx - 1) 0 $(ny - 1) 0 $(nz - 1)"
    open(path, "w") do io
        println(io, "<?xml version=\"1.0\"?>")
        println(
            io,
            "<VTKFile type=\"ImageData\" version=\"0.1\" byte_order=\"LittleEndian\">",
        )
        println(
            io,
            "  <ImageData WholeExtent=\"$ext\" Origin=\"$ox $oy $oz\" " *
                "Spacing=\"$dx $dy $dz\">",
        )
        println(io, "    <Piece Extent=\"$ext\">")
        println(io, "      <PointData Vectors=\"B\">")
        println(
            io,
            "        <DataArray type=\"Float64\" Name=\"B\" NumberOfComponents=\"3\" " *
                "format=\"ascii\">",
        )
        for k in 0:(nz - 1)
            z = oz + k * dz
            for j in 0:(ny - 1)
                y = oy + j * dy
                for i in 0:(nx - 1)
                    x = ox + i * dx
                    b = eval_b(scene, Vec3(x, y, z))
                    bx = isfinite(b.x) ? b.x : 0.0
                    by = isfinite(b.y) ? b.y : 0.0
                    bz = isfinite(b.z) ? b.z : 0.0
                    println(io, "          ", bx, " ", by, " ", bz)
                end
            end
        end
        println(io, "        </DataArray>")
        println(io, "      </PointData>")
        println(io, "    </Piece>")
        println(io, "  </ImageData>")
        println(io, "</VTKFile>")
    end
    return isfile(path)
end

function write_field_vtk(
        path::String,
        scene::TopologyScene,
        dims::NTuple{3, Int} = (25, 25, 25),
    )::Bool
    nx, ny, nz = dims
    (nx >= 2 && ny >= 2 && nz >= 2) || return false
    parent = dirname(abspath(path))
    isdir(parent) || mkpath(parent)
    ox, oy, oz = scene.bmin.x, scene.bmin.y, scene.bmin.z
    dx = (scene.bmax.x - ox) / Float64(nx - 1)
    dy = (scene.bmax.y - oy) / Float64(ny - 1)
    dz = (scene.bmax.z - oz) / Float64(nz - 1)
    npts = nx * ny * nz
    open(path, "w") do io
        println(io, "# vtk DataFile Version 3.0")
        println(io, "MagnetostaticsGUI B-field [T] (SI)")
        println(io, "ASCII")
        println(io, "DATASET STRUCTURED_POINTS")
        println(io, "DIMENSIONS $nx $ny $nz")
        println(io, "ORIGIN $ox $oy $oz")
        println(io, "SPACING $dx $dy $dz")
        println(io, "POINT_DATA $npts")
        println(io, "VECTORS B double")
        for k in 0:(nz - 1)
            z = oz + k * dz
            for j in 0:(ny - 1)
                y = oy + j * dy
                for i in 0:(nx - 1)
                    x = ox + i * dx
                    b = eval_b(scene, Vec3(x, y, z))
                    bx = isfinite(b.x) ? b.x : 0.0
                    by = isfinite(b.y) ? b.y : 0.0
                    bz = isfinite(b.z) ? b.z : 0.0
                    println(io, bx, " ", by, " ", bz)
                end
            end
        end
    end
    return isfile(path)
end

function write_geometry_vtp(
        path::String,
        lines::Vector{FieldLineData},
    )::Bool
    parent = dirname(abspath(path))
    isdir(parent) || mkpath(parent)
    px = Float64[]
    py = Float64[]
    pz = Float64[]
    bm = Float64[]
    conn = Int32[]
    offs = Int32[]
    for fl in lines
        n = length(fl.xs)
        n < 2 && continue
        base = Int32(length(px))
        for i in 1:n
            push!(px, fl.xs[i])
            push!(py, fl.ys[i])
            push!(pz, fl.zs[i])
            push!(bm, fl.bmags[i])
            push!(conn, base + Int32(i - 1))
        end
        push!(offs, Int32(length(conn)))
    end
    npts = length(px)
    nlines = length(offs)
    open(path, "w") do io
        println(io, "<?xml version=\"1.0\"?>")
        println(
            io,
            "<VTKFile type=\"PolyData\" version=\"0.1\" byte_order=\"LittleEndian\">",
        )
        println(io, "  <PolyData>")
        println(io, "    <Piece NumberOfPoints=\"$npts\" NumberOfLines=\"$nlines\">")
        println(io, "      <PointData Scalars=\"Bmag_T\">")
        println(
            io,
            "        <DataArray type=\"Float64\" Name=\"Bmag_T\" format=\"ascii\">",
        )
        for v in bm
            println(io, "          ", v)
        end
        println(io, "        </DataArray>")
        println(io, "      </PointData>")
        println(io, "      <Points>")
        println(
            io,
            "        <DataArray type=\"Float64\" Name=\"Points\" " *
                "NumberOfComponents=\"3\" format=\"ascii\">",
        )
        for i in 1:npts
            println(io, "          ", px[i], " ", py[i], " ", pz[i])
        end
        println(io, "        </DataArray>")
        println(io, "      </Points>")
        println(io, "      <Lines>")
        println(
            io,
            "        <DataArray type=\"Int32\" Name=\"connectivity\" format=\"ascii\">",
        )
        for c in conn
            print(io, " ", c)
        end
        println(io, "\n        </DataArray>")
        println(
            io,
            "        <DataArray type=\"Int32\" Name=\"offsets\" format=\"ascii\">",
        )
        for o in offs
            print(io, " ", o)
        end
        println(io, "\n        </DataArray>")
        println(io, "      </Lines>")
        println(io, "    </Piece>")
        println(io, "  </PolyData>")
        println(io, "</VTKFile>")
    end
    return isfile(path)
end

function write_cut_csv(path::String, cut::LineCutData)::Bool
    parent = dirname(abspath(path))
    isdir(parent) || mkpath(parent)
    open(path, "w") do io
        println(io, "coord_m,Bmag_mT,Bz_mT")
        for i in eachindex(cut.coords)
            println(io, cut.coords[i], ",", cut.bmag_mt[i], ",", cut.bz_mt[i])
        end
    end
    return isfile(path)
end
