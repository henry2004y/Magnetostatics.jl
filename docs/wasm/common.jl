module WasmDemoCommon

using LinearAlgebra: norm, normalize, cross
using Magnetostatics
using SHA: sha256, bytes2hex
using StaticArrays: SVector, SA
import WasmMakie
import WasmTarget

export CameraSpec, ControlSpec, PresetSpec, DemoSpec
export slider_spec, toggle_spec, spec_to_json
export trace_fieldline_3d, trace_fieldline_2d_xz
export plot_contours_2d!, add_circle_3d!, add_sphere_wireframe!
export write_shared_assets, build_demo!

struct CameraSpec
    az::Float64
    el::Float64
    zoom::Float64
end

struct ControlSpec
    id::String
    kind::String
    label::String
    unit::String
    min::Float64
    max::Float64
    step::Float64
    default::Float64
    decimals::Int
    group::String
end

function slider_spec(
        id::String,
        label::String,
        min::Real,
        max::Real,
        step::Real,
        default::Real;
        unit::String = "",
        decimals::Int = 0,
    )::ControlSpec
    return ControlSpec(
        id, "slider", label, unit,
        Float64(min), Float64(max), Float64(step), Float64(default),
        decimals, "",
    )
end

function toggle_spec(
        id::String,
        label::String,
        default::Bool;
        group::String = "",
    )::ControlSpec
    return ControlSpec(
        id, "toggle", label, "",
        0.0, 1.0, 1.0, default ? 1.0 : 0.0,
        0, group,
    )
end

struct PresetSpec
    id::String
    label::String
    values::Vector{Pair{String, Float64}}
end

struct DemoSpec
    name::String
    title::String
    export_name::String
    width::Int
    height::Int
    camera::Union{CameraSpec, Nothing}
    controls::Vector{ControlSpec}
    presets::Vector{PresetSpec}
end

function _json_escape(s::AbstractString)::String
    io = IOBuffer()
    write(io, '"')
    for ch in s
        if ch == '"'
            write(io, "\\\"")
        elseif ch == '\\'
            write(io, "\\\\")
        elseif ch == '\n'
            write(io, "\\n")
        elseif ch == '\r'
            write(io, "\\r")
        elseif ch == '\t'
            write(io, "\\t")
        else
            write(io, ch)
        end
    end
    write(io, '"')
    return String(take!(io))
end

function spec_to_json(spec::DemoSpec)::String
    io = IOBuffer()
    write(io, "{\n")
    write(io, "  \"name\": ", _json_escape(spec.name), ",\n")
    write(io, "  \"title\": ", _json_escape(spec.title), ",\n")
    write(io, "  \"exportName\": ", _json_escape(spec.export_name), ",\n")
    write(io, "  \"width\": ", string(spec.width), ",\n")
    write(io, "  \"height\": ", string(spec.height), ",\n")
    if spec.camera === nothing
        write(io, "  \"camera\": null,\n")
    else
        c = spec.camera
        write(
            io, "  \"camera\": {\"az\": ", string(c.az),
            ", \"el\": ", string(c.el), ", \"zoom\": ", string(c.zoom), "},\n",
        )
    end
    write(io, "  \"controls\": [\n")
    for (i, ctl) in enumerate(spec.controls)
        write(io, "    {")
        write(io, "\"id\": ", _json_escape(ctl.id), ", ")
        write(io, "\"kind\": ", _json_escape(ctl.kind), ", ")
        write(io, "\"label\": ", _json_escape(ctl.label), ", ")
        write(io, "\"unit\": ", _json_escape(ctl.unit), ", ")
        write(io, "\"min\": ", string(ctl.min), ", ")
        write(io, "\"max\": ", string(ctl.max), ", ")
        write(io, "\"step\": ", string(ctl.step), ", ")
        write(io, "\"default\": ", string(ctl.default), ", ")
        write(io, "\"decimals\": ", string(ctl.decimals), ", ")
        write(io, "\"group\": ", _json_escape(ctl.group))
        write(io, i < length(spec.controls) ? "},\n" : "}\n")
    end
    write(io, "  ],\n")
    write(io, "  \"presets\": [\n")
    for (i, pr) in enumerate(spec.presets)
        write(io, "    {\"id\": ", _json_escape(pr.id), ", ")
        write(io, "\"label\": ", _json_escape(pr.label), ", ")
        write(io, "\"values\": {")
        for (j, (k, v)) in enumerate(pr.values)
            write(io, _json_escape(k), ": ", string(v))
            j < length(pr.values) && write(io, ", ")
        end
        write(io, "}}")
        write(io, i < length(spec.presets) ? ",\n" : "\n")
    end
    write(io, "  ]\n")
    write(io, "}\n")
    return String(take!(io))
end

@inline function _unit_b_3d(field::F, r::SVector{3, Float64}, dir::Float64) where {F}
    b = SVector{3, Float64}(field(r))
    bm = norm(b)
    if !isfinite(bm) || bm < 1.0e-18
        return zero(SVector{3, Float64}), 0.0, false
    end
    return (dir / bm) * b, bm, true
end

function trace_fieldline_3d(
        field::F,
        r0::SVector{3, Float64},
        ds::Float64,
        nsteps::Int64,
        dir::Float64,
        stop_fn::S,
    ) where {F, S}
    cap = Int(nsteps) + 1
    xs = Float64[]
    ys = Float64[]
    zs = Float64[]
    bmags = Float64[]
    sizehint!(xs, cap)
    sizehint!(ys, cap)
    sizehint!(zs, cap)
    sizehint!(bmags, cap)

    r = r0
    _, bm0, ok0 = _unit_b_3d(field, r, dir)
    if !ok0
        return xs, ys, zs, bmags
    end
    push!(xs, r[1])
    push!(ys, r[2])
    push!(zs, r[3])
    push!(bmags, bm0)

    i = Int64(1)
    while i <= nsteps
        k1, _, ok1 = _unit_b_3d(field, r, dir)
        ok1 || break
        k2, _, ok2 = _unit_b_3d(field, r + (0.5 * ds) * k1, dir)
        ok2 || break
        k3, _, ok3 = _unit_b_3d(field, r + (0.5 * ds) * k2, dir)
        ok3 || break
        k4, _, ok4 = _unit_b_3d(field, r + ds * k3, dir)
        ok4 || break
        rn = r + (ds / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
        (isfinite(rn[1]) && isfinite(rn[2]) && isfinite(rn[3])) || break
        _, bmn, okn = _unit_b_3d(field, rn, dir)
        okn || break
        push!(xs, rn[1])
        push!(ys, rn[2])
        push!(zs, rn[3])
        push!(bmags, bmn)
        r = rn
        stop_fn(r) && break
        i += Int64(1)
    end
    return xs, ys, zs, bmags
end

@inline function _unit_b_xz(field::F, x::Float64, z::Float64, dir::Float64) where {F}
    b = SVector{3, Float64}(field(SA[x, 0.0, z]))
    bm = hypot(b[1], b[3])
    if !isfinite(bm) || bm < 1.0e-18
        return 0.0, 0.0, false
    end
    s = dir / bm
    return b[1] * s, b[3] * s, true
end

function trace_fieldline_2d_xz(
        field::F,
        x0::Float64,
        z0::Float64,
        ds::Float64,
        nsteps::Int64,
        dir::Float64,
        xmin::Float64,
        xmax::Float64,
        zmin::Float64,
        zmax::Float64,
    ) where {F}
    cap = Int(nsteps) + 1
    xs = Float64[]
    zs = Float64[]
    sizehint!(xs, cap)
    sizehint!(zs, cap)

    x, z = x0, z0
    push!(xs, x)
    push!(zs, z)

    i = Int64(1)
    while i <= nsteps
        k1x, k1z, ok1 = _unit_b_xz(field, x, z, dir)
        ok1 || break
        k2x, k2z, ok2 = _unit_b_xz(field, x + 0.5 * ds * k1x, z + 0.5 * ds * k1z, dir)
        ok2 || break
        k3x, k3z, ok3 = _unit_b_xz(field, x + 0.5 * ds * k2x, z + 0.5 * ds * k2z, dir)
        ok3 || break
        k4x, k4z, ok4 = _unit_b_xz(field, x + ds * k3x, z + ds * k3z, dir)
        ok4 || break
        xn = x + (ds / 6.0) * (k1x + 2.0 * k2x + 2.0 * k3x + k4x)
        zn = z + (ds / 6.0) * (k1z + 2.0 * k2z + 2.0 * k3z + k4z)
        (isfinite(xn) && isfinite(zn)) || break
        push!(xs, xn)
        push!(zs, zn)
        x, z = xn, zn
        (x < xmin || x > xmax || z < zmin || z > zmax) && break
        i += Int64(1)
    end
    return xs, zs
end

@inline function _edge_interp(
        x0::Float64, y0::Float64, v0::Float64,
        x1::Float64, y1::Float64, v1::Float64,
        lvl::Float64,
    )
    dv = v1 - v0
    t = abs(dv) > 1.0e-30 ? clamp((lvl - v0) / dv, 0.0, 1.0) : 0.5
    return x0 + t * (x1 - x0), y0 + t * (y1 - y0)
end

@inline function _push_seg!(
        cx::Vector{Float64}, cy::Vector{Float64},
        x1::Float64, y1::Float64, x2::Float64, y2::Float64,
    )
    push!(cx, x1)
    push!(cx, x2)
    push!(cx, NaN)
    push!(cy, y1)
    push!(cy, y2)
    push!(cy, NaN)
    return nothing
end

function plot_contours_2d!(
        ax::WasmMakie.Axis,
        xs::Vector{Float64},
        ys::Vector{Float64},
        vals::Matrix{Float64},
        levels::Vector{Float64};
        color = :steelblue,
        linewidth::Float64 = 1.2,
    )
    nx = length(xs)
    ny = length(ys)
    cx = Float64[]
    cy = Float64[]
    for il in eachindex(levels)
        lvl = levels[il]
        empty!(cx)
        empty!(cy)
        j = 1
        while j < ny
            y0 = ys[j]
            y1 = ys[j + 1]
            i = 1
            while i < nx
                x0 = xs[i]
                x1 = xs[i + 1]
                v00 = vals[i, j]
                v10 = vals[i + 1, j]
                v11 = vals[i + 1, j + 1]
                v01 = vals[i, j + 1]
                if isfinite(v00) && isfinite(v10) && isfinite(v11) && isfinite(v01)
                    code = (v00 >= lvl ? 1 : 0) |
                        (v10 >= lvl ? 2 : 0) |
                        (v11 >= lvl ? 4 : 0) |
                        (v01 >= lvl ? 8 : 0)
                    if code != 0 && code != 15
                        ex0, ey0 = _edge_interp(x0, y0, v00, x1, y0, v10, lvl)
                        ex1, ey1 = _edge_interp(x1, y0, v10, x1, y1, v11, lvl)
                        ex2, ey2 = _edge_interp(x1, y1, v11, x0, y1, v01, lvl)
                        ex3, ey3 = _edge_interp(x0, y1, v01, x0, y0, v00, lvl)
                        if code == 1 || code == 14
                            _push_seg!(cx, cy, ex3, ey3, ex0, ey0)
                        elseif code == 2 || code == 13
                            _push_seg!(cx, cy, ex0, ey0, ex1, ey1)
                        elseif code == 3 || code == 12
                            _push_seg!(cx, cy, ex3, ey3, ex1, ey1)
                        elseif code == 4 || code == 11
                            _push_seg!(cx, cy, ex1, ey1, ex2, ey2)
                        elseif code == 5
                            vc = 0.25 * (v00 + v10 + v11 + v01)
                            if vc >= lvl
                                _push_seg!(cx, cy, ex3, ey3, ex2, ey2)
                                _push_seg!(cx, cy, ex0, ey0, ex1, ey1)
                            else
                                _push_seg!(cx, cy, ex3, ey3, ex0, ey0)
                                _push_seg!(cx, cy, ex1, ey1, ex2, ey2)
                            end
                        elseif code == 6 || code == 9
                            _push_seg!(cx, cy, ex0, ey0, ex2, ey2)
                        elseif code == 7 || code == 8
                            _push_seg!(cx, cy, ex3, ey3, ex2, ey2)
                        elseif code == 10
                            vc = 0.25 * (v00 + v10 + v11 + v01)
                            if vc >= lvl
                                _push_seg!(cx, cy, ex3, ey3, ex0, ey0)
                                _push_seg!(cx, cy, ex1, ey1, ex2, ey2)
                            else
                                _push_seg!(cx, cy, ex3, ey3, ex2, ey2)
                                _push_seg!(cx, cy, ex0, ey0, ex1, ey1)
                            end
                        end
                    end
                end
                i += 1
            end
            j += 1
        end
        if !isempty(cx)
            WasmMakie.lines!(ax, copy(cx), copy(cy); color, linewidth)
        end
    end
    return nothing
end

function add_circle_3d!(
        ax::WasmMakie.Axis3,
        center::SVector{3, Float64},
        normal::SVector{3, Float64},
        radius::Float64;
        nseg::Int64 = Int64(48),
        color = :black,
        linewidth::Float64 = 1.6,
    )
    n_hat = normalize(normal)
    ref = abs(n_hat[3]) < 0.9 ? SA[0.0, 0.0, 1.0] : SA[1.0, 0.0, 0.0]
    u = normalize(cross(ref, n_hat))
    v = cross(n_hat, u)
    n = Int(nseg)
    xs = Vector{Float64}(undef, n)
    ys = Vector{Float64}(undef, n)
    zs = Vector{Float64}(undef, n)
    i = 1
    while i <= n
        th = 2.0 * Float64(pi) * Float64(i - 1) / Float64(n - 1)
        s, c = sincos(th)
        pt = center + radius * (c * u + s * v)
        xs[i] = pt[1]
        ys[i] = pt[2]
        zs[i] = pt[3]
        i += 1
    end
    WasmMakie.lines!(ax, xs, ys, zs; color, linewidth)
    return nothing
end

function add_sphere_wireframe!(
        ax::WasmMakie.Axis3,
        radius::Float64;
        color = (:steelblue, 0.4),
        linewidth::Float64 = 0.9,
    )
    nseg = Int64(49)
    add_circle_3d!(ax, SA[0.0, 0.0, 0.0], SA[0.0, 0.0, 1.0], radius; nseg, color, linewidth)
    m = Int64(0)
    while m < Int64(4)
        phi = Float64(m) * (Float64(pi) / 4.0)
        sp, cp = sincos(phi)
        add_circle_3d!(ax, SA[0.0, 0.0, 0.0], SA[cp, sp, 0.0], radius; nseg, color, linewidth)
        m += Int64(1)
    end
    return nothing
end

function _wrap_es_module(glue::String)::String
    return glue * """

        export {
          canvas2d_imports,
          canvas2d_setup_hidpi,
          canvas2d_create_back_buffer,
          canvas2d_present_frame,
          canvas2d_frame_presenter,
          canvas2d_fonts_ready,
          canvas2d_load_fonts,
        };
        """
end

function _files_sha256(paths::Vector{String}; extra::String = "")::String
    ctx_buf = IOBuffer()
    write(ctx_buf, extra)
    for path in sort(paths)
        write(ctx_buf, path)
        write(ctx_buf, read(path))
    end
    return bytes2hex(sha256(take!(ctx_buf)))
end

function _collect_jl_files(dir::String)::Vector{String}
    isdir(dir) || return String[]
    files = String[]
    for (root, _, names) in walkdir(dir)
        for name in names
            endswith(name, ".jl") && push!(files, joinpath(root, name))
        end
    end
    sort!(files)
    return files
end

function _package_fingerprint()::Tuple{Vector{String}, String}
    repo_root = normpath(joinpath(@__DIR__, "..", ".."))
    pkg_sources = vcat(
        _collect_jl_files(joinpath(repo_root, "src")),
        _collect_jl_files(joinpath(repo_root, "lib", "MagnetostaticsCore", "src")),
    )
    ver_str = string(
        "julia=", VERSION,
        ";WasmMakie=", Base.pkgversion(WasmMakie),
        ";WasmTarget=", Base.pkgversion(WasmTarget),
        ";Magnetostatics=", Base.pkgversion(Magnetostatics),
        ";MagnetostaticsCore=", Base.pkgversion(Magnetostatics.MagnetostaticsCore),
        ";",
    )
    return pkg_sources, ver_str
end

function write_shared_assets(out_dir::AbstractString; force::Bool = false)::Nothing
    mkpath(out_dir)
    glue_path = joinpath(out_dir, "wasmmakie-glue.js")
    fonts_path = joinpath(out_dir, "wasmmakie-fonts.json")
    hash_path = joinpath(out_dir, "shared.sha256")
    ver_str = string(
        "julia=", VERSION,
        ";WasmMakie=", Base.pkgversion(WasmMakie),
        ";WasmTarget=", Base.pkgversion(WasmTarget),
        ";",
    )
    current_hash = _files_sha256([@__FILE__]; extra = ver_str)
    is_cached = !force && isfile(glue_path) && isfile(fonts_path) &&
        isfile(hash_path) && read(hash_path, String) == current_hash
    is_cached && return nothing
    write(glue_path, _wrap_es_module(WasmMakie.js_glue()))
    write(fonts_path, WasmMakie.font_faces_json())
    write(hash_path, current_hash)
    return nothing
end

function build_demo!(
        spec::DemoSpec,
        @nospecialize(render_fn),
        argtypes::Tuple,
        @nospecialize(verify_fn),
        out_dir::AbstractString;
        source_files::Vector{String},
        force::Bool = false,
    )::String
    mkpath(out_dir)
    wasm_path = joinpath(out_dir, "$(spec.name).wasm")
    meta_path = joinpath(out_dir, "$(spec.name).meta.json")
    hash_path = joinpath(out_dir, "$(spec.name).sha256")
    pkg_sources, ver_str = _package_fingerprint()
    all_sources = unique(vcat([@__FILE__], source_files, pkg_sources))
    current_hash = _files_sha256(all_sources; extra = ver_str * spec_to_json(spec))
    is_cached = !force && isfile(wasm_path) && isfile(meta_path) &&
        isfile(hash_path) && read(hash_path, String) == current_hash
    if is_cached
        @info "WasmDemos[$(spec.name)]: using cached WasmGC module"
        return wasm_path
    end
    @info "WasmDemos[$(spec.name)]: verifying native physics & layout..."
    verify_fn()
    @info "WasmDemos[$(spec.name)]: compiling $(spec.export_name) to WasmGC..."
    t_compile = @elapsed wasm_bytes = WasmMakie.compile_figure(
        render_fn, argtypes; optimize = true, opt_level = :Os,
    )
    kib = round(length(wasm_bytes) / 1024; digits = 1)
    @info "WasmDemos[$(spec.name)]: compiled $(kib) KiB in $(round(t_compile; digits = 2)) s"
    write(wasm_path, wasm_bytes)
    write(meta_path, spec_to_json(spec))
    write(hash_path, current_hash)
    return wasm_path
end

end # module WasmDemoCommon
