function _vec3_json(v::Vec3)::JsonVal
    return j_arr(JsonVal[j_num(v.x), j_num(v.y), j_num(v.z)])
end

function _source_to_json(s::SourceSpec)::JsonVal
    return j_obj(
        "kind" => j_int(s.kind),
        "enabled" => j_bool(s.enabled),
        "label" => j_str(s.label),
        "center" => _vec3_json(s.center),
        "normal" => _vec3_json(s.normal),
        "radius" => j_num(s.radius),
        "sep_or_len" => j_num(s.sep_or_len),
        "current" => j_num(s.current),
        "p1" => j_num(s.p1),
        "p2" => j_num(s.p2),
        "p3" => j_num(s.p3),
        "p4" => j_num(s.p4),
    )
end

function _source_from_json(o::JsonVal)::SourceSpec
    _, ctr = j_vec3_field(o, "center", Vec3(0.0, 0.0, 0.0))
    _, nrm = j_vec3_field(o, "normal", Vec3(0.0, 0.0, 1.0))
    k = Int32(
        clamp(
            j_i64_field(o, "kind", Int64(SRC_LOOP)), Int64(1),
            Int64(length(SOURCE_KIND_NAMES))
        )
    )
    return SourceSpec(
        k,
        j_bool_field(o, "enabled", true),
        j_str_field(o, "label", SOURCE_KIND_NAMES[Int(k)]),
        ctr,
        nrm,
        j_f64_field(o, "radius", 1.0),
        j_f64_field(o, "sep_or_len", 0.0),
        j_f64_field(o, "current", 1.0e3),
        j_f64_field(o, "p1", 0.0),
        j_f64_field(o, "p2", 0.0),
        j_f64_field(o, "p3", 0.0),
        j_f64_field(o, "p4", 0.0),
    )
end

function _chamber_to_json(c::ChamberSpec)::JsonVal
    return j_obj(
        "enabled" => j_bool(c.enabled),
        "radius" => j_num(c.radius),
        "half_length" => j_num(c.half_length),
        "inner_radius" => j_num(c.inner_radius),
        "screen_ef" => j_bool(c.screen_ef),
        "resistivity" => j_num(c.resistivity),
        "wall_thickness" => j_num(c.wall_thickness),
        "time_ms" => j_num(c.time_ms),
        "n_axial" => j_int(c.n_axial),
        "n_radial" => j_int(c.n_radial),
    )
end

function _chamber_from_json(o::JsonVal)::ChamberSpec
    ch = default_chamber(; enabled = j_bool_field(o, "enabled", false))
    ch.radius = max(j_f64_field(o, "radius", ch.radius), 0.2)
    ch.half_length = max(j_f64_field(o, "half_length", ch.half_length), 0.1)
    ch.inner_radius = clamp(
        j_f64_field(o, "inner_radius", ch.inner_radius),
        0.0, max(0.0, ch.radius - 0.05),
    )
    ch.screen_ef = j_bool_field(o, "screen_ef", ch.screen_ef)
    ch.resistivity = j_f64_field(o, "resistivity", ch.resistivity)
    ch.wall_thickness = j_f64_field(o, "wall_thickness", ch.wall_thickness)
    ch.time_ms = j_f64_field(o, "time_ms", ch.time_ms)
    ch.n_axial = Int32(clamp(j_i64_field(o, "n_axial", Int64(20)), Int64(6), Int64(120)))
    ch.n_radial = Int32(clamp(j_i64_field(o, "n_radial", Int64(10)), Int64(0), Int64(60)))
    return ch
end

function save_project_json(path::String, scene::TopologyScene)::Bool
    parent = dirname(abspath(path))
    isdir(parent) || mkpath(parent)
    srcs = JsonVal[_source_to_json(s) for s in scene.sources]
    root = j_obj(
        "version" => j_int(1),
        "preset_id" => j_int(scene.preset_id),
        "use_custom_expr" => j_bool(scene.use_custom_expr),
        "expr_code" => j_str(scene.expr_code),
        "bmin" => _vec3_json(scene.bmin),
        "bmax" => _vec3_json(scene.bmax),
        "roi_min" => _vec3_json(scene.roi_min),
        "roi_max" => _vec3_json(scene.roi_max),
        "chamber" => _chamber_to_json(scene.chamber),
        "sources" => j_arr(srcs),
    )
    open(path, "w") do io
        write(io, json_string(root))
    end
    return isfile(path)
end

function load_project_json(path::String, scene::TopologyScene)::Tuple{Bool, String}
    isfile(path) || return false, "Project file not found: " * path
    raw = read(path, String)
    ok, err, root = json_parse(raw)
    ok || return false, "JSON parse error: " * err
    root.kind == J_OBJ || return false, "Expected JSON object at root."
    scene.preset_id = Int32(
        clamp(
            j_i64_field(root, "preset_id", Int64(1)),
            Int64(1), Int64(length(PRESET_NAMES)),
        )
    )
    ok_b1, bmin = j_vec3_field(root, "bmin", scene.bmin)
    ok_b2, bmax = j_vec3_field(root, "bmax", scene.bmax)
    ok_r1, rmin = j_vec3_field(root, "roi_min", scene.roi_min)
    ok_r2, rmax = j_vec3_field(root, "roi_max", scene.roi_max)
    ok_b1 && (scene.bmin = bmin)
    ok_b2 && (scene.bmax = bmax)
    ok_r1 && (scene.roi_min = rmin)
    ok_r2 && (scene.roi_max = rmax)
    code = j_str_field(root, "expr_code", scene.expr_code)
    set_custom_expr!(scene, code)
    scene.use_custom_expr = j_bool_field(root, "use_custom_expr", false)
    sarr = j_get(root, "sources")
    if sarr.kind == J_ARR
        empty!(scene.sources)
        for item in sarr.arr
            item.kind == J_OBJ && push!(scene.sources, _source_from_json(item))
        end
        scene.selected_source = isempty(scene.sources) ? Int32(0) : Int32(1)
    end
    ch_obj = j_get(root, "chamber")
    if ch_obj.kind == J_OBJ
        scene.chamber = _chamber_from_json(ch_obj)
    else
        scene.chamber = default_chamber(; enabled = false)
    end
    update_chamber_cache!(scene)
    return true, ""
end

function _fmt_sv(v::Vec3)::String
    return "SA[" * string(v.x) * ", " * string(v.y) * ", " * string(v.z) * "]"
end

@inline function _has_enabled_cuboid(scene::TopologyScene)::Bool
    return any(s -> s.enabled && s.kind == SRC_CUBOID_MAGNET, scene.sources)
end

function generate_julia_script(scene::TopologyScene)::String
    if scene.use_custom_expr && !scene.expr_ok
        throw(ArgumentError("Cannot export script: invalid custom expression"))
    end
    if scene.chamber.enabled && scene.use_custom_expr
        throw(
            ArgumentError(
                "Cannot export script: conducting chamber is not supported with " *
                    "custom expressions"
            )
        )
    end
    if scene.chamber.enabled && _has_enabled_cuboid(scene)
        throw(
            ArgumentError(
                "Cannot export script: conducting chamber is not supported with " *
                    "CuboidMagnet sources"
            )
        )
    end
    has_callable = (scene.use_custom_expr && scene.expr_ok) ||
        any(
        s -> s.enabled && (s.kind == SRC_DIPOLE || s.kind == SRC_TORUS_KNOT),
        scene.sources
    )
    io = IOBuffer()
    println(io, "# Generated by MagnetostaticsGUI")
    println(io, "using LinearAlgebra: cross, dot, normalize")
    println(io, "using Magnetostatics")
    println(io, "using StaticArrays")
    println(io)
    if has_callable
        println(io, "struct _CallableField{F, V} <: AbstractMagneticField")
        println(io, "    f::F")
        println(io, "    vp::V")
        println(io, "end")
        println(io, "_CallableField(f) = _CallableField(f, nothing)")
        println(io, "(cf::_CallableField)(r) = cf.f(r)")
        println(
            io, "Magnetostatics.vector_potential(cf::_CallableField, r) = cf.vp(r)"
        )
        println(io)
    end
    ch = scene.chamber
    names = String[]
    screened_names = String[]
    unscreened_names = String[]
    idx = 0
    for s in scene.sources
        s.enabled || continue
        idx += 1
        nm = "src_" * string(idx)
        push!(names, nm)
        split_flare = ch.enabled && !ch.screen_ef && s.kind == SRC_FLARE
        if !split_flare
            push!(screened_names, nm)
        end
        c = _fmt_sv(s.center)
        n = _fmt_sv(vnormalize(s.normal))
        k = s.kind
        if k == SRC_LOOP
            write(io, nm)
            write(io, " = CurrentLoopAnalytic(CurrentLoop(")
            print(io, s.radius)
            write(io, ", ")
            print(io, s.current)
            write(io, ", ")
            write(io, c)
            write(io, ", ")
            write(io, n)
            write(io, "))\n")
        elseif k == SRC_HELMHOLTZ
            println(io, "begin")
            write(io, "    nh = normalize("); write(io, n); write(io, ")\n")
            write(io, "    off = "); print(io, 0.5 * s.sep_or_len); write(io, " * nh\n")
            write(io, "    "); write(io, nm)
            write(io, " = CurrentLoopAnalytic(CurrentLoop(")
            print(io, s.radius); write(io, ", "); print(io, s.current)
            write(io, ", "); write(io, c); write(io, " - off, nh)) +\n")
            write(io, "        CurrentLoopAnalytic(CurrentLoop(")
            print(io, s.radius); write(io, ", "); print(io, s.current)
            write(io, ", "); write(io, c); write(io, " + off, nh))\n")
            println(io, "end")
        elseif k == SRC_ANTI_HELMHOLTZ
            println(io, "begin")
            write(io, "    nh = normalize("); write(io, n); write(io, ")\n")
            write(io, "    off = "); print(io, 0.5 * s.sep_or_len); write(io, " * nh\n")
            write(io, "    "); write(io, nm)
            write(io, " = CurrentLoopAnalytic(CurrentLoop(")
            print(io, s.radius); write(io, ", "); print(io, s.current)
            write(io, ", "); write(io, c); write(io, " - off, nh)) +\n")
            write(io, "        CurrentLoopAnalytic(CurrentLoop(")
            print(io, s.radius); write(io, ", "); print(io, -s.current)
            write(io, ", "); write(io, c); write(io, " + off, nh))\n")
            println(io, "end")
        elseif k == SRC_SOLENOID
            nturns = max(2, round(Int, s.p1))
            L = max(s.sep_or_len, 1.0e-3)
            println(io, "begin")
            write(io, "    nh = normalize("); write(io, n); write(io, ")\n")
            write(io, "    ctr = "); write(io, c); write(io, '\n')
            write(io, "    loops = [CurrentLoopAnalytic(CurrentLoop(")
            print(io, s.radius); write(io, ", "); print(io, s.current)
            write(io, ", ctr + (-0.5 * "); print(io, L)
            write(io, " + "); print(io, L)
            write(io, " * (i - 1) / "); print(io, nturns - 1)
            write(io, ") * nh, nh)) for i in 1:"); print(io, nturns); write(io, "]\n")
            write(io, "    "); write(io, nm)
            write(io, " = CompositeField(Tuple(loops))\n")
            println(io, "end")
        elseif k == SRC_DIPOLE
            cutoff2 = (0.12 * max(s.radius, 0.1))^2
            println(io, "begin")
            write(io, "    ctr = "); write(io, c); write(io, '\n')
            write(io, "    dip = Dipole("); print(io, s.current)
            write(io, " * normalize("); write(io, n); write(io, "), ctr)\n")
            write(io, "    "); write(io, nm)
            write(io, " = _CallableField(r -> begin\n")
            println(io, "        d = SVector{3, Float64}(r) - ctr")
            write(io, "        dot(d, d) < "); print(io, cutoff2)
            write(io, " ? zero(SVector{3, Float64}) : dip(r)\n")
            println(io, "    end, r -> vector_potential(dip, r))")
            println(io, "end")
        elseif k == SRC_UNIFORM
            write(io, nm); write(io, " = UniformField("); print(io, s.current)
            write(io, " * normalize("); write(io, n); write(io, "))\n")
        elseif k == SRC_TORUS_KNOT
            p = max(1, round(Int, s.p1))
            q = max(1, round(Int, s.p2))
            R = max(s.radius, 0.05)
            mr = max(s.sep_or_len, 0.01)
            println(io, "begin")
            write(io, "    nh = normalize("); write(io, n); write(io, ")\n")
            println(
                io, "    ref = abs(nh[3]) < 0.9 ? SA[0.0, 0.0, 1.0] : ",
                "SA[1.0, 0.0, 0.0]"
            )
            println(io, "    uh = normalize(cross(ref, nh))")
            write(io, "    knot_"); print(io, idx); write(io, " = TorusKnot(")
            print(io, R); write(io, ", "); print(io, mr)
            write(io, ", "); print(io, p); write(io, ", "); print(io, q)
            write(io, ", "); print(io, s.current); write(io, ", "); write(io, c)
            write(io, ", nh, uh)\n")
            write(io, "    wire_"); print(io, idx)
            write(io, " = discretize_knot(knot_"); print(io, idx); write(io, ", 72)\n")
            write(io, "    "); write(io, nm)
            write(io, " = _CallableField(pos -> solve(BiotSavart(; core_radius = 0.04), ")
            write(io, "wire_"); print(io, idx)
            write(io, ", pos), pos -> solve(VectorPotential(), wire_")
            print(io, idx); write(io, ", pos))\n")
            println(io, "end")
        elseif k == SRC_HARRIS
            write(io, nm); write(io, " = translate_field(HarrisSheet(")
            print(io, s.current); write(io, ", "); print(io, s.radius)
            write(io, "), "); write(io, c); write(io, ")\n")
        elseif k == SRC_FADEEV
            write(io, nm); write(io, " = translate_field(FadeevIsland(")
            print(io, s.current); write(io, ", "); print(io, s.radius)
            write(io, ", "); print(io, s.sep_or_len); write(io, ", "); print(io, s.p1)
            write(io, "), "); write(io, c); write(io, ")\n")
        elseif k == SRC_SOLOVEV
            write(io, nm); write(io, " = translate_field(SolovevEquilibrium(")
            print(io, s.current); write(io, ", "); print(io, s.radius)
            write(io, ", "); print(io, s.sep_or_len); write(io, ", "); print(io, s.p1)
            write(io, "), "); write(io, c); write(io, ")\n")
        elseif k == SRC_FLARE
            if ch.enabled && !ch.screen_ef
                nm_fast = nm * "_fast"
                nm_slow = nm * "_slow"
                write(io, nm_fast); write(io, " = FLARECoils(; R_pf = "); print(io, s.radius)
                write(io, ", z_pf = "); print(io, s.sep_or_len)
                write(io, ", I_pf = "); print(io, s.current)
                write(io, ", R_ef = "); print(io, s.p1)
                write(io, ", z_ef = "); print(io, s.p2)
                write(io, ", I_ef = 0.0, R_p = "); print(io, s.radius)
                write(io, ", I_p = "); print(io, s.p4); write(io, ")\n")
                write(io, nm_slow); write(io, " = FLARECoils(; R_pf = "); print(io, s.radius)
                write(io, ", z_pf = "); print(io, s.sep_or_len)
                write(io, ", I_pf = 0.0, R_ef = "); print(io, s.p1)
                write(io, ", z_ef = "); print(io, s.p2)
                write(io, ", I_ef = "); print(io, s.p3)
                write(io, ", R_p = "); print(io, s.radius); write(io, ", I_p = 0.0)\n")
                write(io, nm); write(io, " = "); write(io, nm_fast)
                write(io, " + "); write(io, nm_slow); write(io, '\n')
                push!(screened_names, nm_fast)
                push!(unscreened_names, nm_slow)
            else
                write(io, nm); write(io, " = FLARECoils(; R_pf = "); print(io, s.radius)
                write(io, ", z_pf = "); print(io, s.sep_or_len)
                write(io, ", I_pf = "); print(io, s.current)
                write(io, ", R_ef = "); print(io, s.p1)
                write(io, ", z_ef = "); print(io, s.p2)
                write(io, ", I_ef = "); print(io, s.p3)
                write(io, ", R_p = "); print(io, s.radius)
                write(io, ", I_p = "); print(io, s.p4)
                write(io, ")\n")
            end
        elseif k == SRC_SPHERE_MAGNET
            write(io, nm); write(io, " = SphereMagnet(")
            print(io, s.current); write(io, " * normalize("); write(io, n)
            write(io, "), "); print(io, max(s.radius, 1.0e-4))
            write(io, ", "); write(io, c); write(io, ")\n")
        elseif k == SRC_CYLINDER_MAGNET
            write(io, nm); write(io, " = CylinderMagnet(")
            print(io, max(s.radius, 1.0e-4)); write(io, ", ")
            print(io, max(s.sep_or_len, 1.0e-4)); write(io, ", ")
            print(io, s.current); write(io, "; center = "); write(io, c)
            write(io, ", normal = normalize("); write(io, n); write(io, "))\n")
        elseif k == SRC_CUBOID_MAGNET
            lx = max(s.radius, 1.0e-4)
            ly = max(s.p1 > 0.0 ? s.p1 : s.radius, 1.0e-4)
            lz = max(s.sep_or_len, 1.0e-4)
            nh = vnormalize(s.normal)
            if abs(nh.x) <= 1.0e-12 && abs(nh.y) <= 1.0e-12 && nh.z > 0.0
                write(io, nm); write(io, " = CuboidMagnet(SA[")
                print(io, lx); write(io, ", "); print(io, ly)
                write(io, ", "); print(io, lz); write(io, "], SA[0.0, 0.0, ")
                print(io, s.current); write(io, "]; center = "); write(io, c)
                write(io, ")\n")
            else
                println(io, "begin")
                write(io, "    nh = normalize("); write(io, n); write(io, ")\n")
                println(
                    io, "    ref = abs(nh[3]) < 0.9 ? SA[0.0, 0.0, 1.0] : ",
                    "SA[1.0, 0.0, 0.0]"
                )
                println(io, "    vh = normalize(cross(nh, ref))")
                println(io, "    uh = cross(vh, nh)")
                println(io, "    rot = hcat(uh, vh, nh)")
                write(io, "    "); write(io, nm); write(io, " = CuboidMagnet(SA[")
                print(io, lx); write(io, ", "); print(io, ly)
                write(io, ", "); print(io, lz); write(io, "], SA[0.0, 0.0, ")
                print(io, s.current); write(io, "]; center = "); write(io, c)
                write(io, ", rotation = rot)\n")
                println(io, "end")
            end
        end
    end
    if scene.use_custom_expr && scene.expr_ok
        println(io, "function _custom_expr(pos)")
        println(io, "    x, y, z = Float64(pos[1]), Float64(pos[2]), Float64(pos[3])")
        println(io, "    rho = hypot(x, y)")
        println(io, "    r = hypot(rho, z)")
        println(io, "    Re = 6.3712e6")
        println(io, "    c = 2.99792458e8")
        println(io, "    e = Base.MathConstants.e")
        println(io, "    step(u) = u >= 0.0 ? 1.0 : 0.0")
        println(io, "    Bx = 0.0; By = 0.0; Bz = 0.0")
        for ln in split(scene.expr_code, '\n')
            println(io, "    ", rstrip(ln, '\r'))
        end
        println(io, "    return SA[Float64(Bx), Float64(By), Float64(Bz)]")
        println(io, "end")
        println(io, "src_expr = _CallableField(_custom_expr)")
        push!(names, "src_expr")
    end
    println(io)
    if isempty(names)
        println(io, "field = NullField()")
    elseif length(names) == 1
        println(io, "field = ", names[1])
    else
        println(io, "field = CompositeField((", join(names, ", "), "))")
    end
    if ch.enabled
        write(io, "chamber = ConductingCylinder(")
        print(io, ch.radius); write(io, ", "); print(io, ch.half_length)
        write(io, "; inner_radius = "); print(io, ch.inner_radius)
        write(io, ", n_axial = "); print(io, Int(ch.n_axial))
        write(io, ", n_radial = "); print(io, Int(ch.n_radial))
        write(io, ", resistivity = "); print(io, ch.resistivity)
        write(io, ", wall_thickness = "); print(io, ch.wall_thickness)
        println(io, ")")
        if isempty(screened_names)
            println(io, "screened_field = NullField()")
        elseif length(screened_names) == 1
            println(io, "screened_field = ", screened_names[1])
        else
            println(
                io, "screened_field = CompositeField((",
                join(screened_names, ", "), "))"
            )
        end
        has_unscreened = !isempty(unscreened_names)
        if has_unscreened
            if length(unscreened_names) == 1
                println(io, "unscreened_field = ", unscreened_names[1])
            else
                println(
                    io, "unscreened_field = CompositeField((",
                    join(unscreened_names, ", "), "))"
                )
            end
        end
        if ch.time_ms > 0.0 && ch.resistivity > 0.0
            t_end = ch.time_ms * 1.0e-3
            write(io, "ecf = solve_eddy_currents(chamber, _ -> screened_field, ")
            write(io, "range(0.0, "); print(io, t_end); write(io, "; length = 13); ")
            if has_unscreened
                write(io, "unscreened_fn = _ -> unscreened_field, ")
            end
            println(io, "initial_currents = :flux_conserving)")
            write(io, "field = Magnetostatics.at(ecf, "); print(io, t_end); println(io, ")")
        elseif has_unscreened
            println(io, "field = solve(chamber, screened_field) + unscreened_field")
        else
            println(io, "field = solve(chamber, screened_field)")
        end
    end
    ctr = Vec3(
        0.5 * (scene.roi_min.x + scene.roi_max.x),
        0.5 * (scene.roi_min.y + scene.roi_max.y),
        0.5 * (scene.roi_min.z + scene.roi_max.z),
    )
    println(io, "r_eval = ", _fmt_sv(ctr))
    println(io, "B_center = field(r_eval)")
    println(io, "println(\"B_center = \", B_center)")
    return String(take!(io))
end

function write_julia_script(path::String, scene::TopologyScene)::Bool
    if scene.use_custom_expr && !scene.expr_ok
        return false
    end
    if scene.chamber.enabled && scene.use_custom_expr
        return false
    end
    if scene.chamber.enabled && _has_enabled_cuboid(scene)
        return false
    end
    parent = dirname(abspath(path))
    isdir(parent) || mkpath(parent)
    open(path, "w") do io
        write(io, generate_julia_script(scene))
    end
    return isfile(path)
end
