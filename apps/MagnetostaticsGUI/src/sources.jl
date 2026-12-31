const SRC_LOOP = Int32(1)
const SRC_HELMHOLTZ = Int32(2)
const SRC_ANTI_HELMHOLTZ = Int32(3)
const SRC_SOLENOID = Int32(4)
const SRC_DIPOLE = Int32(5)
const SRC_UNIFORM = Int32(6)
const SRC_TORUS_KNOT = Int32(7)
const SRC_HARRIS = Int32(8)
const SRC_FADEEV = Int32(9)
const SRC_SOLOVEV = Int32(10)
const SRC_FLARE = Int32(11)
const SRC_SPHERE_MAGNET = Int32(12)
const SRC_CYLINDER_MAGNET = Int32(13)
const SRC_CUBOID_MAGNET = Int32(14)

const SOURCE_KIND_NAMES = String[
    "Current Loop",
    "Helmholtz Pair",
    "Anti-Helmholtz Pair",
    "Solenoid",
    "Magnetic Dipole",
    "Uniform Field",
    "Torus Knot Wire",
    "Harris Sheet",
    "Fadeev Island",
    "Solov'ev Equilibrium",
    "FLARE Coils",
    "Sphere Magnet",
    "Cylinder Magnet",
    "Cuboid Magnet",
]

const PRESET_HELMHOLTZ = Int32(1)
const PRESET_ANTI_HELMHOLTZ = Int32(2)
const PRESET_MIRROR = Int32(3)
const PRESET_BOTTLE = Int32(4)
const PRESET_FLARE = Int32(5)
const PRESET_SOLOVEV = Int32(6)
const PRESET_FADEEV = Int32(7)
const PRESET_DIPOLE_GUIDE = Int32(8)
const PRESET_CUBOID_MAGNET = Int32(9)

const PRESET_NAMES = String[
    "Helmholtz",
    "Anti-Helmholtz (3D Null)",
    "Magnetic Mirror",
    "Magnetic Bottle",
    "FLARE Reconnection",
    "Solov'ev Equilibrium",
    "Fadeev Island",
    "Tilted Dipole + Guide",
    "Cuboid Magnet",
]

mutable struct SourceSpec
    kind::Int32
    enabled::Bool
    label::String
    center::Vec3
    normal::Vec3
    radius::Float64
    sep_or_len::Float64
    current::Float64
    p1::Float64
    p2::Float64
    p3::Float64
    p4::Float64
end

function copy_source(s::SourceSpec)::SourceSpec
    return SourceSpec(
        s.kind, s.enabled, s.label, s.center, s.normal,
        s.radius, s.sep_or_len, s.current, s.p1, s.p2, s.p3, s.p4,
    )
end

function default_source(kind::Int32; label::String = "")::SourceSpec
    kidx = clamp(Int(kind), 1, length(SOURCE_KIND_NAMES))
    nm = isempty(label) ? SOURCE_KIND_NAMES[kidx] : label
    if kind == SRC_LOOP
        return SourceSpec(
            kind, true, nm, Vec3(0.0, 0.0, 0.0), Vec3(0.0, 0.0, 1.0),
            1.0, 0.0, 1.0e3, 0.0, 0.0, 0.0, 0.0,
        )
    elseif kind == SRC_HELMHOLTZ || kind == SRC_ANTI_HELMHOLTZ
        return SourceSpec(
            kind, true, nm, Vec3(0.0, 0.0, 0.0), Vec3(0.0, 0.0, 1.0),
            1.0, 1.0, 1.0e3, 0.0, 0.0, 0.0, 0.0,
        )
    elseif kind == SRC_SOLENOID
        return SourceSpec(
            kind, true, nm, Vec3(0.0, 0.0, 0.0), Vec3(0.0, 0.0, 1.0),
            0.5, 2.0, 1.0e3, 24.0, 0.0, 0.0, 0.0,
        )
    elseif kind == SRC_DIPOLE
        return SourceSpec(
            kind, true, nm, Vec3(0.0, 0.0, 0.0), Vec3(0.0, 0.0, 1.0),
            0.2, 0.0, 1.0e4, 0.0, 0.0, 0.0, 0.0,
        )
    elseif kind == SRC_UNIFORM
        return SourceSpec(
            kind, true, nm, Vec3(0.0, 0.0, 0.0), Vec3(0.0, 0.0, 1.0),
            0.0, 0.0, 1.0e-3, 0.0, 0.0, 0.0, 0.0,
        )
    elseif kind == SRC_TORUS_KNOT
        return SourceSpec(
            kind, true, nm, Vec3(0.0, 0.0, 0.0), Vec3(0.0, 0.0, 1.0),
            1.0, 0.3, 1.0e3, 2.0, 3.0, 0.0, 0.0,
        )
    elseif kind == SRC_HARRIS
        return SourceSpec(
            kind, true, nm, Vec3(0.0, 0.0, 0.0), Vec3(0.0, 0.0, 1.0),
            0.6, 0.0, 1.0e-2, 0.0, 0.0, 0.0, 0.0,
        )
    elseif kind == SRC_FADEEV
        return SourceSpec(
            kind, true, nm, Vec3(0.0, 0.0, 0.0), Vec3(0.0, 0.0, 1.0),
            0.8, 0.8, 1.0e-2, 0.35, 0.0, 0.0, 0.0,
        )
    elseif kind == SRC_SOLOVEV
        return SourceSpec(
            kind, true, nm, Vec3(0.0, 0.0, 0.0), Vec3(0.0, 0.0, 1.0),
            1.8, 1.5, 2.0, 1.2, 0.0, 0.0, 0.0,
        )
    elseif kind == SRC_FLARE
        # SRC_FLARE: radius=R_pf, sep_or_len=z_pf, current=I_pf,
        # p1=R_ef, p2=z_ef, p3=I_ef, p4=I_p
        return SourceSpec(
            SRC_FLARE, true, nm, Vec3(0.0, 0.0, 0.0), Vec3(0.0, 0.0, 1.0),
            0.75, 0.4, 45.0e3, 1.3, 0.7, 12.0e3, 15.0e3,
        )
    elseif kind == SRC_SPHERE_MAGNET
        return SourceSpec(
            SRC_SPHERE_MAGNET, true, nm, Vec3(0.0, 0.0, 0.0), Vec3(0.0, 0.0, 1.0),
            0.4, 0.0, 1.0e6, 0.0, 0.0, 0.0, 0.0,
        )
    elseif kind == SRC_CYLINDER_MAGNET
        return SourceSpec(
            SRC_CYLINDER_MAGNET, true, nm, Vec3(0.0, 0.0, 0.0), Vec3(0.0, 0.0, 1.0),
            0.3, 0.8, 1.0e6, 0.0, 0.0, 0.0, 0.0,
        )
    else
        # SRC_CUBOID_MAGNET: radius=lx, sep_or_len=lz, current=M, p1=ly
        return SourceSpec(
            SRC_CUBOID_MAGNET, true, nm, Vec3(0.0, 0.0, 0.0), Vec3(0.0, 0.0, 1.0),
            0.5, 1.0, 1.0e6, 0.6, 0.0, 0.0, 0.0,
        )
    end
end

const EXPR_TEMPLATE_NAMES = String[
    "Harris Sheet",
    "3D Quadrupole Null",
    "Helical Flux Rope",
    "Tilted Dipole",
]

const EXPR_TEMPLATES = String[
    "Bx = 0.01 * tanh(z / 0.5)\nBy = 0.002\nBz = 0.0",
    "Bx = 0.01 * x\nBy = 0.01 * y\nBz = -0.02 * z",
    "r2 = x^2 + y^2\nf = 0.01 * exp(-r2 / 0.8)\nBx = -y * f\nBy = x * f\nBz = 0.01",
    "rr = max(r, 0.25)\ninv3 = 1e-3 / (rr^3)\ninv5 = inv3 / (rr^2)\n" *
        "Bx = 3 * z * x * inv5\nBy = 3 * z * y * inv5\nBz = (3 * z * z * inv5) - inv3",
]

mutable struct ChamberSpec
    enabled::Bool
    radius::Float64
    half_length::Float64
    inner_radius::Float64
    screen_ef::Bool
    resistivity::Float64
    wall_thickness::Float64
    time_ms::Float64
    n_axial::Int32
    n_radial::Int32
    ring_R::Vector{Float64}
    ring_Z::Vector{Float64}
    ring_I::Vector{Float64}
    ring_ds::Vector{Float64}
    tau1_ms::Float64
    peak_k_ka_m::Float64
end

function default_chamber(; enabled::Bool = false)::ChamberSpec
    return ChamberSpec(
        enabled, 1.15, 0.6, 0.0, false, 7.2e-7, 9.4e-3, 0.0,
        Int32(20), Int32(10),
        Float64[], Float64[], Float64[], Float64[], 0.0, 0.0,
    )
end

function copy_chamber(c::ChamberSpec)::ChamberSpec
    return ChamberSpec(
        c.enabled, c.radius, c.half_length, c.inner_radius, c.screen_ef,
        c.resistivity, c.wall_thickness, c.time_ms, c.n_axial, c.n_radial,
        copy(c.ring_R), copy(c.ring_Z), copy(c.ring_I), copy(c.ring_ds),
        c.tau1_ms, c.peak_k_ka_m,
    )
end

mutable struct TopologyScene
    preset_id::Int32
    sources::Vector{SourceSpec}
    selected_source::Int32
    use_custom_expr::Bool
    expr_code::String
    expr_prog::ExprProgram
    expr_ok::Bool
    expr_err::String
    bmin::Vec3
    bmax::Vec3
    roi_min::Vec3
    roi_max::Vec3
    chamber::ChamberSpec
end

function TopologyScene(; preset_id::Int32 = PRESET_HELMHOLTZ)
    ok, err, prog = compile_expr_program(EXPR_TEMPLATES[1])
    scene = TopologyScene(
        preset_id, SourceSpec[], Int32(1), false,
        EXPR_TEMPLATES[1], prog, ok, err,
        Vec3(-1.8, -1.8, -1.8), Vec3(1.8, 1.8, 1.8),
        Vec3(-0.3, -0.3, -0.3), Vec3(0.3, 0.3, 0.3),
        default_chamber(; enabled = false),
    )
    load_preset!(scene, preset_id)
    return scene
end

function set_custom_expr!(scene::TopologyScene, code::String)::Bool
    scene.expr_code = code
    ok, err, prog = compile_expr_program(code)
    scene.expr_prog = prog
    scene.expr_ok = ok
    scene.expr_err = err
    return ok
end

function add_source!(scene::TopologyScene, kind::Int32)::Int32
    s = default_source(
        kind; label = SOURCE_KIND_NAMES[Int(kind)] * " " *
            string(length(scene.sources) + 1)
    )
    push!(scene.sources, s)
    scene.selected_source = Int32(length(scene.sources))
    return scene.selected_source
end

function load_preset!(scene::TopologyScene, preset_id::Int32)::Nothing
    pid = clamp(preset_id, Int32(1), Int32(length(PRESET_NAMES)))
    scene.preset_id = pid
    scene.use_custom_expr = false
    empty!(scene.sources)
    if pid == PRESET_HELMHOLTZ
        push!(scene.sources, default_source(SRC_HELMHOLTZ; label = "Helmholtz Coils"))
        scene.bmin = Vec3(-1.8, -1.8, -1.8)
        scene.bmax = Vec3(1.8, 1.8, 1.8)
        scene.roi_min = Vec3(-0.18, -0.18, -0.18)
        scene.roi_max = Vec3(0.18, 0.18, 0.18)
    elseif pid == PRESET_ANTI_HELMHOLTZ
        s = default_source(SRC_ANTI_HELMHOLTZ; label = "Anti-Helmholtz Pair")
        push!(scene.sources, s)
        scene.bmin = Vec3(-1.8, -1.8, -1.8)
        scene.bmax = Vec3(1.8, 1.8, 1.8)
        scene.roi_min = Vec3(-0.35, -0.35, -0.35)
        scene.roi_max = Vec3(0.35, 0.35, 0.35)
    elseif pid == PRESET_MIRROR
        s = SourceSpec(
            SRC_HELMHOLTZ, true, "Mirror Coils",
            Vec3(0.0, 0.0, 0.0), Vec3(0.0, 0.0, 1.0),
            0.8, 2.2, 1.0e3, 0.0, 0.0, 0.0, 0.0,
        )
        push!(scene.sources, s)
        scene.bmin = Vec3(-1.5, -1.5, -2.0)
        scene.bmax = Vec3(1.5, 1.5, 2.0)
        scene.roi_min = Vec3(-0.25, -0.25, -0.8)
        scene.roi_max = Vec3(0.25, 0.25, 0.8)
    elseif pid == PRESET_BOTTLE
        s_end = SourceSpec(
            SRC_HELMHOLTZ, true, "Mirror Ends",
            Vec3(0.0, 0.0, 0.0), Vec3(0.0, 0.0, 1.0),
            0.7, 2.4, 1.0e3, 0.0, 0.0, 0.0, 0.0,
        )
        s_mid = SourceSpec(
            SRC_LOOP, true, "Center Coil",
            Vec3(0.0, 0.0, 0.0), Vec3(0.0, 0.0, 1.0),
            0.9, 0.0, 500.0, 0.0, 0.0, 0.0, 0.0,
        )
        push!(scene.sources, s_end)
        push!(scene.sources, s_mid)
        scene.bmin = Vec3(-1.5, -1.5, -2.0)
        scene.bmax = Vec3(1.5, 1.5, 2.0)
        scene.roi_min = Vec3(-0.25, -0.25, -0.8)
        scene.roi_max = Vec3(0.25, 0.25, 0.8)
    elseif pid == PRESET_FLARE
        push!(scene.sources, default_source(SRC_FLARE; label = "FLARE PF/EF + Ip"))
        scene.bmin = Vec3(-1.6, -1.6, -1.0)
        scene.bmax = Vec3(1.6, 1.6, 1.0)
        scene.roi_min = Vec3(0.55, -0.25, -0.25)
        scene.roi_max = Vec3(1.05, 0.25, 0.25)
        scene.chamber = default_chamber(; enabled = true)
    elseif pid == PRESET_SOLOVEV
        push!(scene.sources, default_source(SRC_SOLOVEV; label = "Solov'ev Core"))
        scene.bmin = Vec3(-3.0, -3.0, -1.8)
        scene.bmax = Vec3(3.0, 3.0, 1.8)
        scene.roi_min = Vec3(1.3, -0.3, -0.4)
        scene.roi_max = Vec3(2.3, 0.3, 0.4)
    elseif pid == PRESET_FADEEV
        push!(scene.sources, default_source(SRC_FADEEV; label = "Fadeev Island"))
        scene.bmin = Vec3(-3.2, -1.5, -2.0)
        scene.bmax = Vec3(3.2, 1.5, 2.0)
        scene.roi_min = Vec3(-1.0, -0.2, -0.5)
        scene.roi_max = Vec3(1.0, 0.2, 0.5)
    elseif pid == PRESET_DIPOLE_GUIDE
        st, ct = sincos(25.0 * (Float64(pi) / 180.0))
        d = SourceSpec(
            SRC_DIPOLE, true, "Tilted Dipole",
            Vec3(0.0, 0.0, 0.0), Vec3(st, 0.0, ct),
            0.25, 0.0, 1.0e4, 0.0, 0.0, 0.0, 0.0,
        )
        u = SourceSpec(
            SRC_UNIFORM, true, "Guide Field",
            Vec3(0.0, 0.0, 0.0), Vec3(0.0, 0.0, 1.0),
            0.0, 0.0, 2.0e-4, 0.0, 0.0, 0.0, 0.0,
        )
        push!(scene.sources, d)
        push!(scene.sources, u)
        scene.bmin = Vec3(-2.0, -2.0, -2.0)
        scene.bmax = Vec3(2.0, 2.0, 2.0)
        scene.roi_min = Vec3(-0.6, -0.6, -0.6)
        scene.roi_max = Vec3(0.6, 0.6, 0.6)
    else
        push!(scene.sources, default_source(SRC_CUBOID_MAGNET; label = "Cuboid Magnet"))
        scene.bmin = Vec3(-1.8, -1.8, -1.8)
        scene.bmax = Vec3(1.8, 1.8, 1.8)
        scene.roi_min = Vec3(-0.25, -0.25, -0.4)
        scene.roi_max = Vec3(0.25, 0.25, 0.4)
    end
    scene.selected_source = Int32(1)
    if pid != PRESET_FLARE
        scene.chamber = default_chamber(; enabled = false)
    end
    update_chamber_cache!(scene)
    return nothing
end
