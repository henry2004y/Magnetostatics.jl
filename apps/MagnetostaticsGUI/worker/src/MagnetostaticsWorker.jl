module MagnetostaticsWorker

using LinearAlgebra
using Magnetostatics
using Random
using StaticArrays
using Strata

include(joinpath(@__DIR__, "..", "..", "src", "worker_protocol.jl"))

export WorkerEngineState, worker_handle_step!, run_worker_loop
export mg_shm_spec, WORKER_TASK_RECON_AXI, WORKER_TASK_RECON_3D, WORKER_TASK_RECON_GSR
export WORKER_TASK_FFT, WORKER_TASK_POISSON, WORKER_TASK_CONDUCTING_SPHERE
export WORKER_TASK_CONDUCTING_CYLINDER
export WORKER_VIEW_RECON, WORKER_VIEW_ERROR, WORKER_VIEW_SIGMA
export WPARAM_TASK, WPARAM_REG, WPARAM_GRID_N, WPARAM_NOISE
export WPARAM_LENGTH_SCALE, WPARAM_VIEW_MODE, WACT_SOLVE

mutable struct WorkerEngineState
    task_id::Int32
    view_mode::Int32
    grid_n::Int32
    reg::Float64
    noise::Float64
    length_scale::Float64
    next_task_id::Int32
    next_view_mode::Int32
    next_grid_n::Int32
    next_reg::Float64
    next_noise::Float64
    next_length_scale::Float64
    solve_count::Int64
    pending_solve::Bool
    running::Bool
end

function WorkerEngineState()
    return WorkerEngineState(
        WORKER_TASK_RECON_AXI,
        WORKER_VIEW_RECON,
        Int32(12),
        1.0e-6,
        0.01,
        0.7,
        WORKER_TASK_RECON_AXI,
        WORKER_VIEW_RECON,
        Int32(12),
        1.0e-6,
        0.01,
        0.7,
        Int64(0),
        false,
        true,
    )
end

function _fill_tex_from_grid!(
        b::Strata.ShmBridge, grid::Matrix{Float64},
    )::Tuple{Float64, Float64}
    tex = Strata.shm_writer_texture(b)
    tw = Int(b.spec.tex_w)
    th = Int(b.spec.tex_h)
    lo = Inf
    hi = -Inf
    @inbounds for v in grid
        if isfinite(v)
            v < lo && (lo = v)
            v > hi && (hi = v)
        end
    end
    if !isfinite(lo) || !isfinite(hi)
        lo = 0.0
        hi = 1.0
    elseif hi <= lo
        hi = lo + 1.0e-9
    end
    inv_span = 1.0 / (hi - lo)
    @inbounds for iy in 1:th, ix in 1:tw
        val = grid[ix, iy]
        u = isfinite(val) ? Float32(clamp((val - lo) * inv_span, 0.0, 1.0)) : 0.0f0
        pix_y = th - iy + 1
        tex.pixels[(pix_y - 1) * tw + ix] =
            Strata.colormap_sample(Strata.CMAP_PLASMA, u).argb
    end
    return (lo, hi)
end

function _interp_3d_y0(
        B::Array{Float64, 4},
        xs::AbstractRange,
        ys::AbstractRange,
        zs::AbstractRange,
        x::Float64,
        z::Float64,
    )::Float64
    nx = length(xs)
    ny = length(ys)
    nz = length(zs)
    fx = clamp((x - first(xs)) / step(xs) + 1.0, 1.0, Float64(nx))
    fy = clamp((0.0 - first(ys)) / step(ys) + 1.0, 1.0, Float64(ny))
    fz = clamp((z - first(zs)) / step(zs) + 1.0, 1.0, Float64(nz))
    i0 = clamp(floor(Int, fx), 1, nx - 1)
    j0 = clamp(floor(Int, fy), 1, ny - 1)
    k0 = clamp(floor(Int, fz), 1, nz - 1)
    tx = fx - i0
    ty = fy - j0
    tz = fz - k0
    val = 0.0
    @inbounds for c in 1:3
        v000 = B[c, i0, j0, k0]
        v100 = B[c, i0 + 1, j0, k0]
        v001 = B[c, i0, j0, k0 + 1]
        v101 = B[c, i0 + 1, j0, k0 + 1]
        v010 = B[c, i0, j0 + 1, k0]
        v110 = B[c, i0 + 1, j0 + 1, k0]
        v011 = B[c, i0, j0 + 1, k0 + 1]
        v111 = B[c, i0 + 1, j0 + 1, k0 + 1]
        c0 = (1.0 - tx) * (1.0 - tz) * v000 + tx * (1.0 - tz) * v100 +
            (1.0 - tx) * tz * v001 + tx * tz * v101
        c1 = (1.0 - tx) * (1.0 - tz) * v010 + tx * (1.0 - tz) * v110 +
            (1.0 - tx) * tz * v011 + tx * tz * v111
        vc = (1.0 - ty) * c0 + ty * c1
        val += vc * vc
    end
    return sqrt(val)
end

function _fmt_num(x::Float64)::String
    isfinite(x) || return "NaN"
    return string(round(x; sigdigits = 4))
end

function _write_result!(
        b::Strata.ShmBridge,
        st::WorkerEngineState,
        grid_recon::Matrix{Float64},
        grid_err::Matrix{Float64},
        grid_sig::Matrix{Float64},
        cut_x::Vector{Float64},
        cut_y1::Vector{Float64},
        cut_y2::Vector{Float64},
        time_ms::Float64,
        rms_err::Float64,
        max_err::Float64,
        max_sig::Float64,
        residual::Float64,
        n_samples::Int,
        extra_label::String,
        extra_val::String,
        extra_unit::String,
    )::Nothing
    eff_view = worker_normalize_view(st.task_id, st.view_mode)
    active = if eff_view == WORKER_VIEW_ERROR
        grid_err
    elseif eff_view == WORKER_VIEW_SIGMA
        grid_sig
    else
        grid_recon
    end
    has_unc = worker_task_has_uncertainty(st.task_id)
    fmin, fmax = _fill_tex_from_grid!(b, active)
    sc = Strata.shm_writer_scalars(b)
    @inbounds begin
        sc[WSCAL_TASK] = Float64(st.task_id)
        sc[WSCAL_SOLVE_COUNT] = Float64(st.solve_count)
        sc[WSCAL_TIME_MS] = time_ms
        sc[WSCAL_RMS_ERR] = rms_err
        sc[WSCAL_MAX_ERR] = max_err
        sc[WSCAL_MAX_SIGMA] = has_unc ? max_sig : 0.0
        sc[WSCAL_RESIDUAL] = residual
        sc[WSCAL_FIELD_MIN] = fmin
        sc[WSCAL_FIELD_MAX] = fmax
        sc[WSCAL_GRID_N] = Float64(st.grid_n)
        sc[WSCAL_REG] = st.reg
        sc[WSCAL_NOISE] = st.noise
        sc[WSCAL_VIEW_MODE] = Float64(eff_view)
        sc[WSCAL_NSAMPLES] = Float64(n_samples)
        sc[WSCAL_LSCALE] = st.length_scale
        sc[WSCAL_STATUS] = 1.0
    end
    slen = min(length(cut_x), WORKER_SERIES_LEN)
    xs = Strata.shm_writer_xs(b)
    y1 = Strata.shm_writer_ys(b, 1)
    y2 = Strata.shm_writer_ys(b, 2)
    @inbounds for i in 1:slen
        xs[i] = cut_x[i]
        y1[i] = cut_y1[i]
        y2[i] = cut_y2[i]
    end
    cells = fill("", WORKER_TABLE_ROWS, WORKER_TABLE_COLS)
    cells[1, 1] = "Solver"; cells[1, 2] = worker_task_name(st.task_id)
    cells[2, 1] = "Time"; cells[2, 2] = _fmt_num(time_ms); cells[2, 3] = "ms"
    if st.task_id == WORKER_TASK_CONDUCTING_SPHERE
        cells[3, 1] = "Int RMS"; cells[3, 2] = _fmt_num(rms_err); cells[3, 3] = "T"
        cells[4, 1] = "Int Max"; cells[4, 2] = _fmt_num(max_err); cells[4, 3] = "T"
    else
        cells[3, 1] = "RMS Err"; cells[3, 2] = _fmt_num(rms_err); cells[3, 3] = "T"
        cells[4, 1] = "Max Err"; cells[4, 2] = _fmt_num(max_err); cells[4, 3] = "T"
    end
    if has_unc
        cells[5, 1] = "Max σ"; cells[5, 2] = _fmt_num(max_sig); cells[5, 3] = "T"
    elseif st.task_id == WORKER_TASK_RECON_GSR
        cells[5, 1] = "Max |A|"; cells[5, 2] = _fmt_num(max_sig); cells[5, 3] = "T·m"
    elseif st.task_id == WORKER_TASK_CONDUCTING_SPHERE
        cells[5, 1] = "Max |B_ind|"; cells[5, 2] = _fmt_num(max_sig); cells[5, 3] = "T"
    end
    cells[6, 1] = "Samples"; cells[6, 2] = string(n_samples)
    cells[7, 1] = extra_label; cells[7, 2] = extra_val; cells[7, 3] = extra_unit
    cells[8, 1] = "View"; cells[8, 2] = worker_view_name(st.task_id, eff_view)
    Strata.shm_publish_table!(b, cells)
    Strata.shm_writer_set_meta!(b, time_ms * 1.0e-3, st.solve_count, Int32(slen), Int32(1))
    Strata.shm_publish!(b)
    return nothing
end

function _solve_recon_axi!(b::Strata.ShmBridge, st::WorkerEngineState)::String
    t0 = time_ns()
    truth = SolovevEquilibrium(1.0, 1.8, 1.4, 1.2)
    dom = (1.1, 2.5, -0.8, 0.8)
    n_side = clamp(Int(st.grid_n) ÷ 2, 4, 7)
    Rs = range(dom[1] + 0.05, dom[2] - 0.05; length = n_side)
    Zs = range(dom[3] + 0.05, dom[4] - 0.05; length = n_side)
    npts = n_side * n_side
    pos = Matrix{Float64}(undef, npts, 2)
    Bobs = Matrix{Float64}(undef, npts, 3)
    rng = MersenneTwister(42)
    idx = 0
    bmax = 0.0
    for R in Rs, Z in Zs
        idx += 1
        bt = truth(SA[R, 0.0, Z])
        pos[idx, 1] = R
        pos[idx, 2] = Z
        Bobs[idx, 1] = bt[1]
        Bobs[idx, 2] = bt[2]
        Bobs[idx, 3] = bt[3]
        bm = norm(bt)
        bm > bmax && (bmax = bm)
    end
    sig = max(st.noise * bmax, 1.0e-9)
    if st.noise > 0.0
        Bobs .+= sig .* randn(rng, size(Bobs))
    end
    unc = fill(sig, size(Bobs))
    rec = reconstruct_axisymmetric_field(
        pos, Bobs;
        domain = dom,
        length_scale = max(st.length_scale, 0.25),
        regularization = max(st.reg, 1.0e-10),
        uncertainties = unc,
        store_covariance = true,
    )
    gr = zeros(Float64, WORKER_TEX_W, WORKER_TEX_H)
    ge = zeros(Float64, WORKER_TEX_W, WORKER_TEX_H)
    gs = zeros(Float64, WORKER_TEX_W, WORKER_TEX_H)
    Rgrid = range(dom[1], dom[2]; length = WORKER_TEX_W)
    Zgrid = range(dom[3], dom[4]; length = WORKER_TEX_H)
    sum_e2 = 0.0
    max_e = 0.0
    max_s = 0.0
    for j in 1:WORKER_TEX_H, i in 1:WORKER_TEX_W
        R = Rgrid[i]
        Z = Zgrid[j]
        br = rec(SA[R, 0.0, Z])
        bt = truth(SA[R, 0.0, Z])
        err = norm(br - bt)
        gr[i, j] = norm(br)
        ge[i, j] = err
        sum_e2 += err * err
        err > max_e && (max_e = err)
        cov = field_covariance(rec, (R, Z))
        sval = sqrt(max(tr(cov), 0.0))
        gs[i, j] = sval
        sval > max_s && (max_s = sval)
    end
    rms_e = sqrt(sum_e2 / (WORKER_TEX_W * WORKER_TEX_H))
    cx = collect(range(dom[1], dom[2]; length = WORKER_SERIES_LEN))
    cy1 = [norm(rec(SA[R, 0.0, 0.0])) for R in cx]
    cy2 = if st.view_mode == WORKER_VIEW_SIGMA
        [sqrt(max(tr(field_covariance(rec, (R, 0.0))), 0.0)) for R in cx]
    else
        [norm(truth(SA[R, 0.0, 0.0])) for R in cx]
    end
    dt_ms = (time_ns() - t0) * 1.0e-6
    _write_result!(
        b, st, gr, ge, gs, cx, cy1, cy2, dt_ms, rms_e, max_e, max_s, rms_e, npts,
        "Model", "Solovev", "",
    )
    return "ReconAxi done: n=$(npts), rms=$(_fmt_num(rms_e)) T"
end

function _solve_recon_3d!(b::Strata.ShmBridge, st::WorkerEngineState)::String
    t0 = time_ns()
    truth = Dipole(SA[0.0, 0.0, 6.0e4], SA[0.0, 0.0, -2.5])
    dom = (-0.8, 0.8, -0.8, 0.8, -0.8, 0.8)
    n_side = clamp(Int(st.grid_n) ÷ 4, 3, 4)
    xs = range(-0.7, 0.7; length = n_side)
    npts = n_side^3
    pos = Matrix{Float64}(undef, npts, 3)
    Bobs = Matrix{Float64}(undef, npts, 3)
    rng = MersenneTwister(43)
    idx = 0
    bmax = 0.0
    for x in xs, y in xs, z in xs
        idx += 1
        bt = truth(SA[x, y, z])
        pos[idx, 1] = x
        pos[idx, 2] = y
        pos[idx, 3] = z
        Bobs[idx, 1] = bt[1]
        Bobs[idx, 2] = bt[2]
        Bobs[idx, 3] = bt[3]
        bm = norm(bt)
        bm > bmax && (bmax = bm)
    end
    sig = max(st.noise * bmax, 1.0e-9)
    if st.noise > 0.0
        Bobs .+= sig .* randn(rng, size(Bobs))
    end
    rec = reconstruct_field_3d(
        pos, Bobs;
        domain = dom,
        length_scale = max(st.length_scale, 0.4),
        regularization = max(st.reg, 1.0e-10),
        uncertainties = fill(sig, size(Bobs)),
        model = :div_free,
        store_covariance = true,
    )
    gr = zeros(Float64, WORKER_TEX_W, WORKER_TEX_H)
    ge = zeros(Float64, WORKER_TEX_W, WORKER_TEX_H)
    gs = zeros(Float64, WORKER_TEX_W, WORKER_TEX_H)
    xg = range(dom[1], dom[2]; length = WORKER_TEX_W)
    zg = range(dom[5], dom[6]; length = WORKER_TEX_H)
    sum_e2 = 0.0
    max_e = 0.0
    max_s = 0.0
    for j in 1:WORKER_TEX_H, i in 1:WORKER_TEX_W
        pt = SA[xg[i], 0.0, zg[j]]
        br = rec(pt)
        bt = truth(pt)
        err = norm(br - bt)
        gr[i, j] = norm(br)
        ge[i, j] = err
        sum_e2 += err * err
        err > max_e && (max_e = err)
        sval = if (i % 4 == 1 && j % 4 == 1) || st.view_mode == WORKER_VIEW_SIGMA
            sqrt(max(tr(field_covariance(rec, pt)), 0.0))
        else
            0.0
        end
        gs[i, j] = sval
        sval > max_s && (max_s = sval)
    end
    if st.view_mode != WORKER_VIEW_SIGMA
        for j in 1:WORKER_TEX_H, i in 1:WORKER_TEX_W
            i0 = min(WORKER_TEX_W, 1 + 4 * ((i - 1) ÷ 4))
            j0 = min(WORKER_TEX_H, 1 + 4 * ((j - 1) ÷ 4))
            gs[i, j] = gs[i0, j0]
        end
    end
    rms_e = sqrt(sum_e2 / (WORKER_TEX_W * WORKER_TEX_H))
    cx = collect(range(dom[1], dom[2]; length = WORKER_SERIES_LEN))
    cy1 = [norm(rec(SA[x, 0.0, 0.0])) for x in cx]
    cy2 = if st.view_mode == WORKER_VIEW_SIGMA
        [sqrt(max(tr(field_covariance(rec, SA[x, 0.0, 0.0])), 0.0)) for x in cx]
    else
        [norm(truth(SA[x, 0.0, 0.0])) for x in cx]
    end
    dt_ms = (time_ns() - t0) * 1.0e-6
    _write_result!(
        b, st, gr, ge, gs, cx, cy1, cy2, dt_ms, rms_e, max_e, max_s, rms_e, npts,
        "Model", "Div-Free 3D", "",
    )
    return "Recon3D done: n=$(npts), rms=$(_fmt_num(rms_e)) T"
end

function _solve_recon_gsr!(b::Strata.ShmBridge, st::WorkerEngineState)::String
    t0 = time_ns()
    ex = normalize(SVector(1.0, 0.0, 0.0))
    ez = normalize(SVector(0.0, 0.0, 1.0))
    frame = hcat(ex, cross(ez, ex), ez)
    origin = SVector(0.0, 0.0, 0.0)
    mu0 = Magnetostatics.μ₀
    Afun(x, y) = 0.001x^2 - 0.0005y^2 + 0.0003x * y + 0.001x + 0.0005y
    Bzfun(a) = 0.01 + 0.2a
    Ptfun(a) = 1000.0 - 0.001a / mu0
    pfun(x, y) = Ptfun(Afun(x, y)) - Bzfun(Afun(x, y))^2 / (2.0 * mu0)
    bfun(x, y) = SVector(
        0.0005 - 0.001y + 0.0003x,
        -0.002x - 0.001 - 0.0003y,
        Bzfun(Afun(x, y)),
    )
    npts = 31
    times = collect(range(0.0, 1.0; length = npts))
    xs = 2.0 .* (times .- 0.5)
    Bobs = [bfun(x, 0.0)[k] for x in xs, k in 1:3]
    pressures = [pfun(x, 0.0) for x in xs]
    if st.noise > 0.0
        rng = MersenneTwister(44)
        bscale = 1.0e-4 * st.noise
        Bobs .+= bscale .* randn(rng, size(Bobs))
    end
    ys = collect(range(-0.1, 0.1; length = 31))
    gsr = reconstruct_grad_shafranov(
        times, Bobs, pressures;
        crossing_velocity = 2.0 * ex,
        invariant_axis = ez,
        origin = origin,
        y = ys,
        spatial_degree = 2,
        pressure_degree = 1,
        axial_degree = 1,
    )
    gr = zeros(Float64, WORKER_TEX_W, WORKER_TEX_H)
    ge = zeros(Float64, WORKER_TEX_W, WORKER_TEX_H)
    gs = zeros(Float64, WORKER_TEX_W, WORKER_TEX_H)
    xg = range(-1.0, 1.0; length = WORKER_TEX_W)
    yg = range(-0.1, 0.1; length = WORKER_TEX_H)
    sum_e2 = 0.0
    max_e = 0.0
    for j in 1:WORKER_TEX_H, i in 1:WORKER_TEX_W
        pt = origin + frame * SVector(xg[i], yg[j], 0.0)
        br = gsr(pt)
        bt = bfun(xg[i], yg[j])
        err = norm(br - bt)
        gr[i, j] = norm(br)
        ge[i, j] = err
        gs[i, j] = abs(flux_function(gsr, pt))
        sum_e2 += err * err
        err > max_e && (max_e = err)
    end
    rms_e = sqrt(sum_e2 / (WORKER_TEX_W * WORKER_TEX_H))
    max_flux = maximum(gs)
    cx = collect(range(-1.0, 1.0; length = WORKER_SERIES_LEN))
    cy1 = [norm(gsr(origin + frame * SVector(x, 0.0, 0.0))) for x in cx]
    cy2 = [norm(bfun(x, 0.0)) for x in cx]
    dt_ms = (time_ns() - t0) * 1.0e-6
    res_rms = Float64(gsr.diagnostics.gs_residual_rms)
    _write_result!(
        b, st, gr, ge, gs, cx, cy1, cy2, dt_ms, rms_e, max_e, max_flux, res_rms, npts,
        "GS Res", _fmt_num(res_rms), "T/m",
    )
    return "GSR done: rms=$(_fmt_num(rms_e)) T, gs_res=$(_fmt_num(res_rms))"
end

function _solve_fft!(b::Strata.ShmBridge, st::WorkerEngineState)::String
    t0 = time_ns()
    n = clamp(Int(st.grid_n), 8, 20)
    xs = range(-1.0, 1.0; length = n)
    ys = range(-1.0, 1.0; length = n)
    zs = range(-1.0, 1.0; length = n)
    wire_I = 1.0e3
    wire_w = 0.25
    J = set_current_wire(xs, ys, zs, SA[0.0, 0.0, 0.0], SA[0.0, 1.0, 0.0], wire_I, wire_w)
    B = solve(FFTSolver(OpenBoundary()), J, xs, ys, zs)
    ref = InfiniteWire(wire_I, wire_w, SA[0.0, 0.0, 0.0], SA[0.0, 1.0, 0.0])
    gr = zeros(Float64, WORKER_TEX_W, WORKER_TEX_H)
    ge = zeros(Float64, WORKER_TEX_W, WORKER_TEX_H)
    gs = zeros(Float64, WORKER_TEX_W, WORKER_TEX_H)
    xg = range(-1.0, 1.0; length = WORKER_TEX_W)
    zg = range(-1.0, 1.0; length = WORKER_TEX_H)
    sum_e2 = 0.0
    max_e = 0.0
    for j in 1:WORKER_TEX_H, i in 1:WORKER_TEX_W
        xv, zv = xg[i], zg[j]
        bv = _interp_3d_y0(B, xs, ys, zs, xv, zv)
        rr = hypot(xv, zv)
        bt = rr > 0.35 ? norm(ref(SA[xv, 0.0, zv])) : bv
        err = abs(bv - bt)
        gr[i, j] = bv
        ge[i, j] = err
        sum_e2 += err * err
        err > max_e && (max_e = err)
    end
    rms_e = sqrt(sum_e2 / (WORKER_TEX_W * WORKER_TEX_H))
    cx = collect(range(-1.0, 1.0; length = WORKER_SERIES_LEN))
    cy1 = [_interp_3d_y0(B, xs, ys, zs, x, 0.0) for x in cx]
    cy2 = [
        abs(x) > 0.35 ? norm(ref(SA[x, 0.0, 0.0])) :
            _interp_3d_y0(B, xs, ys, zs, x, 0.0) for x in cx
    ]
    dt_ms = (time_ns() - t0) * 1.0e-6
    _write_result!(
        b, st, gr, ge, gs, cx, cy1, cy2, dt_ms, rms_e, max_e, 0.0, rms_e, n^3,
        "Grid", "$(n)^3", "cells",
    )
    return "FFTSolver done: $(n)^3 cells in $(_fmt_num(dt_ms)) ms"
end

function _solve_poisson!(b::Strata.ShmBridge, st::WorkerEngineState)::String
    t0 = time_ns()
    n = clamp(Int(st.grid_n), 9, 21)
    xs = range(-1.0, 1.0; length = n)
    ys = range(-1.0, 1.0; length = n)
    zs = range(-1.0, 1.0; length = n)
    wire_I = 1.0e3
    wire_w = 0.25
    J = set_current_wire(xs, ys, zs, SA[0.0, 0.0, 0.0], SA[0.0, 1.0, 0.0], wire_I, wire_w)
    A_bc = multipole_boundary(J, xs, ys, zs; order = 2)
    ps = PoissonSolver(xs, ys, zs; alg = DSTFactorization())
    A = solve(ps, J; boundary = A_bc)
    B = compute_curl(A, xs, ys, zs)
    ref = InfiniteWire(wire_I, wire_w, SA[0.0, 0.0, 0.0], SA[0.0, 1.0, 0.0])
    gr = zeros(Float64, WORKER_TEX_W, WORKER_TEX_H)
    ge = zeros(Float64, WORKER_TEX_W, WORKER_TEX_H)
    gs = zeros(Float64, WORKER_TEX_W, WORKER_TEX_H)
    xg = range(-0.9, 0.9; length = WORKER_TEX_W)
    zg = range(-0.9, 0.9; length = WORKER_TEX_H)
    sum_e2 = 0.0
    max_e = 0.0
    for j in 1:WORKER_TEX_H, i in 1:WORKER_TEX_W
        xv, zv = xg[i], zg[j]
        bv = _interp_3d_y0(B, xs, ys, zs, xv, zv)
        rr = hypot(xv, zv)
        bt = rr > 0.35 ? norm(ref(SA[xv, 0.0, zv])) : bv
        err = abs(bv - bt)
        gr[i, j] = bv
        ge[i, j] = err
        sum_e2 += err * err
        err > max_e && (max_e = err)
    end
    rms_e = sqrt(sum_e2 / (WORKER_TEX_W * WORKER_TEX_H))
    cx = collect(range(-0.9, 0.9; length = WORKER_SERIES_LEN))
    cy1 = [_interp_3d_y0(B, xs, ys, zs, x, 0.0) for x in cx]
    cy2 = [
        abs(x) > 0.35 ? norm(ref(SA[x, 0.0, 0.0])) :
            _interp_3d_y0(B, xs, ys, zs, x, 0.0) for x in cx
    ]
    dt_ms = (time_ns() - t0) * 1.0e-6
    _write_result!(
        b, st, gr, ge, gs, cx, cy1, cy2, dt_ms, rms_e, max_e, 0.0, rms_e, n^3,
        "Alg", "DST RODFT00", "",
    )
    return "PoissonSolver DST done: $(n)^3 cells in $(_fmt_num(dt_ms)) ms"
end

function _solve_conducting_sphere!(b::Strata.ShmBridge, st::WorkerEngineState)::String
    t0 = time_ns()
    nth = clamp(Int(st.grid_n) ÷ 2, 6, 10)
    nph = clamp(Int(st.grid_n), 10, 16)
    sph_r = 0.85
    bc = ConductingSphere(SA[0.0, 0.0, 0.0], sph_r, nth, nph)
    loop = CurrentLoop(0.9, 2.0e3, SA[0.0, 0.0, 1.75], SA[0.0, 0.0, 1.0])
    kmesh = compute_surface_current(bc, loop)
    bs = BiotSavart()
    gr = zeros(Float64, WORKER_TEX_W, WORKER_TEX_H)
    ge = zeros(Float64, WORKER_TEX_W, WORKER_TEX_H)
    gs = zeros(Float64, WORKER_TEX_W, WORKER_TEX_H)
    xg = range(-1.8, 1.8; length = WORKER_TEX_W)
    zg = range(-1.8, 1.8; length = WORKER_TEX_H)
    sum_e2 = 0.0
    max_e = 0.0
    n_int = 0
    for j in 1:WORKER_TEX_H, i in 1:WORKER_TEX_W
        xv, zv = xg[i], zg[j]
        pt = SA[xv, 0.0, zv]
        b_inc = solve(bs, loop, pt)
        b_ind = solve(bs, kmesh, pt)
        b_tot = b_inc + b_ind
        rr = hypot(xv, zv)
        bmag = rr < sph_r * 0.9 ? 0.0 : norm(b_tot)
        gr[i, j] = bmag
        ge[i, j] = norm(b_ind)
        gs[i, j] = norm(b_inc)
        if rr < sph_r * 0.8
            err = norm(b_tot)
            sum_e2 += err * err
            err > max_e && (max_e = err)
            n_int += 1
        end
    end
    rms_e = n_int > 0 ? sqrt(sum_e2 / n_int) : 0.0
    max_ind = maximum(ge)
    cx = collect(range(-1.8, 1.8; length = WORKER_SERIES_LEN))
    cy1 = [
        hypot(x, 1.05) < sph_r * 0.9 ? 0.0 :
            norm(solve(bs, loop, SA[x, 0.0, 1.05]) + solve(bs, kmesh, SA[x, 0.0, 1.05]))
            for x in cx
    ]
    cy2 = [norm(solve(bs, loop, SA[x, 0.0, 1.05])) for x in cx]
    dt_ms = (time_ns() - t0) * 1.0e-6
    npatches = nth * nph
    _write_result!(
        b, st, gr, ge, gs, cx, cy1, cy2, dt_ms, rms_e, max_e, max_ind, rms_e, npatches,
        "Patches", string(npatches), "BEM",
    )
    return "ConductingSphere done: $(npatches) patches in $(_fmt_num(dt_ms)) ms"
end

function _solve_conducting_cylinder!(b::Strata.ShmBridge, st::WorkerEngineState)::String
    t0 = time_ns()
    n_ax = clamp(Int(st.grid_n) * 2, 16, 48)
    n_rad = clamp(Int(st.grid_n), 8, 24)
    bc = ConductingCylinder(
        1.15, 0.6; n_axial = n_ax, n_radial = n_rad,
        resistivity = 7.2e-7, wall_thickness = 9.4e-3,
    )
    flare = FLARECoils(;
        R_pf = 0.75, z_pf = 0.4, I_pf = 45.0e3,
        R_ef = 1.3, z_ef = 0.7, I_ef = 12.0e3,
        R_p = 0.75, I_p = 15.0e3,
    )
    taus = wall_time_constants(bc)
    tau1_ms = taus[1] * 1.0e3
    t_soak = max(0.0, (st.length_scale - 0.7) * 0.02)
    field = if t_soak > 1.0e-6
        ecf = solve_eddy_currents(
            bc, flare, _ -> 1.0, range(0.0, t_soak; length = 13);
            screen_ef = false, initial_currents = :flux_conserving,
        )
        Magnetostatics.at(ecf, t_soak)
    else
        solve(bc, flare; screen_ef = false)
    end
    mesh = field.wall_currents.mesh
    M_w = Magnetostatics._mutual_flux_matrix(mesh)
    flare_fast = FLARECoils(;
        R_pf = 0.75, z_pf = 0.4, I_pf = 45.0e3,
        R_ef = 1.3, z_ef = 0.7, I_ef = 0.0,
        R_p = 0.75, I_p = 15.0e3,
    )
    psi_inc_w = Magnetostatics._incident_flux_vector(flare_fast, mesh)
    psi_inc_max = max(maximum(abs, psi_inc_w), 1.0e-12)
    psi_res = M_w * field.wall_currents.currents + psi_inc_w
    rms_w = sqrt(sum(abs2, psi_res) / length(mesh.R)) / psi_inc_max
    max_w = maximum(abs, psi_res) / psi_inc_max
    gr = zeros(Float64, WORKER_TEX_W, WORKER_TEX_H)
    ge = zeros(Float64, WORKER_TEX_W, WORKER_TEX_H)
    gs = zeros(Float64, WORKER_TEX_W, WORKER_TEX_H)
    rg = range(0.05, 1.5; length = WORKER_TEX_W)
    zg = range(-0.85, 0.85; length = WORKER_TEX_H)
    for j in 1:WORKER_TEX_H, i in 1:WORKER_TEX_W
        pt = SA[rg[i], 0.0, zg[j]]
        b_inc = flare(pt)
        b_tot = field(pt)
        b_ind = b_tot - b_inc
        gr[i, j] = min(norm(b_tot), 0.25)
        ge[i, j] = min(norm(b_ind), 0.25)
        gs[i, j] = min(norm(b_inc), 0.25)
    end
    max_ind = maximum(ge)
    cx = collect(range(0.2, 1.4; length = WORKER_SERIES_LEN))
    cy1 = [min(norm(field(SA[r, 0.0, 0.0])), 0.25) for r in cx]
    cy2 = [min(norm(flare(SA[r, 0.0, 0.0])), 0.25) for r in cx]
    dt_ms = (time_ns() - t0) * 1.0e-6
    npanels = length(mesh.R)
    _write_result!(
        b, st, gr, ge, gs, cx, cy1, cy2, dt_ms, rms_w, max_w, max_ind, rms_w, npanels,
        "τ₁", _fmt_num(tau1_ms), "ms",
    )
    return "ConductingCylinder done: $(npanels) rings, τ₁=$(_fmt_num(tau1_ms)) ms " *
        "in $(_fmt_num(dt_ms)) ms"
end

function _apply_cmd!(st::WorkerEngineState, cmd::Strata.ShmCommand)::Nothing
    if cmd.kind == Strata.SHM_CMD_SET_PARAM
        if cmd.param_id == WPARAM_TASK
            st.next_task_id = Int32(clamp(cmd.arg_i64, 1, length(WORKER_TASK_NAMES)))
        elseif cmd.param_id == WPARAM_REG
            cmd.arg_f64 > 0.0 && (st.next_reg = cmd.arg_f64)
        elseif cmd.param_id == WPARAM_GRID_N
            st.next_grid_n = Int32(clamp(cmd.arg_i64, 6, 24))
        elseif cmd.param_id == WPARAM_NOISE
            st.next_noise = clamp(cmd.arg_f64, 0.0, 0.5)
        elseif cmd.param_id == WPARAM_LENGTH_SCALE
            cmd.arg_f64 > 0.0 && (st.next_length_scale = cmd.arg_f64)
        elseif cmd.param_id == WPARAM_VIEW_MODE
            st.next_view_mode = Int32(clamp(cmd.arg_i64, 1, length(WORKER_VIEW_NAMES)))
        end
    elseif cmd.kind == Strata.SHM_CMD_ACTION
        if cmd.arg_i64 == WACT_SOLVE && st.running
            st.task_id = st.next_task_id
            st.view_mode = worker_normalize_view(st.task_id, st.next_view_mode)
            st.grid_n = st.next_grid_n
            st.reg = st.next_reg
            st.noise = st.next_noise
            st.length_scale = st.next_length_scale
            st.pending_solve = true
        end
    elseif cmd.kind == Strata.SHM_CMD_SHUTDOWN
        st.running = false
        st.pending_solve = false
    end
    return nothing
end

function worker_handle_step!(st::WorkerEngineState, b::Strata.ShmBridge)::Bool
    while true
        ok, cmd = Strata.shm_poll_cmd!(b)
        ok || break
        _apply_cmd!(st, cmd)
    end
    (st.running && st.pending_solve) || return false
    st.pending_solve = false
    st.solve_count += Int64(1)
    try
        msg = if st.task_id == WORKER_TASK_RECON_AXI
            _solve_recon_axi!(b, st)
        elseif st.task_id == WORKER_TASK_RECON_3D
            _solve_recon_3d!(b, st)
        elseif st.task_id == WORKER_TASK_RECON_GSR
            _solve_recon_gsr!(b, st)
        elseif st.task_id == WORKER_TASK_FFT
            _solve_fft!(b, st)
        elseif st.task_id == WORKER_TASK_POISSON
            _solve_poisson!(b, st)
        elseif st.task_id == WORKER_TASK_CONDUCTING_SPHERE
            _solve_conducting_sphere!(b, st)
        else
            _solve_conducting_cylinder!(b, st)
        end
        Strata.shm_push_log!(b, msg)
    catch err
        Strata.shm_push_log!(b, "Solve failed: " * sprint(showerror, err))
        sc = Strata.shm_writer_scalars(b)
        sc[WSCAL_STATUS] = -1.0
        sc[WSCAL_TASK] = Float64(st.task_id)
        Strata.shm_writer_set_meta!(b, 0.0, st.solve_count, Int32(0), Int32(0))
        Strata.shm_publish!(b)
    end
    return true
end

function run_worker_loop(
        b::Strata.ShmBridge;
        max_solves::Int64 = Int64(0),
        parent_pid::Int32 = Int32(0),
    )::Nothing
    st = WorkerEngineState()
    Strata.shm_worker_heartbeat!(b, Strata.SHM_STATUS_READY)
    Strata.shm_push_log!(b, "MagnetostaticsWorker ready (pid=$(getpid()))")
    ticks = Int64(0)
    while st.running
        if parent_pid > Int32(0) && ticks % Int64(64) == Int64(0) &&
                !Strata._shm_pid_alive(parent_pid)
            Strata.shm_push_log!(b, "Parent exited; worker stopping.")
            break
        end
        ticks += Int64(1)
        Strata.shm_worker_heartbeat!(b, Strata.SHM_STATUS_READY)
        did = worker_handle_step!(st, b)
        if did && max_solves > Int64(0) && st.solve_count >= max_solves
            break
        end
        did || sleep(0.01)
    end
    Strata.shm_worker_heartbeat!(b, Strata.SHM_STATUS_STOPPED)
    return nothing
end

end # module MagnetostaticsWorker
