const THEME_DARK = Int32(1)
const THEME_LIGHT = Int32(2)
const THEME_STARSHIP = Int32(3)
const THEME_HIGH_CONTRAST = Int32(4)
const THEME_PRESET_NAMES = String["Dark", "Light", "Starship", "High Contrast"]
const DENSITY_NAMES = String["Compact", "Standard", "Comfortable"]
const SIDEBAR_TABS = String["Sources", "Presets", "Custom", "Diag", "Solvers", "Export"]
const EXPORT_RES_NAMES = String["25³ (~0.4 MB)", "41³ (~1.7 MB)", "65³ (~6.6 MB)"]
const EXPORT_RES_DIMS = (25, 41, 65)

_is_light_theme(preset::Int32)::Bool = preset == THEME_LIGHT

function _safe_load_sdf_font(
        path::String, mono_path::String, fallback_path::String,
    )::SDFFontAtlas
    try
        return load_sdf_font(
            path;
            base_px = 40,
            atlas_size = 1536,
            mono_path = mono_path,
            bold_path = "",
            fallback_path = fallback_path,
        )
    catch
        return empty_sdf_atlas()
    end
end

function _load_gui_atlas()::SDFFontAtlas
    baked_cands = (
        joinpath(dirname(Sys.BINDIR), "assets", "fonts", BAKED_ATLAS_FILENAME),
        joinpath(@__DIR__, "..", "assets", "fonts", BAKED_ATLAS_FILENAME),
    )
    for bp in baked_cands
        if isfile(bp)
            atlas = read_baked_atlas(bp)
            atlas.loaded && return atlas
        end
    end
    fpath = ""
    mpath = ""
    strata_dir = pkgdir(Strata)
    if strata_dir !== nothing
        f1 = joinpath(strata_dir, "assets", "fonts", "DejaVuSans.ttf")
        m1 = joinpath(strata_dir, "assets", "fonts", "DejaVuSansMono.ttf")
        isfile(f1) && (fpath = f1)
        isfile(m1) && (mpath = m1)
    end
    isempty(fpath) && return empty_sdf_atlas()
    return _safe_load_sdf_font(fpath, mpath, fpath)
end

function _default_user_dir()::String
    home = homedir()
    d = joinpath(home, ".magnetostatics-gui")
    try
        isdir(d) || mkpath(d)
        return d
    catch
        return tempdir()
    end
end

function _safe_domain(
        xs::Vector{Float64}, y1::Vector{Float64}, y2::Vector{Float64} = Float64[],
    )::PlotDomain
    (isempty(xs) || (isempty(y1) && isempty(y2))) && return PlotDomain(-1.0, 1.0, 0.0, 1.0)
    xmin, xmax = extrema(xs)
    ymin = Inf
    ymax = -Inf
    for v in y1
        if isfinite(v)
            v < ymin && (ymin = v)
            v > ymax && (ymax = v)
        end
    end
    for v in y2
        if isfinite(v)
            v < ymin && (ymin = v)
            v > ymax && (ymax = v)
        end
    end
    (!isfinite(xmin) || !isfinite(xmax) || xmax <= xmin) && (xmin = -1.0; xmax = 1.0)
    if !isfinite(ymin) || !isfinite(ymax) || ymax <= ymin
        pad = isfinite(ymin) ? max(abs(ymin) * 0.1, 1.0) : 1.0
        ymin = isfinite(ymin) ? (ymin - pad) : -1.0
        ymax = isfinite(ymax) ? (ymax + pad) : 1.0
    end
    return PlotDomain(xmin, xmax, ymin, ymax)
end

mutable struct AppState
    scene::TopologyScene
    lines::Vector{FieldLineData}
    slice::SliceData
    slice_hm::HeatmapState
    nulls::Vector{NullPointInfo}
    cut::LineCutData
    metrics::TopologyMetrics
    cam::Camera3D
    sidebar_tab::Int32
    theme_preset::Int32
    ui_density::Int32
    show_slice::Bool
    show_metrics::Bool
    show_roi::Bool
    show_contours::Bool
    slice_plane::Int32
    slice_qty::Int32
    slice_frac::Float32
    n_seeds::Int32
    add_kind_idx::Int32
    export_res_idx::Int32
    code_buf::CodeBuffer
    plot_state::PlotState
    plot_config::PlotConfig
    series_views::Vector{PlotSeriesView}
    source_labels::Vector{String}
    null_summary_str::String
    status_msg::String
    worker::WorkerBridgeState
    mcp::McpServer
    handoff::HandoffState
    in_offscreen_render::Bool
    agent_undo_stack::Vector{AgentSnapshot}
    agent_last_action::String
    dirty::Bool
    slice_dirty::Bool
end

function AppState(;
        preset_id::Int32 = PRESET_HELMHOLTZ,
        theme_preset::Int32 = THEME_DARK,
        ui_density::Int32 = Int32(1),
        sidebar_tab::Int32 = Int32(1),
        show_slice::Bool = true,
        show_metrics::Bool = true,
    )
    scene = TopologyScene(; preset_id = preset_id)
    slice = SliceData(48, 48)
    hm = HeatmapState(48, 48; cmap = CMAP_PLASMA)
    dom = PlotDomain(-1.8, 1.8, 0.0, 1.0)
    app = AppState(
        scene,
        FieldLineData[],
        slice,
        hm,
        NullPointInfo[],
        LineCutData(),
        TopologyMetrics(),
        Camera3D(),
        sidebar_tab,
        theme_preset,
        ui_density,
        show_slice,
        show_metrics,
        true,
        true,
        SLICE_PLANE_XZ,
        SLICE_QTY_LOGB,
        0.5f0,
        Int32(8),
        SRC_LOOP,
        Int32(1),
        CodeBuffer(scene.expr_code; capacity = 16384),
        PlotState(dom),
        PlotConfig(; default_domain = dom),
        PlotSeriesView[],
        String[],
        "Nulls: none",
        "Ready",
        WorkerBridgeState(),
        McpServer(),
        HandoffState(),
        false,
        AgentSnapshot[],
        "",
        true,
        true,
    )
    if preset_id == PRESET_FLARE || preset_id == PRESET_SOLOVEV
        app.slice_plane = SLICE_PLANE_RZ
        app.slice_qty = SLICE_QTY_PSI
    end
    recompute_all!(app)
    return app
end

function _refresh_source_labels!(app::AppState)::Nothing
    empty!(app.source_labels)
    for (i, s) in enumerate(app.scene.sources)
        tag = s.enabled ? "[on] " : "[off] "
        push!(app.source_labels, string(i) * ". " * tag * s.label)
    end
    return nothing
end

function _refresh_plot!(app::AppState)::Nothing
    empty!(app.series_views)
    light = _is_light_theme(app.theme_preset)
    c1 = light ? rgba(185, 28, 28) : rgba(248, 113, 113)
    c2 = light ? rgba(3, 105, 161) : rgba(56, 189, 248)
    push!(
        app.series_views,
        PlotSeriesView(
            app.cut.coords, app.cut.bmag_mt, c1; label = "|B| [mT]", stroke_w = 2.0f0,
        ),
    )
    push!(
        app.series_views,
        PlotSeriesView(
            app.cut.coords, app.cut.bz_mt, c2; label = "Bz [mT]", stroke_w = 1.6f0,
        ),
    )
    dom = _safe_domain(app.cut.coords, app.cut.bmag_mt, app.cut.bz_mt)
    app.plot_config = PlotConfig(;
        title = "1D Field Cut",
        x_label = app.cut.xlabel,
        y_label = "mT",
        kind = PLOT_LINE,
        show_legend = true,
        default_domain = dom,
    )
    app.plot_state = PlotState(dom)
    return nothing
end

function _refresh_null_summary!(app::AppState)::Nothing
    if isempty(app.nulls)
        app.null_summary_str = "Nulls: none in search seeds"
        return nothing
    end
    parts = String[]
    for np in app.nulls
        px = string(round(np.point.x; digits = 3))
        pz = string(round(np.point.z; digits = 3))
        push!(parts, string(np.kind) * "@(" * px * "," * pz * ")")
    end
    app.null_summary_str = "Nulls (" * string(length(app.nulls)) * "): " *
        join(parts, "  ")
    return nothing
end

function recompute_all!(app::AppState)::Nothing
    _refresh_source_labels!(app)
    update_chamber_cache!(app.scene)
    trace_scene_fieldlines!(app.lines, app.scene; n_seeds = Int(app.n_seeds))
    sample_slice!(
        app.slice, app.scene;
        plane = app.slice_plane, qty = app.slice_qty, frac = app.slice_frac,
    )
    update_heatmap!(app.slice_hm, app.slice.values)
    detect_nulls!(app.nulls, app.scene)
    compute_cut_and_metrics!(app.cut, app.metrics, app.scene)
    _refresh_plot!(app)
    _refresh_null_summary!(app)
    app.dirty = false
    app.slice_dirty = false
    return nothing
end

function _apply_theme_and_density!(ui::UIContext, app::AppState)::Nothing
    th = if app.theme_preset == THEME_LIGHT
        light_theme()
    elseif app.theme_preset == THEME_STARSHIP
        starship_theme()
    elseif app.theme_preset == THEME_HIGH_CONTRAST
        high_contrast_theme()
    else
        dark_theme()
    end
    set_theme!(ui, ui.ui_scale == 1.0f0 ? th : scale_theme(th, ui.ui_scale))
    want_den = if app.ui_density == Int32(2)
        DENSITY_STANDARD
    elseif app.ui_density == Int32(3)
        DENSITY_COMFORTABLE
    else
        DENSITY_COMPACT
    end
    set_density!(ui, want_den)
    return nothing
end

function _render_sidebar_tabs!(ui::UIContext, app::AppState)::Nothing
    for row in (1:3, 4:6)
        begin_hstack!(ui; gap = 4.0f0, weight = 0.0f0)
        for i in row
            is_act = app.sidebar_tab == Int32(i)
            if ui_button!(
                    ui, widget_id("ms_side_tab_" * string(i)), SIDEBAR_TABS[i];
                    selected = is_act,
                    variant = is_act ? VARIANT_PRIMARY : VARIANT_SECONDARY,
                    min_w = 0.0f0, height = 24.0f0, weight = 1.0f0,
                )
                app.sidebar_tab = Int32(i)
            end
        end
        end_container!(ui)
    end
    return nothing
end

function _render_sources_tab!(ui::UIContext, app::AppState)::Nothing
    app.add_kind_idx = ui_dropdown!(
        ui, widget_id("ms_add_kind"), app.add_kind_idx, SOURCE_KIND_NAMES; height = 28.0f0,
    )
    if ui_button!(ui, widget_id("ms_add_btn"), "Add Source"; variant = VARIANT_SECONDARY)
        add_source!(app.scene, app.add_kind_idx)
        app.dirty = true
    end
    if !isempty(app.source_labels)
        sel = ui_dropdown!(
            ui, widget_id("ms_src_sel"), app.scene.selected_source, app.source_labels;
            height = 28.0f0,
        )
        app.scene.selected_source = sel
    end
    idx = Int(app.scene.selected_source)
    (1 <= idx <= length(app.scene.sources)) || return nothing
    s = app.scene.sources[idx]

    new_en = ui_checkbox!(ui, widget_id("ms_src_en"), "Enabled", s.enabled)
    if new_en != s.enabled
        s.enabled = new_en
        app.dirty = true
    end
    if ui_button!(ui, widget_id("ms_src_dup"), "Duplicate"; variant = VARIANT_SECONDARY)
        push!(app.scene.sources, copy_source(s))
        app.scene.selected_source = Int32(length(app.scene.sources))
        app.dirty = true
    end
    if length(app.scene.sources) > 1 &&
            ui_button!(ui, widget_id("ms_src_del"), "Delete"; variant = VARIANT_SECONDARY)
        deleteat!(app.scene.sources, idx)
        app.scene.selected_source = Int32(clamp(idx, 1, length(app.scene.sources)))
        app.dirty = true
    end

    is_mag = s.kind == SRC_SPHERE_MAGNET || s.kind == SRC_CYLINDER_MAGNET ||
        s.kind == SRC_CUBOID_MAGNET
    is_cub = s.kind == SRC_CUBOID_MAGNET
    r_max = s.kind == SRC_SOLOVEV ? 3.5f0 : 2.5f0
    r_lbl = is_cub ? "Width lx [m]" : "Radius / L [m]"
    nr = ui_slider!(
        ui, widget_id("ms_s_rad"), r_lbl, Float32(s.radius),
        0.05f0, r_max
    )
    if abs(nr - Float32(s.radius)) > 1.0f-4
        s.radius = Float64(nr)
        app.dirty = true
    end
    sep_lbl = is_cub ? "Height lz [m]" : "Sep / Len / κ"
    nsep = ui_slider!(
        ui, widget_id("ms_s_sep"), sep_lbl, Float32(s.sep_or_len),
        0.0f0, 3.5f0
    )
    if abs(nsep - Float32(s.sep_or_len)) > 1.0f-4
        s.sep_or_len = Float64(nsep)
        app.dirty = true
    end
    if is_cub
        ly_cur = Float32(s.p1 > 0.0 ? s.p1 : s.radius)
        nly = ui_slider!(
            ui, widget_id("ms_s_p1"), "Depth ly [m]", ly_cur,
            0.05f0, 2.5f0
        )
        if abs(nly - ly_cur) > 1.0f-4
            s.p1 = Float64(nly)
            app.dirty = true
        end
    end
    i_hi = is_mag ? 2.0f6 :
        (
            s.kind == SRC_FLARE ? 80.0f3 :
            (
                s.kind == SRC_DIPOLE ? 30.0f3 :
                (
                    s.kind == SRC_UNIFORM || s.kind == SRC_HARRIS ||
                    s.kind == SRC_FADEEV ?
                    0.05f0 : (s.kind == SRC_SOLOVEV ? 5.0f0 : 5.0f3)
                )
            )
        )
    i_lo = -i_hi
    i_lbl = is_mag ? "Magnetization [A/m]" : "Current / Field"
    ni = ui_slider!(
        ui, widget_id("ms_s_cur"), i_lbl, Float32(s.current),
        i_lo, i_hi
    )
    if abs(ni - Float32(s.current)) > 1.0f-6 * max(1.0f0, i_hi)
        s.current = Float64(ni)
        app.dirty = true
    end
    nz = ui_slider!(
        ui, widget_id("ms_s_cz"), "Center z [m]", Float32(s.center.z),
        -2.0f0, 2.0f0
    )
    if abs(nz - Float32(s.center.z)) > 1.0f-4
        s.center = Vec3(s.center.x, s.center.y, Float64(nz))
        app.dirty = true
    end

    ch = app.scene.chamber
    ui_label!(ui, "Vacuum Chamber")
    new_ch_en = ui_checkbox!(ui, widget_id("ms_ch_en"), "Conducting Chamber", ch.enabled)
    if new_ch_en != ch.enabled
        ch.enabled = new_ch_en
        app.dirty = true
    end
    if ch.enabled
        nwr = ui_slider!(
            ui, widget_id("ms_ch_r"), "Wall R [m]", Float32(ch.radius), 0.4f0, 2.5f0
        )
        if abs(nwr - Float32(ch.radius)) > 1.0f-4
            ch.radius = Float64(nwr)
            ch.inner_radius = min(ch.inner_radius, max(0.0, ch.radius - 0.05))
            app.dirty = true
        end
        nwz = ui_slider!(
            ui, widget_id("ms_ch_z"), "Wall Z [m]", Float32(ch.half_length), 0.25f0, 2.0f0
        )
        if abs(nwz - Float32(ch.half_length)) > 1.0f-4
            ch.half_length = Float64(nwz)
            app.dirty = true
        end
        nri = ui_slider!(
            ui, widget_id("ms_ch_in"), "Inner R [m]", Float32(ch.inner_radius),
            0.0f0, 0.8f0
        )
        if abs(nri - Float32(ch.inner_radius)) > 1.0f-4
            ch.inner_radius = min(Float64(nri), ch.radius - 0.05)
            app.dirty = true
        end
        ntms = ui_slider!(
            ui, widget_id("ms_ch_t"), "Pulse Time t [ms]", Float32(ch.time_ms),
            0.0f0, 40.0f0
        )
        if abs(ntms - Float32(ch.time_ms)) > 1.0f-3
            ch.time_ms = Float64(ntms)
            app.dirty = true
        end
        new_ef = ui_checkbox!(
            ui, widget_id("ms_ch_ef"), "Screen External EF", ch.screen_ef
        )
        if new_ef != ch.screen_ef
            ch.screen_ef = new_ef
            app.dirty = true
        end
        tau_s = string(round(ch.tau1_ms; digits = 2))
        k_s = string(round(ch.peak_k_ka_m; digits = 1))
        ui_label!(ui, "τ₁ = " * tau_s * " ms · max|K| = " * k_s * " kA/m")
    end
    return nothing
end

function _render_presets_tab!(ui::UIContext, app::AppState)::Nothing
    for i in eachindex(PRESET_NAMES)
        sel = app.scene.preset_id == Int32(i)
        if ui_button!(
                ui, widget_id("ms_pre_" * string(i)), PRESET_NAMES[i];
                selected = sel, variant = sel ? VARIANT_PRIMARY : VARIANT_SECONDARY
            )
            load_preset!(app.scene, Int32(i))
            if Int32(i) == PRESET_FLARE || Int32(i) == PRESET_SOLOVEV
                app.slice_plane = SLICE_PLANE_RZ
                app.slice_qty = SLICE_QTY_PSI
            else
                app.slice_plane = SLICE_PLANE_XZ
                app.slice_qty = SLICE_QTY_LOGB
            end
            app.dirty = true
        end
    end
    return nothing
end

function _render_custom_tab!(ui::UIContext, app::AppState)::Nothing
    new_use = ui_checkbox!(
        ui, widget_id("ms_use_expr"), "Add Custom B(x,y,z)",
        app.scene.use_custom_expr
    )
    if new_use != app.scene.use_custom_expr
        app.scene.use_custom_expr = new_use
        app.dirty = true
    end
    for i in eachindex(EXPR_TEMPLATE_NAMES)
        if ui_button!(
                ui, widget_id("ms_tmpl_" * string(i)), EXPR_TEMPLATE_NAMES[i];
                variant = VARIANT_SECONDARY
            )
            set_custom_expr!(app.scene, EXPR_TEMPLATES[i])
            app.code_buf = CodeBuffer(EXPR_TEMPLATES[i]; capacity = 16384)
            app.scene.use_custom_expr = true
            app.dirty = true
        end
    end
    ui_code_editor!(ui, widget_id("ms_expr_ed"), app.code_buf; height = 160.0f0)
    if ui_button!(ui, widget_id("ms_apply_expr"), "Compile & Apply")
        txt = String(app.code_buf.text[1:app.code_buf.len])
        ok = set_custom_expr!(app.scene, txt)
        app.scene.use_custom_expr = ok
        app.status_msg = ok ? "Custom B(x,y,z) active" : app.scene.expr_err
        app.dirty = true
    end
    st = app.scene.expr_ok ? "VM Status: OK" : ("Error: " * app.scene.expr_err)
    ui_label!(ui, st)
    return nothing
end

function _render_diag_tab!(ui::UIContext, app::AppState)::Nothing
    ns = ui_slider!(
        ui, widget_id("ms_nseeds"), "Field Lines", Float32(app.n_seeds),
        2.0f0, 16.0f0; is_int = true
    )
    if round(Int32, ns) != app.n_seeds
        app.n_seeds = round(Int32, ns)
        app.dirty = true
    end
    np = ui_dropdown!(
        ui, widget_id("ms_sl_plane"), app.slice_plane, SLICE_PLANE_NAMES;
        height = 28.0f0
    )
    if np != app.slice_plane
        app.slice_plane = np
        app.slice_dirty = true
    end
    nq = ui_dropdown!(
        ui, widget_id("ms_sl_qty"), app.slice_qty, SLICE_QTY_NAMES;
        height = 28.0f0
    )
    if nq != app.slice_qty
        app.slice_qty = nq
        app.slice_dirty = true
    end
    nf = ui_slider!(
        ui, widget_id("ms_sl_frac"), "Slice Offset", app.slice_frac,
        0.0f0, 1.0f0
    )
    if abs(nf - app.slice_frac) > 1.0f-3
        app.slice_frac = nf
        app.slice_dirty = true
    end
    app.show_contours = ui_checkbox!(
        ui, widget_id("ms_show_cnt"), "Show ψ Contours",
        app.show_contours
    )
    app.show_roi = ui_checkbox!(
        ui, widget_id("ms_show_roi"), "Show ROI Box",
        app.show_roi
    )
    if ui_button!(ui, widget_id("ms_find_nulls"), "Re-run Null Search")
        detect_nulls!(app.nulls, app.scene)
        _refresh_null_summary!(app)
        app.status_msg = app.null_summary_str
    end
    ui_label!(ui, app.metrics.summary_str)
    ui_label!(ui, app.null_summary_str)
    return nothing
end

function _render_solvers_tab!(ui::UIContext, app::AppState)::Nothing
    ws = app.worker
    btn_lbl = ws.connected ? "Stop Worker" : "Start Stock-Julia Worker"
    if ui_button!(
            ui, widget_id("ms_wrk_conn"), btn_lbl;
            variant = ws.connected ? VARIANT_SECONDARY : VARIANT_PRIMARY
        )
        if ws.connected
            worker_stop!(ws)
        else
            worker_start!(ws)
        end
    end
    ws.task_id = ui_dropdown!(
        ui, widget_id("ms_wrk_task"), ws.task_id, WORKER_TASK_NAMES; height = 28.0f0,
    )
    ws.view_mode = worker_normalize_view(ws.task_id, ws.view_mode)
    vnames = worker_task_view_names(ws.task_id)
    ws.view_mode = ui_dropdown!(
        ui, widget_id("ms_wrk_view"), ws.view_mode, vnames; height = 28.0f0,
    )
    ws.view_mode = worker_normalize_view(ws.task_id, ws.view_mode)
    ng = ui_slider!(
        ui, widget_id("ms_wrk_n"), "Grid / Patches", Float32(ws.grid_n),
        6.0f0, 24.0f0; is_int = true
    )
    ws.grid_n = round(Int32, ng)
    ws.reg_log10 = ui_slider!(
        ui, widget_id("ms_wrk_reg"), "log10(Reg λ)", ws.reg_log10, -10.0f0, -1.0f0,
    )
    ws.noise_pct = ui_slider!(
        ui, widget_id("ms_wrk_noise"), "Noise [%]", ws.noise_pct, 0.0f0, 10.0f0,
    )
    ws.length_scale = ui_slider!(
        ui, widget_id("ms_wrk_ls"), "Length Scale", ws.length_scale, 0.2f0, 2.0f0,
    )
    if ws.connected && ui_button!(ui, widget_id("ms_wrk_run"), "Run Worker Solve")
        ok = worker_send_solve!(ws)
        app.status_msg = ok ? ws.status_str : "Worker command ring full"
    end
    ui_label!(ui, "Status: " * ws.status_str)
    if ws.has_result
        for r in 1:WORKER_TABLE_ROWS
            k = ws.table_cells[r, 1]
            v = ws.table_cells[r, 2]
            u = ws.table_cells[r, 3]
            if !isempty(k)
                ui_label!(ui, k * ": " * v * (isempty(u) ? "" : " " * u))
            end
        end
    end
    if !isempty(ws.last_log)
        ui_label!(ui, ws.last_log)
    end
    return nothing
end

function _render_export_tab!(ui::UIContext, app::AppState)::Nothing
    app.export_res_idx = ui_dropdown!(
        ui, widget_id("ms_exp_res"), app.export_res_idx, EXPORT_RES_NAMES; height = 28.0f0,
    )
    n = EXPORT_RES_DIMS[Int(app.export_res_idx)]
    dims = (n, n, n)
    out_dir = _default_user_dir()
    if ui_button!(ui, widget_id("ms_exp_vti"), "Export .vti (TestParticleGUI)")
        p = joinpath(out_dir, "magnetostatics_field.vti")
        ok = write_field_vti(p, app.scene, dims)
        app.status_msg = ok ? ("Saved " * p) : "VTI export failed"
    end
    if ui_button!(ui, widget_id("ms_exp_vtk"), "Export .vtk (Legacy)")
        p = joinpath(out_dir, "magnetostatics_field.vtk")
        ok = write_field_vtk(p, app.scene, dims)
        app.status_msg = ok ? ("Saved " * p) : "VTK export failed"
    end
    if ui_button!(ui, widget_id("ms_exp_vtp"), "Export .vtp (Field Lines)")
        p = joinpath(out_dir, "magnetostatics_lines.vtp")
        ok = write_geometry_vtp(p, app.lines)
        app.status_msg = ok ? ("Saved " * p) : "VTP export failed"
    end
    if ui_button!(ui, widget_id("ms_exp_jl"), "Export .jl Script")
        p = joinpath(out_dir, "magnetostatics_scene.jl")
        ok = write_julia_script(p, app.scene)
        app.status_msg = ok ? ("Saved " * p) : "Script export failed"
    end
    if ui_button!(ui, widget_id("ms_exp_json"), "Save Project .json")
        p = joinpath(out_dir, "magnetostatics_project.json")
        ok = save_project_json(p, app.scene)
        app.status_msg = ok ? ("Saved " * p) : "JSON save failed"
    end
    if ui_button!(ui, widget_id("ms_exp_csv"), "Export 1D Cut .csv")
        p = joinpath(out_dir, "magnetostatics_cut.csv")
        ok = write_cut_csv(p, app.cut)
        app.status_msg = ok ? ("Saved " * p) : "CSV export failed"
    end
    if ui_button!(
            ui, widget_id("ms_send_tp"), "Send to TestParticleGUI";
            variant = VARIANT_PRIMARY
        )
        app.status_msg = start_testparticle_handoff!(app; dims = dims)
    end
    ui_label!(ui, app.status_msg)
    return nothing
end

function render_app!(
        list::DrawList, app::AppState, ui::UIContext,
        w::Float32, h::Float32, metrics::AppMetrics,
    )::Nothing
    if app.dirty
        recompute_all!(app)
    elseif app.slice_dirty
        sample_slice!(
            app.slice, app.scene;
            plane = app.slice_plane, qty = app.slice_qty, frac = app.slice_frac,
        )
        update_heatmap!(app.slice_hm, app.slice.values)
        app.slice_dirty = false
    end
    if !app.in_offscreen_render
        worker_poll!(app.worker)
        poll_testparticle_handoff!(app)
        mcp_server_poll!(app.mcp, app)
    end
    show_worker_res = app.sidebar_tab == Int32(5) && app.worker.has_result

    _apply_theme_and_density!(ui, app)
    m = density_metrics(ui)
    light = _is_light_theme(app.theme_preset)

    reset!(list)
    begin_frame!(ui, Rect(0.0f0, 0.0f0, w, h), 1.0f0 / 60.0f0)
    begin_vstack!(ui; gap = 6.0f0, padding = Edges(8.0f0), weight = 1.0f0)

    # Header bar
    begin_hstack!(
        ui; gap = 8.0f0, padding = Edges(4.0f0), align = ALIGN_CENTER, weight = 0.0f0,
    )
    ui_label!(ui, "Magnetostatics.jl")
    new_pre = ui_dropdown!(
        ui, widget_id("ms_hdr_pre"), app.scene.preset_id, PRESET_NAMES;
        width = 185.0f0, height = 28.0f0,
    )
    if new_pre != app.scene.preset_id
        load_preset!(app.scene, new_pre)
        if new_pre == PRESET_FLARE || new_pre == PRESET_SOLOVEV
            app.slice_plane = SLICE_PLANE_RZ
            app.slice_qty = SLICE_QTY_PSI
        end
        app.dirty = true
    end
    new_theme = ui_dropdown!(
        ui, widget_id("ms_hdr_theme"), app.theme_preset, THEME_PRESET_NAMES;
        width = 120.0f0, height = 28.0f0,
    )
    if new_theme != app.theme_preset
        app.theme_preset = new_theme
        _refresh_plot!(app)
    end
    app.ui_density = ui_dropdown!(
        ui, widget_id("ms_hdr_den"), app.ui_density, DENSITY_NAMES;
        width = 115.0f0, height = 28.0f0,
    )
    if ui_button!(
            ui, widget_id("ms_tog_slice"),
            app.show_slice ? "2D Slice: On" : "2D Slice: Off";
            variant = VARIANT_SECONDARY, height = 28.0f0
        )
        app.show_slice = !app.show_slice
    end
    if ui_button!(
            ui, widget_id("ms_tog_chamber"),
            app.scene.chamber.enabled ? "Chamber: On" : "Chamber: Off";
            variant = app.scene.chamber.enabled ? VARIANT_PRIMARY : VARIANT_SECONDARY,
            height = 28.0f0
        )
        app.scene.chamber.enabled = !app.scene.chamber.enabled
        app.dirty = true
    end
    if ui_button!(
            ui, widget_id("ms_tog_met"),
            app.show_metrics ? "Metrics: On" : "Metrics: Off";
            variant = VARIANT_SECONDARY, height = 28.0f0
        )
        app.show_metrics = !app.show_metrics
    end
    if ui_button!(
            ui, widget_id("ms_rst_cam"), "Reset View";
            variant = VARIANT_SECONDARY, height = 28.0f0
        )
        reset_camera!(app.cam)
    end
    if ui_button!(
            ui, widget_id("ms_hdr_mcp"),
            app.mcp.active ? "Agent: On" : "Agent: Off";
            variant = app.mcp.active ? VARIANT_PRIMARY : VARIANT_SECONDARY,
            height = 28.0f0
        )
        if app.mcp.active
            mcp_server_stop!(app.mcp)
            app.status_msg = "MCP Agent Bridge stopped"
        else
            ok = mcp_server_start!(app.mcp; port = MCP_DEFAULT_PORT)
            app.status_msg = ok ?
                ("MCP listening on " * mcp_endpoint_url(app.mcp)) :
                app.mcp.last_error
        end
    end
    if !isempty(app.agent_undo_stack) &&
            ui_button!(
            ui, widget_id("ms_hdr_undo"), "Undo";
            variant = VARIANT_SECONDARY, height = 28.0f0
        )
        undo_agent_edit!(app)
    end
    end_container!(ui)

    viewport_id = widget_id("ms_viewport3d")
    hm_id = widget_id("ms_slice_hm")
    wrk_tex_id = widget_id("ms_worker_tex")

    begin_split!(
        ui, widget_id("ms_main_split");
        vertical = false, default_ratio = 0.27f0, min_px = 270.0f0, weight = 1.0f0,
    )

    begin_panel!(ui, "Designer"; padding = Edges(8.0f0), gap = m.spacing, weight = 1.0f0)
    _render_sidebar_tabs!(ui, app)
    begin_scroll!(ui, widget_id("ms_side_scroll"); gap = m.spacing, weight = 1.0f0)
    if app.sidebar_tab == Int32(1)
        _render_sources_tab!(ui, app)
    elseif app.sidebar_tab == Int32(2)
        _render_presets_tab!(ui, app)
    elseif app.sidebar_tab == Int32(3)
        _render_custom_tab!(ui, app)
    elseif app.sidebar_tab == Int32(4)
        _render_diag_tab!(ui, app)
    elseif app.sidebar_tab == Int32(5)
        _render_solvers_tab!(ui, app)
    else
        _render_export_tab!(ui, app)
    end
    end_container!(ui)
    end_container!(ui)

    split_second!(ui)

    if app.show_metrics
        begin_split!(
            ui, widget_id("ms_right_vsplit");
            vertical = true, default_ratio = 0.68f0, min_px = 180.0f0, weight = 1.0f0,
        )
    end

    if app.show_slice
        begin_split!(
            ui, widget_id("ms_view_hsplit");
            vertical = false, default_ratio = 0.56f0, min_px = 260.0f0, weight = 1.0f0,
        )
        ui_canvas!(ui, viewport_id; width = 360.0f0, height = 300.0f0, weight = 1.0f0)
        split_second!(ui)
        if show_worker_res
            res_task = _safe_worker_task_id(app.worker.scalars[WSCAL_TASK])
            res_view = worker_normalize_view(
                res_task, _safe_worker_view_id(app.worker.scalars[WSCAL_VIEW_MODE]),
            )
            wtitle = worker_task_name(res_task) * "  " *
                worker_view_name(res_task, res_view)
            vunit = worker_view_unit(res_task, res_view)
            fmin_s = isfinite(app.worker.field_min) ?
                string(round(app.worker.field_min; sigdigits = 3)) : "NaN"
            fmax_s = isfinite(app.worker.field_max) ?
                string(round(app.worker.field_max; sigdigits = 3)) : "NaN"
            begin_panel!(ui, wtitle; padding = Edges(6.0f0), gap = 4.0f0, weight = 1.0f0)
            ui_canvas!(ui, wrk_tex_id; width = 220.0f0, height = 220.0f0, weight = 1.0f0)
            ui_label!(ui, "Range [" * fmin_s * ", " * fmax_s * "] " * vunit)
            end_container!(ui)
        else
            stitle = SLICE_PLANE_NAMES[Int(app.slice_plane)] * "  " *
                SLICE_QTY_NAMES[Int(app.slice_qty)]
            begin_panel!(ui, stitle; padding = Edges(6.0f0), gap = 4.0f0, weight = 1.0f0)
            ui_heatmap!(
                ui, hm_id, app.slice_hm, app.slice.values;
                title = "", show_colorbar = true, width = 220.0f0, height = 220.0f0,
                weight = 1.0f0,
            )
            end_container!(ui)
        end
        end_split!(ui)
    else
        ui_canvas!(ui, viewport_id; width = 480.0f0, height = 320.0f0, weight = 1.0f0)
    end

    if app.show_metrics
        split_second!(ui)
        if show_worker_res
            begin_panel!(
                ui, "Worker Diagnostics"; padding = Edges(6.0f0), gap = 4.0f0,
                weight = 1.0f0
            )
            ui_label!(ui, app.worker.status_str)
            ui_plot!(
                ui, widget_id("ms_wrk_plot"), app.worker.plot_state,
                app.worker.series_views, app.worker.plot_config;
                height = 160.0f0, weight = 1.0f0,
            )
            end_container!(ui)
        else
            begin_panel!(
                ui, "1D Cut & Topology"; padding = Edges(6.0f0), gap = 4.0f0,
                weight = 1.0f0
            )
            ui_label!(ui, app.metrics.summary_str * "   |   " * app.null_summary_str)
            ui_plot!(
                ui, widget_id("ms_cut_plot"), app.plot_state, app.series_views,
                app.plot_config; height = 160.0f0, weight = 1.0f0,
            )
            end_container!(ui)
        end
        end_split!(ui)
    end

    end_split!(ui)
    end_container!(ui)

    end_base!(ui, list)

    if app.show_slice && show_worker_res
        wtex = worker_texture(app.worker)
        if wtex !== nothing
            wr, _ = begin_canvas!(ui, list, wrk_tex_id)
            if wr.w > 10.0f0 && wr.h > 10.0f0
                draw!(list, wr, wtex)
            end
            end_canvas!(ui, list)
        end
    elseif app.show_slice &&
            (
            (app.show_contours && !isempty(app.slice.contour_u1)) ||
                !isempty(app.nulls) || app.scene.chamber.enabled
        )
        hm_rect = widget_rect(ui, hm_id)
        if hm_rect.w > 20.0f0 && hm_rect.h > 20.0f0
            ir = Strata._heatmap_img_rect(hm_rect, "", true)
            du = max(app.slice.xmax - app.slice.xmin, 1.0e-12)
            dv = max(app.slice.ymax - app.slice.ymin, 1.0e-12)
            if ir.w > 10.0f0 && ir.h > 10.0f0
                if app.show_contours && !isempty(app.slice.contour_u1)
                    c_col = rgba(255, 255, 255, 190)
                    cu = app.slice.contour_u1
                    cv = app.slice.contour_v1
                    for k in 1:2:(length(cu) - 1)
                        x1 = ir.x + Float32((cu[k] - app.slice.xmin) / du) * ir.w
                        y1 = ir.y + Float32(1.0 - (cv[k] - app.slice.ymin) / dv) * ir.h
                        x2 = ir.x + Float32((cu[k + 1] - app.slice.xmin) / du) * ir.w
                        y2 = ir.y + Float32(1.0 - (cv[k + 1] - app.slice.ymin) / dv) * ir.h
                        draw!(
                            list, Line(Strata.Vec2(x1, y1), Strata.Vec2(x2, y2)),
                            Stroke(c_col, 1.0f0)
                        )
                    end
                end
                ch = app.scene.chamber
                if ch.enabled
                    wcol = light ? rgba(30, 41, 59, 230) : rgba(226, 232, 240, 220)
                    to_px(u, v) = Strata.Vec2(
                        ir.x + Float32((u - app.slice.xmin) / du) * ir.w,
                        ir.y + Float32(1.0 - (v - app.slice.ymin) / dv) * ir.h,
                    )
                    rw, zw, rin = ch.radius, ch.half_length, ch.inner_radius
                    if app.slice_plane == SLICE_PLANE_RZ
                        p1 = to_px(rin, -zw)
                        p2 = to_px(rw, -zw)
                        p3 = to_px(rw, zw)
                        p4 = to_px(rin, zw)
                        draw!(list, Line(p1, p2), Stroke(wcol, 2.0f0))
                        draw!(list, Line(p2, p3), Stroke(wcol, 2.0f0))
                        draw!(list, Line(p3, p4), Stroke(wcol, 2.0f0))
                        if rin > 0.0
                            draw!(list, Line(p4, p1), Stroke(wcol, 2.0f0))
                        end
                    elseif app.slice_plane == SLICE_PLANE_XZ ||
                            app.slice_plane == SLICE_PLANE_YZ
                        off = if app.slice_plane == SLICE_PLANE_XZ
                            sf = Float64(app.slice_frac)
                            app.scene.bmin.y + sf * (app.scene.bmax.y - app.scene.bmin.y)
                        else
                            sf = Float64(app.slice_frac)
                            app.scene.bmin.x + sf * (app.scene.bmax.x - app.scene.bmin.x)
                        end
                        if abs(off) <= rw
                            hw = sqrt(max(rw * rw - off * off, 0.0))
                            p1 = to_px(-hw, -zw)
                            p2 = to_px(hw, -zw)
                            p3 = to_px(hw, zw)
                            p4 = to_px(-hw, zw)
                            draw!(list, Line(p1, p2), Stroke(wcol, 2.0f0))
                            draw!(list, Line(p2, p3), Stroke(wcol, 2.0f0))
                            draw!(list, Line(p3, p4), Stroke(wcol, 2.0f0))
                            draw!(list, Line(p4, p1), Stroke(wcol, 2.0f0))
                        end
                    elseif app.slice_plane == SLICE_PLANE_XY
                        z_sl = app.scene.bmin.z +
                            Float64(app.slice_frac) * (app.scene.bmax.z - app.scene.bmin.z)
                        if abs(z_sl) <= zw
                            nseg = 48
                            prev = to_px(rw, 0.0)
                            for k in 1:nseg
                                th = 2.0 * Float64(pi) * Float64(k) / Float64(nseg)
                                st, ct = sincos(th)
                                cur = to_px(rw * ct, rw * st)
                                draw!(list, Line(prev, cur), Stroke(wcol, 2.0f0))
                                prev = cur
                            end
                            if rin > 0.0
                                prev_i = to_px(rin, 0.0)
                                for k in 1:nseg
                                    th = 2.0 * Float64(pi) * Float64(k) / Float64(nseg)
                                    st, ct = sincos(th)
                                    cur_i = to_px(rin * ct, rin * st)
                                    draw!(list, Line(prev_i, cur_i), Stroke(wcol, 1.6f0))
                                    prev_i = cur_i
                                end
                            end
                        end
                    end
                end
                for np in app.nulls
                    u_n = if app.slice_plane == SLICE_PLANE_YZ
                        np.point.y
                    elseif app.slice_plane == SLICE_PLANE_RZ
                        hypot(np.point.x, np.point.y)
                    else
                        np.point.x
                    end
                    v_n = app.slice_plane == SLICE_PLANE_XY ? np.point.y : np.point.z
                    if app.slice.xmin <= u_n <= app.slice.xmax &&
                            app.slice.ymin <= v_n <= app.slice.ymax
                        nx = ir.x + Float32((u_n - app.slice.xmin) / du) * ir.w
                        ny = ir.y + Float32(1.0 - (v_n - app.slice.ymin) / dv) * ir.h
                        mc = (np.kind === :X || np.kind === :X_point) ?
                            rgba(249, 115, 22) : rgba(34, 197, 94)
                        draw!(list, Circle(nx, ny, 4.5f0), Fill(mc))
                    end
                end
            end
        end
    end

    vr, can_interact = begin_canvas!(ui, list, viewport_id)
    handle_viewport_input!(app.cam, ui, vr, can_interact)
    draw_viewport3d!(
        list, ui, vr, app.cam, app.scene, app.lines, app.nulls,
        app.slice_plane, app.slice_frac, app.show_roi, light,
    )
    end_canvas!(ui, list)

    end_overlays!(ui, list)
    return nothing
end

function _render_app_to_png!(
        app::AppState, path::String;
        width::Int = 1280, height::Int = 800,
        atlas::SDFFontAtlas = _load_gui_atlas(),
    )::Bool
    isempty(strip(path)) && return false
    parent = dirname(abspath(path))
    isdir(parent) || mkpath(parent)
    inp = InputState()
    ui = UIContext(atlas, inp)
    list = DrawList(65536)
    fb = Framebuffer(width, height)
    metrics = AppMetrics()
    metrics.fps = 60.0f0
    prev_off = app.in_offscreen_render
    app.in_offscreen_render = true
    try
        for _ in 1:2
            render_app!(list, app, ui, Float32(width), Float32(height), metrics)
        end
    finally
        app.in_offscreen_render = prev_off
    end
    clear!(fb, ui.theme.bg)
    execute!(fb, list, atlas)
    return export_png(path, fb)
end

function render_screenshot(
        path::String;
        preset_id::Int32 = PRESET_HELMHOLTZ,
        width::Int = 1280,
        height::Int = 800,
        theme_preset::Int32 = THEME_DARK,
        ui_density::Int32 = Int32(1),
        sidebar_tab::Int32 = Int32(1),
        show_slice::Bool = true,
        show_metrics::Bool = true,
    )::Bool
    app = AppState(;
        preset_id, theme_preset, ui_density, sidebar_tab, show_slice, show_metrics,
    )
    return _render_app_to_png!(app, path; width, height)
end

function _parse_cli_args(args::Vector{String})
    headless = false
    cpu = false
    frames = Int64(0)
    preset = Int32(1)
    screenshot = ""
    theme_preset = THEME_DARK
    ui_density = Int32(1)
    export_vti = ""
    export_vtk = ""
    export_vtp = ""
    export_jl = ""
    project_in = ""
    project_out = ""
    with_worker = false
    shm_name = ""
    mcp_enabled = false
    mcp_port = MCP_DEFAULT_PORT
    mcp_no_auth = false
    mcp_stdio = false
    for arg in args
        if arg == "--headless"
            headless = true
        elseif arg == "--cpu"
            cpu = true
        elseif arg == "--with-worker"
            with_worker = true
        elseif startswith(arg, "--shm=")
            shm_name = arg[7:end]
        elseif arg == "--mcp"
            mcp_enabled = true
        elseif startswith(arg, "--mcp-port=")
            v = tryparse(UInt16, arg[12:end])
            if v !== nothing
                mcp_port = v
                mcp_enabled = true
            end
        elseif arg == "--mcp-no-auth"
            mcp_no_auth = true
        elseif arg == "--mcp-stdio"
            mcp_stdio = true
        elseif arg == "--light"
            theme_preset = THEME_LIGHT
        elseif startswith(arg, "--theme=")
            k = lowercase(strip(arg[9:end]))
            k == "light" && (theme_preset = THEME_LIGHT)
            k == "starship" && (theme_preset = THEME_STARSHIP)
            (k == "high-contrast" || k == "high_contrast") &&
                (theme_preset = THEME_HIGH_CONTRAST)
        elseif startswith(arg, "--density=")
            k = lowercase(strip(arg[11:end]))
            k == "standard" && (ui_density = Int32(2))
            k == "comfortable" && (ui_density = Int32(3))
        elseif startswith(arg, "--frames=")
            v = tryparse(Int64, arg[10:end])
            v !== nothing && (frames = max(v, Int64(0)))
        elseif startswith(arg, "--preset=")
            v = tryparse(Int32, arg[10:end])
            v !== nothing && (preset = Int32(clamp(v, 1, length(PRESET_NAMES))))
        elseif startswith(arg, "--screenshot=")
            screenshot = arg[14:end]
        elseif startswith(arg, "--export-vti=")
            export_vti = arg[14:end]
        elseif startswith(arg, "--export-vtk=")
            export_vtk = arg[14:end]
        elseif startswith(arg, "--export-vtp=")
            export_vtp = arg[14:end]
        elseif startswith(arg, "--export-jl=")
            export_jl = arg[13:end]
        elseif startswith(arg, "--project-in=")
            project_in = arg[14:end]
        elseif startswith(arg, "--project-out=")
            project_out = arg[15:end]
        end
    end
    return (;
        headless, cpu, frames, preset, screenshot, theme_preset, ui_density,
        export_vti, export_vtk, export_vtp, export_jl, project_in, project_out,
        with_worker, shm_name, mcp_enabled, mcp_port, mcp_no_auth, mcp_stdio,
    )
end

function run_gui(; args::Vector{String} = ARGS)::Cint
    opts = _parse_cli_args(args)
    if opts.mcp_stdio
        return run_mcp_stdio(; preset_id = opts.preset, theme_preset = opts.theme_preset)
    end
    app = AppState(;
        preset_id = opts.preset,
        theme_preset = opts.theme_preset,
        ui_density = opts.ui_density,
    )
    app.mcp.require_auth = !opts.mcp_no_auth
    if !isempty(opts.project_in)
        ok, _ = load_project_json(opts.project_in, app.scene)
        ok || return Cint(1)
        app.code_buf = CodeBuffer(app.scene.expr_code; capacity = 16384)
        recompute_all!(app)
    end
    if !isempty(opts.export_vti)
        write_field_vti(opts.export_vti, app.scene, (25, 25, 25)) || return Cint(1)
    end
    if !isempty(opts.export_vtk)
        write_field_vtk(opts.export_vtk, app.scene, (25, 25, 25)) || return Cint(1)
    end
    if !isempty(opts.export_vtp)
        write_geometry_vtp(opts.export_vtp, app.lines) || return Cint(1)
    end
    if !isempty(opts.export_jl)
        write_julia_script(opts.export_jl, app.scene) || return Cint(1)
    end
    if !isempty(opts.project_out)
        save_project_json(opts.project_out, app.scene) || return Cint(1)
    end
    if !isempty(opts.screenshot)
        ok = _render_app_to_png!(app, opts.screenshot)
        return ok ? Cint(0) : Cint(1)
    end
    if opts.headless && opts.frames == Int64(0) &&
            (
            !isempty(opts.export_vti) || !isempty(opts.export_vtk) ||
                !isempty(opts.export_vtp) || !isempty(opts.export_jl) ||
                !isempty(opts.project_out)
        )
        return Cint(0)
    end
    backend = opts.cpu ? BACKEND_CPU : BACKEND_GL
    frames = opts.headless && opts.frames == Int64(0) ? Int64(5) : opts.frames
    cfg = AppConfig(;
        title = "Magnetostatics.jl — Strata GUI",
        width = 1280,
        height = 800,
        backend = backend,
        headless = opts.headless,
        frames = frames,
        drawlist_cap = 65536,
        atlas = _load_gui_atlas(),
    )
    if !isempty(opts.shm_name)
        worker_attach!(app.worker, opts.shm_name)
    elseif opts.with_worker
        worker_start!(app.worker)
    end
    if opts.mcp_enabled
        mcp_server_start!(app.mcp; port = opts.mcp_port)
    end
    try
        return run_app!(app, render_app!; config = cfg, print_stats = false)
    finally
        handoff_reset!(app.handoff)
        mcp_server_stop!(app.mcp)
        worker_stop!(app.worker)
    end
end
